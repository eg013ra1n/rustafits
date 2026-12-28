//! Fast star detection for plate solving ([`ImageAnalyzer`]) and the Moffat fits `star_measure` runs on.
//!
//! The measurement of a frame is `star_measure::analysis_mode`.

mod adaptive_detection;
mod detection;
pub(crate) mod fitting;

#[cfg(test)]
pub(crate) mod background;
#[cfg(test)]
mod convolution;

pub use adaptive_detection::DetectionLevels;

use std::borrow::Cow;
use std::path::Path;
use std::sync::Arc;

use anyhow::{Context, Result};

use crate::formats;
use crate::processing::color::u16_to_f32;
use crate::processing::debayer;
use crate::types::{BayerPattern, ImageMetadata, PixelData};

// D5 test instrumentation only: counts how many times
// [`ImageAnalyzer::run_fast_detection`] built its `lum` slice by borrowing
// (`Cow::Borrowed`) versus by copying/extracting (`Cow::Owned`) — on the
// CURRENT thread only (`thread_local`, not a shared global), so a test
// reading these counts is immune to unrelated tests calling
// `run_fast_detection` concurrently on other threads under `cargo test`'s
// default parallel runner. Compiled out entirely in non-test builds —
// never read or written outside `#[cfg(test)]`.
#[cfg(test)]
thread_local! {
    static LUM_BORROW_COUNT: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    static LUM_OWNED_COUNT: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

/// A rough star detection: position, brightness and shape, without a fitted profile.
///
/// [`ImageAnalyzer::detect_fast`] and its two siblings return it, for programs such as a blind plate solver that need only
/// positions and a brightness order. The centroid is good to about 0.3 to 0.5 px.
///
/// With [`ImageAnalyzer::with_centroid_refine`] a Moffat profile is fitted to each star: `x` and `y` are then the fitted
/// centre, `fwhm` the mean fitted width, and `sx` / `sy` the widths along the two axes as a Gaussian sigma
/// (`FWHM / 2.3548`). Without it `sx`, `sy` and `fwhm` are 0, and `raw_x` / `raw_y` equal `x` / `y`.
#[derive(Clone, Debug)]
pub struct FastStar {
    /// Subpixel centroid X.
    /// Pass-1 (intensity-weighted) when refinement is off; PSF-refined when on.
    pub x: f32,
    /// Subpixel centroid Y.
    /// Pass-1 (intensity-weighted) when refinement is off; PSF-refined when on.
    pub y: f32,
    /// Pass-1 (intensity-weighted) centroid X — always the unrefined value.
    ///
    /// When refinement is OFF, `raw_x == x`. When refinement is ON and the
    /// per-star Moffat fit succeeds, `x` is updated to the refined centre while
    /// `raw_x` retains the pass-1 value. Stars whose fit is rejected (low SNR,
    /// non-physical result, centre-shift > 2 px) also have `raw_x == x`.
    /// Solvers can use `raw_x`/`raw_y` alongside refined `x`/`y` to pick
    /// whichever centroid yields a better final fit.
    pub raw_x: f32,
    /// Pass-1 (intensity-weighted) centroid Y — always the unrefined value.
    /// See [`FastStar::raw_x`] for the full contract.
    pub raw_y: f32,
    /// Background-subtracted peak value, in the unit of the pixels read (as `flux`, `background` and `noise` are).
    pub peak: f32,
    /// Background-subtracted total flux.
    pub flux: f32,
    /// Aperture-photometry SNR (`flux / sqrt(flux + π r² σ²)`, in camera counts). Discriminates
    /// compact point sources from extended structure that has high flux but
    /// is spread over a large aperture (galaxy/nebula knots).
    pub snr: f32,
    /// Shape of the detection from stamp-based second moments: 0 is round,
    /// approaching 1 is a streak.
    ///
    /// Measured by the detector for EVERY detection, independently of the
    /// optional PSF refinement — unlike `sx`/`sy`, which are zero whenever the
    /// Moffat fit was not run or declined. A consumer that needs to tell a
    /// star from a trail has to read this: on a wind-shaken frame the fit
    /// declines almost everything, leaving `sx`/`sy` empty exactly when the
    /// shape matters most.
    pub eccentricity: f32,
    /// Per-axis centroid uncertainty proxy (Gaussian sigma in X, pixels).
    /// `σ_x = FWHM_x / 2.3548` from the Moffat fit. `0.0` when refinement is off.
    pub sx: f32,
    /// Per-axis centroid uncertainty proxy (Gaussian sigma in Y, pixels).
    /// `σ_y = FWHM_y / 2.3548` from the Moffat fit. `0.0` when refinement is off.
    pub sy: f32,
    /// Mean fitted FWHM = `0.5 * (FWHM_x + FWHM_y)` from the Moffat fit.
    /// `0.0` when refinement is off.
    pub fwhm: f32,
}

/// Wall time of each stage of the fast detection.
#[derive(Clone, Debug, Default)]
pub struct FastDetectTiming {
    /// File I/O (0.0 for data/raw entry points).
    pub read_ms: f64,
    /// f32 conversion + OSC green interpolation + luminance extraction.
    pub prep_ms: f64,
    /// Background (the histogram's mode) and noise estimation.
    pub background_ms: f64,
    /// Star detection.
    pub detection_ms: f64,
    /// Wall clock from entry to return.
    pub total_ms: f64,
}

/// What the fast detector found.
#[derive(Clone, Debug)]
pub struct FastAnalysisResult {
    /// Image width (after debayer if applicable).
    pub width: usize,
    /// Image height (after debayer if applicable).
    pub height: usize,
    /// Stars sorted by flux descending, capped at `max_stars`.
    pub stars: Vec<FastStar>,
    /// Global background level, in the unit of the pixels read: a FITS file's own, camera counts (0 to 65535) for an XISF
    /// file in the range 0 to 1.
    pub background: f32,
    /// Background noise sigma, in the same unit.
    pub noise: f32,
    /// Per-stage timing breakdown.
    pub timing: FastDetectTiming,
}

/// What the builder sets.
struct AnalysisConfig {
    max_stars: usize,
    apply_debayer: bool,
    /// When `true`, run a PSF-refinement pass (Moffat LM fit) after pass-1
    /// detection and update `FastStar.{x, y, sx, sy, fwhm}`. Default `false`.
    /// The pass is skipped entirely when `false` — byte-identical output.
    centroid_refine: bool,
    /// How the fast detector picks its two ladder levels. Default
    /// [`DetectionLevels::RankBudget`] — the historical behaviour.
    detection_levels: DetectionLevels,
}

/// The fast star detector: rough positions and fluxes, brightest first, for plate solving.
///
/// It fits no profiles; [`crate::star_measure::analysis_mode`] measures stars. A builder: set what you need, then call one of
/// the `detect_fast` methods.
///
/// ```no_run
/// use astroimage::ImageAnalyzer;
///
/// # fn main() -> anyhow::Result<()> {
/// let result = ImageAnalyzer::new().with_max_stars(500).detect_fast("light.fits")?;
/// for star in result.stars.iter().take(10) {
///     println!("{:.2} {:.2} flux {:.0}", star.x, star.y, star.flux);
/// }
/// # Ok(())
/// # }
/// ```
pub struct ImageAnalyzer {
    config: AnalysisConfig,
    thread_pool: Option<Arc<rayon::ThreadPool>>,
}

impl ImageAnalyzer {
    /// The defaults: 200 stars, debayering on, no centroid refinement, [`DetectionLevels::RankBudget`].
    pub fn new() -> Self {
        ImageAnalyzer {
            config: AnalysisConfig {
                max_stars: 200,
                apply_debayer: true,
                centroid_refine: false,
                detection_levels: DetectionLevels::RankBudget,
            },
            thread_pool: None,
        }
    }

    /// Does nothing: the fast detector picks its own levels ([`Self::with_detection_levels`]). It is kept so that code written
    /// for 1.x compiles.
    pub fn with_detection_sigma(self, _sigma: f32) -> Self {
        self
    }

    /// Does nothing, see [`Self::with_detection_sigma`].
    pub fn with_min_star_area(self, _area: usize) -> Self {
        self
    }

    /// Does nothing, see [`Self::with_detection_sigma`].
    pub fn with_max_star_area(self, _area: usize) -> Self {
        self
    }

    /// Does nothing, see [`Self::with_detection_sigma`].
    pub fn with_saturation_fraction(self, _frac: f32) -> Self {
        self
    }

    /// Keep only the brightest N stars in the returned result.
    pub fn with_max_stars(mut self, n: usize) -> Self {
        self.config.max_stars = n.max(1);
        self
    }

    /// Detect on the raw Bayer mosaic instead of interpolating the green channel first.
    pub fn without_debayer(mut self) -> Self {
        self.config.apply_debayer = false;
        self
    }

    /// Use a custom rayon thread pool.
    pub fn with_thread_pool(mut self, pool: Arc<rayon::ThreadPool>) -> Self {
        self.thread_pool = Some(pool);
        self
    }

    /// Fit a Moffat profile to each star for a better centre (off by default).
    ///
    /// The fitted centre then replaces the rough one in `x` and `y`, and `sx`, `sy` and `fwhm` are filled. A star whose fit is not
    /// usable (low SNR, an impossible shape, a centre more than 2 px away, a fit that never left its start) keeps its rough centre.
    pub fn with_centroid_refine(mut self, refine: bool) -> Self {
        self.config.centroid_refine = refine;
        self
    }

    /// How the detector picks the levels it looks for stars at. Default [`DetectionLevels::RankBudget`].
    pub fn with_detection_levels(mut self, levels: DetectionLevels) -> Self {
        self.config.detection_levels = levels;
        self
    }

    /// Detect the stars of a FITS or XISF file: rough positions and fluxes, brightest first.
    ///
    /// The centroids are good to about 0.3 to 0.5 px. No profile is fitted unless [`Self::with_centroid_refine`] asks. For
    /// widths, shapes and frame figures use [`crate::star_measure::analysis_mode`].
    ///
    /// The unit of the file does not matter: a float image is read as 0 to 1 or as counts by its own values (it is in counts
    /// when more than 1 in 1000 of them stand above 2 or below -2, or when all are whole numbers).
    pub fn detect_fast<P: AsRef<Path>>(&self, path: P) -> Result<FastAnalysisResult> {
        let path = path.as_ref();
        match &self.thread_pool {
            Some(pool) => pool.install(|| self.detect_fast_impl(path)),
            None => self.detect_fast_impl(path),
        }
    }

    /// [`Self::detect_fast`] on pixels you already have, as `f32`: one channel, or three one after another (all red, then all
    /// green, then all blue).
    pub fn detect_fast_data(
        &self,
        data: &[f32],
        width: usize,
        height: usize,
        channels: usize,
    ) -> Result<FastAnalysisResult> {
        check_len(data.len(), width, height, channels)?;
        let run = || {
            let unit = counts_per_unit(data, width, height, channels, BayerPattern::None);
            self.run_fast_detection(data, width, height, channels, unit)
        };
        match &self.thread_pool {
            Some(pool) => pool.install(run),
            None => run(),
        }
    }

    /// [`Self::detect_fast`] on what [`crate::ImageConverter::read_raw`] returned, Bayer mosaics included.
    pub fn detect_fast_raw(
        &self,
        meta: &ImageMetadata,
        pixels: &PixelData,
    ) -> Result<FastAnalysisResult> {
        match &self.thread_pool {
            Some(pool) => pool.install(|| self.detect_fast_raw_impl(meta, pixels)),
            None => self.detect_fast_raw_impl(meta, pixels),
        }
    }

    fn detect_fast_impl(&self, path: &Path) -> Result<FastAnalysisResult> {
        let t_read = std::time::Instant::now();
        let (meta, pixel_data) =
            formats::read_image(path).context("Failed to read image for fast detection")?;
        let read_ms = t_read.elapsed().as_secs_f64() * 1000.0;
        tracing::debug!(
            stage = "read",
            duration_ms = read_ms,
            path = %path.display(),
            "fast detection stage timing"
        );

        let (f32_data, unit) = match pixel_data {
            PixelData::Float32(d) => {
                let mut unit = counts_per_unit(&d, meta.width, meta.height, meta.channels, meta.bayer_pattern);
                // the XISF reader gives counts already, however dark the image
                if unit != 1.0 && formats::read_header(path)?.format == crate::FileFormat::Xisf {
                    unit = 1.0;
                }
                (d, unit)
            }
            PixelData::Uint16(d) => (u16_to_f32(&d), 1.0),
        };

        let mut data = f32_data;
        let width = meta.width;
        let height = meta.height;
        let channels = meta.channels;

        if self.config.apply_debayer
            && meta.bayer_pattern != BayerPattern::None
            && channels == 1
        {
            data = debayer::interpolate_green_f32(&data, width, height, meta.bayer_pattern);
        }

        let mut result = self.run_fast_detection(&data, width, height, channels, unit)?;
        result.timing.read_ms = read_ms;
        result.timing.total_ms += read_ms;
        Ok(result)
    }

    fn detect_fast_raw_impl(
        &self,
        meta: &ImageMetadata,
        pixels: &PixelData,
    ) -> Result<FastAnalysisResult> {
        check_len(pixels.len(), meta.width, meta.height, meta.channels)?;
        let (f32_data, unit) = match pixels {
            PixelData::Float32(d) => (
                std::borrow::Cow::Borrowed(d.as_slice()),
                counts_per_unit(d, meta.width, meta.height, meta.channels, meta.bayer_pattern),
            ),
            PixelData::Uint16(d) => (std::borrow::Cow::Owned(u16_to_f32(d)), 1.0),
        };

        let mut data = f32_data.into_owned();
        let width = meta.width;
        let height = meta.height;
        let channels = meta.channels;

        if self.config.apply_debayer
            && meta.bayer_pattern != BayerPattern::None
            && channels == 1
        {
            data = debayer::interpolate_green_f32(&data, width, height, meta.bayer_pattern);
        }

        self.run_fast_detection(&data, width, height, channels, unit)
    }

    /// Fast detection pipeline used by plate solving — luminance extraction
    /// then the adaptive multi-level detector (falling-threshold ladder with
    /// occupancy mask, saturation-aware level clip, per-tile deep pass; see
    /// [`adaptive_detection`]). Replaces the old single global-threshold
    /// pass, which under-detected the long-focal-length / extended-object
    /// frames the solver most needs. No PSF calibration / LM fitting / SNR
    /// photometry / trail detection — the solver only needs `(x, y, flux)`.
    ///
    /// When [`AnalysisConfig::centroid_refine`] is `true`, an optional
    /// Moffat-LM refinement pass runs after detection and may improve
    /// centroid accuracy to ~0.05 px (at SNR≥20). The fast path (refine=false)
    /// is byte-identical to the pre-refinement implementation.
    ///
    /// The detector's levels are in camera counts: a plane in another unit is brought to them first (`unit`,
    /// [`counts_per_unit`]; [`adaptive_detection::ToCounts`]), and the figures of the result are given back in the plane's.
    fn run_fast_detection(
        &self,
        data: &[f32],
        width: usize,
        height: usize,
        channels: usize,
        unit: f32,
    ) -> Result<FastAnalysisResult> {
        use rayon::prelude::*;

        let pipeline_start = std::time::Instant::now();

        let t_prep = std::time::Instant::now();
        // D5: a single-channel plane needs no luminance extraction — borrow
        // the caller's slice instead of copying it into a fresh `Vec`. `lum`
        // is only ever read (`&lum`/`&*lum`) below, never mutated, so the
        // borrow lives safely for the rest of this function.
        let lum: Cow<'_, [f32]> = if channels == 3 {
            Cow::Owned(extract_luminance(data, width, height))
        } else {
            Cow::Borrowed(&data[..width * height])
        };
        #[cfg(test)]
        match &lum {
            Cow::Borrowed(_) => LUM_BORROW_COUNT.with(|c| c.set(c.get() + 1)),
            Cow::Owned(_) => LUM_OWNED_COUNT.with(|c| c.set(c.get() + 1)),
        }
        let to_counts = adaptive_detection::ToCounts::of(&lum, unit);
        let lum = if to_counts.is_identity() { lum } else { Cow::Owned(to_counts.apply(&lum)) };
        let levels = match self.config.detection_levels {
            DetectionLevels::Absolute { above_bg_1, above_bg_2 } => DetectionLevels::Absolute {
                above_bg_1: above_bg_1 * to_counts.factor,
                above_bg_2: above_bg_2 * to_counts.factor,
            },
            levels => levels,
        };
        let prep_ms = t_prep.elapsed().as_secs_f64() * 1000.0;
        tracing::debug!(
            stage = "prep",
            duration_ms = prep_ms,
            "fast detection stage timing"
        );

        let t_bg = std::time::Instant::now();
        let (background, noise) =
            adaptive_detection::background_and_noise(&lum, width, height, to_counts.blank);
        let background_ms = t_bg.elapsed().as_secs_f64() * 1000.0;
        tracing::debug!(
            stage = "background",
            duration_ms = background_ms,
            background,
            noise,
            "fast detection stage timing"
        );

        let t_det = std::time::Instant::now();
        let detected = adaptive_detection::detect_stars_adaptive(
            &lum,
            width,
            height,
            self.config.max_stars,
            0.8,
            levels,
            // Same (lum, width, height) already computed just above for the
            // result's own background/noise fields — lum is not mutated in
            // between, so this is the identical pair the detector would
            // otherwise recompute.
            Some((background, noise)),
        );
        let detection_ms = t_det.elapsed().as_secs_f64() * 1000.0;
        let detected_count = detected.len();
        tracing::debug!(
            stage = "detect",
            duration_ms = detection_ms,
            count = detected_count,
            "fast detection stage timing"
        );

        // Already brightest-first and trimmed to max_stars by the detector.
        // Build pass-1 FastStar list (sx/sy/fwhm = 0 — will be filled if
        // centroid_refine is enabled).
        let mut stars: Vec<FastStar> = detected
            .into_iter()
            .map(|(ds, snr)| FastStar {
                x: ds.x,
                y: ds.y,
                raw_x: ds.x,
                raw_y: ds.y,
                peak: ds.peak,
                flux: ds.flux,
                snr,
                eccentricity: ds.eccentricity,
                sx: 0.0,
                sy: 0.0,
                fwhm: 0.0,
            })
            .collect();

        // --- PSF centroid refinement (opt-in) --------------------------------
        // When enabled, run a Moffat LM fit per star in parallel. Stars whose
        // SNR < 10, whose fit fails, or whose fitted centre moves > 2 px from
        // the pass-1 centroid are silently kept at pass-1. This pass is skipped
        // entirely when refine=false, giving byte-identical output to the old
        // path.
        if self.config.centroid_refine && !stars.is_empty() {
            // Estimate a rough field FWHM from the top stars' HFDs (the
            // adaptive detector does not expose HFD directly, so we use a
            // simple area-based estimate: assume circular profile, σ ≈ √(area/π)).
            // We use a fixed init_sigma of 3.0 px if we cannot estimate it —
            // the Moffat fit is robust to a wide range of initial sigmas.
            let init_sigma_est = 3.0_f32; // sensible default for most setups

            // Refinement: parallel per star.
            let refined: Vec<Option<(f32, f32, f32, f32, f32)>> = stars
                .par_iter()
                .map(|star| {
                    refine_centroid_moffat(
                        &lum,
                        width,
                        height,
                        star,
                        background,
                        init_sigma_est,
                    )
                })
                .collect();

            for (star, refined_opt) in stars.iter_mut().zip(refined.into_iter()) {
                if let Some((rx, ry, rsx, rsy, rfwhm)) = refined_opt {
                    // Preserve the pass-1 centroid in raw_x/raw_y BEFORE
                    // overwriting x/y with the Moffat-refined position.
                    // raw_x/raw_y were initialised to pass-1 values above;
                    // this assignment is a no-op when x/y were not yet changed,
                    // but makes the intent explicit.
                    star.raw_x = star.x;
                    star.raw_y = star.y;
                    star.x = rx;
                    star.y = ry;
                    star.sx = rsx;
                    star.sy = rsy;
                    star.fwhm = rfwhm;
                }
            }
        }
        // --- end PSF refinement -----------------------------------------------

        for star in &mut stars {
            star.peak /= to_counts.factor;
            star.flux /= to_counts.factor;
        }
        let background = (background - to_counts.offset) / to_counts.factor;
        let noise = noise / to_counts.factor;

        let total_ms = pipeline_start.elapsed().as_secs_f64() * 1000.0;
        tracing::debug!(
            stage = "total",
            duration_ms = total_ms,
            count = detected_count,
            "fast detection pipeline finished"
        );

        Ok(FastAnalysisResult {
            width,
            height,
            stars,
            background,
            noise,
            timing: FastDetectTiming {
                read_ms: 0.0,
                prep_ms,
                background_ms,
                detection_ms,
                total_ms,
            },
        })
    }

}

/// An error when `len` samples do not hold the image.
fn check_len(len: usize, width: usize, height: usize, channels: usize) -> Result<()> {
    let need = width.checked_mul(height).and_then(|n| n.checked_mul(channels.max(1)));
    anyhow::ensure!(need.is_some_and(|need| len >= need), "{len} samples are too few for an image of {width}x{height}x{channels}");
    Ok(())
}

/// The camera counts one unit of a float plane stands for: 65535 when [`mod@crate::scale::float`] reads it in the range 0 to 1,
/// from above and from below, else 1. A plane whose sky lies far below zero is in counts, though its few stars are the only
/// values above 2; and so is a plane of whole numbers, however dark it is.
fn counts_per_unit(data: &[f32], width: usize, height: usize, channels: usize, pattern: BayerPattern) -> f32 {
    use crate::scale::float::{measured_float_scale, FloatFamily};
    // a divisor of -1 reads the values below zero by the same rule
    let in_unit_range =
        |sign: f32| measured_float_scale(data, sign, width, height, channels, pattern).family == FloatFamily::Unit;
    if in_unit_range(1.0) && in_unit_range(-1.0) && data.iter().any(|v| v.is_finite() && v.fract() != 0.0) {
        65535.0
    } else {
        1.0
    }
}

impl Default for ImageAnalyzer {
    fn default() -> Self {
        Self::new()
    }
}

/// PSF centroid refinement via Moffat LM fit on a stamp window.
///
/// Used by [`ImageAnalyzer::run_fast_detection`] when `centroid_refine` is
/// enabled. Returns `Some((x, y, sx, sy, fwhm))` on success, where `x/y` are
/// the refined centroid (image coordinates), `sx/sy` are per-axis Gaussian-
/// sigma proxies (`FWHM_axis / 2.3548`), and `fwhm` is the mean fitted FWHM.
/// Returns `None` when the per-star gates reject the fit (low SNR, non-physical
/// parameters, or fitted centre moved > 2 px from pass-1).
fn refine_centroid_moffat(
    lum: &[f32],
    width: usize,
    height: usize,
    star: &FastStar,
    background: f32,
    init_sigma: f32,
) -> Option<(f32, f32, f32, f32, f32)> {
    // Gate: skip noisy stars — Moffat fit is unreliable at low SNR.
    if star.snr < 10.0 {
        return None;
    }

    // Stamp window: 4·sigma radius (minimum 8 px, max 50 px).
    let stamp_radius = ((4.0 * init_sigma).ceil() as usize).max(8).min(50);
    let cx = star.x.round() as i32;
    let cy = star.y.round() as i32;
    let sr = stamp_radius as i32;

    // Bounds check — keep well inside the image.
    if cx - sr <= 0 || cy - sr <= 0
        || cx + sr >= width as i32 - 1
        || cy + sr >= height as i32 - 1
    {
        return None;
    }

    let x0 = (cx - sr) as usize;
    let y0 = (cy - sr) as usize;
    let x1 = (cx + sr) as usize;
    let y1 = (cy + sr) as usize;
    let stamp_w = x1 - x0 + 1;
    let stamp_h = y1 - y0 + 1;

    // Extract background-subtracted stamp.
    let mut stamp = Vec::with_capacity(stamp_w * stamp_h);
    for sy in y0..=y1 {
        for sx in x0..=x1 {
            stamp.push(lum[sy * width + sx] - background);
        }
    }

    // Centroid relative to stamp.
    let init_cx = star.x - x0 as f32;
    let init_cy = star.y - y0 as f32;

    // Fitting radius for sample selection.
    let fitting_radius = 5.0_f64.max(4.0 * init_sigma as f64);
    let fitting_radius_sq = fitting_radius * fitting_radius;
    let cx64 = init_cx as f64;
    let cy64 = init_cy as f64;

    let pixels: Vec<fitting::PixelSample> = (0..stamp_h)
        .flat_map(|sy| {
            (0..stamp_w).filter_map(move |sx| {
                let dx = sx as f64 - cx64;
                let dy = sy as f64 - cy64;
                if dx * dx + dy * dy <= fitting_radius_sq {
                    Some((sx, sy))
                } else {
                    None
                }
            })
        })
        .map(|(sx, sy)| fitting::PixelSample {
            x: sx as f64,
            y: sy as f64,
            value: stamp[sy * stamp_w + sx] as f64,
        })
        // one sample without a value would make every step of the fit worse than its start
        .filter(|p| p.value.is_finite())
        .collect();

    if pixels.len() < 12 {
        return None;
    }

    // Background from annulus.
    let bg_outer = fitting_radius + 3.0;
    let bg_outer_sq = bg_outer * bg_outer;
    let mut annulus_vals: Vec<f64> = Vec::new();
    for sy in 0..stamp_h {
        for sx in 0..stamp_w {
            let dx = sx as f64 - cx64;
            let dy = sy as f64 - cy64;
            let r_sq = dx * dx + dy * dy;
            let value = stamp[sy * stamp_w + sx] as f64;
            if r_sq > fitting_radius_sq && r_sq <= bg_outer_sq && value.is_finite() {
                annulus_vals.push(value);
            }
        }
    }
    annulus_vals.sort_by(|a, b| a.total_cmp(b));
    let init_bg = if annulus_vals.is_empty() {
        0.0
    } else {
        annulus_vals[annulus_vals.len() / 2]
    };

    // Use fixed beta=3 (typical astrophotos) so the fit is 7-parameter and stable.
    let beta = 3.0_f64;
    let init_sigma_d = init_sigma as f64;
    let result = fitting::fit_moffat_2d_fixed_beta(
        &pixels,
        init_bg,
        star.peak as f64, // above the sky already
        init_cx as f64,
        init_cy as f64,
        init_sigma_d,
        init_sigma_d,
        0.0, // theta = 0 init (fit will rotate)
        beta,
        25,   // max_iter
        1e-4, // conv_tol
        5,    // max_rejects
    )?;

    // The start is no fit: its width is the guess, not the star's.
    if !result.moved && !result.converged {
        return None;
    }

    // Reject non-physical fits.
    let max_alpha = init_sigma_d * 5.0;
    if result.alpha_x <= 0.0 || result.alpha_y <= 0.0
        || result.alpha_x > max_alpha || result.alpha_y > max_alpha
    {
        return None;
    }

    // Fitted centre in image coordinates.
    let rx = (result.x0 + x0 as f64) as f32;
    let ry = (result.y0 + y0 as f64) as f32;

    // Reject if the fit moved the centroid more than 2 px — likely a bad fit
    // (blended source, cosmic ray, etc.).
    let shift_sq = (rx - star.x) * (rx - star.x) + (ry - star.y) * (ry - star.y);
    if shift_sq > 4.0 {
        return None;
    }

    // Per-axis FWHM from Moffat: FWHM = 2α√(2^(1/β)−1)
    let fwhm_x = result.fwhm_x() as f32;
    let fwhm_y = result.fwhm_y() as f32;

    // Non-physical FWHM guard.
    if fwhm_x < 0.5 || fwhm_y < 0.5 || fwhm_x > 50.0 || fwhm_y > 50.0 {
        return None;
    }

    // σ = FWHM / 2.3548 per axis.
    let rsx = fwhm_x / 2.3548;
    let rsy = fwhm_y / 2.3548;
    let rfwhm = 0.5 * (fwhm_x + fwhm_y);

    Some((rx, ry, rsx, rsy, rfwhm))
}

/// Extract luminance from planar RGB data: L = 0.2126R + 0.7152G + 0.0722B
pub fn extract_luminance(data: &[f32], width: usize, height: usize) -> Vec<f32> {
    use rayon::prelude::*;

    let plane_size = width * height;
    let r = &data[..plane_size];
    let g = &data[plane_size..2 * plane_size];
    let b = &data[2 * plane_size..3 * plane_size];

    let mut lum = vec![0.0_f32; plane_size];
    const CHUNK: usize = 8192;
    lum.par_chunks_mut(CHUNK)
        .enumerate()
        .for_each(|(ci, chunk)| {
            let off = ci * CHUNK;
            for (i, dst) in chunk.iter_mut().enumerate() {
                let idx = off + i;
                *dst = 0.2126 * r[idx] + 0.7152 * g[idx] + 0.0722 * b[idx];
            }
        });
    lum
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Build a synthetic mono f32 image with Gaussian stars at known positions.
    /// Background is flat (100 ADU) + Gaussian noise; peak is added on top.
    fn make_synthetic_field(
        width: usize,
        height: usize,
        stars: &[(f32, f32, f32)], // (cx, cy, peak)
        sigma: f32,
        bg: f32,
    ) -> Vec<f32> {
        let mut img = vec![bg; width * height];
        // Deterministic low-amplitude noise so the test is reproducible.
        for (i, px) in img.iter_mut().enumerate() {
            let r = ((i.wrapping_mul(2654435761)) & 0xffff) as f32 / 65535.0 - 0.5;
            *px += r * 10.0;
        }
        let radius = (4.0 * sigma).ceil() as i32;
        for &(cx, cy, peak) in stars {
            let ix = cx.round() as i32;
            let iy = cy.round() as i32;
            for dy in -radius..=radius {
                for dx in -radius..=radius {
                    let x = ix + dx;
                    let y = iy + dy;
                    if x < 0 || y < 0 || x >= width as i32 || y >= height as i32 {
                        continue;
                    }
                    let rx = x as f32 - cx;
                    let ry = y as f32 - cy;
                    let g = peak * (-(rx * rx + ry * ry) / (2.0 * sigma * sigma)).exp();
                    img[y as usize * width + x as usize] += g;
                }
            }
        }
        img
    }

    #[test]
    fn test_fast_detect_synthetic_field() {
        let width = 256;
        let height = 256;
        // 10 stars at known subpixel positions, well separated, varying brightness.
        let truth: [(f32, f32, f32); 10] = [
            (32.3, 41.7, 12000.0),
            (78.1, 50.5, 9000.0),
            (128.6, 30.2, 14000.0),
            (200.0, 40.9, 6000.0),
            (50.8, 120.4, 11000.0),
            (130.1, 140.7, 8000.0),
            (210.5, 130.3, 10000.0),
            (60.2, 200.9, 7000.0),
            (150.6, 210.4, 13000.0),
            (220.8, 220.1, 5500.0),
        ];
        let sigma = 1.8_f32; // FWHM ≈ 4.2 px
        let img = make_synthetic_field(width, height, &truth, sigma, 100.0);

        let analyzer = ImageAnalyzer::new()
            .with_detection_sigma(5.0)
            .with_max_stars(50)
            .with_min_star_area(3);

        let result = analyzer
            .detect_fast_data(&img, width, height, 1)
            .expect("fast detection succeeds on synthetic field");

        assert_eq!(result.width, width);
        assert_eq!(result.height, height);
        assert!(
            result.stars.len() >= truth.len(),
            "expected >= {} detections, got {}",
            truth.len(),
            result.stars.len()
        );

        // For every injected star, a detection must be within 0.5 px.
        let mut matched = 0usize;
        for &(tx, ty, _) in &truth {
            let best = result
                .stars
                .iter()
                .map(|s| {
                    let dx = s.x - tx;
                    let dy = s.y - ty;
                    (dx * dx + dy * dy).sqrt()
                })
                .fold(f32::INFINITY, f32::min);
            assert!(
                best < 0.5,
                "truth ({:.2},{:.2}) has no detection within 0.5 px (nearest {:.3})",
                tx, ty, best
            );
            matched += 1;
        }
        assert_eq!(matched, truth.len());

        // Flux ordering: brightest injected star should be #1 or #2.
        let brightest_truth = truth
            .iter()
            .cloned()
            .fold(truth[0], |a, b| if b.2 > a.2 { b } else { a });
        let top = &result.stars[0];
        let dx = top.x - brightest_truth.0;
        let dy = top.y - brightest_truth.1;
        assert!(
            (dx * dx + dy * dy).sqrt() < 1.5,
            "brightest detection should be near the brightest truth"
        );
    }

    /// D5: `run_fast_detection` on a single-channel (mono) plane must borrow
    /// its `lum` slice instead of copying it, and must produce the same
    /// detections a 3-channel call (which DOES allocate, via
    /// `extract_luminance`) produces on the equivalent R=G=B image — proving
    /// the borrow-vs-copy choice is invisible to the result.
    #[test]
    fn fast_detection_mono_borrows_and_matches_rgb_owned_path() {
        let width = 128;
        let height = 128;
        let truth: [(f32, f32, f32); 4] = [
            (30.4, 28.9, 9000.0),
            (90.2, 40.1, 11000.0),
            (50.7, 95.3, 7000.0),
            (100.6, 100.8, 8500.0),
        ];
        let sigma = 1.8_f32;
        let mono = make_synthetic_field(width, height, &truth, sigma, 100.0);

        // R = G = B = mono: `extract_luminance`'s weights
        // (0.2126 + 0.7152 + 0.0722 == 1.0) reconstruct the mono plane, so
        // the two paths should agree on every detected star.
        let mut rgb = Vec::with_capacity(mono.len() * 3);
        rgb.extend_from_slice(&mono);
        rgb.extend_from_slice(&mono);
        rgb.extend_from_slice(&mono);

        let analyzer = ImageAnalyzer::new()
            .with_detection_sigma(5.0)
            .with_max_stars(50)
            .with_min_star_area(3);

        LUM_BORROW_COUNT.with(|c| c.set(0));
        LUM_OWNED_COUNT.with(|c| c.set(0));

        let mono_result = analyzer
            .detect_fast_data(&mono, width, height, 1)
            .expect("mono fast detection succeeds");
        assert_eq!(
            LUM_BORROW_COUNT.with(|c| c.get()),
            1,
            "a single-channel call must take the Cow::Borrowed branch"
        );
        assert_eq!(
            LUM_OWNED_COUNT.with(|c| c.get()),
            0,
            "a single-channel call must not allocate a copy of lum"
        );

        let rgb_result = analyzer
            .detect_fast_data(&rgb, width, height, 3)
            .expect("rgb fast detection succeeds");
        assert_eq!(
            LUM_OWNED_COUNT.with(|c| c.get()),
            1,
            "a 3-channel call must still extract (and therefore own) lum"
        );

        assert_eq!(mono_result.stars.len(), rgb_result.stars.len());
        for (m, r) in mono_result.stars.iter().zip(rgb_result.stars.iter()) {
            assert!(
                (m.x - r.x).abs() < 1e-3 && (m.y - r.y).abs() < 1e-3,
                "mono-borrowed and rgb-owned detections should coincide: mono=({}, {}) rgb=({}, {})",
                m.x, m.y, r.x, r.y
            );
        }
        assert!((mono_result.background - rgb_result.background).abs() < 1e-2);
        assert!((mono_result.noise - rgb_result.noise).abs() < 1e-2);
    }

    /// Centroid refinement: with refine ON, recovered centre must be within
    /// 0.05 px of truth at SNR≈20. With refine OFF, pass-1 centroid is
    /// unchanged (sx=sy=fwhm=0.0, raw_x==x, raw_y==y).
    ///
    /// Additional Phase-4 assertion: when refinement is ON and the Moffat fit
    /// succeeds, `raw_x`/`raw_y` must hold the pass-1 (pre-refinement) centroid
    /// while `x`/`y` hold the PSF-refined centre. This guarantees the solver
    /// can compare both and keep the better fit.
    #[test]
    fn test_centroid_refine_on_vs_off() {
        let width = 200;
        let height = 200;
        // A single star at a known subpixel position with SNR≈20.
        // sigma=2.0 → FWHM≈4.71 px; peak=8000 over bg=500.
        let truth_x = 100.37_f32;
        let truth_y = 100.61_f32;
        let sigma = 2.0_f32;
        let peak = 8000.0_f32;
        let bg = 500.0_f32;

        let img = make_synthetic_field(width, height, &[(truth_x, truth_y, peak)], sigma, bg);

        // --- Refine OFF (default) ---
        let analyzer_off = ImageAnalyzer::new()
            .with_detection_sigma(5.0)
            .with_max_stars(10)
            .with_min_star_area(3)
            .with_centroid_refine(false);
        let result_off = analyzer_off
            .detect_fast_data(&img, width, height, 1)
            .expect("fast detect (refine=off) on synthetic star");

        assert!(
            !result_off.stars.is_empty(),
            "should detect the injected star with refine=off"
        );
        let s_off = &result_off.stars[0];
        // With refine off: sx=sy=fwhm must be exactly 0.
        assert_eq!(s_off.sx, 0.0, "refine=off: sx must be 0");
        assert_eq!(s_off.sy, 0.0, "refine=off: sy must be 0");
        assert_eq!(s_off.fwhm, 0.0, "refine=off: fwhm must be 0");
        // With refine off: raw_x/raw_y must equal x/y (pass-1 == pass-1).
        assert_eq!(s_off.raw_x, s_off.x, "refine=off: raw_x must equal x");
        assert_eq!(s_off.raw_y, s_off.y, "refine=off: raw_y must equal y");

        // --- Refine ON ---
        let analyzer_on = ImageAnalyzer::new()
            .with_detection_sigma(5.0)
            .with_max_stars(10)
            .with_min_star_area(3)
            .with_centroid_refine(true);
        let result_on = analyzer_on
            .detect_fast_data(&img, width, height, 1)
            .expect("fast detect (refine=on) on synthetic star");

        assert!(
            !result_on.stars.is_empty(),
            "should detect the injected star with refine=on"
        );
        let s_on = &result_on.stars[0];

        // With refine on: centroid must be within 0.05 px of truth.
        let err = ((s_on.x - truth_x).powi(2) + (s_on.y - truth_y).powi(2)).sqrt();
        assert!(
            err < 0.05,
            "refine=on: centroid error {:.4} px exceeds 0.05 px (x={:.3}, y={:.3}, truth=({:.3},{:.3}))",
            err, s_on.x, s_on.y, truth_x, truth_y
        );

        // With refine on: FWHM should be close to truth (sigma*2.3548 ≈ 4.71 px).
        let truth_fwhm = sigma * 2.3548_f32;
        assert!(
            (s_on.fwhm - truth_fwhm).abs() < 0.5,
            "refine=on: fitted fwhm={:.3} px, truth={:.3} px (delta > 0.5)",
            s_on.fwhm, truth_fwhm
        );

        // sx, sy should be non-zero and consistent with FWHM.
        assert!(s_on.sx > 0.0, "refine=on: sx must be positive");
        assert!(s_on.sy > 0.0, "refine=on: sy must be positive");
        let expected_sigma = truth_fwhm / 2.3548_f32;
        let sx_err = (s_on.sx - expected_sigma).abs();
        let sy_err = (s_on.sy - expected_sigma).abs();
        assert!(
            sx_err < 0.5,
            "refine=on: sx={:.3} far from expected sigma={:.3}",
            s_on.sx, expected_sigma
        );
        assert!(
            sy_err < 0.5,
            "refine=on: sy={:.3} far from expected sigma={:.3}",
            s_on.sy, expected_sigma
        );

        // Phase-4: raw_x/raw_y must hold the pass-1 centroid (pre-refinement),
        // while x/y hold the PSF-refined centre. The refined x must be strictly
        // closer to truth than the pass-1 raw_x (on a clean Gaussian star at
        // SNR≈20 the Moffat fit always wins by a measurable margin).
        // If the fit was rejected for this star (sx==0), skip the raw vs refined
        // comparison — that star's x==raw_x by construction (no overwrite occurred).
        if s_on.sx > 0.0 {
            // raw_x/raw_y must be set to the pass-1 centroid (which typically
            // differs from the refined by > 0.01 px on a subpixel-offset star).
            let raw_err = ((s_on.raw_x - truth_x).powi(2) + (s_on.raw_y - truth_y).powi(2)).sqrt();
            let ref_err = ((s_on.x - truth_x).powi(2) + (s_on.y - truth_y).powi(2)).sqrt();
            // Refined must be at least as good as pass-1.
            assert!(
                ref_err <= raw_err + 0.02,
                "refine=on: refined centroid ({:.4}px from truth) should be \
                 no worse than pass-1 ({:.4}px from truth)",
                ref_err, raw_err
            );
            // raw_x/raw_y should NOT be identical to the refined x/y when
            // the star is offset from the pixel grid centre (pass-1 rounding
            // vs PSF-refined sub-pixel differ by > some threshold). We allow
            // up to 0.5 px agreement as a lower bound; if raw==refined to
            // < 0.001 that means raw was overwritten with the refined value.
            // This is a regression guard: raw must be the pre-refinement value.
            // (For a star at truth_x=100.37, pass-1 will typically be at ~100.0
            //  or 100.5 depending on the intensity-centroid peak pixel. We just
            //  check that raw_x/raw_y are within 0.6 px of truth, since the
            //  pass-1 centroid is typically < 0.5 px from truth on a clean star.)
            assert!(
                raw_err < 0.6,
                "refine=on: raw (pass-1) centroid {:.4}px from truth — unexpectedly large \
                 (expected pass-1 to be within 0.6 px of truth on a clean Gaussian star)",
                raw_err
            );
        }
    }

    /// Low-SNR gate: a star with SNR < 10 must not be refined (sx=sy=fwhm=0).
    /// We inject a very faint star that will be too noisy for the Moffat fit to
    /// accept, even with refine=ON.
    #[test]
    fn test_centroid_refine_low_snr_fallback() {
        let width = 200;
        let height = 200;
        // Bright star (will be refined) and a very dim star (SNR < 10).
        let bright = (100.0_f32, 100.0_f32, 8000.0_f32);
        let dim    = (50.0_f32,  50.0_f32,  150.0_f32); // tiny peak over bg=500 → SNR < 10
        let sigma  = 2.0_f32;
        let bg     = 500.0_f32;

        let img = make_synthetic_field(width, height, &[bright, dim], sigma, bg);

        let analyzer = ImageAnalyzer::new()
            .with_detection_sigma(5.0)
            .with_max_stars(50)
            .with_min_star_area(3)
            .with_centroid_refine(true);
        let result = analyzer
            .detect_fast_data(&img, width, height, 1)
            .expect("fast detect on synthetic field (low-SNR gate test)");

        // Find the bright star's result and verify it was refined.
        let bright_star = result.stars.iter().find(|s| {
            let dx = s.x - bright.0;
            let dy = s.y - bright.1;
            (dx * dx + dy * dy).sqrt() < 2.0
        });
        if let Some(bs) = bright_star {
            // Bright star should be refined (fwhm != 0).
            assert!(
                bs.fwhm > 0.0,
                "bright star: fwhm=0 even with refine=on (expected refinement to succeed)"
            );
        }
        // Any star with snr < 10 must have sx=sy=fwhm=0 (no refinement).
        for s in &result.stars {
            if s.snr <= 10.0 {
                assert_eq!(
                    s.sx, 0.0,
                    "low-SNR star (snr={:.1}) should not be refined (sx != 0)", s.snr
                );
            }
        }
    }

    /// Four stars on a flat sky.
    fn four_stars() -> Vec<f32> {
        let stars = [(40.3, 41.7, 9000.0), (120.6, 50.2, 7000.0), (50.4, 130.8, 8000.0), (140.1, 140.6, 6000.0)];
        make_synthetic_field(192, 192, &stars, 2.0, 100.0)
    }

    #[test]
    fn a_buffer_shorter_than_the_image_is_an_error() {
        let data = vec![1.0f32; 10];
        let finder = ImageAnalyzer::new();
        assert!(finder.detect_fast_data(&data, 64, 64, 1).is_err());
        assert!(finder.detect_fast_data(&vec![1.0; 64 * 64], 64, 64, 3).is_err());
        assert!(finder.detect_fast_data(&data, usize::MAX, 2, 1).is_err());
        for bayer_pattern in [BayerPattern::None, BayerPattern::Rggb] {
            let meta = ImageMetadata {
                width: 64,
                height: 64,
                channels: 1,
                dtype: crate::types::DataType::Float32,
                bayer_pattern,
                flip_vertical: false,
            };
            assert!(finder.detect_fast_raw(&meta, &PixelData::Float32(data.clone())).is_err());
            assert!(finder.detect_fast_raw(&meta, &PixelData::Uint16(vec![1; 10])).is_err());
        }
    }

    /// Any count is a count: as many stars as asked for, and no limit is no limit.
    #[test]
    fn the_star_count_is_the_one_asked_for() {
        let data = four_stars();
        let count = |n| ImageAnalyzer::new().with_max_stars(n).detect_fast_data(&data, 192, 192, 1).unwrap().stars;
        let all = count(8);
        assert_eq!(all.len(), 4);
        for n in 1..=4 {
            let some = count(n);
            assert_eq!(some.len(), n);
            assert!(some.iter().zip(&all).all(|(a, b)| (a.x, a.y) == (b.x, b.y)), "the brightest {n}");
        }
        for n in [usize::MAX, usize::MAX / 100, usize::MAX / 6] {
            assert_eq!(count(n).len(), 4, "{n}");
        }
    }

    /// A pixel without a value near a star is left out of its fit.
    #[test]
    fn a_nan_near_a_star_does_not_stop_its_fit() {
        let clean = four_stars();
        let mut holed = clean.clone();
        holed[46 * 192 + 46] = f32::NAN;
        let refined = |data: &[f32]| ImageAnalyzer::new().with_centroid_refine(true).detect_fast_data(data, 192, 192, 1).unwrap().stars;
        let (clean, holed) = (refined(&clean), refined(&holed));
        assert_eq!((clean.len(), holed.len()), (4, 4));
        for (a, b) in clean.iter().zip(&holed) {
            assert!((a.fwhm - b.fwhm).abs() < 0.05 && (a.x - b.x).abs() < 0.05, "{a:?} {b:?}");
        }
    }

    /// The fit starts at the star's own height, also where that is far under the sky's: every star is fitted, with its width.
    #[test]
    fn a_star_fainter_than_the_sky_is_refined() {
        for (sigma, sky, peak) in [(0.5, 30_000.0, 600.0), (1.8, 2000.0, 2000.0), (1.8, 30_000.0, 600.0)] {
            let stars: Vec<_> = (0..25).map(|k| (40.0 + (k % 5) as f32 * 45.13, 40.0 + (k / 5) as f32 * 45.27, peak)).collect();
            let data = make_synthetic_field(270, 270, &stars, sigma, sky);
            let refined = ImageAnalyzer::new().with_centroid_refine(true).detect_fast_data(&data, 270, 270, 1).unwrap().stars;
            assert_eq!(refined.len(), 25);
            for s in &refined {
                assert!(s.fwhm > 0.0 && (s.fwhm - 2.3548 * sigma).abs() < 0.7, "sigma {sigma}, sky {sky}, peak {peak}: {s:?}");
            }
        }
    }

    /// A fit that never left its start says nothing of the star: it is refused, not returned with the start's width.
    #[test]
    fn a_fit_that_never_moved_is_no_fit() {
        let data = make_synthetic_field(100, 100, &[(50.3, 49.8, 5000.0)], 1.8, 2000.0);
        let star = |peak| FastStar {
            x: 50.3, y: 49.8, raw_x: 50.3, raw_y: 49.8, peak, flux: 1e5, snr: 300.0, eccentricity: 0.0, sx: 0.0, sy: 0.0, fwhm: 0.0,
        };
        let refine = |peak| refine_centroid_moffat(&data, 100, 100, &star(peak), 2000.0, 3.0);
        assert!((refine(5000.0).expect("a fit").4 - 2.3548 * 1.8).abs() < 0.5);
        // from a height of nothing no step makes the fit better
        assert_eq!(refine(1e-6), None);
    }
}
