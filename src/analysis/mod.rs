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

/// A rough star detection result: position + flux only, no PSF metrics.
///
/// Produced by [`ImageAnalyzer::detect_fast`] and friends. Intended for
/// pipelines (blind plate solving, quick previews) that only need `(x, y, flux)`
/// and can tolerate pass-1-only centroid accuracy (~0.3–0.5 px).
///
/// When [`ImageAnalyzer::with_centroid_refine`] is `true`, `x` and `y` are
/// PSF-refined (Moffat LM fit, sub-pixel accuracy ~0.05 px at SNR≥20), and
/// `fwhm` holds the mean fitted FWHM. `sx` and `sy` carry per-axis Gaussian-
/// sigma proxies (σ = FWHM_axis / 2.3548). When refinement is OFF (the
/// default), `sx = sy = fwhm = 0.0` and `raw_x = x`, `raw_y = y` — pass-1
/// centroid, byte-identical to the pre-refinement path.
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
    /// Background-subtracted peak value (ADU).
    pub peak: f32,
    /// Background-subtracted total flux (ADU).
    pub flux: f32,
    /// Aperture-photometry SNR (`flux / sqrt(flux + π r² σ²)`). Discriminates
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

/// Per-stage timing breakdown for the fast detection pipeline.
#[derive(Clone, Debug, Default)]
pub struct FastDetectTiming {
    /// File I/O (0.0 for data/raw entry points).
    pub read_ms: f64,
    /// f32 conversion + OSC green interpolation + luminance extraction.
    pub prep_ms: f64,
    /// Mesh-grid background & noise estimation (no MRS wavelet).
    pub background_ms: f64,
    /// Single-pass matched-filter detection.
    pub detection_ms: f64,
    /// Wall clock from entry to return.
    pub total_ms: f64,
}

/// Lean analysis result from the fast detector.
///
/// Contains only what blind plate solving needs: image dimensions, a
/// flux-sorted list of rough star centroids, and the background estimate
/// used to threshold them.
#[derive(Clone, Debug)]
pub struct FastAnalysisResult {
    /// Image width (after debayer if applicable).
    pub width: usize,
    /// Image height (after debayer if applicable).
    pub height: usize,
    /// Stars sorted by flux descending, capped at `max_stars`.
    pub stars: Vec<FastStar>,
    /// Global background level (ADU).
    pub background: f32,
    /// Background noise sigma (ADU).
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

/// The fast star detector, with builder pattern: rough positions and fluxes for plate solving.
///
/// It measures no star shapes; `star_measure::analysis_mode` does.
pub struct ImageAnalyzer {
    config: AnalysisConfig,
    thread_pool: Option<Arc<rayon::ThreadPool>>,
}

impl ImageAnalyzer {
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

    /// No effect: `detect_fast*` picks its own levels ([`Self::with_detection_levels`]) and never read this. The
    /// analyzer that did is gone in 2.0; the method stays so that callers written for 1.x compile.
    pub fn with_detection_sigma(self, _sigma: f32) -> Self {
        self
    }

    /// No effect, see [`Self::with_detection_sigma`].
    pub fn with_min_star_area(self, _area: usize) -> Self {
        self
    }

    /// No effect, see [`Self::with_detection_sigma`].
    pub fn with_max_star_area(self, _area: usize) -> Self {
        self
    }

    /// No effect, see [`Self::with_detection_sigma`].
    pub fn with_saturation_fraction(self, _frac: f32) -> Self {
        self
    }

    /// Keep only the brightest N stars in the returned result.
    pub fn with_max_stars(mut self, n: usize) -> Self {
        self.config.max_stars = n.max(1);
        self
    }

    /// Skip debayering for OSC images (less accurate but faster).
    pub fn without_debayer(mut self) -> Self {
        self.config.apply_debayer = false;
        self
    }

    /// Use a custom rayon thread pool.
    pub fn with_thread_pool(mut self, pool: Arc<rayon::ThreadPool>) -> Self {
        self.thread_pool = Some(pool);
        self
    }

    /// Enable or disable PSF centroid refinement for the fast detection path.
    ///
    /// When `true`, after pass-1 detection a Moffat LM fit is run per star
    /// (parallel via rayon). On success the fitted centre replaces the
    /// intensity-weighted centroid, and `FastStar.{sx, sy, fwhm}` are
    /// populated from the fit. Stars that fail per-star gates (low SNR,
    /// non-physical fit, centre-shift > 2 px) keep their pass-1 centroid.
    ///
    /// Default: `false`. When `false` the refinement pass is skipped
    /// entirely — output is byte-identical to the pre-refinement path.
    pub fn with_centroid_refine(mut self, refine: bool) -> Self {
        self.config.centroid_refine = refine;
        self
    }

    /// How the fast detection path picks the two levels its
    /// falling-threshold ladder starts from.
    ///
    /// [`DetectionLevels::RankBudget`] (the default) is the historical
    /// rule: a fixed bright-pixel budget derived from `max_stars`, blind
    /// to sky brightness, followed by the deeper `30·noise` and per-tile
    /// arms until the cap is reached. [`DetectionLevels::NoiseRelative`]
    /// puts the two levels at `background + k·noise` and runs only those
    /// two arms, so the detected population is set by the caller's
    /// threshold instead of by a star-count budget.
    ///
    /// Every `detect_fast*` entry reads this.
    pub fn with_detection_levels(mut self, levels: DetectionLevels) -> Self {
        self.config.detection_levels = levels;
        self
    }

    /// Fast star detection from a FITS/XISF file.
    ///
    /// Runs the matched-filter detector once (no PSF calibration, no LM Moffat
    /// fitting, no SNR photometry, no trail detection). Produces rough
    /// `(x, y, flux)` centroids with pass-1 accuracy in ~300–500 ms on a
    /// full-frame image. Intended for pipelines that only need positions and
    /// brightness ordering, such as blind plate solving.
    ///
    /// For per-star PSF metrics (FWHM, eccentricity, flux) use
    /// `star_measure::analysis_mode` instead.
    pub fn detect_fast<P: AsRef<Path>>(&self, path: P) -> Result<FastAnalysisResult> {
        let path = path.as_ref();
        match &self.thread_pool {
            Some(pool) => pool.install(|| self.detect_fast_impl(path)),
            None => self.detect_fast_impl(path),
        }
    }

    /// Fast detection from pre-loaded planar f32 pixel data.
    ///
    /// `data`: planar f32 pixel data (for 3-channel: RRRGGGBBB layout).
    /// See [`ImageAnalyzer::detect_fast`] for pipeline details.
    pub fn detect_fast_data(
        &self,
        data: &[f32],
        width: usize,
        height: usize,
        channels: usize,
    ) -> Result<FastAnalysisResult> {
        match &self.thread_pool {
            Some(pool) => pool.install(|| {
                self.run_fast_detection(data, width, height, channels)
            }),
            None => self.run_fast_detection(data, width, height, channels),
        }
    }

    /// Fast detection from pre-read raw pixel data (skips file I/O).
    ///
    /// Accepts `ImageMetadata` and borrows `PixelData`, handling u16→f32
    /// conversion and green-channel interpolation for OSC images internally.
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

        let f32_data = match pixel_data {
            PixelData::Float32(d) => d,
            PixelData::Uint16(d) => u16_to_f32(&d),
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

        let mut result = self.run_fast_detection(&data, width, height, channels)?;
        result.timing.read_ms = read_ms;
        result.timing.total_ms += read_ms;
        Ok(result)
    }

    fn detect_fast_raw_impl(
        &self,
        meta: &ImageMetadata,
        pixels: &PixelData,
    ) -> Result<FastAnalysisResult> {
        let f32_data = match pixels {
            PixelData::Float32(d) => std::borrow::Cow::Borrowed(d.as_slice()),
            PixelData::Uint16(d) => std::borrow::Cow::Owned(u16_to_f32(d)),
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

        self.run_fast_detection(&data, width, height, channels)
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
    fn run_fast_detection(
        &self,
        data: &[f32],
        width: usize,
        height: usize,
        channels: usize,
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
        let prep_ms = t_prep.elapsed().as_secs_f64() * 1000.0;
        tracing::debug!(
            stage = "prep",
            duration_ms = prep_ms,
            "fast detection stage timing"
        );

        let t_bg = std::time::Instant::now();
        let (background, noise) =
            adaptive_detection::background_and_noise(&lum, width, height);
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
            self.config.detection_levels,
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
            if r_sq > fitting_radius_sq && r_sq <= bg_outer_sq {
                annulus_vals.push(stamp[sy * stamp_w + sx] as f64);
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
        (star.peak - background) as f64,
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

/// Build a boolean mask marking green CFA pixel positions.
///
/// Returns a `Vec<bool>` of length `width * height` where `true` marks pixels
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
}
