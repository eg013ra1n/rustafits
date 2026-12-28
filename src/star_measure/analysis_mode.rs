//! Measure a frame read from a file and reduce it to its figures: the main entry of [`crate::star_measure`].
//!
//! Read the file with [`super::raw::read_measurement_frame`], measure it with [`measure_raw_frame`], and take the figures
//! from [`FrameSummary::from_measurement`]. A mono frame is measured as it is, a Bayer mosaic on its green sites, a colour
//! image on its green plane.
//!
//! Positions are in the row order of the file; [`super::raw::RawFrame::flip_vertical`] says that a display must flip them.
//!
//! What stays stable within a major version: the functions here and in [`super::raw`], and the fields of [`FrameOptions`]
//! and [`FrameSummary`]. Both are `#[non_exhaustive]`, so fields can be added. [`PlaneMeasurement`] is outside that promise,
//! like the other public items of `star_measure`.
//!
//! # Measuring your own list of positions
//!
//! [`measure_raw_frame_and_list`] makes the same measurement and then fits a list of positions the caller supplies, for
//! example catalogue stars. A position on a detected star takes that star's fit; any other is fitted once at its place. Two
//! callbacks steer it: the first builds the list from the measurement, the second may ask for a second round of fits and for
//! plain aperture sums. The list never changes the measurement: every figure is bit for bit the same with and without one.
//!
//! Whether a frame is trailed or defocused is not decided here: see [`super::verdict::judge`].
//!
//! # References
//!
//! - Horvitz, D. G., & Thompson, D. J. (1952). A generalization of sampling without replacement from a finite
//!   universe. *Journal of the American Statistical Association*, 47, 663. (The weights of the stars sampled under the star
//!   limit.)
//! - Howell, S. B. (1989). Two-dimensional aperture photometry: signal-to-noise ratio of point-source observations and
//!   optimal data-extraction techniques. *Publications of the Astronomical Society of the Pacific*, 101, 616. (The
//!   aperture SNR.)

// Athenaeum's test helper `site` as copied (port plan G-3): the clippy style lint it trips is allowed, not "fixed".
#![allow(clippy::manual_is_multiple_of)]

use std::borrow::Cow;
use std::sync::Arc;

use crate::star_measure::domain::covered_pixels;
use crate::star_measure::gain::GainSource;
use crate::star_measure::green::measure_green_sites;
use crate::star_measure::list::{measure_list, ListPlane, Prebuilt};
use crate::star_measure::raw::{RawFrame, RawPlanes};
use crate::star_measure::trail::trail_r_squared;
use crate::star_measure::{
    measure_plane, MeasureOptions, PixelNoise, PlaneMeasurement, RefusalCounts, StarFlags, DEFAULT_THRESHOLD,
};
#[cfg(test)]
use crate::star_measure::StarFit;

/// The default of [`FrameOptions::max_stars`].
pub const DEFAULT_STAR_LIMIT: usize = 1000;

/// The two settings of a measurement. Start from the default and set the fields.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct FrameOptions {
    /// Detection threshold in σ above the noise. Default 6; useful from 2 to 20.
    pub detection_threshold: f64,
    /// The star limit: how many voters the figures of the frame are read from. Default 1000; useful from 10 to 1 000 000.
    pub max_stars: usize,
}

impl Default for FrameOptions {
    /// 6.0 σ and the Analysis star limit, [`DEFAULT_STAR_LIMIT`] (1000).
    fn default() -> Self {
        FrameOptions {
            detection_threshold: DEFAULT_THRESHOLD,
            max_stars: DEFAULT_STAR_LIMIT,
        }
    }
}

/// Measure a frame: a mono one as it is, a Bayer mosaic on its green sites, a colour image on its green plane. The parallel
/// work runs on `pool`, or on rayon's global pool.
pub fn measure_raw_frame(
    frame: &RawFrame,
    opts: &FrameOptions,
    pool: Option<&Arc<rayon::ThreadPool>>,
) -> PlaneMeasurement {
    measure_covered(frame, opts, pool).0
}

/// The measurement, and the pixels it was read on where the image does not fill its canvas ([`covered_pixels`]).
///
/// A mono image that does not fill its canvas was moved onto it by a registration program: its pixels are
/// [`PixelNoise::Resampled`].
fn measure_covered(
    frame: &RawFrame,
    opts: &FrameOptions,
    pool: Option<&Arc<rayon::ThreadPool>>,
) -> (PlaneMeasurement, Option<Vec<bool>>) {
    let (w, h) = (frame.w, frame.h);
    let base = measure_options(frame, opts);
    let covered = |planes: &[Vec<f32>]| {
        // a frame that gave up its unmeasured planes has them empty
        let planes: Vec<&[f32]> = planes.iter().filter(|p| !p.is_empty()).map(Vec::as_slice).collect();
        covered_pixels(planes.len(), w, h, |p| Ok::<_, std::convert::Infallible>(Cow::Borrowed(planes[p])))
            .unwrap_or_else(|never| match never {})
    };
    match &frame.planes {
        RawPlanes::Mono(plane) => {
            let mask = covered(std::slice::from_ref(plane));
            let pixel_noise = if mask.is_some() { PixelNoise::Resampled } else { PixelNoise::White };
            let opts = MeasureOptions { pixel_noise, mask, ..base };
            (measure_plane(plane, w, h, &opts, pool), opts.mask)
        }
        RawPlanes::Cfa { mosaic, pattern } => (measure_green_sites(mosaic, w, h, *pattern, &base, pool), None),
        RawPlanes::Rgb(planes) => {
            let opts = MeasureOptions { mask: covered(planes), ..rgb_options(base) };
            (measure_plane(&planes[1], w, h, &opts, pool), opts.mask)
        }
    }
}

fn measure_options(frame: &RawFrame, opts: &FrameOptions) -> MeasureOptions {
    MeasureOptions {
        domain: frame.domain,
        detection_threshold: opts.detection_threshold,
        pixel_noise: PixelNoise::White,
        // the Defocused verdict's evidence: the Analysis entry counts the ring stars, the stacking Measure does not
        ring_census: true,
        ..MeasureOptions::with_limit(opts.max_stars)
    }
}

fn rgb_options(base: MeasureOptions) -> MeasureOptions {
    MeasureOptions {
        colour: true,
        pixel_noise: PixelNoise::Mixed,
        // a debayered RGGB plane's green: every second pixel is a site
        cfa_site_share: Some(0.5),
        ..base
    }
}

/// A list of positions to fit beside the Analysis measurement ([`measure_raw_frame_and_list`]).
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct ListRequest {
    /// Native pixel positions in FILE row order, pixel centres at integer coordinates (the positions
    /// [`PlaneMeasurement::stars`]'s seeds are): the seeds of the first fit pass.
    pub fit_positions: Vec<(f64, f64)>,
    /// A fit is kept when its fitted centre is within this many px of its seed. Must be positive.
    pub max_centre_offset_px: f64,
}

impl ListRequest {
    /// A request to fit `fit_positions` with the centre tolerance `max_centre_offset_px`.
    pub fn new(fit_positions: Vec<(f64, f64)>, max_centre_offset_px: f64) -> Self {
        ListRequest {
            fit_positions,
            max_centre_offset_px,
        }
    }
}

/// What the caller does with the first pass's fits ([`measure_raw_frame_and_list`]'s second callback): where to fit once
/// more and where to sum. Native pixels in file row order, as [`ListRequest::fit_positions`].
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct ListPlacement {
    /// The seeds of the second fit pass (the first pass's stars moved by the caller's map, say), one fit per position.
    pub refit_positions: Vec<(f64, f64)>,
    /// The centres of the aperture sums, one [`ListAperture`] per position.
    pub aperture_positions: Vec<(f64, f64)>,
    /// The radius of [`ListAperture::sum`], px.
    pub radius_px: f64,
    /// The radii of [`ListAperture::extra_sums`], px.
    pub extra_radii_px: Vec<f64>,
    /// The sky annulus' inner radius, px. At least the largest radius (`radius_px` and `extra_radii_px`) plus 0.75: a
    /// placement whose annulus reaches into a disc is unusable, as the disc's pixels would count in the sky.
    pub annulus_start_px: f64,
    /// The sky annulus' area, px² (its pixel count, whatever the plane's colour).
    pub annulus_area_px: f64,
    /// [`ListAperture::peak`] is the highest present pixel within this radius, px.
    pub peak_radius_px: f64,
}

impl ListPlacement {
    /// A placement with every field (the type is `#[non_exhaustive]`).
    pub fn new(
        refit_positions: Vec<(f64, f64)>,
        aperture_positions: Vec<(f64, f64)>,
        radius_px: f64,
        extra_radii_px: Vec<f64>,
        annulus_start_px: f64,
        annulus_area_px: f64,
        peak_radius_px: f64,
    ) -> Self {
        ListPlacement {
            refit_positions,
            aperture_positions,
            radius_px,
            extra_radii_px,
            annulus_start_px,
            annulus_area_px,
            peak_radius_px,
        }
    }

    /// Every number a sum needs is a usable one: radii and the annulus positive and finite, the annulus clear of every
    /// disc (it starts at the largest radius plus 0.75, the disc's edge pixels' reach, or beyond), the peak radius not
    /// negative.
    pub(crate) fn is_usable(&self) -> bool {
        let positive = |v: f64| v.is_finite() && v > 0.0;
        let r_max = self.extra_radii_px.iter().copied().fold(self.radius_px, f64::max);
        positive(self.radius_px)
            && self.extra_radii_px.iter().all(|&r| positive(r))
            && positive(self.annulus_start_px)
            && self.annulus_start_px >= r_max + 0.75
            && positive(self.annulus_area_px)
            && self.peak_radius_px.is_finite()
            && self.peak_radius_px >= 0.0
    }
}

/// One position's fit, in request order. A position that was refused (outside the plane, not finite, or a fit the module
/// refused) carries NaN numbers and both flags false.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct ListFit {
    /// The fitted centre, native pixels.
    pub x: f64,
    pub y: f64,
    /// The fit's model flux inside its FWTM (what a star's `signal` is at `c = 1`).
    pub model_flux: f64,
    /// The star's aperture SNR (NaN without a ring sky).
    pub snr: f64,
    pub flags: StarFlags,
    /// The fit was accepted (no refusal, not a duplicate, not a blend).
    pub accepted: bool,
    /// Accepted, not saturated or near the clip, and centred within the request's tolerance. No SNR cut.
    pub kept: bool,
    /// There is a star at the position, whatever became of its fit: the accepted fit is centred within the request's
    /// tolerance (saturated or not), or the detection found a star there and its fit was refused. When it is false for most of a
    /// list, the stars are not where the caller expects them; `kept` false alone does not say that.
    pub stands: bool,
    /// Distance of the fitted centre from its seed, px.
    pub centre_offset_px: f64,
}

/// One aperture position's plain sums, in the fits' working units ([`ListPlacement`]).
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct ListAperture {
    /// The sky-subtracted sum inside [`ListPlacement::radius_px`]: each pixel by its 4 × 4 sub-sampled share of the
    /// disc, each present pixel less its own phase's sky, times the disc's area over the area of the pixels read (the
    /// green sites on a mosaic, so a mosaic and a mono plane report the same quantity).
    pub sum: f64,
    /// The same at each of [`ListPlacement::extra_radii_px`], in order.
    pub extra_sums: Vec<f64>,
    /// The sky: the mean over the phases of the annulus' grouped median (the plain median of data that are not
    /// quantised).
    pub sky: f64,
    /// The annulus' scatter: 1.4826 times the median of the pooled absolute deviations from each phase's median.
    pub sky_scatter: f64,
    /// The highest present pixel within [`ListPlacement::peak_radius_px`], as stored (sky not subtracted).
    pub peak: f64,
    /// The sums are usable: the annulus and the discs stayed on the plane, no site pixel in them was not finite and the
    /// annulus held a present pixel. When false every number above is NaN.
    pub on_frame: bool,
}

/// Why [`measure_raw_frame_and_list`] measured no list, when that is the frame's layout or its measurement and not the
/// request's.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum ListRefusal {
    /// A debayered three-plane file: the list is fitted on a mono plane or a mosaic's green sites only.
    ColourFrame,
    /// The frame is not measured (under [`super::MIN_VOTERS`] voters, so it has no frame width): the list's blend refusal
    /// reads the frame's width, and a list with the refusal off would be a different list. The result carries no fits.
    NotMeasured,
}

impl ListRefusal {
    /// A stable lower-case code the caller can store.
    pub fn code(self) -> &'static str {
        match self {
            ListRefusal::ColourFrame => "colour_frame",
            ListRefusal::NotMeasured => "not_measured",
        }
    }
}

/// Wall time of the list's three steps, ms (not part of what a measurement is).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[non_exhaustive]
pub struct ListTimings {
    /// The first fit pass.
    pub fit_ms: u64,
    /// The second fit pass.
    pub refit_ms: u64,
    /// The aperture sums.
    pub aperture_ms: u64,
}

/// What the list measured, apart from the frame's own measurement.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct ListMeasurement {
    /// The first pass: one per requested position, in request order; empty when `refusal` is set.
    pub fits: Vec<ListFit>,
    /// The second pass: one per [`ListPlacement::refit_positions`] entry; empty when the second callback returned `None`
    /// or its placement was not usable.
    pub refits: Vec<ListFit>,
    /// One per [`ListPlacement::aperture_positions`] entry, in order; empty as `refits` is.
    pub apertures: Vec<ListAperture>,
    /// The plane's near-clip floor in the fits' working units (`None` when the plane shows no clipped evidence): a
    /// pixel at or above it is clipped or nearly so. The level the saturation verdict used.
    pub clip_level: Option<f64>,
    /// The frame's β, the shape voters' median: `None` where the measurement has none.
    pub beta: Option<f64>,
    /// The ring width `F` the list's ring skies were read at; `None` without one.
    pub ring_fwhm: Option<f64>,
    /// The first pass's seeds not accepted, by reason (the positions refused without a fit are not counted).
    pub refused: RefusalCounts,
    /// The same for the second pass.
    pub refit_refused: RefusalCounts,
    /// Wall time of the three steps.
    pub timings: ListTimings,
    /// Set when no list was measured because of the frame's layout or its measurement ([`ListRefusal`]); `fits` is then empty.
    pub refusal: Option<ListRefusal>,
}

impl ListMeasurement {
    /// The result of a list that was not measured because of the frame's layout.
    pub(crate) fn refused_layout(refusal: ListRefusal) -> Self {
        ListMeasurement {
            fits: Vec::new(),
            refits: Vec::new(),
            apertures: Vec::new(),
            clip_level: None,
            beta: None,
            ring_fwhm: None,
            refused: RefusalCounts::default(),
            refit_refused: RefusalCounts::default(),
            timings: ListTimings::default(),
            refusal: Some(refusal),
        }
    }
}

/// [`measure_raw_frame`], then the caller's list fitted and summed on the same plane. The measurement is exactly
/// `measure_raw_frame(frame, opts, pool)`'s (every number bit-identical).
///
/// `list` is called at most once, with that measurement, and returns the request built from it (the catalogue stars
/// projected into the frame, say). The first fit pass fits [`ListRequest::fit_positions`]; `place` is then called at most
/// once, with those fits in request order, and returns the [`ListPlacement`]: the seeds of a second fit pass and the
/// centres, radii and annulus of the aperture sums (the caller's map of the first pass applied, say). `place` is never
/// called when `list` was not or returned `None`, or when the request was refused. `None` from `place` (or an unusable
/// placement, which says why in the log) ends the list: the result carries the first fits, no refits and no apertures.
///
/// The second value is
/// - `Some` with empty `fits` and `refusal == Some(ListRefusal::ColourFrame)` for a debayered three-plane file (no list
///   is measured on a colour image; the measurement is the frame's own, as ever);
/// - `None` when `list` returns `None` or an empty request, or when the request or the plane's mask cannot be
///   measured (each says why in the log).
///
/// A position with a detection of its own (the nearest one within the larger of [`ListRequest::max_centre_offset_px`] and
/// one frame FWHM) takes the measurement's fit of that star, accepted or refused; a star the limit or the screen left
/// unfitted is fitted by the measurement's own function at its place in the detection list, so the fit does not depend on
/// the limit. A position where nothing was detected is fitted once, as asked, on the measurement's noise, gain and
/// saturation level. The frame's detected seeds, except the positions' own detections, keep their `3F` discs out of every
/// ring sky. No aperture correction is measured. The sums are [`ListAperture`]'s: no fit, plain apertures with a per-phase sky.
pub fn measure_raw_frame_and_list<F, P>(
    frame: &RawFrame,
    opts: &FrameOptions,
    pool: Option<&Arc<rayon::ThreadPool>>,
    list: F,
    place: P,
) -> (PlaneMeasurement, Option<ListMeasurement>)
where
    F: FnOnce(&PlaneMeasurement) -> Option<ListRequest>,
    P: FnOnce(&[ListFit]) -> Option<ListPlacement>,
{
    // The measurement, as `measure_raw_frame` makes it, plus what the list needs of it: the plane it ran on and its mask.
    let (pm, covered) = measure_covered(frame, opts, pool);
    let (plane, mask) = match &frame.planes {
        RawPlanes::Mono(plane) => (plane.as_slice(), covered),
        RawPlanes::Cfa { mosaic, pattern } => {
            (mosaic.as_slice(), Some(crate::processing::cfa::green_mask(frame.w, frame.h, *pattern)))
        }
        RawPlanes::Rgb(planes) => (planes[1].as_slice(), covered),
    };
    if matches!(frame.planes, RawPlanes::Rgb(_)) {
        tracing::debug!("list: a three-plane file; no list measured");
        return (
            pm,
            Some(ListMeasurement::refused_layout(ListRefusal::ColourFrame)),
        );
    }
    let input = ListPlane {
        plane,
        w: frame.w,
        h: frame.h,
        domain: frame.domain,
        mask: mask.as_deref(),
    };
    // What the passes need of the plane and the detected seeds does not read the request, so it is built on the pool
    // while `list` (a sequential callback on this thread) builds the list. A `list` that returns no request leaves it
    // unused.
    let mut pre = None;
    let mut request = None;
    {
        let (pm_ref, input_ref) = (&pm, &input);
        let pre_slot = &mut pre;
        in_place_on(pool, |s| {
            s.spawn(move |_| *pre_slot = Prebuilt::new(input_ref, pm_ref));
            request = list(&pm);
        });
    }
    let Some(request) = request else {
        return (pm, None);
    };
    let measured = measure_list(&input, &pm, &request, place, pool, pre);
    (pm, measured)
}

/// `op` on this thread, with a scope whose spawned tasks run on `pool` (the global pool when there is none).
fn in_place_on<'scope, R>(
    pool: Option<&Arc<rayon::ThreadPool>>,
    op: impl FnOnce(&rayon::Scope<'scope>) -> R,
) -> R {
    match pool {
        Some(p) => p.in_place_scope(op),
        None => rayon::in_place_scope(op),
    }
}

/// The figures of a frame.
///
/// A figure read from the voters is `None` when the frame is not measured (fewer than [`super::MIN_VOTERS`] voters) or
/// when it cannot be computed: absent, never 0.
///
/// `sky`, `noise` and `sky_snr` are the sky, its σ and their ratio in one unit on every kind of plane, the *working unit*:
/// the file's own ADU for a raw plane (an integer file, calibrated or not), and 1/65535 of full scale for a calibrated one
/// (a float file, values 0 to 1), which is the ADU of a 16-bit camera. A mosaic's are those of its green sites.
/// `background` and `frame_snr` are the older figures, in the plane's own values. All five are 0 when they are not finite.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct FrameSummary {
    /// The stars detected, extended objects left out.
    pub stars_detected: usize,
    /// The frame figure ([`super::FrameAggregates::fwhm_px`]): the median over the voters of each one's effective FWHM,
    /// the weighted median when the star limit binds.
    pub median_fwhm: Option<f64>,
    /// The shape voters' median debiased eccentricity.
    pub median_eccentricity: Option<f64>,
    /// The voters' median aperture SNR and half-flux radius.
    pub median_snr: Option<f64>,
    pub median_hfr: Option<f64>,
    /// `background` over `noise` as they are stored: on a calibrated plane 65535 times too small, because the two are in
    /// different units there. Use [`Self::sky_snr`]. 0 without noise or with a sky at or below zero.
    pub frame_snr: f64,
    /// (median flux)² / (noise² · background) over the voters, in working units.
    pub snr_weight: Option<f64>,
    /// Median amplitude / noise over the voters.
    pub psf_signal: Option<f64>,
    /// The sky median in the plane's own values: 0 to 1 on a calibrated plane, ADU on a raw one. [`Self::sky`] is the same
    /// level in the unit of `noise`.
    pub background: f64,
    /// The noise σ in working units.
    pub noise: f64,
    /// The sky median in working units, the unit of `noise`. It can be negative on a calibrated plane.
    pub sky: f64,
    /// The sky over the noise, both in working units: how far the sky stands above its own noise. 0 without noise or with a
    /// sky at or below zero.
    pub sky_snr: f64,
    /// Rayleigh R² of the voters' θ ([`super::trail::trail_r_squared`]) as the solver left them, at the frame's fitted (pre-pixel) width.
    /// `None` when it was not computed: the frame is not measured, has fewer than 20 voters, or is narrower than 2 px.
    pub trail_r_squared: Option<f64>,
    /// The shape voters' median β: `None` where no shape voter has one (a Gaussian-limit frame) or the frame is not
    /// measured.
    pub median_beta: Option<f64>,
    /// The fits that ran or whose window could not be made, and were refused: the refusal reasons' sum without
    /// `Unfitted` (the seeds the star limit did not visit, the screen stopped or that were never candidates are not
    /// refusals; they are `pm.refused.unfitted()`).
    pub stars_refused: usize,
    /// The frame has at least [`super::MIN_VOTERS`] voters: its figures exist.
    pub measured: bool,
    /// The fits that vote, whether the frame is measured or not.
    pub voters: usize,
    /// The star limit left no star out: the figures are over all of them.
    pub whole: bool,
    /// Signals for [`super::verdict::judge`], read whether or not the frame is measured: the modulus of the mean ellipticity of
    /// the stars and how many it is over; the median axis ratio of the brightest seeds (one satellite's line set aside) and how
    /// many it is over; the share of extended objects among the seeds.
    pub chi: Option<f64>,
    pub chi_n: usize,
    pub top_axis: Option<f64>,
    pub top_n: usize,
    pub extended_share: f64,
    /// Another signal for the judge: the share of the light in a second spot or a tail beside every star
    /// ([`super::FrameAggregates::second_image_light`]); `None` where there is none.
    pub second_image_light: Option<f64>,
    /// And another: the share of the field that streaks cover ([`PlaneMeasurement::streak_cover`]).
    pub streak_cover: f64,
    /// The ring census, the Defocused verdict's evidence ([`PlaneMeasurement::ring_tested`] and [`PlaneMeasurement::rings`]): the testable
    /// stars among the brightest (at most 30) and the ring stars among them. `None` when the plane was not counted; read whether or not
    /// the frame is measured.
    pub ring_tested: Option<u32>,
    pub rings: Option<u32>,
    /// Where the frame's gain came from.
    pub gain_source: GainSource,
}

/// A non-finite number written as 0.0, so no figure is NaN.
fn finite_or_zero(x: f64) -> f64 {
    if x.is_finite() {
        x
    } else {
        0.0
    }
}

/// `stars_detected` (R-PC-5 / R-PC-8), one rule for every layout: the detection's seeds not flagged `extended`.
fn point_like_seeds(pm: &PlaneMeasurement) -> usize {
    pm.seeds.saturating_sub(pm.extended_seeds)
}

impl FrameSummary {
    /// Reduce a measurement to the figures of the frame. `opts` are the options the frame was measured with.
    pub fn from_measurement(pm: &PlaneMeasurement, _opts: &FrameOptions) -> FrameSummary {
        let f = &pm.frame;
        let measured = f.measured();
        let finite = |v: Option<f64>| v.filter(|x| x.is_finite());
        let background = finite_or_zero(pm.sky.median);
        let noise = finite_or_zero(pm.noise.sigma);
        let frame_snr = if noise > 0.0 && background > 0.0 { background / noise } else { 0.0 };
        // the trail evidence reads the voters' angles as the solver left them, at the frame's fitted (pre-pixel) width:
        // the 2 px floor of `trail_r_squared` guards the pixel grid's quantization of the angle, which is the fitted
        // width's to answer for, not the effective figure's (the probe's S6 figure is read the same way)
        let trail_r_squared = measured
            .then(|| f.fwhm_prepixel_px)
            .flatten()
            .and_then(|fwhm| {
                let thetas: Vec<f64> = pm.stars.iter().filter(|s| s.voter()).map(|s| s.theta_solved).collect();
                finite(Some(trail_r_squared(&thetas, fwhm)))
            });
        FrameSummary {
            stars_detected: point_like_seeds(pm),
            median_fwhm: if measured { finite(f.fwhm_px) } else { None },
            median_eccentricity: if measured { finite(f.eccentricity) } else { None },
            median_snr: if measured { finite(f.snr_median) } else { None },
            median_hfr: if measured { finite(f.hfr_median) } else { None },
            frame_snr,
            snr_weight: if measured { finite(f.snr_weight) } else { None },
            psf_signal: if measured { finite(f.psf_signal) } else { None },
            background,
            noise,
            sky: background * pm.working_scale,
            // the ratio times the scale, in this order: the bits Athenaeum has stored since its issue #87
            sky_snr: frame_snr * pm.working_scale,
            trail_r_squared,
            median_beta: if measured { finite(f.beta) } else { None },
            stars_refused: pm.refused.total(),
            measured,
            voters: f.voters,
            whole: pm.whole,
            chi: f.chi,
            chi_n: f.chi_n,
            top_axis: f.top_axis,
            top_n: f.top_n,
            extended_share: f.extended_share,
            second_image_light: f.second_image_light,
            streak_cover: pm.streak_cover,
            ring_tested: pm.ring_tested,
            rings: pm.rings,
            gain_source: pm.gain_source,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::star_measure::{Domain, Seed};
    use crate::test_support::{add_noise, moffat_field, MoffatStar};
    use crate::BayerPattern;

    const RAW: Domain = Domain::RawAdu {
        clip: 65535.0,
        full_scale: 65535.0,
        gain_e_per_adu: None,
    };

    fn star(x: f64, y: f64, amp: f64, fwhm: f64) -> MoffatStar {
        // Moffat beta 4: FWHM = 2 alpha sqrt(2^(1/4) - 1).
        let alpha = fwhm / (2.0 * (2f64.powf(0.25) - 1.0).sqrt());
        MoffatStar {
            x,
            y,
            amp,
            alpha_x: alpha,
            alpha_y: alpha,
            theta: 0.0,
        }
    }

    /// `n` stars on a jittered grid of a `w` x `h` plane, amplitudes 500..2000.
    fn grid_stars(n: usize, w: usize, h: usize, fwhm: f64, seed: u64) -> Vec<MoffatStar> {
        let mut rng = crate::geometry::ransac::SplitMix64(seed);
        let cols = ((n as f64 * w as f64 / h as f64).sqrt().ceil() as usize).max(1);
        let rows = n.div_ceil(cols);
        let (cw, ch) = (w as f64 / cols as f64, h as f64 / rows as f64);
        (0..n)
            .map(|i| {
                let (c, r) = ((i % cols) as f64, (i / cols) as f64);
                let x = c * cw + 12.0 + rng.next_f64() * (cw - 24.0);
                let y = r * ch + 12.0 + rng.next_f64() * (ch - 24.0);
                star(x, y, 500.0 + rng.next_f64() * 1500.0, fwhm)
            })
            .collect()
    }

    fn mono_frame(n: usize, w: usize, h: usize, sky: f32, seed: u64) -> RawFrame {
        let stars = grid_stars(n, w, h, 3.5, seed);
        let mut p = moffat_field(w, h, &stars, 4.0, sky);
        add_noise(&mut p, 5.0, seed + 1);
        RawFrame {
            planes: RawPlanes::Mono(p),
            w,
            h,
            domain: RAW,
            flip_vertical: false,
            channels: 1,
        }
    }

    /// [`mono_frame`]'s scene with every star pixel-integrated (the light a pixel collects, as the one fit's model is):
    /// the scene whose truth width the frame figure can be judged against.
    fn mono_frame_integrated(n: usize, w: usize, h: usize, sky: f32, seed: u64) -> RawFrame {
        use crate::test_support::{integrated_field, IntegratedProfile};
        let stars: Vec<(f64, f64, f64)> = grid_stars(n, w, h, 3.5, seed).iter().map(|s| (s.x, s.y, s.amp)).collect();
        let mut p = integrated_field(w, h, &stars, IntegratedProfile::Moffat { fwhm: 3.5, beta: 4.0 }, 5, sky);
        add_noise(&mut p, 5.0, seed + 1);
        mono(p, w, h)
    }

    fn mono(p: Vec<f32>, w: usize, h: usize) -> RawFrame {
        RawFrame {
            planes: RawPlanes::Mono(p),
            w,
            h,
            domain: RAW,
            flip_vertical: false,
            channels: 1,
        }
    }

    /// The measurement and its summary, the two steps the Analysis tab takes on a frame.
    fn summary(f: &RawFrame, o: &FrameOptions) -> FrameSummary {
        FrameSummary::from_measurement(&measure_raw_frame(f, o, None), o)
    }

    fn all_finite(a: &FrameSummary) {
        for (name, v) in [
            ("median_fwhm", a.median_fwhm),
            ("median_eccentricity", a.median_eccentricity),
            ("median_snr", a.median_snr),
            ("median_hfr", a.median_hfr),
            ("snr_weight", a.snr_weight),
            ("psf_signal", a.psf_signal),
            ("trail_r_squared", a.trail_r_squared),
        ] {
            assert!(v.map_or(true, f64::is_finite), "{name} = {v:?}");
        }
        for (name, v) in [
            ("frame_snr", a.frame_snr),
            ("background", a.background),
            ("noise", a.noise),
            ("sky", a.sky),
            ("sky_snr", a.sky_snr),
        ] {
            assert!(v.is_finite(), "{name} = {v}");
        }
    }

    #[test]
    fn frame_options_default_is_the_analysis_tab_default() {
        let o = FrameOptions::default();
        assert_eq!(o.detection_threshold, 6.0);
        assert_eq!(o.detection_threshold, DEFAULT_THRESHOLD);
        assert_eq!(o.max_stars, 1000);
    }

    #[test]
    fn frame_options_default_to_the_analysis_limit_1000() {
        assert_eq!(DEFAULT_STAR_LIMIT, 1000);
        assert_eq!(FrameOptions::default().max_stars, DEFAULT_STAR_LIMIT);
    }

    /// Athenaeum issue #131: one scene as a raw plane in ADU and as a calibrated one in 0 to 1 has one `sky`, `noise` and
    /// `sky_snr`, on a mono plane, a mosaic and a debayered file; `background` and `frame_snr` keep the plane's own values.
    #[test]
    fn the_sky_and_the_noise_are_in_one_unit_on_every_kind_of_plane() {
        let adu = mono_frame(300, 1024, 768, 1000.0, 7);
        let RawPlanes::Mono(scene) = &adu.planes else { unreachable!() };
        let unit: Vec<f32> = scene.iter().map(|v| v / crate::star_measure::ADU_SCALE).collect();
        let o = FrameOptions::default();
        let layouts: [(&str, fn(Vec<f32>) -> RawPlanes, usize); 3] = [
            ("mono", RawPlanes::Mono, 1),
            ("mosaic", |p| RawPlanes::Cfa { mosaic: p, pattern: BayerPattern::Rggb }, 1),
            ("debayered", |p| RawPlanes::Rgb([p.clone(), p.clone(), p]), 3),
        ];
        for (what, planes, channels) in layouts {
            let summary = |p: &Vec<f32>, domain: Domain| {
                let frame = RawFrame { planes: planes(p.clone()), w: adu.w, h: adu.h, domain, flip_vertical: false, channels };
                FrameSummary::from_measurement(&measure_raw_frame(&frame, &o, None), &o)
            };
            let raw = summary(scene, RAW);
            let cal = summary(&unit, Domain::default());
            // a raw plane's own values are the working unit: the new figures are the old ones
            assert_eq!((raw.sky, raw.sky_snr), (raw.background, raw.frame_snr), "{what}");
            assert!((raw.sky - 1000.0).abs() < 10.0 && raw.sky_snr > 100.0, "{what}: {raw:?}");
            for (name, r, c) in [("sky", raw.sky, cal.sky), ("noise", raw.noise, cal.noise), ("sky_snr", raw.sky_snr, cal.sky_snr)] {
                assert!((c / r - 1.0).abs() < 0.01, "{what}: {name} raw {r}, calibrated {c}");
            }
            assert!((cal.sky / cal.noise / cal.sky_snr - 1.0).abs() < 1e-12, "{what}: {cal:?}");
            // the older figures of a calibrated plane do not move
            assert!((cal.background - 1000.0 / 65535.0).abs() < 1e-3, "{what}: {cal:?}");
            assert_eq!(cal.frame_snr, cal.background / cal.noise, "{what}");
        }
    }

    #[test]
    fn a_synthetic_mono_frame_summarizes_every_field() {
        let frame = mono_frame_integrated(300, 1024, 768, 1000.0, 7);
        let o = FrameOptions::default();
        let pm = measure_raw_frame(&frame, &o, None);
        let a = FrameSummary::from_measurement(&pm, &o);
        all_finite(&a);
        assert!(a.measured && a.voters >= 10 && a.whole, "{a:?}");
        // the scene's stars are pixel-integrated Moffats of FWHM 3.5; the frame figure is the effective width (the profile
        // through the 1 x 1 px box: the box adds 1/12 px^2 of variance per axis, so sqrt(3.5^2 + (2.3548^2 / 12)) = 3.565)
        let fwhm = a.median_fwhm.expect("a measured frame has its figure");
        assert!((fwhm - 3.565).abs() < 0.05, "median_fwhm {fwhm}");
        assert!(a.median_eccentricity.is_some_and(|e| e < 0.1), "ecc {:?}", a.median_eccentricity);
        assert!(a.stars_detected >= 285, "detected {}", a.stars_detected);
        assert!(!pm.stars.is_empty());
        assert_eq!(a.frame_snr, a.background / a.noise);
        assert!((a.background - 1000.0).abs() < 10.0, "bg {}", a.background);
        assert!(a.snr_weight.is_some_and(|v| v > 0.0) && a.psf_signal.is_some_and(|v| v > 0.0));
        assert!(a.median_snr.is_some() && a.median_hfr.is_some() && a.trail_r_squared.is_some());
        assert_eq!(a.stars_refused, pm.refused.total());
        for s in pm.accepted() {
            let f = &s.fit;
            assert!(f.fwhm_x >= f.fwhm_y && f.eccentricity() >= 0.0 && f.eccentricity() < 1.0);
            assert!(f.x.is_finite() && f.y.is_finite() && f.amplitude > 0.0);
        }
        // a fit carries its flux once the voters' post-fit steps have read it: the frame's median
        assert!(pm.frame.flux_median.is_some_and(|v| v > 0.0));
    }

    /// The summary's FWHM is the measurement's frame figure, the median of the voters' effective widths: it is not the
    /// voters' fitted width before the pixel's box.
    #[test]
    fn frame_summary_median_fwhm_is_the_effective_figure() {
        let frame = mono_frame(120, 640, 480, 1000.0, 11);
        let o = FrameOptions::default();
        let pm = measure_raw_frame(&frame, &o, None);
        let a = FrameSummary::from_measurement(&pm, &o);
        assert_eq!(a.median_fwhm, pm.frame.fwhm_px);
        assert!(pm.frame.fwhm_px.unwrap() > pm.frame.fwhm_prepixel_px.unwrap());
    }

    /// Fewer than ten voters: not measured, and every figure read from the voters is absent, never 0.
    #[test]
    fn frame_summary_of_nine_voters_has_no_figures() {
        let frame = mono_frame(9, 640, 480, 1000.0, 11);
        let o = FrameOptions::default();
        let pm = measure_raw_frame(&frame, &o, None);
        let a = FrameSummary::from_measurement(&pm, &o);
        assert!(pm.frame.voters >= 5 && pm.frame.voters <= 9, "premise: voters {}", pm.frame.voters);
        assert!(!a.measured && a.voters == pm.frame.voters);
        assert_eq!(
            (
                a.median_fwhm,
                a.median_eccentricity,
                a.median_snr,
                a.median_hfr,
                a.snr_weight,
                a.psf_signal,
                a.trail_r_squared,
                a.median_beta
            ),
            (None, None, None, None, None, None, None, None)
        );
        all_finite(&a);
        // the verdict signals and the plane's own numbers are read whether or not the frame is measured
        assert!(a.background > 900.0 && a.noise > 0.0 && a.frame_snr > 0.0);
        assert_eq!(a.stars_detected, pm.seeds - pm.extended_seeds);
    }

    /// A measured frame may have no β (a Gaussian-limit frame has none): `median_beta` is then `None`, the frame still
    /// measured; with it, the shape voters' median.
    #[test]
    fn median_beta_may_be_none_on_a_measured_frame() {
        let frame = mono_frame(120, 640, 480, 1000.0, 11);
        let o = FrameOptions::default();
        let mut pm = measure_raw_frame(&frame, &o, None);
        let a = FrameSummary::from_measurement(&pm, &o);
        let b = a.median_beta.expect("the frame has shape voters with a beta");
        assert!(a.measured && b.is_finite() && (b - 4.0).abs() < 1.0, "beta {b}");
        pm.frame.beta = None;
        let a = FrameSummary::from_measurement(&pm, &o);
        assert!(a.measured && a.median_beta.is_none());
        assert!(a.median_fwhm.is_some(), "the other figures stand");
    }

    /// R-PC-5 / R-PC-8: `stars_detected` counts the matched filter's point-like seeds. A 3F Gaussian knot is a seed the
    /// module flags `extended`: it is fitted but is not counted, in every layout (mono, a mosaic's green sites, a
    /// debayered file's G plane), so the count with the knot equals the count without it.
    #[test]
    fn stars_detected_leaves_knots_out_in_every_layout() {
        use crate::test_support::gaussian_field;
        let (w, h) = (320, 240);
        let stars = grid_stars(40, w, h, 3.5, 21);
        let knot = (160.3, 120.8);
        let g = gaussian_field(
            w,
            h,
            &[(knot.0, knot.1, 400.0)],
            3.0 * 3.5 / 2.354_820_045,
            0.0,
        );
        let plane = |with_knot: bool, seed: u64| {
            let mut p = moffat_field(w, h, &stars, 4.0, 1000.0);
            if with_knot {
                for (d, b) in p.iter_mut().zip(&g) {
                    *d += b;
                }
            }
            add_noise(&mut p, 6.0, seed);
            p
        };
        let frame = |planes: RawPlanes, channels| RawFrame {
            planes,
            w,
            h,
            domain: RAW,
            flip_vertical: false,
            channels,
        };
        let make = |name: &str, k: bool| match name {
            "mono" => frame(RawPlanes::Mono(plane(k, 5)), 1),
            "cfa" => frame(
                RawPlanes::Cfa {
                    mosaic: plane(k, 5),
                    pattern: BayerPattern::Rggb,
                },
                1,
            ),
            _ => frame(
                RawPlanes::Rgb([plane(false, 3), plane(k, 5), plane(false, 4)]),
                3,
            ),
        };
        let o = FrameOptions::default();
        for name in ["mono", "cfa", "rgb"] {
            let (plain, knotted) = (make(name, false), make(name, true));
            let pm = measure_raw_frame(&knotted, &o, None);
            assert!(
                pm.extended_seeds >= 1,
                "{name}: the knot is flagged extended"
            );
            assert_eq!(pm.stars.len(), pm.seeds, "{name}: the list is never cut");
            let a = summary(&plain, &o);
            let b = summary(&knotted, &o);
            assert_eq!(b.stars_detected, pm.seeds - pm.extended_seeds, "{name}");
            assert_eq!(
                b.stars_detected, a.stars_detected,
                "{name}: the knot is not counted"
            );
            assert!(b.stars_detected >= 30, "{name}: {}", b.stars_detected);
        }
    }

    #[test]
    fn a_frame_without_stars_summarizes_to_no_figures() {
        let (w, h) = (400, 300);
        let mut noise = vec![1000.0f32; w * h];
        add_noise(&mut noise, 10.0, 3);
        let o = FrameOptions::default();
        let frame = mono(noise, w, h);
        let pm = measure_raw_frame(&frame, &o, None);
        let a = FrameSummary::from_measurement(&pm, &o);
        all_finite(&a);
        assert!(!a.measured && a.voters == 0);
        assert_eq!(
            (a.median_fwhm, a.median_eccentricity, a.median_snr, a.median_hfr, a.trail_r_squared),
            (None, None, None, None, None)
        );
    }

    /// `stars_refused` is the fits that were refused: the refusal reasons' sum without `Unfitted`. With `max_stars` below
    /// the voters the seeds the limit does not visit are `Unfitted` (counted apart), never refusals.
    #[test]
    fn stars_refused_is_the_refusal_reasons_alone() {
        let noise = {
            let mut n = vec![1000.0f32; 400 * 300];
            add_noise(&mut n, 10.0, 3);
            mono(n, 400, 300)
        };
        let clean = mono_frame(120, 640, 480, 1000.0, 11);
        let o = FrameOptions::default();
        for frame in [&noise, &clean] {
            let pm = measure_raw_frame(frame, &o, None);
            let a = FrameSummary::from_measurement(&pm, &o);
            let reasons: usize = pm.refused.by_reason.iter().filter(|(r, _)| **r != crate::star_measure::RefusalReason::Unfitted).map(|(_, n)| n).sum();
            assert_eq!(a.stars_refused, reasons);
            assert_eq!(a.stars_refused, pm.refused.total());
        }
        let limited = FrameOptions { max_stars: 20, ..o };
        let all = measure_raw_frame(&clean, &o, None);
        let pm = measure_raw_frame(&clean, &limited, None);
        let a = FrameSummary::from_measurement(&pm, &limited);
        assert!(!a.whole && pm.refused.unfitted() >= 50, "premise: the limit binds, most seeds are not visited: {:?}", pm.refused);
        assert!(a.stars_refused < pm.refused.unfitted() / 4, "the unvisited seeds are not refusals: {} of {:?}", a.stars_refused, pm.refused);
        assert_eq!(a.stars_refused, pm.refused.total());
        // the unvisited seeds are counted apart, and every seed is accounted for
        assert_eq!(pm.refused.accounted(pm.accepted().count()), pm.seeds);
        // the same frame without the limit refuses about as many fits: the limit moved no fit into the count
        assert!(a.stars_refused <= all.refused.total() + 5, "{} against {}", a.stars_refused, all.refused.total());
    }

    fn site(p: BayerPattern, x: usize, y: usize) -> char {
        let (ex, ey) = (x % 2 == 0, y % 2 == 0);
        match (p, ex, ey) {
            (BayerPattern::Rggb, true, true) => 'R',
            (BayerPattern::Rggb, false, false) => 'B',
            _ => 'G',
        }
    }

    #[test]
    fn an_osc_mosaic_is_measured_on_green_and_a_three_plane_file_on_g() {
        // The mosaic: scene stars (flux 1.0 on G) x site gains + sky per site + noise.
        let (w, h) = (256, 256);
        let truth = (100.3, 80.7);
        let mut stars = vec![star(truth.0, truth.1, 3000.0, 4.0)];
        let mut rng = crate::geometry::ransac::SplitMix64(11);
        while stars.len() < 41 {
            let x = 16.0 + rng.next_f64() * (w as f64 - 32.0);
            let y = 16.0 + rng.next_f64() * (h as f64 - 32.0);
            if stars.iter().any(|s| (s.x - x).hypot(s.y - y) < 20.0) {
                continue;
            }
            stars.push(star(
                x,
                y,
                250.0 + rng.next_f64() * 500.0,
                3.6 + rng.next_f64() * 0.8,
            ));
        }
        let scene = moffat_field(w, h, &stars, 4.0, 0.0);
        let mut m: Vec<f32> = (0..w * h)
            .map(|i| {
                let (gain, sky) = match site(BayerPattern::Rggb, i % w, i / w) {
                    'R' => (0.5, 900.0),
                    'B' => (0.4, 800.0),
                    _ => (1.0, 1000.0),
                };
                scene[i] * gain + sky
            })
            .collect();
        add_noise(&mut m, 6.0, 5);
        let frame = RawFrame {
            planes: RawPlanes::Cfa {
                mosaic: m,
                pattern: BayerPattern::Rggb,
            },
            w,
            h,
            domain: RAW,
            flip_vertical: false,
            channels: 1,
        };
        let o = FrameOptions::default();
        let pm = measure_raw_frame(&frame, &o, None);
        let a = FrameSummary::from_measurement(&pm, &o);
        all_finite(&a);
        let best = pm
            .accepted()
            .map(|s| &s.fit)
            .min_by(|p, q| {
                (p.x - truth.0)
                    .hypot(p.y - truth.1)
                    .total_cmp(&(q.x - truth.0).hypot(q.y - truth.1))
            })
            .expect("a measured star");
        let d = (best.x - truth.0).hypot(best.y - truth.1);
        assert!(d < 0.1, "bright star {d} px off");
        assert!(a.stars_detected >= pm.accepted().count() && a.stars_detected >= 35);

        // Three planes: 40 common stars, one only in G, one only in R.
        let (w, h) = (320, 240);
        let common = grid_stars(40, w, h, 3.5, 21);
        // Two free spots, 25 px from every common star and from each other.
        let mut free: Vec<(f64, f64)> = Vec::new();
        let mut rng = crate::geometry::ransac::SplitMix64(77);
        while free.len() < 2 {
            let (x, y) = (20.0 + rng.next_f64() * 280.0, 20.0 + rng.next_f64() * 200.0);
            if common
                .iter()
                .map(|s| (s.x, s.y))
                .chain(free.iter().copied())
                .all(|(a, b)| (a - x).hypot(b - y) > 25.0)
            {
                free.push((x, y));
            }
        }
        let g_only = star(free[0].0, free[0].1, 1500.0, 3.5);
        let r_only = star(free[1].0, free[1].1, 1500.0, 3.5);
        let plane = |extra: Option<MoffatStar>, seed| {
            let mut s = common.clone();
            s.extend(extra);
            let mut p = moffat_field(w, h, &s, 4.0, 1000.0);
            add_noise(&mut p, 10.0, seed);
            p
        };
        let frame = RawFrame {
            planes: RawPlanes::Rgb([
                plane(Some(r_only), 1),
                plane(Some(g_only), 2),
                plane(None, 3),
            ]),
            w,
            h,
            domain: RAW,
            flip_vertical: false,
            channels: 3,
        };
        let pm = measure_raw_frame(&frame, &o, None);
        let near = |s: &MoffatStar| pm.accepted().any(|m| (m.fit.x - s.x).hypot(m.fit.y - s.y) < 0.5);
        assert!(near(&g_only), "the G star is measured");
        assert!(!near(&r_only), "the R star is absent");
    }

    /// A debayered three-plane file is measured on its plane 1 (G) as a colour plane: the same measurement as
    /// `measure_plane` on that plane with `colour` and mixed pixel noise, bit for bit; the other planes are not read.
    #[test]
    fn an_rgb_file_is_measured_on_plane_1() {
        let (w, h) = (320, 240);
        let stars = grid_stars(40, w, h, 3.5, 21);
        let plane = |seed| {
            let mut p = moffat_field(w, h, &stars, 4.0, 1000.0);
            add_noise(&mut p, 10.0, seed);
            p
        };
        let (r, g) = (plane(1), plane(2));
        let frame = raw(RawPlanes::Rgb([r, g.clone(), vec![0.0; w * h]]), w, h, 3);
        let o = FrameOptions::default();
        let got = measure_raw_frame(&frame, &o, None);
        let want = measure_plane(
            &g,
            w,
            h,
            &MeasureOptions {
                domain: RAW,
                colour: true,
                pixel_noise: PixelNoise::Mixed,
                cfa_site_share: Some(0.5),
                ring_census: true,
                ..MeasureOptions::with_limit(o.max_stars)
            },
            None,
        );
        assert!(got.frame.measured());
        assert_eq!(measurement_text(&got), measurement_text(&want));
    }

    // ---- The list entry (forced-list zero point, R-OSP-19) ----

    /// `n` isolated stars (`(x, y, amplitude)`) at seeded positions at least `sep` px apart and `margin` from the edge.
    fn scattered(
        n: usize,
        w: usize,
        h: usize,
        sep: f64,
        margin: f64,
        amp: (f64, f64),
        seed: u64,
    ) -> Vec<(f64, f64, f64)> {
        let mut rng = crate::geometry::ransac::SplitMix64(seed);
        let mut out: Vec<(f64, f64, f64)> = Vec::new();
        let mut tries = 0;
        while out.len() < n {
            tries += 1;
            assert!(tries < 200_000, "{n} stars do not fit");
            let x = margin + rng.next_f64() * (w as f64 - 2.0 * margin);
            let y = margin + rng.next_f64() * (h as f64 - 2.0 * margin);
            if out.iter().any(|s| (s.0 - x).hypot(s.1 - y) < sep) {
                continue;
            }
            out.push((x, y, amp.0 + rng.next_f64() * (amp.1 - amp.0)));
        }
        out
    }

    fn integrated(w: usize, h: usize, stars: &[(f64, f64, f64)], fwhm: f64) -> Vec<f32> {
        use crate::test_support::{integrated_field, IntegratedProfile};
        integrated_field(
            w,
            h,
            stars,
            IntegratedProfile::Moffat { fwhm, beta: 2.5 },
            5,
            0.0,
        )
    }

    /// An RGGB (or GBRG) mosaic of the scene: R / B gains 0.5 / 0.4, greens `g` on even rows and odd rows, sky 1000 per
    /// site (+ `ped2` on the odd-row greens), noise 4.
    fn mosaic_of(
        scene: &[f32],
        w: usize,
        h: usize,
        pattern: BayerPattern,
        g: (f64, f64),
        ped2: f64,
        seed: u64,
    ) -> Vec<f32> {
        let mut m: Vec<f32> = (0..w * h)
            .map(|i| {
                let (x, y) = (i % w, i / w);
                let green_row = |row: usize| {
                    if row % 2 == 0 {
                        (g.0, 1000.0)
                    } else {
                        (g.1, 1000.0 + ped2)
                    }
                };
                let (gain, sky) = match pattern {
                    BayerPattern::Rggb => match (x % 2, y % 2) {
                        (0, 0) => (0.5, 900.0),
                        (1, 1) => (0.4, 800.0),
                        _ => green_row(y),
                    },
                    _ => match (x % 2, y % 2) {
                        (1, 0) => (0.5, 900.0),
                        (0, 1) => (0.4, 800.0),
                        _ => green_row(y),
                    },
                };
                (f64::from(scene[i]) * gain + sky) as f32
            })
            .collect();
        add_noise(&mut m, 4.0, seed);
        m
    }

    fn raw(planes: RawPlanes, w: usize, h: usize, channels: usize) -> RawFrame {
        RawFrame {
            planes,
            w,
            h,
            domain: RAW,
            flip_vertical: false,
            channels,
        }
    }

    /// Every number of a fit as bits (NaN equals NaN by its bits).
    fn fit_bits(f: &StarFit) -> Vec<u64> {
        let mut v: Vec<u64> = [
            f.x,
            f.y,
            f.background,
            f.amplitude,
            f.fwhm_x,
            f.fwhm_y,
            f.fwtm_x,
            f.fwtm_y,
            f.theta,
            f.beta,
            f.residual,
            f.signal,
            f.area,
            f.peak5,
            f.sky_ring,
            f.sky_ring_sigma,
            f.snr,
            f.hfr,
        ]
        .iter()
        .chain(&f.ap)
        .map(|x| x.to_bits())
        .collect();
        v.push(u64::from(f.sky_ring_n));
        v.push(u64::from(f.flags.bits()));
        v
    }

    /// The measurement as text: `{:?}` prints a float as its shortest round-trip, so
    /// two equal strings are two equal measurements field by field.
    fn measurement_text(pm: &PlaneMeasurement) -> String {
        format!("{pm:?}")
    }

    /// A placement that reads what `place` is given: the first pass's fitted centre of every accepted star (the request's
    /// own position for one that was not) is refitted, and the sums are at the request's own positions (a catalogue's:
    /// the tests put them 0.1 px off the stars). Radii in the stars' FWHM: the disc at `4 F`, extras at `3 F` and
    /// `6 F`, the sky annulus beyond the rendered stars' reach.
    fn place_at_fits(
        positions: Vec<(f64, f64)>,
        fwhm: f64,
    ) -> impl FnOnce(&[ListFit]) -> Option<ListPlacement> {
        move |fits: &[ListFit]| {
            let moved: Vec<(f64, f64)> = fits
                .iter()
                .zip(&positions)
                .map(|(f, &p)| if f.accepted { (f.x, f.y) } else { p })
                .collect();
            Some(ListPlacement::new(
                moved,
                positions.clone(),
                4.0 * fwhm,
                vec![3.0 * fwhm, 6.0 * fwhm],
                (6.0 * fwhm).max(6.0) + 4.0,
                2000.0,
                1.5 * fwhm,
            ))
        }
    }

    /// The list measured on `frame` at `positions` (tolerance 1 px), placed at the fits.
    fn run_list(
        frame: &RawFrame,
        positions: &[(f64, f64)],
        fwhm: f64,
    ) -> (PlaneMeasurement, ListMeasurement) {
        let (pm, list) = measure_raw_frame_and_list(
            frame,
            &FrameOptions::default(),
            None,
            |_| Some(ListRequest::new(positions.to_vec(), 1.0)),
            place_at_fits(positions.to_vec(), fwhm),
        );
        (pm, list.expect("the list is measured"))
    }

    /// B9's rustafits half: the Analysis measurement is bit-identical with and without a list, on a mono frame, an RGGB
    /// and a GBRG mosaic and a 3-plane file; the list is 200 positions and the placement refits and sums all of them, so
    /// both passes and the apertures run (the 3-plane file measures no list, and its measurement is the frame's own all
    /// the same).
    #[test]
    fn the_analysis_measurement_is_identical_with_and_without_a_list() {
        let (w, h) = (400, 400);
        let stars = scattered(30, w, h, 50.0, 45.0, (1500.0, 5000.0), 5);
        let scene = integrated(w, h, &stars, 3.0);
        let mut mono_plane: Vec<f32> = scene.iter().map(|&v| v + 1000.0).collect();
        add_noise(&mut mono_plane, 4.0, 6);
        let plane = |seed| {
            let mut p: Vec<f32> = scene.iter().map(|&v| v + 1000.0).collect();
            add_noise(&mut p, 4.0, seed);
            p
        };
        let frames = vec![
            ("mono", raw(RawPlanes::Mono(mono_plane), w, h, 1)),
            (
                "rggb",
                raw(
                    RawPlanes::Cfa {
                        mosaic: mosaic_of(&scene, w, h, BayerPattern::Rggb, (1.0, 0.98), 3.0, 7),
                        pattern: BayerPattern::Rggb,
                    },
                    w,
                    h,
                    1,
                ),
            ),
            (
                "gbrg",
                raw(
                    RawPlanes::Cfa {
                        mosaic: mosaic_of(&scene, w, h, BayerPattern::Gbrg, (1.0, 0.98), 3.0, 8),
                        pattern: BayerPattern::Gbrg,
                    },
                    w,
                    h,
                    1,
                ),
            ),
            (
                "rgb",
                raw(RawPlanes::Rgb([plane(1), plane(2), plane(3)]), w, h, 3),
            ),
        ];
        let o = FrameOptions::default();
        let mut rng = crate::geometry::ransac::SplitMix64(99);
        let positions: Vec<(f64, f64)> = (0..200)
            .map(|i| {
                if i < stars.len() {
                    (stars[i].0 + 0.1, stars[i].1 - 0.1)
                } else {
                    (40.0 + rng.next_f64() * 320.0, 40.0 + rng.next_f64() * 320.0)
                }
            })
            .collect();
        for (name, frame) in &frames {
            let plain = measure_raw_frame(frame, &o, None);
            let asked = std::cell::Cell::new(false);
            let (with, list) = measure_raw_frame_and_list(
                frame,
                &o,
                None,
                |_| Some(ListRequest::new(positions.clone(), 1.0)),
                |fits| {
                    asked.set(true);
                    assert_eq!(fits.len(), 200, "{name}");
                    Some(ListPlacement::new(
                        positions.clone(),
                        positions.clone(),
                        12.0,
                        vec![9.0, 18.0],
                        22.0,
                        2000.0,
                        4.5,
                    ))
                },
            );
            let list = list.unwrap_or_else(|| panic!("{name}: the list was not measured"));
            if *name == "rgb" {
                assert!(!asked.get(), "{name}: the second callback is not called");
                assert_eq!(list.refusal, Some(ListRefusal::ColourFrame));
                assert!(list.fits.is_empty() && list.refits.is_empty() && list.apertures.is_empty());
            } else {
                assert!(asked.get(), "{name}");
                assert_eq!(list.fits.len(), 200, "{name}");
                assert_eq!(list.refits.len(), 200, "{name}");
                assert_eq!(list.apertures.len(), 200, "{name}");
                assert!(
                    list.fits.iter().filter(|f| f.accepted).count() >= 20,
                    "{name}: the list is fitted"
                );
                assert!(
                    list.apertures.iter().filter(|a| a.on_frame).count() >= 100,
                    "{name}: the apertures are summed"
                );
            }
            assert_eq!(plain.stars.len(), with.stars.len(), "{name}");
            for (a, b) in plain.stars.iter().zip(&with.stars) {
                assert_eq!(fit_bits(&a.fit), fit_bits(&b.fit), "{name}: a star moved");
            }
            assert_eq!(measurement_text(&plain), measurement_text(&with), "{name}");
            let (sa, sb) = (
                format!("{:?}", FrameSummary::from_measurement(&plain, &o)),
                format!("{:?}", FrameSummary::from_measurement(&with, &o)),
            );
            assert_eq!(sa, sb, "{name}: the summary moved");
        }
    }

    /// Spec §4.8: a map star within the match radius of an accepted star of the measurement takes that star's fit: the
    /// list's centre is the measurement's, bit for bit, and the fit is kept.
    #[test]
    fn a_map_star_on_a_list_star_takes_its_fit() {
        let (w, h) = (400, 400);
        let stars = scattered(30, w, h, 50.0, 45.0, (1500.0, 5000.0), 5);
        let mut p: Vec<f32> = integrated(w, h, &stars, 3.0).iter().map(|&v| v + 1000.0).collect();
        add_noise(&mut p, 4.0, 6);
        let frame = raw(RawPlanes::Mono(p), w, h, 1);
        let pm = measure_raw_frame(&frame, &FrameOptions::default(), None);
        // The star holding the plane's maximum is left out: its fitted amplitude may stand past the plane's range, which the
        // saturation verdict's amplitude clause flags (the released list's class), and it would not be kept.
        let voters: Vec<&crate::star_measure::SeedOutcome> = pm.voters().skip(1).take(12).collect();
        assert!(voters.len() >= 10, "premise: voters {}", voters.len());
        // each position 0.3 px off its star's fit, inside the 1 px match radius
        let positions: Vec<(f64, f64)> = voters.iter().map(|v| (v.fit.x + 0.2, v.fit.y - 0.2)).collect();
        let (_, list) = measure_raw_frame_and_list(
            &frame,
            &FrameOptions::default(),
            None,
            |_| Some(ListRequest::new(positions.clone(), 1.0)),
            |_| None,
        );
        let list = list.expect("measured");
        for (v, f) in voters.iter().zip(&list.fits) {
            assert!(f.accepted && f.kept, "{f:?}");
            assert_eq!((f.x.to_bits(), f.y.to_bits()), (v.fit.x.to_bits(), v.fit.y.to_bits()), "the measurement's own fit");
            assert!(f.snr.is_finite() && f.model_flux > 0.0, "{f:?}");
        }
    }

    /// Spec §4.8: a map star that no accepted star of the measurement matches is fitted once, at its position, with a
    /// window of its own: stars the star limit did not visit are such stars.
    #[test]
    fn an_unmatched_map_star_is_fitted_once_at_its_position() {
        let (w, h) = (400, 400);
        let stars = scattered(40, w, h, 36.0, 30.0, (1500.0, 5000.0), 8);
        let mut p: Vec<f32> = integrated(w, h, &stars, 3.0).iter().map(|&v| v + 1000.0).collect();
        add_noise(&mut p, 4.0, 6);
        let frame = raw(RawPlanes::Mono(p), w, h, 1);
        let limited = FrameOptions { max_stars: 20, ..FrameOptions::default() };
        let pm = measure_raw_frame(&frame, &limited, None);
        let unvisited: Vec<(f64, f64)> = stars
            .iter()
            .map(|t| (t.0, t.1))
            .filter(|t| {
                pm.stars.iter().any(|s| !s.visited && (s.seed.x - t.0).hypot(s.seed.y - t.1) < 1.0)
            })
            .collect();
        assert!(unvisited.len() >= 5, "premise: the limit left {} stars unvisited", unvisited.len());
        assert!(
            unvisited.iter().all(|t| !pm.accepted().any(|s| (s.fit.x - t.0).hypot(s.fit.y - t.1) <= 1.0)),
            "premise: no accepted star of the measurement lies on them"
        );
        let positions: Vec<(f64, f64)> = unvisited.iter().map(|t| (t.0 + 0.2, t.1 - 0.2)).collect();
        let (_, list) = measure_raw_frame_and_list(
            &frame,
            &limited,
            None,
            |_| Some(ListRequest::new(positions.clone(), 1.0)),
            |_| None,
        );
        let list = list.expect("measured");
        let mut kept = 0;
        for (t, f) in unvisited.iter().zip(&list.fits) {
            if f.kept {
                kept += 1;
                assert!((f.x - t.0).hypot(f.y - t.1) < 0.15, "fitted at its position: {f:?} for {t:?}");
                assert!(f.snr.is_finite() && f.model_flux > 0.0);
            }
        }
        assert!(kept >= unvisited.len() - 1, "{kept} of {} fitted", unvisited.len());
        assert_eq!(list.refused.total(), unvisited.len() - list.fits.iter().filter(|f| f.accepted).count());
    }

    /// Athenaeum issue #79: a detected star has one fit, the measurement's, whoever asks for it. A list measured beside a
    /// star limit of 40, which leaves most of the field unvisited, gives every star the measurement of the whole field
    /// (limit 1 000 000) fitted that measurement's own outcome: the same verdict and the same centre and flux, bit for bit
    /// (tolerance 0: one function on one input). The dense field is the one the zero point lost its reference stars in: no
    /// star is without a much fainter neighbour, whose place after it in the detection list is what says it is fainter. A
    /// mosaic is read the same way, its positions on sites of every colour.
    #[test]
    fn a_detected_star_has_the_measurements_own_fit_whether_or_not_the_limit_visited_it() {
        use crate::star_measure::{figures::production_fit, photometry::model_flux_in_fwtm, RefusalReason, SeedOutcome};
        let (w, h) = (640, 640);
        let limited = FrameOptions { max_stars: 40, ..FrameOptions::default() };
        let whole = FrameOptions { max_stars: 1_000_000, ..FrameOptions::default() };
        let mut failed = Vec::new();
        for (field, n, sep) in [("dense", 1100, 9.0), ("sparse", 60, 60.0)] {
            // amplitudes over a factor of 400, evenly in magnitudes
            let stars: Vec<(f64, f64, f64)> = scattered(n, w, h, sep, 24.0, (0.0, 1.0), 5)
                .into_iter()
                .map(|(x, y, u)| (x, y, 60.0 * 400f64.powf(u)))
                .collect();
            let scene = integrated(w, h, &stars, 3.0);
            let mut mono_plane: Vec<f32> = scene.iter().map(|&v| v + 1000.0).collect();
            add_noise(&mut mono_plane, 4.0, 6);
            let pattern = BayerPattern::Rggb;
            let mosaic = mosaic_of(&scene, w, h, pattern, (1.0, 0.98), 3.0, 7);
            // the positions a catalogue would ask: the true ones, 0.2 px off in x and y
            let positions: Vec<(f64, f64)> = stars.iter().map(|s| (s.0 + 0.2, s.1 - 0.2)).collect();
            for (layout, planes) in [("mono", RawPlanes::Mono(mono_plane)), ("mosaic", RawPlanes::Cfa { mosaic, pattern })] {
                let name = format!("{field} {layout}");
                let frame = raw(planes, w, h, 1);
                let of_whole = measure_raw_frame(&frame, &whole, None);
                let (pm, list) = measure_raw_frame_and_list(
                    &frame,
                    &limited,
                    None,
                    |_| Some(ListRequest::new(positions.clone(), 1.0)),
                    |_| None,
                );
                let list = list.expect("measured");
                let (mut unvisited, mut refused, mut wrong) = (0, 0, Vec::new());
                for (p, f) in positions.iter().zip(&list.fits) {
                    let near = |s: &SeedOutcome| (s.seed.x - p.0).hypot(s.seed.y - p.1);
                    let Some(j) = (0..of_whole.stars.len())
                        .min_by(|&a, &b| near(&of_whole.stars[a]).total_cmp(&near(&of_whole.stars[b])))
                        .filter(|&j| near(&of_whole.stars[j]) <= 1.0)
                    else {
                        continue;
                    };
                    let star = &of_whole.stars[j];
                    // a star the screen left out has no fit of the measurement's to compare with
                    if star.reason == Some(RefusalReason::Unfitted) || star.fit.flags.saturated() {
                        continue;
                    }
                    unvisited += usize::from(!pm.stars[j].visited);
                    refused += usize::from(!star.accepted());
                    let same = if star.accepted() {
                        let flux = model_flux_in_fwtm(&production_fit(&star.fit, star.theta_solved));
                        f.accepted && [f.x, f.y, f.model_flux].map(f64::to_bits) == [star.fit.x, star.fit.y, flux].map(f64::to_bits)
                    } else {
                        !f.accepted
                    };
                    if !same {
                        wrong.push((j, star.reason, f.accepted, f.x - star.fit.x));
                    }
                }
                assert!(unvisited >= 15, "{name}: premise: the limit left {unvisited} of the stars unvisited");
                assert!(field == "sparse" || refused >= 15, "{name}: premise: the measurement refused {refused} of the stars");
                if !wrong.is_empty() {
                    let lost = wrong.iter().filter(|w| w.1.is_none() && !w.2).count();
                    let first = &wrong[..wrong.len().min(4)];
                    failed.push(format!("{name}: {} of the stars have another fit, {lost} of them none: {first:?}", wrong.len()));
                }
            }
        }
        assert!(failed.is_empty(), "{failed:#?}");
    }

    /// The `test-support` constructors build the list rows a caller's own pure tests need.
    #[test]
    fn the_test_constructors_build_list_rows() {
        let mut off = ListFit::test_kept(10.0, 20.0, 500.0);
        off.kept = false;
        let list = ListMeasurement::test_new(
            vec![
                ListFit::test_kept(1.0, 2.0, 100.0),
                off,
                ListFit::test_refused(),
            ],
            vec![ListFit::test_kept(1.5, 2.5, 90.0)],
            vec![ListAperture::test_new(80.0, vec![60.0, 95.0], 1000.0, 4.0, 1500.0)],
        );
        assert_eq!(list.fits.len(), 3);
        assert!(list.fits[0].accepted && list.fits[0].kept && list.fits[0].model_flux == 100.0);
        assert!(list.fits[1].accepted && !list.fits[1].kept);
        assert!(!list.fits[2].accepted && list.fits[2].model_flux.is_nan());
        assert_eq!(list.refits.len(), 1);
        assert!(list.apertures[0].on_frame && list.apertures[0].extra_sums == vec![60.0, 95.0]);
        assert_eq!(list.refusal, None);
    }

    /// The light of a round β 2.5 Moffat star of peak `amp` and FWHM `fwhm` inside a disc of radius `r` (the star's total
    /// is `pi alpha^2 amp / 1.5`).
    fn light_inside(amp: f64, fwhm: f64, r: f64) -> f64 {
        let alpha = fwhm / (2.0 * (2f64.powf(0.4) - 1.0).sqrt());
        std::f64::consts::PI * alpha * alpha * amp / 1.5 * (1.0 - (1.0 + r * r / (alpha * alpha)).powf(-1.5))
    }

    /// The sum at `4 F` over the model's light inside that disc, and the fits' centre offsets: `(median ratio, median
    /// centre offset)`, over the kept first-pass fits.
    fn recovery(
        frame: &RawFrame,
        stars: &[(f64, f64, f64)],
        fwhm: f64,
        truth_gain: f64,
    ) -> (f64, f64, ListMeasurement) {
        let positions: Vec<(f64, f64)> = stars.iter().map(|s| (s.0 + 0.1, s.1 - 0.1)).collect();
        let (_, list) = run_list(frame, &positions, fwhm);
        let mut ratios = Vec::new();
        let mut offsets = Vec::new();
        for ((lf, ap), s) in list.fits.iter().zip(&list.apertures).zip(stars) {
            if lf.kept && ap.on_frame {
                ratios.push(ap.sum / (light_inside(s.2, fwhm, 4.0 * fwhm) * truth_gain));
                offsets.push((lf.x - s.0).hypot(lf.y - s.1));
            }
        }
        assert!(
            ratios.len() >= 20,
            "kept {} of {}",
            ratios.len(),
            stars.len()
        );
        (
            crate::star_measure::tests::median(ratios.iter().copied()),
            crate::star_measure::tests::median(offsets.iter().copied()),
            list,
        )
    }

    #[test]
    fn a_list_on_a_mono_field_recovers_its_fluxes() {
        let (w, h) = (400, 400);
        for fwhm in [2.0, 3.0] {
            let stars = scattered(30, w, h, 50.0, 45.0, (1500.0, 5000.0), 5);
            let mut p: Vec<f32> = integrated(w, h, &stars, fwhm)
                .iter()
                .map(|&v| v + 1000.0)
                .collect();
            add_noise(&mut p, 4.0, 6);
            let (ratio, offset, _) = recovery(&raw(RawPlanes::Mono(p), w, h, 1), &stars, fwhm, 1.0);
            assert!(
                (ratio - 1.0).abs() < 0.01,
                "fwhm {fwhm}: median sum / the model's light inside the disc {ratio}"
            );
            assert!(offset < 0.2, "fwhm {fwhm}: median centre offset {offset}");
        }
    }

    #[test]
    fn a_list_on_a_mosaic_recovers_its_fluxes() {
        let (w, h) = (400, 400);
        for fwhm in [2.0, 3.0] {
            let stars = scattered(30, w, h, 50.0, 45.0, (1500.0, 5000.0), 5);
            let scene = integrated(w, h, &stars, fwhm);
            let m = mosaic_of(&scene, w, h, BayerPattern::Rggb, (1.00, 0.98), 3.0, 7);
            let frame = raw(
                RawPlanes::Cfa {
                    mosaic: m,
                    pattern: BayerPattern::Rggb,
                },
                w,
                h,
                1,
            );
            // The two greens carry gains 1.00 and 0.98: the sum sees their mean.
            let (ratio, offset, _) = recovery(&frame, &stars, fwhm, 0.99);
            assert!(
                (ratio - 1.0).abs() < 0.02,
                "fwhm {fwhm}: median sum / the model's light inside the disc {ratio}"
            );
            assert!(offset < 0.2, "fwhm {fwhm}: median centre offset {offset}");
        }
    }

    /// A list star's ring sky is read with every detected, unlisted star's `3F` disc out of it. Eight list stars each have
    /// an unlisted companion 11 F away (inside its ring). The reference is the same list measured on the companion-free
    /// plane with the companion frame's own measurement and detections: the same discs are masked at the same F and the
    /// ring is the same pixels, so only the companions' light differs, and the fit's SNR (which reads the ring sky) must
    /// match to the plan's 0.5 % on the median, with no star more than 2 % off (what is left is the companion's own wing
    /// outside its masked disc: measured 0.988 to 1.003, median 0.995). The control, the companion
    /// frame read with no detected neighbour to mask, loses more than half of every SNR.
    #[test]
    fn an_unlisted_neighbour_does_not_lift_the_ring_sky() {
        use crate::star_measure::list::{measure_list, ListPlane};
        let (w, h) = (500, 500);
        let fwhm = 3.0;
        let stars = scattered(8, w, h, 100.0, 70.0, (3000.0, 5000.0), 5);
        let companion = |t: &(f64, f64, f64)| {
            (0..16)
                .map(|k| {
                    let a = k as f64 * std::f64::consts::TAU / 16.0;
                    (
                        t.0 + 11.0 * fwhm * a.cos(),
                        t.1 + 11.0 * fwhm * a.sin(),
                        3000.0,
                    )
                })
                .find(|b| {
                    b.0 > 40.0
                        && b.0 < 460.0
                        && b.1 > 40.0
                        && b.1 < 460.0
                        && stars
                            .iter()
                            .filter(|s| *s != t)
                            .all(|s| (s.0 - b.0).hypot(s.1 - b.1) > 40.0)
                })
                .expect("a free spot")
        };
        let companions: Vec<_> = stars.iter().map(companion).collect();
        let frame_of = |extra: &[(f64, f64, f64)]| {
            let mut all = stars.clone();
            all.extend_from_slice(extra);
            let mut p: Vec<f32> = integrated(w, h, &all, fwhm)
                .iter()
                .map(|&v| v + 1000.0)
                .collect();
            add_noise(&mut p, 4.0, 6);
            raw(RawPlanes::Mono(p), w, h, 1)
        };
        let positions: Vec<(f64, f64)> = stars.iter().map(|s| (s.0, s.1)).collect();
        let with_frame = frame_of(&companions);
        let (pm, with) = run_list(&with_frame, &positions, fwhm);
        for b in &companions {
            assert!(
                pm.stars
                    .iter()
                    .any(|s| (s.seed.x - b.0).hypot(s.seed.y - b.1) < 1.0),
                "premise: the unlisted companion {b:?} is detected"
            );
        }
        let measure_on = |frame: &RawFrame, pm: &PlaneMeasurement| {
            let RawPlanes::Mono(plane) = &frame.planes else {
                unreachable!()
            };
            let input = ListPlane {
                plane,
                w,
                h,
                domain: RAW,
                mask: None,
            };
            let req = ListRequest::new(positions.clone(), 1.0);
            measure_list(&input, pm, &req, |_| None, None, None).expect("measured")
        };
        // The reference: the companion-free plane, the companion frame's detections (the same discs masked at the same F).
        let reference = measure_on(&frame_of(&[]), &pm);
        // (The field's brightest star can read as clipped by the plane-max amplitude clause, and a brighter companion
        // lifts the plane max and clears it: only the stars kept in both runs are compared.)
        let mut ratios = Vec::new();
        for (a, b) in reference.fits.iter().zip(&with.fits) {
            if a.kept && b.kept {
                ratios.push(b.snr / a.snr);
                assert!(
                    (b.snr / a.snr - 1.0).abs() < 0.02,
                    "snr {} against {}",
                    b.snr,
                    a.snr
                );
            }
        }
        assert!(ratios.len() >= 6, "{} kept", ratios.len());
        let median = crate::star_measure::tests::median(ratios.iter().copied());
        assert!(
            (median - 1.0).abs() < 0.005,
            "median snr ratio {median} over {ratios:?}"
        );
        // Control: with no detected neighbour to keep out of the ring, the companions' cores are in it.
        let bare = measure_on(&with_frame, &PlaneMeasurement { stars: Vec::new(), ..pm.clone() });
        let mut controlled = 0;
        for (a, b) in reference.fits.iter().zip(&bare.fits) {
            if a.kept && b.accepted {
                controlled += 1;
                assert!(b.snr < 0.5 * a.snr, "unmasked snr {} against {}", b.snr, a.snr);
            }
        }
        assert!(controlled >= 6, "{controlled} controlled");
    }

    #[test]
    fn a_saturated_list_star_is_not_kept() {
        let (w, h) = (400, 400);
        let mut stars = scattered(30, w, h, 50.0, 45.0, (1500.0, 5000.0), 5);
        // far above the clip: a plateau of clipped pixels, not a peak that only nears it
        stars[0].2 = 400000.0;
        let mut p: Vec<f32> = integrated(w, h, &stars, 3.0)
            .iter()
            .map(|&v| (v + 1000.0).min(65535.0))
            .collect();
        add_noise(&mut p, 4.0, 6);
        p.iter_mut().for_each(|v| *v = v.min(65535.0));
        let positions: Vec<(f64, f64)> = stars.iter().map(|s| (s.0, s.1)).collect();
        let (_, list) = run_list(&raw(RawPlanes::Mono(p), w, h, 1), &positions, 3.0);
        let sat = list.fits[0];
        assert!(
            sat.accepted && sat.flags.saturated(),
            "the clipped star is accepted and flagged saturated: {sat:?}"
        );
        assert!(!sat.kept, "{sat:?}");
        assert!(list.fits[1..].iter().filter(|f| f.kept).count() >= 20);
    }

    /// Task 8x (review 8, finding 2; Ruling L extended): the released list kept all three clauses of the saturation
    /// verdict. A star flat-topped at 60 000 on a plane whose maximum is 60 0xx (a noisy top: no tied maximum, so no
    /// `sat_level`) is flagged by the plateau-clip and amplitude clauses and is not kept; the plateau test passes there,
    /// so the near-clip class alone (no plateau, 3 x 3 maximum at the floor) reads it as clean.
    #[test]
    fn a_list_star_flat_topped_below_the_plane_maximum_is_saturated_by_the_plateau_clause() {
        let (w, h) = (400, 400);
        let mut stars = scattered(30, w, h, 50.0, 45.0, (1500.0, 5000.0), 5);
        stars[0].2 = 400000.0;
        let mut p: Vec<f32> = integrated(w, h, &stars, 3.0).iter().map(|&v| (v + 1000.0).min(60000.0)).collect();
        // the noise lands after the clip: the flat top is noisy, its maximum is unique
        add_noise(&mut p, 4.0, 6);
        let positions: Vec<(f64, f64)> = stars.iter().map(|s| (s.0, s.1)).collect();
        let (_, list) = run_list(&raw(RawPlanes::Mono(p), w, h, 1), &positions, 3.0);
        let sat = list.fits[0];
        assert!(sat.accepted && sat.flags.saturated(), "the flat-topped star is accepted and flagged saturated: {sat:?}");
        assert!(!sat.kept, "{sat:?}");
        assert!(list.fits[1..].iter().filter(|f| f.kept).count() >= 20, "the rest of the list is kept");
    }

    /// Task 8x (review 8, finding 5): the released list dropped duplicate map positions. Two positions 0.6 px apart on one
    /// measured star take the same fit: one row is kept, the other is refused `Duplicate`; a position on another star
    /// keeps its row.
    #[test]
    fn two_positions_on_one_measured_star_keep_one_fit_and_refuse_the_other_duplicate() {
        use crate::star_measure::RefusalReason;
        let (w, h) = (400, 400);
        let stars = scattered(30, w, h, 50.0, 45.0, (1500.0, 5000.0), 5);
        let mut p: Vec<f32> = integrated(w, h, &stars, 3.0).iter().map(|&v| v + 1000.0).collect();
        add_noise(&mut p, 4.0, 6);
        let frame = raw(RawPlanes::Mono(p), w, h, 1);
        let pm = measure_raw_frame(&frame, &FrameOptions::default(), None);
        let voters: Vec<&crate::star_measure::SeedOutcome> = pm.voters().skip(1).take(3).collect();
        assert_eq!(voters.len(), 3, "premise: three voters");
        let at = |k: usize, dx: f64| (voters[k].fit.x + dx, voters[k].fit.y);
        let positions = vec![at(0, 0.0), at(0, 0.6), at(1, 0.0), at(2, 0.0)];
        let (_, list) = measure_raw_frame_and_list(
            &frame,
            &FrameOptions::default(),
            None,
            |_| Some(ListRequest::new(positions.clone(), 2.0)),
            |_| None,
        );
        let list = list.expect("measured");
        let rows: Vec<bool> = list.fits.iter().map(|f| f.accepted).collect();
        assert_eq!(rows, vec![true, false, true, true], "one row of the pair stays: {:?}", list.fits);
        assert!(list.fits[0].kept && list.fits[2].kept && list.fits[3].kept, "{:?}", list.fits);
        assert_eq!(list.refused.by_reason.get(&RefusalReason::Duplicate), Some(&1), "{:?}", list.refused);
    }

    /// Task 8x (review 8, finding 6): a frame the measurement could not measure (under 10 voters) has no frame width, so
    /// the blend refusal would read a NaN guard and be off. It measures no list: the result is the explicit
    /// [`ListRefusal::NotMeasured`], no fits.
    #[test]
    fn a_frame_that_is_not_measured_measures_no_list() {
        let (w, h) = (400, 400);
        let stars = scattered(5, w, h, 80.0, 45.0, (1500.0, 5000.0), 5);
        let mut p: Vec<f32> = integrated(w, h, &stars, 3.0).iter().map(|&v| v + 1000.0).collect();
        add_noise(&mut p, 4.0, 6);
        let positions: Vec<(f64, f64)> = stars.iter().map(|s| (s.0, s.1)).collect();
        let frame = raw(RawPlanes::Mono(p), w, h, 1);
        let (pm, list) = measure_raw_frame_and_list(
            &frame,
            &FrameOptions::default(),
            None,
            |_| Some(ListRequest::new(positions.clone(), 1.0)),
            |_| None,
        );
        assert!(!pm.frame.measured(), "premise: five stars are not a measured frame ({} voters)", pm.frame.voters);
        let list = list.expect("an explicit outcome, not None");
        assert_eq!(list.refusal, Some(ListRefusal::NotMeasured));
        assert_eq!(ListRefusal::NotMeasured.code(), "not_measured");
        assert!(list.fits.is_empty() && list.refits.is_empty() && list.apertures.is_empty(), "{list:?}");
    }

    /// Ruling L: the list keeps production's blend refusal. A fat list star (FWHM 6 on a field of FWHM 3) with a second
    /// detection inside its half-maximum contour (2.4 px off, past the guard of half the frame's width) is two stars and
    /// is refused `Blend`; the same list on the detections as measured keeps it. Its own detection never counts.
    #[test]
    fn a_list_star_next_to_a_detected_neighbour_is_refused_blend() {
        use crate::star_measure::list::{measure_list, ListPlane};
        use crate::star_measure::{RefusalReason, SeedOutcome};
        let (w, h) = (400, 400);
        let mut stars = scattered(30, w, h, 50.0, 45.0, (1500.0, 5000.0), 5);
        // a sharper star, far from the fat one, sets the plane's range: the brightest star of a plane stands near its
        // range, and the saturation verdict's amplitude clause flags a fit past it (the released list's class)
        stars.push((60.0, 340.0, 120000.0));
        let fat = (200.3, 200.7, 60000.0);
        let mut p = integrated(w, h, &stars, 3.0);
        for (v, f) in p.iter_mut().zip(integrated(w, h, &[fat], 6.0)) {
            *v += f + 1000.0;
        }
        add_noise(&mut p, 4.0, 6);
        let frame = raw(RawPlanes::Mono(p), w, h, 1);
        let pm = measure_raw_frame(&frame, &FrameOptions::default(), None);
        let RawPlanes::Mono(plane) = &frame.planes else {
            unreachable!()
        };
        let input = ListPlane { plane, w, h, domain: RAW, mask: None };
        let req = ListRequest::new(vec![(fat.0, fat.1)], 1.0);
        let alone = measure_list(&input, &pm, &req, |_| None, None, None).expect("measured");
        assert!(alone.fits[0].accepted && alone.fits[0].kept, "premise: the fat star is kept alone: {:?}", alone.fits[0]);
        assert!(!alone.fits[0].flags.saturated());
        let fwhm = pm.frame.fwhm_px.expect("a measured frame");
        // a second detection beside the fat star, the faintest of the list
        let mut with = pm.clone();
        let flux = pm.stars.last().expect("a detection").seed.flux;
        with.stars.push(SeedOutcome::unvisited(Seed { x: fat.0 + 2.4, y: fat.1, peak: flux, flux }, false));
        assert!(2.4 >= 0.5 * fwhm && 2.4 < 0.5 * 6.0, "premise: past the guard, inside the contour (F {fwhm})");
        let blended = measure_list(&input, &with, &req, |_| None, None, None).expect("measured");
        assert!(!blended.fits[0].accepted && !blended.fits[0].kept, "{:?}", blended.fits[0]);
        assert!(blended.fits[0].stands, "a refused fit does not take the star away: {:?}", blended.fits[0]);
        assert_eq!(blended.refused.by_reason.get(&RefusalReason::Blend), Some(&1), "{:?}", blended.refused);
    }

    /// Ruling L: the near-clip class reads the MEASURED plane's clip floor. A list star whose 3 x 3 maximum stands between
    /// the plane's floor and its clip level, with no plateau, is classed near-clip (saturated, not kept) although no list
    /// star is clipped; the control star of the same list, well below the floor, is kept. The plane's floor is the
    /// measurement's own ([`PlaneMeasurement::clip_floor`]).
    #[test]
    fn a_list_star_near_the_clip_floor_is_classed_near_clip_though_no_list_star_is_clipped() {
        use crate::star_measure::list::{measure_list, ListPlane};
        let (w, h) = (400, 400);
        let stars = scattered(30, w, h, 50.0, 45.0, (1500.0, 5000.0), 5);
        // star 1 is bright but unclipped: its peak (60000 over the sky) stands 5000 under the plane's floor
        let peak_of_unit = integrated(w, h, &[(stars[1].0, stars[1].1, 1.0)], 3.0).iter().fold(0.0f32, |m, &v| m.max(v));
        let build = |nudge: Option<f32>| {
            let mut all = stars.clone();
            all[0].2 = 400000.0; // clipped: a tied maximum, the plane's evidence
            all[1].2 = 60000.0 / f64::from(peak_of_unit);
            // clipped before the noise and after it: the clipped core's pixels fall a few ADU short of the clip, so the
            // plane's floor (its lowest certified core) lies under the clip level
            let mut p: Vec<f32> = integrated(w, h, &all, 3.0).iter().map(|&v| (v + 1000.0).min(65535.0)).collect();
            add_noise(&mut p, 4.0, 6);
            p.iter_mut().for_each(|v| *v = v.min(65535.0));
            if let Some(t) = nudge {
                // star 1's centre pixel at `t`, between the plane's floor and its clip level
                let (cx, cy) = (all[1].0.round() as usize, all[1].1.round() as usize);
                p[cy * w + cx] = t;
            }
            raw(RawPlanes::Mono(p), w, h, 1)
        };
        let o = FrameOptions::default();
        let base = measure_raw_frame(&build(None), &o, None);
        let floor = base.clip_floor.expect("premise: the plane shows a clip floor");
        assert!(floor > 0.9 && floor < 1.0 && base.clip_evidence >= 1, "{floor} {}", base.clip_evidence);
        let level = (base.sky.median + floor * (65535.0 - base.sky.median)) as f32;
        let target = 0.5 * (level + 65535.0);
        let frame = build(Some(target));
        let pm = measure_raw_frame(&frame, &o, None);
        let RawPlanes::Mono(plane) = &frame.planes else {
            unreachable!()
        };
        let input = ListPlane { plane, w, h, domain: RAW, mask: None };
        let listed: Vec<(f64, f64)> = stars[1..4].iter().map(|s| (s.0, s.1)).collect();
        let list = measure_list(&input, &pm, &ListRequest::new(listed, 1.0), |_| None, None, None)
            .expect("measured");
        assert!(list.clip_level.is_some_and(|l| l < 65535.0 && l > 65000.0), "{:?}", list.clip_level);
        let near = list.fits[0];
        assert!(near.accepted, "premise: the near-clip star is fitted: {near:?}");
        assert!(near.flags.saturated() && !near.kept, "near-clip class: {near:?}");
        assert!(list.fits[1..].iter().all(|f| f.accepted && f.kept && !f.flags.saturated()), "{:?}", &list.fits[1..]);
    }

    /// Ruling L: the list SNR reads the measurement's `rho` and `shot_spread` (the aperture noise of the released path).
    /// A plane whose measurement says the noise is correlated, or the shot noise spread over two pixels, gives every list
    /// star a lower SNR than the white reading of the same pixels; the measurement carries both as the released path did
    /// (a debayered green plane: share 0.5, the matched filter's own read).
    #[test]
    fn the_list_snr_reads_rho_and_shot_spread() {
        use crate::star_measure::list::{measure_list, ListPlane};
        let (w, h) = (400, 400);
        let stars = scattered(30, w, h, 50.0, 45.0, (1500.0, 5000.0), 5);
        let mut p: Vec<f32> = integrated(w, h, &stars, 3.0).iter().map(|&v| v + 1000.0).collect();
        add_noise(&mut p, 4.0, 6);
        let frame = raw(RawPlanes::Mono(p.clone()), w, h, 1);
        let pm = measure_raw_frame(&frame, &FrameOptions::default(), None);
        assert_eq!((pm.rho, pm.shot_spread), (None, 1.0), "a sensor plane is white and its pixels are sites");
        let rgb = raw(RawPlanes::Rgb([p.clone(), p.clone(), p.clone()]), w, h, 3);
        let green = measure_raw_frame(&rgb, &FrameOptions::default(), None);
        assert_eq!(green.shot_spread, 2.0, "share 0.5");
        assert!(green.rho.is_some_and(|r| r[3][3] == 1.0), "the matched filter's read: {:?}", green.rho);
        let RawPlanes::Mono(plane) = &frame.planes else {
            unreachable!()
        };
        let input = ListPlane { plane, w, h, domain: RAW, mask: None };
        let req = ListRequest::new(stars.iter().map(|s| (s.0, s.1)).collect(), 1.0);
        let snrs = |pm: &PlaneMeasurement| -> Vec<f64> {
            let l = measure_list(&input, pm, &req, |_| None, None, None).expect("measured");
            l.fits.iter().map(|f| if f.kept { f.snr } else { f64::NAN }).collect()
        };
        let white = snrs(&pm);
        assert!(white.iter().filter(|s| s.is_finite()).count() >= 20);
        let mut spread = pm.clone();
        spread.shot_spread = 2.0;
        let mut correlated = pm.clone();
        let mut rho = [[0.0f64; 7]; 7];
        for (i, row) in rho.iter_mut().enumerate() {
            for (j, v) in row.iter_mut().enumerate() {
                *v = 0.4f64.powi((i as i32 - 3).abs() + (j as i32 - 3).abs());
            }
        }
        correlated.rho = Some(rho);
        for (name, other) in [("shot_spread", snrs(&spread)), ("rho", snrs(&correlated))] {
            let mut lower = 0;
            for (a, b) in white.iter().zip(&other) {
                if a.is_finite() && b.is_finite() {
                    assert!(b < a, "{name}: {b} against {a}");
                    lower += 1;
                }
            }
            assert!(lower >= 20, "{name}: {lower} stars compared");
        }
    }

    /// Ruling L: the measurement reports the plane's clip floor and its evidence (the released rule), none on a clip-free
    /// plane.
    #[test]
    fn the_measurement_reports_the_planes_clip_floor() {
        let (w, h) = (400, 400);
        let mut stars = scattered(30, w, h, 50.0, 45.0, (1500.0, 5000.0), 5);
        let build = |clipped: bool| {
            let mut all = stars.clone();
            if clipped {
                all[0].2 = 400000.0;
            }
            let mut p: Vec<f32> = integrated(w, h, &all, 3.0).iter().map(|&v| (v + 1000.0).min(65535.0)).collect();
            add_noise(&mut p, 4.0, 6);
            p.iter_mut().for_each(|v| *v = v.min(65535.0));
            raw(RawPlanes::Mono(p), w, h, 1)
        };
        let clean = measure_raw_frame(&build(false), &FrameOptions::default(), None);
        assert_eq!((clean.clip_floor, clean.clip_evidence), (None, 0));
        let clipped = measure_raw_frame(&build(true), &FrameOptions::default(), None);
        let floor = clipped.clip_floor.expect("a floor on a clipped plane");
        assert!(floor > 0.9 && floor <= 1.0 && clipped.clip_evidence >= 1, "{floor} {}", clipped.clip_evidence);
        stars.clear();
    }

    #[test]
    fn a_far_centre_is_not_kept() {
        let (w, h) = (400, 400);
        let stars = scattered(30, w, h, 50.0, 45.0, (1500.0, 5000.0), 5);
        let mut p: Vec<f32> = integrated(w, h, &stars, 3.0)
            .iter()
            .map(|&v| v + 1000.0)
            .collect();
        add_noise(&mut p, 4.0, 6);
        let mut positions: Vec<(f64, f64)> = stars.iter().map(|s| (s.0, s.1)).collect();
        positions[0].0 += 3.0;
        let (_, list) = run_list(&raw(RawPlanes::Mono(p), w, h, 1), &positions, 3.0);
        let far = list.fits[0];
        assert!(!far.kept, "{far:?}");
        assert!(!far.accepted || far.centre_offset_px > 1.0, "{far:?}");
        assert!(list.fits[1..].iter().filter(|f| f.kept).count() >= 20);
    }

    /// R4c: a debayered three-plane file keeps its measurement and gets an empty list with the layout's refusal; neither
    /// closure is called.
    #[test]
    fn a_three_plane_file_measures_no_list_and_says_why() {
        let (w, h) = (400, 400);
        let stars = scattered(20, w, h, 50.0, 40.0, (1500.0, 5000.0), 5);
        let scene = integrated(w, h, &stars, 3.0);
        let plane = |seed| {
            let mut p: Vec<f32> = scene.iter().map(|&v| v + 1000.0).collect();
            add_noise(&mut p, 4.0, seed);
            p
        };
        let frame = raw(RawPlanes::Rgb([plane(1), plane(2), plane(3)]), w, h, 3);
        let o = FrameOptions::default();
        let asked = std::cell::Cell::new(false);
        let (pm, list) = measure_raw_frame_and_list(
            &frame,
            &o,
            None,
            |_| {
                asked.set(true);
                Some(ListRequest::new(vec![(stars[0].0, stars[0].1)], 1.0))
            },
            |_| {
                asked.set(true);
                None
            },
        );
        let list = list.expect("a refusal the caller can store");
        assert!(!asked.get());
        assert!(list.fits.is_empty() && list.refits.is_empty() && list.apertures.is_empty());
        assert_eq!(list.refusal, Some(ListRefusal::ColourFrame));
        assert_eq!(list.refusal.map(ListRefusal::code), Some("colour_frame"));
        assert_eq!(
            measurement_text(&pm),
            measurement_text(&measure_raw_frame(&frame, &o, None))
        );
        assert!(!pm.stars.is_empty());
    }

    /// I2: a position 1.25 px off its star (inside the fitter's free-centre bound, outside the kept tolerance) is
    /// accepted and not kept.
    #[test]
    fn a_fit_centred_off_its_position_is_accepted_but_not_kept() {
        let (w, h) = (400, 400);
        let stars = scattered(30, w, h, 50.0, 45.0, (1500.0, 5000.0), 5);
        let mut p: Vec<f32> = integrated(w, h, &stars, 3.0)
            .iter()
            .map(|&v| v + 1000.0)
            .collect();
        add_noise(&mut p, 4.0, 6);
        let frame = raw(RawPlanes::Mono(p), w, h, 1);
        let mut positions: Vec<(f64, f64)> = stars.iter().map(|s| (s.0, s.1)).collect();
        positions[0].0 += 1.25;
        let (_, list) = run_list(&frame, &positions, 3.0);
        let off = list.fits[0];
        assert!(off.accepted && !off.kept, "{off:?}");
        assert!(
            off.centre_offset_px > 1.0 && off.centre_offset_px < 1.5,
            "{off:?}"
        );
        assert!(list.fits.iter().filter(|f| f.kept).count() >= 20);
    }

    /// M2: a position off the plane, not finite or on the far edge is refused with NaN numbers and no panic, and the
    /// other positions are fitted as without it.
    #[test]
    fn a_position_off_the_plane_or_not_finite_is_refused_and_the_rest_unchanged() {
        let (w, h) = (400, 400);
        let stars = scattered(30, w, h, 50.0, 45.0, (1500.0, 5000.0), 5);
        let mut p: Vec<f32> = integrated(w, h, &stars, 3.0)
            .iter()
            .map(|&v| v + 1000.0)
            .collect();
        add_noise(&mut p, 4.0, 6);
        let frame = raw(RawPlanes::Mono(p), w, h, 1);
        let good: Vec<(f64, f64)> = stars.iter().map(|s| (s.0, s.1)).collect();
        let bad = [
            (-5.0, 10.0),
            (f64::NAN, 20.0),
            (30.0, f64::INFINITY),
            (w as f64 + 3.0, 5.0),
            (5.0, h as f64 - 0.5),
        ];
        let (_, base) = run_list(&frame, &good, 3.0);
        let mut mixed: Vec<(f64, f64)> = bad.to_vec();
        mixed.extend_from_slice(&good);
        let (_, with) = run_list(&frame, &mixed, 3.0);
        assert_eq!(with.fits.len(), bad.len() + good.len());
        for (i, f) in with.fits[..bad.len()].iter().enumerate() {
            assert!(!f.accepted && !f.kept, "{i}: {f:?}");
            assert!(
                f.x.is_nan() && f.y.is_nan() && f.model_flux.is_nan(),
                "{i}: {f:?}"
            );
        }
        // Their apertures are off the frame (the annulus leaves the plane), not a panic.
        for (i, a) in with.apertures[..bad.len()].iter().enumerate() {
            assert!(!a.on_frame && a.sum.is_nan(), "{i}: {a:?}");
        }
        for (a, b) in base.fits.iter().zip(&with.fits[bad.len()..]) {
            assert_eq!(
                (a.kept, a.x.to_bits(), a.model_flux.to_bits()),
                (b.kept, b.x.to_bits(), b.model_flux.to_bits())
            );
        }
    }

    /// R3: the list's clip level is the MEASURED plane's floor (the lowest of its tied maximum and its certified clipped
    /// cores, Ruling L: production's near-clip floor), never one
    /// read off the list's own stars. A list of the unclipped stars alone, on a plane with one clipped star, still sees
    /// the plane's level and flags a list star whose window holds a pixel at it; on a clip-free plane the level is `None`.
    #[test]
    fn the_list_reads_the_planes_clip_level_not_one_from_its_own_seeds() {
        use crate::star_measure::list::{measure_list, ListPlane};
        let (w, h) = (400, 400);
        let mut stars = scattered(30, w, h, 50.0, 45.0, (1500.0, 5000.0), 5);
        let build = |clipped: bool| {
            let mut all = stars.clone();
            if clipped {
                all[0].2 = 400000.0;
            }
            let mut p: Vec<f32> = integrated(w, h, &all, 3.0).iter().map(|&v| (v + 1000.0).min(65535.0)).collect();
            add_noise(&mut p, 4.0, 6);
            p.iter_mut().for_each(|v| *v = v.min(65535.0));
            raw(RawPlanes::Mono(p), w, h, 1)
        };
        let o = FrameOptions::default();
        let run = |frame: &RawFrame, listed: &[(f64, f64, f64)]| {
            let pm = measure_raw_frame(frame, &o, None);
            let RawPlanes::Mono(plane) = &frame.planes else {
                unreachable!()
            };
            let input = ListPlane { plane, w, h, domain: RAW, mask: None };
            let req = ListRequest::new(listed.iter().map(|s| (s.0, s.1)).collect(), 1.0);
            measure_list(&input, &pm, &req, |_| None, None, None).expect("measured")
        };
        let clean = run(&build(false), &stars);
        assert!(clean.clip_level.is_none(), "premise: a clip-free plane has no level");
        let clipped_plane = build(true);
        let all = run(&clipped_plane, &stars);
        // the measured floor (the tied maximum or the lowest certified clipped core, never above the clip level)
        let floor = all.clip_level.expect("the clipped plane has a floor");
        assert!((65000.0..=65535.0).contains(&floor), "{floor}");
        assert!(all.fits[0].flags.saturated() && !all.fits[0].kept, "{:?}", all.fits[0]);
        // the list holds none of the clipped star: the plane's level stands all the same
        let rest = stars.split_off(1);
        let without = run(&clipped_plane, &rest);
        assert_eq!(without.clip_level, Some(floor), "the level is the plane's, not the list's");
        assert!(without.fits.iter().filter(|f| f.kept).count() >= 20);
        assert!(without.fits.iter().all(|f| !f.flags.saturated()));
    }

    /// R2: a mosaic's detection is a `2s + 0.5` centroid of the four-site sum plane, up to about a pixel off the star's true
    /// position, which the list position is not. Every detection moved 1.3 px: each is still its list star's own (the
    /// nearest within max(tolerance, 1 F)), so no list star is a blend of its own detection and the stars are kept.
    #[test]
    fn a_mosaic_stars_own_detection_one_point_three_px_off_is_still_its_own() {
        use crate::star_measure::list::{measure_list, ListPlane};
        let (w, h) = (400, 400);
        let stars = scattered(30, w, h, 50.0, 45.0, (1500.0, 5000.0), 5);
        let scene = integrated(w, h, &stars, 3.0);
        let mosaic = mosaic_of(&scene, w, h, BayerPattern::Rggb, (1.0, 0.98), 3.0, 7);
        let frame = raw(
            RawPlanes::Cfa {
                mosaic: mosaic.clone(),
                pattern: BayerPattern::Rggb,
            },
            w,
            h,
            1,
        );
        let mut pm = measure_raw_frame(&frame, &FrameOptions::default(), None);
        for s in &mut pm.stars {
            s.seed.x += 1.3;
        }
        let mask = crate::processing::cfa::green_mask(w, h, BayerPattern::Rggb);
        let input = ListPlane {
            plane: &mosaic,
            w,
            h,
            domain: RAW,
            mask: Some(&mask),
        };
        let req = ListRequest::new(stars.iter().map(|s| (s.0, s.1)).collect(), 1.0);
        let moved: Vec<Seed> = pm.stars.iter().map(|s| s.seed).collect();
        let fwhm = pm.frame.fwhm_px.expect("a measured mosaic");
        assert!(fwhm > 1.3, "premise: F_frame {fwhm}");
        // every list star's own detection, moved 1.3 px, is still found (the nearest within max(tolerance, 1 F))
        let tree = crate::geometry::kdtree::KdTree2::build(&moved.iter().map(|s| (s.x, s.y)).collect::<Vec<_>>());
        let listed: Vec<Seed> = stars.iter().map(|s| Seed { x: s.0, y: s.1, peak: 1.0, flux: 1.0 }).collect();
        let own = crate::star_measure::list::own_detections(&moved, &tree, &listed, 1.0f64.max(fwhm));
        assert!(own.iter().all(Option::is_some), "every list star has its own detection");
        let list = measure_list(&input, &pm, &req, |_| None, None, None).expect("measured");
        assert!(list.fits.iter().filter(|f| f.kept).count() >= 20);
    }

    /// G8: the first callback's measurement carries a mosaic's matched-filter seeds (`stars[i].seed`), as on a mono plane, in
    /// the frame's own pixels (each within 0.5 px of an injected star), each peak about 0.55 of a green site's
    /// background-subtracted value (the plane's working units, the units of `noise.sigma`).
    #[test]
    fn a_mosaics_first_callback_carries_its_seeds_in_frame_pixels() {
        let (w, h) = (400, 400);
        let stars = scattered(30, w, h, 50.0, 45.0, (1500.0, 5000.0), 5);
        let scene = integrated(w, h, &stars, 3.0);
        for pattern in [BayerPattern::Rggb, BayerPattern::Gbrg] {
            let mosaic = mosaic_of(&scene, w, h, pattern, (1.0, 0.98), 3.0, 7);
            let frame = raw(
                RawPlanes::Cfa {
                    mosaic: mosaic.clone(),
                    pattern,
                },
                w,
                h,
                1,
            );
            let mut seen: Option<(Vec<Seed>, f64)> = None;
            let (pm, _) = measure_raw_frame_and_list(
                &frame,
                &FrameOptions::default(),
                None,
                |pm| {
                    seen = Some((pm.stars.iter().map(|s| s.seed).collect(), pm.noise.sigma));
                    None
                },
                |_| None,
            );
            let (detected, sigma) = seen.expect("the first callback is called");
            assert_eq!(pm.stars.len(), detected.len(), "{pattern:?}: the seeds are the measurement's own");
            assert!(detected.len() >= 30, "{pattern:?}: {} seeds", detected.len());
            let mut ratios = Vec::new();
            for st in &stars {
                let near = detected
                    .iter()
                    .filter(|d| (d.x - st.0).hypot(d.y - st.1) < 0.5)
                    .count();
                assert_eq!(near, 1, "{pattern:?}: star {st:?} has {near} seeds within 0.5 px");
                let d = detected
                    .iter()
                    .find(|d| (d.x - st.0).hypot(d.y - st.1) < 0.5)
                    .unwrap();
                // The brightest green site within 1.5 px, less the green sky (1000 / 1003): a site's own value (measured: the
                // seed's peak is 0.5 to 0.7 of it, median 0.56: the plane is the four-site sum of rule O and a seed's peak a
                // quarter of it; it was a half of the G1 + G2 sum, 0.79 to 0.80).
                let mut top = f64::NEG_INFINITY;
                for yy in (st.1 - 1.5).ceil() as usize..=(st.1 + 1.5).floor() as usize {
                    for xx in (st.0 - 1.5).ceil() as usize..=(st.0 + 1.5).floor() as usize {
                        let (ex, ey) = (xx % 2 == 0, yy % 2 == 0);
                        let green = match pattern {
                            BayerPattern::Rggb => ex != ey,
                            _ => ex == ey,
                        };
                        if green {
                            let sky = if yy % 2 == 0 { 1000.0 } else { 1003.0 };
                            top = top.max(f64::from(mosaic[yy * w + xx]) - sky);
                        }
                    }
                }
                ratios.push(d.peak / top);
                assert!(d.peak > 10.0 * sigma, "{pattern:?}: peak {} against sigma {sigma}", d.peak);
            }
            let median = crate::star_measure::tests::median(ratios.iter().copied());
            assert!(
                (0.45..0.8).contains(&median),
                "{pattern:?}: the seed peak over a green site's value: median {median} over {ratios:?}"
            );
        }
    }

    #[test]
    fn an_empty_request_measures_no_list() {
        let frame = mono_frame(120, 640, 480, 1000.0, 11);
        let o = FrameOptions::default();
        let place = |_: &[ListFit]| None;
        let (_, a) = measure_raw_frame_and_list(
            &frame,
            &o,
            None,
            |_| Some(ListRequest::new(Vec::new(), 1.0)),
            place,
        );
        let (_, b) = measure_raw_frame_and_list(&frame, &o, None, |_| None, place);
        let (_, c) = measure_raw_frame_and_list(
            &frame,
            &o,
            None,
            |_| Some(ListRequest::new(vec![(50.0, 50.0)], 0.0)),
            place,
        );
        assert!(a.is_none() && b.is_none() && c.is_none());
    }

    /// `place` returning `None` ends the list: the first fits, no refits, no apertures; and `place` is not called when the
    /// request was refused.
    #[test]
    fn a_placement_of_none_returns_the_first_fits_and_no_aperture() {
        let (w, h) = (400, 400);
        let stars = scattered(30, w, h, 50.0, 45.0, (1500.0, 5000.0), 5);
        let mut p: Vec<f32> = integrated(w, h, &stars, 3.0)
            .iter()
            .map(|&v| v + 1000.0)
            .collect();
        add_noise(&mut p, 4.0, 6);
        let frame = raw(RawPlanes::Mono(p), w, h, 1);
        let positions: Vec<(f64, f64)> = stars.iter().map(|s| (s.0, s.1)).collect();
        let (_, list) = measure_raw_frame_and_list(
            &frame,
            &FrameOptions::default(),
            None,
            |_| Some(ListRequest::new(positions.clone(), 1.0)),
            |fits| {
                assert_eq!(fits.len(), 30);
                None
            },
        );
        let list = list.expect("measured");
        assert_eq!(list.fits.len(), 30);
        assert!(list.fits.iter().filter(|f| f.kept).count() >= 20);
        assert!(list.refits.is_empty() && list.apertures.is_empty());
        assert!(list.refusal.is_none());
        // An unusable placement ends the list the same way.
        let (_, bad) = measure_raw_frame_and_list(
            &frame,
            &FrameOptions::default(),
            None,
            |_| Some(ListRequest::new(positions.clone(), 1.0)),
            |_| {
                Some(ListPlacement::new(
                    positions.clone(),
                    positions.clone(),
                    -4.0,
                    Vec::new(),
                    22.0,
                    2000.0,
                    4.0,
                ))
            },
        );
        let bad = bad.expect("measured");
        assert!(bad.refits.is_empty() && bad.apertures.is_empty());
        // An annulus that starts inside the largest disc (here the extra radius's, 18 + 0.75 > 18.5) is unusable too, and
        // one that starts at it is not.
        let placed = |start: f64| {
            ListPlacement::new(
                positions.clone(),
                positions.clone(),
                12.0,
                vec![18.0],
                start,
                2000.0,
                4.0,
            )
        };
        assert!(!placed(18.5).is_usable());
        assert!(placed(18.75).is_usable());
        let (_, overlapping) = measure_raw_frame_and_list(
            &frame,
            &FrameOptions::default(),
            None,
            |_| Some(ListRequest::new(positions.clone(), 1.0)),
            |_| Some(placed(18.5)),
        );
        let overlapping = overlapping.expect("measured");
        assert!(overlapping.refits.is_empty() && overlapping.apertures.is_empty());
        // The request refused (a tolerance that is not positive): `place` is not called.
        let called = std::cell::Cell::new(false);
        let (_, none) = measure_raw_frame_and_list(
            &frame,
            &FrameOptions::default(),
            None,
            |_| Some(ListRequest::new(positions.clone(), 0.0)),
            |_| {
                called.set(true);
                None
            },
        );
        assert!(none.is_none() && !called.get());
    }

    /// The second pass is seeded at the placed positions: seeds moved 0.6 px read their offsets from the placed seeds.
    #[test]
    fn the_refits_are_made_at_the_placed_seeds() {
        let (w, h) = (400, 400);
        let stars = scattered(30, w, h, 50.0, 45.0, (1500.0, 5000.0), 5);
        let mut p: Vec<f32> = integrated(w, h, &stars, 3.0)
            .iter()
            .map(|&v| v + 1000.0)
            .collect();
        add_noise(&mut p, 4.0, 6);
        let frame = raw(RawPlanes::Mono(p), w, h, 1);
        let positions: Vec<(f64, f64)> = stars.iter().map(|s| (s.0, s.1)).collect();
        let moved: Vec<(f64, f64)> = positions.iter().map(|&(x, y)| (x + 0.6, y)).collect();
        let (_, list) = measure_raw_frame_and_list(
            &frame,
            &FrameOptions::default(),
            None,
            |_| Some(ListRequest::new(positions.clone(), 1.0)),
            |_| {
                Some(ListPlacement::new(
                    moved.clone(),
                    moved[..5].to_vec(),
                    12.0,
                    Vec::new(),
                    22.0,
                    2000.0,
                    4.5,
                ))
            },
        );
        let list = list.expect("measured");
        assert_eq!(list.refits.len(), 30);
        assert_eq!(list.apertures.len(), 5);
        let mut offsets = Vec::new();
        for (r, m) in list.refits.iter().zip(&moved) {
            if r.accepted {
                // The refit's offset is against its placed seed, not the request's position.
                let from_seed = (r.x - m.0).hypot(r.y - m.1);
                assert!((r.centre_offset_px - from_seed).abs() < 1e-9, "{r:?}");
                offsets.push(r.centre_offset_px);
            }
        }
        assert!(offsets.len() >= 20);
        let median = crate::star_measure::tests::median(offsets.iter().copied());
        assert!((median - 0.6).abs() < 0.2, "median offset {median}");
        assert!(list.refits.iter().filter(|r| r.kept).count() >= 20);
    }

    /// The fit calls of both passes take the given unit correction: no growth curve runs, so the call's own aperture
    /// correction is `Some(1.0)` over no star.
    #[test]
    fn the_list_fits_take_the_given_unit_correction() {
        use crate::star_measure::list::{ListPlane, PassContext};
        let (w, h) = (400, 400);
        let stars = scattered(30, w, h, 50.0, 45.0, (1500.0, 5000.0), 5);
        let mut p: Vec<f32> = integrated(w, h, &stars, 3.0)
            .iter()
            .map(|&v| v + 1000.0)
            .collect();
        add_noise(&mut p, 4.0, 6);
        let frame = raw(RawPlanes::Mono(p), w, h, 1);
        let pm = measure_raw_frame(&frame, &FrameOptions::default(), None);
        let RawPlanes::Mono(plane) = &frame.planes else {
            unreachable!()
        };
        let input = ListPlane {
            plane,
            w,
            h,
            domain: RAW,
            mask: None,
        };
        let ctx = PassContext::new(&input, &pm, 1.0, None, None).expect("a context");
        let positions: Vec<(f64, f64)> = stars.iter().map(|s| (s.0, s.1)).collect();
        let pass = ctx.fit(&positions);
        assert!(pass.fits.iter().filter(|f| f.accepted).count() >= 20);
        assert_eq!(pass.aperture_correction, Some(1.0));
        assert_eq!(pass.aperture_stars, 0);
    }

    /// Athenaeum issue #46: `a_trailed_field_reads_trailed`. A trailed plane (`test_support::trail_plane_fixture`: 12 round
    /// stars among 120 trails of 20 px, on a 540 x 480 plane, scaled to ADU) read through the Analysis entry and judged by
    /// the verdict's `judge` on the signals the summary carries reads Trailed, on the brightest seeds' axis ratio (the trails
    /// are longer than the fit window, so |<chi>| and the eccentricity read round). It does not assert that the frame keeps
    /// no star: a Trailed frame keeps its figures (issue #29). The deleted test's own fixture, `trailed_field` (5 round
    /// stars), has fewer than ten voters at the head and reads Not measured, which `judge` never reads Trailed.
    #[test]
    fn a_trailed_field_with_enough_voters_reads_trailed_through_the_analysis_summary_and_the_judge() {
        use crate::star_measure::verdict::{judge, FrameSignals, Verdict, TRAIL_TOP_AXIS};
        let (w, h) = (540usize, 480usize);
        let (plane, _) = crate::test_support::trail_plane_fixture(w, h, 12, 120, 42);
        let adu: Vec<f32> = plane.iter().map(|v| v * 20_000.0).collect();
        let s = summary(&mono(adu, w, h), &FrameOptions::default());
        let signals = FrameSignals {
            measured: s.measured,
            chi: s.chi,
            ecc: s.median_eccentricity,
            top_axis: s.top_axis,
            second_image_light: s.second_image_light,
            streak_cover: Some(s.streak_cover),
            ring_tested: s.ring_tested,
            rings: s.rings,
        };
        let j = judge(&signals);
        assert!(s.measured, "the 12 round stars are voters: {signals:?}");
        assert!(
            j.verdicts.iter().any(|(v, _)| *v == Verdict::Trailed),
            "chi {:?}, ecc {:?}, top axis {:?} (bar {TRAIL_TOP_AXIS}): {:?}",
            s.chi,
            s.median_eccentricity,
            s.top_axis,
            j.verdicts
        );
    }

    /// Athenaeum issue #46: `a_donut_field_reads_defocused` and `the_measure_path_marks_the_donut_field_plane_defocused`. The two deleted
    /// scenes read no Defocused at the head, and that is the ring census's significance bar (a ring is counted only when a hole a tenth
    /// of the star's height stands five sigma out of the noise of the core's and the ring's means, `ring.rs`). Scene (a) is
    /// `test_support::donut_field(330, 100, 5)`: sixteen gain-1 annuli (8 × 2), whose depth sits under the bar, so the census tests none of them (0 of 0).
    /// Scene (b) is the fit module's own: eight such annuli in one row and two sharp Moffat stars (FWHM 2.6, beta 4, peak 0.3), noise 0.002,
    /// whose census tests only the two sharp stars and counts no ring (0 of 2). Both are scaled to ADU and read through the Analysis entry and judged
    /// on the summary's signals, as the six-times-brighter scene of the test above is.
    #[test]
    fn the_deleted_tests_gain_one_donut_planes_read_no_defocused_under_the_rings_significance_bar() {
        use crate::star_measure::verdict::{judge, FrameSignals, Verdict};
        let (w, h) = (330usize, 100usize);
        let o = FrameOptions::default();
        let read = |plane: Vec<f32>| {
            let adu: Vec<f32> = plane.iter().map(|v| v * 20_000.0).collect();
            let s = summary(&mono(adu, w, h), &o);
            let signals = FrameSignals {
                measured: s.measured,
                chi: s.chi,
                ecc: s.median_eccentricity,
                top_axis: s.top_axis,
                second_image_light: s.second_image_light,
                streak_cover: Some(s.streak_cover),
                ring_tested: s.ring_tested,
                rings: s.rings,
            };
            let defocused = judge(&signals).verdicts.iter().any(|(v, _)| *v == Verdict::Defocused);
            ((s.rings, s.ring_tested), defocused)
        };
        // (a) the shared fixture, gain 1
        let (census_a, defocused_a) = read(crate::test_support::donut_field(w, h, 5));
        assert_eq!((census_a, defocused_a), ((Some(0), Some(0)), false), "scene (a)");
        // (b) the fit module's scene: eight gain-1 annuli and two sharp stars
        let mut b = vec![0.05f32; w * h];
        for i in 0..8 {
            crate::test_support::add_donut_gain(&mut b, w, 30 + 35 * i, 30, 1.0);
        }
        let alpha = 2.6 / (2.0 * (2f64.powf(0.25) - 1.0).sqrt());
        let sharp_stars: Vec<MoffatStar> = [(100.0, 75.0), (220.0, 75.0)]
            .iter()
            .map(|&(x, y)| MoffatStar { x, y, amp: 0.3, alpha_x: alpha, alpha_y: alpha, theta: 0.0 })
            .collect();
        for (d, v) in b.iter_mut().zip(&moffat_field(w, h, &sharp_stars, 4.0, 0.0)) {
            *d += *v;
        }
        add_noise(&mut b, 0.002, 5);
        let (census_b, defocused_b) = read(b);
        assert_eq!((census_b, defocused_b), ((Some(0), Some(2)), false), "scene (b): no ring of the two sharp stars tested");
    }

    /// A donut plane (eight annular stars on a 330 x 100 plane, scaled to ADU) read through the Analysis entry carries the ring census
    /// in its summary, and the judge reads it Defocused; a frame of round stars is counted and clear. A mosaic is counted on its green
    /// sites.
    #[test]
    fn the_ring_census_reaches_the_analysis_summary_and_the_judge() {
        use crate::star_measure::verdict::{judge, FrameSignals, Verdict};
        let (w, h) = (330usize, 100usize);
        // the fixture's annuli, six times brighter so that a tenth of their depth stands out of the noise (the census's significance bar)
        let mut donuts = vec![0.05f32; w * h];
        for i in 0..16 {
            crate::test_support::add_donut_gain(&mut donuts, w, 30 + 35 * (i % 8), 30 + 35 * (i / 8), 6.0);
        }
        crate::test_support::add_noise(&mut donuts, 0.002, 5);
        let donuts: Vec<f32> = donuts.iter().map(|v| v * 20_000.0).collect();
        let o = FrameOptions::default();
        let s = summary(&mono(donuts, w, h), &o);
        let (ring, tested) = (s.rings.expect("counted"), s.ring_tested.expect("counted"));
        assert!(ring >= 5 && f64::from(ring) >= 0.25 * f64::from(tested), "{ring} of {tested}");
        let signals = FrameSignals {
            measured: s.measured,
            chi: s.chi,
            ecc: s.median_eccentricity,
            top_axis: s.top_axis,
            second_image_light: s.second_image_light,
            streak_cover: Some(s.streak_cover),
            ring_tested: s.ring_tested,
            rings: s.rings,
        };
        assert!(judge(&signals).verdicts.iter().any(|(v, _)| *v == Verdict::Defocused));
        // round stars: counted, no ring, no Defocused
        let round = summary(&mono_frame(60, 360, 300, 1000.0, 11), &o);
        assert_eq!(round.rings, Some(0));
        assert!(round.ring_tested.is_some_and(|n| n > 0));
        let signals = FrameSignals {
            measured: round.measured,
            ring_tested: round.ring_tested,
            rings: round.rings,
            ..Default::default()
        };
        assert!(!judge(&signals).verdicts.iter().any(|(v, _)| *v == Verdict::Defocused));
        // a mosaic of round stars is counted on its green sites
        let (mw, mh) = (360usize, 300usize);
        let mosaic = match mono_frame(60, mw, mh, 1000.0, 11).planes {
            RawPlanes::Mono(p) => p,
            _ => unreachable!(),
        };
        let cfa = RawFrame { planes: RawPlanes::Cfa { mosaic, pattern: BayerPattern::Rggb }, w: mw, h: mh, domain: RAW, flip_vertical: false, channels: 1 };
        let g = summary(&cfa, &o);
        assert!(g.ring_tested.is_some() && g.rings == Some(0), "{:?} {:?}", g.ring_tested, g.rings);
    }
}
