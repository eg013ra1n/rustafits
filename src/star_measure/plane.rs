//! The one path's plane driver (spec §4.5, §4.6): preparation, detection, the candidates, the windows, the screen, the
//! frame's gain, the fits in parallel and the frame figures, on one plane at one depth.
//!
//! Every detected seed stays in the list, in the detection's order (flux rank, brightest first); the list is never cut.
//! A seed is fitted only if the limit visits it (the candidates in rule D's order, until the voters reach N; `limit`),
//! it is not saturated in its start window and its pre-fit aperture SNR is at least `SCREEN_M` × ν₀ (the screen).
//! Every other seed stays `Unfitted`, with its window's half-flux radius where one was made. A *given* position
//! ([`super::fit_stars_at`], Task 8) is fitted as asked, outside the screen and the limit.
//!
//! The screen's value is the vote's formula for white pixels (`κ` 1, one site per pixel) on the data's own aperture
//! flux, so it is the largest aperture SNR the seed's data can reach (on a correlated plane the vote's own `κ >= 1` and
//! shot spreading only lower it): a star that votes had a pre-fit SNR of at least 0.846 ν₀ on the record (902 357
//! voters, S4), and the screen drops none of them.
//!
//! # References
//!
//! - Horvitz, D. G., & Thompson, D. J. (1952). A generalization of sampling without replacement from a finite
//!   universe. *Journal of the American Statistical Association*, 47, 663. (The weights R / visited of the star limit.)
//! - Kuk, A. Y. C. (1988). Estimation of distribution functions and medians under sampling with unequal
//!   probabilities. *Biometrika*, 75, 97. (The frame width as the weighted median of the voters' widths.)
//! - Howell, S. B. (1989). Two-dimensional aperture photometry: signal-to-noise ratio of point-source observations and
//!   optimal data-extraction techniques. *Publications of the Astronomical Society of the Pacific*, 101, 616. (The
//!   aperture SNR the screen and the vote both read.)
//! - Casertano, S., et al. (2000). WFPC2 Observations of the Hubble Deep Field South. *The Astronomical Journal*, 120,
//!   2747. (The noise of an aperture over correlated pixels: the vote's and the voters' SNR.)
//! - Anderson, J., & King, I. R. (2000). Toward high-precision astrometry with WFPC2. I. Deriving an accurate
//!   point-spread function. *Publications of the Astronomical Society of the Pacific*, 112, 1360. (The effective width
//!   the frame figure is the median of.)
//! - Janesick, J. R. (2007). *Photon Transfer: DN → λ*. SPIE Press. (The frame's gain, [`super::gain`].)
//! - Bertin, E., & Arnouts, S. (1996). SExtractor: Software for source extraction. *Astronomy and Astrophysics
//!   Supplement Series*, 117, 393. (A saturation flag per object, against a level in the image's own units: the
//!   per-star clipped-star test, [`super::sat`].)
//!
//! Programs read for the clipped-star test (no code taken; Siril is GPL and was read only): Siril
//! `src/algos/star_finder.c` at 2a724774d (the plateau test, `has_saturated` = the fitted amplitude beyond the frame's
//! range, the FWHM read without saturated stars); PixInsight PCL `PSFEstimator` (LocalNormalization's 0.75 × the
//! image maximum, a level relative to the frame); Rubin's instrument signature removal ("Instrument Signature Removal
//! and Calibration Products for the Rubin Legacy Survey of Space and Time", arXiv:2404.14516): the saturation flagged
//! on the raw frame and carried with the calibrated one as a mask, the alternative not taken here (the stack measures a
//! calibrated plane that carries no mask).

use std::sync::Arc;

use rayon::prelude::*;

use super::diagnostics::{RefusalCounts, RefusalReason};
use super::domain::{self, Domain, NoiseModel, NoiseSource, SkyLevel};
use super::photometry::{ApertureNoise, SaturationPlane};
use super::fit::one::{fit_one, fit_one_flagged, StarOutcome, NU0};
use super::sat::{self, StarSat, Verdict};
use super::fit::window::{
    brighter_nb, median, nb_masked, window_of, RingScratch, SeedGrid, Window, WindowStatus, HALF_MAX,
};
use super::fit::{self, Seed, StarFit, StarFlags};
use super::frame::{FrameAggregates, MIN_VOTERS};
use super::gain::{frame_gain, GainSource};
use super::seeds::DetectionReport;
use super::ring;
use super::shape;
use super::streak;
use super::photometry::{self, PLATEAU_RANGE};
use super::{figures, signals};
use super::FitParams;
use super::limit::BlockFloor;
use super::{install_in_span, limit, saturation_plane, seeds, PixelNoise, DEFAULT_THRESHOLD};
use crate::processing::cfa::green_phase;
use crate::stats::ScaleEstimator;
use crate::types::BayerPattern;

/// The screen's multiple of ν₀ (spec §4.6, E4h decision): a seed whose pre-fit SNR is under `SCREEN_M × ν₀` (12) is not
/// fitted.
pub(crate) const SCREEN_M: f64 = 0.6;
/// The screen reads the aperture out to this many start half-sizes (capped at [`HALF_MAX`]): a fit's window grows to
/// hold its star, and its aperture is 1.5 × its FWHM inside it.
const PRE_REACH: f64 = 4.0;
/// The screen's aperture radii step, px.
const PRE_STEP: f64 = 0.5;
/// The screen's smallest aperture radius, px (the vote's floor).
const PRE_FIRST_PX: f64 = 3.0;
/// The fewest pixels the screen's sky estimates need (a ring's median).
const PRE_MIN_RING: usize = 8;

/// What the one path is handed besides the plane. There is no `Default`: a host passes its own star limit (spec §4.9);
/// [`MeasureOptions::with_limit`] sets the record's other values.
///
/// ```compile_fail,E0599
/// let _ = astroimage::star_measure::MeasureOptions::default();
/// ```
#[derive(Debug, Clone, PartialEq)]
pub struct MeasureOptions {
    pub domain: Domain,
    /// The matched filter's threshold in σ of the detection noise ([`DEFAULT_THRESHOLD`], 6).
    pub detection_threshold: f64,
    /// The star limit N, counted in voters (spec §4.6). The detection list is never cut by it. 0 visits nothing: every
    /// seed stays `Unfitted` and the frame is `whole` only when there are no candidates; a host's range is 10 to
    /// 1 000 000. At 0 a seed the per-star clipped-star test flagged is not fitted apart either: it stays `Unfitted` and
    /// still carries SATURATED (with its clip and floor). That test's verdict fits (`sat::star_saturation`) still run at
    /// 0: they are the evidence the flags and floors are read from, not outcomes (Athenaeum #35 A5).
    pub max_stars: usize,
    /// A host's floor on the block (Athenaeum #37): the fits it keeps for registration, its budget and its cuts
    /// ([`BlockFloor`]). Rule D's block is the brightest candidates visited until ⌈N / 2⌉ voters and
    /// [`BlockFloor::stars`] fits [`BlockFloor::keeps`] too, whatever `stars` is against ⌈N / 2⌉, so a limit N under
    /// twice the budget still hands a reader of the block the budget's worth of stars after its own cuts; the rest keeps
    /// its own `N − ⌈N / 2⌉` voters, drawn over the candidates the longer block left. [`BlockFloor::NONE`] (what
    /// [`MeasureOptions::with_limit`] sets) leaves every bit as the limit alone gives it, and so does a frame whose first
    /// ⌈N / 2⌉ voters already hold `stars` kept fits. A host that reads no block passes none: the Analysis does, so none
    /// of its figures moves.
    pub block_floor: BlockFloor,
    /// The scale estimator the plane's sky statistic uses.
    pub scale_estimator: ScaleEstimator,
    /// The plane's pixel mask (`false` = absent); `None` = every pixel present. A mosaic's is its green sites, set by
    /// [`super::green::measure_green_sites`], which ignores this field.
    pub mask: Option<Vec<bool>>,
    /// The plane is one of a debayered colour image's: its pixel noise is mixed and the saturation test reads a plateau.
    pub colour: bool,
    /// The spatial correlation of the plane's pixel noise, stated by the caller. `White` (a sensor plane, raw or
    /// calibrated) also asks the detection for its event mask (spec §4.2, rule M).
    pub pixel_noise: PixelNoise,
    /// The share of the plane's pixels that are CFA sites of its own colour: 0.25 / 0.5 / 0.25 for a debayered RGGB
    /// plane's R / G / B. A flux-preserving interpolation spreads each site's shot noise over `1 / share` pixels, so a
    /// list star's aperture shot variance is `1 / share` times the white value ([`PlaneMeasurement::shot_spread`]).
    /// `None` (every plane whose pixels are sites) is 1; no figure of the measurement reads it.
    pub cfa_site_share: Option<f64>,
    /// Count the plane's ring stars ([`PlaneMeasurement::rings`] of [`PlaneMeasurement::ring_tested`] testable ones,
    /// [`super::ring`]): the Defocused verdict's evidence (Athenaeum #34) and starloom's gross defocus bar (Athenaeum #29). Off in
    /// [`MeasureOptions::with_limit`]; the Analysis entry ([`super::analysis_mode::measure_raw_frame`]) and starloom's stacking Measure
    /// ask. No figure of the measurement reads the counts.
    pub ring_census: bool,
}

impl MeasureOptions {
    /// The record's values for a sensor plane (mono, or a mosaic's green sites) in the calibrated domain, with the host's
    /// star limit; a host sets the other fields by struct update (the record has no noise or sky to pass: the plane
    /// measures its own).
    pub fn with_limit(max_stars: usize) -> MeasureOptions {
        MeasureOptions {
            domain: Domain::Calibrated { gain_e_per_unit: None, ceiling: None },
            detection_threshold: DEFAULT_THRESHOLD,
            max_stars,
            block_floor: BlockFloor::NONE,
            scale_estimator: ScaleEstimator::Bwmv,
            mask: None,
            colour: false,
            pixel_noise: PixelNoise::White,
            cfa_site_share: None,
            ring_census: false,
        }
    }
}

/// One seed's outcome, in the detection list's order.
#[derive(Debug, Clone)]
pub struct SeedOutcome {
    /// The detected seed.
    pub seed: Seed,
    /// Why the seed is not an accepted star; `None` = accepted. `Unfitted` is a seed the screen skipped or the limit did
    /// not visit (spec §4.6), `Border` and `NoFlux` ones whose window could not be made.
    pub reason: Option<RefusalReason>,
    /// The fit: whole for an accepted star, what is known for a refused one, NaN elsewhere. `pre_snr` is the screen's
    /// value wherever the screen ran; the flags carry VOTER, GAUSSIAN, SATURATED, EXTENDED and BLOCK. An accepted star's
    /// `signal`, `area`, `sky_ring`, `sky_ring_sigma`, `sky_ring_n`, `ap` and `hfr` are the ring pass's
    /// (`figures::keep_ring_fields`): `signal` is the model flux in the FWTM times the plane's applied `c`; on a plane
    /// under [`MIN_VOTERS`] voters, which runs no ring pass, `signal` is the model flux alone and the ring fields are
    /// NaN / 0 (not measured).
    pub fit: StarFit,
    /// The seed is a candidate (`limit`).
    pub candidate: bool,
    /// The limit visited the seed (and kept its result): its window was tried (a `Border` or `NoFlux` window ends the
    /// visit, no screen ran; otherwise the screen ran).
    pub visited: bool,
    /// The fit ran: the window was made and the screen let the seed through (an accepted star, or a refused fit).
    pub fitted: bool,
    /// The half-flux radius of the seed's start window, px; NaN where no window was made.
    pub s_half: f64,
    /// The window's half-size at the end of the fit, px (the start window's where no fit ran; 0 for an unvisited seed).
    pub half: usize,
    pub n_pix: usize,
    pub n_clipped: usize,
    /// The major axis's angle as the solver left it (`par[6]`, plus π/2 when the second width is the larger), not folded
    /// into `[-π/2, π/2)` as [`StarFit::theta`] is: the angle the probe's dumps carry. NaN where no fit ran.
    pub theta_solved: f64,
    /// The solver's iterations and model evaluations over the whole fit.
    pub lm_iters: usize,
    pub lm_evals: usize,
    /// The reduced χ² against the noise with the model-error floor, the reduced Pearson χ² against the noise alone and
    /// Δχ² of the Gaussian limit's test (NaN where not computed).
    pub chi2: f64,
    pub chi2_pearson: f64,
    pub dchi2: f64,
    /// The seed's local clip (Athenaeum #35, `sat`), working units: the least of the plane's tie level and the `pixel0`
    /// of the certified clipped cores nearest it; infinite when the plane shows no clip (and on given positions, which
    /// read the tie alone).
    pub sat_clip: f64,
    /// The level from which a pixel of the seed's windows is saturated (its floor): the local clip on a tie, else the
    /// local clip less the clip's own pixel scatter; infinite when there is no clip.
    pub sat_floor: f64,
}

impl SeedOutcome {
    /// The star is accepted by the fit of record.
    pub fn accepted(&self) -> bool {
        self.reason.is_none()
    }

    /// The star is accepted and votes for the frame figure.
    pub fn voter(&self) -> bool {
        self.reason.is_none() && self.fit.flags.voter()
    }

    /// The per-star clipped-star test flagged the star (Athenaeum #35, `sat`): it is fitted apart for the list, flagged
    /// SATURATED, never a candidate and never visited by the limit (a seed the one path flagged by its start or grown
    /// window is a candidate). No frame figure and no verdict signal reads its fit; the tie rule before #35 left these
    /// stars `Unfitted`.
    pub fn clip_flagged(&self) -> bool {
        self.fit.flags.saturated() && !self.candidate && !self.visited
    }

    pub(crate) fn unvisited(seed: Seed, candidate: bool) -> SeedOutcome {
        SeedOutcome {
            seed,
            reason: Some(RefusalReason::Unfitted),
            fit: StarFit { weight: 0.0, ..StarOutcome::blank().fit },
            candidate,
            visited: false,
            fitted: false,
            s_half: f64::NAN,
            half: 0,
            n_pix: 0,
            n_clipped: 0,
            theta_solved: f64::NAN,
            lm_iters: 0,
            lm_evals: 0,
            chi2: f64::NAN,
            chi2_pearson: f64::NAN,
            dchi2: f64::NAN,
            sat_clip: f64::INFINITY,
            sat_floor: f64::INFINITY,
        }
    }
}

/// One plane's measurement by the one path.
#[derive(Debug, Clone)]
pub struct PlaneMeasurement {
    /// One outcome per detected seed, in the detection's order (flux rank, brightest first). Never cut.
    pub stars: Vec<SeedOutcome>,
    /// The frame figures over the voters.
    pub frame: FrameAggregates,
    /// The plane's noise, in the working units (a mosaic's is its green phase's).
    pub noise: NoiseModel,
    /// The plane's sky statistic, in the plane's native units (a mosaic's is its green phase's).
    pub sky: SkyLevel,
    /// The seeds the detection returned (`stars.len()`).
    pub seeds: usize,
    /// The seeds the detection found. The list is never cut, so this is `seeds`.
    pub found: usize,
    /// The candidates (`limit`), the candidates the limit visited, and whether it visited every one (then every
    /// weight is 1 and the figures are the uncapped ones).
    pub candidates: usize,
    pub visited: usize,
    pub whole: bool,
    /// The frame's gain, e⁻ per working ADU, `None` when it has no photon term, and where it came from.
    pub gain: Option<f64>,
    pub gain_source: GainSource,
    /// The detection's extended (knot) flag of each seed, in list order, and their count. (The seeds themselves, in
    /// native pixels, are `stars[i].seed`.)
    pub seed_extended: Vec<bool>,
    pub extended_seeds: usize,
    /// What the detection measured besides its seeds; `None` when no detection ran.
    pub detection: Option<DetectionReport>,
    /// The seeds not accepted, by reason (`refused.accounted(accepted) == seeds`).
    pub refused: RefusalCounts,
    /// The solver's iterations and model evaluations over the plane.
    pub lm_iters: usize,
    pub lm_evals: usize,
    /// The plane's aperture correction `c`: the median growth-curve ratio over its isolated, unsaturated stars (Plan A
    /// Task 10), the factor every voter's flux of the frame figure carries. The numbers are the ones the voter figures'
    /// pass measured, the same call and the same `c`, read once for the whole plane (accepted fits, not only voters).
    /// `None` when the plane has no `c` of its own to apply: fewer than 5 stars qualified (floor: `c = 1` was used),
    /// a mosaic (its `c` is [`Self::reported_aperture_correction`], never applied), or a frame under
    /// [`MIN_VOTERS`] voters, whose voter figures the driver does not read (no ring, no growth).
    pub aperture_correction: Option<f64>,
    /// The standard error of [`Self::aperture_correction`], `1.2533 · 1.4826 · MAD / sqrt(n)` of its ratios; `Some`
    /// exactly when `aperture_correction` is.
    pub aperture_se: Option<f64>,
    /// The qualifying stars [`Self::aperture_correction`] is the median over (5 to 64); `Some` exactly when
    /// `aperture_correction` is.
    pub aperture_stars: Option<usize>,
    /// A mosaic's `c` measured on its green sites (the growth read on them alone), reported and never applied: the
    /// fits' signals do not carry it. `None` off a mosaic, under 5 qualifiers and on a frame that is not measured.
    pub reported_aperture_correction: Option<f64>,
    /// The stars [`Self::reported_aperture_correction`] is the median over; the qualifier count (1 to 4) when that is
    /// `None`; 0 off a mosaic.
    pub reported_aperture_stars: usize,
    /// The standard error of [`Self::reported_aperture_correction`].
    pub reported_aperture_se: Option<f64>,
    /// The plane's near-clip floor as the released path measured it (Task 10c, R10c-10), as a fraction of the saturation
    /// range above the sky, `(floor - bg) / range`: the lowest value at which this plane's own clipped evidence shows a
    /// clip (a tied plane maximum, and the cores of verdicts flagged both by amplitude and by plateau clip). `None`
    /// when the plane shows none. Reported only: no figure reads it; the list entry classes its stars near-clip by it.
    pub clip_floor: Option<f64>,
    /// How many pieces of evidence set [`Self::clip_floor`].
    pub clip_evidence: usize,
    /// The plane's lowest saturation floor, in working units (Athenaeum #35, `sat`): the least of its seeds' floors
    /// ([`SeedOutcome::sat_floor`]; the tied plane maximum on a raw plane with an ADC clip), infinite when the plane shows
    /// no clip. Each star is judged and fitted at its own floor; what reads the plane's pixels rather than its stars (the
    /// mono gain cells, the list entry's positions with no detection) reads this one.
    pub sat_level: f64,
    /// The clip evidence behind the floors: 1 for a tie, plus the certified clipped cores.
    pub sat_evidence: usize,
    /// The plane's pixel-noise correlation `rho` (the matched filter's own read) the aperture SNR's `kappa(A)` sums;
    /// `None` on a plane stated white and where the read failed. The fit's own SNR (the vote) and the voters' SNR read
    /// it (Casertano et al. 2000).
    pub rho: Option<[[f64; 5]; 5]>,
    /// The plane's noise by position ([`domain::noise_by_position`], Athenaeum issue #42), what every fit, window and
    /// screen of the measurement read, and what the list entry's refits at given positions read; `None` on a plane the gate
    /// leaves out (a raw plane) and where the plane has no shape. A mosaic's is its green phase's.
    pub(crate) position_noise: Option<Arc<domain::PositionNoise>>,
    /// The aperture shot noise's spreading by a debayered plane's CFA site share, `1 / share` (1 when the pixels are
    /// sites). Read by the same SNRs as [`Self::rho`].
    pub shot_spread: f64,
    /// The ring census ([`super::ring`], Athenaeum #34): the testable stars among the plane's brightest ones (at most
    /// [`super::ring::TESTED_WANTED`]), counted over every detection seed, not the limit's sample. The Defocused verdict's evidence
    /// ([`crate::star_measure::verdict::judge`]); `None` unless [`MeasureOptions::ring_census`] asked, `Some(0)` for a plane with no
    /// testable star. A mosaic's are counted on its green sites. Reported only: no figure reads them.
    pub ring_tested: Option<u32>,
    /// The ring stars among [`PlaneMeasurement::ring_tested`]: a core darker than the ring around it, a filled annulus (the pupil's image of a
    /// star far out of focus). `None` as `ring_tested` is.
    pub rings: Option<u32>,
    /// The judged seeds ([`super::streak`], Athenaeum #29): every seed whose fit window was tried, accepted or refused
    /// (every outcome but [`RefusalReason::Unfitted`]). Counted on every path (a mosaic's on its green sites). Reported
    /// only: no figure reads it.
    pub judged: usize,
    /// The streak share ([`super::streak`]): the judged seeds the fit refused as a streak (`Line`, `Runaway`,
    /// `CentreAtRim`, `CentreMoved`), as a share of the judged ones, each weighted by its design weight (the star
    /// limit's; Horvitz & Thompson 1952). `None` when no seed was judged. Reported only.
    pub streak_share: Option<f64>,
    /// The streak cover ([`super::streak`]): the streaked cells (at least 5 judged seeds, weighted streak share over one
    /// half) as a share of all 64 cells of the plane (8 × 8 equal cells), the share of the field's area where streaks
    /// are the majority. One straight line crosses at most 15 cells, so it reads at most 15 / 64 = 0.234 (the bound is per
    /// line: two parallel trails can read up to about 30 / 64); a sparse field cannot read as grossly trailed by one
    /// line. Reported only.
    pub streak_cover: f64,
}

impl PlaneMeasurement {
    /// The accepted stars, in list order.
    pub fn accepted(&self) -> impl Iterator<Item = &SeedOutcome> {
        self.stars.iter().filter(|s| s.accepted())
    }

    /// The voters, in list order.
    pub fn voters(&self) -> impl Iterator<Item = &SeedOutcome> {
        self.stars.iter().filter(|s| s.voter())
    }
}

/// Everything the fits of one plane read.
pub(crate) struct Inputs<'a> {
    /// The fit's plane, in working units.
    pub data: &'a [f32],
    pub mask: Option<&'a [bool]>,
    pub w: usize,
    pub h: usize,
    /// The detection list (never cut) and its extended flags (list order; may be empty = all false).
    pub seeds: &'a [Seed],
    pub extended: &'a [bool],
    pub noise: &'a NoiseModel,
    /// The plane's noise by position ([`domain::noise_by_position`], Athenaeum issue #42): `None` = every seed reads
    /// `noise` as it is (a raw plane, a plane with no shape).
    pub position_noise: Option<&'a Arc<domain::PositionNoise>>,
    pub gain: f64,
    /// The level from which a pixel is saturated where no per-star floor is given (given positions), and the plane's
    /// lowest floor otherwise; infinite when the plane has no clipped level.
    pub sat_level: f64,
    /// The plane's per-star saturation (Athenaeum #35, [`sat::star_saturation`]): each seed's floor and verdict.
    /// `None` on given positions: every seed reads `sat_level` and none is judged.
    pub sat: Option<&'a StarSat>,
    /// The star limit N, counted in voters.
    pub max_stars: usize,
    /// The host's floor on the block ([`MeasureOptions::block_floor`]).
    pub block_floor: BlockFloor,
    /// The noise correlation and shot spreading that the fit's own SNR and the voters' SNR read. [`assemble`] sets it
    /// from the plane it is assembling; given positions state the caller's ([`super::FitStarsOptions::aperture_noise`]).
    pub snr_noise: ApertureNoise,
}

impl Inputs<'_> {
    /// The noise seed `i`'s window, screen and fit read: the plane's, times the shape's factor at the seed when the plane
    /// has one (the plane's own bits otherwise).
    pub(crate) fn noise_at(&self, i: usize) -> NoiseModel {
        let s = &self.seeds[i];
        domain::noise_at(self.noise, self.position_noise.map(|p| &**p), s.x, s.y)
    }

    /// Seed `i`'s floor: the level from which a pixel of its windows is saturated.
    pub(crate) fn floor(&self, i: usize) -> f64 {
        self.sat.map_or(self.sat_level, |s| s.floor(i))
    }

    /// Seed `i`'s verdict (`Clear` on given positions).
    pub(crate) fn verdict(&self, i: usize) -> Verdict {
        self.sat.map_or(Verdict::Clear, |s| s.verdict(i))
    }
}

/// The aperture SNR of seed `i` before its fit, and whether its start window holds a saturated pixel (spec §4.6): the
/// vote's formula (Howell 1989: `S / sqrt(S / g + n σ² (1 + n / n_ring))`) on the data's own aperture flux
/// `S = Σ (d − bg)` over the pixels within radius `r` of the seed, at the largest value over `r = 3, 3.5, …` up to
/// `PRE_REACH` × the start half (at most [`HALF_MAX`]). The sky is the lowest of the window's growth-curve sky and the
/// medians of the reach window's and the start window's outer quarters (a start window of a wide star holds its wings,
/// which lifts the growth curve's sky); each choice errs upward (a lower sky, the maximum over `r`, the larger ring's
/// count), the side that keeps a candidate voter in the fit list. NaN when there is no sky or ring estimate (such a seed
/// is fitted). A saturated window gives `(NaN, true)`.
#[allow(clippy::too_many_arguments)]
fn prescreen(
    data: &[f32],
    mask: Option<&[bool]>,
    w: usize,
    seeds: &[Seed],
    grid: &SeedGrid,
    i: usize,
    win: &Window,
    sigma: f64,
    gain: f64,
    sat_level: f64,
    sc: &mut RingScratch,
) -> (f64, bool) {
    let sd = &seeds[i];
    let h = (data.len() / w) as i64;
    let (cx, cy) = (sd.x.round() as i64, sd.y.round() as i64);
    let (off_x, off_y) = (sd.x - cx as f64, sd.y - cy as f64);
    let half = win.half as i64;
    let r_start2 = (half as f64 + 0.5).powi(2);
    let reach = ((PRE_REACH * half as f64).ceil() as i64).clamp(half, HALF_MAX as i64);
    let hw = reach as f64;
    let r_in2 = (hw + 0.5).powi(2);
    let ring_r2 = (0.75 * hw).powi(2);
    let ring0_r2 = (0.75 * half as f64).powi(2);
    brighter_nb(seeds, grid, i, 2.0 * (hw + 1.5), true, &mut sc.nb);
    let nbins = (hw / PRE_STEP).ceil() as usize + 2;
    let mut sum = vec![0.0f64; nbins];
    let mut cnt = vec![0usize; nbins];
    let mut ring: Vec<f64> = Vec::new();
    let mut ring0: Vec<f64> = Vec::new();
    let mut saturated = false;
    for dy in -reach..=reach {
        let y = cy + dy;
        if y < 0 || y >= h {
            continue;
        }
        for dx in -reach..=reach {
            let r2i = (dx * dx + dy * dy) as f64;
            if r2i > r_in2 {
                continue;
            }
            let x = cx + dx;
            if x < 0 || x >= w as i64 {
                continue;
            }
            let idx = y as usize * w + x as usize;
            if !(data[idx].is_finite() && mask.map_or(true, |m| m[idx]))
                || nb_masked(&sc.nb, dx as f64 - off_x, dy as f64 - off_y)
            {
                continue;
            }
            let v = data[idx] as f64;
            if v >= sat_level {
                // the fit's own start window decides the saturation; the reach window's pixels beyond it do not count
                if r2i <= r_start2 {
                    saturated = true;
                }
                continue;
            }
            if r2i >= ring_r2 {
                ring.push(v);
            }
            if r2i >= ring0_r2 && r2i <= r_start2 {
                ring0.push(v);
            }
            let r = ((dx as f64 - off_x).powi(2) + (dy as f64 - off_y).powi(2)).sqrt();
            let k = ((r / PRE_STEP).floor() as usize).min(nbins - 1);
            sum[k] += v;
            cnt[k] += 1;
        }
    }
    if saturated {
        return (f64::NAN, true);
    }
    // the reach window's outer quarter, or the start window's (the fit's own ring) where neighbours mask the former
    let n_ring = ring.len().max(ring0.len());
    let mut bg = win.bg;
    for r in [&mut ring, &mut ring0] {
        if r.len() >= PRE_MIN_RING {
            let m = median(r);
            bg = if bg.is_finite() { bg.min(m) } else { m };
        }
    }
    if n_ring < PRE_MIN_RING || !bg.is_finite() {
        return (f64::NAN, false);
    }
    let sig2 = sigma * sigma;
    let (mut s_flux, mut n_ap) = (0.0f64, 0usize);
    let mut best = f64::NEG_INFINITY;
    let first = (PRE_FIRST_PX / PRE_STEP).round() as usize;
    for k in 0..nbins {
        s_flux += sum[k];
        n_ap += cnt[k];
        let r_out = (k + 1) as f64 * PRE_STEP;
        if k + 1 >= first && r_out <= hw + PRE_STEP && n_ap > 0 {
            let flux = s_flux - bg * n_ap as f64;
            let var = flux.max(0.0) / gain + n_ap as f64 * sig2 * (1.0 + n_ap as f64 / n_ring as f64);
            if var > 0.0 {
                best = best.max(flux / var.sqrt());
            }
        }
    }
    (if best.is_finite() { best } else { f64::NAN }, false)
}

/// Seed `i`'s outcome, a candidate the limit visits: its window, then the screen, then the fit. Its weight and BLOCK bit
/// are the limit's to set.
fn outcome_of(inp: &Inputs, grid: &SeedGrid, i: usize, sc: &mut RingScratch) -> SeedOutcome {
    let seed = inp.seeds[i];
    let mut out = SeedOutcome::unvisited(seed, true);
    let noise = inp.noise_at(i);
    let sigma = noise.sigma;
    let win = window_of(inp.data, inp.mask, inp.w, inp.h, inp.seeds, grid, i, sigma, sc);
    out.visited = true;
    out.s_half = win.s_half;
    out.half = win.half;
    match win.status {
        WindowStatus::NoFlux => {
            out.reason = Some(RefusalReason::NoFlux);
            return out;
        }
        WindowStatus::Border => {
            out.reason = Some(RefusalReason::Border);
            return out;
        }
        WindowStatus::Ok => {}
    }
    let (pre, saturated) =
        prescreen(inp.data, inp.mask, inp.w, inp.seeds, grid, i, &win, sigma, inp.gain, inp.floor(i), sc);
    out.fit.pre_snr = Some(pre);
    if saturated || (pre.is_finite() && pre < SCREEN_M * NU0) {
        if saturated {
            out.fit.flags |= StarFlags::SATURATED;
        }
        return out;
    }
    let mut o = fit_one(
        inp.data, inp.mask, inp.w, inp.h, inp.seeds, grid, i, &win, &noise, inp.gain, inp.floor(i), &inp.snr_noise, sc,
    );
    o.fit.pre_snr = Some(pre);
    take_fit(&mut out, o, inp.extended.get(i).copied().unwrap_or(false));
    out
}

/// The major axis's angle as the solver left it: `par[6]`, plus π/2 when the second width is the larger.
pub(crate) fn theta_solved(o: &StarOutcome) -> f64 {
    if o.par[5] > o.par[4] {
        o.par[6] + std::f64::consts::FRAC_PI_2
    } else {
        o.par[6]
    }
}

/// What a fit adds to its seed's outcome: the fit and its bookkeeping, `extended` marking an extended seed.
fn take_fit(out: &mut SeedOutcome, mut o: StarOutcome, extended: bool) {
    if extended {
        o.mark_extended();
    }
    out.fitted = true;
    out.reason = o.reason;
    out.fit = o.fit;
    out.half = o.half;
    out.n_pix = o.n_pix;
    out.n_clipped = o.n_clipped;
    out.theta_solved = theta_solved(&o);
    out.lm_iters = o.iters;
    out.lm_evals = o.evals;
    out.chi2 = o.chi2;
    out.chi2_pearson = o.chi2_pearson;
    out.dchi2 = o.dchi2;
}

/// Seed `i` as a given position: its window and its fit, outside the screen and the limit (spec §4.9: a given position
/// is fitted as asked). The list entry also asks it for a detected star the limit or the screen left unfitted, at the
/// star's own floor in [`Inputs::sat_level`]: the fit is then [`outcome_of`]'s, bit for bit (Athenaeum issue #79). A window that could not be made ends it, as in [`outcome_of`]; a saturated start window does not:
/// the fit leaves the clipped pixels out and flags the star. Its weight is 1.
pub(crate) fn outcome_given(inp: &Inputs, grid: &SeedGrid, i: usize, sc: &mut RingScratch) -> SeedOutcome {
    let mut out = SeedOutcome::unvisited(inp.seeds[i], false);
    out.fit.weight = 1.0;
    let noise = inp.noise_at(i);
    let win = window_of(inp.data, inp.mask, inp.w, inp.h, inp.seeds, grid, i, noise.sigma, sc);
    out.visited = true;
    out.s_half = win.s_half;
    out.half = win.half;
    match win.status {
        WindowStatus::NoFlux => {
            out.reason = Some(RefusalReason::NoFlux);
            return out;
        }
        WindowStatus::Border => {
            out.reason = Some(RefusalReason::Border);
            return out;
        }
        WindowStatus::Ok => {}
    }
    let mut o = fit_one(
        inp.data, inp.mask, inp.w, inp.h, inp.seeds, grid, i, &win, &noise, inp.gain, inp.sat_level, &inp.snr_noise, sc,
    );
    o.fit.weight = 1.0;
    take_fit(&mut out, o, inp.extended.get(i).copied().unwrap_or(false));
    out
}

/// Seed `i` as a star the per-star test flagged (Athenaeum #35, [`sat`]): outside the limit and the screen, it is fitted
/// for the list without its pixels at or above its own level ([`fit_one_flagged`]: β held at 4, no vote), flagged
/// SATURATED, at weight 1. A verdict that refused the core (`MostlySaturated`) is that refusal, flagged; a window that
/// could not be made ends it, flagged. It is never a candidate, never visited and never a voter.
fn outcome_flagged(inp: &Inputs, grid: &SeedGrid, i: usize, sc: &mut RingScratch) -> SeedOutcome {
    let mut out = SeedOutcome::unvisited(inp.seeds[i], false);
    out.fit.flags |= StarFlags::SATURATED;
    out.fit.weight = 1.0;
    let level = match inp.verdict(i) {
        Verdict::Flagged { level } => level,
        Verdict::Refused => {
            out.reason = Some(RefusalReason::MostlySaturated);
            return out;
        }
        Verdict::Clear => unreachable!("only a flagged seed is fitted apart"),
    };
    let noise = inp.noise_at(i);
    let win = window_of(inp.data, inp.mask, inp.w, inp.h, inp.seeds, grid, i, noise.sigma, sc);
    out.s_half = win.s_half;
    out.half = win.half;
    match win.status {
        WindowStatus::NoFlux => {
            out.reason = Some(RefusalReason::NoFlux);
            return out;
        }
        WindowStatus::Border => {
            out.reason = Some(RefusalReason::Border);
            return out;
        }
        WindowStatus::Ok => {}
    }
    let mut o = fit_one_flagged(
        inp.data, inp.mask, inp.w, inp.h, inp.seeds, grid, i, &win, &noise, inp.gain, level, &inp.snr_noise, sc,
    );
    o.fit.weight = 1.0;
    o.fit.flags |= StarFlags::SATURATED;
    take_fit(&mut out, o, inp.extended.get(i).copied().unwrap_or(false));
    debug_assert!(!out.voter(), "a flagged star never votes");
    out
}

/// The parity `p` when `mask` is exactly the checkerboard `(x + y) & 1 == p` of a `w x h` plane (a mosaic's green sites:
/// 1 for RGGB and BGGR, 0 for GRBG and GBRG), read in one pass that stops at the first pixel that is not. `None` for any
/// other mask and for a plane under 2 x 2.
fn checkerboard_parity(mask: &[bool], w: usize, h: usize) -> Option<usize> {
    if w < 2 || h < 2 || mask.len() != w * h {
        return None;
    }
    // mask[0] is (0, 0), parity 0: true there means parity 0
    let p = usize::from(!mask[0]);
    mask.chunks_exact(w)
        .enumerate()
        .all(|(y, row)| row.iter().enumerate().all(|(x, &m)| m == (((x + y) & 1) == p)))
        .then_some(p)
}

/// The plane's noise by position, where [`domain::noise_by_position`] says the domain has one and the plane has a noise
/// of its own to scale: the shape of `plane` (the plane the noise model was measured on), read at the native position
/// `step * p + offset` (a mosaic's green phase: 2 and 0.5). `footprint` is a second region the shape reads (a pixel
/// outside it is absent: LN's coverage, outside which the plane holds zero fill).
///
/// A mask that is exactly a green-site checkerboard (a mosaic measured on its green sites) leaves every 5 x 5
/// neighbourhood of the native plane with absent pixels, so no cell would have a sample: the shape is built on the green
/// phase plane as [`super::green`]'s own measurement builds it (step 2, offset 0.5), the footprint read at the phase's
/// pixels. Any other mask is used as it is.
#[allow(clippy::too_many_arguments)]
pub(crate) fn position_noise_of(
    plane: &[f32],
    mask: Option<&[bool]>,
    footprint: Option<&[bool]>,
    w: usize,
    h: usize,
    domain: &Domain,
    noise: &NoiseModel,
    step: f64,
    offset: f64,
    pool: Option<&Arc<rayon::ThreadPool>>,
) -> Option<Arc<domain::PositionNoise>> {
    if !domain::noise_by_position(domain) || !(noise.sigma.is_finite() && noise.sigma > 0.0) {
        return None;
    }
    let footprint = footprint.filter(|f| f.len() == w * h);
    let parity = if step == 1.0 && offset == 0.0 { mask.and_then(|m| checkerboard_parity(m, w, h)) } else { None };
    if let Some(parity) = parity {
        // the pattern whose green sites have this parity: G1 of the phase is at column `parity` of an even row
        let pattern = if parity == 1 { BayerPattern::Rggb } else { BayerPattern::Grbg };
        return install_in_span(pool, || {
            let (phase, pw, ph) = green_phase(plane, w, h, pattern);
            let inside: Option<Vec<bool>> = footprint.map(|f| {
                (0..pw * ph).map(|i| f[(2 * (i / pw)) * w + 2 * (i % pw) + parity]).collect()
            });
            domain::PositionNoise::build(
                &phase,
                None,
                pw,
                ph,
                inside.as_deref(),
                2.0,
                super::green::SUPERPIXEL_CENTRE_OFFSET,
            )
        })
        .map(Arc::new);
    }
    install_in_span(pool, || domain::PositionNoise::build(plane, mask, w, h, footprint, step, offset)).map(Arc::new)
}

/// What a call on given positions reads of its plane, prepared as [`measure_plane`] prepares one: the background mesh's
/// noise model, the saturation plane, the saturation level and the gain, all in working units.
struct GivenStats {
    noise: NoiseModel,
    position_noise: Option<Arc<domain::PositionNoise>>,
    saturation: SaturationPlane,
    gain: f64,
    sat_level: f64,
}

/// The statistics of `working` (the native `plane` converted by `opts.domain`) a given-positions call reads. The
/// saturation level is `opts.sat_level` when the caller has it, the gain `opts.gain_e_per_working_adu` when it is a
/// positive number: both are the frame's own otherwise ([`frame_gain`]), the one gain [`measure_plane`] reads.
///
/// The level's fallback is the tie rule alone ([`sat::tie_level`]). The per-star test needs the detection's seeds and
/// its field width, and a given-positions call has neither; the caller's positions are not the plane's detection (a
/// list of chosen stars holds few or no clipped cores, so its own evidence would miss the clip the plane shows, as the
/// list entry's floor does, [`super::list`]). A caller that measured the plane passes its
/// [`PlaneMeasurement::sat_level`]; LN's fits on given positions keep the tie rule and their own saturation cuts.
fn given_stats(
    plane: &[f32],
    working: &[f32],
    w: usize,
    h: usize,
    mask: Option<&[bool]>,
    opts: &super::FitStarsOptions,
    pool: Option<&Arc<rayon::ThreadPool>>,
) -> GivenStats {
    let mesh = install_in_span(pool, || domain::background_mesh(working, w, h, mask, true));
    let noise = domain::noise_model_with(working, w, h, Some(&mesh), pool).0;
    let sky = install_in_span(pool, || domain::sky_level(plane, w, h, &opts.domain, opts.scale_estimator));
    let saturation = install_in_span(pool, || saturation_plane(working, mask, &noise, &sky, &opts.domain, opts.colour));
    let sat_level = opts.sat_level.unwrap_or_else(|| sat::tie_level(&saturation));
    let gain = match opts.gain_e_per_working_adu.filter(|g| g.is_finite() && *g > 0.0) {
        Some(g) => g,
        None => frame_gain(working, w, h, mask, sat_level, &opts.domain, &sky, &noise, pool).0,
    };
    let position_noise = position_noise_of(working, mask, opts.footprint, w, h, &opts.domain, &noise, 1.0, 0.0, pool);
    GivenStats { noise, position_noise, saturation, gain, sat_level }
}

/// The aperture correction's inputs of a given-positions call, in working units: the caller's `full_scale` (native)
/// converted once here, the plane's own saturation plane when the caller states none, and the one gain. `stats` is
/// `None` only when the caller states both the clip and the gain.
fn given_correction<'a>(
    opts: &'a super::FitStarsOptions<'a>,
    stats: Option<&'a GivenStats>,
    ring_fwhm: Option<f64>,
) -> fit::Correction<'a> {
    let scale = figures::working_scale(&opts.domain);
    let stated = opts.gain_e_per_working_adu.filter(|g| g.is_finite() && *g > 0.0);
    fit::Correction {
        flux: opts.flux_correction,
        // a caller that states its own clip (`full_scale`) has no use for the plane's saturation plane
        saturation: if opts.full_scale.is_none() { stats.map(|s| &s.saturation) } else { None },
        full_scale: opts.full_scale.map(|f| f * scale),
        footprint: opts.footprint,
        ring_fwhm,
        gain: stated.or(stats.map(|s| s.gain)),
        noise: opts.aperture_noise,
        ..Default::default()
    }
}

/// The plane's own inputs for fitting given positions, as [`measure_plane`] prepares them and nothing else of it: the
/// working copy, the background mesh, the noise model, the sky, the saturation plane, the saturation level and the
/// gain. `plane` is native in `opts.domain`; everything after the conversion (the fits, `full_scale`, the gain) is in
/// working units, in this one place. `opts.sat_level` and `opts.gain_e_per_working_adu` win when the caller already has
/// them. The saturation test's colour switch and the sky's scale estimator are `opts`', as `measure_plane`'s are.
///
/// `next` names the seeds to fit, round by round ([`super::fit_stars_in_rounds`]). The plane is prepared once, every seed
/// is a neighbour in every round, and the outcome is in seed order whatever the rounds were.
pub(crate) fn fit_at(
    plane: &[f32],
    w: usize,
    h: usize,
    seeds: &[Seed],
    opts: &super::FitStarsOptions,
    pool: Option<&Arc<rayon::ThreadPool>>,
    next: &mut dyn FnMut(&[StarFit]) -> Vec<usize>,
) -> super::FitOutcome {
    let mask_bad = super::mask_mismatch(opts.mask.as_deref(), w, h);
    let mask = if mask_bad { None } else { opts.mask.as_deref() };
    let seeds: &[Seed] = if mask_bad { &[] } else { seeds };
    if seeds.is_empty() {
        return figures::blank_outcome(Vec::new(), Vec::new(), 0, f64::NAN);
    }
    let working = domain::to_working_units(plane, &opts.domain);
    let stats = given_stats(plane, &working, w, h, mask, opts, pool);
    if stats.noise.source == NoiseSource::None {
        tracing::warn!(count = seeds.len(), "fit_stars_at: no noise estimate; the saturation test's threshold is the sky median");
    }
    let inp = Inputs {
        data: &working,
        mask,
        w,
        h,
        seeds,
        extended: &[],
        noise: &stats.noise,
        position_noise: stats.position_noise.as_ref(),
        gain: stats.gain,
        sat_level: stats.sat_level,
        sat: None,
        max_stars: usize::MAX,
        block_floor: BlockFloor::NONE,
        snr_noise: opts.aperture_noise,
    };
    let grid = SeedGrid::new(seeds, w, h);
    let mut refused = RefusalCounts::default();
    let mut named = vec![false; seeds.len()];
    let (mut idx, mut fits): (Vec<usize>, Vec<StarFit>) = (Vec::new(), Vec::new());
    loop {
        // a seed is fitted once: one named again, or past the list, is dropped, so the rounds end
        let round: Vec<usize> =
            next(&fits).into_iter().filter(|&i| i < named.len() && !std::mem::replace(&mut named[i], true)).collect();
        if round.is_empty() {
            break;
        }
        let stars: Vec<SeedOutcome> = install_in_span(pool, || {
            round.par_iter().map_init(RingScratch::default, |sc, &i| outcome_given(&inp, &grid, i, sc)).collect()
        });
        for (&i, s) in round.iter().zip(&stars) {
            match s.reason {
                Some(r) => refused.add(r),
                None => {
                    idx.push(i);
                    fits.push(figures::production_fit(&s.fit, s.theta_solved));
                }
            }
        }
    }
    let mut order: Vec<usize> = (0..idx.len()).collect();
    order.sort_unstable_by_key(|&k| idx[k]);
    let fits: Vec<StarFit> = order.iter().map(|&k| fits[k]).collect();
    let idx: Vec<usize> = order.iter().map(|&k| idx[k]).collect();
    // the width `c`'s isolation and the blend guard scale with: the caller's, else the field width of the given seeds,
    // the rule of the matched filter's own width ([`seeds::field_width_of`]) that `measure_plane` reads
    let field_fwhm = opts
        .ring_fwhm
        .filter(|f| f.is_finite() && *f > 0.0)
        .unwrap_or_else(|| seeds::field_width_of(&working, w, h, seeds, mask).fwhm_px);
    let mut outcome = figures::blank_outcome(fits, idx, named.iter().filter(|&&n| n).count(), field_fwhm);
    outcome.refused = refused;
    let correction = given_correction(opts, Some(&stats), opts.ring_fwhm);
    fit::correct_at_ring(&working, mask, w, h, seeds, &mut outcome, &correction, pool);
    outcome
}

/// [`super::correct_at_ring`]: the plane is native in `opts.domain`, converted here as [`fit_at`] converts it, with
/// `full_scale` and the gain, so the pair reads one unit system. The gain is the one [`fit_at`] read (the caller's, else
/// the frame's own); the plane's statistics are measured again unless the caller gives both a `full_scale` and a gain.
pub(crate) fn correct_at(
    plane: &[f32],
    w: usize,
    h: usize,
    seeds: &[Seed],
    outcome: &mut super::FitOutcome,
    ring_fwhm: f64,
    opts: &super::FitStarsOptions,
    pool: Option<&Arc<rayon::ThreadPool>>,
) {
    if super::mask_mismatch(opts.mask.as_deref(), w, h) {
        return;
    }
    let mask = opts.mask.as_deref();
    let working = domain::to_working_units(plane, &opts.domain);
    let stated_gain = opts.gain_e_per_working_adu.is_some_and(|g| g.is_finite() && g > 0.0);
    let stats = (opts.full_scale.is_none() || !stated_gain).then(|| given_stats(plane, &working, w, h, mask, opts, pool));
    let correction = given_correction(opts, stats.as_ref(), Some(ring_fwhm));
    fit::correct_at_ring(&working, mask, w, h, seeds, outcome, &correction, pool);
}

/// What the fits of one plane came to, before the plane's own facts are added.
pub(crate) struct Fitted {
    pub stars: Vec<SeedOutcome>,
    pub frame: FrameAggregates,
    pub candidates: usize,
    pub visited: usize,
    pub whole: bool,
    pub refused: RefusalCounts,
    pub lm_iters: usize,
    pub lm_evals: usize,
}

/// The limit's visit (rule D, `limit`): the candidates in chunks, each chunk's windows, screens and fits in parallel
/// (each seed reads only the seed list, so the order of the work moves no bit), the scan in visit order cutting at the
/// N-th voter; the block's fits (⌈N / 2⌉ voters, and the host's [`MeasureOptions::block_floor`] of kept fits above
/// that) at weight 1 with BLOCK, the rest's (its own `N − ⌈N / 2⌉` voters) at R / visited; the clipped stars fitted apart
/// at weight 1 with BLOCK too (they are the same stars in every frame of a field, and a reader of the block reads them);
/// then the frame figures. The list is never cut: an unvisited seed
/// and a non-candidate stay `Unfitted`.
pub(crate) fn fit_seeds(inp: &Inputs, pool: Option<&Arc<rayon::ThreadPool>>) -> Fitted {
    let n = inp.seeds.len();
    // a flagged seed takes no place in rule D's order; the others are candidates by their own floor
    let cand: Vec<usize> = (0..n)
        .filter(|&i| {
            inp.verdict(i) == Verdict::Clear
                && limit::is_candidate(inp.data, inp.mask, inp.w, inp.h, &inp.seeds[i], inp.floor(i))
        })
        .collect();
    let mut stars: Vec<SeedOutcome> = inp.seeds.iter().map(|&s| SeedOutcome::unvisited(s, false)).collect();
    for &i in &cand {
        stars[i].candidate = true;
    }
    // the grid holds the list to flux order, which rule D reads too: its block is the brightest
    let grid = SeedGrid::new(inp.seeds, inp.w, inp.h);
    let visits = limit::run_limit(
        &cand,
        inp.max_stars,
        inp.block_floor.stars,
        |idx: &[usize]| {
            install_in_span(pool, || {
                idx.par_iter().map_init(RingScratch::default, |sc, &i| outcome_of(inp, &grid, i, sc)).collect()
            })
        },
        |o: &SeedOutcome| o.voter(),
        |o: &SeedOutcome| o.accepted() && inp.block_floor.keeps(&o.fit),
    );
    debug_assert!(visits.kept.iter().all(|k| k.seed < n));
    let (candidates, visited, whole) = (visits.candidates, visits.visited, visits.whole);
    for k in visits.kept {
        let mut o = k.result;
        o.fit.weight = k.weight;
        if k.block && o.fitted {
            o.fit.flags |= StarFlags::BLOCK;
        }
        stars[k.seed] = o;
    }
    // the flagged seeds, fitted apart for the list (Athenaeum #35): no frame figure reads them; limit 0 visits nothing,
    // so there they stay `Unfitted` and carry SATURATED, the verdict's evidence, with no fit (#35 A5, Codex r3 P2)
    let flagged: Vec<usize> = (0..n).filter(|&i| inp.verdict(i) != Verdict::Clear).collect();
    if inp.max_stars == 0 {
        for &i in &flagged {
            stars[i].fit.flags |= StarFlags::SATURATED;
        }
    } else if !flagged.is_empty() {
        let apart: Vec<SeedOutcome> = install_in_span(pool, || {
            flagged.par_iter().map_init(RingScratch::default, |sc, &i| outcome_flagged(inp, &grid, i, sc)).collect()
        });
        for (&i, mut o) in flagged.iter().zip(apart) {
            // the clipped stars fitted apart are the block's too (their test reads the detection's data only: the same
            // stars in every frame of a field); the fits that ran, as the block's own
            if o.fitted {
                o.fit.flags |= StarFlags::BLOCK;
            }
            stars[i] = o;
        }
    }
    if let Some(sat) = inp.sat {
        for (o, s) in stars.iter_mut().zip(&sat.seeds) {
            (o.sat_clip, o.sat_floor) = (s.clip, s.floor);
        }
    } else {
        for o in &mut stars {
            (o.sat_clip, o.sat_floor) = (inp.sat_level, inp.sat_level);
        }
    }
    let mut refused = RefusalCounts::default();
    for s in &stars {
        if let Some(r) = s.reason {
            refused.add(r);
        }
    }
    let frame = frame_of(&stars, inp.extended);
    Fitted {
        candidates,
        visited,
        whole,
        refused,
        lm_iters: stars.iter().map(|s| s.lm_iters).sum(),
        lm_evals: stars.iter().map(|s| s.lm_evals).sum(),
        frame,
        stars,
    }
}

/// The frame figures over the list (spec §4.5). The voters are the accepted fits carrying VOTER, extended seeds
/// included; under [`MIN_VOTERS`] every figure is `None`. The FWHM figures are the medians weighted by the voters'
/// weights (the star limit's R / visited; Horvitz & Thompson 1952, Kuk 1988), the plain median when every weight is 1;
/// β and the eccentricity are the plain medians over the shape voters ([`shape`]).
pub(crate) fn frame_of(stars: &[SeedOutcome], extended: &[bool]) -> FrameAggregates {
    let voters: Vec<&StarFit> = stars.iter().filter(|s| s.voter()).map(|s| &s.fit).collect();
    let extended_seeds = extended.iter().take(stars.len()).filter(|&&e| e).count();
    let mut f = FrameAggregates {
        voters: voters.len(),
        extended_seeds,
        extended_share: if stars.is_empty() { 0.0 } else { extended_seeds as f64 / stars.len() as f64 },
        ..FrameAggregates::default()
    };
    if f.measured() {
        let mut eff: Vec<(f64, f64)> =
            voters.iter().filter_map(|v| v.fwhm_eff.map(|e| (e, v.weight))).filter(|p| p.0.is_finite()).collect();
        if eff.len() >= MIN_VOTERS {
            f.fwhm_px = limit::weighted_median(&mut eff);
        }
        let mut pre: Vec<(f64, f64)> = voters.iter().map(|v| ((v.fwhm_x * v.fwhm_y).sqrt(), v.weight)).collect();
        f.fwhm_prepixel_px = limit::weighted_median(&mut pre);
        // β and the eccentricity are the shape voters' plain medians, whatever the limit's weights (Task 7s)
        let shape = shape::figure(&voters);
        f.beta = shape.beta;
        f.eccentricity = shape.eccentricity;
        f.elongation_px = shape.elongation_px;
        f.shape_n = shape.n;
        f.shape_cov = shape.cov;
    }
    // the verdict signals read the voters and the whole list, measured frame or not (spec §5.9)
    let chi_voters: Vec<&SeedOutcome> = stars
        .iter()
        .filter(|s| {
            let v = &s.fit;
            s.voter() && v.theta.is_finite() && v.fwhm_x.is_finite() && v.fwhm_y.is_finite() && v.fwhm_x > 0.0
        })
        .collect();
    let chi_fits: Vec<&StarFit> = chi_voters.iter().map(|s| &s.fit).collect();
    let chi_shape: Vec<(&StarFit, f64)> =
        shape::shape_voters(&chi_fits).into_iter().map(|i| (chi_fits[i], chi_voters[i].theta_solved)).collect();
    (f.chi, f.chi_n) = signals::mean_chi(&chi_shape);
    // a flagged star's fit is not a seed the screen read (the tie rule left it `Unfitted`, #35)
    (f.top_axis, f.top_n) = signals::top_axis(stars.iter().filter(|s| !s.clip_flagged()));
    f
}

/// The plane's gain, the fits and the result's plane-level fields: the part of a plane's measurement the mono and the
/// mosaic paths share. `gain` is read by the caller (the mosaic's is read on its green phase plane). `inp.sat` is the
/// plane's per-star saturation ([`sat::star_saturation`]), whose lowest floor the caller put in `inp.sat_level`; its
/// clip floor of the plane's own range, when its cores' pass read one, is the reported
/// [`PlaneMeasurement::clip_floor`] (the verdict pass is not run twice).
#[allow(clippy::too_many_arguments)]
pub(crate) fn assemble(
    inp: &Inputs,
    figures_ctx: &figures::Context,
    gain_source: GainSource,
    sky: SkyLevel,
    detection: Option<DetectionReport>,
    pool: Option<&Arc<rayon::ThreadPool>>,
) -> PlaneMeasurement {
    debug_assert!(inp.sat.is_none_or(|s| s.lowest.to_bits() == inp.sat_level.to_bits()), "the plane's lowest floor");
    // the aperture's noise, read before the fits: the vote and the fit's own thresholds read it
    let rho = aperture_rho(figures_ctx.pixel_noise, detection.as_ref());
    let snr_noise = ApertureNoise { rho, shot_spread: shot_spread(figures_ctx.cfa_site_share) };
    let inp = &Inputs { snr_noise, ..*inp };
    let fitted = fit_seeds(inp, pool);
    let seed_extended: Vec<bool> = (0..inp.seeds.len()).map(|i| inp.extended.get(i).copied().unwrap_or(false)).collect();
    let mut frame = fitted.frame;
    let mut stars = fitted.stars;
    // the voters' HFR, SNR, flux and peak, and the frame's snr_weight and psf_signal (Task 7v)
    let figures::Filled { aperture, accepted } = figures::fill(&mut frame, inp, figures_ctx, &stars, sky.median, pool);
    // and the ring pass's own fields onto every accepted fit of the list (Task 8y: the list's fits carry `signal`)
    figures::keep_ring_fields(&mut stars, accepted);
    let extended_seeds = frame.extended_seeds;
    let clip = inp.sat.and_then(|s| s.own_floor).unwrap_or_else(|| clip_floor_of(inp, figures_ctx, pool));
    // the census reads each star at its own floor, flagged or not: its own clip test (a core pixel at the floor makes a
    // star untestable) is how it read the stars the tie rule left `Unfitted`, and a clipped donut's hole is not clipped,
    // so it stays a ring (#35 A2)
    let census = figures_ctx.ring_census.then(|| {
        ring::census_by(inp.data, inp.mask, inp.w, inp.h, inp.seeds, inp.noise.sigma, |i| inp.floor(i))
    });
    let streaks = streak::facts(&stars, inp.w, inp.h);
    PlaneMeasurement {
        stars,
        frame,
        noise: *inp.noise,
        position_noise: inp.position_noise.cloned(),
        sky,
        seeds: inp.seeds.len(),
        found: inp.seeds.len(),
        candidates: fitted.candidates,
        visited: fitted.visited,
        whole: fitted.whole,
        gain: inp.gain.is_finite().then_some(inp.gain),
        gain_source,
        extended_seeds,
        seed_extended,
        detection,
        refused: fitted.refused,
        lm_iters: fitted.lm_iters,
        lm_evals: fitted.lm_evals,
        aperture_correction: aperture.correction,
        aperture_se: aperture.se,
        aperture_stars: aperture.stars,
        reported_aperture_correction: aperture.reported_correction,
        reported_aperture_stars: aperture.reported_stars,
        reported_aperture_se: aperture.reported_se,
        clip_floor: clip.map(|(f, _)| (f - figures_ctx.sat.bg) / figures_ctx.sat.range),
        clip_evidence: clip.map_or(0, |(_, n)| n),
        sat_level: inp.sat_level,
        sat_evidence: inp.sat.map_or(usize::from(inp.sat_level.is_finite()), |s| s.evidence),
        rho,
        shot_spread: snr_noise.shot_spread,
        ring_tested: census.map(|c| c.tested),
        rings: census.map(|c| c.rings),
        judged: streaks.judged,
        streak_share: streaks.share,
        streak_cover: streaks.cover,
    }
}

/// The plane's near-clip floor and the evidence count behind it, in working units, by the released rule
/// ([`photometry::derive_clip_floor`]): the tied plane maximum, and the cores of the verdicts flagged both by amplitude
/// and by plateau clip, read on the plane's own saturation plane (`ctx.sat`). The reported floor
/// ([`PlaneMeasurement::clip_floor`]); [`clip_floor_on`] is the pass.
fn clip_floor_of(inp: &Inputs, ctx: &figures::Context, pool: Option<&Arc<rayon::ThreadPool>>) -> Option<(f64, usize)> {
    clip_floor_on(inp.data, inp.mask, inp.w, inp.h, inp.seeds, ctx.sat, ctx.field_fwhm, pool)
}

/// The released clip floor of `sat` over `seeds` ([`photometry::derive_clip_floor`]), in working units, with its
/// evidence count. The one path runs no verdict pass of its own, so the released verdict pass runs here, on the seeds
/// whose pixel at the rounded centre stands within the plateau band of the clip: a seed below it has no plateau-clip
/// clause, so its verdict is no evidence and is not made (the floor is the same one the pass over every seed gives).
/// No verdict is made without a finite `field_fwhm`.
#[allow(clippy::too_many_arguments)]
fn clip_floor_on(
    data: &[f32],
    mask: Option<&[bool]>,
    w: usize,
    h: usize,
    seeds: &[Seed],
    sat: &SaturationPlane,
    field_fwhm: f64,
    pool: Option<&Arc<rayon::ThreadPool>>,
) -> Option<(f64, usize)> {
    if !sat.range.is_finite() {
        return None;
    }
    let band = (1.0 - PLATEAU_RANGE) * sat.range;
    let high: Vec<Seed> = seeds
        .iter()
        .filter(|s| {
            let (px, py) = ((s.x + 0.5).floor(), (s.y + 0.5).floor());
            if !(px >= 0.0 && py >= 0.0 && px < w as f64 && py < h as f64) {
                return false;
            }
            let i = py as usize * w + px as usize;
            mask.map_or(true, |m| m[i]) && data[i].is_finite() && f64::from(data[i]) - sat.bg >= band
        })
        .copied()
        .collect();
    let verdicts = if high.is_empty() || !field_fwhm.is_finite() {
        Vec::new()
    } else {
        fit::verdict_pass(data, w, h, &high, &FitParams::default(), mask, Some(field_fwhm), sat, pool).1
    };
    photometry::derive_clip_floor(
        sat,
        verdicts.iter().filter_map(|p| match &p.verdict {
            Some(Ok(v)) => Some(v),
            _ => None,
        }),
    )
}

/// The noise correlation the aperture SNR sums: none on a plane stated white, else the matched filter's own read.
fn aperture_rho(noise: PixelNoise, detection: Option<&DetectionReport>) -> Option<[[f64; 5]; 5]> {
    if noise == PixelNoise::White {
        return None;
    }
    detection.and_then(|d| d.noise_correlation.as_ref()).map(|c| c.rho())
}

/// The shot noise's spreading by a debayered plane's CFA site share: `1 / share`, 1 for no (or an unusable) share.
fn shot_spread(share: Option<f64>) -> f64 {
    share.filter(|s| s.is_finite() && *s > 0.0 && *s <= 1.0).map_or(1.0, |s| 1.0 / s)
}

/// Measure one mono plane by the one path (spec §4): the plane's background mesh, noise and sky, the saturation plane,
/// the detection (the matched filter at `opts.detection_threshold`, with the event mask when the plane's noise is stated
/// white), the frame's gain, then the candidates, windows, screen and fits. The fit runs on `pool` when given one, as do
/// the preparation and the detection.
pub fn measure_plane(
    plane: &[f32],
    w: usize,
    h: usize,
    opts: &MeasureOptions,
    pool: Option<&Arc<rayon::ThreadPool>>,
) -> PlaneMeasurement {
    measure_plane_by(plane, w, h, opts, pool, true, |_, level| level)
}

/// [`measure_plane`] with the plane's per-star saturation passed through `level_of` before the fits read it (the
/// production path passes it unchanged; a test hands the old tie rule's to hold the two against each other), and its
/// verdict's prefilter on or off (`prefilter` false judges every seed: the test that the prefilter moves no flag).
pub(crate) fn measure_plane_by(
    plane: &[f32],
    w: usize,
    h: usize,
    opts: &MeasureOptions,
    pool: Option<&Arc<rayon::ThreadPool>>,
    prefilter: bool,
    level_of: impl FnOnce(&SaturationPlane, StarSat) -> StarSat,
) -> PlaneMeasurement {
    let mask_bad = matches!(opts.mask.as_deref(), Some(m) if m.len() != w * h);
    if mask_bad {
        tracing::warn!(
            mask_len = opts.mask.as_ref().map_or(0, |m| m.len()),
            width = w,
            height = h,
            "the pixel mask does not match the plane; nothing is measured"
        );
    }
    let mask = if mask_bad { None } else { opts.mask.as_deref() };
    let working = domain::to_working_units(plane, &opts.domain);
    let pixel_noise = opts.pixel_noise.with_colour(opts.colour);
    // the plane's ONE background mesh: the noise model's and the matched filter's
    let mut mesh = (!mask_bad).then(|| {
        install_in_span(pool, || domain::background_mesh(&working, w, h, mask, true))
    });
    let noise = domain::noise_model_with(&working, w, h, mesh.as_ref(), pool).0;
    let sky = install_in_span(pool, || domain::sky_level(plane, w, h, &opts.domain, opts.scale_estimator));
    let saturation = install_in_span(pool, || saturation_plane(&working, mask, &noise, &sky, &opts.domain, opts.colour));
    let (found, field_fwhm, extended, detection) = if mask_bad {
        (Vec::new(), f64::NAN, Vec::new(), None)
    } else {
        // the list is never cut: the detection is asked for every seed it finds
        let (found, width, report) = seeds::detect_with(
            &working,
            w,
            h,
            &noise,
            opts.detection_threshold,
            usize::MAX,
            mask,
            pool,
            pixel_noise,
            mesh.take(),
            Some(&saturation),
            pixel_noise == PixelNoise::White,
        );
        let extended = report.extended.clone();
        (found, width.fwhm_px, extended, Some(report))
    };
    if noise.source == NoiseSource::None && !found.is_empty() {
        tracing::warn!(count = found.len(), "measure: no noise estimate; the saturation test's threshold is the sky median");
    }
    // the per-star clipped-star test (Athenaeum #35), after the detection and before the fits
    let star_sat = level_of(
        &saturation,
        sat::star_saturation(&working, mask, w, h, &found, &saturation, field_fwhm, &opts.domain, pool, prefilter),
    );
    let sat_level = star_sat.lowest;
    let (gain, gain_source) = frame_gain(&working, w, h, mask, sat_level, &opts.domain, &sky, &noise, pool);
    let position_noise = position_noise_of(&working, mask, None, w, h, &opts.domain, &noise, 1.0, 0.0, pool);
    let inp = Inputs {
        data: &working,
        mask,
        w,
        h,
        seeds: &found,
        extended: &extended,
        noise: &noise,
        position_noise: position_noise.as_ref(),
        gain,
        sat_level,
        sat: Some(&star_sat),
        max_stars: opts.max_stars,
        block_floor: opts.block_floor,
        snr_noise: ApertureNoise::WHITE,
    };
    let ctx = figures::Context {
        sat: &saturation,
        field_fwhm,
        report_aperture: false,
        working_scale: figures::working_scale(&opts.domain),
        pixel_noise,
        cfa_site_share: opts.cfa_site_share,
        ring_census: opts.ring_census,
    };
    assemble(&inp, &ctx, gain_source, sky, detection, pool)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::star_measure::fit::one::fit_one;
    use crate::star_measure::fit::window::window_of;
    use crate::test_support::{add_noise, moffat_field, MoffatStar};

    const W: usize = 360;
    const H: usize = 300;
    const SKY: f32 = 1000.0;
    const NOISE: f32 = 6.0;

    /// The seeds as the detection returned them, in list order.
    fn seeds_of(pm: &PlaneMeasurement) -> Vec<Seed> {
        pm.stars.iter().map(|s| s.seed).collect()
    }

    fn raw() -> Domain {
        Domain::RawAdu { clip: 65535.0, full_scale: 65535.0, gain_e_per_adu: Some(1.0) }
    }

    fn opts() -> MeasureOptions {
        MeasureOptions { domain: raw(), ..MeasureOptions::with_limit(9000) }
    }

    fn star(x: f64, y: f64, amp: f64, fwhm: f64) -> MoffatStar {
        // a Moffat of beta 4: FWHM = 2 alpha sqrt(2^(1/4) - 1)
        let alpha = fwhm / (2.0 * (2f64.powf(0.25) - 1.0).sqrt());
        MoffatStar { x, y, amp, alpha_x: alpha, alpha_y: alpha, theta: 0.0 }
    }

    /// `n` stars on a grid, amplitude from `amp_of(k)`, FWHM 4 px; sky 1000 and noise 6.
    fn scene(n: usize, amp_of: impl Fn(usize) -> f64, seed: u64) -> Vec<f32> {
        let stars: Vec<MoffatStar> = (0..n)
            .map(|k| star(30.0 + 40.0 * (k % 8) as f64, 30.0 + 40.0 * (k / 8) as f64, amp_of(k), 4.0))
            .collect();
        let mut d = moffat_field(W, H, &stars, 4.0, SKY);
        add_noise(&mut d, NOISE, seed);
        d
    }

    #[test]
    fn the_shape_figures_read_the_voter_bit_and_ignore_the_weights() {
        let d = scene(48, |k| 800.0 + 30.0 * k as f64, 12);
        let pm = measure_plane(&d, W, H, &opts(), None);
        assert!(pm.frame.measured());
        // an extended voter is a voter: its bit puts it among the shape voters
        let voters: Vec<&StarFit> = pm.stars.iter().filter(|s| s.voter()).map(|s| &s.fit).collect();
        let fig = shape::figure(&voters);
        assert_eq!(pm.frame.beta, fig.beta);
        assert_eq!(pm.frame.eccentricity, fig.eccentricity);
        assert_eq!(pm.frame.elongation_px, fig.elongation_px);
        // the scene's stars are round: the smear reads about nothing, where the eccentricity does
        assert!(pm.frame.elongation_px.is_some_and(|e| (0.0..0.15).contains(&e)), "{:?}", pm.frame.elongation_px);
        assert_eq!((pm.frame.shape_n, pm.frame.shape_cov), (fig.n, fig.cov));
        assert!(fig.n >= shape::MIN_SHAPE && fig.cov > 0 && fig.cov <= fig.n);
        assert!(pm.frame.beta.is_some_and(|b| (1.5..=10.0).contains(&b)));
        // weights of any size move the FWHM but not the shape figures
        let mut heavy = pm.stars.clone();
        for (k, s) in heavy.iter_mut().enumerate() {
            s.fit.weight = 1.0 + 9.0 * (k % 5) as f64;
            if s.voter() && k % 3 == 0 {
                s.fit.flags |= StarFlags::EXTENDED;
            }
        }
        let f = frame_of(&heavy, &[]);
        assert_eq!((f.beta, f.eccentricity, f.shape_n, f.shape_cov), (pm.frame.beta, pm.frame.eccentricity, pm.frame.shape_n, pm.frame.shape_cov));
        assert_eq!(f.elongation_px, pm.frame.elongation_px);
        assert_eq!(f.voters, pm.frame.voters);
        // a frame under MIN_VOTERS has no shape figure at all
        let few: Vec<SeedOutcome> = pm.stars.iter().filter(|s| s.voter()).take(MIN_VOTERS - 1).cloned().collect();
        let f = frame_of(&few, &[]);
        assert_eq!((f.beta, f.eccentricity, f.shape_n, f.shape_cov), (None, None, 0, 0));
        assert_eq!(f.elongation_px, None);
    }

    /// The trail evidence reads the angle as the solver left it (`theta_solved`), never the fit's folded `theta`: folding
    /// by pi leaves exp(2 i theta) the same number and not the same bits, so the real fits cannot tell the two apart (the
    /// record's sums are over the solver's angle). Here the solver's angle is set to one direction for every voter (the
    /// fitted angles are left as they are) and the frame's chi must be the sum over those.
    #[test]
    fn chi_reads_the_solved_angle_not_the_folded_one() {
        let d = scene(48, |k| 800.0 + 30.0 * k as f64, 24);
        let pm = measure_plane(&d, W, H, &opts(), None);
        assert!(pm.frame.measured());
        let mut stars = pm.stars.clone();
        let mut k = 0usize;
        for s in stars.iter_mut().filter(|s| s.voter()) {
            // an elongated axis ratio, so the angle is a number the modulus reads
            s.fit.fwhm_y = 0.6 * s.fit.fwhm_x;
            // the solver's angle: one direction for all (a trailed field), unfolded by pi on every other voter
            s.theta_solved = 0.4 + std::f64::consts::PI * (k % 2) as f64;
            k += 1;
        }
        let f = frame_of(&stars, &pm.seed_extended);
        // by hand, over the shape voters (the 10 of highest SNR below 90, else those at 90 or more), the solver's angle
        let voters: Vec<&SeedOutcome> = stars.iter().filter(|s| s.voter()).collect();
        let fits: Vec<&StarFit> = voters.iter().map(|s| &s.fit).collect();
        let shape = shape::shape_voters(&fits);
        assert!(shape.len() >= signals::MIN_CHI);
        let chi_with = |angle: &dyn Fn(&SeedOutcome) -> f64| {
            let (mut re, mut im) = (0.0f64, 0.0f64);
            for &i in &shape {
                let (a2, b2) = (voters[i].fit.fwhm_x.powi(2), voters[i].fit.fwhm_y.powi(2));
                let e = (a2 - b2) / (a2 + b2);
                re += e * (2.0 * angle(voters[i])).cos();
                im += e * (2.0 * angle(voters[i])).sin();
            }
            let n = shape.len() as f64;
            (re / n).hypot(im / n)
        };
        let solved = chi_with(&|s| s.theta_solved);
        let folded = chi_with(&|s| s.fit.theta);
        assert!((solved - folded).abs() > 0.05, "the two readings must differ for the test to tell: {solved} vs {folded}");
        assert_eq!(f.chi_n, shape.len());
        let chi = f.chi.expect("chi over the shape voters");
        assert!((chi - solved).abs() < 1e-12, "chi {chi} follows the solver's angle {solved}, not the folded {folded}");
    }

    #[test]
    fn the_frame_figure_is_the_median_of_the_voters_effective_widths() {
        let d = scene(48, |k| 800.0 + 30.0 * k as f64, 11);
        let pm = measure_plane(&d, W, H, &opts(), None);
        let mut eff: Vec<f64> = pm.voters().map(|v| v.fit.fwhm_eff.expect("a voter has an effective width")).collect();
        assert!(eff.len() >= 31, "voters {}", eff.len());
        assert_eq!(pm.frame.voters, eff.len());
        assert!(pm.frame.measured());
        eff.sort_by(f64::total_cmp);
        let n = eff.len();
        let want = if n % 2 == 1 { eff[n / 2] } else { 0.5 * (eff[n / 2 - 1] + eff[n / 2]) };
        assert_eq!(pm.frame.fwhm_px.unwrap().to_bits(), want.to_bits());
        // the pixel's box widens the fitted profile a little: the effective width is not the fitted one
        let pre = pm.frame.fwhm_prepixel_px.unwrap();
        assert!(pm.frame.fwhm_px.unwrap() > pre, "{} vs {pre}", pm.frame.fwhm_px.unwrap());
        assert!((pre - 4.0).abs() < 0.4, "a Moffat of FWHM 4 reads {pre}");
    }

    #[test]
    fn nine_voters_leave_the_frame_not_measured() {
        let d = scene(9, |_| 3000.0, 12);
        let pm = measure_plane(&d, W, H, &opts(), None);
        assert_eq!(pm.frame.voters, 9);
        assert!(!pm.frame.measured());
        assert!(pm.frame.fwhm_px.is_none() && pm.frame.fwhm_prepixel_px.is_none());
        assert!(pm.voters().all(|v| v.fit.fwhm_eff.is_some()), "each voter keeps its own width");
    }

    /// The inputs and context the figures of `pm` (measured on `d` in `domain`) were read with, up to the saturation
    /// test and the detection's field width (the figures' tests compare at a tolerance, or two reruns with each other).
    fn rerun<R>(pm: &PlaneMeasurement, d: &[f32], domain: &Domain, gain: f64, stars: &[SeedOutcome], f: impl FnOnce(&Inputs, &figures::Context, &[SeedOutcome]) -> R) -> R {
        rerun_at(pm, d, (W, H), domain, gain, stars, f)
    }

    /// [`rerun`] on a plane of another size.
    fn rerun_at<R>(
        pm: &PlaneMeasurement,
        d: &[f32],
        (w, h): (usize, usize),
        domain: &Domain,
        gain: f64,
        stars: &[SeedOutcome],
        f: impl FnOnce(&Inputs, &figures::Context, &[SeedOutcome]) -> R,
    ) -> R {
        let working = domain::to_working_units(d, domain);
        let seeds = seeds_of(pm);
        let inp = Inputs {
            data: &working,
            mask: None,
            w,
            h,
            seeds: &seeds,
            extended: &pm.seed_extended,
            noise: &pm.noise,
            position_noise: None,
            gain,
            sat_level: f64::INFINITY,
            sat: None,
            max_stars: 9000,
            block_floor: BlockFloor::NONE,
            snr_noise: ApertureNoise::WHITE,
        };
        let ctx = figures::Context {
            sat: &crate::star_measure::SaturationPlane::UNTESTED,
            field_fwhm: pm.frame.fwhm_px.unwrap_or(4.0),
            report_aperture: false,
            working_scale: figures::working_scale(domain),
            pixel_noise: PixelNoise::White,
            cfa_site_share: None,
            ring_census: false,
        };
        f(&inp, &ctx, stars)
    }

    #[test]
    fn extended_voters_are_in_the_voter_figures() {
        let d = scene(48, |k| 800.0 + 30.0 * k as f64, 21);
        let pm = measure_plane(&d, W, H, &opts(), None);
        assert!(pm.frame.measured());
        let n = pm.frame.voters;
        assert!(pm.frame.hfr_median.is_some_and(|v| v.is_finite() && v > 0.0));
        assert!(pm.frame.snr_median.is_some_and(|v| v > 20.0));
        assert!(pm.frame.flux_median.is_some_and(|v| v > 0.0) && pm.frame.peak_median.is_some_and(|v| v > 0.0));
        // one voter's seed is flagged extended and given the whole weight: it is a voter of the figures (selected by the VOTER
        // bit), so the medians are its own values; the released in_statistic() would have dropped it
        let first = pm.stars.iter().position(|s| s.voter()).unwrap();
        let mut stars = pm.stars.clone();
        stars[first].fit.flags |= StarFlags::EXTENDED;
        for (k, s) in stars.iter_mut().enumerate() {
            s.fit.weight = if k == first { 1.0e6 } else { 1.0 };
        }
        let voters = rerun(&pm, &d, &raw(), pm.gain.unwrap(), &stars, |i, c, st| figures::corrected_voters(i, c, st, None)).unwrap().voters;
        assert_eq!(voters.len(), n, "every voter, the extended one included");
        let ext = voters.iter().find(|f| f.flags.extended()).expect("the extended voter is in the list");
        let fig = figures::voter_figures(&voters.iter().collect::<Vec<_>>());
        assert_eq!(fig.hfr, Some(ext.hfr));
        assert_eq!(fig.snr, Some(ext.snr));
        assert_eq!(fig.flux, Some(ext.signal));
        assert_eq!(fig.peak, Some(ext.amplitude));
        // and the frame's counts: the extended seed is a voter
        let f = frame_of(&stars, &pm.seed_extended);
        assert_eq!(f.voters, n);
    }

    /// Athenaeum issue #70: a calibrated frame with no stated gain and a sky below 0 has no source, so no photon term. The
    /// pixels weigh by the noise alone, the figures exist, and the star SNR says it carries no shot term.
    #[test]
    fn a_frame_with_no_gain_source_has_no_photon_term() {
        let d: Vec<f32> =
            scene(48, |k| 800.0 + 30.0 * k as f64, 22).iter().map(|v| (v - SKY - 2.0) / 65535.0).collect();
        let cal = |gain_e_per_unit| MeasureOptions {
            domain: Domain::Calibrated { gain_e_per_unit, ceiling: None },
            ..MeasureOptions::with_limit(9000)
        };
        let pm = measure_plane(&d, W, H, &cal(None), None);
        assert!(pm.sky.median < 0.0, "premise: {}", pm.sky.median);
        assert_eq!((pm.gain, pm.gain_source), (None, GainSource::None));
        assert!(pm.frame.measured());
        assert!(pm.stars.iter().filter(|s| s.voter()).all(|s| s.fit.snr.is_finite() && s.fit.snr > 0.0));
        // the noise alone is the limit of a gain without bound
        let unbounded = measure_plane(&d, W, H, &cal(Some(f64::MAX)), None);
        let (own, limit) = (pm.frame.snr_median.unwrap(), unbounded.frame.snr_median.unwrap());
        assert!((own - limit).abs() < 1e-9 * limit, "{own} against {limit}");
    }

    #[test]
    fn the_star_snr_shot_term_reads_the_fits_gain() {
        let d = scene(48, |k| 800.0 + 30.0 * k as f64, 22);
        let pm = measure_plane(&d, W, H, &opts(), None);
        assert!(pm.gain.unwrap().is_finite() && pm.gain.unwrap() > 0.0);
        let snr_at = |g: f64| {
            let v = rerun(&pm, &d, &raw(), g, &pm.stars, |i, c, st| figures::corrected_voters(i, c, st, None)).unwrap().voters;
            figures::voter_figures(&v.iter().collect::<Vec<_>>()).snr.unwrap()
        };
        let (at_fit, at_4x, at_quarter) = (snr_at(pm.gain.unwrap()), snr_at(4.0 * pm.gain.unwrap()), snr_at(0.25 * pm.gain.unwrap()));
        // more e- per ADU, less shot noise per ADU: a higher SNR; and the frame's own figure is the fit's gain's
        assert!(at_4x > at_fit && at_fit > at_quarter, "{at_4x} {at_fit} {at_quarter}");
        let own = pm.frame.snr_median.unwrap();
        assert!((own - at_fit).abs() < 0.02 * own, "{own} vs {at_fit}");
        assert!((own - at_4x).abs() > 0.02 * own, "the figure is not the 4x gain's");
    }

    /// A raw frame of Poisson electrons (gain 2 e- per ADU) whose sky climbs from 150 to 1500 ADU corner to corner, with
    /// 48 bright stars on it (the shot term of a star outweighs its sky's): 768 px square holds the 64 background cells the photon-transfer slope needs.
    fn poisson_scene(seed: u64) -> (Vec<f32>, usize) {
        const N: usize = 768;
        let stars: Vec<MoffatStar> = (0..48)
            .map(|k| star(60.0 + 90.0 * (k % 8) as f64, 60.0 + 100.0 * (k / 8) as f64, 8000.0 + 150.0 * k as f64, 4.0))
            .collect();
        let field = moffat_field(N, N, &stars, 4.0, 0.0);
        let mut rng = crate::geometry::ransac::SplitMix64(seed);
        let mut normal = move || {
            let (u1, u2) = (rng.next_f64().max(1e-12), rng.next_f64());
            (-2.0 * u1.ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos()
        };
        let gain = 2.0;
        let d = (0..N * N)
            .map(|i| {
                let (x, y) = ((i % N) as f64, (i / N) as f64);
                let level = 150.0 + 1350.0 * (x + y) / (2.0 * N as f64) + f64::from(field[i]);
                let e = level * gain;
                ((e + e.sqrt() * normal()) / gain).round() as f32
            })
            .collect();
        (d, N)
    }

    /// The star SNR's shot term reads the gain the fits used, whichever source gave it (R7a, not R7: the domain's stated
    /// gain only). A frame with no header gain has the photon-transfer slope for its gain; R7 would read no shot term there.
    #[test]
    fn the_star_snr_reads_the_cell_gain_of_a_frame_without_a_header_gain() {
        let (d, n) = poisson_scene(31);
        let domain = Domain::RawAdu { clip: 65535.0, full_scale: 65535.0, gain_e_per_adu: None };
        let o = MeasureOptions { domain: domain.clone(), ..MeasureOptions::with_limit(9000) };
        let pm = measure_plane(&d, n, n, &o, None);
        assert_eq!(pm.gain_source, GainSource::Cells, "gain {}", pm.gain.unwrap());
        assert!((pm.gain.unwrap() - 2.0).abs() < 0.2, "the slope reads the Poisson frame's gain 2: {}", pm.gain.unwrap());
        assert!(pm.frame.measured(), "voters {}", pm.frame.voters);
        let snr_at = |g: f64| {
            let v = rerun_at(&pm, &d, (n, n), &domain, g, &pm.stars, |i, c, st| figures::corrected_voters(i, c, st, None))
                .unwrap()
                .voters;
            figures::voter_figures(&v.iter().collect::<Vec<_>>()).snr.unwrap()
        };
        // the domain states no gain, so a reading of it gives the fit no shot term at all (an unusable gain: none)
        let (at_fit, no_shot) = (snr_at(pm.gain.unwrap()), snr_at(f64::NAN));
        assert!(no_shot > 1.15 * at_fit, "a missing shot term reads far above the true SNR: {no_shot} vs {at_fit}");
        let own = pm.frame.snr_median.unwrap();
        assert!((own - at_fit).abs() < 1e-9 * own, "the frame's figure is the cell gain's: {own} vs {at_fit}");
        assert!((own - no_shot).abs() > 0.1 * own, "and not the figure without a shot term: {own} vs {no_shot}");
    }

    /// A measured frame whose noise or sky median is 0 or negative has no `snr_weight` and no `psf_signal`: `None`, not the
    /// record's `0` (ruling 2026-12-13, task 7y; a value that cannot be computed is not measured). The other figures stay.
    #[test]
    fn a_measured_frame_with_no_positive_noise_or_sky_has_none_not_zero() {
        let d = scene(48, |k| 800.0 + 30.0 * k as f64, 25);
        let pm = measure_plane(&d, W, H, &opts(), None);
        assert!(pm.frame.measured());
        let (w0, p0) = (pm.frame.snr_weight.unwrap(), pm.frame.psf_signal.unwrap());
        assert!(w0 > 0.0 && p0 > 0.0);
        let filled = |noise: f64, sky: f64| {
            let mut z = pm.clone();
            z.noise.sigma = noise;
            let mut frame = pm.frame.clone();
            rerun(&z, &d, &raw(), z.gain.unwrap(), &z.stars, |i, c, st| figures::fill(&mut frame, i, c, st, sky, None));
            frame
        };
        // the same inputs: the same figures (the rerun's ring pass reads no saturation test: the flux within 1 %)
        let same = filled(pm.noise.sigma, pm.sky.median);
        assert!((same.snr_weight.unwrap() - w0).abs() < 0.01 * w0, "{:?} vs {w0}", same.snr_weight);
        assert_eq!(same.psf_signal, Some(p0));
        // a sky median of 0 or below: no snr_weight, the peak's signal stays
        for sky in [0.0, -25.0] {
            let f = filled(pm.noise.sigma, sky);
            assert_eq!(f.snr_weight, None, "sky {sky}");
            assert_eq!(f.psf_signal, Some(p0), "sky {sky}");
            assert!(f.flux_median.is_some() && f.snr_median.is_some() && f.hfr_median.is_some());
        }
        // a noise of 0 or below: neither
        for noise in [0.0, -1.0] {
            let f = filled(noise, pm.sky.median);
            assert_eq!((f.snr_weight, f.psf_signal), (None, None), "noise {noise}");
            assert!(f.flux_median.is_some() && f.peak_median.is_some());
        }
    }

    #[test]
    fn snr_weight_is_in_one_unit_system() {
        // a calibrated frame: the plane's values are in [0, 1]; flux, noise and background meet in the working units
        let adu = scene(48, |k| 800.0 + 30.0 * k as f64, 23);
        let cal: Vec<f32> = adu.iter().map(|v| v / 65535.0).collect();
        let domain = Domain::Calibrated { gain_e_per_unit: Some(1.0 * 65535.0), ceiling: None };
        let o = MeasureOptions { domain: domain.clone(), ..MeasureOptions::with_limit(9000) };
        let pm = measure_plane(&cal, W, H, &o, None);
        assert!(pm.frame.measured());
        assert!(pm.sky.median < 1.0, "the sky median is native: {}", pm.sky.median);
        let (flux, peak) = (pm.frame.flux_median.unwrap(), pm.frame.peak_median.unwrap());
        let scale = crate::star_measure::ADU_SCALE as f64;
        let bg = pm.sky.median * scale;
        assert!(pm.noise.sigma > 1.0, "the noise is in working units: {}", pm.noise.sigma);
        let want = flux * flux / (pm.noise.sigma * pm.noise.sigma * bg);
        assert_eq!(pm.frame.snr_weight.unwrap().to_bits(), want.to_bits());
        assert_eq!(pm.frame.psf_signal.unwrap().to_bits(), (peak / pm.noise.sigma).to_bits());
        // the mixed-unit number (a native sky) would be 65535 times larger
        let mixed = flux * flux / (pm.noise.sigma * pm.noise.sigma * pm.sky.median);
        assert!((mixed / pm.frame.snr_weight.unwrap() - scale).abs() < 1e-6 * scale);
        // the same scene as raw ADU: snr_weight is the same physical figure, the calibrated one within the unit's rounding
        let raw_pm = measure_plane(&adu, W, H, &opts(), None);
        let (a, b) = (raw_pm.frame.snr_weight.unwrap(), pm.frame.snr_weight.unwrap());
        assert!((a - b).abs() < 0.05 * a, "raw {a} vs calibrated {b}");
    }

    #[test]
    fn a_frame_under_ten_voters_has_no_voter_figures_but_keeps_its_signals() {
        let d = scene(9, |_| 3000.0, 24);
        let pm = measure_plane(&d, W, H, &opts(), None);
        assert!(!pm.frame.measured());
        let f = &pm.frame;
        assert_eq!((f.hfr_median, f.snr_median, f.flux_median, f.peak_median, f.snr_weight, f.psf_signal), (None, None, None, None, None, None));
        // the signals read the whole list: top_axis the brightest seeds, chi the 9 voters (all of them are shape voters)
        assert!(f.top_n >= 9 && f.top_axis.is_some_and(|a| a > 0.5 && a <= 1.0), "{:?} {}", f.top_axis, f.top_n);
        assert_eq!(f.chi_n, 9);
        assert!(f.chi.is_some_and(|c| c < 0.1), "{:?}", f.chi);
    }

    #[test]
    fn the_screen_leaves_seeds_below_0_6_nu0_unfitted() {
        // bright stars to fill the frame figure, and faint ones whose aperture SNR is about 8 (under 12)
        let d = scene(40, |k| if k < 20 { 3000.0 } else { 30.0 }, 13);
        let pm = measure_plane(&d, W, H, &opts(), None);
        let screened: Vec<&SeedOutcome> = pm
            .stars
            .iter()
            .filter(|s| s.visited && s.reason == Some(RefusalReason::Unfitted))
            .collect();
        assert!(screened.len() >= 5, "faint seeds the screen skipped: {}", screened.len());
        for s in &screened {
            assert!(s.s_half.is_finite(), "a screened seed keeps its window's radius");
            let pre = s.fit.pre_snr.expect("the screen's value");
            assert!(pre.is_nan() || pre < SCREEN_M * NU0, "pre-fit SNR {pre}");
            assert!(s.fit.fwhm_eff.is_none() && !s.fit.flags.voter());
        }
        assert!(pm.voters().count() >= 15);
    }

    #[test]
    fn the_screen_drops_no_voter() {
        // amplitudes from faint to bright: every seed the screen skips is fitted anyway, and none of them votes
        let d = scene(48, |k| 22.0 + 3.0 * k as f64, 14);
        let pm = measure_plane(&d, W, H, &opts(), None);
        let working = domain::to_working_units(&d, &raw());
        let seeds = seeds_of(&pm);
        let grid = SeedGrid::new(&seeds, W, H);
        let mut sc = RingScratch::default();
        let mut skipped = 0;
        for (i, s) in pm.stars.iter().enumerate() {
            if s.visited && s.reason == Some(RefusalReason::Unfitted) && !s.fit.flags.saturated() {
                skipped += 1;
                let win = window_of(&working, None, W, H, &seeds, &grid, i, pm.noise.sigma, &mut sc);
                let fitted = fit_one(&working, None, W, H, &seeds, &grid, i, &win, &pm.noise, pm.gain.unwrap(), f64::INFINITY, &ApertureNoise::WHITE, &mut sc);
                assert!(
                    !(fitted.reason.is_none() && fitted.fit.flags.voter()),
                    "seed {i} was screened out (pre {:?}) and votes",
                    s.fit.pre_snr
                );
            } else if s.voter() {
                let pre = s.fit.pre_snr.expect("a voter was screened");
                assert!(pre.is_nan() || pre >= SCREEN_M * NU0, "a voter with pre-fit SNR {pre}");
            }
        }
        assert!(skipped >= 2, "the scene has faint seeds: {skipped}");
        assert!(pm.voters().count() >= 10);
    }

    #[test]
    fn a_saturated_start_window_is_unfitted_and_flagged() {
        // a star well away from two clipped pixels that lie outside its 3 x 3 block but inside its start window
        let stars = [star(100.0, 100.0, 3000.0, 4.0)];
        let mut d = moffat_field(W, H, &stars, 4.0, SKY);
        add_noise(&mut d, NOISE, 15);
        d[100 * W + 105] = 65535.0;
        d[104 * W + 100] = 65535.0;
        let pm = measure_plane(&d, W, H, &opts(), None);
        let s = pm
            .stars
            .iter()
            .find(|s| (s.seed.x - 100.0).abs() < 1.0 && (s.seed.y - 100.0).abs() < 1.0)
            .expect("the star is detected");
        assert!(s.candidate && s.visited, "its 3 x 3 block is clean");
        assert_eq!(s.reason, Some(RefusalReason::Unfitted));
        assert!(s.fit.flags.saturated(), "flagged");
        assert!(s.fit.pre_snr.unwrap().is_nan());
        assert!(s.s_half.is_finite());
    }

    fn border_seeds(n: usize) -> Vec<Seed> {
        (0..n).map(|k| Seed { x: 1.0 + 1e-4 * k as f64, y: 2.0, peak: 1.0, flux: (n - k) as f64 }).collect()
    }

    fn quiet_inputs<'a>(d: &'a [f32], seeds: &'a [Seed], extended: &'a [bool], noise: &'a NoiseModel) -> Inputs<'a> {
        Inputs { data: d, mask: None, w: 200, h: 200, seeds, extended, noise, position_noise: None, gain: 1.0, sat_level: f64::INFINITY, sat: None, max_stars: 9000, block_floor: BlockFloor::NONE, snr_noise: ApertureNoise::WHITE }
    }

    fn noise_of(sigma: f64) -> NoiseModel {
        NoiseModel { sigma, source: NoiseSource::Mrs, m_star: sigma, n_star: sigma }
    }

    #[test]
    fn the_detection_list_is_never_cut() {
        let d = vec![1000.0f32; 200 * 200];
        let seeds = border_seeds(12_000);
        let noise = noise_of(5.0);
        let fitted = fit_seeds(&quiet_inputs(&d, &seeds, &[], &noise), None);
        // max_stars 9000 is the host's limit; the list is the detection's
        assert_eq!(fitted.stars.len(), 12_000);
        assert!(fitted.stars.iter().zip(&seeds).all(|(o, s)| o.seed == *s), "in the detection's order");
    }

    #[test]
    fn the_detection_list_is_never_cut_by_measure_plane() {
        // the whole driver at the host's smallest limit: the list is the detection's, whatever N
        let d = scene(48, |k| 900.0 + 40.0 * k as f64, 27);
        let all = measure_plane(&d, W, H, &MeasureOptions { domain: raw(), ..MeasureOptions::with_limit(9000) }, None);
        let pm = measure_plane(&d, W, H, &MeasureOptions { domain: raw(), ..MeasureOptions::with_limit(10) }, None);
        assert!(all.seeds >= 45 && pm.visited < pm.candidates, "the limit binds: {} of {}", pm.visited, pm.candidates);
        assert_eq!((pm.stars.len(), pm.found), (pm.seeds, pm.seeds));
        assert_eq!(pm.seeds, all.seeds);
        assert!(pm.stars.iter().zip(&all.stars).all(|(a, b)| a.seed == b.seed), "the same list in the same order");
    }

    #[test]
    fn a_non_candidate_is_unfitted_and_never_visited() {
        let d = vec![1000.0f32; 200 * 200];
        let mut seeds = border_seeds(5);
        seeds.push(Seed { x: 100.0, y: 100.0, peak: 1.0, flux: 0.5 });
        let noise = noise_of(5.0);
        let fitted = fit_seeds(&quiet_inputs(&d, &seeds, &[], &noise), None);
        assert_eq!((fitted.candidates, fitted.visited, fitted.whole), (1, 1, true));
        for o in &fitted.stars[..5] {
            assert_eq!(o.reason, Some(RefusalReason::Unfitted));
            assert!(!o.candidate && !o.visited);
            assert!(o.s_half.is_nan() && o.fit.pre_snr.is_none());
            assert_eq!(o.fit.weight.to_bits(), 0.0f64.to_bits(), "an unvisited seed has no weight, as the record");
        }
        assert!(fitted.stars[5].visited, "the candidate was visited");
    }

    #[test]
    fn the_extended_share_is_reported() {
        let d = vec![1000.0f32; 200 * 200];
        let seeds = border_seeds(30);
        let mut ext = vec![false; 30];
        for k in [2, 9, 21] {
            ext[k] = true;
        }
        let noise = noise_of(5.0);
        let f = fit_seeds(&quiet_inputs(&d, &seeds, &ext, &noise), None).frame;
        assert_eq!(f.extended_seeds, 3);
        assert!((f.extended_share - 0.1).abs() < 1e-12);
    }

    #[test]
    fn measure_options_with_limit_sets_the_record_values() {
        let o = MeasureOptions::with_limit(1000);
        assert_eq!(o.max_stars, 1000);
        assert_eq!(o.detection_threshold, 6.0);
        assert_eq!(o.pixel_noise, PixelNoise::White);
        assert_eq!(o.scale_estimator, ScaleEstimator::Bwmv);
        assert!(o.mask.is_none() && !o.colour);
        assert_eq!(MeasureOptions::with_limit(10).max_stars, 10);
    }

    #[test]
    fn extended_seeds_are_marked_and_still_vote() {
        let d = scene(24, |_| 3000.0, 16);
        let pm = measure_plane(&d, W, H, &opts(), None);
        // mark the first voter's seed extended by running the driver again with that flag
        let first = pm.stars.iter().position(|s| s.voter()).expect("a voter");
        let working = domain::to_working_units(&d, &raw());
        let mut ext = vec![false; pm.seeds];
        ext[first] = true;
        let seeds = seeds_of(&pm);
        let inp = Inputs {
            data: &working,
            mask: None,
            w: W,
            h: H,
            seeds: &seeds,
            extended: &ext,
            noise: &pm.noise,
            position_noise: None,
            gain: pm.gain.unwrap(),
            sat_level: f64::INFINITY,
            sat: None,
            max_stars: 9000,
            block_floor: BlockFloor::NONE,
            snr_noise: ApertureNoise::WHITE,
        };
        let again = fit_seeds(&inp, None);
        assert!(again.stars[first].fit.flags.extended());
        assert!(again.stars[first].voter(), "an extended seed votes (R6 is reverted)");
        assert_eq!(again.frame.voters, pm.frame.voters);
        assert_eq!(again.frame.extended_seeds, 1);
    }

    fn limited(n: usize) -> MeasureOptions {
        MeasureOptions { domain: raw(), ..MeasureOptions::with_limit(n) }
    }

    /// One float, as its bits in hex.
    fn bits(v: f64) -> String {
        format!("{:016x}", v.to_bits())
    }

    fn opt_bits(v: Option<f64>) -> String {
        v.map_or_else(|| "none".to_string(), bits)
    }

    /// A fit with the seven fields the ring pass fills blanked (Task 8y): they carry the plane's own `c` and rings, so two
    /// planes of different voter sets differ in them while the fit itself is the same.
    fn without_ring_fields(f: &StarFit) -> StarFit {
        StarFit { signal: 0.0, area: 0.0, sky_ring: f64::NAN, sky_ring_sigma: f64::NAN, sky_ring_n: 0, ap: [f64::NAN; crate::star_measure::photometry::DISC_STEPS], hfr: f64::NAN, ..*f }
    }

    /// Every field of a fit, each float as its bits (a NaN's payload and sign count), the flags byte as it is. The
    /// destructuring names every field: a field added to `StarFit` stops this compiling until it is listed.
    fn fit_bits(f: &StarFit) -> Vec<String> {
        let StarFit {
            x,
            y,
            background,
            amplitude,
            fwhm_x,
            fwhm_y,
            fwtm_x,
            fwtm_y,
            theta,
            beta,
            residual,
            signal,
            area,
            peak5,
            sky_ring,
            sky_ring_sigma,
            sky_ring_n,
            snr,
            ap,
            hfr,
            flags,
            fwhm_eff,
            pre_snr,
            sigma_d,
            weight,
        } = *f;
        let mut out: Vec<String> = [
            x, y, background, amplitude, fwhm_x, fwhm_y, fwtm_x, fwtm_y, theta, beta, residual, signal, area, peak5, sky_ring,
            sky_ring_sigma, snr, hfr, weight,
        ]
        .into_iter()
        .chain(ap)
        .map(bits)
        .collect();
        out.push(sky_ring_n.to_string());
        out.push(flags.0.to_string());
        out.extend([fwhm_eff, pre_snr, sigma_d].into_iter().map(opt_bits));
        out
    }

    /// Every field of an outcome, as [`fit_bits`] does a fit's.
    fn outcome_bits(o: &SeedOutcome) -> Vec<String> {
        let SeedOutcome {
            seed,
            reason,
            fit,
            candidate,
            visited,
            fitted,
            s_half,
            half,
            n_pix,
            n_clipped,
            theta_solved,
            lm_iters,
            lm_evals,
            chi2,
            chi2_pearson,
            dchi2,
            sat_clip: _,
            sat_floor: _,
        } = o;
        let Seed { x, y, peak, flux } = *seed;
        let mut out: Vec<String> = [x, y, peak, flux, *s_half, *theta_solved, *chi2, *chi2_pearson, *dchi2].into_iter().map(bits).collect();
        out.push(format!("{reason:?} {candidate} {visited} {fitted} {half} {n_pix} {n_clipped} {lm_iters} {lm_evals}"));
        out.extend(fit_bits(fit));
        out
    }

    /// Every field of the frame figures, each float as its bits.
    fn frame_bits(f: &FrameAggregates) -> Vec<String> {
        let FrameAggregates {
            voters,
            fwhm_px,
            fwhm_prepixel_px,
            beta,
            eccentricity,
            elongation_px,
            shape_n,
            shape_cov,
            hfr_median,
            snr_median,
            flux_median,
            peak_median,
            snr_weight,
            psf_signal,
            extended_seeds,
            extended_share,
            chi,
            chi_n,
            top_axis,
            top_n,
        } = f;
        let mut out: Vec<String> = [fwhm_px, fwhm_prepixel_px, beta, eccentricity, elongation_px, hfr_median, snr_median, flux_median, peak_median, snr_weight, psf_signal, chi, top_axis]
            .into_iter()
            .map(|v| opt_bits(*v))
            .collect();
        out.push(bits(*extended_share));
        out.push(format!("{voters} {shape_n} {shape_cov} {extended_seeds} {chi_n} {top_n}"));
        out
    }

    /// Every outcome and the frame's figures and the limit's counts of a measurement, as bits.
    fn bits_of(pm: &PlaneMeasurement) -> Vec<String> {
        let mut out: Vec<String> = pm.stars.iter().flat_map(outcome_bits).collect();
        out.extend(frame_bits(&pm.frame));
        out.push(format!("{} {} {}", pm.candidates, pm.visited, pm.whole));
        out.extend([pm.aperture_correction, pm.aperture_se, pm.reported_aperture_correction, pm.reported_aperture_se].map(opt_bits));
        out.push(format!("{:?} {}", pm.aperture_stars, pm.reported_aperture_stars));
        out
    }

    /// The index of the `need`-th voter in list order.
    fn nth_voter(pm: &PlaneMeasurement, need: usize) -> usize {
        pm.stars.iter().enumerate().filter(|(_, s)| s.voter()).map(|(i, _)| i).nth(need - 1).expect("enough voters")
    }

    #[test]
    fn a_frame_with_fewer_voters_than_n_is_whole_and_bit_identical_to_uncapped() {
        // 30 voters at N 1000: the block alone visits every candidate, the same path as uncapped
        let d = scene(30, |k| 900.0 + 40.0 * k as f64, 21);
        let uncapped = measure_plane(&d, W, H, &limited(1_000_000), None);
        let capped = measure_plane(&d, W, H, &limited(1000), None);
        assert!(uncapped.whole && capped.whole);
        assert!(uncapped.frame.voters >= 20 && uncapped.frame.voters < 1000);
        assert!(capped.stars.iter().filter(|s| s.visited).all(|s| s.fit.weight == 1.0));
        assert_eq!(bits_of(&capped), bits_of(&uncapped));
    }

    /// Athenaeum issue #46: an_absurd_budget_selects_every_seed_without_overflow. A star limit near the top of `usize`
    /// measures the frame whole, the bits of the uncapped one, and the limit's `⌈N / 2⌉` does not overflow
    /// (`(n + 1) / 2` panics at `usize::MAX` in a debug build and wraps to 0 in a release one).
    #[test]
    fn an_absurd_star_limit_measures_the_frame_whole_without_overflow() {
        let d = scene(30, |k| 900.0 + 40.0 * k as f64, 21);
        let uncapped = measure_plane(&d, W, H, &limited(1_000_000), None);
        assert!(uncapped.whole && uncapped.frame.voters >= 20, "premise: {} voters", uncapped.frame.voters);
        // `1 << (BITS - 2)` is 2^62 on a 64-bit target and 2^30 on a 32-bit one (a literal 2^62 does not compile there)
        for n in [usize::MAX, usize::MAX / 2, 1usize << (usize::BITS - 2)] {
            let pm = measure_plane(&d, W, H, &limited(n), None);
            assert!(pm.whole && pm.visited == pm.candidates, "N {n}: {} of {}", pm.visited, pm.candidates);
            assert!(pm.stars.iter().filter(|s| s.visited).all(|s| s.fit.weight == 1.0), "N {n}");
            assert_eq!(bits_of(&pm), bits_of(&uncapped), "N {n}");
        }
    }

    /// Athenaeum issue #46: budget_mode_counts_a_blended_candidates_refusal. 30 isolated stars and one more with two
    /// seeds on it (0.3 F apart: each seed lies inside the other's half-maximum ellipse), the pair's seeds last: the
    /// measurement path (`fit_stars_at`, the one fit's own `Blend` refusal) refuses both seeds of the pair `Blend`,
    /// counts the two, leaves exactly their seeds out of the fits, and refused plus accepted equals the seeds. (The
    /// detection of [`measure_plane`] merges two stars that close into one seed and fits a pair it keeps as two apart,
    /// so no detected list of such a scene reaches `Blend`.)
    #[test]
    fn a_blended_pairs_refusals_are_counted_and_named_on_the_measurement_path() {
        let mut stars: Vec<MoffatStar> =
            (0..30).map(|i| star(40.0 + 50.0 * (i % 6) as f64, 40.0 + 50.0 * (i / 6) as f64, 900.0, 4.0)).collect();
        stars.push(star(115.0, 65.0, 900.0, 4.0));
        let mut d = moffat_field(W, H, &stars, 4.0, SKY);
        add_noise(&mut d, NOISE, 9);
        // given positions: every star's centre, then a second seed 0.3 F along the last star
        let mut seeds: Vec<Seed> =
            stars.iter().map(|s| Seed { x: s.x, y: s.y, peak: s.amp, flux: 1.0 }).collect();
        seeds.push(Seed { x: 115.0 + 0.3 * 4.0, ..seeds[30] });
        let out = crate::star_measure::fit_stars_at(
            &d,
            W,
            H,
            &seeds,
            &crate::star_measure::FitStarsOptions { domain: raw(), ..Default::default() },
            None,
        );
        assert_eq!(out.refused.by_reason.get(&RefusalReason::Blend).copied(), Some(2), "{:?}", out.refused);
        assert_eq!(out.refused.accounted(out.fits.len()), out.seeds, "{:?}", out.refused);
        let refused: Vec<usize> = (0..seeds.len()).filter(|i| !out.fit_seeds.contains(i)).collect();
        assert_eq!(refused, vec![30, 31], "the pair's seeds, and only they, are not fitted: {:?}", out.refused);
        assert_eq!((out.fits.len(), out.refused.total()), (30, 2), "{:?}", out.refused);
    }

    /// Athenaeum issue #46: budget_mode_counts_a_blended_candidates_refusal, on the limited path. 30 isolated stars and
    /// one more with two seeds on it (0.3 F apart), the seeds supplied to [`fit_seeds`], which runs the star limit and
    /// tallies the refusals of the visited seeds itself (the other tally belongs to `fit_stars_at`). The pair's seeds
    /// are the two brightest of the list (indices 0 and 1), so the block, which visits the candidates in flux order,
    /// reaches them first whatever `N`: both are `Blend`, the two are counted, they are named by their seeds, no
    /// isolated star is touched, and accepted plus refused plus unfitted equals the seeds. The limit binds in the second
    /// arm (`N` 10: a block of 5 voters, and the rest's own 5 of the vdc order), and the pair is visited there, in the
    /// block, so the arm cannot pass on a limit that left the pair unvisited: the same two refusals, counted and named.
    #[test]
    fn a_blended_pairs_refusals_are_counted_and_named_on_the_limited_path() {
        let mut stars: Vec<MoffatStar> =
            (0..30).map(|i| star(40.0 + 50.0 * (i % 6) as f64, 40.0 + 50.0 * (i / 6) as f64, 900.0, 4.0)).collect();
        stars.push(star(115.0, 65.0, 900.0, 4.0));
        let mut d = moffat_field(W, H, &stars, 4.0, SKY);
        add_noise(&mut d, NOISE, 9);
        // the list is in flux order: the pair's two seeds (the star's centre, then 0.3 F along it) are the brightest, then
        // the isolated stars
        let pair = Seed { x: stars[30].x, y: stars[30].y, peak: stars[30].amp, flux: 100.0 };
        let mut seeds: Vec<Seed> = vec![pair, Seed { x: pair.x + 0.3 * 4.0, flux: 99.0, ..pair }];
        seeds.extend(stars[..30].iter().enumerate().map(|(k, s)| Seed { x: s.x, y: s.y, peak: s.amp, flux: 98.0 - k as f64 }));
        let noise = noise_of(NOISE as f64);
        let at = |max_stars: usize| {
            let inp = Inputs { w: W, h: H, max_stars, ..quiet_inputs(&d, &seeds, &[], &noise) };
            fit_seeds(&inp, None)
        };
        let blend = |f: &Fitted| f.refused.by_reason.get(&RefusalReason::Blend).copied();
        let named = |f: &Fitted| -> Vec<usize> {
            (0..seeds.len()).filter(|&i| f.stars[i].reason == Some(RefusalReason::Blend)).collect()
        };
        let fitted = at(9000);
        assert!(fitted.whole, "premise: the limit does not bind");
        assert_eq!(blend(&fitted), Some(2), "{:?}", fitted.refused);
        assert_eq!(named(&fitted), vec![0, 1], "the pair's seeds, and only they: {:?}", fitted.refused);
        let accepted = fitted.stars.iter().filter(|s| s.accepted()).count();
        assert_eq!(accepted, 30, "{:?}", fitted.refused);
        assert_eq!(fitted.refused.accounted(accepted), seeds.len(), "{:?}", fitted.refused);
        // the limit binding: the block reaches the pair first, so both seeds are visited, refused and named
        let cut = at(10);
        assert!(!cut.whole && cut.visited < cut.candidates, "premise: {} of {}", cut.visited, cut.candidates);
        assert!(cut.stars[0].visited && cut.stars[1].visited, "premise: the pair's seeds are visited under the limit");
        assert_eq!(blend(&cut), Some(2), "{:?}", cut.refused);
        assert_eq!(named(&cut), vec![0, 1], "the pair's seeds, and only they: {:?}", cut.refused);
        let accepted = cut.stars.iter().filter(|s| s.accepted()).count();
        assert_eq!(cut.refused.accounted(accepted), seeds.len(), "{:?}", cut.refused);
    }

    /// One returned fit's FWTMs, area and mean flux, each against what its own widths, β and signal give, never
    /// against [`figures::production_fit`]: the FWTM of a Moffat of width `fwhm` and β is
    /// `fwhm · sqrt((10^(1/β) − 1) / (2^(1/β) − 1))`, the area `π/4 · fwtm_x · fwtm_y`, the mean flux `signal / area`.
    fn assert_area_and_mean_flux(f: &StarFit, what: &str) {
        let close = |a: f64, b: f64, rel: f64| (a - b).abs() <= rel * b.abs();
        assert!(f.beta.is_finite() && f.beta > 0.0, "{what}: beta {f:?}");
        assert!(f.fwhm_x > 0.0 && f.fwhm_y > 0.0 && f.signal.is_finite() && f.signal > 0.0, "{what}: {f:?}");
        let fwtm = |fwhm: f64| fwhm * ((10f64.powf(1.0 / f.beta) - 1.0) / (2f64.powf(1.0 / f.beta) - 1.0)).sqrt();
        assert!(close(f.fwtm_x, fwtm(f.fwhm_x), 1e-9), "{what}: fwtm_x {} against {}: {f:?}", f.fwtm_x, fwtm(f.fwhm_x));
        assert!(close(f.fwtm_y, fwtm(f.fwhm_y), 1e-9), "{what}: fwtm_y {} against {}: {f:?}", f.fwtm_y, fwtm(f.fwhm_y));
        let area = std::f64::consts::FRAC_PI_4 * f.fwtm_x * f.fwtm_y;
        assert!(area > 0.0 && close(f.area, area, 1e-12), "{what}: area {} against {area}: {f:?}", f.area);
        assert!(close(f.mean_flux(), f.signal / f.area, 1e-12), "{what}: mean flux {} against {}", f.mean_flux(), f.signal / f.area);
    }

    /// Athenaeum issue #46: fixed_beta_fit_recovers_centre_width_background_and_aperture_signal (its area and mean flux
    /// lines, and its `f.eccentricity() < 0.15` line). The fits `measure_plane` and `fit_stars_at` return carry an area
    /// of `π/4 · fwtm_x · fwtm_y` and a mean flux of `signal / area` (starloom's `measure` reads `mean_flux`), the FWTMs
    /// those of a Moffat of the fit's own width and β; the expected values come from the fit's own fields. The scene's
    /// stars are round (one alpha on both axes, no angle), so every returned fit of either path also reads an
    /// eccentricity under 0.15, as the deleted test required of its round Moffat stars (the amplitudes run 4000 to 8350
    /// over a noise of 6: the deleted test's stars were noise-free, and at 900 a faint star's fitted widths scatter
    /// enough to read 0.15).
    #[test]
    fn a_returned_fits_area_and_mean_flux_follow_from_its_own_fwtms_and_signal_and_a_round_star_reads_round() {
        let d = scene(30, |k| 4000.0 + 150.0 * k as f64, 21);
        let pm = measure_plane(&d, W, H, &limited(1000), None);
        let accepted: Vec<&SeedOutcome> = pm.accepted().collect();
        assert!(accepted.len() >= 20, "premise: {} accepted", accepted.len());
        for s in &accepted {
            assert_area_and_mean_flux(&s.fit, "measure_plane");
            assert!(s.fit.eccentricity() < 0.15, "measure_plane: a round star's eccentricity {}: {:?}", s.fit.eccentricity(), s.fit);
        }
        let seeds = seeds_of(&pm);
        let out = crate::star_measure::fit_stars_at(
            &d,
            W,
            H,
            &seeds,
            &crate::star_measure::FitStarsOptions { domain: raw(), ..Default::default() },
            None,
        );
        assert!(out.fits.len() >= 20, "premise: {} fits", out.fits.len());
        for f in &out.fits {
            assert_area_and_mean_flux(f, "fit_stars_at");
            assert!(f.eccentricity() < 0.15, "fit_stars_at: a round star's eccentricity {}: {f:?}", f.eccentricity());
        }
    }

    /// A floor of `stars` kept fits that keeps every accepted fit (no cut of its own).
    fn floor_of(stars: usize) -> BlockFloor {
        BlockFloor { stars, max_eccentricity: 1.0, min_fit_snr: 0.0 }
    }

    /// Athenaeum #37: a floor on the block over ⌈N / 2⌉ makes the block that many kept fits; the rest keeps its own
    /// N − ⌈N / 2⌉; a floor at or under ⌈N / 2⌉ moves no bit.
    #[test]
    fn the_block_holds_the_floors_kept_fits_when_n_is_under_twice_it() {
        let d = scene(48, |k| 900.0 + 40.0 * k as f64, 22);
        let at = |n: usize, floor: usize| {
            measure_plane(&d, W, H, &MeasureOptions { block_floor: floor_of(floor), ..limited(n) }, None)
        };
        let block_voters = |pm: &PlaneMeasurement| pm.voters().filter(|s| s.fit.flags.block()).count();
        // N 20 under twice a floor of 30: 30 block voters (every accepted fit here votes) and the rest's own 10
        let pm = at(20, 30);
        assert!(!pm.whole);
        assert_eq!((block_voters(&pm), pm.voters().count()), (30, 40));
        assert!(pm.voters().filter(|s| s.fit.flags.block()).all(|s| s.fit.weight == 1.0));
        assert!(pm.voters().filter(|s| !s.fit.flags.block()).all(|s| s.fit.weight > 1.0));
        // no floor: the block is ⌈N / 2⌉ voters, as it was
        let none = at(20, 0);
        assert_eq!((block_voters(&none), none.voters().count()), (10, 20));
        // a floor up to ⌈N / 2⌉ moves nothing
        for floor in [1usize, 5, 10] {
            assert_eq!(bits_of(&at(20, floor)), bits_of(&none), "floor {floor}");
        }
    }

    /// 48 stars on the grid, the brightest 24 elongated (axes 3 : 2, a fitted eccentricity near 0.75, over 0.5 and under
    /// the `Line` refusal: they vote), the other 24 round.
    fn trailed_head_scene(seed: u64) -> Vec<f32> {
        let alpha = 4.0 / (2.0 * (2f64.powf(0.25) - 1.0).sqrt());
        let stars: Vec<MoffatStar> = (0..48usize)
            .map(|k| {
                let (x, y, amp) = (30.0 + 40.0 * (k % 8) as f64, 30.0 + 40.0 * (k / 8) as f64, 900.0 + 40.0 * k as f64);
                if k >= 24 {
                    MoffatStar { x, y, amp, alpha_x: 1.2 * alpha, alpha_y: 0.8 * alpha, theta: 0.0 }
                } else {
                    star(x, y, amp, 4.0)
                }
            })
            .collect();
        let mut d = moffat_field(W, H, &stars, 4.0, SKY);
        add_noise(&mut d, NOISE, seed);
        d
    }

    /// Codex r1 P1-1: the floor counts what registration keeps. A field whose brightest voters fail registration's
    /// eccentricity cut: N 20, a budget of 14. A floor that counted voters (I1) stopped the block at the 14th voter, all
    /// trailed, and left registration none; this one goes on into the round stars until 14 fits are kept.
    #[test]
    fn the_floor_counts_the_fits_registration_keeps_where_many_voters_fail_its_cuts() {
        let d = trailed_head_scene(26);
        let floor = BlockFloor { stars: 14, max_eccentricity: 0.5, min_fit_snr: 0.0 };
        let kept_in_block = |pm: &PlaneMeasurement| {
            pm.stars.iter().filter(|s| s.fit.flags.block() && s.accepted() && floor.keeps(&s.fit)).count()
        };
        let voters_only = BlockFloor { max_eccentricity: 1.0, ..floor };
        let before = measure_plane(&d, W, H, &MeasureOptions { block_floor: voters_only, ..limited(20) }, None);
        let after = measure_plane(&d, W, H, &MeasureOptions { block_floor: floor, ..limited(20) }, None);
        // the elongated ones vote (the cut is registration's, not Measure's) and head the order
        assert!(kept_in_block(&before) < 14, "{} kept fits in the voter-counted block", kept_in_block(&before));
        assert_eq!(kept_in_block(&after), 14, "the block holds the budget after the cuts");
        assert!(after.stars.iter().filter(|s| s.fit.flags.block()).count() > before.stars.iter().filter(|s| s.fit.flags.block()).count());
        // the rest keeps its own 10 voters
        assert_eq!(after.voters().filter(|s| !s.fit.flags.block()).count(), 10);
        // and the cut is the visit order's alone: the block is a prefix of the flux order
        let edge = after.stars.iter().rposition(|s| s.fit.flags.block()).unwrap();
        assert!(after.stars[..=edge].iter().all(|s| !s.visited || s.fit.flags.block() == s.fitted));
    }

    /// The block's rule at limit `n` on the 48-star scene: the first ⌈n / 2⌉ voters in list order and every candidate in
    /// front of the last of them at weight 1, BLOCK on the fits that ran; the rest without it.
    fn check_the_block_at(n: usize) {
        let d = scene(48, |k| 900.0 + 40.0 * k as f64, 22);
        let all = measure_plane(&d, W, H, &limited(1_000_000), None);
        let total = all.frame.voters;
        assert!(total >= 40, "voters {total}");
        let pm = measure_plane(&d, W, H, &limited(n), None);
        assert!(!pm.whole && pm.visited < pm.candidates, "N {n}");
        // N voters are kept, the first ceil(N / 2) of them in list order are the block
        assert_eq!(pm.voters().count(), n, "N {n}");
        let need = n.div_ceil(2);
        let edge = nth_voter(&pm, need);
        let block = pm.stars.iter().filter(|s| s.visited && s.fit.weight == 1.0).count();
        assert!(block >= need, "N {n}: the block visited {block} seeds");
        for (i, s) in pm.stars.iter().enumerate() {
            if !s.visited {
                assert!(s.reason == Some(RefusalReason::Unfitted) && !s.fit.flags.block(), "N {n}: seed {i}");
                assert_eq!(s.fit.weight, 0.0, "N {n}: an unvisited seed has no weight, seed {i}");
            } else if i <= edge {
                // the block: every candidate in front of its last voter, at weight 1, BLOCK on the fits that ran
                assert_eq!(s.fit.weight, 1.0, "N {n}: seed {i}");
                assert_eq!(s.fit.flags.block(), s.fitted, "N {n}: seed {i}");
            } else {
                assert!(!s.fit.flags.block(), "N {n}: seed {i}: a rest fit has no BLOCK bit");
            }
        }
        // a block fit is the uncapped fit of the same seed, bit for bit (both carry BLOCK; the ring pass's fields are the plane's own)
        for (i, s) in pm.stars.iter().enumerate().take(edge + 1) {
            assert_eq!(fit_bits(&without_ring_fields(&s.fit)), fit_bits(&without_ring_fields(&all.stars[i].fit)), "N {n}: seed {i}");
        }
    }

    #[test]
    fn the_block_holds_the_first_half_voters_at_weight_1_with_the_block_bit() {
        check_the_block_at(20);
    }

    #[test]
    fn an_odd_n_takes_the_ceiling_of_half_for_the_block() {
        // N 21: ceil(21 / 2) = 11 block voters; the floor's 10 would end the block a voter early
        check_the_block_at(21);
    }

    /// 48 round stars of amplitude 900 + 40 k, and two more things, both at the head of the flux order (the block's):
    /// a trailed star (axes 16 and 2 px: its fit runs and is refused `Line`) and two clipped pixels inside the brightest
    /// round star's start window but outside its 3 x 3, so it is a candidate whose screen drops it (`Unfitted`,
    /// SATURATED, no fit).
    fn block_scene(seed: u64) -> Vec<f32> {
        let alpha = 4.0 / (2.0 * (2f64.powf(0.25) - 1.0).sqrt());
        let mut stars: Vec<MoffatStar> = (0..48usize)
            .map(|k| star(30.0 + 40.0 * (k % 8) as f64, 30.0 + 40.0 * (k / 8) as f64, 900.0 + 40.0 * k as f64, 4.0))
            .collect();
        stars.push(MoffatStar { x: 30.0, y: 270.0, amp: 6000.0, alpha_x: 4.0 * alpha, alpha_y: 0.5 * alpha, theta: 0.3 });
        let mut d = moffat_field(W, H, &stars, 4.0, SKY);
        add_noise(&mut d, NOISE, seed);
        // the brightest round star is k = 47 at (310, 230)
        d[230 * W + 315] = 65535.0;
        d[234 * W + 310] = 65535.0;
        d
    }

    fn seed_near(pm: &PlaneMeasurement, x: f64, y: f64) -> usize {
        pm.stars
            .iter()
            .position(|s| (s.seed.x - x).abs() < 1.0 && (s.seed.y - y).abs() < 1.0)
            .unwrap_or_else(|| panic!("no seed near ({x}, {y})"))
    }

    #[test]
    fn the_block_bit_is_on_the_fits_that_ran_and_only_on_them() {
        let d = block_scene(25);
        let pm = measure_plane(&d, W, H, &limited(20), None);
        let edge = nth_voter(&pm, 10);
        // a block seed the screen drops: a candidate, visited at weight 1, flagged SATURATED, never fitted, no BLOCK
        let sat = seed_near(&pm, 310.0, 230.0);
        let s = &pm.stars[sat];
        assert!(sat < edge, "the clipped star is in the block's span");
        assert!(s.candidate && s.visited && !s.fitted, "{s:?}");
        assert!(s.fit.flags.saturated() && s.reason == Some(RefusalReason::Unfitted));
        assert_eq!(s.fit.weight, 1.0);
        assert!(!s.fit.flags.block(), "a visit that ran no fit has no BLOCK");
        // a block seed whose fit ran and was refused: BLOCK, though it is no voter
        let line = seed_near(&pm, 30.0, 270.0);
        let l = &pm.stars[line];
        assert!(line < edge && l.fitted && l.reason == Some(RefusalReason::Line), "{:?}", l.reason);
        assert!(l.fit.flags.block() && !l.voter(), "a refused fit that ran carries BLOCK");
        // and the rule over the whole block: BLOCK exactly where the fit ran
        let block_fits = pm.stars[..=edge].iter().filter(|s| s.fitted && s.fit.flags.block()).count();
        assert!(block_fits >= 10);
        assert!(pm.stars[..=edge].iter().all(|s| !s.visited || s.fit.flags.block() == s.fitted));
        assert!(pm.stars[edge + 1..].iter().all(|s| !s.fit.flags.block()));
    }

    #[test]
    fn a_rest_fit_weighs_r_over_visited() {
        let d = scene(48, |k| 900.0 + 40.0 * k as f64, 23);
        let pm = measure_plane(&d, W, H, &limited(20), None);
        let tenth = nth_voter(&pm, 10);
        let block_visits = pm.stars[..=tenth].iter().filter(|s| s.visited).count();
        let rest_visits = pm.visited - block_visits;
        let r = pm.candidates - block_visits;
        assert!(rest_visits >= 10 && rest_visits < r);
        let want = r as f64 / rest_visits as f64;
        let rest: Vec<&SeedOutcome> = pm.stars.iter().skip(tenth + 1).filter(|s| s.visited).collect();
        assert_eq!(rest.len(), rest_visits);
        assert!(rest.iter().all(|s| s.fit.weight.to_bits() == want.to_bits() && want > 1.0));
        // the frame figure is the weighted median of the voters' effective widths
        let mut eff: Vec<(f64, f64)> = pm.voters().map(|v| (v.fit.fwhm_eff.unwrap(), v.fit.weight)).collect();
        let want_fwhm = limit::weighted_median(&mut eff).unwrap();
        assert_eq!(pm.frame.fwhm_px.unwrap().to_bits(), want_fwhm.to_bits());
    }

    #[test]
    fn a_frame_that_ends_whole_after_the_rest_ran_has_unit_weights_and_the_uncapped_figures() {
        // 36 voters or fewer at N 40: the block takes the first 20 voters, the rest runs and visits every candidate left
        let d = scene(36, |k| 900.0 + 40.0 * k as f64, 26);
        let all = measure_plane(&d, W, H, &limited(1_000_000), None);
        assert!(all.frame.voters >= 30 && all.frame.voters < 40, "voters {}", all.frame.voters);
        let pm = measure_plane(&d, W, H, &limited(40), None);
        assert!(pm.whole && pm.visited == pm.candidates, "{} of {}", pm.visited, pm.candidates);
        let edge = nth_voter(&pm, 20);
        // the rest ran: it fitted seeds after the block's last voter
        assert!(pm.stars[edge + 1..].iter().any(|s| s.fitted), "the rest ran");
        // whole: every kept weight is exactly 1 (R / R), and the figures are the uncapped ones
        assert!(pm.stars.iter().filter(|s| s.visited).all(|s| s.fit.weight.to_bits() == 1.0f64.to_bits()));
        assert_eq!(frame_bits(&pm.frame), frame_bits(&all.frame));
        // every fit is the uncapped fit but for the BLOCK bit, which the rest's fits do not carry (uncapped puts every fit
        // in the block): the claim is the weights and the figures, not the flags
        for (i, (c, u)) in pm.stars.iter().zip(&all.stars).enumerate() {
            let (mut cf, mut uf) = (c.fit, u.fit);
            cf.flags = StarFlags(cf.flags.0 & !StarFlags::BLOCK.0);
            uf.flags = StarFlags(uf.flags.0 & !StarFlags::BLOCK.0);
            assert_eq!(fit_bits(&cf), fit_bits(&uf), "seed {i}");
            assert_eq!(c.fit.flags.block(), i <= edge && c.fitted, "seed {i}: BLOCK only on the block's fits");
            assert_eq!(u.fit.flags.block(), u.fitted, "seed {i}: uncapped has every fit in the block");
        }
    }

    #[test]
    fn the_driver_gives_the_same_bits_on_one_and_four_threads() {
        let d = scene(48, |k| 900.0 + 40.0 * k as f64, 24);
        let pool = |n: usize| Arc::new(rayon::ThreadPoolBuilder::new().num_threads(n).build().unwrap());
        let (one, four) = (pool(1), pool(4));
        for n in [1_000_000usize, 50, 20] {
            let a = measure_plane(&d, W, H, &limited(n), Some(&one));
            let b = measure_plane(&d, W, H, &limited(n), Some(&four));
            let c = measure_plane(&d, W, H, &limited(n), None);
            assert_eq!(bits_of(&a), bits_of(&b), "N {n}: 1 against 4 threads");
            assert_eq!(bits_of(&a), bits_of(&c), "N {n}: 1 thread against the global pool");
            let kept: Vec<(usize, u64)> =
                a.stars.iter().enumerate().filter(|(_, s)| s.visited).map(|(i, s)| (i, s.fit.weight.to_bits())).collect();
            assert!(!kept.is_empty());
            assert_eq!(a.whole, n != 20, "N {n}");
        }
    }

    fn given_opts() -> crate::star_measure::FitStarsOptions<'static> {
        crate::star_measure::FitStarsOptions { domain: raw(), ..Default::default() }
    }

    /// A given position is fitted by `fit_one` itself: the same window, the plane's noise and gain as the measure path
    /// reads them, so a lone seed's fit equals `fit_one`'s bit for bit (the angle is the solver's, as the voters').
    #[test]
    fn fit_stars_at_runs_the_one_fit() {
        let d = scene(24, |k| 800.0 + 30.0 * k as f64, 31);
        let pm = measure_plane(&d, W, H, &opts(), None);
        let i = pm.stars.iter().position(|s| s.voter()).expect("a voter");
        let seed = pm.stars[i].seed;
        let out = crate::star_measure::fit_stars_at(&d, W, H, &[seed], &given_opts(), None);
        assert_eq!((out.fits.len(), out.seeds, out.fit_seeds.clone()), (1, 1, vec![0]));
        let working = domain::to_working_units(&d, &raw());
        let seeds = [seed];
        let grid = SeedGrid::new(&seeds, W, H);
        let mut sc = RingScratch::default();
        let win = window_of(&working, None, W, H, &seeds, &grid, 0, pm.noise.sigma, &mut sc);
        let want = fit_one(&working, None, W, H, &seeds, &grid, 0, &win, &pm.noise, pm.gain.unwrap(), f64::INFINITY, &ApertureNoise::WHITE, &mut sc);
        assert!(want.reason.is_none());
        let (a, b) = (&out.fits[0], &want.fit);
        for (name, x, y) in [
            ("x", a.x, b.x),
            ("y", a.y, b.y),
            ("background", a.background, b.background),
            ("amplitude", a.amplitude, b.amplitude),
            ("fwhm_x", a.fwhm_x, b.fwhm_x),
            ("fwhm_y", a.fwhm_y, b.fwhm_y),
            ("beta", a.beta, b.beta),
            ("peak5", a.peak5, b.peak5),
        ] {
            assert_eq!(x.to_bits(), y.to_bits(), "{name}: {x} against {y}");
        }
        // the post-fit steps ran: a ring sky, an SNR and a half-flux radius
        assert!(a.sky_ring.is_finite() && a.snr.is_finite() && a.hfr.is_finite(), "{:?}", (a.sky_ring, a.snr, a.hfr));
    }

    /// Z1: the five-brightest mean of the pixels a fit gathers, in working units: the window's disc (`half + 1/2`) about
    /// the seed's pixel, every present pixel in it (a lone star: no neighbour's pixel is left out).
    fn region_peak5(working: &[f32], cx: i64, cy: i64, half: usize) -> f64 {
        let r2 = (half as f64 + 0.5).powi(2);
        let mut v = Vec::new();
        for dy in -(half as i64)..=half as i64 {
            for dx in -(half as i64)..=half as i64 {
                if ((dx * dx + dy * dy) as f64) <= r2 {
                    v.push(working[((cy + dy) as usize) * W + (cx + dx) as usize] as f64);
                }
            }
        }
        v.sort_by(|a, b| b.total_cmp(a));
        v[..5].iter().sum::<f64>() / 5.0
    }

    /// Z1: an accepted fit of the list carries `peak5`, the mean of the five brightest pixels of its window, in working
    /// units: raw ADU as they are, a calibrated plane times `ADU_SCALE`.
    #[test]
    fn an_accepted_fit_carries_the_five_brightest_mean_of_its_window_in_working_units() {
        let stars = [star(150.3, 120.6, 3000.0, 4.0)];
        let mut adu = moffat_field(W, H, &stars, 4.0, SKY);
        add_noise(&mut adu, NOISE, 41);
        let cal: Vec<f32> = adu.iter().map(|v| v / 65535.0).collect();
        let cal_domain = Domain::Calibrated { gain_e_per_unit: Some(65535.0), ceiling: None };
        for (plane, domain) in [(adu, raw()), (cal, cal_domain)] {
            let o = MeasureOptions { domain: domain.clone(), ..MeasureOptions::with_limit(9000) };
            let pm = measure_plane(&plane, W, H, &o, None);
            let s = pm
                .stars
                .iter()
                .find(|s| s.reason.is_none() && (s.seed.x - 150.3).abs() < 1.5 && (s.seed.y - 120.6).abs() < 1.5)
                .expect("the star is fitted");
            let working = domain::to_working_units(&plane, &domain);
            let want = region_peak5(&working, s.seed.x.round() as i64, s.seed.y.round() as i64, s.half);
            let got = s.fit.peak5;
            assert!(got.is_finite(), "peak5 {got}");
            assert!((got - want).abs() <= 1e-9 * want.abs(), "{domain:?}: peak5 {got} vs {want}");
            // the star's peak is far above the sky: peak5 is in the same units as the background
            assert!(got > s.fit.background, "peak5 {got} background {}", s.fit.background);
        }
    }

    /// Z1: only an accepted fit carries `peak5`; a seed refused after its fit, one the screen left unfitted and a seed
    /// refused at the border keep NaN.
    #[test]
    fn a_refused_or_unfitted_seed_keeps_peak5_nan() {
        let d = scene(40, |k| if k < 20 { 3000.0 } else { 30.0 }, 13);
        let pm = measure_plane(&d, W, H, &opts(), None);
        let (mut accepted, mut refused) = (0, 0);
        for s in &pm.stars {
            if s.reason.is_none() && s.fitted {
                accepted += 1;
                assert!(s.fit.peak5.is_finite(), "accepted fit without peak5: {:?}", s.fit);
            } else {
                refused += 1;
                assert!(s.fit.peak5.is_nan(), "{:?}: peak5 {}", s.reason, s.fit.peak5);
            }
        }
        assert!(accepted >= 15 && refused >= 5, "accepted {accepted}, refused {refused}");
    }

    /// Z1: `peak5` is not persisted: a fit written and read back keeps every persisted field and has NaN there.
    #[cfg(feature = "serde")]
    #[test]
    fn a_decoded_fit_has_peak5_nan() {
        let d = scene(24, |k| 800.0 + 30.0 * k as f64, 31);
        let pm = measure_plane(&d, W, H, &opts(), None);
        let s = pm.stars.iter().find(|s| s.reason.is_none()).expect("an accepted fit");
        assert!(s.fit.peak5.is_finite());
        let back: StarFit = serde_json::from_str(&serde_json::to_string(&s.fit).unwrap()).unwrap();
        assert!(back.peak5.is_nan());
        assert_eq!(back.x.to_bits(), s.fit.x.to_bits());
    }

    /// A given position is fitted as asked: a seed the screen left `Unfitted`, one the limit did not visit and one whose
    /// start window holds a clipped pixel are all fitted.
    #[test]
    fn fit_stars_at_bypasses_the_screen_and_the_limit() {
        // faint seeds under 0.6 nu0 beside bright ones
        let d = scene(40, |k| if k < 20 { 3000.0 } else { 30.0 }, 13);
        let pm = measure_plane(&d, W, H, &opts(), None);
        let screened: Vec<Seed> = pm
            .stars
            .iter()
            .filter(|s| s.visited && s.reason == Some(RefusalReason::Unfitted) && !s.fit.flags.saturated())
            .map(|s| s.seed)
            .collect();
        assert!(screened.len() >= 5, "faint seeds the screen skipped: {}", screened.len());
        let out = crate::star_measure::fit_stars_at(&d, W, H, &screened, &given_opts(), None);
        assert_eq!(out.refused.by_reason.get(&RefusalReason::Unfitted), None, "no seed is left unfitted");
        assert_eq!(out.fits.len() + out.refused.total(), screened.len(), "every given seed has its outcome");
        assert!(out.fits.len() >= 2, "the faint seeds are fitted: {} of {}", out.fits.len(), screened.len());
        // the limit: a star limit of 20 leaves seeds unvisited; given, they are fitted
        let d = scene(48, |k| 800.0 + 30.0 * k as f64, 12);
        let limited = measure_plane(&d, W, H, &MeasureOptions { domain: raw(), ..MeasureOptions::with_limit(20) }, None);
        let rest: Vec<Seed> = limited.stars.iter().filter(|s| !s.visited).map(|s| s.seed).collect();
        assert!(rest.len() >= 5, "seeds the limit did not visit: {}", rest.len());
        let out = crate::star_measure::fit_stars_at(&d, W, H, &rest, &given_opts(), None);
        assert!(out.fits.len() >= rest.len() / 2, "{} fits of {}", out.fits.len(), rest.len());
        // a saturated start window: fitted, flagged, not `Unfitted`
        let stars = [star(100.0, 100.0, 3000.0, 4.0)];
        let mut d = moffat_field(W, H, &stars, 4.0, SKY);
        add_noise(&mut d, NOISE, 15);
        d[100 * W + 105] = 65535.0;
        d[104 * W + 100] = 65535.0;
        let seed = Seed { x: 100.0, y: 100.0, peak: 3000.0, flux: 3000.0 };
        let out = crate::star_measure::fit_stars_at(&d, W, H, &[seed], &given_opts(), None);
        assert_eq!(out.refused.by_reason.get(&RefusalReason::Unfitted), None);
        assert_eq!(out.fits.len(), 1, "{:?}", out.refused);
        assert!(out.fits[0].flags.saturated(), "the clipped pixels are left out and the star flagged");
    }

    /// The seven fields the ring pass fills, as bits.
    fn ring_fields(f: &StarFit) -> Vec<u64> {
        [f.signal, f.area, f.sky_ring, f.sky_ring_sigma, f64::from(f.sky_ring_n), f.hfr].into_iter().chain(f.ap).map(f64::to_bits).collect()
    }

    /// Task 8y: an accepted fit of the list carries the ring pass's fields, the very ones `fit_stars_at` gives the same
    /// seed (the same seeds, so the same rings and the same `c`); a refused or unfitted seed keeps the one path's blanks;
    /// the frame's figures are the medians over the stored fields.
    #[test]
    fn an_accepted_fit_carries_the_ring_passs_fields() {
        let d = scene(48, |k| 800.0 + 30.0 * k as f64, 12);
        let pm = measure_plane(&d, W, H, &opts(), None);
        assert!(pm.frame.measured());
        let seeds = seeds_of(&pm);
        let out = crate::star_measure::fit_stars_at(&d, W, H, &seeds, &given_opts(), None);
        assert_eq!(out.aperture_correction.map(f64::to_bits), pm.aperture_correction.map(f64::to_bits), "the same c");
        let mut compared = 0;
        for (fit, &si) in out.fits.iter().zip(&out.fit_seeds) {
            if !pm.stars[si].accepted() {
                continue;
            }
            let s = &pm.stars[si].fit;
            assert!(s.signal > 0.0 && s.area > 0.0 && s.sky_ring.is_finite() && s.sky_ring_n > 0 && s.hfr.is_finite(), "seed {si}: {s:?}");
            assert_eq!(s.signal.to_bits(), fit.signal.to_bits(), "seed {si}: signal");
            assert_eq!(ring_fields(s), ring_fields(fit), "seed {si}: the ring fields");
            compared += 1;
        }
        assert!(compared >= 30, "{compared} seeds compared");
        // the frame's figures are the medians over the stored fields
        let stored: Vec<&StarFit> = pm.voters().map(|v| &v.fit).collect();
        let fig = figures::voter_figures(&stored);
        assert_eq!(fig.hfr.map(f64::to_bits), pm.frame.hfr_median.map(f64::to_bits));
        assert_eq!(fig.flux.map(f64::to_bits), pm.frame.flux_median.map(f64::to_bits));
        // a fit that was not accepted keeps the one path's blanks
        let faint = scene(40, |k| if k < 20 { 3000.0 } else { 30.0 }, 13);
        let pm = measure_plane(&faint, W, H, &opts(), None);
        let refused: Vec<&SeedOutcome> = pm.stars.iter().filter(|s| !s.accepted()).collect();
        assert!(!refused.is_empty(), "some seeds are refused or unfitted");
        for s in refused {
            let f = &s.fit;
            assert_eq!((f.signal.to_bits(), f.area.to_bits(), f.sky_ring_n), (0f64.to_bits(), 0f64.to_bits(), 0), "{:?}", s.reason);
            assert!(f.sky_ring.is_nan() && f.sky_ring_sigma.is_nan() && f.ap.iter().all(|v| v.is_nan()) && f.hfr.is_nan(), "{:?}", s.reason);
        }
    }

    /// Task 8y: a plane under `MIN_VOTERS` voters runs no ring pass: each accepted fit gets the uncorrected model flux and
    /// its area, and the ring fields stay NaN / 0 (not measured).
    #[test]
    fn under_ten_voters_signal_is_the_uncorrected_model_flux() {
        let d = scene(9, |_| 3000.0, 12);
        let pm = measure_plane(&d, W, H, &opts(), None);
        assert!(!pm.frame.measured());
        let mut n = 0;
        for s in pm.stars.iter().filter(|s| s.accepted()) {
            let g = figures::production_fit(&s.fit, s.theta_solved);
            let f = &s.fit;
            assert!(f.signal > 0.0 && f.area > 0.0);
            assert_eq!(f.signal.to_bits(), crate::star_measure::model_flux_in_fwtm(&g).to_bits());
            assert_eq!(f.area.to_bits(), g.area.to_bits());
            assert!(f.sky_ring.is_nan() && f.sky_ring_sigma.is_nan() && f.ap.iter().all(|v| v.is_nan()) && f.hfr.is_nan() && f.sky_ring_n == 0);
            n += 1;
        }
        assert!(n >= 5, "{n} accepted");
    }

    /// The ring census is asked for and never read by a figure: a measurement without it has no counts, one with it carries them,
    /// and every star, every frame figure and every other field is the same (the stacking Measure never asks).
    #[test]
    fn the_ring_census_is_the_analysis_entrys_and_moves_no_measured_number() {
        let d = scene(48, |k| 800.0 + 30.0 * k as f64, 12);
        let off = measure_plane(&d, W, H, &opts(), None);
        assert_eq!((off.ring_tested, off.rings), (None, None));
        let on = measure_plane(&d, W, H, &MeasureOptions { ring_census: true, ..opts() }, None);
        // round stars: some are testable, none is a ring
        assert!(on.ring_tested.is_some_and(|n| n >= 5), "{:?}", on.ring_tested);
        assert_eq!(on.rings, Some(0));
        let text = |pm: &PlaneMeasurement| {
            (
                format!("{:?}", pm.stars),
                format!("{:?}", pm.frame),
                format!("{:?}", (pm.noise, pm.sky, pm.seeds, pm.candidates, pm.visited, pm.whole, pm.gain.unwrap(), &pm.refused)),
                format!("{:?}", (pm.aperture_correction, pm.clip_floor, pm.clip_evidence, pm.lm_iters, pm.lm_evals)),
            )
        };
        assert_eq!(text(&off), text(&on));
        // a plane with no star has no seed: nothing to count, counted as nothing
        let blank = vec![SKY; W * H];
        let none = measure_plane(&blank, W, H, &MeasureOptions { ring_census: true, ..opts() }, None);
        assert_eq!((none.ring_tested, none.rings), (Some(0), Some(0)));
    }

    // The saturation level (Athenaeum #35).

    /// A calibrated plane's full scale in working units, and the synthetic sensor's ADC clip.
    const FS: f64 = 65535.0;
    /// The synthetic sensor's dark level, ADU.
    const DARK: f64 = 400.0;

    /// The rule before Athenaeum #35: a tie's maximum the one level, no verdict.
    fn tie_rule(sat: &SaturationPlane, level: StarSat) -> StarSat {
        StarSat::tie_only(sat, level.seeds.len())
    }

    /// A calibrated plane with a stated gain of 1 e- per working ADU.
    fn cal_opts() -> MeasureOptions {
        MeasureOptions { domain: Domain::Calibrated { gain_e_per_unit: Some(FS), ceiling: None }, ..MeasureOptions::with_limit(9000) }
    }

    /// 56 stars on a 40 px grid, amplitude `amp_of(k)`, FWHM `fwhm`.
    fn grid_stars(amp_of: impl Fn(usize) -> f64, fwhm: f64) -> Vec<MoffatStar> {
        (0..56).map(|k| star(30.3 + 40.0 * (k % 8) as f64, 30.6 + 40.0 * (k / 8) as f64, amp_of(k), fwhm)).collect()
    }

    /// Every third star clipped on the raw (150 000 to 250 000 ADU), the rest 2 000 to 40 500 ADU (unclipped).
    fn clip_amp(k: usize) -> f64 {
        if k % 3 == 0 {
            150_000.0 + 25_000.0 * (k % 5) as f64
        } else {
            2_000.0 + 700.0 * k as f64
        }
    }

    /// A sensor's frame and its calibration: `stars` on the sky, times a vignetting flat (1 at the centre, `1 - vig` at
    /// the corners), plus `DARK` and noise 6, clipped at the ADC's `FS` (every raw-clipped pixel at `FS`: a tie); then
    /// the dark subtracted and divided by the master flat, the vignetting times a pixel noise of 0.3 %. The clip spreads
    /// over `(FS - DARK) / flat(x, y)` and nothing ties. Returns the calibrated plane in `[0, 1]` units and which
    /// pixels the raw clipped.
    fn calibrated_field(stars: &[MoffatStar], vig: f64, seed: u64) -> (Vec<f32>, Vec<bool>) {
        let flat_at = |i: usize| {
            let (x, y) = ((i % W) as f64 - W as f64 / 2.0, (i / W) as f64 - H as f64 / 2.0);
            1.0 - vig * (x * x + y * y) / ((W * W + H * H) as f64 / 4.0)
        };
        let signal = moffat_field(W, H, stars, 4.0, SKY);
        let mut raw: Vec<f32> = signal.iter().enumerate().map(|(i, &v)| (f64::from(v) * flat_at(i) + DARK) as f32).collect();
        add_noise(&mut raw, NOISE, seed);
        let clipped: Vec<bool> = raw.iter().map(|&v| f64::from(v) >= FS).collect();
        let mut flat_noise = vec![0.0f32; W * H];
        add_noise(&mut flat_noise, 0.003, seed ^ 0x9e37_79b9);
        let cal = raw
            .iter()
            .enumerate()
            .map(|(i, &v)| ((f64::from(v).min(FS) - DARK) / (flat_at(i) * (1.0 + f64::from(flat_noise[i]))) / FS) as f32)
            .collect();
        (cal, clipped)
    }

    /// The list index of the seed within 2 px of `(x, y)`, if any.
    fn near(pm: &PlaneMeasurement, x: f64, y: f64) -> Option<usize> {
        pm.stars.iter().position(|s| (s.seed.x - x).hypot(s.seed.y - y) <= 2.0)
    }

    /// An outcome without the ring pass's fields (its `c` reads the plane's voters, so it moves with the voter set).
    fn ringless(o: &SeedOutcome) -> SeedOutcome {
        SeedOutcome { fit: without_ring_fields(&o.fit), ..o.clone() }
    }

    /// Every measured number of a measurement as text (each float's shortest round trip), the level's fields apart.
    fn measured_text(pm: &PlaneMeasurement) -> [String; 4] {
        [
            format!("{:?}", pm.stars),
            format!("{:?}", pm.frame),
            format!("{:?}", (pm.noise, pm.sky, pm.seeds, pm.candidates, pm.visited, pm.whole, pm.gain.unwrap(), &pm.refused)),
            format!("{:?}", (pm.aperture_correction, pm.clip_floor, pm.clip_evidence, pm.lm_iters, pm.lm_evals)),
        ]
    }

    /// A calibrated plane whose clip flat division spread (no tie) takes its clip floor as its level: the clipped stars
    /// reach no voter, the frame's width is the unclipped stars' own (within 1 % of the same field measured without
    /// them), and every unclipped star's fit is the old rule's, bit for bit (its ring-pass fields apart). Under the
    /// tie rule alone the plane had no level and its clipped stars were fitted as stars.
    #[test]
    fn a_calibrated_plane_with_a_spread_clip_takes_its_clip_floor() {
        let stars = grid_stars(clip_amp, 4.0);
        let (cal, clipped) = calibrated_field(&stars, 0.08, 41);
        let working: Vec<f64> = cal.iter().map(|&v| f64::from(v) * FS).collect();
        let max = working.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        assert_eq!(working.iter().filter(|&&v| v == max).count(), 1, "nothing ties at the plane maximum");
        let spread: Vec<f64> = (0..W * H).filter(|&i| clipped[i]).map(|i| working[i]).collect();
        let lo = spread.iter().copied().fold(f64::INFINITY, f64::min);
        let hi = spread.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        assert!(lo < FS && hi > FS * 1.05, "the clip spreads across full scale: {lo} to {hi}");

        let new = measure_plane(&cal, W, H, &cal_opts(), None);
        let old = measure_plane_by(&cal, W, H, &cal_opts(), None, true, tie_rule);
        assert!(old.sat_level.is_infinite() && old.sat_evidence == 0);
        assert!(new.sat_level.is_finite() && new.sat_evidence >= 1, "level {} evidence {}", new.sat_level, new.sat_evidence);
        // the lowest floor is a clipped value less the clip's own scatter (Athenaeum #35, `sat::FLOOR_SCATTER`)
        let lo_floor = lo - sat::FLOOR_SCATTER * lo;
        assert!(new.sat_level >= lo_floor && new.sat_level <= hi, "the level {} is a clip ({lo_floor} to {hi})", new.sat_level);
        // the reported floor keeps its definition: here the plane's own range is the anchored one, the same floor
        assert_eq!(new.clip_floor.map(f64::to_bits), old.clip_floor.map(f64::to_bits));
        assert_eq!(new.clip_evidence, old.clip_evidence);
        assert_eq!(new.clip_evidence, new.sat_evidence);

        let raw_clipped = |s: &MoffatStar| clipped[s.y.round() as usize * W + s.x.round() as usize];
        let (mut n_clipped, mut old_clipped_voters, mut n_clean) = (0usize, 0usize, 0usize);
        for s in &stars {
            let i = near(&new, s.x, s.y).unwrap_or_else(|| panic!("no seed at {s:?}"));
            let j = near(&old, s.x, s.y).expect("the same detection");
            if raw_clipped(s) {
                n_clipped += 1;
                let o = &new.stars[i];
                assert!(!o.voter(), "a clipped star votes: {s:?} {o:?}");
                assert!(!o.candidate || o.fit.flags.saturated(), "a clipped star is a candidate and not flagged: {o:?}");
                old_clipped_voters += usize::from(old.stars[j].voter());
            } else {
                n_clean += 1;
                assert_eq!(outcome_bits(&ringless(&new.stars[i])), outcome_bits(&ringless(&old.stars[j])), "{s:?}");
            }
        }
        assert!(n_clipped >= 15 && n_clean >= 30, "{n_clipped} clipped, {n_clean} unclipped");
        // the old rule let some of them vote: this test fails on it
        assert!(old_clipped_voters >= 1, "under the tie rule no clipped star voted");
        eprintln!("clipped stars {n_clipped}: voters under the tie rule {old_clipped_voters}, now 0");

        // the frame's width is the unclipped stars' own: the same field without its clipped stars
        let clean_stars: Vec<MoffatStar> = stars.iter().filter(|s| !raw_clipped(s)).copied().collect();
        let (clean, none) = calibrated_field(&clean_stars, 0.08, 41);
        assert!(!none.contains(&true));
        let reference = measure_plane(&clean, W, H, &cal_opts(), None);
        assert!(reference.sat_level.is_infinite(), "a clip-free plane takes no level");
        let (f_new, f_ref) = (new.frame.fwhm_px.unwrap(), reference.frame.fwhm_px.unwrap());
        assert!((f_new / f_ref - 1.0).abs() < 0.01, "frame FWHM {f_new} vs the unclipped field's {f_ref}");
        assert_eq!(new.frame.voters, reference.frame.voters);
        eprintln!("frame FWHM {f_new} (unclipped field {f_ref}, tie rule {:?})", old.frame.fwhm_px);
    }

    /// The named limit of the clip evidence (Athenaeum #35, `sat` step 1): a clip-free calibrated plane of bright,
    /// oversampled stars (FWHM 12 px) whose peaks stand at 0.85 to 0.9 of full scale, their tops flat to the plateau
    /// test's tolerance on the full-scale plane, shows plateau evidence, so its range is its own (the plane maximum) and
    /// its brightest stars are certified and flagged, as the released verdict (always its own range) flagged them. A
    /// flat top is not told from a clip a flat put under 0.9 of full scale. The flagged stars are the brightest ones
    /// alone (peaks within 4 % of the plane maximum) and the frame stays measured on the others.
    #[test]
    fn a_clip_free_plane_of_flat_topped_stars_reads_as_clip_evidence() {
        let stars: Vec<MoffatStar> = (0..20)
            .map(|k| {
                let peak = (0.85 + 0.05 * k as f64 / 19.0) * FS;
                star(40.3 + 70.0 * (k % 5) as f64, 40.6 + 70.0 * (k / 5) as f64, peak - f64::from(SKY), 12.0)
            })
            .collect();
        let (cal, clipped) = calibrated_field(&stars, 0.08, 43);
        assert!(!clipped.contains(&true), "no raw pixel clipped");
        // the tops are flat to the plateau test's tolerance on the full-scale plane: 8 neighbours within 0.1 of the range
        let range = FS - f64::from(SKY);
        let flat_tops = stars
            .iter()
            .filter(|s| {
                let (cx, cy) = (s.x.round() as usize, s.y.round() as usize);
                let p0 = f64::from(cal[cy * W + cx]) * FS;
                (0..9).filter(|&k| k != 4).all(|k| {
                    let v = f64::from(cal[(cy + k / 3 - 1) * W + cx + k % 3 - 1]) * FS;
                    p0 - v <= 0.1 * range && v - f64::from(SKY) >= 0.7 * range
                })
            })
            .count();
        assert!(flat_tops >= 15, "{flat_tops} of 20 tops flat to the plateau test");
        let new = measure_plane(&cal, W, H, &cal_opts(), None);
        let max = cal.iter().map(|&v| f64::from(v) * FS).fold(f64::NEG_INFINITY, f64::max);
        let flagged: Vec<&SeedOutcome> = new.stars.iter().filter(|o| o.fit.flags.saturated()).collect();
        assert!(new.sat_evidence >= 1 && !flagged.is_empty(), "evidence {} flagged {}", new.sat_evidence, flagged.len());
        for o in &flagged {
            let (cx, cy) = (o.seed.x.round() as usize, o.seed.y.round() as usize);
            let p0 = f64::from(cal[cy * W + cx]) * FS;
            assert!(p0 >= 0.9 * max, "a star at {p0} of the plane maximum {max} is flagged");
        }
        eprintln!("flat-topped clip-free plane: {} of 20 flagged, {} voters", flagged.len(), new.frame.voters);
    }

    /// A raw plane is judged as a calibrated one (Athenaeum #35: both domains; ae3a8a1's raw plane took no floor without a
    /// tie): the spread-clip pixels of the calibrated test handed as raw ADU (no tie, the same flat-topped clipped cores)
    /// take a floor from their certified cores, and no raw-clipped star votes.
    #[test]
    fn a_raw_plane_with_no_tie_is_judged_by_its_own_cores() {
        let stars = grid_stars(clip_amp, 4.0);
        let (cal, clipped) = calibrated_field(&stars, 0.08, 41);
        let adu: Vec<f32> = cal.iter().map(|&v| (f64::from(v) * FS) as f32).collect();
        let new = measure_plane(&adu, W, H, &opts(), None);
        assert!(new.sat_level.is_finite() && new.sat_evidence >= 1, "level {} evidence {}", new.sat_level, new.sat_evidence);
        for s in stars.iter().filter(|s| clipped[s.y.round() as usize * W + s.x.round() as usize]) {
            let o = &new.stars[near(&new, s.x, s.y).expect("a seed")];
            assert!(!o.voter() && o.fit.flags.saturated(), "a raw-clipped star votes or is not flagged: {o:?}");
        }
    }

    /// A flagged star is in the list, flagged, and in no frame figure (Athenaeum #35): on a raw plane clipped at the ADC
    /// code every clipped star is an accepted fit flagged SATURATED, never a candidate and never a voter, and the frame's
    /// figures (FWHM, eccentricity, β, χ, the top axis, HFR, SNR, the flux and peak medians, `snr_weight`, `psf_signal`
    /// and `c`) are the same bits with those fits taken out of the list.
    #[test]
    fn a_flagged_star_is_in_the_list_and_in_no_frame_figure() {
        let stars = grid_stars(clip_amp, 4.0);
        let mut d = moffat_field(W, H, &stars, 4.0, SKY);
        add_noise(&mut d, NOISE, 47);
        for v in &mut d {
            *v = v.min(FS as f32);
        }
        let pm = measure_plane(&d, W, H, &opts(), None);
        let flagged: Vec<usize> = (0..pm.stars.len())
            .filter(|&i| pm.stars[i].fit.flags.saturated() && pm.stars[i].accepted() && !pm.stars[i].candidate)
            .collect();
        assert!(flagged.len() >= 10, "{} flagged fits in the list", flagged.len());
        assert!(flagged.iter().all(|&i| !pm.stars[i].voter() && pm.stars[i].fit.fwhm_x.is_finite()));
        // Athenaeum #37 (Codex r1 P2-4): a clipped star fitted apart is one every frame shares, so it carries BLOCK, which
        // a rest fit never does (a rest fit whose window meets a clipped pixel is SATURATED alone); it carries no weight
        assert!(flagged.iter().all(|&i| pm.stars[i].fitted && pm.stars[i].fit.flags.block() && pm.stars[i].fit.weight == 1.0));
        assert!(pm.stars.iter().all(|s| !s.fit.flags.block() || s.fitted), "BLOCK is on the fits that ran");
        assert!(pm.stars.iter().all(|s| !s.candidate || s.fit.flags.block() == (s.fitted && s.fit.weight == 1.0)));
        // limit 0 visits nothing and fits no clipped star apart: no BLOCK anywhere
        let none = measure_plane(&d, W, H, &MeasureOptions { max_stars: 0, ..opts() }, None);
        assert!(none.stars.iter().all(|s| !s.fit.flags.block() && !s.fitted));
        let stripped: Vec<SeedOutcome> = pm
            .stars
            .iter()
            .enumerate()
            .map(|(i, o)| if flagged.contains(&i) { SeedOutcome::unvisited(o.seed, false) } else { o.clone() })
            .collect();
        let shape = |st: &[SeedOutcome]| format!("{:?}", frame_of(st, &pm.seed_extended));
        assert_eq!(shape(&pm.stars), shape(&stripped), "FWHM, eccentricity, beta, chi, top axis");
        let filled = |st: &[SeedOutcome]| {
            rerun(&pm, &d, &raw(), pm.gain.unwrap(), st, |inp, ctx, st| {
                let mut f = frame_of(st, inp.extended);
                let out = figures::fill(&mut f, inp, ctx, st, pm.sky.median, None);
                (format!("{f:?}"), out.aperture.correction.map(f64::to_bits), out.aperture.stars)
            })
        };
        let (with, without) = (filled(&pm.stars), filled(&stripped));
        assert_eq!(with, without, "HFR, SNR, flux, peak, c");
        assert!(with.1.is_some(), "the plane measures its c");
    }

    /// The scene of 40 clipped and 30 unclipped stars (see the test below, which describes it): its plane in ADU, its size and its
    /// stars, the clipped ones first.
    fn clipped_scene() -> (Vec<f32>, usize, usize, Vec<MoffatStar>) {
        let stars: Vec<MoffatStar> = (0..70)
            .map(|i| MoffatStar {
                x: 20.0 + (i % 10) as f64 * 40.3,
                y: 20.0 + (i / 10) as f64 * 40.7,
                amp: if i < 40 { 2.0 } else { 0.25 },
                alpha_x: 5.0,
                alpha_y: 5.0,
                theta: 0.0,
            })
            .collect();
        let (w, h) = (420usize, 320usize);
        let mut d = moffat_field(w, h, &stars, 4.0, 0.05);
        for v in &mut d {
            *v = v.min(0.95);
        }
        add_noise(&mut d, 0.002, 6);
        (d.iter().map(|&v| (f64::from(v) * FS) as f32).collect(), w, h, stars)
    }

    /// Athenaeum issue #46: `beta_sample_skips_saturated_stars`. The deleted scene (70 point-sampled Moffat stars of beta 4, FWHM 4.35,
    /// the 40 brightest clipped at 0.95 of full scale, the 30 others at a peak of 0.25 on a sky of 0.05, noise 0.002, scaled to a
    /// 65535 ADC) read through `measure_plane`, which detects its own seeds, flags all 40 clipped stars SATURATED with no vote and
    /// reads the frame beta from the 30 unclipped voters, 3.86 (the deleted test held it within 0.2 of 4). The 0.14 under 4 is the scene's
    /// point sampling against the fit's pixel-integrated model: the same scene pixel-integrated (`integrated_field`) reads 4.000.
    #[test]
    fn the_deleted_tests_clipped_stars_do_not_vote_beside_the_frame_beta() {
        let (adu, w, h, stars) = clipped_scene();
        let pm = measure_plane(&adu, w, h, &opts(), None);
        assert_eq!(pm.seeds, 70, "the detection finds every star");
        for (i, s) in stars.iter().enumerate() {
            let o = &pm.stars[near(&pm, s.x, s.y).expect("a seed")];
            if i < 40 {
                assert!(o.fit.flags.saturated() && !o.voter(), "clipped star {i} is flagged and does not vote: {o:?}");
            } else {
                assert!(!o.fit.flags.saturated() && o.voter(), "unclipped star {i} votes unflagged: {o:?}");
            }
        }
        assert_eq!(pm.stars.iter().filter(|o| o.fit.flags.saturated()).count(), 40);
        assert_eq!(pm.frame.voters, 30);
        let beta = pm.frame.beta.expect("a frame beta");
        assert!((beta - 4.0).abs() < 0.2, "the frame beta is the unclipped 30's: {beta}");
        // the same scene as the pixels collect it: the model's own sampling reads beta 4
        let integrated: Vec<(f64, f64, f64)> = stars.iter().map(|s| (s.x, s.y, s.amp)).collect();
        let mut d = crate::test_support::integrated_field(w, h, &integrated, crate::test_support::IntegratedProfile::Moffat { fwhm: 4.35, beta: 4.0 }, 5, 0.05);
        for v in &mut d {
            *v = v.min(0.95);
        }
        add_noise(&mut d, 0.002, 6);
        let adu: Vec<f32> = d.iter().map(|&v| (f64::from(v) * FS) as f32).collect();
        let pm = measure_plane(&adu, w, h, &opts(), None);
        assert_eq!((pm.frame.voters, pm.stars.iter().filter(|o| o.fit.flags.saturated() && o.voter()).count()), (30, 0));
        let beta = pm.frame.beta.expect("a frame beta");
        assert!((beta - 4.0).abs() < 0.05, "the pixel-integrated scene's frame beta: {beta}");
    }

    /// Athenaeum issue #58: the frame's HFR and SNR are the medians over its voters alone. In the scene of 40 clipped and 30 unclipped
    /// stars every star is an accepted fit; the HFR is the median of the voters' stored half-flux radii, the SNR the median of the
    /// aperture SNRs the ring pass gives the voters, and neither is the median over all 70.
    #[test]
    fn the_frames_hfr_and_snr_are_medians_over_the_voters_alone() {
        let (adu, w, h, _) = clipped_scene();
        let pm = measure_plane(&adu, w, h, &opts(), None);
        let corrected = rerun_at(&pm, &adu, (w, h), &raw(), pm.gain.unwrap(), &pm.stars, |i, c, st| figures::corrected_voters(i, c, st, None));
        // (votes, half-flux radius, aperture SNR) of every accepted fit
        let fits: Vec<(bool, f64, f64)> = corrected
            .expect("the ring pass keeps every fit")
            .accepted
            .iter()
            .map(|(si, f)| (pm.stars[*si].voter(), pm.stars[*si].fit.hfr, f.snr))
            .collect();
        assert_eq!((fits.len(), fits.iter().filter(|f| f.0).count()), (70, 30));
        let median_of = |mut v: Vec<f64>| crate::star_measure::robust::median_f64(&mut v);
        let (hfr, snr) = (pm.frame.hfr_median.unwrap(), pm.frame.snr_median.unwrap());
        let medians = |of: fn(bool) -> bool| {
            let kept: Vec<_> = fits.iter().filter(|f| of(f.0)).collect();
            (median_of(kept.iter().map(|f| f.1).collect()), median_of(kept.iter().map(|f| f.2).collect()))
        };
        let (voted, all) = (medians(|votes| votes), medians(|_| true));
        assert_eq!((hfr.to_bits(), snr.to_bits()), (voted.0.to_bits(), voted.1.to_bits()), "{hfr}, {snr} against the voters' {voted:?}");
        assert!(hfr != all.0 && snr != all.1, "{hfr}, {snr} against every accepted fit's {all:?}");
    }

    /// The near-clip scene of the deleted `the_sample_skips_near_clip_stars` (see the test that reads it): its plane in ADU, its size
    /// and its stars, the 64 clipped ones first (the list sorted by amplitude, descending).
    fn near_clip_scene() -> (Vec<f32>, usize, usize, Vec<(f64, f64, f64)>) {
        use crate::test_support::{integrated_field, IntegratedProfile};
        let (cols, rows, spacing) = (22usize, 12usize, 24.0f64);
        let (w, h) = ((spacing * cols as f64) as usize, (spacing * rows as f64) as usize);
        let mut stars: Vec<(f64, f64, f64)> = (0..264)
            .map(|i| {
                let (fx, fy) = ((i as f64 * 0.618_034) % 1.0, (i as f64 * 0.414_214) % 1.0);
                let (fx, fy) = if i < 64 { (0.25 * fx, 0.25 * fy) } else { (fx, fy) };
                let amp = if i < 64 { 1.6 } else { 0.3 + 0.05 * (i % 5) as f64 };
                (12.0 + (i % cols) as f64 * spacing + fx, 12.0 + (i / cols) as f64 * spacing + fy, amp)
            })
            .collect();
        stars.sort_by(|a, b| b.2.total_cmp(&a.2));
        let mut d = integrated_field(w, h, &stars, IntegratedProfile::Moffat { fwhm: 1.8, beta: 2.5 }, 15, 0.05);
        // the noise first, then the clip, as a sensor does: the clipped pixels are exactly equal
        add_noise(&mut d, 0.0005, 11);
        for v in &mut d {
            *v = v.min(1.0);
        }
        let adu: Vec<f32> = d.iter().map(|&v| (f64::from(v) * FS) as f32).collect();
        (adu, w, h, stars)
    }

    /// Athenaeum issue #46: `the_sample_skips_near_clip_stars`. The deleted scene (264 pixel-integrated Moffat stars of FWHM 1.8 and
    /// beta 2.5 on a 528 x 288 plane, 24 px apart; the 64 brightest, at 1.6 times the clip, undersampled and clipped on about one pixel
    /// inside a quarter-pixel cell ahead of the 200 clean ones at 0.3 to 0.5 of it, a sky of 0.05 and noise 0.0005 added before the clip so
    /// that the clipped pixels tie, scaled to a 65535 ADC) read through `measure_plane`, which detects its own seeds: all 64 clipped
    /// stars are flagged SATURATED and none votes, the 200 clean stars vote, and the frame beta is the clean stars' 2.4915, 0.34 % under
    /// the truth (the deleted test held it within 2 %). The scene is pixel-integrated as the deleted one was: the same scene point-sampled
    /// (`moffat_field`) reads beta 2.135, 14.6 % under, the fit's model being the pixel-integrated one, so that arm is not pinned.
    #[test]
    fn the_deleted_tests_near_clip_stars_do_not_vote_beside_the_frame_beta() {
        let (adu, w, h, stars) = near_clip_scene();
        let pm = measure_plane(&adu, w, h, &opts(), None);
        assert_eq!(pm.seeds, 264, "the detection finds every star");
        for (i, &(x, y, _)) in stars.iter().enumerate() {
            let o = &pm.stars[near(&pm, x, y).expect("a seed")];
            if i < 64 {
                assert!(o.fit.flags.saturated() && !o.voter(), "clipped star {i} is flagged and does not vote: {o:?}");
            } else {
                assert!(!o.fit.flags.saturated() && o.voter(), "clean star {i} votes unflagged: {o:?}");
            }
        }
        assert_eq!(pm.stars.iter().filter(|o| o.fit.flags.saturated()).count(), 64);
        assert_eq!(pm.frame.voters, 200);
        let beta = pm.frame.beta.expect("a frame beta");
        assert!((beta / 2.5 - 1.0).abs() < 0.02, "the frame beta is the clean stars': {beta}");
    }

    /// Athenaeum issue #46: `one_full_scale_plateau_core_without_a_tie_screens_exactly_as_before`. The deleted scene's rule, an untied
    /// plateau core is the clip evidence that gives a plane with no tie its own range (`sat` step 1), decides here on the production
    /// path: a raw plane clipped at 0.8 of full scale (between the plateau test's 0.7 of the full-scale range and the 0.9 band of it),
    /// the noise added after the clip so that no two pixels tie at the maximum. Its 14 plateau cores certify the plane's own range, and
    /// they and the 14 stars clipped on two to four pixels are flagged SATURATED and do not vote, while the 28 unclipped stars vote
    /// unflagged. With no such evidence the plane takes the full scale's range and its band sits above the clip (the same plane clipped at 0.6
    /// reads no evidence and no level, and its stars clipped on two to four pixels vote).
    #[test]
    fn an_untied_plateau_core_gives_a_raw_plane_under_nine_tenths_of_full_scale_its_own_range() {
        const CLIP: f64 = 0.8 * FS;
        let top = CLIP - f64::from(SKY);
        // k % 4: 0 a plateau core, 2 a clip on two to four pixels, 1 and 3 unclipped (peaks 2 600 to 35 000 ADU)
        let amp_of = |k: usize| match k % 4 {
            0 => 100_000.0 + 20_000.0 * (k % 5) as f64,
            2 => top * (1.1 + 0.05 * (k % 6) as f64),
            _ => 2_000.0 + 600.0 * k as f64,
        };
        let stars = grid_stars(amp_of, 4.0);
        // the clip first, the noise after it: the clipped cores are flat to the noise and no two pixels tie
        let clipped_at = |clip: f64| {
            let mut d = moffat_field(W, H, &stars, 4.0, SKY);
            for v in &mut d {
                *v = v.min(clip as f32);
            }
            add_noise(&mut d, NOISE, 51);
            d
        };
        let d = clipped_at(CLIP);
        let max = d.iter().copied().fold(f32::MIN, f32::max);
        assert_eq!(d.iter().filter(|&&v| v == max).count(), 1, "no tie at the maximum {max}");
        assert!(f64::from(max) < 0.9 * FS && f64::from(max) > 0.7 * FS, "{max}");
        let pm = measure_plane(&d, W, H, &opts(), None);
        assert_eq!(pm.sat_evidence, 14, "one piece of evidence per plateau core, none from a tie");
        assert!(pm.sat_level.is_finite() && pm.sat_level < f64::from(max), "level {}", pm.sat_level);
        for (k, s) in stars.iter().enumerate() {
            let o = &pm.stars[near(&pm, s.x, s.y).expect("a seed")];
            if k % 2 == 0 {
                assert!(o.fit.flags.saturated() && !o.voter(), "clipped star {k} is flagged and does not vote: {o:?}");
            } else {
                assert!(!o.fit.flags.saturated() && o.voter(), "unclipped star {k} votes unflagged: {o:?}");
            }
        }
        assert_eq!(pm.frame.voters, 28);
        // the same plane clipped under the plateau test's 0.7 shows no evidence: the rule's window is real
        let low = clipped_at(0.6 * FS);
        let max = low.iter().copied().fold(f32::MIN, f32::max);
        assert_eq!(low.iter().filter(|&&v| v == max).count(), 1, "no tie at the maximum {max}");
        assert_eq!(measure_plane(&low, W, H, &opts(), None).sat_evidence, 0);
    }

    /// Athenaeum issue #46: `one_full_scale_plateau_core_without_a_tie_screens_exactly_as_before`, the one-core arm of the test above. The
    /// deleted scene supplied exactly ONE plateau core on a plane with no tie and held that it suffices as clip evidence. Here the same
    /// plane as above (a raw plane clipped at 0.8 of full scale, the noise after the clip so that no two pixels tie) holds exactly one
    /// plateau core, star 0, with the 14 stars clipped on two to four pixels and the unclipped ones: the plane reads one piece of
    /// evidence and a level under its maximum, the 15 clipped stars (the core and the 14 on two to four pixels) are flagged SATURATED
    /// and do not vote, and the 41 unclipped stars vote. The same plane with that star left unclipped (its peak 20 000 ADU) reads no
    /// evidence and no level, and its 14 stars clipped on two to four pixels vote: the one core is what gave the plane its range.
    #[test]
    fn one_untied_plateau_core_alone_gives_a_raw_plane_under_nine_tenths_of_full_scale_its_own_range() {
        const CLIP: f64 = 0.8 * FS;
        let top = CLIP - f64::from(SKY);
        // k = 0 the one plateau core (or, unclipped, a star of 20 000 ADU); k % 4 == 2 a clip on two to four pixels; the rest
        // unclipped (peaks 2 600 to 35 000 ADU)
        let plane_with = |core: bool| {
            let amp_of = |k: usize| match k {
                0 if core => 100_000.0,
                0 => 20_000.0,
                _ if k % 4 == 2 => top * (1.1 + 0.05 * (k % 6) as f64),
                _ => 2_000.0 + 600.0 * k as f64,
            };
            let stars = grid_stars(amp_of, 4.0);
            let mut d = moffat_field(W, H, &stars, 4.0, SKY);
            for v in &mut d {
                *v = v.min(CLIP as f32);
            }
            add_noise(&mut d, NOISE, 51);
            (stars, d)
        };
        let (stars, d) = plane_with(true);
        let max = d.iter().copied().fold(f32::MIN, f32::max);
        assert_eq!(d.iter().filter(|&&v| v == max).count(), 1, "no tie at the maximum {max}");
        assert!(f64::from(max) < 0.9 * FS && f64::from(max) > 0.7 * FS, "{max}");
        let with = measure_plane(&d, W, H, &opts(), None);
        assert_eq!(with.sat_evidence, 1, "one core, no tie");
        assert!(with.sat_level.is_finite() && with.sat_level < f64::from(max), "level {}", with.sat_level);
        let mut flagged = 0usize;
        for (k, s) in stars.iter().enumerate() {
            let o = &with.stars[near(&with, s.x, s.y).expect("a seed")];
            if k == 0 || k % 4 == 2 {
                flagged += 1;
                assert!(o.fit.flags.saturated() && !o.voter(), "clipped star {k} is flagged and does not vote: {o:?}");
            } else {
                assert!(!o.fit.flags.saturated() && o.voter(), "unclipped star {k} votes unflagged: {o:?}");
            }
        }
        assert_eq!(flagged, 15);
        assert_eq!(with.frame.voters, 41);
        // the core left unclipped: no evidence, no level, the range is the full scale's and the two-to-four-pixel clips vote
        let (stars, d) = plane_with(false);
        let without = measure_plane(&d, W, H, &opts(), None);
        assert_eq!(without.sat_evidence, 0);
        assert!(without.sat_level.is_infinite(), "level {}", without.sat_level);
        let voting = (0..stars.len())
            .filter(|&k| k % 4 == 2)
            .filter(|&k| without.stars[near(&without, stars[k].x, stars[k].y).expect("a seed")].voter())
            .count();
        assert_eq!(voting, 14, "the stars clipped on two to four pixels vote without the core's evidence");
        assert!(without.frame.voters > with.frame.voters, "{} voters with the core, {} without", with.frame.voters, without.frame.voters);
    }

    /// A tie keeps the tie rule: a raw plane clipped at the ADC code, and a calibrated plane truncated at full scale (a
    /// writer clipping its output re-ties the spread clip), each take the plane maximum, and the raw one's measurement
    /// is the old rule's, bit for bit. The truncated plane's tie lies in its corner cores (where the flat is low), so it
    /// is an exact clip and the plane's one level (`sat` step 3, the exact clip's limit).
    #[test]
    fn a_tie_keeps_the_tie_level() {
        let stars = grid_stars(clip_amp, 4.0);
        let mut d = moffat_field(W, H, &stars, 4.0, SKY);
        add_noise(&mut d, NOISE, 45);
        for v in &mut d {
            *v = v.min(FS as f32);
        }
        let new = measure_plane(&d, W, H, &opts(), None);
        let old = measure_plane_by(&d, W, H, &opts(), None, true, tie_rule);
        assert_eq!(new.sat_level, FS);
        assert!(new.sat_evidence >= 1);
        // the voters and the frame figures are the tie rule's, bit for bit; the clipped stars are in the list, flagged
        assert_eq!(format!("{:?}", new.frame), format!("{:?}", old.frame));
        assert_eq!(new.aperture_correction.map(f64::to_bits), old.aperture_correction.map(f64::to_bits));
        let voters = |pm: &PlaneMeasurement| pm.voters().map(|o| outcome_bits(&ringless(o))).collect::<Vec<_>>();
        assert_eq!(voters(&new), voters(&old));
        let clipped: Vec<&SeedOutcome> = new.stars.iter().filter(|o| o.fit.flags.saturated()).collect();
        assert!(clipped.iter().filter(|o| o.accepted()).count() >= 10, "the clipped stars are fitted and listed");
        assert!(clipped.iter().all(|o| !o.voter() && !o.candidate));
        // a calibrated plane truncated at full scale ties there, in its corner cores: the tie is the clip everywhere, and
        // every clipped star is flagged
        let (cal, clipped) = calibrated_field(&stars, 0.08, 41);
        let truncated: Vec<f32> = cal.iter().map(|&v| v.min(1.0)).collect();
        let pm = measure_plane(&truncated, W, H, &cal_opts(), None);
        assert!(pm.sat_level == FS && pm.sat_evidence >= 2, "level {} evidence {}", pm.sat_level, pm.sat_evidence);
        for s in stars.iter().filter(|s| clipped[s.y.round() as usize * W + s.x.round() as usize]) {
            let o = &pm.stars[near(&pm, s.x, s.y).expect("a seed")];
            assert!(!o.voter() && o.fit.flags.saturated(), "{o:?}");
        }
    }

    /// Limit 0 visits nothing (Athenaeum #35 A5, Codex r3 P2): `a_tie_keeps_the_tie_level`'s clipped field measured at
    /// limit 0 leaves every seed `Unfitted`, the flagged ones too: dbc88a8 fitted the flagged seeds apart at any limit.
    /// A flagged seed still carries SATURATED (the verdict's evidence, no fit), never a candidate.
    #[test]
    fn limit_0_leaves_every_seed_unfitted() {
        let stars = grid_stars(clip_amp, 4.0);
        let mut d = moffat_field(W, H, &stars, 4.0, SKY);
        add_noise(&mut d, NOISE, 45);
        for v in &mut d {
            *v = v.min(FS as f32);
        }
        let pm = measure_plane(&d, W, H, &MeasureOptions { max_stars: 0, ..opts() }, None);
        let bad: Vec<_> = pm
            .stars
            .iter()
            .filter(|o| o.reason != Some(RefusalReason::Unfitted) || o.fitted || o.visited || o.lm_iters != 0)
            .map(|o| (o.seed.x, o.seed.y, o.reason, o.fit.flags))
            .collect();
        assert!(bad.is_empty(), "{} of {} seeds not Unfitted at limit 0: {:?}", bad.len(), pm.stars.len(), &bad[..bad.len().min(5)]);
        assert_eq!((pm.visited, pm.frame.voters), (0, 0));
        let flagged: Vec<&SeedOutcome> = pm.stars.iter().filter(|o| o.fit.flags.saturated()).collect();
        assert!(flagged.len() >= 10, "the clipped seeds carry SATURATED: {}", flagged.len());
        assert!(flagged.iter().all(|o| !o.candidate && o.fit.weight == 0.0));
    }

    /// An exact clip (Athenaeum #35 A2): on a raw plane clipped at the ADC code, whose clipped cores reach the tie, a core
    /// certified under the tie (a flat top at 64 000 ADU, a full well under the ADC code) is no lower clip. Every seed's
    /// clip and floor are the tie, so the plane's lowest floor (the gain cells') and the gain are the tie rule's, and an
    /// unclipped star peaking at 63 900 ADU, 20 px from the flat top, votes; the flat top is flagged by its plateau.
    /// 7a5d801 took `L = min(tie, the nearest cores' pixel0)`: the flat top's 64 000 put that star's floor at 63 685 and
    /// flagged it, and the lowest floor moved the gain cells.
    #[test]
    fn a_tie_plane_whose_cores_reach_the_tie_takes_the_tie_everywhere() {
        let mut stars = grid_stars(clip_amp, 4.0);
        let (top, peak) = ((170.0, 150.0), (170.0, 130.0));
        stars.push(star(top.0, top.1, 150_000.0, 4.0));
        stars.push(star(peak.0, peak.1, 62_900.0, 3.0));
        let mut d = moffat_field(W, H, &stars, 4.0, SKY);
        add_noise(&mut d, NOISE, 49);
        for (i, v) in d.iter_mut().enumerate() {
            let (x, y) = ((i % W) as f64, (i / W) as f64);
            let clip = if (x - top.0).hypot(y - top.1) <= 6.0 { 64_000.0 } else { FS as f32 };
            *v = v.min(clip).round();
        }
        assert!(d.iter().filter(|&&v| f64::from(v) == FS).count() >= 2, "the premise: the plane ties");
        let (px, py) = (peak.0 as usize, peak.1 as usize);
        let m3 = (py - 1..=py + 1).flat_map(|y| (px - 1..=px + 1).map(move |x| (x, y))).map(|(x, y)| d[y * W + x]).fold(f32::MIN, f32::max);
        assert!(m3 > 63_700.0 && m3 < 64_000.0, "the premise: the star peaks between the old floor and the flat top: {m3}");
        let o = MeasureOptions { domain: Domain::RawAdu { clip: FS, full_scale: FS, gain_e_per_adu: None }, ..opts() };
        let new = measure_plane(&d, W, H, &o, None);
        let old = measure_plane_by(&d, W, H, &o, None, true, tie_rule);
        let off: Vec<(f64, f64)> =
            new.stars.iter().filter(|s| s.sat_clip != FS || s.sat_floor != FS).map(|s| (s.sat_clip, s.sat_floor)).collect();
        assert!(off.is_empty(), "{} seeds off the tie, e.g. {:?}", off.len(), off.first());
        assert_eq!(new.sat_level, FS);
        assert_eq!((new.gain.map(f64::to_bits), new.gain_source), (old.gain.map(f64::to_bits), old.gain_source), "the gain cells' level");
        let s = &new.stars[near(&new, peak.0, peak.1).expect("a seed at the unclipped star")];
        assert!(s.voter(), "the unclipped star under the flat top's level votes: {:?} {:?}", s.reason, s.fit.flags);
        let t = &new.stars[near(&new, top.0, top.1).expect("a seed at the flat top")];
        assert!(t.fit.flags.saturated() && !t.voter(), "the flat top is flagged: {:?} {:?}", t.reason, t.fit.flags);
    }

    /// Clause 1 reads the star's own clip (Athenaeum #35 A2): on a raw plane clipped at the ADC code, an unclipped star
    /// (peak 45 000 ADU, FWHM 4) 10 px from a clipped core (amplitude 300 000) is not flagged: its censored fit's
    /// amplitude passes the range because the pixels it left out are the neighbour's core, not its own. It votes, and its
    /// outcome is the tie rule's, bit for bit. 7a5d801 counted any censored fit and flagged it.
    #[test]
    fn clause_1_reads_the_stars_own_clip_not_a_neighbours() {
        let mut stars = Vec::new();
        let mut unclipped = Vec::new();
        for k in 0..6 {
            let (ax, ay) = (30.3 + 55.0 * k as f64, 80.6);
            stars.push(star(ax, ay, 300_000.0, 4.0));
            stars.push(star(ax + 10.0, ay + 0.4, 45_000.0, 4.0));
            unclipped.push((ax + 10.0, ay + 0.4));
        }
        for k in 0..24 {
            stars.push(star(30.0 + 40.0 * (k % 8) as f64, 190.0 + 35.0 * (k / 8) as f64, 3000.0 + 500.0 * k as f64, 4.0));
        }
        let mut d = moffat_field(W, H, &stars, 4.0, SKY);
        add_noise(&mut d, NOISE, 77);
        for v in &mut d {
            *v = v.min(FS as f32).round();
        }
        let new = measure_plane(&d, W, H, &opts(), None);
        let old = measure_plane_by(&d, W, H, &opts(), None, true, tie_rule);
        let mut voted = 0usize;
        for &(x, y) in &unclipped {
            let (cx, cy) = (x.round() as usize, y.round() as usize);
            assert!((cy - 1..=cy + 1).all(|yy| (cx - 1..=cx + 1).all(|xx| f64::from(d[yy * W + xx]) < 0.75 * FS)), "the premise");
            let Some(i) = near(&new, x, y) else { continue };
            let o = &new.stars[i];
            assert!(!o.fit.flags.saturated() || o.candidate, "an unclipped star beside a clipped core is flagged: {o:?}");
            let j = near(&old, x, y).expect("the same detection");
            assert_eq!(outcome_bits(&ringless(o)), outcome_bits(&ringless(&old.stars[j])), "({x}, {y})");
            voted += usize::from(o.voter());
        }
        assert!(voted >= 1, "the premise: an unclipped star beside a clipped core votes under the tie rule");
    }

    /// No frame figure and no verdict signal reads a flagged star (Athenaeum #35 A2): on a raw plane clipped at the ADC
    /// code whose flags are the tie rule's exclusions (every seed with a tied pixel in its 3 × 3), every frame figure and
    /// signal, the ring census, the gain, `c` and the voters are the tie rule's bits. The plane holds clipped donuts (an
    /// obstructed pupil out of focus, its rim clipped, its hole not), seeded on the rim: the census reads a flagged star
    /// at its own floor, as it read the stars the tie rule left `Unfitted`, so they stay rings; 7a5d801 made a flagged
    /// star never testable and lost them. The plane is measured with the tie exclusions flagged (`measure_plane_by`),
    /// so every seed with a tied pixel is flagged whether or not its verdict region could be made, and as measured.
    #[test]
    fn a_tie_planes_figures_are_the_tie_rules_when_its_flags_are_the_tie_rules() {
        let logistic = |t: f64| 1.0 / (1.0 + (-t).exp());
        let donuts: Vec<(f64, f64)> = (0..10).map(|k| (35.3 + 70.0 * (k % 5) as f64, 40.6 + 70.0 * (k / 5) as f64)).collect();
        let stars: Vec<MoffatStar> =
            (0..30).map(|k| star(25.4 + 45.0 * (k % 8) as f64, 190.2 + 30.0 * (k / 8) as f64, 2_000.0 + 600.0 * k as f64, 4.0)).collect();
        let mut d = moffat_field(W, H, &stars, 4.0, SKY);
        for (i, v) in d.iter_mut().enumerate() {
            let (x, y) = ((i % W) as f64, (i / W) as f64);
            for &(cx, cy) in &donuts {
                let r = (x - cx).hypot(y - cy);
                if r < 20.0 {
                    *v += (200_000.0 * logistic((r - 6.0) / 0.5) * logistic((11.0 - r) / 0.5)) as f32;
                }
            }
        }
        add_noise(&mut d, NOISE, 51);
        for v in &mut d {
            *v = v.min(FS as f32).round();
        }
        let tied3 = |s: &Seed| {
            let (cx, cy) = ((s.x + 0.5).floor() as usize, (s.y + 0.5).floor() as usize);
            (cy - 1..=cy + 1).any(|y| (cx - 1..=cx + 1).any(|x| f64::from(d[y * W + x]) >= FS))
        };
        let o = MeasureOptions { ring_census: true, ..opts() };
        let old = measure_plane_by(&d, W, H, &o, None, true, tie_rule);
        let seeds = seeds_of(&old);
        let excluded: Vec<bool> = seeds.iter().map(tied3).collect();
        let flag_exclusions = |sat: &SaturationPlane, level: StarSat| {
            let mut s = StarSat::tie_only(sat, level.seeds.len());
            for (k, e) in s.seeds.iter_mut().enumerate() {
                if excluded[k] {
                    e.verdict = Verdict::Flagged { level: e.floor };
                }
            }
            s
        };
        let forced = measure_plane_by(&d, W, H, &o, None, true, flag_exclusions);
        let new = measure_plane(&d, W, H, &o, None);
        // the premise: the tie rule reads the donuts as rings, and their brightest seeds are on the clipped rim
        assert!(old.rings.is_some_and(|r| r >= 5), "rings {:?} of {:?}", old.rings, old.ring_tested);
        let rim = (0..seeds.len()).filter(|&k| excluded[k] && donuts.iter().any(|&(x, y)| (seeds[k].x - x).hypot(seeds[k].y - y) < 16.0)).count();
        assert!(rim >= 5, "the premise: rim seeds with a tied pixel ({rim})");
        assert!(forced.stars.iter().filter(|s| s.fit.flags.saturated() && !s.candidate && !s.visited).count() == excluded.iter().filter(|&&e| e).count());
        // as measured, every flag is a tie exclusion
        for s in new.stars.iter().filter(|s| s.fit.flags.saturated() && !s.candidate && !s.visited) {
            assert!(tied3(&s.seed), "a flag the tie rule did not make: {s:?}");
        }
        let voters = |pm: &PlaneMeasurement| pm.voters().map(|o| outcome_bits(&ringless(o))).collect::<Vec<_>>();
        for (pm, what) in [(&forced, "the tie exclusions flagged"), (&new, "as measured")] {
            assert_eq!(format!("{:?}", pm.frame), format!("{:?}", old.frame), "{what}: the frame figures and signals");
            assert_eq!((pm.rings, pm.ring_tested), (old.rings, old.ring_tested), "{what}: the ring census");
            assert_eq!((pm.gain.map(f64::to_bits), pm.gain_source), (old.gain.map(f64::to_bits), old.gain_source), "{what}: the gain");
            assert_eq!(pm.aperture_correction.map(f64::to_bits), old.aperture_correction.map(f64::to_bits), "{what}: c");
            assert_eq!(voters(pm), voters(&old), "{what}: the voters");
        }
        eprintln!("donuts: rings {:?} of {:?}, {rim} rim seeds with a tied pixel", old.rings, old.ring_tested);
    }

    // The noise by position (Athenaeum issue #42).

    const VW: usize = 640;
    const VH: usize = 512;
    /// The scene's sky at the centre, in raw ADU at gain 1 e- per ADU (sky-limited: a pixel's raw variance is its level).
    const VSKY: f64 = 1000.0;
    /// The flat: 1 at the centre, `1 - 0.45 = 0.55` at the corners, by the squared radius.
    fn vflat(x: f64, y: f64) -> f64 {
        let (dx, dy) = (x - VW as f64 / 2.0, y - VH as f64 / 2.0);
        1.0 - 0.45 * (dx * dx + dy * dy) / ((VW * VW + VH * VH) as f64 / 4.0)
    }
    /// The radius over the corner's, 0 at the centre and 1 at the corners.
    fn vrho(x: f64, y: f64) -> f64 {
        let (dx, dy) = (x - VW as f64 / 2.0, y - VH as f64 / 2.0);
        ((dx * dx + dy * dy) / ((VW * VW + VH * VH) as f64 / 4.0)).sqrt()
    }

    /// A vignetted sky-limited scene and its calibration. 16 x 12 stars on a 40 px grid; their amplitudes, `a`, run over a
    /// ladder of twelve levels from 120 to 1400 ADU (the vote's SNR threshold, 20, falls in the middle of it), by
    /// `(ix + 5 iy) % 12`, so every zone holds the same mix. A star is matched in what the calibrated plane's noise gives
    /// it: its calibrated amplitude is `a / sqrt(flat)`, the sky-limited noise's `1 / sqrt(flat)` rise, so every star has the
    /// SNR its ladder level says wherever it stands. The raw plane is the scene times the flat plus Gaussian noise of
    /// variance equal to the raw level; the calibrated plane is the raw one divided by the flat. Returns the raw plane in
    /// ADU, the calibrated one in `[0, 1]` units, and the stars' positions.
    fn vignetted_scene(seed: u64) -> (Vec<f32>, Vec<f32>, Vec<(f64, f64, f64)>) {
        let mut pos = Vec::new();
        let stars: Vec<MoffatStar> = (0..16 * 12)
            .map(|k| {
                let (ix, iy) = (k % 16, k / 16);
                let (x, y) = (20.3 + 40.0 * ix as f64, 20.6 + 40.0 * iy as f64);
                let a = 120.0 * (1400.0f64 / 120.0).powf(((ix + 5 * iy) % 12) as f64 / 11.0);
                pos.push((x, y, a));
                star(x, y, a / vflat(x, y).sqrt(), 4.0)
            })
            .collect();
        let clean = moffat_field(VW, VH, &stars, 4.0, VSKY as f32);
        let mut unit = vec![0.0f32; VW * VH];
        add_noise(&mut unit, 1.0, seed);
        let raw: Vec<f32> = (0..VW * VH)
            .map(|i| {
                let f = vflat((i % VW) as f64, (i / VW) as f64);
                let level = f64::from(clean[i]) * f;
                // sky-limited: the noise is the sky's shot noise, VSKY * flat in variance
                (level + (VSKY * f).sqrt() * f64::from(unit[i])) as f32
            })
            .collect();
        let cal: Vec<f32> = (0..VW * VH)
            .map(|i| (f64::from(raw[i]) / vflat((i % VW) as f64, (i / VW) as f64) / FS) as f32)
            .collect();
        (raw, cal, pos)
    }

    /// The median vote SNR per unit of the star's ladder amplitude (the ladder's levels are the stars' true SNRs up to one
    /// constant, so a zone's mix of levels does not enter), the voter share of the detected stars within 2 px of the scene's stars in a zone.
    fn zone_figures(pm: &PlaneMeasurement, pos: &[(f64, f64, f64)], zone: impl Fn(f64) -> bool) -> (f64, f64, usize) {
        let mut snrs = Vec::new();
        let (mut n, mut voters) = (0usize, 0usize);
        for &(x, y, a) in pos.iter().filter(|&&(x, y, _)| zone(vrho(x, y))) {
            let Some(k) = near(pm, x, y) else { continue };
            n += 1;
            let o = &pm.stars[k];
            if o.voter() {
                voters += 1;
            }
            if o.accepted() && o.fit.snr.is_finite() {
                snrs.push(o.fit.snr / a);
            }
        }
        snrs.sort_by(f64::total_cmp);
        let med = if snrs.is_empty() { f64::NAN } else { snrs[snrs.len() / 2] };
        (med, voters as f64 / n.max(1) as f64, n)
    }

    /// On a flat-divided sky-limited plane the noise follows 1 / sqrt(flat): a corner's is 1.35 times the centre's. The
    /// stars here are matched to it (the same SNR everywhere by construction), so the vote must read the same median SNR
    /// and the same voter share in the corner as in the centre; with the plane's one noise the corner's stars read their
    /// own noise 26 % low, their SNR too high and their voters too many.
    #[test]
    fn a_flat_divided_plane_votes_alike_at_the_centre_and_in_the_corners() {
        let (_, cal, pos) = vignetted_scene(71);
        // a gain of 1000 e- per ADU: the stars' own shot noise is nothing next to the sky's, which the scene's noise is
        let o = MeasureOptions { domain: Domain::Calibrated { gain_e_per_unit: Some(1000.0 * FS), ceiling: None }, ..MeasureOptions::with_limit(9000) };
        let pm = measure_plane(&cal, VW, VH, &o, None);
        let centre = zone_figures(&pm, &pos, |r| r < 0.4);
        let corner = zone_figures(&pm, &pos, |r| r > 0.7);
        assert!(centre.2 >= 15 && corner.2 >= 15, "stars in the zones: {} and {}", centre.2, corner.2);
        assert!((corner.0 / centre.0 - 1.0).abs() < 0.10, "median SNR corner {} centre {}", corner.0, centre.0);
        assert!((corner.1 - centre.1).abs() < 0.15, "voter share corner {} centre {}", corner.1, centre.1);
        assert!(pm.position_noise.is_some(), "a calibrated plane reads its noise by position");
    }

    /// The same scene measured as a raw plane reads the plane's one noise and the shape never enters ([`domain::noise_by_position`]
    /// is false for a raw plane): no position noise is built, and the figures stay the plane's own (the raw fixture's digests of
    /// `tests/one_path_fixtures.rs` are the bit-for-bit proof against the code before issue #42).
    #[test]
    fn a_raw_plane_reads_one_noise() {
        let (raw, _, _) = vignetted_scene(71);
        let pm = measure_plane(&raw, VW, VH, &opts(), None);
        assert!(pm.position_noise.is_none());
        assert!(pm.frame.measured());
    }

    /// The calibrated options the given-positions tests share (the gain is the vignetted scene's).
    fn calibrated_given(mask: Option<Vec<bool>>, footprint: Option<&[bool]>) -> super::super::FitStarsOptions<'_> {
        super::super::FitStarsOptions {
            domain: Domain::Calibrated { gain_e_per_unit: Some(1000.0 * FS), ceiling: None },
            mask,
            footprint,
            ..Default::default()
        }
    }

    /// A given-positions call whose mask is a green-site checkerboard (a calibrated mosaic fitted on its green sites)
    /// reads the noise by position as the mosaic's own measurement does: the shape on the green phase plane. With the
    /// native plane's shape no cell has a sample (every 5 x 5 neighbourhood holds an absent pixel) and every star read
    /// the plane's one noise. The mosaic is 1280 x 1024 so that its phase plane (a quarter of the pixels) has a grid of
    /// 5 x 4 cells of 256 native px.
    #[test]
    fn a_green_site_mask_reads_the_noise_on_the_green_phase() {
        use crate::processing::cfa::{green_mask, green_phase};
        let (mw, mh) = (1280usize, 1024usize);
        let rc2 = ((mw * mw + mh * mh) as f64) / 4.0;
        let flat = |x: f64, y: f64| 1.0 - 0.45 * ((x - mw as f64 / 2.0).powi(2) + (y - mh as f64 / 2.0).powi(2)) / rc2;
        // a sky-limited calibrated plane: a level of 0.1 and a noise of 0.003 / sqrt(flat)
        let mut unit = vec![0.0f32; mw * mh];
        add_noise(&mut unit, 1.0, 72);
        let cal: Vec<f32> = (0..mw * mh)
            .map(|i| (0.1 + 0.003 * f64::from(unit[i]) / flat((i % mw) as f64, (i / mw) as f64).sqrt()) as f32)
            .collect();
        for (pattern, parity) in [(BayerPattern::Rggb, 1usize), (BayerPattern::Grbg, 0)] {
            let mask = green_mask(mw, mh, pattern);
            assert_eq!(checkerboard_parity(&mask, mw, mh), Some(parity));
            let opts = calibrated_given(Some(mask.clone()), None);
            let working = domain::to_working_units(&cal, &opts.domain);
            let stats = given_stats(&cal, &working, mw, mh, Some(&mask), &opts, None);
            let pn = stats.position_noise.as_ref().expect("a shape on the green phase");
            // the same shape as the mosaic measurement builds on its phase plane
            let (phase, pw, ph) = green_phase(&working, mw, mh, pattern);
            let direct = domain::PositionNoise::build(&phase, None, pw, ph, None, 2.0, super::super::green::SUPERPIXEL_CENTRE_OFFSET)
                .expect("the phase's own shape");
            for (x, y) in [(100.3, 80.6), (640.0, 512.0), (1140.7, 940.2), (60.0, 950.0)] {
                assert_eq!(pn.factor_at(x, y).to_bits(), direct.factor_at(x, y).to_bits(), "({x}, {y})");
            }
            // and it follows the sky-limited rise: a corner's noise over the centre's is 1 / sqrt(flat) of its position
            let centre = pn.factor_at(mw as f64 / 2.0, mh as f64 / 2.0);
            for (x, y) in [(384.5, 384.5), (896.5, 640.5), (128.5, 128.5), (1152.5, 896.5)] {
                let want = (flat(mw as f64 / 2.0, mh as f64 / 2.0) / flat(x, y)).sqrt();
                let got = pn.factor_at(x, y) / centre;
                assert!((got / want - 1.0).abs() < 0.10, "{pattern:?} ({x}, {y}): {got} against {want}");
            }
        }
        // any other mask is used as it is
        let mut odd = green_mask(mw, mh, BayerPattern::Rggb);
        odd[5] = !odd[5];
        assert_eq!(checkerboard_parity(&odd, mw, mh), None);
        assert_eq!(checkerboard_parity(&vec![true; mw * mh], mw, mh), None);
    }

    /// A given-positions call with a footprint (LN's `allowed` region) reads the noise of the pixels inside it: the zero
    /// fill outside is not data. A cell across the edge read the zeros as scatter and its stars a lower noise.
    #[test]
    fn a_footprint_leaves_the_zero_fill_out_of_the_noise_shape() {
        // the coverage ends at 75 % of the width: the cell across the edge (384..512) is three quarters data
        let edge = VW * 3 / 4;
        let mut unit = vec![0.0f32; VW * VH];
        add_noise(&mut unit, 1.0, 91);
        let plane: Vec<f32> = (0..VW * VH).map(|i| if i % VW < edge { 0.1 + 0.003 * unit[i] } else { 0.0 }).collect();
        let footprint: Vec<bool> = (0..VW * VH).map(|i| i % VW < edge).collect();
        let opts = calibrated_given(None, Some(&footprint));
        let working = domain::to_working_units(&plane, &opts.domain);
        let stats = given_stats(&plane, &working, VW, VH, None, &opts, None);
        let pn = stats.position_noise.as_ref().expect("a shape");
        let y = 256.0;
        let interior = pn.factor_at(150.0, y);
        let near = pn.factor_at(edge as f64 - 100.0, y);
        assert!((near / interior - 1.0).abs() < 0.03, "the factor 100 px inside the edge {near}, the interior's {interior}");
        // a mask and a footprint together leave out the union
        let mask: Vec<bool> = (0..VW * VH).map(|i| i / VW >= 100).collect();
        let both = calibrated_given(Some(mask.clone()), Some(&footprint));
        let stats = given_stats(&plane, &working, VW, VH, Some(&mask), &both, None);
        let pn = stats.position_noise.as_ref().expect("a shape");
        let (a, b) = (pn.factor_at(150.0, y), pn.factor_at(edge as f64 - 100.0, y));
        assert!((b / a - 1.0).abs() < 0.03, "with a mask too: {b} against {a}");
    }
}
