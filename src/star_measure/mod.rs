//! One star-measurement path (spec `docs/superpowers/specs/2026-10-07-one-star-measurement-path-design.md` §2.1):
//! the stacking Measure stage's per-star fit, per-frame β, frame aggregates, noise and sky statistic as ONE module the
//! stacking adapter (`stacking::measure`), local normalization's refit and — from Plan C — the Analysis tab call.
//! `render`-gated like `analysis`; nothing here depends on `stacking` (the stacking-only seed sources, the peak and
//! structure detectors and the median prefilter, stay adapter-side and hand their seeds in as `SeedSpec::Given`).
//!
//! Plan A Task 2 moved the code here verbatim (no arithmetic changed, no operation reordered); the later tasks fix it
//! defect by defect against the synthetic truth lab.
//!
//! **In rustafits** (port plan `docs/superpowers/plans/2026-11-03-star-measure-port.md`, phase 2): copied from
//! Athenaeum's `athenaeum-core` at 0b6fb183 with paths, serde gates (feature `serde`) and the visibility of the
//! [`adapter`] helpers changed, nothing else. Its numbers are Athenaeum's stacking and Analysis numbers. The specs,
//! plans, rulings and modules the docs cite (`stacking::…`, `analysis::…`, `R-…`, `PC-…`) are Athenaeum's.
//!
//! Phase 4 of that plan adds the Analysis tab's entry: [`raw`] (a FITS / XISF file read as a raw frame), [`green`] (a
//! Bayer mosaic measured on its green sites), [`trail`] (trail R²) and [`analysis_mode`] (the measurement and the frame
//! figures), copied from Athenaeum's `analysis/{input,cfa,trail,analyzer}.rs` at e6344ddd. `raw` and `analysis_mode` are
//! the stable entry.

// Athenaeum's code as copied (port plan G-3): the clippy style lints it trips are allowed, never "fixed" in a way
// that could move a bit.
#![allow(
    clippy::bool_assert_comparison,
    clippy::doc_lazy_continuation,
    clippy::manual_repeat_n,
    clippy::needless_lifetimes,
    clippy::needless_range_loop,
    clippy::neg_cmp_op_on_partial_ord,
    clippy::ptr_arg,
    clippy::question_mark,
    clippy::too_many_arguments,
    clippy::type_complexity,
    clippy::unnecessary_map_or
)]

#[cfg(feature = "serde")]
use serde::{Deserialize, Serialize};
use std::sync::Arc;

use rayon::prelude::*;


pub mod analysis_mode;
pub mod diagnostics;
pub mod domain;
pub mod fit;
mod figures;
pub mod frame;
// Task 6a of the one-yardstick port: the frame gain lands beside the released path; nothing calls it until Task 6b.
#[cfg_attr(not(test), allow(dead_code))]
pub mod gain;
pub mod green;
mod limit;
mod list;
pub mod plane;
pub mod photometry;
pub mod raw;
mod ring;
mod sat;
#[cfg(test)]
mod clipped_cases;
pub mod robust;
mod shape;
mod signals;
pub mod streak;
pub mod seeds;
pub mod substeps;
pub mod trail;
pub mod verdict;

#[doc(hidden)]
pub mod adapter;
#[cfg(any(test, feature = "test-support"))]
mod testing;

pub use diagnostics::{FitDiagnostics, Outcome, RefusalCounts, RefusalReason};
pub use domain::{
    background_residual, noise_model, noise_mrs, sky_level, to_working_units, Domain, NoiseModel,
    NoiseSource, SkyLevel, ADU_SCALE,
};
pub use fit::{fwtm_from_alpha, FitOutcome, FitParams, Seed, StarFit, StarFlags};
pub use frame::{signal_totals, FrameAggregates, SignalTotals, MIN_VOTERS, RCR_LIMIT};
pub use gain::GainSource;
pub use limit::BlockFloor;
pub use plane::{measure_plane, MeasureOptions, PlaneMeasurement, SeedOutcome};
pub use photometry::{
    hfr, model_flux_in_fwtm, star_snr, ApertureNoise, ApertureRatio, ApertureScreens,
    SaturationPlane, SaturationVerdict, SnrTerms,
};
pub use seeds::{DetectionReport, MatchedFilter, DEFAULT_THRESHOLD};
pub use substeps::{Step, SubSteps};

/// Run `f` on `pool` (or inline when there is none) with the CALLER's current tracing span entered on whichever thread
/// runs it. `ThreadPool::install` runs `f` on a pool thread when the caller is not a worker of that pool, and tracing's
/// current span is thread-local, so a bare `install` records every event inside `f` under no span (Plan B B0, ruling
/// R-PB0-13: the Measure stage's `"ring sky measured"` and `"aperture correction measured"` carried neither their frame
/// nor their plane). `Span::current()` is `Span::none()` when no span is enabled (an info filter), and `in_scope` of it
/// is then a no-op. The span covers `f`'s own thread only: an event emitted from a `par_iter` leaf inside `f` runs on
/// another worker and stays unspanned (none is emitted from a leaf today). Nothing numeric moves.
#[doc(hidden)]
pub fn install_in_span<R: Send>(
    pool: Option<&Arc<rayon::ThreadPool>>,
    f: impl FnOnce() -> R + Send,
) -> R {
    match pool {
        Some(p) => {
            let span = tracing::Span::current();
            p.install(move || span.in_scope(f))
        }
        None => f(),
    }
}

/// The spatial correlation of a plane's pixel noise (Task 10b A1c, ruling C-10): a fact of the pixels' provenance, so
/// the caller states it. Sensor pixels (raw or calibrated, Plan C's CFA super-pixel plane) carry white noise: every
/// lag-≠0 covariance is 0 and the detection noise's gain is 1 by derivation, nothing read from the plane. A debayered,
/// resampled, warped or integrated plane mixed its neighbours: the gain is read from the plane's own noise
/// correlation. `Unknown` is read too: the failure of g := 1 on a mixed plane is a false-seed flood, the failure of
/// reading on a white plane only A1's lower nebula recall, so the safe side is the read.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum PixelNoise {
    /// Sensor pixels, never spatially mixed: the gain is 1, not read.
    White,
    /// Pixels mixed by debayering, resampling or integration: the gain is read.
    Mixed,
    /// The caller does not know: the gain is read.
    #[default]
    Unknown,
}

impl PixelNoise {
    /// The value the probe and its flags use: `white` | `mixed` | `unknown`.
    pub fn as_str(self) -> &'static str {
        match self {
            PixelNoise::White => "white",
            PixelNoise::Mixed => "mixed",
            PixelNoise::Unknown => "unknown",
        }
    }

    /// Parse [`Self::as_str`]'s spelling.
    pub fn parse(s: &str) -> Option<PixelNoise> {
        match s {
            "white" => Some(PixelNoise::White),
            "mixed" => Some(PixelNoise::Mixed),
            "unknown" => Some(PixelNoise::Unknown),
            _ => None,
        }
    }

    /// The statement with the debayered-colour fact folded in: a debayered plane is `Mixed`; `White` together with
    /// `colour` is a contradiction (one `warn!`, the gain is read).
    pub fn with_colour(self, colour: bool) -> PixelNoise {
        match (self, colour) {
            (PixelNoise::White, true) => {
                tracing::warn!(
                    "measure: pixel noise stated white on a debayered colour plane; the noise gain is read"
                );
                PixelNoise::Mixed
            }
            (PixelNoise::Unknown, true) => PixelNoise::Mixed,
            (v, _) => v,
        }
    }
}

/// How a plane's aperture SNR read the correlation of its pixel noise (Task 11, ruling R11-1): the probe's
/// `snrNoise`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub enum SnrNoise {
    /// The caller stated the pixels white: `kappa` is 1 by derivation, nothing was read.
    White,
    /// The plane's noise correlation was read (the matched filter's own read, or the same read once for given seeds)
    /// and `kappa(A)` sums it over each aperture.
    Read,
    /// A mixed or unknown plane whose correlation could not be read (or which has no seed): `kappa` is 1, the SNR is
    /// the white-pixel value and over-reads on a really correlated plane.
    Unread,
}

impl SnrNoise {
    /// The value the probe writes: `white` | `read` | `unread`.
    pub fn as_str(self) -> &'static str {
        match self {
            SnrNoise::White => "white",
            SnrNoise::Read => "read",
            SnrNoise::Unread => "unread",
        }
    }
}

/// Version of the measurement path's own behaviour — bumped whenever
/// `star_measure::fit`'s `fit_one`, `accept` or the aperture (or anything else in this module) change what a
/// fit accepts or measures; folded as `"measureVersion"` into every artifact hash that stores
/// fit-derived numbers (`measurement_subtree`, `registration_subtree`, `normalization_subtree`).
///
/// Without it a cached artifact cannot tell that the code which produced it
/// has changed: the config it was keyed on is untouched, but the numbers
/// would come out different today. M4a Task 2 is exactly that case — the
/// adaptive sampling region and the inner-region rule moved which stars are
/// accepted, for the quality measurement AND for local normalization's
/// PSF-flux scale, which fits through the same `fit_stars` with
/// `FitParams::default()` (ruling R-M4a-15).
///
/// 1 = the fixed `5σ` stamp with the `0.85·r` centre rule (M1-M3).
/// 2 = the adaptive sampling region + `inner_margin` (M4a Task 2).
/// 3 = no change to what a fit accepts — bumped so every cached `metrics`
/// artifact is treated as stale until it comes with a sibling `fits`
/// artifact (Tier C Task 1, spec §2.2.7): the two are written together from
/// this version on, and a document from before it never carries `fits` at
/// all. (Versions 1-3 were `PSF_FIT_VERSION`, formerly in `stacking::psf_signal`.)
/// 4 = Plan A, the one star-measurement path (this module, F-0…F-7; ruling
/// R-OSP-1, spec §4.4).
/// 5 = Plan B, the aperture correction `c` kept per plane (B0) and measured on
/// point sources of SNR 20 and over only (B4: the cross-plane point-source
/// screen PB-12' and the SNR floor PB-13' on the `c` candidates, every fit's
/// SNR read before `c`); `c` and so every flux, weight and LN scale built on it
/// moves, hence every stage hash that reads a fit.
/// 6 = Plan C, the `Blend` refusal (R-PC-10: an accepted fit with another
/// seed of the plane inside its half-maximum contour, at least 0.5 F from its
/// own seed, is refused) on every path (16c0a2ec): burnt, its stacking
/// artifacts carry Blend numbers.
/// 7 = Plan C final: the `Blend` refusal on the Analysis path only (R-PC-10b:
/// the budget mode; the stacking Measure, LN's refits and registration fit as
/// at 5): what the Analysis path accepts moves, so every Analysis row and every
/// stage hash that reads a fit recomputes.
/// 8 = Plan D D2 (`c`'s colour sample, PD-9): on a 3-plane image an extended `c`
/// candidate re-enters `c`'s list when a seed of another plane that is not
/// extended on its own plane lies within the point-source screen's radius, so
/// `c` and every flux, weight and LN scale built on it moves on colour planes;
/// mono and 2-plane images are untouched. Plan D D3 (PD-10): the `Blend`
/// refusal runs on every `measure_plane` path (the stacking Measure's subs,
/// the master and both SNR-gain crops under every released mode, as the budget mode has since 7); LN's refits and every
/// `fit_stars_at` caller still fit without it. A kept fit within the common
/// set's isolation radius of a refused one carries `StarFlags::BLEND_NEIGHBOUR`
/// (PD-36: the `.athf` flags byte, no format change). What the stacking Measure
/// accepts moves, so every stage hash that reads a fit recomputes under this
/// same number (one bump per plan).
/// 9 = the one yardstick (starloom #4 / #5): ONE star-measurement path, [`measure_plane`] (the matched filter's list,
/// rule D's star limit, the fit of record on every seed, the voters' frame figures, the Analysis layer on top).
/// The released path (the frame β and its sample, the plane-level defocus and trail verdicts, the budget and
/// population modes, the cross-plane rule) is gone, so every number a fit, a frame or a list star carries is
/// recomputed: every stage hash that reads one, every Analysis row.
/// 10 = the growth curve's sky (issue #24): a star whose neighbours' masks and the frame's edge leave no pixel in the
/// outer 30 % of its curve's rings reads its curve back at half the rings (`fit::window::growth`) instead of being
/// refused `NoFlux`. A fit that was refused `NoFlux` for it is now measured (the window, its fit and every figure
/// built on them); a curve that was finite is not moved.
/// Issue #25: a Gaussian-limit fit whose window grew after the switch gets its Moffat at β's bound refit there, so its
/// Δχ² is measured and it can vote.
/// Issue #34: the Analysis entry also counts the plane's ring stars ([`PlaneMeasurement::rings`] of [`PlaneMeasurement::ring_tested`], the
/// radial-profile test of [`ring`]) beside the fit; no measured number moves, and the stacking Measure does not count.
/// Issue #35: the saturation verdict is per star ([`sat`]: the local clip of the nearest certified cores), a flagged
/// star is fitted apart and listed; on a raw frame a clip that is not the ADC tie (a full well under it) now flags its
/// stars out of every frame figure, and a tied raw plane's flagged stars join the list (the accepted count and
/// `stars_refused` move; its voters and frame figures do not, on the fixtures).
/// 11 = issue #35's per-star clipped-star test ([`sat`]): the measurement's list and refusal counts changed (a clipped
/// star is an accepted list entry flagged `SATURATED`, and a clipped core with too few pixels under its level is refused
/// `MostlySaturated`), and `FrameSummary::stars_refused`, which an Analysis row stores, rises on a raw frame with clipped
/// stars (the stars the tie rule left `Unfitted`, uncounted, are now listed or refused). Every Analysis row and every
/// stage hash that reads the list recomputes.
/// 12 = Athenaeum issue #42: the noise a fit reads on a calibrated plane follows the position ([`domain::noise_by_position`]):
/// a star's window, pre-screen, fit weights, χ² and vote SNR read the plane's noise times the local noise shape at the star
/// (`domain/noise_shape.rs`), where they read one noise for the plane. Raw-plane figures do not move. Analysis measures an
/// externally calibrated float file on this path, so its rows recompute, as does every stage hash that reads a calibrated
/// plane's fits.
///
/// Policy: ONE bump per merged plan that changes what a fit accepts or
/// measures, never one per task; Plan C = 7 (6 is burnt, never released),
/// Plan D = 8. `AnalysisConfig::config_hash` is Plan D's.
pub const MEASURE_VERSION: u32 = 12;

/// Wall time per phase [`domain::noise_model`] and its kin report (the background residual, the MRS estimate); a phase
/// that was not run reads 0.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub struct PhaseTimings {
    pub background_ms: u64,
    pub noise_ms: u64,
    pub detect_ms: u64,
    pub fit_ms: u64,
}

/// The version of the aperture correction a Bayer mosaic reports from its green sites
/// ([`PlaneMeasurement::reported_aperture_correction`], OSC zero point): bumped when only that number changes, so
/// [`MEASURE_VERSION`] and every stored star keep their meaning. 1 = the green-site growth at `5F` divided by
/// the green lattice density 0.5, the median over up to 64 bright isolated stars. 2 = each star's growth is
/// phase-matched to its own fitted model: the green-site sum is scaled by the model's all-sites over green-sites sum
/// within `5F` (the model point-sampled at the pixel centres, as the fit evaluated it) in place of the constant 0.5,
/// so the dependence of a green sum on where the star's centre falls on the checkerboard cancels (it was ±10 % per
/// star at FWHM 1.25 px); a star whose model's green share is outside 0.35 to 0.65 is refused.
pub const CFA_APERTURE_VERSION: u32 = 2;

/// What [`fit_stars_at`] and [`correct_at_ring`] fit with besides the plane and the seeds (Task 6a; Tasks 9-11 add
/// fields, so a caller writes `..Default::default()`, ruling F14). The plane is native in [`Self::domain`]; `full_scale`
/// is native too and the gain is in working units: the pair converts the plane and `full_scale` in one place, so the
/// same options read one unit system in both calls. `'a` is the borrowed [`Self::footprint`]'s (F-5 round 4).
#[derive(Debug, Clone, PartialEq, Default)]
pub struct FitStarsOptions<'a> {
    /// What the plane handed to [`fit_stars_at`] is (its native units and its stated gain): the call prepares the plane as
    /// [`measure_plane`] does, so the noise, the sky, the saturation level and the gain are the ones the measure path
    /// would have read on it.
    pub domain: Domain,
    /// The plane is one of a debayered colour image's: the saturation test reads a plateau, as
    /// [`MeasureOptions::colour`] does.
    pub colour: bool,
    /// The scale estimator the plane's sky statistic uses, as [`MeasureOptions::scale_estimator`].
    pub scale_estimator: crate::stats::ScaleEstimator,
    /// The level from which a pixel is saturated, in the working units: `None` = [`measure_plane`]'s tie rule (the
    /// plane's maximum when at least two pixels sit at it, else none). A calibrated plane's clip floor
    /// (`plane::saturation_level`, Athenaeum #35) needs the detection's seeds and field width, which given positions do
    /// not carry, so `None` never takes one. A caller that already has the measurement's level (a refit on a plane this
    /// module measured: [`PlaneMeasurement::sat_level`]) passes it.
    pub sat_level: Option<f64>,
    /// `mask[i] == false` makes pixel `i` absent, like a non-finite one, in the fit's region and aperture (Plan C's
    /// CFA green sites); `None` = every pixel present.
    pub mask: Option<Vec<bool>>,
    /// Where the fits' aperture correction comes from (F-5, Task 10): measured on the plane being fitted (the
    /// default, so LN's two sides each get their own), or the caller's.
    pub flux_correction: FluxCorrection,
    /// The fitted plane's full scale in its NATIVE units, those of [`Self::domain`] (F-5 round 4): the aperture
    /// correction's clip screen caps the plane max at it, `range = min(plane max, full_scale) − sky median` (F-3's
    /// amplitude clause), both read in working units after one conversion (`full_scale × ` the domain's scale); `None` =
    /// the plane's own [`SaturationPlane`] decides. LN passes its native [0, 1] planes' `1.0` with
    /// `Domain::Calibrated`; the measure path keeps its own saturation plane and never reads this.
    pub full_scale: Option<f64>,
    /// The aperture correction's footprint (F-5 round 4): a star qualifies only when every pixel centre within `12F` of
    /// it has `footprint[i] == true` — LN passes its `allowed` region (the eroded coverage or overlap), outside which
    /// the plane holds zero fill and stars it never seeded. Read by the correction and (Task 10b) the ring sky B_i, a
    /// pixel outside it being absent from the ring, and by the noise by position's shape (Athenaeum issue #42), a pixel outside it being absent there too, never by a fit (that is `mask`'s); borrowed, never copied; `None` =
    /// the whole plane.
    pub footprint: Option<&'a [bool]>,
    /// The ring width `F` (px) every accepted fit's ring sky B_i is read at (`[10F, 12F]` outside every seed's `3F`
    /// disc) and the aperture correction's growth radius `5F` scales with (Task 10b, ruling B3's arm: LN's pair-common
    /// geometry hands both sides `max(F_R, F_T)`); `None` = the plane's own frame FWHM. Never read by a fit.
    pub ring_fwhm: Option<f64>,
    /// The plane's gain in e- per ADU of the working-unit plane ([`Domain::gain_e_per_working_adu`]): the fit's shot
    /// term and the SNR's. Both [`fit_stars_at`] and [`correct_at_ring`] read the frame's gain as [`measure_plane`] does
    /// (`gain::frame_gain`) unless the caller already has it (a gain the Measure stage stated, say): there is no call
    /// without a gain, and the pair reads the same one.
    pub gain_e_per_working_adu: Option<f64>,
    /// The plane's pixel-noise correlation and shot spreading the SNR's aperture noise reads (F-6, Task 11); the
    /// default is white (`kappa` 1, no spreading), which is what LN's and every refit's SNR is.
    pub aperture_noise: ApertureNoise,
}

/// The aperture correction `c` a fit call multiplies every accepted fit's model flux by (F-5, Task 10, ruling
/// R-OSP-7): `StarFit::signal = model_flux_in_fwtm × c`.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub enum FluxCorrection {
    /// Measure `c` on the plane the call fits ([`photometry::aperture_correction`]); `c = 1` (and
    /// `aperture_correction: None`) when fewer than 5 isolated unsaturated stars qualify.
    #[default]
    FromPlane,
    /// The caller's `c`, applied as is and reported as `FitOutcome::aperture_correction`. One that is not a positive
    /// number is refused with a `warn!` and the plane's own is measured.
    Given(f64),
}

/// Whether `mask` is a mask of some other plane (its length is not `w·h`), with one `warn!` when it is: the module's
/// entry points ([`measure_plane`], [`fit_stars_at`], [`correct_at_ring`]) measure nothing then, instead of indexing past the mask's end (Plan A
/// 6a review minor 2; `prepare_plane` through the shared `prepare_working`). `None` never mismatches.
fn mask_mismatch(mask: Option<&[bool]>, w: usize, h: usize) -> bool {
    match mask {
        Some(m) if m.len() != w * h => {
            tracing::warn!(
                mask_len = m.len(),
                width = w,
                height = h,
                "the pixel mask does not match the plane; nothing is measured"
            );
            true
        }
        _ => false,
    }
}

/// The file units of full scale a calibrated plane that is not in the unit range is read at (a float file written in
/// 16-bit ADU, 0 to 65535): its `norm` is `ADU_SCALE × FILE_FULL_SCALE` in working units ([`calibrated_full_scale`]).
const FILE_FULL_SCALE: f64 = 65535.0;
/// A calibrated plane is beyond a full scale `fs` when more than this share of its present pixels stands above
/// [`BEYOND_FACTOR`] `× fs` (its 99.9th percentile above it): one pixel, or a few clipped cores the flat lifted above
/// full scale, do not move it. Its sky median cannot tell: a calibrated plane's sky statistic reads only the samples
/// inside the unit range (`domain::sky_level`), so a plane in ADU has a sky of 0 to 1 unit.
const BEYOND_SHARE: f64 = 1e-3;
/// See [`BEYOND_SHARE`].
const BEYOND_FACTOR: f64 = 2.0;
/// A calibrated plane is also not at a full scale `fs` when this share or more of its present pixels stands above `fs`
/// itself (#35 A7, Codex r5 P2): the sky cannot stand above full scale, so a plane with a constant pedestal of one unit
/// (every pixel above one unit, 19 in 61 952 above two) is not in the unit range, whatever its upper tail.
const ABOVE_SHARE: f64 = 0.5;

/// The present pixels of a calibrated plane that stand above one full-scale candidate: `twice` above
/// [`BEYOND_FACTOR`] `× fs`, `above` above `fs` itself.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
struct LevelCounts {
    twice: usize,
    above: usize,
}

/// A `Domain::Calibrated` plane's full scale in working units, `norm`, from its own data (Athenaeum #35 A6, Codex r4
/// P1-2; A7, Codex r5 P2): `ADU_SCALE` (one unit) when the plane is in the unit range; `ADU_SCALE × 65535` when it is
/// beyond one unit (a float file written in 16-bit ADU: [`raw::read_measurement_frame`] reads a FITS float as is and
/// the working copy is in ADU × 65535); infinite (no full-scale cap) when it is beyond that too. A level is kept only
/// when neither of its two tests rejects it ([`level_rejected`]): `present` the present pixels, `unit` and `file` the
/// counts above one unit and above 65535 file units.
fn calibrated_full_scale(present: usize, unit: LevelCounts, file: LevelCounts) -> f64 {
    let unit_scale = ADU_SCALE as f64;
    if !level_rejected(present, unit) {
        unit_scale
    } else if !level_rejected(present, file) {
        unit_scale * FILE_FULL_SCALE
    } else {
        f64::INFINITY
    }
}

/// Whether a full-scale candidate is rejected by the plane's pixels: more than [`BEYOND_SHARE`] of them stand above
/// `BEYOND_FACTOR ×` it (the plane is beyond it), or [`ABOVE_SHARE`] or more stand above it (the sky cannot stand above
/// full scale: a pedestal).
fn level_rejected(present: usize, c: LevelCounts) -> bool {
    let p = present as f64;
    c.twice as f64 > BEYOND_SHARE * p || (present > 0 && c.above as f64 >= ABOVE_SHARE * p)
}

/// The largest full scale the reader states from a type: a raw plane at or under it keeps its `full_scale` as `norm`
/// (255, 4095, 32767, 65535). Above it the reader took the plane's own maximum ([`raw`]: `finite_max_full_scale`).
const STATED_FULL_SCALE: f64 = 65535.0;

/// A `Domain::RawAdu` plane's `norm` from its `full_scale` (#35 A9, Codex r6 P2, the second judge's ruling 2). A full
/// scale of 65535 or below is the stored type's (`2^bits − 1`, or 32767) and is kept. Above 65535 the reader inferred it
/// from the plane's own brightest pixel (BITPIX 32, XISF UInt32 and Float32, a float FITS above 1.0 read as raw), so the
/// anchored range `norm − bg` would stand on that pixel, with no headroom, and the brightest unclipped star would be
/// flagged by clause 1. `norm` is then the smallest `2^k − 1` at or above it, the width of the integer type the values
/// fit in. Above `2^24` the plane is `f32`, whose `2^k − 1` is `2^k` (an `i32` clip at `2^31 − 1` reads `2^31`): the
/// candidates are compared as `f32` values and the one found is the value the plane can hold. A non-finite full scale
/// (and a NaN) is returned as it is: it sets no cap, as before.
fn raw_full_scale_norm(full_scale: f64) -> f64 {
    if !full_scale.is_finite() || full_scale <= STATED_FULL_SCALE {
        return full_scale;
    }
    // the plane is f32: `2^k − 1` is held exactly up to k = 24 and as the nearest f32 (`2^k`) above
    for k in 17..=127i32 {
        let width = f64::from((2f64.powi(k) - 1.0) as f32);
        if width >= full_scale {
            return width;
        }
    }
    f64::INFINITY
}

/// The plane-level inputs of the saturation test (spec §2.1, PA-23), in working units: `bg` = the sky median
/// (`sky.median`, the native plane's, scaled by `ADU_SCALE` for a calibrated plane), σ = `noise.sigma`, `norm` =
/// `full_scale` for `Domain::RawAdu` (Q2; [`raw_full_scale_norm`] above 65535) and, for `Domain::Calibrated`, the plane's own full scale
/// ([`calibrated_full_scale`]: `ADU_SCALE` for a plane in the unit range, every plane before #35 A6), the plane max
/// over the working copy's finite, unmasked pixels. Under [`NoiseSource::None`] σ is 0 and the threshold is the sky
/// median (the caller says so once the seeds are known, Q1). Built before detection (Task 10b: the knot tests'
/// near-clip exemption reads its range), from the same inputs.
fn saturation_plane(
    working: &[f32],
    mask: Option<&[bool]>,
    noise: &NoiseModel,
    sky: &SkyLevel,
    domain: &Domain,
    colour: bool,
) -> SaturationPlane {
    let calibrated = matches!(domain, Domain::Calibrated { .. });
    let scale = if calibrated { ADU_SCALE as f64 } else { 1.0 };
    // the levels a calibrated plane's full-scale tests count pixels above (none on a raw plane): each candidate and
    // its twice
    let (unit1, unit2, file1, file2) = if calibrated {
        let unit = ADU_SCALE as f64;
        let file = unit * FILE_FULL_SCALE;
        (unit, BEYOND_FACTOR * unit, file, BEYOND_FACTOR * file)
    } else {
        (f64::INFINITY, f64::INFINITY, f64::INFINITY, f64::INFINITY)
    };
    // The maximum of the finite, unmasked values and how many pixels equal it (an exact clip has two or more), the
    // present pixels and those above the full-scale test's two levels: all order-free, so read in one parallel reduce
    // over blocks of rows' worth of pixels, each block one tight loop (the counts cost four comparisons a pixel).
    const BLOCK: usize = 1 << 16;
    #[derive(Clone, Copy)]
    struct Scan {
        max: f64,
        count: usize,
        present: usize,
        unit: LevelCounts,
        file: LevelCounts,
    }
    let scan = |(b, block): (usize, &[f32])| -> Scan {
        let base = b * BLOCK;
        let mut s = Scan { max: f64::NEG_INFINITY, count: 0, present: 0, unit: LevelCounts::default(), file: LevelCounts::default() };
        for (k, &v) in block.iter().enumerate() {
            if v.is_finite() && mask.map_or(true, |m| m[base + k]) {
                let v = v as f64;
                if v > s.max {
                    s.max = v;
                    s.count = 1;
                } else if v == s.max {
                    s.count += 1;
                }
                s.present += 1;
                s.unit.above += usize::from(v > unit1);
                s.unit.twice += usize::from(v > unit2);
                s.file.above += usize::from(v > file1);
                s.file.twice += usize::from(v > file2);
            }
        }
        s
    };
    let s = working
        .par_chunks(BLOCK)
        .enumerate()
        .map(scan)
        .reduce(
            || Scan { max: f64::NEG_INFINITY, count: 0, present: 0, unit: LevelCounts::default(), file: LevelCounts::default() },
            |a, b| {
                let (max, count) = match a.max.partial_cmp(&b.max) {
                    Some(std::cmp::Ordering::Greater) => (a.max, a.count),
                    Some(std::cmp::Ordering::Less) => (b.max, b.count),
                    _ => (a.max, a.count + b.count),
                };
                Scan {
                    max,
                    count,
                    present: a.present + b.present,
                    unit: LevelCounts { twice: a.unit.twice + b.unit.twice, above: a.unit.above + b.unit.above },
                    file: LevelCounts { twice: a.file.twice + b.file.twice, above: a.file.above + b.file.above },
                }
            },
        );
    let bg = sky.median * scale;
    let norm = match domain {
        Domain::Calibrated { .. } => calibrated_full_scale(s.present, s.unit, s.file),
        Domain::RawAdu { full_scale, .. } => raw_full_scale_norm(*full_scale),
    };
    SaturationPlane::new(bg, noise.sigma, s.max, norm, colour).with_max_count(s.count)
}

/// Fit the given positions by the one path's fit (spec §4.8, §4.9): each seed is fitted as asked (its own window, the fit
/// of record), outside the screen and outside the star limit, and then run through the post-fit steps the measure path
/// runs on its voters ([`correct_at_ring`]: ring sky, aperture SNR, aperture correction, half-flux radius). The
/// plane is native, in `opts.domain`, and is prepared as [`measure_plane`] prepares one: its background mesh, noise
/// model, sky, saturation level (`opts.sat_level` when the caller has it) and gain (`opts.gain_e_per_working_adu` when
/// the caller has it, else the frame's own). The fits are in working units; `opts.full_scale`, a native figure, is
/// converted with the plane (the same options give [`correct_at_ring`] the same figures). Seeds in the order the caller gives; a seed earlier in the list
/// is a brighter neighbour of a later one (its pixels are left out of the window's rings). `opts.mask` makes pixels
/// absent; `opts.flux_correction`, `full_scale`, `footprint`, `ring_fwhm` and `aperture_noise` are the aperture
/// correction's inputs (`full_scale`, when given, replaces the plane's own saturation plane in `c`'s clip screen).
/// Every fit's `theta` is the angle as the solver left it, as the voters' of [`measure_plane`].
pub fn fit_stars_at(
    plane: &[f32],
    w: usize,
    h: usize,
    seeds: &[Seed],
    opts: &FitStarsOptions,
    pool: Option<&Arc<rayon::ThreadPool>>,
) -> FitOutcome {
    plane::fit_at(plane, w, h, seeds, opts, pool)
}

/// Every fit of `outcome` — a [`fit_stars_at`] result on the same native `plane` with `seeds` and `opts` —
/// re-reads its ring sky B_i, σ_i at the ring width `ring_fwhm`, and the plane's aperture correction is measured again
/// from them, as the call would have measured them with `opts.ring_fwhm = Some(ring_fwhm)` (Task 10b, ruling B3: LN's
/// pair-common geometry knows `max(F_R, F_T)` only once both sides are fitted, and fits nothing twice). Every fit's
/// `signal` becomes its model flux in its FWTM times the new `c`; `aperture_correction`, `aperture_stars` and
/// `ring_sky_missing` are the new ones; no centre, width, β or flag moves. `plane` is native in `opts.domain` and is
/// converted, with `opts.full_scale` and the gain, exactly as [`fit_stars_at`] converts them: the gain is the caller's or
/// the frame's own, never "none", and a call without `full_scale` reads the plane's own saturation plane as the fit
/// call did (the plane's statistics are read again unless the options state both a `full_scale` and a gain).
pub fn correct_at_ring(
    plane: &[f32],
    w: usize,
    h: usize,
    seeds: &[Seed],
    outcome: &mut FitOutcome,
    ring_fwhm: f64,
    opts: &FitStarsOptions,
    pool: Option<&Arc<rayon::ThreadPool>>,
) {
    plane::correct_at(plane, w, h, seeds, outcome, ring_fwhm, opts, pool);
}

#[cfg(test)]
mod tests {
    #[allow(unused_imports)]
    use crate::stats::ScaleEstimator;
    #[allow(unused_imports)]
    use std::{borrow::Cow, collections::HashMap, time::{Duration, Instant}};
    use super::*;
    use crate::test_support::fixture_field;
    use crate::test_support::{moffat_field, MoffatStar};

    /// The saturation plane's maximum and its count of pixels at the maximum are the plain loop's over the finite,
    /// unmasked pixels, whichever blocks the parallel scan cuts the plane into (the maximum sits in the last block, in
    /// the first, in several, in none; a masked or non-finite pixel is above it).
    #[test]
    fn measure_version_is_11() {
        assert_eq!(MEASURE_VERSION, 12);
    }

    /// A raw plane's `norm` is its `full_scale` up to 65535 and the smallest `2^k - 1` at or above it beyond (#35 A9);
    /// above `2^24` the width is the `f32` the plane holds; a non-finite full scale sets no cap.
    #[test]
    fn a_raw_planes_norm_is_the_width_of_its_inferred_full_scale() {
        for fs in [255.0, 4095.0, 32767.0, 65535.0] {
            assert_eq!(raw_full_scale_norm(fs), fs);
        }
        assert_eq!(raw_full_scale_norm(65536.0), 131_071.0);
        assert_eq!(raw_full_scale_norm(131_071.0), 131_071.0);
        assert_eq!(raw_full_scale_norm(131_072.0), 262_143.0);
        assert_eq!(raw_full_scale_norm(262_143.0), 262_143.0);
        assert_eq!(raw_full_scale_norm(16_777_215.0), 16_777_215.0);
        assert_eq!(raw_full_scale_norm(16_777_216.0), f64::from((2f64.powi(25) - 1.0) as f32));
        // an i32 clip at 2^31 - 1 reads 2^31 in the f32 plane: it maps to itself
        let two31 = f64::from(2f32.powi(31));
        assert_eq!(raw_full_scale_norm(two31), two31);
        assert_eq!(raw_full_scale_norm(f64::from(f32::MAX)), f64::INFINITY);
        assert!(raw_full_scale_norm(f64::NAN).is_nan());
        assert_eq!(raw_full_scale_norm(f64::INFINITY), f64::INFINITY);
    }

    #[test]
    fn the_saturation_scan_is_the_plain_loop_over_any_blocks() {
        let noise = NoiseModel { sigma: 5.0, source: NoiseSource::None, m_star: 0.0, n_star: 0.0 };
        let sky = SkyLevel {
            median: 1000.0,
            mad: 1.0,
            median_mean_dev: 1.0,
            location: 1000.0,
            scale: 1.0,
            noise_scale_low: 1.0,
            noise_scale_high: 1.0,
        };
        let domain = Domain::RawAdu { clip: 65535.0, full_scale: 65535.0, gain_e_per_adu: None };
        let n = (1usize << 16) * 3 + 12345;
        let make = |top_at: &[usize], above: &[(usize, f32)]| {
            let mut plane: Vec<f32> = (0..n).map(|i| 900.0 + (i % 977) as f32).collect();
            for &i in top_at {
                plane[i] = 60000.0;
            }
            for &(i, v) in above {
                plane[i] = v;
            }
            plane
        };
        let mut mask = vec![true; n];
        mask[7] = false;
        let cases: Vec<Vec<f32>> = vec![
            make(&[n - 1], &[]),
            make(&[0], &[]),
            make(&[0, 65535, 65536, 131071, 131072, n - 1], &[]),
            make(&[5, 100_000], &[(7, 65000.0), (9, f32::NAN), (11, f32::INFINITY)]),
            make(&[], &[]),
        ];
        for (c, plane) in cases.iter().enumerate() {
            for with_mask in [false, true] {
                let m = with_mask.then_some(mask.as_slice());
                let (mut max, mut count) = (f64::NEG_INFINITY, 0usize);
                for (i, &v) in plane.iter().enumerate() {
                    if v.is_finite() && m.map_or(true, |m| m[i]) {
                        let v = v as f64;
                        if v > max {
                            max = v;
                            count = 1;
                        } else if v == max {
                            count += 1;
                        }
                    }
                }
                let got = saturation_plane(plane, m, &noise, &sky, &domain, false);
                assert_eq!(got.plane_max.to_bits(), max.to_bits(), "case {c} mask {with_mask}");
                assert_eq!(got.max_count, count, "case {c} mask {with_mask}");
            }
        }
    }

    /// A calibrated plane's full scale is read from its own data (#35 A6, Codex r4 P1-2): one unit for a plane in the
    /// unit range, a lone pixel at 1e6 or a few clipped cores the flat lifted above one unit included; 65535 file units
    /// for a plane in 16-bit ADU, with a pedestal or with its sky at zero; no cap beyond that; a raw plane's is its
    /// own.
    #[test]
    fn a_calibrated_plane_reads_its_full_scale_from_its_own_data() {
        let noise = NoiseModel { sigma: 1.0, source: NoiseSource::Mrs, m_star: 0.0, n_star: 0.0 };
        let sky_at = |median: f64| SkyLevel {
            median,
            mad: 1.0,
            median_mean_dev: 1.0,
            location: median,
            scale: 1.0,
            noise_scale_low: 1.0,
            noise_scale_high: 1.0,
        };
        let cal = Domain::Calibrated { gain_e_per_unit: None };
        let n = (1usize << 16) * 2 + 777;
        // native: a sky at `sky` with a spread of `spread`, the top `tail` pixels at `top`
        let plane = |sky: f32, spread: f32, tail: usize, top: f32| -> Vec<f32> {
            let mut p: Vec<f32> = (0..n).map(|i| sky + spread * ((i % 1013) as f32 / 1013.0 - 0.5)).collect();
            for v in p.iter_mut().take(tail) {
                *v = top;
            }
            p
        };
        let norm_of = |native: &[f32], sky: f64, domain: &Domain| {
            let work = domain::to_working_units(native, domain);
            saturation_plane(&work, None, &noise, &sky_at(sky), domain, false).norm
        };
        let unit = ADU_SCALE as f64;
        let file = unit * 65535.0;
        // the unit range: alone, with one pixel at 1e6, with 0.1 % of its pixels at 3 (above twice full scale, at the
        // share and not over it), and with every tenth pixel at 1.9 (cores the flat lifted above one unit)
        assert_eq!(norm_of(&plane(0.05, 0.02, 0, 0.0), 0.05, &cal), unit);
        assert_eq!(norm_of(&plane(0.05, 0.02, 1, 1.0e6), 0.05, &cal), unit, "a lone pixel moves the full scale");
        assert_eq!(norm_of(&plane(0.05, 0.02, n / 1000, 3.0), 0.05, &cal), unit);
        assert_eq!(norm_of(&plane(0.05, 0.02, n / 10, 1.9), 0.05, &cal), unit);
        assert_eq!(norm_of(&plane(0.05, 0.02, n / 1000 + 1, 3.0), 0.05, &cal), file, "over the share");
        // 16-bit ADU: a pedestal at 356, and the sky at 0 with a spread of 40
        assert_eq!(norm_of(&plane(356.0, 40.0, 30, 60000.0), 356.0, &cal), file);
        assert_eq!(norm_of(&plane(0.0, 40.0, 30, 60000.0), 0.0, &cal), file, "a sky at zero ADU");
        // a pedestal (#35 A7, Codex r5 P2): a plane at one unit and a little (all above one unit, none above two) is
        // not in the unit range, a plane at 0.6 (a bright sky under one unit) is, and the same at 65535 file units
        assert_eq!(norm_of(&plane(1.5, 0.02, 0, 0.0), 1.5, &cal), file, "a pedestal of one unit");
        assert_eq!(norm_of(&plane(0.6, 0.02, 0, 0.0), 0.6, &cal), unit, "a sky of 0.6");
        assert_eq!(norm_of(&plane(0.6, 0.02, n / 3, 1.5), 0.6, &cal), unit, "a third of the pixels above one unit");
        assert_eq!(norm_of(&plane(0.6, 0.02, n / 2 + 1, 1.5), 0.6, &cal), file, "half of them above one unit");
        assert_eq!(norm_of(&plane(1.5 * 65535.0, 100.0, 0, 0.0), 1.0, &cal), f64::INFINITY, "a pedestal of 65535 units");
        // beyond 65535 file units: no cap
        assert_eq!(norm_of(&plane(2.0e5, 100.0, 0, 0.0), 2.0e5, &cal), f64::INFINITY);
        // a raw plane keeps its stated full scale, whatever its values
        let raw = Domain::RawAdu { clip: 4095.0, full_scale: 4095.0, gain_e_per_adu: None };
        assert_eq!(norm_of(&plane(2.0e5, 100.0, 0, 0.0), 2.0e5, &raw), 4095.0);
    }

    /// F-5 (Task 10): 30 round Moffat stars of `alpha`, amplitude 0.3, on a 70-px grid of a 480 × 400 plane.
    pub(super) fn grid30(alpha: f64) -> Vec<MoffatStar> {
        grid30_spaced(alpha, 70.0, 60.0)
    }

    /// [`grid30`]'s 6 × 5 stars `pitch` px apart, the first at (`origin`, `origin`).
    pub(super) fn grid30_spaced(alpha: f64, pitch: f64, origin: f64) -> Vec<MoffatStar> {
        (0..30)
            .map(|i| MoffatStar {
                x: origin + (i % 6) as f64 * pitch,
                y: origin + (i / 6) as f64 * pitch,
                amp: 0.3,
                alpha_x: alpha,
                alpha_y: alpha,
                theta: 0.0,
            })
            .collect()
    }

    /// One seed per star, at its true centre.
    pub(super) fn seeds_of(stars: &[MoffatStar]) -> Vec<Seed> {
        stars
            .iter()
            .map(|s| Seed {
                x: s.x,
                y: s.y,
                peak: s.amp,
                flux: 1.0,
            })
            .collect()
    }

    /// The median of `it` (the mean of the two middle values for an even count).
    pub(super) fn median(it: impl Iterator<Item = f64>) -> f64 {
        let mut v: Vec<f64> = it.collect();
        v.sort_by(f64::total_cmp);
        let n = v.len();
        assert!(n > 0, "the median of nothing");
        if n % 2 == 1 {
            v[n / 2]
        } else {
            0.5 * (v[n / 2 - 1] + v[n / 2])
        }
    }

    #[test]
    fn sky_level_clips_in_the_planes_own_domain() {
        // the same field as ADU: the RawAdu statistics equal the Calibrated ones × 65535 (clip [1, clip−1] ↔ [CLIP_LO, CLIP_HI])
        let (data, w, h) = fixture_field(7, 1.0, 0.002);
        let adu: Vec<f32> = data.iter().map(|v| v * ADU_SCALE).collect();
        let a = sky_level(
            &data,
            w,
            h,
            &Domain::Calibrated {
                gain_e_per_unit: None,
            },
            ScaleEstimator::Bwmv,
        );
        let b = sky_level(
            &adu,
            w,
            h,
            &Domain::RawAdu {
                clip: 65535.0,
                full_scale: 65535.0,
                gain_e_per_adu: None,
            },
            ScaleEstimator::Bwmv,
        );
        assert!((b.median / ADU_SCALE as f64 - a.median).abs() < 1e-6 * a.median);
        assert!((b.mad / ADU_SCALE as f64 - a.mad).abs() < 1e-6 * a.mad);
        assert!(b.median > 1000.0, "the ADU sample is not empty");
    }

    /// RawAdu's noise-scale factors are taken on `[2, clip − 2]` ADU, the unit domain's
    /// `[NOISE_CLIP_LO, NOISE_CLIP_HI]` in the plane's own counts: the same field as ADU gives the calibrated
    /// factors, location and scale × 65535 (the unit-domain range on an ADU sample would empty it and read 0).
    #[test]
    fn raw_adu_noise_scale_factors_location_and_scale_are_the_calibrated_ones_in_adu() {
        let (data, w, h) = fixture_field(7, 1.0, 0.002);
        let adu: Vec<f32> = data.iter().map(|v| v * ADU_SCALE).collect();
        let a = sky_level(
            &data,
            w,
            h,
            &Domain::Calibrated {
                gain_e_per_unit: None,
            },
            ScaleEstimator::Bwmv,
        );
        let b = sky_level(
            &adu,
            w,
            h,
            &Domain::RawAdu {
                clip: 65535.0,
                full_scale: 65535.0,
                gain_e_per_adu: None,
            },
            ScaleEstimator::Bwmv,
        );
        let s = ADU_SCALE as f64;
        for (what, got, want) in [
            ("noise_scale_low", b.noise_scale_low, a.noise_scale_low),
            ("noise_scale_high", b.noise_scale_high, a.noise_scale_high),
            ("location", b.location, a.location),
            ("scale", b.scale, a.scale),
            ("median_mean_dev", b.median_mean_dev, a.median_mean_dev),
        ] {
            assert!(
                want > 0.0,
                "{what}: the calibrated value is measured ({want})"
            );
            assert!(
                (got / s - want).abs() < 1e-5 * want,
                "{what}: RawAdu {got} / 65535 vs Calibrated {want}"
            );
        }
    }

    /// The working units: a calibrated plane is the ADU-scaled copy the stacking Measure stage always made, a raw
    /// plane is used as it is.
    #[test]
    fn working_units_scale_a_calibrated_plane_and_borrow_a_raw_one() {
        let plane = [0.5f32, 1.0, 0.25];
        let cal = to_working_units(
            &plane,
            &Domain::Calibrated {
                gain_e_per_unit: None,
            },
        );
        assert_eq!(&*cal, &[0.5 * ADU_SCALE, ADU_SCALE, 0.25 * ADU_SCALE]);
        let raw = to_working_units(
            &plane,
            &Domain::RawAdu {
                clip: 65535.0,
                full_scale: 65535.0,
                gain_e_per_adu: None,
            },
        );
        assert!(matches!(raw, std::borrow::Cow::Borrowed(_)));
    }

    /// The seeds of `fixture_field(7, …)` (ruling F38): its 150 grid positions, rebuilt from the same `SplitMix64`
    /// stream (seed 7, three draws per star: x, y, amplitude), with `peak` = the plane's maximum in the 3×3 box about
    /// each and `flux = 2π·σ²·peak` (σ 1.8, the fixture's), brightest first. The plane must be that fixture: every
    /// rebuilt position is checked to hold a star.
    fn test_seeds_of(plane: &[f32], w: usize, h: usize) -> Vec<Seed> {
        assert_eq!(
            (w, h),
            (768, 512),
            "test_seeds_of reads fixture_field(7, …) only"
        );
        let mut rng = crate::geometry::ransac::SplitMix64(7);
        let mut seeds = Vec::with_capacity(150);
        for j in 0..10 {
            for i in 0..15 {
                let x = 40.0 + i as f64 * 48.0 + (rng.next_f64() - 0.5) * 16.0;
                let y = 40.0 + j as f64 * 48.0 + (rng.next_f64() - 0.5) * 16.0;
                let _amplitude = rng.next_f64();
                let (cx, cy) = (x.round() as usize, y.round() as usize);
                let mut peak = f64::NEG_INFINITY;
                for yy in cy - 1..=cy + 1 {
                    for xx in cx - 1..=cx + 1 {
                        peak = peak.max(plane[yy * w + xx] as f64);
                    }
                }
                assert!(peak > 0.08 + 0.05, "no star at ({x}, {y}): peak {peak}");
                seeds.push(Seed {
                    x,
                    y,
                    peak,
                    flux: 2.0 * std::f64::consts::PI * 1.8 * 1.8 * peak,
                });
            }
        }
        seeds.sort_by(|a, b| b.peak.total_cmp(&a.peak));
        seeds
    }

    // --- Plan A Task 6a (F-1, the seeds): the matched filter, the mask, the field width ---

    fn working(data: &[f32]) -> Vec<f32> {
        data.iter().map(|v| v * ADU_SCALE).collect()
    }

    // ---- Task 8c: the surviving subjects' tests, on the one path (`fit_stars_at`, `correct_at_ring`, `measure_plane`) ----

    /// A raw ADU plane: the plane handed in is the working-unit plane the fits are made in.
    fn raw() -> Domain {
        Domain::RawAdu {
            clip: 65535.0,
            full_scale: 65535.0,
            gain_e_per_adu: None,
        }
    }

    fn raw_opts() -> FitStarsOptions<'static> {
        FitStarsOptions {
            domain: raw(),
            ..Default::default()
        }
    }

    /// The module's default measurement of a calibrated plane: the matched filter's list, no star limit in the way.
    fn mopts() -> MeasureOptions {
        MeasureOptions {
            pixel_noise: PixelNoise::Unknown,
            ..MeasureOptions::with_limit(1_000_000)
        }
    }

    /// An unseeded star brighter than the grid's, off the grid's far corner: it sets the plane's range (the aperture
    /// correction's clip screen: a fit whose amplitude tops the plane max less the sky is screened, and on a plane of
    /// equal stars every one of them does), 49 px from the nearest grid star, its wings nothing at that distance.
    fn range_star(grid: &[MoffatStar]) -> MoffatStar {
        MoffatStar {
            x: 445.0,
            y: 375.0,
            amp: 0.45,
            ..grid[0]
        }
    }

    /// The 480 x 400 noisy plane of `grid` and its range-setting star.
    fn grid_plane(grid: &[MoffatStar], noise_seed: u64) -> Vec<f32> {
        let mut field = grid.to_vec();
        field.push(range_star(grid));
        let mut data = moffat_field(480, 400, &field, 4.0, 0.05);
        crate::test_support::add_noise(&mut data, 0.002, noise_seed);
        data
    }

    #[test]
    fn ln_refit_takes_a_given_correction() {
        let stars = grid30(5.0);
        // F-5 round 4 (the fixture defect of STOP 1 on the no-verdict path): the clip screen's range is the plane max
        // less the sky median, which the 30 equal stars' wings lift, so every one of them fits above it and none
        // qualifies. One range-setting star (1.5x the grid amplitude, rendered, NOT seeded) sets the plane max; it sits
        // 140 px below the grid on a taller plane, outside every grid star's 12F disc and isolation radius.
        let mut field = stars.clone();
        field.push(MoffatStar {
            x: 240.0,
            y: 480.0,
            amp: 0.45,
            ..stars[0]
        });
        let data: Vec<f32> = moffat_field(480, 560, &field, 4.0, 0.05)
            .iter()
            .map(|v| v * ADU_SCALE)
            .collect();
        let own = fit_stars_at(&data, 480, 560, &seeds_of(&stars), &raw_opts(), None);
        let given = fit_stars_at(
            &data,
            480,
            560,
            &seeds_of(&stars),
            &FitStarsOptions {
                flux_correction: FluxCorrection::Given(1.0),
                ..raw_opts()
            },
            None,
        );
        assert_eq!(own.fits.len(), 30, "{:?}", own.refused);
        assert!(
            own.aperture_correction.unwrap() > 1.05,
            "{:?}",
            own.aperture_correction
        );
        assert!(
            (given.fits[0].signal * own.aperture_correction.unwrap() / own.fits[0].signal - 1.0)
                .abs()
                < 1e-9
        );
    }

    /// F-5 round 3 (owner ruling R6 / C6): a star at the top of the plane's range does not enter the aperture
    /// correction: the qualifying count and `c` equal those of the same call without its seed (the same plane; the ring
    /// width given, so every other fit is the same). Two stars of that kind. A clipped one (a flat-topped core at the
    /// plane max) is refused `Clipped` by the one fit before the screen is reached. An unclipped one brighter than all
    /// the rest is fitted, its fitted amplitude above the range its own plane gives (`plane max − sky median`: no full
    /// scale given, round 4): the clip screen takes it out.
    #[test]
    fn a_clipped_star_is_screened_out_of_the_aperture_correction_without_a_verdict() {
        let (w, h) = (480usize, 560usize);
        let stars = grid30(5.0);
        // Far below the grid (≥ 143 px from every grid star): its light, seed disc and isolation touch none of them.
        let at = |amp: f64| MoffatStar {
            x: 240.0,
            y: 480.0,
            amp,
            ..stars[0]
        };
        let opts = FitStarsOptions {
            ring_fwhm: Some(4.35),
            ..raw_opts()
        };
        for (amp, clip) in [(1.5, true), (0.45, false)] {
            let star = at(amp);
            let mut field = stars.clone();
            field.push(star);
            let data: Vec<f32> = moffat_field(w, h, &field, 4.0, 0.05)
                .iter()
                .map(|v| v.min(1.0) * ADU_SCALE)
                .collect();
            let mut with_seeds = seeds_of(&stars);
            with_seeds.push(Seed {
                x: star.x,
                y: star.y,
                peak: amp.min(1.0),
                flux: 1.0,
            });
            let with = fit_stars_at(&data, w, h, &with_seeds, &opts, None);
            let without = fit_stars_at(&data, w, h, &seeds_of(&stars), &opts, None);
            let fit = with
                .fits
                .iter()
                .find(|f| (f.x - star.x).hypot(f.y - star.y) < 1.0);
            if clip {
                // the one fit refuses a flat-topped core (its fitted amplitude is not positive: `Amp`), so it never
                // reaches the screen
                assert!(fit.is_none(), "the clipped star is refused: {:?}", with.refused);
                assert_eq!(with.refused.total(), 1, "{:?}", with.refused);
            } else {
                // The premise: the star is fitted, and its amplitude tops the range (plane max < 0.5, sky 0.05).
                let fit = fit.expect("the bright star is fitted");
                assert!(fit.amplitude > 0.4 * ADU_SCALE as f64, "amplitude {}", fit.amplitude);
            }
            assert_eq!(without.aperture_stars, 30, "amp {amp}");
            assert_eq!(with.aperture_stars, without.aperture_stars, "amp {amp}");
            let (cw, co) = (
                with.aperture_correction.unwrap(),
                without.aperture_correction.unwrap(),
            );
            assert!((cw / co - 1.0).abs() < 1e-9, "amp {amp}: c {cw} vs {co}");
        }
    }

    /// Ruling P3 (D2's full proposal): an `extended` seed stays a seed and is fitted, but leaves `c`'s qualifiers: a
    /// Gaussian blob of FWHM 3F (F = 4.35 px, `grid30(5.0)` at β 4) and peak 0.05 (25σ) sits ≈ 50 px from its four
    /// neighbours (outside `c`'s 6F isolation). The matched filter flags it; its accepted fit is not a 31st qualifier.
    /// (The frame figures count an extended voter as one since the one yardstick: only `c` is asserted.)
    #[test]
    fn an_extended_seed_leaves_cs_qualifiers() {
        use crate::test_support::{add_noise, gaussian_field};
        let stars = grid30(5.0);
        let plane = |blob: bool| {
            let mut field = stars.clone();
            field.push(range_star(&stars));
            let mut data = moffat_field(480, 400, &field, 4.0, 0.05);
            if blob {
                let f = 2.0 * 5.0 * (2f64.powf(0.25) - 1.0).sqrt();
                let g = gaussian_field(
                    480,
                    400,
                    &[(95.3, 94.8, 0.05)],
                    3.0 * f / 2.354_820_045,
                    0.0,
                );
                for (d, b) in data.iter_mut().zip(g) {
                    *d += b;
                }
            }
            add_noise(&mut data, 0.002, 35);
            measure_plane(&data, 480, 400, &mopts(), None)
        };
        let (base, m) = (plane(false), plane(true));
        assert_eq!(
            base.aperture_stars,
            Some(30),
            "premise: the 30 stars qualify without the blob"
        );
        assert_eq!(m.aperture_stars, Some(30), "the extended blob is not a qualifier");
        let blob = m
            .accepted()
            .find(|s| (s.fit.x - 95.3).abs() < 2.0 && (s.fit.y - 94.8).abs() < 2.0)
            .expect("the blob is seeded and fitted");
        assert!(blob.fit.flags.contains(StarFlags::EXTENDED), "{:?}", blob.fit.flags);
        assert_eq!(m.extended_seeds, 1);
    }

    /// Ruling Q4 (a pin): the plane's ONE background mesh changes no bit. Its background map is the same bytes with or
    /// without the noise map, on the whole plane and on a masked one; `N*` read against it is the noise model's own; and
    /// `measure_plane`'s seeds — the matched filter on the shared mesh — are exactly `seeds::detect`'s, which builds
    /// its own.
    #[test]
    fn one_background_mesh_per_plane_changes_no_bit() {
        use crate::analysis::background::estimate_background_mesh;
        let (data, w, h) = fixture_field(7, 1.0, 0.002);
        let scaled: Vec<f32> = data.iter().map(|v| v * ADU_SCALE).collect();
        let mask: Vec<bool> = (0..w * h).map(|i| (i % w) % 7 != 3).collect();
        let masked: Vec<f32> = scaled
            .iter()
            .zip(&mask)
            .map(|(&v, &k)| if k { v } else { f32::NAN })
            .collect();
        for (input, m) in [(&scaled, None), (&masked, Some(mask.as_slice()))] {
            let old =
                estimate_background_mesh(input, w, h, domain::BACKGROUND_MODEL_CELL_PX, false)
                    .background_map
                    .unwrap();
            let new = domain::background_mesh(&scaled, w, h, m, true);
            let map = new.background.as_deref().unwrap();
            assert!(old.iter().zip(map).all(|(a, b)| a.to_bits() == b.to_bits()));
            assert_eq!(new.noise.as_ref().map(Vec::len), Some(w * h));
        }
        let mesh = domain::background_mesh(&scaled, w, h, None, true);
        let (own, _) = domain::noise_model(&scaled, w, h, None);
        let (shared, _) = domain::noise_model_with(&scaled, w, h, Some(&mesh), None);
        assert_eq!(own, shared);
        let (seeds, _, _) = seeds::detect(
            &scaled,
            w,
            h,
            &own,
            DEFAULT_THRESHOLD,
            usize::MAX,
            None,
            None,
            PixelNoise::Unknown,
        );
        let m = measure_plane(&data, w, h, &mopts(), None);
        assert_eq!(m.noise, own);
        assert_eq!(m.stars.iter().map(|s| s.seed).collect::<Vec<_>>(), seeds);
        assert!(seeds.len() >= 140, "{}", seeds.len());
    }

    /// Ruling Q4 / D-1 (recorded, not reverted): on a MASKED plane `N*` reads the masked mesh — an absent pixel (a
    /// colour plane's other-colour CFA site, Plan C) is not sky, so the model `L` the residual `L − v` is taken
    /// against must not average it in. This pins that defined value: `measure_plane`'s `N*` with a mask is
    /// `noise_model_with` against the mesh built over the present pixels, bit for bit, and (`M*` and `N*` both
    /// being read from the same sample) the unmasked mesh's value is a different number on this fixture.
    #[test]
    fn on_a_masked_plane_n_star_reads_the_masked_mesh() {
        let (data, w, h) = fixture_field(7, 1.0, 0.002);
        let mask: Vec<bool> = (0..w * h).map(|i| (i % w) % 7 != 3).collect();
        let scaled: Vec<f32> = data.iter().map(|v| v * ADU_SCALE).collect();
        let masked_mesh = domain::background_mesh(&scaled, w, h, Some(&mask), true);
        let (want, _) = domain::noise_model_with(&scaled, w, h, Some(&masked_mesh), None);
        let (unmasked, _) = domain::noise_model(&scaled, w, h, None);
        let m = measure_plane(
            &data,
            w,
            h,
            &MeasureOptions {
                mask: Some(mask),
                ..mopts()
            },
            None,
        );
        assert_eq!(m.noise, want);
        assert_ne!(
            m.noise.n_star.to_bits(),
            unmasked.n_star.to_bits(),
            "the masked mesh moved N* on this fixture"
        );
    }

    /// F-0 (ruling F13): every seed has exactly one outcome, and asking twice moves no number.
    #[test]
    fn every_seed_has_exactly_one_outcome_and_the_numbers_do_not_move() {
        let (data, w, h) = fixture_field(7, 1.0, 0.002);
        let seeds = test_seeds_of(&data, w, h); // the 150 star centres as seeds (peak/flux from the fixture's amplitudes)
        let first = fit_stars_at(&data, w, h, &seeds, &FitStarsOptions::default(), None);
        let m = fit_stars_at(&data, w, h, &seeds, &FitStarsOptions::default(), None);
        assert_eq!(m.seeds, seeds.len());
        assert_eq!(m.refused.accounted(m.fits.len()), seeds.len());
        assert_eq!(
            m.refused.not_selected + m.refused.trimmed,
            0,
            "a given list has no budget outcomes"
        );
        let mut of_seed = m.fit_seeds.clone();
        of_seed.sort_unstable();
        of_seed.dedup();
        assert_eq!(of_seed.len(), m.fits.len(), "each fit is of its own seed");
        assert!(m.fits.len() >= 140, "{} of {}: {:?}", m.fits.len(), seeds.len(), m.refused);
        assert_eq!(format!("{:?}", m.fits), format!("{:?}", first.fits), "a second call moves no number");
        // the measure path accounts for every seed it found as well: one outcome each
        let pm = measure_plane(&data, w, h, &mopts(), None);
        assert_eq!(pm.refused.accounted(pm.accepted().count()), pm.seeds);
        assert_eq!(pm.stars.len(), pm.seeds);
    }

    #[test]
    fn edge_seed_is_refused_outside_image_with_its_reason() {
        let star = MoffatStar {
            x: 2.0,
            y: 30.0,
            amp: 0.3,
            alpha_x: 3.0,
            alpha_y: 3.0,
            theta: 0.0,
        };
        let mut data = moffat_field(64, 64, &[star], 4.0, 0.05);
        crate::test_support::add_noise(&mut data, 0.002, 3);
        let seed = Seed {
            x: 2.0,
            y: 30.0,
            peak: 0.3,
            flux: 5.0,
        };
        let m = fit_stars_at(&data, 64, 64, &[seed], &FitStarsOptions::default(), None);
        assert_eq!(m.refused.total(), 1, "{:?}", m.refused);
        assert_eq!(m.refused.by_reason.get(&RefusalReason::Border), Some(&1), "{:?}", m.refused);
        assert!(m.fits.is_empty());
    }

    #[test]
    fn starless_plane_has_no_outcomes_and_no_panic() {
        let data = vec![0.05f32; 128 * 128];
        let m = fit_stars_at(&data, 128, 128, &[], &FitStarsOptions::default(), None);
        assert!(m.fits.is_empty() && m.fit_seeds.is_empty() && m.refused.total() == 0);
        assert_eq!(m.seeds, 0);
        let pm = measure_plane(&data, 128, 128, &mopts(), None);
        assert!(pm.stars.is_empty() && pm.refused.total() == 0);
        assert_eq!(pm.frame.fwhm_px, None);
    }

    /// No stars, nothing fitted: the frame figures are `None`, and the noise and sky are still measured.
    #[test]
    fn no_seeds_fit_nothing_and_still_measure_the_noise_and_the_sky() {
        let mut data = vec![0.08f32; 256 * 256];
        crate::test_support::add_noise(&mut data, 0.002, 3);
        let m = measure_plane(&data, 256, 256, &mopts(), None);
        assert!(m.stars.is_empty());
        assert_eq!(m.seeds, 0);
        assert_eq!((m.frame.fwhm_px, m.frame.eccentricity), (None, None));
        assert_eq!((m.frame.voters, m.frame.flux_median), (0, None));
        assert_eq!(m.noise.source, NoiseSource::Mrs);
        assert!((m.noise.sigma / ADU_SCALE as f64 - 0.002).abs() < 0.1 * 0.002);
        assert!(
            (m.sky.median - 0.08).abs() < 0.001,
            "median {}",
            m.sky.median
        );
    }

    #[test]
    fn nan_border_seeds_nothing_on_the_border_and_fits_every_interior_star() {
        use crate::test_support::nan_border_field;
        let data = nan_border_field(240, 240, 6, true); // 40 Gaussian stars at FWHM 3.5, a 6-px NaN border
        let scaled = working(&data);
        let (noise, _) = domain::noise_model(&scaled, 240, 240, None);
        let (seeds, _, _) = seeds::detect(
            &scaled,
            240,
            240,
            &noise,
            DEFAULT_THRESHOLD,
            24576,
            None,
            None,
            PixelNoise::White,
        );
        assert_eq!(seeds.len(), 40);
        assert!(
            seeds.iter().all(|s| s.x >= 14.0 && s.y >= 14.0),
            "no seed within 8 px of the border"
        );
        // a given list is fitted as asked: every one of the 40 interior stars is accepted
        let out = fit_stars_at(&data, 240, 240, &seeds, &FitStarsOptions::default(), None);
        assert_eq!(out.fits.len(), 40, "{:?}", out.refused);
        // the measure path screens the faint seeds out (`Unfitted`) and accounts for every one
        let m = measure_plane(&data, 240, 240, &mopts(), None);
        assert_eq!(m.seeds, 40);
        assert_eq!(m.refused.accounted(m.accepted().count()), 40, "{:?}", m.refused);
        assert!(m.accepted().count() >= 30, "{:?}", m.refused);
    }

    #[test]
    fn refused_noise_estimate_seeds_nothing_and_warns() {
        let data = vec![0.05f32; 256 * 256]; // a constant plane: MRS at its floor, no residuals
        let m = measure_plane(&data, 256, 256, &mopts(), None);
        assert_eq!(m.noise.source, NoiseSource::None);
        assert_eq!(m.seeds, 0);
        assert!(m.stars.is_empty());
    }

    #[test]
    fn given_seeds_get_a_field_width_from_the_halfmax_profile() {
        use crate::test_support::{moffat_field, MoffatStar};
        // PA-17: Moffat-4 at FWHM 5 (α = 5/(2√(2^{1/4} − 1)) = 5.748) reads +1.8 % noiseless; the bar is the estimator's own 10 %
        let stars: Vec<MoffatStar> = (0..30)
            .map(|i| MoffatStar {
                x: 40.0 + (i % 6) as f64 * 60.0,
                y: 40.0 + (i / 6) as f64 * 60.0,
                amp: 0.3,
                alpha_x: 5.748,
                alpha_y: 5.748,
                theta: 0.0,
            })
            .collect();
        let mut data = moffat_field(400, 340, &stars, 4.0, 0.05);
        crate::test_support::add_noise(&mut data, 0.006, 1); // peak SNR 50
        let seeds: Vec<Seed> = stars
            .iter()
            .map(|s| Seed {
                x: s.x,
                y: s.y,
                peak: s.amp,
                flux: 1.0,
            })
            .collect();
        let fw = seeds::field_width_of(&working(&data), 400, 340, &seeds, None);
        assert_eq!(fw.from_stars, 30);
        assert!((fw.fwhm_px / 5.0 - 1.0).abs() < 0.10, "{fw:?}");
    }

    /// Athenaeum issue #46: given_seeds_get_a_field_width_from_the_halfmax_profile. `fit_stars_at` on given seeds
    /// reads the field width from those seeds' half-maximum profile: its `field_fwhm` is the width
    /// [`seeds::field_width_of`] reads on the same seeds (the 30-star scene of the test above, FWHM 5).
    #[test]
    fn fit_stars_at_on_given_seeds_takes_the_field_width_of_their_halfmax_profile() {
        let stars: Vec<MoffatStar> = (0..30)
            .map(|i| MoffatStar {
                x: 40.0 + (i % 6) as f64 * 60.0,
                y: 40.0 + (i / 6) as f64 * 60.0,
                amp: 0.3,
                alpha_x: 5.748,
                alpha_y: 5.748,
                theta: 0.0,
            })
            .collect();
        let mut data = moffat_field(400, 340, &stars, 4.0, 0.05);
        crate::test_support::add_noise(&mut data, 0.006, 1);
        let seeds = seeds_of(&stars);
        let fw = seeds::field_width_of(&working(&data), 400, 340, &seeds, None);
        assert_eq!(fw.from_stars, 30);
        let out = fit_stars_at(&data, 400, 340, &seeds, &FitStarsOptions::default(), None);
        assert!((out.field_fwhm - fw.fwhm_px).abs() < 1e-9, "fit_stars_at {} against the profile's {}", out.field_fwhm, fw.fwhm_px);
        assert!((out.field_fwhm / 5.0 - 1.0).abs() < 0.10, "{}", out.field_fwhm);
        // a width the caller gives wins: the ring width is the caller's, never the profile's
        let given = fit_stars_at(&data, 400, 340, &seeds, &FitStarsOptions { ring_fwhm: Some(7.0), ..FitStarsOptions::default() }, None);
        assert_eq!(given.field_fwhm, 7.0);
    }

    /// A masked pixel is absent from the detection and from the fit: hot garbage (+10^4 ADU on about one masked pixel in
    /// fifty: the plane's MRS noise reads masked pixels too, so the garbage is kept sparse enough that its estimate moves 2 %) moves no fit of the masked checkerboard plane beyond the noise
    /// model's own wobble, where the same garbage without the mask ruins the fits; the checkerboard-masked plane still
    /// finds and fits its stars. (The plane's noise model and sky read the plane as it is: ruling Q4.)
    #[test]
    fn pixel_mask_excludes_masked_pixels_from_detection_and_fit() {
        let (data, w, h) = fixture_field(7, 1.0, 0.002);
        let mask: Vec<bool> = (0..w * h).map(|i| (i % w + i / w) % 2 == 0).collect(); // a checkerboard
        let scaled = working(&data);
        let (noise, _) = domain::noise_model(&scaled, w, h, None);
        let (seeds, _, _) = seeds::detect(
            &scaled,
            w,
            h,
            &noise,
            DEFAULT_THRESHOLD,
            24576,
            Some(&mask),
            None,
            PixelNoise::White,
        );
        assert!(seeds.len() >= 140, "{}", seeds.len());
        let opts = FitStarsOptions {
            mask: Some(mask.clone()),
            ..raw_opts()
        };
        let clean = fit_stars_at(&scaled, w, h, &seeds, &opts, None);
        assert!(clean.fits.len() >= 140, "{} of {}", clean.fits.len(), seeds.len());
        let garbage: Vec<f32> = scaled
            .iter()
            .enumerate()
            .map(|(i, &v)| if !mask[i] && i % 51 == 0 { v + 1.0e4 } else { v })
            .collect();
        let other = fit_stars_at(&garbage, w, h, &seeds, &opts, None);
        assert_eq!(other.fits.len(), clean.fits.len());
        for (a, b) in clean.fits.iter().zip(&other.fits) {
            assert!(
                (a.x - b.x).abs() < 1e-2 && (a.y - b.y).abs() < 1e-2,
                "a masked pixel moved a centre: ({}, {}) vs ({}, {})",
                a.x,
                a.y,
                b.x,
                b.y
            );
            assert!(
                (a.fwhm_x / b.fwhm_x - 1.0).abs() < 1e-2 && (a.amplitude / b.amplitude - 1.0).abs() < 1e-2,
                "a masked pixel moved a width: {} vs {}",
                a.fwhm_x,
                b.fwhm_x
            );
        }
        // the premise: the same garbage, unmasked, is read
        let open = fit_stars_at(&garbage, w, h, &seeds, &raw_opts(), None);
        let moved = clean
            .fit_seeds
            .iter()
            .zip(&clean.fits)
            .filter(|(i, a)| {
                open.fit_seeds
                    .iter()
                    .position(|j| j == *i)
                    .map_or(true, |k| (open.fits[k].fwhm_x / a.fwhm_x - 1.0).abs() > 0.01)
            })
            .count();
        assert!(moved * 4 > clean.fits.len(), "{moved} of {} fits moved unmasked", clean.fits.len());
    }

    /// Task 10b A2b truth test 2 (rulings A2-2, A2-3): the stars of a field whose widths spread about the field width are
    /// point sources. [`crate::test_support::width_spread_field_beta`] - 600 Moffat stars, FWHM N(3.0, 0.24) px, peak
    /// SNR 20-2000, the field of truth test 1 without its events - at β 1.5, 2.0 and 2.5, the product's range. Bar at
    /// EACH β: stars flagged extended <= the Q7 allowance at p = 0.001 (the one-sided 97.7 % binomial quantile of
    /// Binomial(600, max(0.001, 1/600)): 3). A bound at the field width (A3, through A2) flags the bright half that
    /// reads broader than the mode (32 of 600 at β 1.5, 5 at β 2.0).
    #[test]
    fn stars_whose_widths_spread_around_the_field_width_are_not_flagged() {
        use crate::test_support::{add_noise, width_spread_field_beta};
        let (w, h) = (2048usize, 2048usize);
        for beta in [1.5, 2.0, 2.5] {
            let (mut data, stars, sigma) = width_spread_field_beta(beta);
            add_noise(&mut data, sigma as f32, 102);
            let m = measure_plane(&data, w, h, &mopts(), None);
            let det = m.detection.as_ref().expect("the matched filter ran");
            let is_star = |s: &Seed| stars.iter().any(|t| (t.x - s.x).hypot(t.y - s.y) < 2.0);
            let found = m.stars.iter().filter(|o| is_star(&o.seed)).count();
            assert!(
                found >= 590,
                "beta {beta}: premise: the stars are seeded ({found} of 600)"
            );
            let flagged = m
                .stars
                .iter()
                .zip(&det.extended)
                .filter(|&(o, &e)| e && is_star(&o.seed))
                .count();
            assert!(
                flagged <= 3,
                "beta {beta}: {flagged} of {found} stars flagged extended (Q7 allowance 3); envelope {:?}",
                det.envelope
            );
        }
    }

    /// Task 10b A2b truth test 3 (ruling A2-2), a GUARD: a small field's β is read within 10 %. Two 2048² fields of 3 000
    /// Moffat stars, β 2.0 and β 3.0, FWHM N(2.0, 0.22) px (F ≈ 2.0), peak SNR log-uniform in [20, 3000]. Bar: the frame's
    /// β, the voters' median of the one fit's free β, |β − truth| ≤ 0.10·truth. (The sample's own clamp count is gone with
    /// the sample: every voter's β is a fit of record, the frame β a median of them.)
    #[test]
    fn small_field_beta_is_read_within_ten_percent() {
        use crate::test_support::{add_noise, spread_moffat_field};
        let (w, h, sigma) = (2048usize, 2048usize, 0.0003f64);
        for (truth, seed) in [(2.0f64, 201u64), (3.0, 211)] {
            let (mut data, _) = spread_moffat_field(
                (w, h),
                3000,
                (2.0, 0.22),
                truth,
                sigma,
                (20.0, 3000.0),
                (16.0, 30.0),
                0.05,
                seed,
            );
            add_noise(&mut data, sigma as f32, seed + 1);
            let m = measure_plane(&data, w, h, &mopts(), None);
            assert!(m.frame.voters >= 8, "β {truth}: voters {}", m.frame.voters);
            let beta = m.frame.beta.expect("voters have a β");
            assert!(
                (beta - truth).abs() <= 0.10 * truth,
                "β {truth}: read {beta} ({} voters)",
                m.frame.voters
            );
        }
    }

    /// 70 stars of one integrated Moffat profile (10 x 7, off-grid centres, amplitudes 0.2-0.4 on a 0.05 sky), every pixel
    /// integrated over 15 x 15 sub-samples, spaced so no star's rendered window reaches another's, with white noise
    /// `sigma`: the plane and its size.
    fn integrated_moffat_stars(fwhm: f64, beta: f64, sigma: f32, seed: u64) -> (Vec<f32>, usize, usize) {
        use crate::test_support::{add_noise, integrated_field, IntegratedProfile};
        let reach = (6.0 * fwhm).max(6.0) + 2.0;
        let spacing = (2.0 * reach).ceil() + 2.0;
        let margin = reach.ceil() + 2.0;
        let (w, h) = (
            (2.0 * margin + 9.0 * spacing + 2.0) as usize,
            (2.0 * margin + 6.0 * spacing + 2.0) as usize,
        );
        let stars: Vec<(f64, f64, f64)> = (0..70)
            .map(|i| {
                let (fx, fy) = ((i as f64 * 0.618_034) % 1.0, (i as f64 * 0.414_214) % 1.0);
                (
                    margin + (i % 10) as f64 * spacing + fx,
                    margin + (i / 10) as f64 * spacing + fy,
                    0.2 + 0.05 * (i % 5) as f64,
                )
            })
            .collect();
        let mut data = integrated_field(w, h, &stars, IntegratedProfile::Moffat { fwhm, beta }, 15, 0.05);
        add_noise(&mut data, sigma, seed);
        (data, w, h)
    }

    /// The frame β of `measure_plane` on pixel-integrated Moffat stars of the truth `beta`, FWHM 1.2, 1.6, 2.0, 2.6, 3.5, 5.0
    /// and 8.0 px (white noise 0.0001 on a 0.05 sky, a fixed seed per rung: the stars are high-SNR voters, so the figure is
    /// the model's own and not the noise's): the median of the shape voters' own fitted β reads the truth within 1 %.
    fn frame_beta_reads_the_truth_on_integrated_moffat_stars(beta: f64) {
        for (k, fwhm) in [1.2f64, 1.6, 2.0, 2.6, 3.5, 5.0, 8.0].into_iter().enumerate() {
            let (data, w, h) = integrated_moffat_stars(fwhm, beta, 0.0001, 301 + k as u64);
            let m = measure_plane(&data, w, h, &mopts(), None);
            assert!(m.frame.voters >= 10, "m{beta} F {fwhm}: voters {}", m.frame.voters);
            let got = m.frame.beta.expect("the voters have a β");
            let err = got / beta - 1.0;
            assert!(
                err.abs() < 0.01,
                "m{beta} F {fwhm}: frame β {got} vs {beta} ({:+.3} %, {} voters)",
                100.0 * err,
                m.frame.voters
            );
        }
    }

    /// Athenaeum issue #46: `frame_beta_is_the_truth_on_integrated_moffat_2_5_stars`. Bar: 1 % at every FWHM.
    #[test]
    fn frame_beta_is_the_truth_on_integrated_moffat_2_5_stars_through_measure_plane() {
        frame_beta_reads_the_truth_on_integrated_moffat_stars(2.5);
    }

    /// Athenaeum issue #46: `frame_beta_is_the_truth_on_integrated_moffat_4_stars`. Bar: 1 % at every FWHM.
    #[test]
    fn frame_beta_is_the_truth_on_integrated_moffat_4_stars_through_measure_plane() {
        frame_beta_reads_the_truth_on_integrated_moffat_stars(4.0);
    }

    /// Elongated stars (eccentricity 0.7, the lab's most elongated `shape` family, and a G 0003-like 0.65 field) are
    /// stars: none refused for their shape, all 120 kept.
    #[test]
    fn elongated_stars_are_measured_as_is_with_no_verdict() {
        use crate::test_support::add_noise;
        let (ax, ay) = (
            2.6 / 0.714 / (2.0 * (2f64.powf(0.25) - 1.0).sqrt()),
            2.6 / (2.0 * (2f64.powf(0.25) - 1.0).sqrt()),
        );
        let stars: Vec<MoffatStar> = (0..120)
            .map(|i| MoffatStar {
                x: 30.0 + 40.0 * (i % 12) as f64,
                y: 30.0 + 40.0 * (i / 12) as f64,
                amp: 0.2,
                alpha_x: ax,
                alpha_y: ay,
                theta: 0.5,
            })
            .collect();
        let mut data = moffat_field(500, 420, &stars, 4.0, 0.05);
        add_noise(&mut data, 0.002, 43);
        let m = fit_stars_at(&data, 500, 420, &seeds_of(&stars), &FitStarsOptions::default(), None);
        // None is refused, for its shape or for its window: all 120 kept.
        assert_eq!(m.fits.len(), 120, "{} of 120: {:?}", m.fits.len(), m.refused);
        assert!(m.refused.by_reason.is_empty(), "{:?}", m.refused);
    }

    fn blends(m: &FitOutcome) -> usize {
        m.refused
            .by_reason
            .get(&RefusalReason::Blend)
            .copied()
            .unwrap_or(0)
    }

    /// The fits of `m` within `half_x` px of `cx` and 4 px of the pair's row (y = 65).
    fn fits_in_window(m: &FitOutcome, cx: f64, half_x: f64) -> Vec<&StarFit> {
        m.fits.iter().filter(|f| (f.x - cx).abs() < half_x && (f.y - 65.0).abs() < 4.0).collect()
    }

    /// The pair keeps exactly one fit, and it sits ON one of the pair's two stars (within `tol` px of `x` in `stars`, 1 px of
    /// the row y = 65), not between them: a merged fit would pass a bare count. Returns the kept fit's x.
    fn assert_one_of_the_pair_is_kept(
        m: &FitOutcome,
        window: (f64, f64),
        stars: &[f64],
        tol: f64,
    ) -> f64 {
        let kept: Vec<&StarFit> = m
            .fits
            .iter()
            .filter(|f| (f.x - window.0).abs() < window.1 && (f.y - 65.0).abs() < 4.0)
            .collect();
        assert_eq!(kept.len(), 1, "{:?}", m.refused);
        let near = stars.iter().map(|s| (kept[0].x - s).abs()).fold(f64::MAX, f64::min);
        assert!(
            near < tol && (kept[0].y - 65.0).abs() < 1.0,
            "the kept fit is at ({}, {}), not on a star of the pair {stars:?}",
            kept[0].x,
            kept[0].y
        );
        kept[0].x
    }

    /// Plan D D3 (PD-10): the stacking measure does not keep both stars of a close pair as two clean fits. One plane with a
    /// close pair (a bright star and a companion of a fifth of its amplitude 1.0 F out, both seeded), handed to the one fit
    /// (`fit_stars_at`, which every caller runs): the companion is refused and the bright star kept (its fit within 1 px of
    /// (115, 65), not a merged fit between the two). The reason is the fit's own, `CentreMoved` (the companion's centre
    /// walks to the bright star), not `Blend`: `fit_one` refuses `Blend` only when another seed lies inside the fit's own
    /// half-maximum ellipse. The resolved-pair rule at 1.5 F (`the_stacking_measure_refuses_a_resolved_blend`, one of the
    /// two refused `Blend`) is ported through `measure_plane`: the one fit accepts both stars of that pair when it is
    /// handed both seeds (`ln_refits_still_fit_without_the_blend_refusal`, finding 4 of the report).
    #[test]
    fn the_one_fit_refuses_the_companion_of_a_close_pair() {
        let (stars, data) = blend_pair_field(1.0, 0.2);
        let m = fit_stars_at(&data, 340, 300, &seeds_of(&stars), &FitStarsOptions::default(), None);
        assert_eq!(m.refused.total(), 1, "{:?}", m.refused);
        assert_eq!(m.fits.len(), 31, "the companion is refused");
        let kept = assert_one_of_the_pair_is_kept(&m, (117.0, 4.5), &[115.0], 1.0);
        assert!(kept < 116.0, "the bright star's, not the companion's: {kept}");
        assert_eq!(m.refused.accounted(m.fits.len()), m.seeds);
    }

    /// Plan D D3 (PD-10): the stacking measure does not keep a resolved pair as two clean stars. A bright star and a
    /// companion of 0.7 its amplitude 1.5 F out, both in the plane, measured by `measure_plane` (its own detection):
    /// the plane never yields two voters for the pair (the detector merges the two into one seed, or the one fit refuses
    /// one), the thirty field stars are untouched, and the F-0 identity holds. (`fit_stars_at` on the two given seeds
    /// fits both: `ln_refits_still_fit_without_the_blend_refusal`.)
    #[test]
    fn the_stacking_measure_refuses_a_resolved_blend() {
        let (stars, data) = blend_pair_field(1.5, 0.7);
        let m = measure_plane(&data, 340, 300, &mopts(), None);
        let in_pair = |s: &&plane::SeedOutcome| (s.seed.x - 118.0).abs() < 8.0 && (s.seed.y - 65.0).abs() < 4.0;
        let pair: Vec<&plane::SeedOutcome> = m.stars.iter().filter(in_pair).collect();
        let clean = pair.iter().filter(|s| s.reason.is_none() && s.fit.flags.voter()).count();
        assert!(clean <= 1, "two clean voters for a resolved pair: {:?}", pair.iter().map(|s| (s.seed.x, s.reason)).collect::<Vec<_>>());
        assert!(!pair.is_empty(), "the pair is detected");
        // the thirty field stars: each detected once and accepted at its true centre
        for t in &stars[..30] {
            let near: Vec<&plane::SeedOutcome> =
                m.stars.iter().filter(|s| (s.seed.x - t.x).abs() < 1.5 && (s.seed.y - t.y).abs() < 1.5).collect();
            assert_eq!(near.len(), 1, "star at ({}, {})", t.x, t.y);
            assert!(near[0].reason.is_none(), "star at ({}, {}): {:?}", t.x, t.y, near[0].reason);
        }
        let accepted = m.stars.iter().filter(|s| s.reason.is_none()).count();
        assert_eq!(m.refused.accounted(accepted), m.seeds);
    }

    /// Plan D D3 (PD-10): LN's refits and every `fit_stars_at` caller fit a resolved pair as two stars and never run the
    /// list's blend rule: the 1.5 F pair, handed to `fit_stars_at` as two seeds, gives both fits, no `Blend` and no
    /// refused centre. (The old test's discriminating arm, the rule on the same call refusing one of the two, is not
    /// ported: the one fit resolves this pair, each fit's contour holds only its own seed, so the rule has nothing to
    /// refuse; finding 4 of the report. The rule's own firing is `fit::tests::blend`.)
    #[test]
    fn ln_refits_still_fit_without_the_blend_refusal() {
        let (stars, data) = blend_pair_field(1.5, 0.7);
        let seeds = seeds_of(&stars);
        let out = fit_stars_at(&data, 340, 300, &seeds, &FitStarsOptions::default(), None);
        assert_eq!(blends(&out), 0, "{:?}", out.refused);
        assert_eq!(out.fits.len(), 32, "both stars of the pair are fitted: {:?}", out.refused);
        assert!(out.blend_refused.is_empty(), "{:?}", out.blend_refused);
        let pair = fits_in_window(&out, 118.0, 8.0);
        assert_eq!(pair.len(), 2, "{:?}", out.refused);
    }

    /// Plan D D3 (PD-36): a plane with no Blend carries no `BLEND_NEIGHBOUR` (the fit sets none: the bit is the stacking
    /// adapter's, `mark_blend_neighbours`, pinned in `fit`). Thirty isolated stars.
    #[test]
    fn a_plane_with_no_blend_carries_no_blend_neighbour() {
        let alpha = 4.0 / (2.0 * (2f64.powf(0.25) - 1.0).sqrt());
        let grid = grid30(alpha);
        let mut data = moffat_field(480, 400, &grid, 4.0, 0.05);
        crate::test_support::add_noise(&mut data, 0.002, 8);
        let m = fit_stars_at(&data, 480, 400, &seeds_of(&grid), &FitStarsOptions::default(), None);
        assert_eq!(blends(&m), 0, "{:?}", m.refused);
        assert!(m.fits.len() >= 25, "premise: {} stars", m.fits.len());
        assert!(m.fits.iter().all(|f| f.flags.bits() & StarFlags::BLEND_NEIGHBOUR.bits() == 0));
    }

    /// Rulings B2, B4: every accepted fit carries B_i (R6's ring) and σ_i. Flat sky 0.05, noise 0.002, β 4, FWHM 4.35:
    /// the ring 43.5–52.2 px holds ≈ 2615 pixels; B_i within 4 SE of the sky, σ_i within 6 % (4 SE) of the noise.
    #[test]
    fn every_accepted_fit_carries_its_ring_sky_and_noise() {
        use crate::test_support::add_noise;
        let stars = grid30(5.0);
        let mut data = moffat_field(480, 400, &stars, 4.0, 0.05);
        add_noise(&mut data, 0.002, 31);
        let m = fit_stars_at(&data, 480, 400, &seeds_of(&stars), &FitStarsOptions::default(), None);
        assert_eq!(m.fits.len(), 30, "{:?}", m.refused);
        let (sky, noise) = (0.05 * ADU_SCALE as f64, 0.002 * ADU_SCALE as f64);
        let f = m.ring_fwhm.unwrap();
        let full = std::f64::consts::PI * ((12.0 * f).powi(2) - (10.0 * f).powi(2));
        for s in &m.fits {
            let n = s.sky_ring_n as f64;
            assert!(n > 0.97 * full && n < 1.03 * full, "{n} of {full}");
            assert!(
                (s.sky_ring - sky).abs() < 4.0 * noise / n.sqrt(),
                "B_i {} vs {sky}",
                s.sky_ring
            );
            assert!(
                (s.sky_ring_sigma / noise - 1.0).abs() < 0.06,
                "σ_i {} vs {noise}",
                s.sky_ring_sigma
            );
            assert_eq!(s.sky_offset(), s.background - s.sky_ring);
        }
        assert_eq!(m.ring_sky_missing, 0);
    }

    /// Ruling B2: `c` reads each qualifier's stored B_i — recomputed here from the stored fields and the plane alone, it
    /// is the plane's `c`. The replica's growth rule: every pixel whose CENTRE lies within 5F of the fit's centre, the
    /// value in f32 working units (`v * ADU_SCALE`, the module's conversion) widened to f64, minus B_i, summed in
    /// row-major order. The tolerance 1e-6 covers a different summation order; if the product's rule differs in the
    /// disc or the units, the replica copies the product's rule — the tolerance is never widened.
    #[test]
    fn aperture_correction_is_the_growth_over_the_stored_ring_sky() {
        let stars = grid30(5.0);
        let data = grid_plane(&stars, 32);
        let m = fit_stars_at(&data, 480, 400, &seeds_of(&stars), &FitStarsOptions::default(), None);
        assert_eq!(m.aperture_stars, 30);
        let (f, w) = (m.ring_fwhm.unwrap(), 480usize);
        let r2 = (5.0 * f).powi(2);
        let c = median(m.fits.iter().map(|s| {
            let growth: f64 = (0..400 * w)
                .filter(|&i| ((i % w) as f64 - s.x).powi(2) + ((i / w) as f64 - s.y).powi(2) <= r2)
                .map(|i| (data[i] * ADU_SCALE) as f64 - s.sky_ring)
                .sum();
            growth / model_flux_in_fwtm(s)
        }));
        assert!(
            (c / m.aperture_correction.unwrap() - 1.0).abs() < 1e-6,
            "{c} vs {:?}",
            m.aperture_correction
        );
    }

    /// B_i is every accepted star's (its present ring pixels); `c`'s qualifier rule stays `c`'s: a star whose 12F disc
    /// leaves the plane has a B_i over its partial ring and is not a qualifier.
    #[test]
    fn an_edge_star_has_a_ring_sky_but_does_not_qualify_for_c() {
        let mut stars = grid30(5.0);
        stars.push(MoffatStar {
            x: 20.0,
            y: 25.0,
            ..stars[0]
        });
        let data = grid_plane(&stars, 33);
        let m = fit_stars_at(&data, 480, 400, &seeds_of(&stars), &FitStarsOptions::default(), None);
        assert_eq!(m.fits.len(), 31, "{:?}", m.refused);
        let edge = m
            .fits
            .iter()
            .find(|s| (s.x - 20.0).abs() < 1.0 && (s.y - 25.0).abs() < 1.0)
            .unwrap();
        let f = m.ring_fwhm.unwrap();
        let full = std::f64::consts::PI * ((12.0 * f).powi(2) - (10.0 * f).powi(2));
        let n = edge.sky_ring_n as f64;
        assert!(n >= 8.0 && n < 0.75 * full, "{n} of {full}");
        assert!(
            (edge.sky_ring - 0.05 * ADU_SCALE as f64).abs()
                < 4.0 * 0.002 * ADU_SCALE as f64 / n.sqrt()
        );
        assert_eq!(m.aperture_stars, 30, "the edge star is not a qualifier");
    }

    /// Ruling B3's arm: a given ring width sets every ring (and `c`'s growth radius); at F 4 the ring 40–48 px holds
    /// ≈ 2212 pixels, while the plane's own F 2.61 gives ≈ 940.
    #[test]
    fn a_given_ring_width_sets_every_ring() {
        let stars = grid30(3.0);
        let unit = grid_plane(&stars, 34);
        let data: Vec<f32> = unit.iter().map(|v| v * ADU_SCALE).collect();
        let own = fit_stars_at(&data, 480, 400, &seeds_of(&stars), &raw_opts(), None);
        let common = fit_stars_at(
            &data,
            480,
            400,
            &seeds_of(&stars),
            &FitStarsOptions {
                ring_fwhm: Some(4.0),
                ..raw_opts()
            },
            None,
        );
        let ring = std::f64::consts::PI * (48.0f64.powi(2) - 40.0f64.powi(2));
        assert!(common.fits.len() >= 25 && own.fits.len() >= 25);
        assert!(common
            .fits
            .iter()
            .all(|f| (f.sky_ring_n as f64 / ring - 1.0).abs() < 0.03));
        assert!(own.fits.iter().all(|f| (f.sky_ring_n as f64) < 0.5 * ring));
        assert!(own.aperture_correction.is_some() && common.aperture_correction.is_some());
    }

    /// Task 10b, ruling B3's arm without a second fit: [`correct_at_ring`] after a fit at the plane's own ring width is,
    /// bit for bit, the fit call handed that ring width — every fit (its ring sky and its signal), `c`, its qualifiers
    /// and the missing rings.
    #[test]
    fn correcting_at_a_ring_width_after_the_fit_is_the_fit_at_that_width() {
        let stars = grid30(3.0);
        let unit = grid_plane(&stars, 35);
        let data: Vec<f32> = unit.iter().map(|v| v * ADU_SCALE).collect();
        let seeds = seeds_of(&stars);
        // The gain is given: `correct_at_ring` reads `opts.gain_e_per_working_adu` as it is, while the fit call falls back
        // to the frame's own gain when none is given, so only a given gain makes the two the same call.
        let opts = FitStarsOptions {
            gain_e_per_working_adu: Some(1.0),
            ..raw_opts()
        };
        let mut own = fit_stars_at(&data, 480, 400, &seeds, &opts, None);
        let at = fit_stars_at(
            &data,
            480,
            400,
            &seeds,
            &FitStarsOptions {
                ring_fwhm: Some(4.0),
                ..opts.clone()
            },
            None,
        );
        assert_ne!(own.aperture_correction, at.aperture_correction);
        correct_at_ring(&data, 480, 400, &seeds, &mut own, 4.0, &opts, None);
        assert_eq!(format!("{:?}", own.fits), format!("{:?}", at.fits));
        assert_eq!(
            (
                own.aperture_correction,
                own.aperture_stars,
                own.ring_sky_missing
            ),
            (
                at.aperture_correction,
                at.aperture_stars,
                at.ring_sky_missing
            )
        );
    }

    /// Task 8x (review 8, finding 1): ONE unit system at the entry. LN hands a native [0, 1] plane with
    /// `Domain::Calibrated` and `full_scale` 1.0; the call converts the plane and `full_scale` together, so the clip
    /// screen's range is the plane's (about 0.4), not `1.0 − sky` in mixed units (about −3 000): `c` is measured and
    /// applied. Then [`correct_at_ring`] on the same native plane and options reads the same figures: with no gain given
    /// it reads the frame's own, as the fit call did, and the pair is the fit call handed that ring width.
    #[test]
    fn an_ln_like_call_on_a_native_plane_applies_c_and_the_pair_reads_one_unit_system() {
        let stars = grid30(3.0);
        let unit = grid_plane(&stars, 36);
        let seeds = seeds_of(&stars);
        let opts = FitStarsOptions {
            full_scale: Some(1.0),
            ..Default::default()
        };
        assert!(matches!(opts.domain, Domain::Calibrated { .. }), "premise: native [0, 1] planes are the calibrated domain");
        let mut own = fit_stars_at(&unit, 480, 400, &seeds, &opts, None);
        assert!(own.fits.len() >= 25, "{:?}", own.refused);
        assert!(own.aperture_correction.is_some_and(|c| c > 1.0), "c is applied: {:?}", own.aperture_correction);
        assert!(own.aperture_stars >= 5, "the candidates are not all screened out: {}", own.aperture_stars);
        let at = fit_stars_at(
            &unit,
            480,
            400,
            &seeds,
            &FitStarsOptions {
                ring_fwhm: Some(4.0),
                ..opts.clone()
            },
            None,
        );
        assert_ne!(own.aperture_correction, at.aperture_correction);
        correct_at_ring(&unit, 480, 400, &seeds, &mut own, 4.0, &opts, None);
        assert_eq!(format!("{:?}", own.fits), format!("{:?}", at.fits));
        assert_eq!(
            (own.aperture_correction, own.aperture_stars, own.ring_sky_missing),
            (at.aperture_correction, at.aperture_stars, at.ring_sky_missing)
        );
        // the options without `full_scale`: the plane's own saturation plane decides, in both calls
        let free = FitStarsOptions::default();
        let mut own = fit_stars_at(&unit, 480, 400, &seeds, &free, None);
        let at = fit_stars_at(&unit, 480, 400, &seeds, &FitStarsOptions { ring_fwhm: Some(4.0), ..free.clone() }, None);
        correct_at_ring(&unit, 480, 400, &seeds, &mut own, 4.0, &free, None);
        assert_eq!(format!("{:?}", own.fits), format!("{:?}", at.fits));
        assert_eq!(own.aperture_correction, at.aperture_correction);
    }

    /// R12-5: a fit call handed a subset of the seeds. The ring sky still leaves out every seed's 3F disc, and `c`'s
    /// isolation still reads every seed, exactly as when all of them are fitted. In working units at a given ring width.
    #[test]
    fn the_ring_sky_and_the_isolation_read_every_seed_not_only_the_fitted_ones() {
        let f_ring = 2.6;
        let star = |x: f64, y: f64, amp: f64| MoffatStar {
            x,
            y,
            amp,
            alpha_x: 3.0,
            alpha_y: 3.0,
            theta: 0.0,
        };
        // the fit of the first `fitted` seeds, its ring read once with the plane's other seeds as neighbours and once alone
        let run = |stars: &[MoffatStar], fitted: usize, neighbours: bool| {
            let mut data = moffat_field(200, 200, stars, 4.0, 0.05);
            crate::test_support::add_noise(&mut data, 0.002, 7);
            let data: Vec<f32> = data.iter().map(|v| v * ADU_SCALE).collect();
            let seeds: Vec<Seed> = stars
                .iter()
                .map(|s| Seed {
                    x: s.x,
                    y: s.y,
                    peak: s.amp * ADU_SCALE as f64,
                    flux: s.amp,
                })
                .collect();
            let of_fit: Vec<usize> = (0..fitted).collect();
            let opts = FitStarsOptions {
                ring_fwhm: Some(f_ring),
                ..raw_opts()
            };
            let mut out = fit_stars_at(&data, 200, 200, &seeds[..fitted], &opts, None);
            let n = neighbours.then(|| fit::Neighbours {
                seeds: &seeds,
                of_fit: &of_fit,
            });
            let correction = fit::Correction {
                ring_fwhm: Some(f_ring),
                neighbours: n,
                ..Default::default()
            };
            fit::correct_at_ring(&data, None, 200, 200, &seeds[..fitted], &mut out, &correction, None);
            out
        };
        // B 11·F from A: inside A's [10F, 12F] ring.
        let ring = [
            star(100.0, 100.0, 0.3),
            star(100.0 + 11.0 * f_ring, 100.0, 0.3),
        ];
        let (both, alone, with_n) = (
            run(&ring, 2, false),
            run(&ring, 1, false),
            run(&ring, 1, true),
        );
        let a = both
            .fits
            .iter()
            .find(|f| (f.x - 100.0).abs() < 1.0)
            .unwrap();
        assert_eq!(
            with_n.fits[0].sky_ring.to_bits(),
            a.sky_ring.to_bits(),
            "B's disc is left out of A's ring"
        );
        assert!(
            alone.fits[0].sky_ring > a.sky_ring,
            "without it, B lifts A's ring sky"
        );
        // C (brighter, so the clip screen keeps A) 12 px from A: within 6 · field width, so A is not isolated.
        let iso = [star(100.0, 100.0, 0.3), star(100.0, 112.0, 0.6)];
        assert_eq!(run(&iso, 1, false).aperture_stars, 1, "alone, A qualifies");
        assert_eq!(
            run(&iso, 1, true).aperture_stars,
            0,
            "with its neighbour, A is not isolated"
        );
    }

    /// Plan C C1: the module's seams for a masked, hand-skied plane (the CFA green-site path's inputs).
    mod plan_c_seams {
        use super::*;

        /// One 64 x 64 plane with a single star at its centre, in the module's working units.
        fn one_star_plane() -> (Vec<f32>, Vec<Seed>) {
            use crate::test_support::add_noise;
            let stars = [MoffatStar {
                x: 32.0,
                y: 32.0,
                amp: 0.3,
                alpha_x: 3.0,
                alpha_y: 3.0,
                theta: 0.0,
            }];
            let mut unit = moffat_field(64, 64, &stars, 4.0, 0.05);
            add_noise(&mut unit, 0.002, 7);
            (unit.iter().map(|v| v * ADU_SCALE).collect(), seeds_of(&stars))
        }

        /// The shot term's gain the fits of this module's tests carry (e- per working ADU), so a test can rebuild the SNR.
        const GAIN: f64 = 2.0;

        fn opts_with(mask: Option<Vec<bool>>) -> FitStarsOptions<'static> {
            FitStarsOptions {
                mask,
                gain_e_per_working_adu: Some(GAIN),
                ..raw_opts()
            }
        }

        /// 6a review minor 2: a mask whose length is not `w * h` made `m[i]` panic in the fit, the field width and
        /// the half-maximum width; the entry points now measure nothing and say so once.
        #[test]
        fn a_mask_of_the_wrong_length_measures_nothing_and_warns() {
            let (data, seeds) = one_star_plane();
            let short = vec![true; 64 * 64 - 1];
            let mut pm = None;
            let logs = crate::test_support::captured_logs(|| {
                pm = Some(measure_plane(
                    &data,
                    64,
                    64,
                    &MeasureOptions {
                        domain: raw(),
                        mask: Some(short.clone()),
                        ..mopts()
                    },
                    None,
                ));
            });
            let pm = pm.unwrap();
            assert!(pm.stars.is_empty());
            assert_eq!(pm.seeds, 0);
            assert_eq!(logs.matches("the pixel mask does not match").count(), 1, "{logs}");
            assert!(logs.contains("mask_len"), "{logs}");
            let mut out = None;
            let logs = crate::test_support::captured_logs(|| {
                out = Some(fit_stars_at(
                    &data,
                    64,
                    64,
                    &seeds,
                    &FitStarsOptions {
                        mask: Some(short.clone()),
                        ..raw_opts()
                    },
                    None,
                ));
            });
            let out = out.unwrap();
            assert!(out.fits.is_empty());
            assert_eq!(out.seeds, 0);
            assert_eq!(logs.matches("the pixel mask does not match").count(), 1, "{logs}");
            assert!(logs.contains("mask_len"), "{logs}");
            // the re-read at another ring width takes the same options: nothing is measured, one warning
            let mut again = fit_stars_at(&data, 64, 64, &seeds, &raw_opts(), None);
            let before = format!("{:?}", again.fits);
            let logs = crate::test_support::captured_logs(|| {
                correct_at_ring(
                    &data,
                    64,
                    64,
                    &seeds,
                    &mut again,
                    3.0,
                    &FitStarsOptions {
                        mask: Some(short.clone()),
                        ..raw_opts()
                    },
                    None,
                );
            });
            assert_eq!(logs.matches("the pixel mask does not match").count(), 1, "{logs}");
            assert_eq!(format!("{:?}", again.fits), before, "no fit is touched");
        }

        /// 6a review minor 1: one pixel inside the star's aperture raised by 10^4 ADU. Masked, the star reads exactly as
        /// the same mask on the clean plane (the pixel is absent from the fit's region and from the aperture the SNR
        /// reads); unmasked, the pixel moves the star by more than 1 %. `signal` is the fitted model's flux, so the
        /// aperture path itself is pinned through `snr`.
        #[test]
        fn a_masked_bright_pixel_inside_the_aperture_moves_signal_only_when_unmasked() {
            let (clean, seeds) = one_star_plane();
            let mut hot = clean.clone();
            let pixel = 33 * 64 + 34;
            hot[pixel] += 1.0e4;
            let mut mask = vec![true; 64 * 64];
            mask[pixel] = false;
            let fit = |data: &[f32], mask: Option<&Vec<bool>>| {
                let out = fit_stars_at(data, 64, 64, &seeds, &opts_with(mask.cloned()), None);
                assert_eq!(out.fits.len(), 1, "{:?}", out.refused);
                (out.fits[0].snr, out.fits[0].ap_sum)
            };
            // (The fit's own model flux is robust to one hot pixel, its clipped-pixel rule drops it: the aperture reads,
            // `snr` and `ap_sum`, are what the pixel moves.)
            let (snr_clean, ap_clean) = fit(&clean, None);
            let (snr_masked, ap_masked) = fit(&hot, Some(&mask));
            let (snr_clean_masked, _) = fit(&clean, Some(&mask));
            // not to the bit: the plane's noise estimate reads the plane as it is (ruling Q4), the hot pixel included
            assert!(
                ((snr_masked - snr_clean_masked) / snr_clean_masked).abs() < 1e-4,
                "{snr_masked} vs {snr_clean_masked}"
            );
            assert!(ap_masked.is_nan(), "the 3 F disc is not whole: {ap_masked}");
            let (snr_open, ap_open) = fit(&hot, None);
            assert!(
                ((snr_open - snr_clean) / snr_clean).abs() > 0.01,
                "{snr_open} vs {snr_clean}"
            );
            assert!(
                (ap_open - ap_clean - 1.0e4).abs() < 0.05e4,
                "{ap_open} vs {ap_clean}: the pixel adds its 10^4"
            );
        }

        /// Plan D D2c (PD-30): every accepted fit keeps the sum of `v - B_i` over the present pixels within `3 * ring_fwhm` of
        /// its centre (the frame's ring width, one radius for the plane), read in the HFR scan: not the SNR call's sum at
        /// `1.5 * fwhm` (D2b), which the SNR keeps for itself. NaN with no ring sky and where an absent pixel lies in the disc.
        #[test]
        fn a_fits_aperture_sum_is_its_3f_disc_sum_and_nan_where_the_disc_is_not_whole() {
            let (data, seeds) = one_star_plane();
            let snr_of = |data: &[f32], f: &StarFit, mask: Option<&[bool]>| {
                star_snr(data, 64, 64, f, Some(GAIN), mask, &ApertureNoise::WHITE)
            };
            let fit_with = |mask: Option<Vec<bool>>| {
                let out = fit_stars_at(&data, 64, 64, &seeds, &opts_with(mask.clone()), None);
                assert_eq!(out.fits.len(), 1, "{:?}", out.refused);
                let ring = out.ring_fwhm;
                (
                    out.fits[0],
                    ring,
                    snr_of(&data, &out.fits[0], mask.as_deref()),
                )
            };
            // The disc, brute force: lattice points within 3 ring FWHM, `v - B_i`, row-major.
            let disc = |f: &StarFit, ring: f64, mask: Option<&[bool]>| -> f64 {
                let r = 3.0 * ring;
                let mut sum = 0.0f64;
                for py in 0..64usize {
                    for px in 0..64usize {
                        let d2 = (px as f64 - f.x).powi(2) + (py as f64 - f.y).powi(2);
                        let i = py * 64 + px;
                        if d2 <= r * r {
                            assert!(data[i].is_finite() && mask.map_or(true, |m| m[i]));
                            sum += data[i] as f64 - f.sky_ring;
                        }
                    }
                }
                sum
            };
            let (f, ring, (snr, terms)) = fit_with(None);
            let ring = ring.expect("a ring width");
            assert!(snr.is_finite() && f.sky_ring.is_finite());
            let want = disc(&f, ring, None);
            assert!(want > 0.0 && f.ap_sum.is_finite(), "{want} {}", f.ap_sum);
            assert!(
                (f.ap_sum / want - 1.0).abs() < 1e-12,
                "{} vs {want}",
                f.ap_sum
            );
            // It is not the SNR call's 1.5 F sum, and the SNR is that call's.
            assert!(
                f.ap_sum > terms.s && terms.s > 0.0,
                "3 F holds more than 1.5 F: {} vs {}",
                f.ap_sum,
                terms.s
            );
            assert_eq!(f.snr.to_bits(), snr.to_bits(), "snr stays at 1.5 F");
            // An absent pixel inside the 3 F disc (4 px from the star, F is 2.6): the sum is NaN, the star is still fitted.
            let mut inside = vec![true; 64 * 64];
            inside[32 * 64 + 36] = false;
            let (g, _, _) = fit_with(Some(inside));
            assert!(g.ap_sum.is_nan(), "{}", g.ap_sum);
            // ... one outside it (3 F is about 8 px; 14 px away) leaves it whole.
            let mut outside = vec![true; 64 * 64];
            outside[32 * 64 + 46] = false;
            let (g, ring_g, _) = fit_with(Some(outside.clone()));
            let ring_g = ring_g.expect("a ring width");
            assert!(g.ap_sum.is_finite(), "{}", g.ap_sum);
            assert!((g.ap_sum / disc(&g, ring_g, Some(&outside)) - 1.0).abs() < 1e-12);
            // No ring: the pixels of the star's own ring (10 F to 12 F, a margin of half a pixel each side) are absent; the
            // star itself is fitted and has no sky to read.
            let mask: Vec<bool> = (0..64 * 64)
                .map(|i| {
                    let d = ((i % 64) as f64 - f.x).hypot((i / 64) as f64 - f.y);
                    d < 10.0 * ring - 0.5 || d > 12.0 * ring + 0.5
                })
                .collect();
            let (g, _, (snr, _)) = fit_with(Some(mask));
            assert!(snr.is_nan(), "no ring pixel: no SNR, got {snr}");
            assert!(
                g.snr.is_nan() && g.ap_sum.is_nan(),
                "snr {} ap_sum {}",
                g.snr,
                g.ap_sum
            );
        }
    }

    /// F-3 (Plan A Task 8): the saturation test on the module's own seed region (C-f; R2's fixtures, not R1's ± 6F
    /// box), through the verdict pass the one path keeps (`fit::verdict_pass`) on the plane's own saturation inputs.
    mod saturation {
        use super::*;
        use crate::star_measure::photometry::SaturationVerdict;
        use crate::test_support::{add_noise, moffat_field, MoffatStar};

        fn clipped(data: &mut [f32], at: f32) {
            for v in data.iter_mut() {
                if *v > at {
                    *v = at;
                }
            }
        }
        /// The verdicts of `seeds` on a calibrated `data`, the plane's noise, sky and saturation plane built as
        /// `measure_plane` builds them, the seed regions grown at the plane's own half-maximum field width.
        fn measured(data: &[f32], w: usize, h: usize, seeds: &[Seed]) -> Vec<SaturationVerdict> {
            let domain = Domain::default();
            let work = domain::to_working_units(data, &domain);
            let (noise, _) = domain::noise_model(&work, w, h, None);
            let sky = domain::sky_level(data, w, h, &domain, ScaleEstimator::Bwmv);
            let saturation = saturation_plane(&work, None, &noise, &sky, &domain, false);
            let (_, passes) = fit::verdict_pass(&work, w, h, seeds, &fit::FitParams::default(), None, None, &saturation, None);
            passes
                .iter()
                .map(|p| p.verdict.expect("a seed has a verdict").expect("a seed with a region has a verdict"))
                .collect()
        }
        fn seed_at(x: f64, y: f64) -> Seed {
            Seed {
                x,
                y,
                peak: 0.9,
                flux: 1.0,
            }
        }
        /// R2's single-star fixtures: FWHM 2.6 at β 4 (α 2.99), off the pixel grid.
        fn small_core_star(x: f64, y: f64, amp: f64) -> MoffatStar {
            MoffatStar {
                x,
                y,
                amp,
                alpha_x: 2.99,
                alpha_y: 2.99,
                theta: 0.0,
            }
        }
        fn twelve_clipped() -> (Vec<f32>, Vec<Seed>) {
            let stars: Vec<MoffatStar> = (0..12)
                .map(|i| MoffatStar {
                    x: 30.0 + (i % 4) as f64 * 50.0,
                    y: 30.0 + (i / 4) as f64 * 50.0,
                    amp: 3.0,
                    alpha_x: 3.0,
                    alpha_y: 3.0,
                    theta: 0.0,
                })
                .collect();
            let mut data = moffat_field(220, 170, &stars, 4.0, 0.05);
            clipped(&mut data, 0.95);
            add_noise(&mut data, 0.002, 5);
            (data, stars.iter().map(|s| seed_at(s.x, s.y)).collect())
        }

        #[test]
        fn a_clipped_star_without_a_full_3x3_plateau_is_fitted_uncensored_and_still_flagged() {
            // amplitude 3× the clip 0.95: about eight pixels reach the clip, but one neighbour of the centre pixel sits ≈ 0.11
            // below it (> 0.1·range), so the plateau test fails, the level is norm and nothing is excluded; the uncensored
            // fit overshoots (R2: A/range 1.30, FWHM +48 %) — spec §2.1's known limit
            let mut hot = moffat_field(60, 60, &[small_core_star(30.3, 30.7, 2.85)], 4.0, 0.05);
            clipped(&mut hot, 0.95);
            add_noise(&mut hot, 0.002, 1);
            let v = measured(&hot, 60, 60, &[seed_at(30.3, 30.7)])[0];
            assert!(!v.plateau && v.excluded == 0 && v.saturated, "{v:?}");
        }

        #[test]
        fn a_planes_brightest_unclipped_star_is_flagged_because_its_own_peak_sets_the_range() {
            // by design (spec §2.1): the lone star at 0.6× the clip sets the plane max, so the range is its own brightest
            // pixel − bg, and the fitted peak between pixels tops it (R2: A/range 1.08)
            let mut cool = moffat_field(60, 60, &[small_core_star(30.3, 30.7, 0.57)], 4.0, 0.05);
            add_noise(&mut cool, 0.002, 1);
            let v = measured(&cool, 60, 60, &[seed_at(30.3, 30.7)])[0];
            assert!(!v.plateau && v.saturated, "{v:?}");
        }

        #[test]
        fn a_lone_broad_unclipped_star_passes_the_plateau_test_and_its_censored_fit_keeps_its_width(
        ) {
            // FWHM 9.01 (α 24, β 20), peak 0.3 on 0.05: its 3x3 lies within 0.1·range of the centre, so its top is censored
            // (R2: FWHM within 0.2 %). The amplitude flag is not pinned: the lone star sets the range itself (R2: A/range 0.994)
            let mut broad = moffat_field(
                120,
                120,
                &[MoffatStar {
                    x: 60.0,
                    y: 60.0,
                    amp: 0.3,
                    alpha_x: 24.0,
                    alpha_y: 24.0,
                    theta: 0.0,
                }],
                20.0,
                0.05,
            );
            add_noise(&mut broad, 0.002, 2);
            let v = measured(&broad, 120, 120, &[seed_at(60.0, 60.0)])[0];
            let truth = 2.0 * 24.0 * (2f64.powf(1.0 / 20.0) - 1.0).sqrt();
            assert!(v.plateau && v.excluded >= 9, "{v:?}");
            // known limit (README R-OSP-6): its top sits within 0.1·range of the clip it sets itself, so the
            // plateau-clip clause flags the lone broad star
            assert!(v.by_plateau_clip, "{v:?}");
            assert!((v.fwhm / truth - 1.0).abs() < 0.03, "{} vs {truth}", v.fwhm);
        }

        #[test]
        fn plateau_clip_a_seed_inside_a_large_clipped_area_is_flagged_by_the_plateau_clip_clause() {
            // owner plateau-clip ruling (2026-10-09): a nebula-core-like area, a 12 px disc at the clip on a hazy 0.45 sky with a
            // faint broad swell. The seed at its centre passes the plateau test with pixel0 at the clip, and the verdict
            // fit sees only the rim, no peak above it (amplitude under the range): the amplitude clause stays silent and
            // the plateau-clip clause flags the seed
            let (w, h) = (120usize, 120usize);
            let mut data = vec![0.45f32; w * h];
            for y in 0..h {
                for x in 0..w {
                    let r2 = (x as f64 - 60.0).powi(2) + (y as f64 - 60.0).powi(2);
                    data[y * w + x] +=
                        (0.1 * (-(r2 / 400.0f64)).exp() + if r2 < 36.0 { 0.5 } else { 0.0 }) as f32;
                }
            }
            clipped(&mut data, 0.95);
            add_noise(&mut data, 0.002, 4);
            let v = measured(&data, w, h, &[seed_at(60.0, 60.0)])[0];
            assert!(v.plateau && v.saturated && v.by_plateau_clip, "{v:?}");
            assert!(
                !v.by_amplitude,
                "the amplitude clause must not carry this case: {v:?}"
            );
        }

        #[test]
        fn plateau_clip_a_broad_unclipped_star_below_the_clip_band_of_a_brighter_stars_range_is_not_flagged(
        ) {
            // the plane's range is set by a bright narrow star (peak ≈ 0.85); the broad star's flat top (≈ 0.7) passes the
            // plateau test but sits below 0.9·range, so the clause does not fire (pixel0 − bg ≈ 0.81 of the range)
            let mut field = moffat_field(
                160,
                120,
                &[
                    MoffatStar {
                        x: 50.0,
                        y: 60.0,
                        amp: 0.65,
                        alpha_x: 24.0,
                        alpha_y: 24.0,
                        theta: 0.0,
                    },
                    small_core_star(130.0, 60.0, 0.8),
                ],
                20.0,
                0.05,
            );
            add_noise(&mut field, 0.002, 6);
            let v = measured(&field, 160, 120, &[seed_at(50.0, 60.0)])[0];
            assert!(v.plateau && !v.by_plateau_clip, "{v:?}");
        }

        #[test]
        fn a_full_clipped_plateau_is_censored_flagged_and_keeps_its_width() {
            // every 3x3 of the twelve sits at the clip: the plateau test passes, the level excludes the plateau, and the
            // censored fit reads the width (R2: 12 of 12 censored and flagged, FWHM median −0.6 %)
            let (data, seeds) = twelve_clipped();
            let vs = measured(&data, 220, 170, &seeds);
            let truth = 2.0 * 3.0 * (2f64.powf(0.25) - 1.0).sqrt();
            let mut err: Vec<f64> = vs
                .iter()
                .enumerate()
                .map(|(i, v)| {
                    assert!(v.plateau && v.excluded >= 9 && v.saturated, "{i}: {v:?}");
                    (v.fwhm / truth - 1.0).abs()
                })
                .collect();
            err.sort_by(f64::total_cmp);
            assert!(err[6] < 0.03, "median |ΔF|/F {}", err[6]);
        }

        /// Athenaeum issue #46: `an_unflagged_plateau_stars_fit_at_beta_is_the_no_verdict_fit_bit_for_bit_and_a_flagged_ones_is_censored`.
        /// On the production path (`measure_plane`, its detection's own seeds): a broad star (FWHM 9 at β 4, peak 0.75 on 0.05)
        /// passes the plateau test but stays under the range the clipped star sets, so the per-star test does not flag it and
        /// its list fit is the fit `fit_stars_at` gives it with no verdict, bit for bit on the same machine (every field of
        /// the record but the SNR, which is left out as the note below says); the clipped star
        /// (peak 3.0 at 0.95) is flagged, its list fit leaves out the pixels at its level and reads its width closer to the
        /// truth than the uncensored fit of the same pixels.
        #[test]
        fn an_unflagged_plateau_stars_list_fit_is_the_no_verdict_fit_bit_for_bit_and_a_flagged_ones_is_censored() {
            let (w, h) = (240usize, 160usize);
            let broad = MoffatStar { x: 70.0, y: 80.0, amp: 0.75, alpha_x: 10.35, alpha_y: 10.35, theta: 0.0 };
            let plateau = MoffatStar { x: 190.0, y: 80.0, amp: 3.0, alpha_x: 3.0, alpha_y: 3.0, theta: 0.0 };
            let mut data = moffat_field(w, h, &[broad, plateau], 4.0, 0.05);
            clipped(&mut data, 0.95);
            add_noise(&mut data, 0.002, 7);
            let m = measure_plane(&data, w, h, &mopts(), None);
            assert_eq!(m.seeds, 2, "the detection finds the two stars");
            let seeds: Vec<Seed> = m.stars.iter().map(|o| o.seed).collect();
            // the no-verdict fits of the same seeds, the same plane, the same options (the measure path's own domain)
            let free = fit_stars_at(&data, w, h, &seeds, &FitStarsOptions::default(), None);
            assert_eq!(free.fits.len(), 2, "{:?}", free.refused);
            let near = |x: f64| -> usize {
                (0..seeds.len()).find(|&i| (seeds[i].x - x).abs() < 2.0).expect("the star is detected")
            };
            let (ib, ip) = (near(70.0), near(190.0));
            let (listed_b, listed_p) = (&m.stars[ib], &m.stars[ip]);
            assert!(listed_b.accepted() && !listed_b.fit.flags.saturated(), "the broad star is not flagged: {:?}", listed_b.fit.flags);
            assert!(listed_p.accepted() && listed_p.fit.flags.saturated(), "the clipped star is flagged: {:?}", listed_p.fit.flags);
            // an unflagged star: the fit's own figures are the no-verdict fit's, bit for bit (the measure path adds its
            // own bookkeeping to the record: the vote's flags, the ring pass's fields, the screen's SNR; the FWTM is the
            // same width through another expression, equal to the last bit or two). The SNR is left out of the comparison: the deleted
            // test asserted that the measure path's SNR differs from the bare call's because the measure path read the plane's
            // noise correlation, but at the head the measure path's star SNR reads white noise (`figures.rs`,
            // `ApertureNoise::WHITE`), so that assertion is not ported; the lost read of the correlation is filed as
            // Athenaeum issue #57)
            let (with, without) = (&listed_b.fit, &free.fits[ib]);
            for (name, a, b) in [
                ("x", with.x, without.x),
                ("y", with.y, without.y),
                ("background", with.background, without.background),
                ("amplitude", with.amplitude, without.amplitude),
                ("fwhm_x", with.fwhm_x, without.fwhm_x),
                ("fwhm_y", with.fwhm_y, without.fwhm_y),
                ("theta", with.theta, without.theta),
                ("beta", with.beta, without.beta),
                ("signal", with.signal, without.signal),
                ("area", with.area, without.area),
                ("peak5", with.peak5, without.peak5),
            ] {
                assert_eq!(a.to_bits(), b.to_bits(), "unflagged, {name}: {a} vs {b}");
            }
            for (a, b) in [(with.fwtm_x, without.fwtm_x), (with.fwtm_y, without.fwtm_y)] {
                assert!((a / b - 1.0).abs() < 1e-12, "unflagged, fwtm: {a} vs {b}");
            }
            // a flagged star: censored at its level, it reads the width the uncensored fit misses
            let truth = 2.0 * 3.0 * (2f64.powf(0.25) - 1.0).sqrt();
            let (censored, whole) = (listed_p.fit.fwhm(), free.fits[ip].fwhm());
            assert!(!free.fits[ip].flags.saturated());
            assert!(
                (censored / truth - 1.0).abs() < (whole / truth - 1.0).abs(),
                "censored {censored} vs uncensored {whole} (truth {truth})"
            );
        }

        #[test]
        fn the_capped_range_flags_a_small_core_star_beside_a_plateau_lifted_above_full_scale() {
            // a flat-divided field: vignetting 1 + 0.3·d²/28900 about (40, 40) lifts the full plateau at (190, 120) to
            // ≈ 1.24 (legal on a calibrated plane), which sets the plane max. The range stays 1 − bg, so the small-core star
            // keeps A/range ≈ 1.25 and is flagged; an uncapped range (1.24 − bg) would put it at ≈ 1.0
            let stars = [
                small_core_star(40.3, 40.7, 2.85),
                MoffatStar {
                    x: 190.0,
                    y: 120.0,
                    amp: 3.0,
                    alpha_x: 3.0,
                    alpha_y: 3.0,
                    theta: 0.0,
                },
            ];
            let (w, h) = (240usize, 160usize);
            let mut data = moffat_field(w, h, &stars, 4.0, 0.05);
            clipped(&mut data, 0.95);
            for y in 0..h {
                for x in 0..w {
                    let d2 = (x as f64 - 40.0).powi(2) + (y as f64 - 40.0).powi(2);
                    data[y * w + x] *= (1.0 + 0.3 * d2 / 28900.0) as f32;
                }
            }
            add_noise(&mut data, 0.002, 3);
            let vs = measured(&data, w, h, &[seed_at(40.3, 40.7), seed_at(190.0, 120.0)]);
            let (small, lifted) = (vs[0], vs[1]);
            assert!(!small.plateau && small.saturated, "{small:?}");
            assert!(
                lifted.plateau && lifted.excluded >= 9 && lifted.saturated,
                "{lifted:?}"
            );
        }
    }

    // ---- Plan A Task 12: the Analysis mode and the budget ----

    /// The Blend fixtures' field: thirty background stars on a grid (FWHM 4 px, the field width F) and a pair near
    /// (115, 65): a bright star (amplitude 1.0) and a companion `sep_f` F to its right (amplitude `companion`), both
    /// seeded, the pair last (seeds 30 and 31).
    fn blend_pair_field(sep_f: f64, companion: f64) -> (Vec<MoffatStar>, Vec<f32>) {
        blend_pair_field_plus(sep_f, companion, &[])
    }

    /// [`blend_pair_field`] with more stars of the field's own shape at `extra` `(x, y)` (amplitude 0.3, seeds 32…, after
    /// the pair). No extra star: the very field [`blend_pair_field`] is.
    fn blend_pair_field_plus(
        sep_f: f64,
        companion: f64,
        extra: &[(f64, f64)],
    ) -> (Vec<MoffatStar>, Vec<f32>) {
        let alpha = 4.0 / (2.0 * (2f64.powf(0.25) - 1.0).sqrt());
        let star = |x: f64, y: f64, amp: f64| MoffatStar {
            x,
            y,
            amp,
            alpha_x: alpha,
            alpha_y: alpha,
            theta: 0.0,
        };
        let mut stars: Vec<MoffatStar> = (0..30)
            .map(|i| star(40.0 + 50.0 * (i % 6) as f64, 40.0 + 50.0 * (i / 6) as f64, 0.3))
            .collect();
        stars.push(star(115.0, 65.0, 1.0));
        stars.push(star(115.0 + 4.0 * sep_f, 65.0, companion));
        stars.extend(extra.iter().map(|&(x, y)| star(x, y, 0.3)));
        let mut data = moffat_field(340, 300, &stars, 4.0, 0.05);
        crate::test_support::add_noise(&mut data, 0.002, 9);
        (stars, data)
    }

    // ---- Plan A Task 13b: the two star populations ----

    // ---- Fast measurement (fitStars): Mode::Brightest ----

}
