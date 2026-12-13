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
pub mod robust;
mod shape;
mod signals;
pub mod seeds;
pub mod substeps;
pub mod trail;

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
///
/// Policy: ONE bump per merged plan that changes what a fit accepts or
/// measures, never one per task; Plan C = 7 (6 is burnt, never released),
/// Plan D = 8. `AnalysisConfig::config_hash` is Plan D's.
pub const MEASURE_VERSION: u32 = 9;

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

/// What [`fit_stars_at`] fits with besides the plane, the seeds and β (Task 6a; Tasks 9-11 add fields, so a caller
/// writes `..Default::default()`, ruling F14). `'a` is the borrowed [`Self::footprint`]'s (F-5 round 4).
#[derive(Debug, Clone, PartialEq, Default)]
pub struct FitStarsOptions<'a> {
    /// What the plane handed to [`fit_stars_at`] is (its native units and its stated gain): the call prepares the plane as
    /// [`measure_plane`] does, so the noise, the sky, the saturation level and the gain are the ones the measure path
    /// would have read on it.
    pub domain: Domain,
    /// The level from which a pixel is saturated, in the working units: `None` = [`measure_plane`]'s own rule (the plane's
    /// maximum when at least two pixels sit at it, else none). A caller that already has the measurement's level
    /// (a refit on a plane this module measured) passes it.
    pub sat_level: Option<f64>,
    pub fit: FitParams,
    /// `mask[i] == false` makes pixel `i` absent, like a non-finite one, in the fit's region and aperture (Plan C's
    /// CFA green sites); `None` = every pixel present.
    pub mask: Option<Vec<bool>>,
    /// Where the fits' aperture correction comes from (F-5, Task 10): measured on the plane being fitted (the
    /// default, so LN's two sides each get their own), or the caller's.
    pub flux_correction: FluxCorrection,
    /// The fitted plane's full scale in its own units (F-5 round 4): the aperture correction's clip screen caps the
    /// plane max at it, `range = min(plane max, full_scale) − sky median` (F-3's amplitude clause); `None` = uncapped,
    /// `range = plane max − sky median`. LN passes its native planes' `1.0`; the measure path keeps its own
    /// [`SaturationPlane`] and never reads this.
    pub full_scale: Option<f64>,
    /// The aperture correction's footprint (F-5 round 4): a star qualifies only when every pixel centre within `12F` of
    /// it has `footprint[i] == true` — LN passes its `allowed` region (the eroded coverage or overlap), outside which
    /// the plane holds zero fill and stars it never seeded. Read by the correction and (Task 10b) the ring sky B_i, a
    /// pixel outside it being absent from the ring, never by a fit (that is `mask`'s); borrowed, never copied; `None` =
    /// the whole plane.
    pub footprint: Option<&'a [bool]>,
    /// The ring width `F` (px) every accepted fit's ring sky B_i is read at (`[10F, 12F]` outside every seed's `3F`
    /// disc) and the aperture correction's growth radius `5F` scales with (Task 10b, ruling B3's arm: LN's pair-common
    /// geometry hands both sides `max(F_R, F_T)`); `None` = the plane's own frame FWHM. Never read by a fit.
    pub ring_fwhm: Option<f64>,
    /// The plane's gain in e- per ADU of the working-unit plane ([`Domain::gain_e_per_working_adu`]): the fit's shot
    /// term and the SNR's. [`fit_stars_at`] reads the frame's gain as [`measure_plane`] does (`gain::frame_gain`)
    /// unless the caller already has it (a gain the Measure stage stated, say); the released refits keep `None` = no shot
    /// term in the SNR.
    pub gain_e_per_working_adu: Option<f64>,
    /// The plane's pixel-noise correlation and shot spreading the SNR's aperture noise reads (F-6, Task 11); the
    /// default is white (`kappa` 1, no spreading), which is what LN's and every refit's SNR is.
    pub aperture_noise: ApertureNoise,
}

impl FitStarsOptions<'_> {
    /// The aperture correction's inputs these options carry (the measure path's saturation plane is never one).
    fn correction(&self) -> fit::Correction<'_> {
        fit::Correction {
            flux: self.flux_correction,
            saturation: None,
            full_scale: self.full_scale,
            footprint: self.footprint,
            ring_fwhm: self.ring_fwhm,
            gain: self.gain_e_per_working_adu,
            noise: self.aperture_noise,
            neighbours: None,
            split: None,
            report_aperture: false,
        }
    }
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
/// entry points ([`measure_plane`], [`fit_stars_at`],
/// `fit_stars_with_model`, [`correct_at_ring`]) measure nothing then, instead of indexing past the mask's end (Plan A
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

/// The plane-level inputs of the saturation test (spec §2.1, PA-23), in working units: `bg` = the sky median
/// (`sky.median`, the native plane's, scaled by `ADU_SCALE` for a calibrated plane), σ = `noise.sigma`, `norm` =
/// `ADU_SCALE` for `Domain::Calibrated` and `full_scale` for `Domain::RawAdu` (Q2), the plane max over the working
/// copy's finite, unmasked pixels. Under [`NoiseSource::None`] σ is 0 and the threshold is the sky median (the caller
/// says so once the seeds are known, Q1). Built before detection (Task 10b: the knot tests' near-clip exemption reads
/// its range), from the same inputs.
fn saturation_plane(
    working: &[f32],
    mask: Option<&[bool]>,
    noise: &NoiseModel,
    sky: &SkyLevel,
    domain: &Domain,
    colour: bool,
) -> SaturationPlane {
    let (scale, norm) = match domain {
        Domain::Calibrated { .. } => (ADU_SCALE as f64, ADU_SCALE as f64),
        Domain::RawAdu { full_scale, .. } => (1.0, *full_scale),
    };
    // The maximum of the finite, unmasked values and how many pixels equal it (an exact clip has two or more): both
    // order-free, so read in one parallel reduce over blocks of rows' worth of pixels, each block one tight loop.
    const BLOCK: usize = 1 << 16;
    let scan = |(b, block): (usize, &[f32])| -> (f64, usize) {
        let base = b * BLOCK;
        let (mut max, mut count) = (f64::NEG_INFINITY, 0usize);
        for (k, &v) in block.iter().enumerate() {
            if v.is_finite() && mask.map_or(true, |m| m[base + k]) {
                let v = v as f64;
                if v > max {
                    max = v;
                    count = 1;
                } else if v == max {
                    count += 1;
                }
            }
        }
        (max, count)
    };
    let (plane_max, max_count) = working
        .par_chunks(BLOCK)
        .enumerate()
        .map(scan)
        .reduce(
            || (f64::NEG_INFINITY, 0),
            |a, b| match a.0.partial_cmp(&b.0) {
                Some(std::cmp::Ordering::Greater) => a,
                Some(std::cmp::Ordering::Less) => b,
                _ => (a.0, a.1 + b.1),
            },
        );
    SaturationPlane::new(sky.median * scale, noise.sigma, plane_max, norm, colour)
        .with_max_count(max_count)
}

/// Fit the given positions by the one path's fit (spec §4.8, §4.9): each seed is fitted as asked (its own window, the fit
/// of record), outside the screen and outside the star limit, and then run through the post-fit steps the measure path
/// runs on its voters ([`correct_at_ring`]: ring sky, aperture SNR, aperture correction, half-flux radius). The
/// plane is native, in `opts.domain`, and is prepared as [`measure_plane`] prepares one: its background mesh, noise
/// model, sky, saturation level (`opts.sat_level` when the caller has it) and gain (`opts.gain_e_per_working_adu` when
/// the caller has it). The fits are in working units. Seeds in the order the caller gives; a seed earlier in the list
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

/// Every fit of `outcome` — a [`fit_stars_at`] / `fit_stars_with_model` result on `plane` with `seeds` and `opts` —
/// re-reads its ring sky B_i, σ_i at the ring width `ring_fwhm`, and the plane's aperture correction is measured again
/// from them, as the call would have measured them with `opts.ring_fwhm = Some(ring_fwhm)` (Task 10b, ruling B3: LN's
/// pair-common geometry knows `max(F_R, F_T)` only once both sides are fitted, and fits nothing twice). Every fit's
/// `signal` becomes its model flux in its FWTM times the new `c`; `aperture_correction`, `aperture_stars` and
/// `ring_sky_missing` are the new ones; no centre, width, β or flag moves.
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
    if mask_mismatch(opts.mask.as_deref(), w, h) {
        return;
    }
    let correction = fit::Correction {
        ring_fwhm: Some(ring_fwhm),
        ..opts.correction()
    };
    fit::correct_at_ring(
        plane,
        opts.mask.as_deref(),
        w,
        h,
        seeds,
        outcome,
        &correction,
        pool,
    );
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
    fn measure_version_is_9() {
        assert_eq!(MEASURE_VERSION, 9);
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

    fn verdict(saturated: bool) -> fit::SeedVerdict {
        Some(Ok(SaturationVerdict {
            plateau: false,
            level: 1.0,
            excluded: 0,
            amplitude: 1.0,
            beta: 2.5,
            fwhm: 3.0,
            saturated,
            by_amplitude: saturated,
            by_plateau_clip: false,
            by_near_clip: false,
            pixel0: f64::NAN,
            top3x3: f64::NEG_INFINITY,
            fit: true,
            cross: false,
            iterations: 12,
            centred: true,
        }))
    }

    /// Run `f`, returning its result and every WARN event as its `name=value` fields.
    fn warn_log<T>(f: impl FnOnce() -> T) -> (T, Vec<Vec<(String, String)>>) {
        use std::sync::{Arc, Mutex};
        use tracing_subscriber::layer::SubscriberExt;
        struct Fields(Vec<(String, String)>);
        impl tracing::field::Visit for Fields {
            fn record_debug(&mut self, field: &tracing::field::Field, value: &dyn std::fmt::Debug) {
                self.0.push((field.name().to_string(), format!("{value:?}")));
            }
        }
        struct Count(Arc<Mutex<Vec<Vec<(String, String)>>>>);
        impl<S: tracing::Subscriber> tracing_subscriber::Layer<S> for Count {
            fn on_event(&self, e: &tracing::Event<'_>, _: tracing_subscriber::layer::Context<'_, S>) {
                if *e.metadata().level() == tracing::Level::WARN {
                    let mut v = Fields(Vec::new());
                    e.record(&mut v);
                    self.0.lock().unwrap().push(v.0);
                }
            }
        }
        let n = Arc::new(Mutex::new(Vec::new()));
        let sub = tracing_subscriber::registry().with(Count(n.clone()));
        let out = tracing::subscriber::with_default(sub, || {
            tracing::callsite::rebuild_interest_cache();
            f()
        });
        let log = n.lock().unwrap().clone();
        (out, log)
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

    /// F-10 (Plan A Task 10b, phase A4; rulings A6, Q1, Q5): the frame-level trailed verdict from the refusal
    /// structure. A trail longer than its fit region cannot be contained, so its seeds end `centreMoved` /
    /// `regionTooSmall` / `centreAtRim`; over [`fit::TRAIL_VERDICT_MIN_SEEDS`] judged seeds a share of those three above
    /// `fit::TRAIL_REFUSAL_SHARE` marks the plane trailed. No per-star streak refusal exists.
    mod trailed {
        use super::*;
        use crate::test_support::{add_noise, trail_plane_fixture};

    }

    /// Plan C C1: the module's seams for a masked, hand-skied plane (the CFA green-site path's inputs).
    mod plan_c_seams {
        use super::*;
        use crate::test_support::{add_noise, donut_field};

        /// One 64 x 64 plane with a single star at its centre, in the module's working units.
        fn one_star_plane() -> (Vec<f32>, Vec<Seed>) {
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

    }

    /// F-3 (Plan A Task 8): the saturation test on the module's own seed region (C-f; R2's fixtures, not R1's ± 6F
    /// box), through `measure_plane`.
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

    }

    // ---- Plan A Task 12: the Analysis mode and the budget ----

    fn uniform(n: usize, w: usize, h: usize, seed: u64) -> Vec<MoffatStar> {
        let mut rng = crate::geometry::ransac::SplitMix64(seed);
        (0..n)
            .map(|_| MoffatStar {
                x: 20.0 + rng.next_f64() * (w as f64 - 40.0),
                y: 20.0 + rng.next_f64() * (h as f64 - 40.0),
                amp: 0.05 + 0.3 * rng.next_f64(),
                alpha_x: 3.0,
                alpha_y: 3.0,
                theta: 0.0,
            })
            .collect()
    }

    /// The 1024² field with pseudo-noise, as the probe's own fixture adds it (ruling F29): the MRS noise estimate needs
    /// some, and a noiseless plane is a refused noise model that seeds nothing under `SeedSpec::MatchedFilter` (Review
    /// Focus 4).
    fn noisy_field(stars: &[MoffatStar], noise_seed: u64) -> Vec<f32> {
        let mut data = moffat_field(1024, 1024, stars, 4.0, 0.05);
        crate::test_support::add_noise(&mut data, 0.002, noise_seed);
        data
    }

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
