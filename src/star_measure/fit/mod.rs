//! The per-star fit (math reference §1.4; spec 2026-10-07 §2.1 `fit`): elliptical Moffat fits on the seeds, the
//! per-star sampling region, the acceptance rules, each fit's star flux (from F-5, the model's flux in its FWTM
//! ellipse times the plane's aperture correction) and the ±1 px duplicate drop. Moved verbatim from `psf_signal`
//! (Plan A Task 2); the `Auto` β search lives in `super::beta`. Coordinates are 0-based pixel centres.
//!
//! F-0 (Plan A Task 4): every seed gets exactly one outcome — an accepted fit or a counted
//! [`RefusalReason`] — collected in seed order from the same parallel chain, so the accepted fits, their order and
//! every number are what they were before the outcomes were recorded.
//!
//! F-2 (Plan A Task 5): the fitter sees a stamp-centred, amplitude-normalised problem (every parameter O(1), so its
//! step-size convergence test means the same on every star), through rustafits' conditioned entry point, whose
//! Jacobian carries the θ column with its correct sign (ruling R-OSP-3); and every accepted fit reports canonical
//! axes — the major axis on `fwhm_x`, `theta` on it, in `[-π/2, π/2)`.
//!
//! F-1 seeds (Plan A Task 6a, no fit change — ruling F16): a pixel mask makes a pixel absent, exactly like a
//! non-finite one, in the region's growth, its pixels and the aperture; the field width is reported as
//! `FitOutcome::field_width`.
//!
//! F-1 with F-7, the fit (Plan A Task 6b, ruling R-OSP-4 as amended by round 1, ruling R1): every star starts from
//! its own half-maximum width where readable (its peak ≥ 10 σ above the rim of a box of radius `⌈2·F_field⌉`, which
//! is also the admission test, PA-18), else from the field width; its region
//! grows from `max(3, ⌈1.5·F_start⌉)` up to `clamp(⌈6·F_start⌉, 6, 96)` px while the region's median stands above its
//! rim's by more than 1 % of the peak (PA-12); the fit's background starts from that rim's median, and its start shape
//! from the moments of the region's starting square (round 3, R9). An annular star is refused `Donut` before any fit
//! (its core about a local iterated centre against a ring at the box moments' radius about it, round 3, R7/R8), and a
//! fit narrower than 0.8 px `NarrowerThanPixel`. The field σ0 from the seeds' flux/peak and the field-level nominal
//! stamp are retired.
//!
//! F-3 (Plan A Task 8, ruling R-OSP-5): on the measure path every seed whose region is gathered gets ONE saturation
//! verdict ([`super::photometry::saturation_verdict`]: the plateau test at the seed pixel, then a censored free-β
//! verdict fit, flagged when its amplitude tops the plane's range), after the field width and before the β sample:
//! seeds → field width → verdicts ([`verdict_pass`]; on a multi-plane image every plane's, then the cross-plane rule)
//! → β sample → fits at β (`fit_after_passes`). The `Auto` β sample is the 64 brightest seeds whose verdict fit
//! succeeded unflagged (from Task 10b also centred, and not flagged extended by the knot test); every star is fitted at β and carries its flag in [`StarFlags::SATURATED`], a flagged one
//! (own or cross-plane) without its pixels ≥ its level, ×3 iterations (Q6 as revised 2026-10-09). A seed whose verdict
//! fit keeps no more pixels than its 8 parameters is refused [`RefusalReason::MostlySaturated`].
//!
//! F-4 (Plan A Task 9, ruling R-OSP-6, revised by the owner's E5): the released `Auto` frame β is continuous — the median
//! of the sample's PIXEL-INTEGRATED bounded free-β fits (`super::beta`: on the measure path the sample is the
//! unflagged successful verdicts, each re-fitted on its verdict fit's own pixels, `sample_fits`; a caller that ran
//! no verdict fits its own sample, `own_sample_fits`), clamped to `super::beta::BETA_BOUNDS`; a frame β at a
//! bound flags every star fitted at it [`StarFlags::BETA_AT_CAP`]. The verdict fit and the fits at β stay the point
//! model.
//!
//! F-5 (Plan A Task 10, ruling R-OSP-7): a fit's `signal` is no longer the pixel sum inside its FWTM ellipse (the
//! fraction of a star's light that ellipse holds is 0.75 of a Moffat-2.5's and 0.94 of a Gaussian's): it is
//! [`super::photometry::model_flux_in_fwtm`] times the plane's aperture correction `c`
//! ([`super::photometry::aperture_correction`], measured after the duplicate drop, or the caller's
//! [`super::FluxCorrection::Given`]). No fit, refusal or acceptance rule reads `signal`: every fit is what it was.
//!
//! F-10 (Plan A Task 10b, rulings B1–B4): after the duplicate drop every kept fit carries its aperture-scale sky B_i,
//! noise σ_i and pixel count n_i ([`super::photometry::ring_skies`]: R6's ring at the plane's frame FWHM, or the
//! caller's [`super::FitStarsOptions::ring_fwhm`]), and `c` reads the stored B_i; the fit's own `b` stays free (B1).
//! [`FitOutcome::fit_seeds`] lets a caller re-read both at another ring width without a second fit
//! ([`super::correct_at_ring`], LN's pair-common arm).

use std::ops::{BitOr, BitOrAssign};
use std::sync::Arc;

use crate::analysis::fitting::PixelSample;
use rayon::prelude::*;
#[cfg(feature = "serde")]
use serde::{Deserialize, Serialize};
use tracing::warn;

use super::diagnostics::{Outcome, RefusalCounts, RefusalReason};
use super::photometry::{saturation_verdict, SaturationPlane, SaturationVerdict};
use super::seeds::{field_width_of, own_halfmax_width, FieldWidth};
use crate::stats::{mad_about, median_in_place, MAD_TO_SIGMA};

// Task 5 of the one-yardstick port: the fit's numerical core lands beside the released path (`fit_one` below keeps
// the point model and `Sampling`), and Task 6a's window (`window`, with `super::gain`'s frame gain); the one path's
// driver (`measure_plane`, Tasks 6b and 7a) calls them, and the released path keeps its own fit until Task 8 deletes it.
#[cfg_attr(not(test), allow(dead_code))]
mod eff;
#[cfg_attr(not(test), allow(dead_code))]
mod lm;
#[cfg_attr(not(test), allow(dead_code))]
mod samples;
#[cfg_attr(not(test), allow(dead_code))]
pub(super) mod one;
#[cfg_attr(not(test), allow(dead_code))]
pub(super) mod window;

/// `2√(2 ln 2)`: a Gaussian's FWHM per σ (the start width [`FitDiagnostics::width_start`] reports).
const GAUSSIAN_FWHM_PER_SIGMA: f64 = 2.354_820_045_030_949_3;

/// A detection to fit: centroid, background-subtracted peak and flux.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub struct Seed {
    pub x: f64,
    pub y: f64,
    pub peak: f64,
    pub flux: f64,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FitParams {
    /// Aperture growth `k`: the ellipse semi-axes are `k·FWTM/2`.
    pub growth: f64,
    pub max_iter: usize,
    pub conv_tol: f64,
    pub max_rejects: usize,
    /// A fit whose RMS residual reaches this fraction of its amplitude
    /// explains nothing and is dropped.
    pub max_fit_residual: f64,
    /// The fitted centre must lie inside the sampling region shrunk by this
    /// fraction per side: `|x0 − cx| ≤ (1 − 2·inner_margin)·r` (math
    /// reference §1.4). A fit that walked out towards the region's rim is
    /// measuring something the region only half covers.
    pub inner_margin: f64,
    /// Growth step of the sampling region, in pixels.
    pub region_growth_step_px: usize,
    /// The region grows while its median stands above the median of its own
    /// outer rim by more than this fraction of its peak above that rim —
    /// `(m_r − s_r) > 0.01·(max − s_r)` (PA-12, Plan A Task 6b): a region whose
    /// median still holds the star's light has not yet left the star.
    pub region_growth_contrast: f64,
}

impl Default for FitParams {
    fn default() -> Self {
        FitParams {
            growth: 1.0,
            max_iter: 100,
            conv_tol: 1e-5,
            max_rejects: 5,
            max_fit_residual: 1.0,
            inner_margin: 0.15,
            region_growth_step_px: 1,
            region_growth_contrast: 0.01,
        }
    }
}

/// Per-accepted-fit flags (spec 2026-10-07 §3 F-0), persisted as the `.athf` record's flags byte
/// (`stacking::fits_artifact`). `SATURATED` is set from Task 8 (the measure path's saturation verdict), `BETA_AT_CAP`
/// from Task 9, `EXTENDED` from Task 10b (the matched filter's knot test), `SIBLING_POINT` from Plan D D2c (PD-30),
/// `BLEND_NEIGHBOUR` from Plan D D3 (PD-36). A bit this build does not name is kept as it is (a newer writer's flag
/// survives a round trip).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[cfg_attr(feature = "serde", serde(transparent))]
pub struct StarFlags(pub u8);

impl StarFlags {
    /// The star's core is clipped (F-3).
    pub const SATURATED: StarFlags = StarFlags(1);
    /// The star's β sits at a bound of `super::beta::BETA_BOUNDS`. On the released path (F-4, Task 9) it is set on every
    /// star fitted at a frame β that sits at a bound, never under a caller's fixed β; on the fit of record (`fit::one`)
    /// it is set per star, when that star's own free β ended at a bound.
    pub const BETA_AT_CAP: StarFlags = StarFlags(2);
    /// The star's seed is not a point source (F-10, Task 10b ruling A3: the knot test's zero-sum ratio): it is fitted
    /// and kept. On the released path it also leaves the β sample, `c`'s qualifiers and the frame statistic, as a
    /// saturated star does (P3). On the fit of record it leaves `c`'s qualifiers and the ring width only: an extended
    /// seed that is accepted votes by the ordinary rule and is in the β, shape and frame figures (spec §4.5, R6 is
    /// reverted).
    pub const EXTENDED: StarFlags = StarFlags(4);
    /// Set on an [`StarFlags::EXTENDED`] fit of a three-plane image that has a point-like seed of another plane within the
    /// point-source screen's radius (Plan D D2c, PD-30; PD-9's test, run on every extended kept fit): the knot flag took a
    /// star the colour image's other planes see as a point. `c`'s sample takes such a fit back (PD-9) and the frame-common
    /// star set may read it ([`StarFlags::in_common_set`]); the frame statistic, the β sample and [`StarFlags::in_statistic`]
    /// still leave it out. Never set without `EXTENDED`.
    pub const SIBLING_POINT: StarFlags = StarFlags(8);
    /// A fit the blend refusal (`refuse_blends`) refused lies within the frame-common star set's isolation radius of this
    /// kept fit (Plan D D3, PD-36): [`CORRECTION_ISOLATION_PER_FIELD_FWHM`](super::photometry::CORRECTION_ISOLATION_PER_FIELD_FWHM)
    /// x the plane's frame FWHM, the very radius `stacking::common_set::candidates` isolates with, read off the persisted
    /// `fwhm_px` (`finish_working` sets the bit after the frame statistic, `mark_blend_neighbours`). A refused fit leaves
    /// the `.athf`, so without the bit the set would see its kept neighbour as isolated, which it was not before D3 (the refused
    /// fit was a kept neighbour then); the set reads the bit as "not isolated". It changes nothing else:
    /// [`StarFlags::in_statistic`], [`StarFlags::in_common_set`] and every sum leave it out. Set only by the stacking Measure
    /// (`finish_working`), never by the Analysis budget path, never by LN's refits.
    pub const BLEND_NEIGHBOUR: StarFlags = StarFlags(16);
    /// The fit of record accepted the star and it votes for the frame figure (spec §4.5): its aperture SNR is at least
    /// ν₀ and it carries none of saturated, faint, β fixed, Gaussian-limit refused or weak, β at the upper bound.
    /// Set by `fit::one`; the released path never sets it.
    pub const VOTER: StarFlags = StarFlags(32);
    /// The fit is in the star limit's block (spec §4.6): the driver sets it on every fit that RAN in the block
    /// (a visited seed the screen or the window refused has none), at weight 1, voter or not. Set by the driver, never
    /// by one star's fit.
    pub const BLOCK: StarFlags = StarFlags(64);
    /// The fit of record refit the star as a Gaussian, the Moffat's β → ∞ limit (spec §4.4): its β sat at the upper
    /// bound and the Gaussian limit was fitted (the flag is set at the switch, so it stays on a refit that is refused
    /// or does not vote). Its [`StarFit::beta`] is NaN.
    pub const GAUSSIAN: StarFlags = StarFlags(128);

    pub const fn bits(self) -> u8 {
        self.0
    }

    pub const fn contains(self, other: StarFlags) -> bool {
        self.0 & other.0 == other.0
    }

    pub const fn is_empty(self) -> bool {
        self.0 == 0
    }

    /// [`StarFlags::SATURATED`] is set (F-3): the β sample and the frame statistic skip the star.
    pub const fn saturated(self) -> bool {
        self.contains(StarFlags::SATURATED)
    }

    /// [`StarFlags::BETA_AT_CAP`] is set (F-4): the star was fitted at a frame β that sits at a bound of
    /// `super::beta::BETA_BOUNDS`.
    pub const fn beta_at_cap(self) -> bool {
        self.contains(StarFlags::BETA_AT_CAP)
    }

    /// [`StarFlags::EXTENDED`] is set (F-10): the β sample, `c`'s qualifiers and the frame statistic skip the star.
    pub const fn extended(self) -> bool {
        self.contains(StarFlags::EXTENDED)
    }

    /// [`StarFlags::SIBLING_POINT`] is set (Plan D D2c, PD-30): the fit is extended on its own plane and a point-like seed
    /// of another plane lies at its position.
    pub const fn sibling_point(self) -> bool {
        self.contains(StarFlags::SIBLING_POINT)
    }

    /// [`StarFlags::BLEND_NEIGHBOUR`] is set (Plan D D3, PD-36): a Blend-refused fit lay within the set's isolation radius of
    /// the fit.
    pub const fn blend_neighbour(self) -> bool {
        self.contains(StarFlags::BLEND_NEIGHBOUR)
    }

    /// [`StarFlags::VOTER`] is set: the fit of record counts the star in the frame figure.
    pub const fn voter(self) -> bool {
        self.contains(StarFlags::VOTER)
    }

    /// [`StarFlags::BLOCK`] is set: the star belongs to the star limit's block.
    pub const fn block(self) -> bool {
        self.contains(StarFlags::BLOCK)
    }

    /// [`StarFlags::GAUSSIAN`] is set: the fit is the Gaussian limit.
    pub const fn gaussian(self) -> bool {
        self.contains(StarFlags::GAUSSIAN)
    }

    /// The star is one the frame statistic and `c`'s qualifiers read: neither saturated (F-3) nor extended (F-10, P3).
    pub const fn in_statistic(self) -> bool {
        !self.saturated() && !self.extended()
    }

    /// The star is one the frame-common star set may read (Plan D D2c, PD-30): not saturated, and not extended unless a
    /// point-like seed of another plane rescues it ([`StarFlags::SIBLING_POINT`]). `in_statistic()` is unchanged.
    pub const fn in_common_set(self) -> bool {
        !self.saturated() && (!self.extended() || self.sibling_point())
    }

    /// The named flags set, in bit order, as the probe's star lines write them (`"saturated"`, `"betaAtCap"`,
    /// `"extended"`, `"siblingPoint"`, `"blendNeighbour"`, `"voter"`, `"block"`, `"gaussian"`).
    pub fn names(self) -> Vec<&'static str> {
        [
            (StarFlags::SATURATED, "saturated"),
            (StarFlags::BETA_AT_CAP, "betaAtCap"),
            (StarFlags::EXTENDED, "extended"),
            (StarFlags::SIBLING_POINT, "siblingPoint"),
            (StarFlags::BLEND_NEIGHBOUR, "blendNeighbour"),
            (StarFlags::VOTER, "voter"),
            (StarFlags::BLOCK, "block"),
            (StarFlags::GAUSSIAN, "gaussian"),
        ]
        .into_iter()
        .filter(|(f, _)| self.contains(*f))
        .map(|(_, n)| n)
        .collect()
    }
}

impl BitOr for StarFlags {
    type Output = StarFlags;
    fn bitor(self, rhs: StarFlags) -> StarFlags {
        StarFlags(self.0 | rhs.0)
    }
}

impl BitOrAssign for StarFlags {
    fn bitor_assign(&mut self, rhs: StarFlags) {
        self.0 |= rhs.0;
    }
}

#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[cfg_attr(feature = "serde", serde(rename_all = "camelCase"))]
pub struct StarFit {
    pub x: f64,
    pub y: f64,
    pub background: f64,
    pub amplitude: f64,
    /// The MAJOR axis's FWHM: `fwhm_x >= fwhm_y` on every accepted fit (F-2, canonical axes).
    pub fwhm_x: f64,
    pub fwhm_y: f64,
    /// The FWTMs follow the FWHMs: `fwtm_x` is the major axis's.
    pub fwtm_x: f64,
    pub fwtm_y: f64,
    /// Angle of the major (`fwhm_x`) axis from the image x axis, radians, in `[-π/2, π/2)` (F-2). A fit decoded from
    /// a `fits` artifact written before Plan A keeps the fitter's own axis order; such a file is stale by
    /// `MEASURE_VERSION`.
    pub theta: f64,
    pub beta: f64,
    /// Normalized fit residual. On the released path `sqrt(cost/n)/amplitude`; on the fit of record (`fit::one`) spec
    /// §5.3's definition, `sqrt(Σ (d − m)² / n) / A`, unweighted, over the pixels the final fit's quality step keeps
    /// (the cost the solver minimises there is the weighted one, so it is not this number).
    pub residual: f64,
    /// The star's flux (F-5, Task 10): the fitted model's flux inside its FWTM ellipse
    /// ([`super::photometry::model_flux_in_fwtm`]) times the plane's aperture correction
    /// ([`FitOutcome::aperture_correction`]; 1 when it is `None`). Before Plan A Task 10, the background-subtracted
    /// pixel sum inside that ellipse.
    pub signal: f64,
    /// Analytic area of that ellipse, `π·(k/2)²·fwtm_x·fwtm_y`.
    pub area: f64,
    /// Mean of the five brightest finite pixels in the fit's sampling
    /// region (spec 2026-10-04 L-12) — the peak the LN star selection
    /// judges SNR on. Not persisted: NaN on a fit decoded from the `fits`
    /// artifact.
    #[cfg_attr(feature = "serde", serde(skip, default = "not_measured"))]
    pub peak5: f64,
    /// B_i (Task 10b, F-10, ruling B2): the star's aperture-scale sky, the plain mean of its present pixels at
    /// `10F ≤ d ≤ 12F` from the fitted centre outside every seed's `3F` disc (R6's ring,
    /// [`super::photometry::ring_sky`]), in the fit's units; `c` reads it, Task 11's SNR and HFR will. Not persisted:
    /// NaN on a decoded fit, and where the ring holds fewer than 8 present pixels.
    #[cfg_attr(feature = "serde", serde(skip, default = "not_measured"))]
    pub sky_ring: f64,
    /// σ_i (ruling B4): the RMS of `v − B_i` over B_i's own pixels. Not persisted: NaN where `sky_ring` is.
    #[cfg_attr(feature = "serde", serde(skip, default = "not_measured"))]
    pub sky_ring_sigma: f64,
    /// n_i: the ring pixels B_i and σ_i read; 0 where the ring is missing. Not persisted.
    #[cfg_attr(feature = "serde", serde(skip))]
    pub sky_ring_n: u32,
    /// The star's aperture SNR (F-6, Task 11, [`super::photometry::star_snr`]): `S / sigma_S` over the star's own ring
    /// sky and noise. It reads neither `signal` nor `c` and is read BEFORE `c` (the SNR floor of the correction's sample:
    /// `snr_pass` runs before `aperture_correction` inside `ring_and_correction`), and again when a ring is re-read
    /// ([`super::correct_at_ring`]). Every accepted fit carries one, saturated and extended included (R11-5); NaN
    /// without a ring. Not persisted (NaN on a decoded fit), like `peak5`.
    #[cfg_attr(feature = "serde", serde(skip, default = "not_measured"))]
    pub snr: f64,
    /// The star's aperture sum (Plan D D2c, PD-30): `S = sum (v - B_i)` over the present pixels whose centres lie within
    /// `3 * ring_fwhm` of the fitted centre (the frame's ring width: one radius for every fit of the plane, no fit width
    /// in it), the star's ring sky, in the fit's units. It is read in [`hfr_pass`]'s walk
    /// ([`super::photometry::hfr_scan`]); NaN where the 3 F disc leaves the plane or holds a non-finite or masked pixel, and
    /// without a ring sky. It carries neither `signal`'s model nor `c`: the common-set weight reads it
    /// ([`crate::stacking::common_set`]); every other reader keeps `signal`. The SNR stays at 1.5 F. Persisted in the `fits`
    /// artifact (version 3).
    #[cfg_attr(feature = "serde", serde(skip, default = "not_measured"))]
    pub ap_sum: f64,
    /// The star's half-flux radius, px (F-6, Task 11, [`super::photometry::hfr`]): NaN without a ring, or when the `5F`
    /// circle holds less than half of `signal`. Not persisted.
    #[cfg_attr(feature = "serde", serde(skip, default = "not_measured"))]
    pub hfr: f64,
    /// [`StarFlags`]: written and read as the `.athf` flags byte; a fit decoded from a file written before Plan A
    /// Task 4 (whose byte is 0) reads none.
    #[cfg_attr(feature = "serde", serde(default))]
    pub flags: StarFlags,
    /// The effective FWHM of the fit's PSF: the model convolved with the 1 × 1 px box, the half maximum read along both
    /// axes, their geometric mean (Anderson & King 2000; the fit of record, `fit::one`). `None` (not measured) unless the
    /// star votes, and on every fit of the released path (the record writes NaN there; `None` keeps `StarFit`'s equality,
    /// a NaN is not equal to itself, and leaves no number that could be taken for a width). Not persisted.
    #[cfg_attr(feature = "serde", serde(skip))]
    pub fwhm_eff: Option<f64>,
    /// The aperture SNR the star's seed had before its fit (the screen's, spec §4.6); `None` (not measured) where no
    /// screen ran. A measured value can be 0, negative or NaN (a screen with no sky or ring estimate, or a saturated start window), which is why it is no sentinel.
    /// Not persisted.
    #[cfg_attr(feature = "serde", serde(skip))]
    pub pre_snr: Option<f64>,
    /// σ_d, the noise of one component of the star's ellipticity χ = d·e^{2iθ}, from the fit's own covariance at its
    /// solution (spec §4.5; `fit::one::sigma_of_matrix`). Set for a voter; `None` where the matrix cannot give one
    /// (a diagonal not finite or not positive, a failed Cholesky pivot, a variance not finite or not positive) and
    /// for every fit that does not vote or was not fitted by the fit of record. Not persisted.
    #[cfg_attr(feature = "serde", serde(skip))]
    pub sigma_d: Option<f64>,
    /// The star's weight in the frame figure under the star limit (spec §4.6): 1 until the driver sets it (`plane`: 1 in the block, R / visited in the rest, 0 for a seed the limit did not visit).
    /// Not persisted.
    #[cfg_attr(feature = "serde", serde(skip, default = "unit_weight"))]
    pub weight: f64,
}

#[cfg(feature = "serde")]
fn not_measured() -> f64 {
    f64::NAN
}

#[cfg(feature = "serde")]
fn unit_weight() -> f64 {
    1.0
}

impl StarFit {
    /// The near/far sky difference `b − B_i` (Task 10b, ruling B1: the fit's free local background against its
    /// aperture-scale ring sky): the structured-sky diagnostic. NaN where the ring is missing.
    pub fn sky_offset(&self) -> f64 {
        self.background - self.sky_ring
    }
    pub fn mean_flux(&self) -> f64 {
        self.signal / self.area
    }
    pub fn fwhm(&self) -> f64 {
        (self.fwhm_x * self.fwhm_y).sqrt()
    }
    pub fn eccentricity(&self) -> f64 {
        let (a, b) = if self.fwhm_x >= self.fwhm_y {
            (self.fwhm_x, self.fwhm_y)
        } else {
            (self.fwhm_y, self.fwhm_x)
        };
        if a <= 0.0 {
            0.0
        } else {
            (1.0 - (b / a).powi(2)).max(0.0).sqrt()
        }
    }
}

/// The aperture correction a mosaic's green sites measured, reported apart from the fits (OSC zero point, spec §5.1):
/// the median `c`, the stars it is over (at most 64) and its standard error; `None` / 0 when it was not asked for;
/// `c` `None` with the qualifier count (1 to 4) when fewer than 5 stars qualified.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub(crate) struct ReportedAperture {
    pub(crate) correction: Option<f64>,
    pub(crate) stars: usize,
    pub(crate) se: Option<f64>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct FitOutcome {
    pub fits: Vec<StarFit>,
    /// Seeds handed in.
    pub seeds: usize,
    /// The seeds not accepted, by reason (F-0): `refused.accounted(fits.len()) == seeds` (ruling F13).
    pub refused: RefusalCounts,
    /// The width (FWHM, px) the aperture correction's radius scales with and the point-source screen reads: the
    /// measurement's frame figure (the ring width when the caller gives none).
    pub field_fwhm: f64,
    /// The aperture correction `c` every fit's `signal` carries (F-5, Task 10): the plane's own
    /// ([`super::FluxCorrection::FromPlane`]) or the caller's ([`super::FluxCorrection::Given`]). `None` = `c = 1`:
    /// no fit, or fewer than 5 isolated unsaturated stars qualified.
    pub aperture_correction: Option<f64>,
    /// The qualifying stars the plane's own `aperture_correction` is the median over (at most 64); 0 for a caller's.
    pub aperture_stars: usize,
    /// The standard error of the median `aperture_correction` is, from the ratios' MAD (`1.2533 * 1.4826 * MAD /
    /// sqrt(n)`); `None` where `c` was not measured on the plane's own ratios.
    pub aperture_se: Option<f64>,
    /// What the plane's own `aperture_correction` screened out (the point-source and SNR counts) and the ratios it took
    /// its median over (Plan B B4, PB-12' / PB-13'); empty for a caller's `c` and where no ratio was read.
    pub aperture_screens: super::photometry::ApertureScreens,
    /// The aperture correction measured on a mosaic's green sites and reported, never applied (OSC zero point, spec
    /// §5.1); empty on every path that did not ask for it ([`Correction::report_aperture`]). Crate-private: the
    /// public surface is `PlaneMeasurement`'s reported aperture correction.
    pub(crate) reported_aperture: ReportedAperture,
    /// The accepted fits without a ring sky B_i (Task 10b, F-10: fewer than 8 present ring pixels, or no ring width on
    /// the plane); their `sky_ring` and `sky_ring_sigma` are NaN and `sky_ring_n` 0.
    pub ring_sky_missing: usize,
    /// The seed each fit came from, in `fits` order (`fits[k]` is seed `fit_seeds[k]`'s): what a later re-read of the
    /// ring sky and `c` at another ring width needs (LN's pair-common arm, [`super::correct_at_ring`]; no second fit).
    pub fit_seeds: Vec<usize>,
    /// The ring width F the fits' ring skies B_i and `c` were read at ([`super::photometry::ring_skies`]: the caller's
    /// `ring_fwhm`, else the plane's frame FWHM over the kept fits neither saturated nor extended); `None` when no ring
    /// width existed (no fit in the statistic). The one owner of that width: LN's pair-common arm reads it here.
    pub ring_fwhm: Option<f64>,
    /// The fitted centre of every fit the blend refusal refused ([`refuse_blends`]), in the order it refused them; empty where
    /// the rule is off. The kept fits do not name them (a refused fit is not kept): `finish_working` marks the kept fits near
    /// one with [`StarFlags::BLEND_NEIGHBOUR`] once the frame FWHM the radius reads is known (Plan D D3, PD-36).
    pub blend_refused: Vec<(f64, f64)>,
}

/// Full width at tenth maximum of a Moffat profile, `2α√(10^{1/β} − 1)`.
pub fn fwtm_from_alpha(alpha: f64, beta: f64) -> f64 {
    2.0 * alpha * (10f64.powf(1.0 / beta) - 1.0).sqrt()
}

/// The width-start box's radius per field FWHM (PA-12): the box of radius `⌈2·F_field⌉` px in which the width start's
/// readability gate and moments are read; a seed whose box leaves the image is refused `OutsideImage` (PA-18).
const WIDTH_START_BOX_PER_FIELD: f64 = 2.0;
/// The width start reads the star's own half-maximum width only when its peak stands at least this many σ_rim above the
/// width-start box's rim; a fainter star starts from the field width (Task 6b round 1, ruling R1).
pub(super) const WIDTH_START_MIN_PEAK_SNR: f64 = 10.0;
/// `F_start`'s clamp, px (PA-12).
const WIDTH_START_MIN_PX: f64 = 0.6;
const WIDTH_START_MAX_PX: f64 = 40.0;
/// The region's start radius, `max(3, ⌈1.5·F_start⌉)` px (PA-12).
const REGION_START_PER_WIDTH: f64 = 1.5;
const REGION_START_MIN_PX: i64 = 3;
/// The region's cap, `clamp(⌈6·F_start⌉, 6, 96)` px, and never past the image border (PA-12; spec §3 F-1: ≥ 6 FWHM,
/// cap 96 px).
const REGION_MAX_PER_WIDTH: f64 = 6.0;
const REGION_MAX_MIN_PX: i64 = 6;
const REGION_MAX_MAX_PX: i64 = 96;
/// A region with fewer present pixels than this is refused `TooFewPixels`.
const MIN_REGION_PIXELS: usize = 10;
/// The donut test (Task 6b): a star whose 3×3 core mean is below this fraction of its 1-px ring's mean is refused
/// `Donut`.
const DONUT_CORE_TO_RING: f64 = 0.8;
/// The donut ring's radius floor, px: the ring sits at `max(1.5, √(σ_major·σ_minor))` of the width-start box's moments
/// about the local centre (round 3, ruling R8; the fold check's floor — unfloored, a real star of FWHM ≤ 2.0 would be
/// refused).
const DONUT_RING_MIN_RADIUS_PX: f64 = 1.5;
/// The donut test's local centre (round 3, ruling R7): an iterated centroid of `max(v − b0, 0)` in a window of radius
/// `max(1.5, F_start)` about the current centre, from the seed, at most 3 iterations, stopping on a move under 0.1 px.
const LOCAL_CENTRE_MIN_WINDOW_PX: f64 = 1.5;
const LOCAL_CENTRE_ITERATIONS: usize = 3;
const LOCAL_CENTRE_MIN_MOVE_PX: f64 = 0.1;

/// Whether pixel `i` is present: finite, and not `false` in the mask (Task 6a).
#[inline]
fn present(data: &[f32], mask: Option<&[bool]>, i: usize) -> bool {
    data[i].is_finite() && mask.map_or(true, |m| m[i])
}

/// Pushes the present (finite, unmasked) pixels of row `y`, columns `xs`, onto `scratch`.
/// `xs` is a plain range (inclusive or not) so both a full-width row and a
/// side-strip's narrow one share this loop.
fn push_finite_row(
    data: &[f32],
    mask: Option<&[bool]>,
    w: usize,
    y: i64,
    xs: impl Iterator<Item = i64>,
    scratch: &mut Vec<f32>,
) {
    let row = y as usize * w;
    for x in xs {
        let i = row + x as usize;
        if present(data, mask, i) {
            scratch.push(data[i]);
        }
    }
}

/// Median of the `(2r+1)²` square centred on `(cx, cy)`, non-finite and masked
/// pixels skipped, and the largest pixel this call appended (`−∞` when it
/// appended none). `None` when the square holds no present pixel.
///
/// `scratch` is the running multiset the caller ([`grow_region`]) grows
/// as it grows `r`: when `prev_r` is `Some`, `scratch` already holds the
/// finite pixels of the smaller `(2*prev_r+1)²` square and only the RING
/// newly exposed between `prev_r` and `r` is appended — the two squares
/// share a centre and the region only ever grows `r`, so that ring
/// is the exact set difference of the two squares, each pixel entering the
/// multiset exactly once. `prev_r = None` rebuilds the square from
/// scratch (the growth loop's first radius). Either way the resulting
/// multiset is identical to a full rebuild at `r` — a median does not
/// depend on insertion order. The appended pixels' maximum is read before
/// the median reorders the multiset.
#[allow(clippy::too_many_arguments)]
fn region_median(
    data: &[f32],
    mask: Option<&[bool]>,
    w: usize,
    cx: i64,
    cy: i64,
    prev_r: Option<i64>,
    r: i64,
    scratch: &mut Vec<f32>,
) -> Option<(f64, f64)> {
    let appended_from = match prev_r {
        None => {
            scratch.clear();
            for y in cy - r..=cy + r {
                push_finite_row(data, mask, w, y, cx - r..=cx + r, scratch);
            }
            0
        }
        Some(pr) => {
            debug_assert!(r > pr, "the region only ever grows r");
            let from = scratch.len();
            // Top and bottom strips: full new width, the rows the smaller
            // square did not cover at all.
            for y in cy - r..cy - pr {
                push_finite_row(data, mask, w, y, cx - r..=cx + r, scratch);
            }
            for y in (cy + pr + 1)..=(cy + r) {
                push_finite_row(data, mask, w, y, cx - r..=cx + r, scratch);
            }
            // Left and right strips: the smaller square's own row range,
            // the new columns only.
            for y in cy - pr..=cy + pr {
                push_finite_row(data, mask, w, y, cx - r..cx - pr, scratch);
                push_finite_row(data, mask, w, y, (cx + pr + 1)..=(cx + r), scratch);
            }
            from
        }
    };
    if scratch.is_empty() {
        return None;
    }
    let max = scratch[appended_from..]
        .iter()
        .fold(f64::NEG_INFINITY, |m, &v| m.max(v as f64));
    Some((median_in_place(scratch) as f64, max))
}

/// Median of the present pixels on the outer 1-px rim of the `(2r+1)²` square
/// centred on `(cx, cy)` — the pixels at Chebyshev distance exactly `r`
/// (`r = 0`: the centre pixel). `None` when the rim holds no present pixel.
/// `buf` is scratch, cleared first.
fn rim_median(
    data: &[f32],
    mask: Option<&[bool]>,
    w: usize,
    cx: i64,
    cy: i64,
    r: i64,
    buf: &mut Vec<f32>,
) -> Option<f64> {
    buf.clear();
    if r == 0 {
        push_finite_row(data, mask, w, cy, cx..=cx, buf);
    } else {
        push_finite_row(data, mask, w, cy - r, cx - r..=cx + r, buf);
        push_finite_row(data, mask, w, cy + r, cx - r..=cx + r, buf);
        for y in cy - r + 1..cy + r {
            push_finite_row(data, mask, w, y, cx - r..=cx - r, buf);
            push_finite_row(data, mask, w, y, cx + r..=cx + r, buf);
        }
    }
    if buf.is_empty() {
        return None;
    }
    Some(median_in_place(buf) as f64)
}

/// The sampling region (PA-12, spec §3 F-1): start at `r_start` and grow, one
/// step at a time up to `r_max`, while the square's median `m_r` stands above
/// the median of its own outer 1-px rim `s_r` by more than
/// `FitParams::region_growth_contrast` of the square's peak above that rim —
/// `(m_r − s_r) > 0.01·(max − s_r)`. The growth is judged on (median − local
/// sky), not on the absolute median, so a bright or sloping sky does not stop it
/// early, and a region that still holds the star's light in its median keeps
/// growing.
///
/// Returns the final radius and its rim median `s_r` — the fit's background
/// start `b0` (F-7: the sky under the star read where the star is not). A rim
/// with no present pixel (every one non-finite or masked) leaves the square's own
/// median as the level, so the growth stops there. `(r_start, NaN)` when the
/// starting square holds no present pixel.
#[allow(clippy::too_many_arguments)]
fn grow_region(
    data: &[f32],
    mask: Option<&[bool]>,
    w: usize,
    cx: i64,
    cy: i64,
    r_start: i64,
    r_max: i64,
    p: &FitParams,
    scratch: &mut FitScratch,
) -> (i64, f64) {
    let step = p.region_growth_step_px.max(1) as i64;
    let mut r = r_start;
    let Some((mut m, mut max)) = region_median(data, mask, w, cx, cy, None, r, &mut scratch.region)
    else {
        return (r, f64::NAN);
    };
    loop {
        let s = rim_median(data, mask, w, cx, cy, r, &mut scratch.rim).unwrap_or(m);
        if r + step > r_max || !(m - s > p.region_growth_contrast * (max - s)) {
            return (r, s);
        }
        let next = r + step;
        // `scratch.region` holds exactly the square at `r` — that IS `prev_r`.
        let Some((m_next, max_next)) =
            region_median(data, mask, w, cx, cy, Some(r), next, &mut scratch.region)
        else {
            return (r, s);
        };
        r = next;
        m = m_next;
        max = max.max(max_next);
    }
}

/// Per-worker scratch [`fit_one`] reuses across seeds instead of
/// allocating fresh buffers every call: the region's running multiset
/// (`region`), the rim medians' buffer (`rim`) and the stamp's pixels (`px`,
/// the width-start box's first, then the region's). [`fit_all_outcomes`] hands one
/// instance to each rayon worker via `map_init` (a thread-local, one instance
/// per worker for the whole call, not per seed). Every buffer is
/// `clear()`ed at the point it starts being rebuilt for a new seed, so a
/// worker's retained capacity is invisible to the numbers: the content is
/// always exactly what a fresh, empty `Vec` would have accumulated.
///
/// Crate-visible from Task 8 because [`super::photometry::saturation_verdict`] takes it (its fields stay the
/// module's): the verdict pass hands each worker's instance to the verdict, which builds its fit's pixels in `verdict`.
#[derive(Default)]
pub(crate) struct FitScratch {
    pub(super) region: Vec<f32>,
    pub(super) rim: Vec<f32>,
    pub(super) px: Vec<PixelSample>,
    /// The saturation verdict fit's pixels: the region's below the level, conditioned (F-3).
    pub(super) verdict: Vec<PixelSample>,
}

/// What [`fit_one`] records about one seed beside its result: [`FitDiagnostics`] without the seed index and the
/// final outcome, which only the duplicate drop settles.
#[derive(Debug, Clone, Copy)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
struct FitTrace {
    region_radius: u16,
    background_start: f64,
    width_start: f64,
    growth_steps: u8,
    pixels_used: u32,
    converged: bool,
    /// The width start's readability gate passed (false when the seed was refused before it ran).
    readable: bool,
}

impl FitTrace {
    /// Until the region grows, its radius reads the width-start box's; the start width and background read NaN.
    fn before_region(field_width: f64) -> FitTrace {
        let rb = width_start_box_radius(field_width);
        FitTrace {
            region_radius: rb.min(u16::MAX as i64) as u16,
            background_start: f64::NAN,
            width_start: f64::NAN,
            growth_steps: 0,
            pixels_used: 0,
            converged: false,
            readable: false,
        }
    }
}

/// The star's width start: its FWHM `F_start` (its own half-maximum width where readable, else the field width —
/// Task 6b round 1, ruling R1) and the width-start box's rim median, the level the donut test's ring radius reads the
/// box's moments above (round 3, ruling R8).
#[derive(Debug, Clone, Copy)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
struct WidthStart {
    fwhm: f64,
    /// The median of the box's outer 1-px rim; NaN when the rim holds no present pixel.
    level: f64,
    /// The A-g readability gate passed: the star's peak stands at least 10 σ_rim above the box's rim.
    readable: bool,
}

/// The radius of a field width's width-start box, `⌈2·F_field⌉` px (PA-12),
/// at least 1.
fn width_start_box_radius(field_width: f64) -> i64 {
    ((WIDTH_START_BOX_PER_FIELD * field_width).ceil() as i64).max(1)
}

/// The width start (PA-12 as amended by Task 6b round 1, ruling R1), in the box of radius `rb` about `(cx, cy)`
/// (the caller has checked that it lies inside the image): `F_start` is the star's own half-maximum width
/// ([`own_halfmax_width`], PA-17's estimator) when the star is readable — its peak stands at least 10 σ above the box's
/// rim, `(max − level)/σ_rim ≥ 10` with `level` the median and `σ_rim` = 1.4826·MAD of the box's outer 1-px rim (a rim
/// with no spread reads any peak above it as readable) — and the field width otherwise, or when the half-maximum width
/// does not read; clamped to [0.6, 40] px. The plan's second moments read every star wide (1.3× on bright stars, 2–3×
/// on faint ones: the clipped noise of the box); the half-maximum width, judged on truth before any bar was read, reads
/// 0.92–1.09× in every Fisher bin of `sharp/m4/f{2.6,8,16}` and `sharp/gauss/f8` and the two populations of a mixed
/// field at their own widths. The start shape is not read here (round 3, ruling R9: [`start_shape`]).
#[allow(clippy::too_many_arguments)]
fn width_start(
    data: &[f32],
    mask: Option<&[bool]>,
    w: usize,
    h: usize,
    seed: &Seed,
    cx: i64,
    cy: i64,
    rb: i64,
    field_width: f64,
    scratch: &mut FitScratch,
) -> WidthStart {
    let mut start = WidthStart {
        fwhm: field_width.clamp(WIDTH_START_MIN_PX, WIDTH_START_MAX_PX),
        level: f64::NAN,
        readable: false,
    };
    let Some(level) = rim_median(data, mask, w, cx, cy, rb, &mut scratch.rim) else {
        return start;
    };
    start.level = level;
    // `rim_median` left the rim's present pixels in `scratch.rim` (reordered, the same multiset).
    let sigma_rim = (MAD_TO_SIGMA * mad_about(&scratch.rim, level as f32)) as f64;
    // The readability gate reads the width-start box maximum, kept by measurement (t06b-m2-check, 2026-10-08): the
    // star's-own-peak alternative lost 547 fits and read same-star fwhm worse.
    let mut peak = f64::NEG_INFINITY;
    for y in cy - rb..=cy + rb {
        for x in cx - rb..=cx + rb {
            let i = y as usize * w + x as usize;
            if present(data, mask, i) {
                peak = peak.max(data[i] as f64);
            }
        }
    }
    let readable = if sigma_rim > 0.0 {
        (peak - level) / sigma_rim >= WIDTH_START_MIN_PEAK_SNR
    } else {
        peak > level
    };
    start.readable = readable;
    if readable {
        if let Some(own) = own_halfmax_width(data, w, h, seed.x, seed.y, mask) {
            start.fwhm = own.clamp(WIDTH_START_MIN_PX, WIDTH_START_MAX_PX);
        }
    }
    start
}

/// The donut test's local centre (round 3, ruling R7): from `seed`, the centroid of `max(v − b0, 0)` over the present
/// pixels inside the image whose centres lie within `window` of the current centre, at most 3 times, stopping on a move
/// under 0.1 px; a window with no positive weight keeps the current centre. The window covers the object (`window =
/// max(1.5, F_start)`), so a Peak seed on a donut's annulus walks to its hole, and a bright neighbour outside it cannot
/// pull the centre off the star.
fn local_centre(
    data: &[f32],
    mask: Option<&[bool]>,
    w: usize,
    h: usize,
    seed: (f64, f64),
    window: f64,
    b0: f64,
) -> (f64, f64) {
    let (mut gx, mut gy) = seed;
    let reach = window.ceil() as i64 + 1;
    for _ in 0..LOCAL_CENTRE_ITERATIONS {
        let (px, py) = (gx.round() as i64, gy.round() as i64);
        let (mut sw, mut sx, mut sy) = (0.0f64, 0.0f64, 0.0f64);
        for y in py - reach..=py + reach {
            for x in px - reach..=px + reach {
                if x < 0 || y < 0 || x >= w as i64 || y >= h as i64 {
                    continue;
                }
                if (x as f64 - gx).hypot(y as f64 - gy) > window {
                    continue;
                }
                let i = y as usize * w + x as usize;
                if present(data, mask, i) {
                    let wt = (data[i] as f64 - b0).max(0.0);
                    sw += wt;
                    sx += wt * x as f64;
                    sy += wt * y as f64;
                }
            }
        }
        if !(sw > 0.0) {
            break;
        }
        let (nx, ny) = (sx / sw, sy / sw);
        let moved = (nx - gx).hypot(ny - gy);
        gx = nx;
        gy = ny;
        if moved < LOCAL_CENTRE_MIN_MOVE_PX {
            break;
        }
    }
    (gx, gy)
}

/// The donut ring's radius (round 3, ruling R8): `max(1.5, √(σ_major·σ_minor))` of the second moments of the width-start
/// box's present pixels (radius `rb` about `(cx, cy)`, weights `max(v − level, 0)`) taken about `centre` — the geometry
/// the brief's fold check computed (0.02 / 0.29 on the two donut families). Degenerate moments (no positive weight, no
/// rim level) fall back to `max(1.5, F_start/2.3548)`.
#[allow(clippy::too_many_arguments)]
fn ring_radius(
    data: &[f32],
    mask: Option<&[bool]>,
    w: usize,
    cx: i64,
    cy: i64,
    rb: i64,
    level: f64,
    centre: (f64, f64),
    f_start: f64,
) -> f64 {
    let fallback = DONUT_RING_MIN_RADIUS_PX.max(f_start / GAUSSIAN_FWHM_PER_SIGMA);
    if !level.is_finite() {
        return fallback;
    }
    let (gx, gy) = centre;
    let (mut sw, mut mxx, mut myy, mut mxy) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
    for y in cy - rb..=cy + rb {
        for x in cx - rb..=cx + rb {
            let i = y as usize * w + x as usize;
            if !present(data, mask, i) {
                continue;
            }
            let wt = (data[i] as f64 - level).max(0.0);
            let (dx, dy) = (x as f64 - gx, y as f64 - gy);
            sw += wt;
            mxx += wt * dx * dx;
            myy += wt * dy * dy;
            mxy += wt * dx * dy;
        }
    }
    if !(sw > 0.0) {
        return fallback;
    }
    let (mxx, myy, mxy) = (mxx / sw, myy / sw, mxy / sw);
    let disc = ((mxx - myy).powi(2) + 4.0 * mxy * mxy).sqrt();
    let (l1, l2) = (0.5 * (mxx + myy + disc), 0.5 * (mxx + myy - disc));
    if !(l2 > 0.0) || !l1.is_finite() {
        return fallback;
    }
    DONUT_RING_MIN_RADIUS_PX.max((l1 * l2).sqrt().sqrt())
}

/// The donut test's two means, both minus `b0`: the 3×3 core about the pixel nearest `centre`, and the 1-px ring
/// `R − ½ < d ≤ R + ½` about `centre` itself (round 3, ruling R8: half-open below, so at the radius floor 1.5 the cross
/// neighbours at d = 1, which the core holds, are not in the ring when the centre sits exactly on a pixel centre; an
/// offset of even 1e-12 px puts one of them at d > 1, inside the ring, so a knife edge remains on that one side — the
/// verdict is unharmed, every core/ring ratio sits well clear of 0.8). Only present pixels
/// inside the image count; `None` when the core or the ring holds none.
fn core_and_ring(
    data: &[f32],
    mask: Option<&[bool]>,
    w: usize,
    h: usize,
    centre: (f64, f64),
    radius: f64,
    b0: f64,
) -> Option<(f64, f64)> {
    let (gx, gy) = centre;
    let (px, py) = (gx.round() as i64, gy.round() as i64);
    let inside = |x: i64, y: i64| x >= 0 && y >= 0 && x < w as i64 && y < h as i64;
    let mean_minus_b0 = |pixels: &mut dyn Iterator<Item = (i64, i64)>| -> Option<f64> {
        let (mut sum, mut n) = (0.0f64, 0usize);
        for (x, y) in pixels {
            if !inside(x, y) {
                continue;
            }
            let i = y as usize * w + x as usize;
            if present(data, mask, i) {
                sum += data[i] as f64;
                n += 1;
            }
        }
        (n > 0).then(|| sum / n as f64 - b0)
    };
    let core = mean_minus_b0(
        &mut (-1i64..=1).flat_map(|dy| (-1i64..=1).map(move |dx| (px + dx, py + dy))),
    )?;
    let reach = (radius + 0.5).ceil() as i64;
    let on_ring = |&(x, y): &(i64, i64)| {
        let d = (x as f64 - gx).hypot(y as f64 - gy);
        d > radius - 0.5 && d <= radius + 0.5
    };
    let ring = mean_minus_b0(
        &mut (-reach..=reach)
            .flat_map(|dy| (-reach..=reach).map(move |dx| (px + dx, py + dy)))
            .filter(on_ring),
    )?;
    Some((core, ring))
}

/// The donut test (Task 6b; rounds 2–3, rulings R7 and R8): the core about the local centre ([`local_centre`], window
/// `max(1.5, F_start)` from the seed) against the ring at [`ring_radius`] about it ([`core_and_ring`]); a donut when
/// `core < 0.8·ring`. No verdict (`false`) when the core or the ring holds no present pixel. Judged on truth before any
/// bar: round 1's false donuts on `sharp/m4/f8.0` not refused, both donut families refused noise-free whether seeded at
/// the centre or on the annulus (worst core/ring 0.397), every real star of FWHM 1.2–16 at ≥ 1.119.
#[allow(clippy::too_many_arguments)]
fn is_donut(
    data: &[f32],
    mask: Option<&[bool]>,
    w: usize,
    h: usize,
    seed: &Seed,
    cx: i64,
    cy: i64,
    rb: i64,
    start: &WidthStart,
    b0: f64,
) -> bool {
    let window = LOCAL_CENTRE_MIN_WINDOW_PX.max(start.fwhm);
    let centre = local_centre(data, mask, w, h, (seed.x, seed.y), window, b0);
    let radius = ring_radius(data, mask, w, cx, cy, rb, start.level, centre, start.fwhm);
    core_and_ring(data, mask, w, h, centre, radius, b0)
        .is_some_and(|(core, ring)| core < DONUT_CORE_TO_RING * ring)
}

/// A seed's region as [`fit_one`] and the verdict pass ([`seed_pass`]) both read it (steps 1–3): the width-start
/// box radius `rb`, the width start, the starting and final radii and the rim median `b0` (PA-12).
#[derive(Debug, Clone, Copy)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
struct SeedRegion {
    cx: i64,
    cy: i64,
    rb: i64,
    start: WidthStart,
    r_start: i64,
    r: i64,
    b0: f64,
}

/// Steps 1–3 of [`fit_one`] (moved out unchanged for the verdict pass, Task 8): the PA-18 box admission (`None` =
/// `OutsideImage`), the width start and the PA-12 region with its rim median, recorded on `trace`.
#[allow(clippy::too_many_arguments)]
fn seed_region(
    data: &[f32],
    mask: Option<&[bool]>,
    w: usize,
    h: usize,
    seed: &Seed,
    field_width: f64,
    p: &FitParams,
    scratch: &mut FitScratch,
    trace: &mut FitTrace,
) -> Option<SeedRegion> {
    let rb = width_start_box_radius(field_width);
    let (cx, cy) = (seed.x.round() as i64, seed.y.round() as i64);
    if cx - rb < 0 || cy - rb < 0 || cx + rb >= w as i64 || cy + rb >= h as i64 {
        return None;
    }
    let start = width_start(data, mask, w, h, seed, cx, cy, rb, field_width, scratch);
    trace.width_start = start.fwhm;
    trace.readable = start.readable;
    let to_border = cx.min(cy).min(w as i64 - 1 - cx).min(h as i64 - 1 - cy);
    let r_max = ((REGION_MAX_PER_WIDTH * start.fwhm).ceil() as i64)
        .clamp(REGION_MAX_MIN_PX, REGION_MAX_MAX_PX)
        .min(to_border);
    let r_start = ((REGION_START_PER_WIDTH * start.fwhm).ceil() as i64)
        .max(REGION_START_MIN_PX)
        .min(r_max);
    let (r, b0) = grow_region(data, mask, w, cx, cy, r_start, r_max, p, scratch);
    let step = p.region_growth_step_px.max(1) as i64;
    // `r ≤ 96`, so the radius fits a u16.
    trace.region_radius = r as u16;
    trace.growth_steps = ((r - r_start) / step).clamp(0, u8::MAX as i64) as u8;
    trace.background_start = b0;
    Some(SeedRegion {
        cx,
        cy,
        rb,
        start,
        r_start,
        r,
        b0,
    })
}

/// The region's present pixels into `px` (cleared first), in stamp-centred coordinates (exact integers) and plane
/// values, row by row; returns the region's maximum and its five largest values, ascending (L-12's `peak5`).
fn gather_region(
    data: &[f32],
    mask: Option<&[bool]>,
    w: usize,
    cx: i64,
    cy: i64,
    r: i64,
    px: &mut Vec<PixelSample>,
) -> (f64, [f64; 5]) {
    let cap = ((2 * r + 1) * (2 * r + 1)) as usize;
    px.clear();
    px.reserve(cap);
    let mut peak = f64::NEG_INFINITY;
    // The five largest values seen, ascending (L-12's `peak5`).
    let mut top = [f64::NEG_INFINITY; 5];
    for y in cy - r..=cy + r {
        for x in cx - r..=cx + r {
            let i = y as usize * w + x as usize;
            if !present(data, mask, i) {
                continue;
            }
            let v64 = data[i] as f64;
            peak = peak.max(v64);
            if v64 > top[0] {
                top[0] = v64;
                top.sort_by(f64::total_cmp);
            }
            // F-2: stamp-centred coordinates (exact integers), the value
            // normalised by the caller once the start background and
            // amplitude are known.
            px.push(PixelSample {
                x: (x - cx) as f64,
                y: (y - cy) as f64,
                value: v64,
            });
        }
    }
    (peak, top)
}

/// One seed's verdict-pass entry (F-3): `None` when the seed is refused before its region (`OutsideImage`,
/// `TooFewPixels`) or as a `Donut` — [`fit_one`] refuses it again at the same step — else the verdict or
/// `MostlySaturated`.
pub(crate) type SeedVerdict = Option<Result<SaturationVerdict, RefusalReason>>;

/// Steps 1–4 of [`fit_one`] (admission, width start, region, donut test; the verdict pass runs them once per seed and
/// keeps the outcome, [`SeedPass`]): the region ([`seed_region`]), its present pixels gathered into `scratch.px` and
/// counted on `trace.pixels_used`, then `TooFewPixels` and the donut test ([`is_donut`]). Returns the region with its
/// maximum and its five largest values ([`gather_region`]).
#[allow(clippy::too_many_arguments)]
fn region_steps(
    data: &[f32],
    mask: Option<&[bool]>,
    w: usize,
    h: usize,
    seed: &Seed,
    field_width: f64,
    p: &FitParams,
    scratch: &mut FitScratch,
    trace: &mut FitTrace,
) -> Result<(SeedRegion, f64, [f64; 5]), RefusalReason> {
    let Some(reg) = seed_region(data, mask, w, h, seed, field_width, p, scratch, trace) else {
        return Err(RefusalReason::OutsideImage);
    };
    let (peak, top) = gather_region(data, mask, w, reg.cx, reg.cy, reg.r, &mut scratch.px);
    // The region's present pixels: at most (2r+1)² ≤ 193², so a u32 holds it.
    trace.pixels_used = scratch.px.len() as u32;
    if scratch.px.len() < MIN_REGION_PIXELS {
        return Err(RefusalReason::TooFewPixels);
    }
    if is_donut(
        data, mask, w, h, seed, reg.cx, reg.cy, reg.rb, &reg.start, reg.b0,
    ) {
        return Err(RefusalReason::Donut);
    }
    Ok((reg, peak, top))
}

/// One seed's record from the verdict pass (F-3; Task 8 fix wave, review "Cost"): the outcome of [`fit_one`]'s steps
/// 1–4 with the trace they wrote, and the seed's verdict. Steps 1–4 are pure functions of (data, mask, seed, field
/// width, params), so the frame's fits and every β-candidate pass on the same field width reuse the record instead of
/// recomputing the width start, the region's growth and the donut test; the numbers cannot move. They re-gather the
/// region's pixels: keeping them would hold (2r+1)² samples per seed against this record's ≈ 0.2 KB.
#[derive(Debug, Clone, Copy)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub(crate) struct SeedPass {
    /// The region, or the refusal at step 1, 3 or 4 (`OutsideImage`, `TooFewPixels`, `Donut`).
    region: Result<SeedRegion, RefusalReason>,
    /// What steps 1–4 recorded, `pixels_used` included.
    trace: FitTrace,
    /// `None` exactly when `region` is a refusal.
    pub(crate) verdict: SeedVerdict,
}

/// One seed's saturation verdict (spec §2.1, PA-23): [`fit_one`]'s steps 1–4 ([`region_steps`]) on the same field
/// width, then [`saturation_verdict`] on the unnormalised region in stamp coordinates, from the region's rim median
/// `b0` and the star's own `F_start`; kept with the steps' outcome ([`SeedPass`]).
#[allow(clippy::too_many_arguments)]
fn seed_pass(
    data: &[f32],
    mask: Option<&[bool]>,
    w: usize,
    h: usize,
    seed: &Seed,
    field_width: f64,
    plane: &SaturationPlane,
    p: &FitParams,
    scratch: &mut FitScratch,
) -> SeedPass {
    let mut trace = FitTrace::before_region(field_width);
    let reg = match region_steps(data, mask, w, h, seed, field_width, p, scratch, &mut trace) {
        Ok((reg, _, _)) => reg,
        Err(reason) => {
            return SeedPass {
                region: Err(reason),
                trace,
                verdict: None,
            }
        }
    };
    let region = std::mem::take(&mut scratch.px);
    let verdict = saturation_verdict(
        &region,
        seed.x - reg.cx as f64,
        seed.y - reg.cy as f64,
        reg.b0,
        reg.start.fwhm,
        reg.r as f64,
        plane,
        p,
        scratch,
    );
    scratch.px = region;
    SeedPass {
        region: Ok(reg),
        trace,
        verdict: Some(verdict),
    }
}

/// Every seed's verdict-pass record, in seed order (F-3). Runs on `pool` when given one, one [`FitScratch`] per worker
/// as [`fit_all_outcomes`] does. On [`SaturationPlane::UNTESTED`] each record's verdict is the bare bounded free-β
/// fit (the verdict path; a caller that ran no verdict takes its frame β from the pixel-integrated re-fit, F-4 E5,
/// [`integrated_beta_on_region`]).
#[allow(clippy::too_many_arguments)]
pub(super) fn seed_passes(
    data: &[f32],
    w: usize,
    h: usize,
    seeds: &[Seed],
    mask: Option<&[bool]>,
    field_width: f64,
    plane: &SaturationPlane,
    p: &FitParams,
    pool: Option<&Arc<rayon::ThreadPool>>,
) -> Vec<SeedPass> {
    let body = || {
        seeds
            .par_iter()
            .map_init(FitScratch::default, |scratch, s| {
                seed_pass(data, mask, w, h, s, field_width, plane, p, scratch)
            })
            .collect()
    };
    super::install_in_span(pool, body)
}

/// Is the offset `(dx, dy)` from a fit's centre inside its half-maximum contour (Task 10b ruling A4-2)? The contour is
/// the ellipse of semi-axes `(semi_x, semi_y)` (half the FWHMs) turned by `theta` — `(u/α_x)² + (v/α_y)² ≤ 2^(1/β) − 1`
/// in the fit's axes. One definition: the acceptance test, the verdict fit's `centred` and LN's seed link all read it.
#[doc(hidden)]
pub fn inside_half_max(dx: f64, dy: f64, semi_x: f64, semi_y: f64, theta: f64) -> bool {
    let (c, s) = (theta.cos(), theta.sin());
    let (u, v) = (dx * c + dy * s, -dx * s + dy * c);
    (u / semi_x).powi(2) + (v / semi_y).powi(2) <= 1.0
}

/// [`accept`]'s centre and region tests (math reference §1.4), shared with the verdict fit's `centred` (Task 10b ruling
/// A4) so the two read one definition: `CentreMoved` when the seed `(seed_x, seed_y)` lies outside the fitted star's own
/// half-maximum contour ([`inside_half_max`]; ruling A4-2: "is this fit the seed's star?" read at the FWHM's own
/// definition — a detection lies on its star's core, so its error is bounded by the core's half-widths, not by a fixed
/// number; at a round FWHM-3 star the contour is 1.5 px); `CentreAtRim` when the fitted centre sits outside the region
/// about `(cx, cy)` of radius `r` shrunk by `inner_margin` per side; `RegionTooSmall` when half the grown major FWTM
/// exceeds `r`. The fitted centre `(x0, y0)`, the seed and the region centre in one frame (image or stamp
/// coordinates); `alpha` the fitted `(α_x, α_y)` at `beta`, turned by `theta`.
pub(super) fn placement(
    (x0, y0): (f64, f64),
    (alpha_x, alpha_y): (f64, f64),
    beta: f64,
    (seed_x, seed_y): (f64, f64),
    (cx, cy, r): (f64, f64, f64),
    theta: f64,
    p: &FitParams,
) -> Result<(), RefusalReason> {
    let k = (2f64.powf(1.0 / beta) - 1.0).sqrt();
    if !inside_half_max(seed_x - x0, seed_y - y0, alpha_x * k, alpha_y * k, theta) {
        return Err(RefusalReason::CentreMoved);
    }
    // The fitted centre must sit inside the sampling region shrunk by
    // `inner_margin` per side (math reference §1.4): a star whose region
    // stayed narrow is one whose light the region barely contains.
    let inner = (1.0 - 2.0 * p.inner_margin) * r;
    if (x0 - cx).abs() > inner || (y0 - cy).abs() > inner {
        return Err(RefusalReason::CentreAtRim);
    }
    let fwtm = fwtm_from_alpha(alpha_x, beta).max(fwtm_from_alpha(alpha_y, beta));
    if 0.5 * p.growth * fwtm > r {
        return Err(RefusalReason::RegionTooSmall);
    }
    Ok(())
}

/// `theta` wrapped into `[-π/2, π/2)` (F-2): an axis is a line, so θ and θ ± π name the same one. A value already in
/// range is returned as it is.
fn canonical_theta(theta: f64) -> f64 {
    use std::f64::consts::{FRAC_PI_2, PI};
    if (-FRAC_PI_2..FRAC_PI_2).contains(&theta) {
        return theta;
    }
    let t = (theta + FRAC_PI_2).rem_euclid(PI) - FRAC_PI_2;
    // `rem_euclid` may round up to its divisor on a value just below a multiple of it.
    if t >= FRAC_PI_2 {
        t - PI
    } else {
        t
    }
}

/// The blend rule's guard (Plan C R-PC-10), in field widths: a seed closer than `BLEND_SEED_GUARD · F_field` to the
/// fit's own seed is a second local maximum of the same core, never a second star.
pub const BLEND_SEED_GUARD: f64 = 0.5;

/// The blend refusal (Plan C R-PC-10), run on the accepted fits before the duplicate drop: a fit is refused
/// [`RefusalReason::Blend`] when another seed of the plane's detection lies inside its half-maximum ellipse (centre
/// `(x, y)`, semi-axes `fwhm_x / 2`, `fwhm_y / 2` turned by `theta`, [`inside_half_max`]) and at least
/// [`BLEND_SEED_GUARD`]` · field_fwhm` from the fit's own seed. The plane's seeds are `neighbours.seeds` when the fit
/// call was handed a subset of them (the budget's candidates, a `Brightest` prefix, a population's fitted seeds: every
/// detected seed, fitted or not, counts), else the call's own `seeds` (every seed the detector produced or the caller gave). The
/// fit's own seed (`of_fit[i]`, else `i`) never counts. A refused fit leaves `accepted` (the order of the rest is
/// kept, so a plane without a pair reaches the duplicate drop exactly as before) and its outcome is set. Runs only when
/// the call's the blend refusal is set: every `measure_plane` path (the Analysis budget path since Plan C
/// R-PC-10b, the stacking Measure's since Plan D D3, PD-10); never LN's refits. Returns the fitted centre of every fit it
/// refused, in `accepted` order (empty when it is off or refused none): a refused fit leaves the kept list, and the frame-common star
/// set still needs to know where it was (Plan D D3, PD-36: [`mark_blend_neighbours`]).
pub(super) fn refuse_blends(
    accepted: &mut Vec<(usize, StarFit)>,
    outcomes: &mut [Outcome],
    seeds: &[Seed],
    neighbours: Option<Neighbours<'_>>,
    split: Option<NeighbourSplit<'_>>,
    field_fwhm: f64,
    enabled: bool,
) -> Vec<(f64, f64)> {
    let mut refused_at: Vec<(f64, f64)> = Vec::new();
    if !enabled || accepted.is_empty() {
        return refused_at;
    }
    if let Some(split) = split {
        // The neighbours are the detected seeds less the own detections, and the fit call's seeds: two trees, the first
        // built once for the plane. A fit is a blend when ANY neighbour but its own seed passes the test, whatever the
        // order the trees list them in, so the verdict is the one tree over both parts gives.
        let list_points: Vec<(f64, f64)> = seeds.iter().map(|s| (s.x, s.y)).collect();
        let list_tree = crate::geometry::kdtree::KdTree2::build(&list_points);
        let guard = BLEND_SEED_GUARD * field_fwhm;
        accepted.retain(|(i, f)| {
            let own = &seeds[*i];
            let (semi_x, semi_y) = (0.5 * f.fwhm_x, 0.5 * f.fwhm_y);
            let radius = semi_x.max(semi_y);
            let test = |s: &Seed| {
                inside_half_max(s.x - f.x, s.y - f.y, semi_x, semi_y, f.theta)
                    && (s.x - own.x).hypot(s.y - own.y) >= guard
            };
            let blend = split
                .tree
                .within(f.x, f.y, radius)
                .into_iter()
                .any(|(j, _)| !split.own[j] && test(&split.detected[j]))
                || list_tree
                    .within(f.x, f.y, radius)
                    .into_iter()
                    .any(|(j, _)| j != *i && test(&seeds[j]));
            if blend {
                outcomes[*i] = Outcome::Refused(RefusalReason::Blend);
                refused_at.push((f.x, f.y));
            }
            !blend
        });
        return refused_at;
    }
    let (plane, of_fit): (&[Seed], Option<&[usize]>) = match neighbours {
        Some(n) => (n.seeds, Some(n.of_fit)),
        None => (seeds, None),
    };
    let points: Vec<(f64, f64)> = plane.iter().map(|s| (s.x, s.y)).collect();
    let tree = crate::geometry::kdtree::KdTree2::build(&points);
    let guard = BLEND_SEED_GUARD * field_fwhm;
    accepted.retain(|(i, f)| {
        let own_index = of_fit.map_or(*i, |v| v[*i]);
        let own = &seeds[*i];
        let (semi_x, semi_y) = (0.5 * f.fwhm_x, 0.5 * f.fwhm_y);
        let blend = tree
            .within(f.x, f.y, semi_x.max(semi_y))
            .into_iter()
            .any(|(j, _)| {
                let s = &plane[j];
                j != own_index
                    && inside_half_max(s.x - f.x, s.y - f.y, semi_x, semi_y, f.theta)
                    && (s.x - own.x).hypot(s.y - own.y) >= guard
            });
        if blend {
            outcomes[*i] = Outcome::Refused(RefusalReason::Blend);
            refused_at.push((f.x, f.y));
        }
        !blend
    });
    refused_at
}

/// Set [`StarFlags::BLEND_NEIGHBOUR`] on every fit of `fits` within `radius` (inclusive, the kd-tree's own test, the one
/// `stacking::common_set::candidates` isolates with) of one of the `refused` centres (Plan D D3, PD-36). A fit's own
/// refusal is not a neighbour of itself: the refused fits are not in `fits`. Nothing else about a fit moves, and nothing is
/// done for no refused centre or a `radius` that is not a positive finite number (the set reads no candidate then).
///
/// The distance here is taken between f64 centres. The `.athf` stores `x` and `y` as `f32`, so `candidates` (which reads the
/// persisted fits) measures distances between f32-rounded centres: the two can disagree on a pair that lies within about
/// 3e-4 px of the radius (the rounding of two coordinates near 5 000 px), a pair the set's isolation cannot tell apart
/// from one on the radius (review n-1 of D3 r2).
#[doc(hidden)]
pub fn mark_blend_neighbours(fits: &mut [StarFit], refused: &[(f64, f64)], radius: f64) {
    if refused.is_empty() || fits.is_empty() || !(radius.is_finite() && radius > 0.0) {
        return;
    }
    let tree = crate::geometry::kdtree::KdTree2::build(refused);
    for f in fits.iter_mut() {
        if f.x.is_finite() && f.y.is_finite() && !tree.within(f.x, f.y, radius).is_empty() {
            f.flags |= StarFlags::BLEND_NEIGHBOUR;
        }
    }
}

/// What a fit call's aperture correction reads from its caller (F-5, Task 10; one struct from round 4): where `c`
/// comes from (`flux`), the clip screen's range (`saturation`, the measure path's plane inputs; else the plane's own
/// under `full_scale`, [`super::photometry::unverdicted_clip_range`]), the footprint a qualifier's `12F` disc must
/// lie in and (Task 10b) the ring width every fit's B_i is read at. `Default`: measured on the plane, uncapped, the
/// whole plane, the plane's own frame FWHM.
#[derive(Debug, Clone, Copy, Default)]
pub(super) struct Correction<'a> {
    pub(super) flux: super::FluxCorrection,
    pub(super) saturation: Option<&'a SaturationPlane>,
    pub(super) full_scale: Option<f64>,
    pub(super) footprint: Option<&'a [bool]>,
    /// The ring width every fit's B_i is read at and `c`'s growth radius scales with (Task 10b, ruling B3's arm):
    /// `None` = the plane's own frame FWHM.
    pub(super) ring_fwhm: Option<f64>,
    /// The plane's gain in e- per working ADU (F-6, Task 11): the SNR's shot term; `None` omits it. Never read by a fit.
    pub(super) gain: Option<f64>,
    /// The plane's pixel-noise correlation and shot spreading the SNR's aperture noise reads (F-6, Task 11); the
    /// default is white (LN's and every refit's: `kappa` 1).
    pub(super) noise: super::photometry::ApertureNoise,
    /// The seeds the ring sky masks and `c`'s isolation reads when the fitted seeds are a subset of the detected ones
    /// (the budget's candidates, Task 12, R12-5); `None` = the fitted seeds themselves.
    pub(super) neighbours: Option<Neighbours<'a>>,
    /// The same neighbours as [`Neighbours`] hands them, for the blend refusal, in two parts a list pass builds without a
    /// copy of the detected seeds: when set, the blend test reads this instead of building a tree over `neighbours`
    /// (the answer is the same; only the structure differs). `None` = the tree is built over `neighbours` or the seeds.
    pub(super) split: Option<NeighbourSplit<'a>>,
    /// Measure `c` on the masked growth (a Bayer mosaic read on its green sites) and hand it back apart
    /// ([`FitOutcome::reported_aperture`]) without applying it: no fit's `signal`, no `aperture_correction`, no ratio
    /// moves (OSC zero point, spec §5.1, O3). Set by [`super::green::measure_green_sites`] alone; `false` = as before.
    pub(super) report_aperture: bool,
}

/// Every detected seed and where the fitted ones sit among them (Task 12, R12-5): `of_fit[k]` is the index into `seeds`
/// of the fit call's seed `k`. The ring sky leaves out the `3F` disc of every one of `seeds`, and `c`'s isolation test
/// reads every one, exactly as when all of them are fitted.
#[derive(Debug, Clone, Copy)]
pub(super) struct Neighbours<'a> {
    pub(super) seeds: &'a [Seed],
    pub(super) of_fit: &'a [usize],
}

/// The neighbours of a list pass as the detected seeds (a tree built once for the plane) less the ones that are a list
/// star's own detection, plus the pass's list seeds (the fit call's own `seeds`, each leaving out itself): the set
/// [`Neighbours`] spells out as one slice, held in two parts so the tree over the detected seeds is not rebuilt per pass.
#[derive(Debug, Clone, Copy)]
pub(super) struct NeighbourSplit<'a> {
    pub(super) detected: &'a [Seed],
    /// A tree over `detected`' positions (indices are `detected`'s).
    pub(super) tree: &'a crate::geometry::kdtree::KdTree2,
    /// `own[j]`: `detected[j]` is a list star's own detection and is not a neighbour.
    pub(super) own: &'a [bool],
}

/// The field width a fit call starts from and reports (Task 6a; read by every star's width-start box from Task 6b):
/// the caller's `Some(f)` with `from_stars = 0`, else [`field_width_of`] the seeds. A given width that is not a
/// positive number is refused with a `warn!` and the seeds' own is used.
pub(super) fn resolve_field_width(
    data: &[f32],
    w: usize,
    h: usize,
    seeds: &[Seed],
    mask: Option<&[bool]>,
    given: Option<f64>,
) -> FieldWidth {
    match given {
        Some(fwhm_px) if fwhm_px.is_finite() && fwhm_px > 0.0 => FieldWidth {
            fwhm_px,
            from_stars: 0,
        },
        Some(bad) => {
            warn!(
                fwhm_px = bad,
                count = seeds.len(),
                "fit: the given field width is not a positive number; the seeds' own is used"
            );
            field_width_of(data, w, h, seeds, mask)
        }
        None => field_width_of(data, w, h, seeds, mask),
    }
}

/// The measure path's head (F-3, Task 8; `super::prepare_plane`): the fit's field width ([`resolve_field_width`]
/// of `field_width`) and every seed's verdict-pass record ([`seed_passes`]) on `saturation`, the plane's saturation
/// inputs. A multi-plane caller runs it on every plane and applies the cross-plane rule
/// (`super::cross_plane_flags`) before `fit_after_passes`.
#[allow(clippy::too_many_arguments)]
pub(super) fn verdict_pass(
    data: &[f32],
    w: usize,
    h: usize,
    seeds: &[Seed],
    p: &FitParams,
    mask: Option<&[bool]>,
    field_width: Option<f64>,
    saturation: &SaturationPlane,
    pool: Option<&Arc<rayon::ThreadPool>>,
) -> (FieldWidth, Vec<SeedPass>) {
    let field = resolve_field_width(data, w, h, seeds, mask, field_width);
    let passes = seed_passes(data, w, h, seeds, mask, field.fwhm_px, saturation, p, pool);
    (field, passes)
}

/// Every kept fit's ring sky (Task 10b, F-10, ruling B2: [`super::photometry::ring_skies`] at `correction.ring_fwhm`,
/// else the plane's own frame FWHM), then the aperture correction from the stored B_i (F-5,
/// [`super::photometry::aperture_correction`] at the same ring width) or the caller's (`correction.flux`). Every fit's
/// SNR is read between the two (Plan B B4: the `c` sample's floor, [`super::photometry::CORRECTION_MIN_SNR`], reads it;
/// the SNR reads the ring sky and the pixels, never `c` or `signal`). Returns
/// `(c, qualifiers, se, ring_sky_missing, ring_fwhm, screens, reported)`; no `signal` is touched. One body for the fit call and for a later re-read at
/// another ring width ([`correct_at_ring`]).
#[allow(clippy::too_many_arguments)]
fn ring_and_correction(
    data: &[f32],
    mask: Option<&[bool]>,
    w: usize,
    h: usize,
    seeds: &[Seed],
    kept: &mut [(usize, StarFit)],
    field_fwhm: f64,
    correction: &Correction<'_>,
    pool: Option<&Arc<rayon::ThreadPool>>,
) -> (
    Option<f64>,
    usize,
    Option<f64>,
    usize,
    Option<f64>,
    super::photometry::ApertureScreens,
    ReportedAperture,
) {
    // The discs and the isolation read every detected seed when the fitted ones are a subset (a list pass).
    let (all_seeds, own) = match correction.neighbours {
        Some(n) => (n.seeds, Some(n.of_fit)),
        None => (seeds, None),
    };
    let (ring_fwhm, missing) = {
        super::photometry::ring_skies(
            data,
            mask,
            correction.footprint,
            w,
            h,
            all_seeds,
            kept,
            correction.ring_fwhm,
            correction.split.as_ref().map(|split| (split, seeds)),
            pool,
        )
    };
    let given = match correction.flux {
        super::FluxCorrection::Given(c) if c.is_finite() && c > 0.0 => Some(c),
        super::FluxCorrection::Given(bad) => {
            warn!(
                aperture_correction = bad,
                count = kept.len(),
                "fit: the given aperture correction is not a positive number; the plane's own is measured"
            );
            None
        }
        super::FluxCorrection::FromPlane => None,
    };
    snr_pass(data, mask, w, h, kept, correction, pool);
    let mut reported = ReportedAperture::default();
    let (c, stars, se, screens) = match given {
        Some(c) => (
            Some(c),
            0,
            None,
            super::photometry::ApertureScreens::default(),
        ),
        None => {
            let (c, stars, se, mut screens) = super::photometry::aperture_correction(
                data,
                mask,
                w,
                h,
                kept,
                all_seeds,
                own,
                field_fwhm,
                ring_fwhm,
                correction.saturation,
                correction.full_scale,
                correction.footprint,
                correction.report_aperture,
            );
            if correction.report_aperture {
                // Reported, never applied (OSC zero point, O3): the plane's applied `c` stays `None`, 0 stars, no
                // error and no ratio, exactly what its fits' absent growth gave before; the screens' counts are the
                // candidates' own and do not depend on the growth.
                reported = ReportedAperture {
                    correction: c,
                    stars,
                    se,
                };
                screens.ratios.clear();
                (None, 0, None, screens)
            } else {
                (c, stars, se, screens)
            }
        }
    };
    (c, stars, se, missing, ring_fwhm, screens, reported)
}

/// Every kept fit's aperture SNR (F-6, Task 11, [`super::photometry::star_snr`]) from its stored ring sky and noise
/// and the pixels about its fitted centre: it reads neither `signal` nor `c`, so it is read BEFORE the aperture
/// correction (Plan B B4, PB-13': the `c` sample's floor reads it). `correction` carries the plane's gain and noise
/// correlation (default: no gain, white). Nothing the fit measured moves. `pool` as the fit's.
#[allow(clippy::too_many_arguments)]
fn snr_pass(
    data: &[f32],
    mask: Option<&[bool]>,
    w: usize,
    h: usize,
    kept: &mut [(usize, StarFit)],
    correction: &Correction<'_>,
    pool: Option<&Arc<rayon::ThreadPool>>,
) {
    let body = || {
        kept.par_iter_mut().for_each(|(_, f)| {
            f.snr = super::photometry::star_snr(
                data,
                w,
                h,
                f,
                correction.gain,
                mask,
                &correction.noise,
            )
            .0;
        })
    };
    super::install_in_span(pool, body);
}

/// Every kept fit's half-flux radius (F-6, Task 11, [`super::photometry::hfr`]) from its stored ring sky and its
/// (aperture-corrected) `signal`, at the ring width `ring_fwhm` the rings were read at (`None` = no ring anywhere:
/// every fit reads NaN). Read AFTER the aperture correction: the half-flux target is half of `signal`. The same pixel
/// walk gives each fit's aperture sum at 3 `ring_fwhm` ([`StarFit::ap_sum`], Plan D D2c, PD-30; it reads no `signal`).
/// `pool` as the fit's.
#[allow(clippy::too_many_arguments)]
fn hfr_pass(
    data: &[f32],
    mask: Option<&[bool]>,
    w: usize,
    h: usize,
    kept: &mut [(usize, StarFit)],
    ring_fwhm: Option<f64>,
    pool: Option<&Arc<rayon::ThreadPool>>,
) {
    let body = || {
        kept.par_iter_mut().for_each(|(_, f)| {
            let scan = ring_fwhm.map(|r| super::photometry::hfr_scan(data, w, h, f, r, mask));
            f.hfr = scan.map_or(f64::NAN, |s| s.hfr);
            f.ap_sum = scan.map_or(f64::NAN, |s| s.ap_sum);
        })
    };
    super::install_in_span(pool, body);
}

/// LN's pair-common ring arm (Task 10b, ruling B3) without a second fit: every fit of `outcome` (a fit call's result
/// on `data` with `seeds`) re-reads its ring sky at `correction.ring_fwhm` and the plane's `c` is measured again from
/// them, exactly as the fit call itself would have with that ring width ([`ring_and_correction`], the same seeds,
/// field width and qualifier rule); every fit's `signal` becomes its model flux ([`super::model_flux_in_fwtm`], the
/// value the fit call started from) times the new `c`. The fits themselves (centres, widths, β, flags) do not move.
#[allow(clippy::too_many_arguments)]
pub(super) fn correct_at_ring(
    data: &[f32],
    mask: Option<&[bool]>,
    w: usize,
    h: usize,
    seeds: &[Seed],
    outcome: &mut FitOutcome,
    correction: &Correction<'_>,
    pool: Option<&Arc<rayon::ThreadPool>>,
) {
    debug_assert_eq!(outcome.fit_seeds.len(), outcome.fits.len());
    let mut kept: Vec<(usize, StarFit)> = outcome
        .fit_seeds
        .iter()
        .copied()
        .zip(outcome.fits.drain(..))
        .collect();
    let (c, stars, se, missing, ring_fwhm, screens, reported) = ring_and_correction(
        data,
        mask,
        w,
        h,
        seeds,
        &mut kept,
        outcome.field_fwhm,
        correction,
        pool,
    );
    for (_, f) in &mut kept {
        f.signal = super::photometry::model_flux_in_fwtm(f);
        if let Some(c) = c {
            f.signal *= c;
        }
    }
    // F-6 (Task 11): B_i and `signal` moved, so the HFR is read again (the SNR, read from the new B_i, is already in).
    hfr_pass(data, mask, w, h, &mut kept, ring_fwhm, pool);
    outcome.fits = kept.into_iter().map(|(_, f)| f).collect();
    outcome.aperture_correction = c;
    outcome.aperture_stars = stars;
    outcome.aperture_se = se;
    outcome.aperture_screens = screens;
    outcome.reported_aperture = reported;
    outcome.ring_sky_missing = missing;
    outcome.ring_fwhm = ring_fwhm;
}

#[cfg(test)]
mod tests {
    #[allow(unused_imports)]
    use std::collections::HashMap;
    #[allow(unused_imports)]
    use crate::analysis::fitting::{fit_moffat_2d_fixed_beta_conditioned, Moffat2DResult};
    #[allow(unused_imports)]
    use tracing::debug;
    #[allow(unused_imports)]
    use crate::star_measure::diagnostics::FitDiagnostics;
    #[allow(unused_imports)]
    use crate::star_measure::photometry::EXCLUDED_ITERATION_FACTOR;
    use super::*;
    use crate::star_measure::{FitStarsOptions};
    use crate::test_support::{
        add_donut_gain, add_noise, gaussian_field, moffat_field, ring_samples, MoffatStar,
    };

    fn round(x: f64, y: f64, amp: f64) -> MoffatStar {
        MoffatStar {
            x,
            y,
            amp,
            alpha_x: 5.0,
            alpha_y: 5.0,
            theta: 0.0,
        }
    }
    fn seeds_from(stars: &[MoffatStar], beta: f64) -> Vec<Seed> {
        stars
            .iter()
            .map(|s| Seed {
                x: s.x,
                y: s.y,
                peak: s.amp,
                flux: std::f64::consts::PI * s.amp * s.alpha_x * s.alpha_y / (beta - 1.0),
            })
            .collect()
    }
    fn nearest<'a>(fits: &'a [StarFit], x: f64, y: f64) -> &'a StarFit {
        fits.iter()
            .min_by(|a, b| {
                ((a.x - x).abs() + (a.y - y).abs()).total_cmp(&((b.x - x).abs() + (b.y - y).abs()))
            })
            .unwrap()
    }

    // --- Task 5 pins of the incremental ring-append multiset, moved to `grow_region` (Plan A Task 6b, ruling F14) ---
    //
    // `sampling_radius` (the median-falls rule) is retired; `grow_region` (PA-12) grows the same multiset through the
    // same `region_median`. The oracle below rebuilds every square and every rim from scratch and applies PA-12's
    // rule independently; the square medians it visits are Task 5's recorded literals (the squares are the same).

    /// An INDEPENDENT rescan oracle: the full `(2r+1)²` square's median and maximum, never calling
    /// `region_median`/`push_finite_row`.
    fn pin_rescan_square(
        data: &[f32],
        mask: Option<&[bool]>,
        w: usize,
        cx: i64,
        cy: i64,
        r: i64,
    ) -> Option<(f64, f64)> {
        let mut v: Vec<f32> = Vec::new();
        for y in cy - r..=cy + r {
            let row = y as usize * w;
            for x in cx - r..=cx + r {
                let p = data[row + x as usize];
                if p.is_finite() && mask.map_or(true, |m| m[row + x as usize]) {
                    v.push(p);
                }
            }
        }
        if v.is_empty() {
            return None;
        }
        let max = v.iter().fold(f64::NEG_INFINITY, |m, &p| m.max(p as f64));
        Some((median_in_place(&mut v) as f64, max))
    }

    /// The oracle's rim: every pixel of the square whose Chebyshev distance from the centre is exactly `r`.
    fn pin_rescan_rim(
        data: &[f32],
        mask: Option<&[bool]>,
        w: usize,
        cx: i64,
        cy: i64,
        r: i64,
    ) -> Option<f64> {
        let mut v: Vec<f32> = Vec::new();
        for y in cy - r..=cy + r {
            for x in cx - r..=cx + r {
                if (x - cx).abs().max((y - cy).abs()) == r {
                    let i = y as usize * w + x as usize;
                    let p = data[i];
                    if p.is_finite() && mask.map_or(true, |m| m[i]) {
                        v.push(p);
                    }
                }
            }
        }
        if v.is_empty() {
            return None;
        }
        Some(median_in_place(&mut v) as f64)
    }

    /// PA-12's growth over the oracle: the stopping radius, its rim median, and every square median visited.
    fn pin_rescan_grow_region(
        data: &[f32],
        mask: Option<&[bool]>,
        w: usize,
        cx: i64,
        cy: i64,
        r_start: i64,
        r_max: i64,
        p: &FitParams,
    ) -> (i64, f64, Vec<f64>) {
        let mut seq = Vec::new();
        let mut r = r_start;
        let mut max = f64::NEG_INFINITY;
        loop {
            let (m, square_max) =
                pin_rescan_square(data, mask, w, cx, cy, r).expect("a present square");
            max = max.max(square_max);
            seq.push(m);
            let s = pin_rescan_rim(data, mask, w, cx, cy, r).unwrap_or(m);
            if r + 1 > r_max || !(m - s > p.region_growth_contrast * (max - s)) {
                return (r, s, seq);
            }
            r += 1;
        }
    }

    /// Mirrors `grow_region`'s own loop exactly, but collecting every square median it visits through the real
    /// (incremental) `region_median` — `grow_region` itself returns only the radius and the rim median.
    fn incremental_grow_region_with_seq(
        data: &[f32],
        mask: Option<&[bool]>,
        w: usize,
        cx: i64,
        cy: i64,
        r_start: i64,
        r_max: i64,
        p: &FitParams,
    ) -> (i64, f64, Vec<f64>) {
        let mut scratch: Vec<f32> = Vec::new();
        let mut rim: Vec<f32> = Vec::new();
        let mut seq = Vec::new();
        let mut r = r_start;
        let (mut m, mut max) =
            region_median(data, mask, w, cx, cy, None, r, &mut scratch).expect("a present square");
        seq.push(m);
        loop {
            let s = rim_median(data, mask, w, cx, cy, r, &mut rim).unwrap_or(m);
            if r + 1 > r_max || !(m - s > p.region_growth_contrast * (max - s)) {
                return (r, s, seq);
            }
            let (m_next, max_next) =
                region_median(data, mask, w, cx, cy, Some(r), r + 1, &mut scratch).expect("grows");
            r += 1;
            m = m_next;
            max = max.max(max_next);
            seq.push(m);
        }
    }

    /// The three agree bit for bit, under `mask` when given; returns the stopping radius, its rim median and the
    /// visited square medians.
    fn assert_growth_agrees(
        data: &[f32],
        mask: Option<&[bool]>,
        w: usize,
        (cx, cy): (i64, i64),
        (r_start, r_max): (i64, i64),
    ) -> (i64, f64, Vec<f64>) {
        let p = FitParams::default();
        let (r_ref, s_ref, seq_ref) =
            pin_rescan_grow_region(data, mask, w, cx, cy, r_start, r_max, &p);
        let (r_seq, s_seq, seq_new) =
            incremental_grow_region_with_seq(data, mask, w, cx, cy, r_start, r_max, &p);
        let mut scratch = FitScratch::default();
        let (r_prod, s_prod) = grow_region(data, mask, w, cx, cy, r_start, r_max, &p, &mut scratch);
        assert_eq!(
            (r_prod, s_prod.to_bits()),
            (r_seq, s_seq.to_bits()),
            "production vs the sequence wrapper"
        );
        assert_eq!(
            (r_ref, s_ref.to_bits()),
            (r_seq, s_seq.to_bits()),
            "growth stopped elsewhere"
        );
        assert_eq!(seq_ref.len(), seq_new.len(), "different number of steps");
        for (a, b) in seq_ref.iter().zip(&seq_new) {
            assert_eq!(
                a.to_bits(),
                b.to_bits(),
                "median sequence: {seq_ref:?} vs {seq_new:?}"
            );
        }
        (r_prod, s_prod, seq_new)
    }

    /// [`assert_growth_agrees`] without a mask, and the visited square medians are the first of Task 5's recorded
    /// literals.
    fn assert_growth_matches(
        data: &[f32],
        w: usize,
        centre: (i64, i64),
        range: (i64, i64),
        task5_medians: &[f64],
    ) -> (i64, f64) {
        let (r_prod, s_prod, seq_new) = assert_growth_agrees(data, None, w, centre, range);
        let n = seq_new.len().min(task5_medians.len());
        assert!(
            n > 1,
            "the growth visits more than its first square: {seq_new:?}"
        );
        for (got, want) in seq_new[..n].iter().zip(&task5_medians[..n]) {
            assert_eq!(
                got.to_bits(),
                want.to_bits(),
                "{seq_new:?} vs Task 5's {task5_medians:?}"
            );
        }
        (r_prod, s_prod)
    }

    // Recorded at Task 6b on this build: the stopping radius and its rim median, the fit's background start (the
    // normal star stops at r = 11 under PA-12's rule; the border star runs to its cap, to_border = 13).
    const R_NORMAL: i64 = 11;
    const S_NORMAL: f64 = 0.05049996078014374;
    const R_BORDER: i64 = 13;
    const S_BORDER: f64 = 0.04011831432580948;

    /// A fixture star well inside the field, growth walking several steps.
    #[test]
    fn grow_region_incremental_matches_rescan_on_a_normal_star() {
        let stars = [round(100.4, 100.6, 0.6)];
        let mut data = moffat_field(200, 200, &stars, 4.0, 0.05);
        add_noise(&mut data, 0.01, 41);
        // Task 5's recorded square medians at r = 5…15 (pinned before the incremental change shipped).
        let task5: [f64; 11] = [
            0.11737800389528275,
            0.07933449000120163,
            0.06783409416675568,
            0.06370921432971954,
            0.05825279280543327,
            0.05651697516441345,
            0.05566517263650894,
            0.055028729140758514,
            0.054084811359643936,
            0.05354057624936104,
            0.053332407027482986,
        ];
        let (r, s) = assert_growth_matches(&data, 200, (100, 100), (5, 25), &task5);
        // Recorded at Task 6b: the stopping radius and its rim median (the background start).
        assert_eq!(
            (r, s.to_bits()),
            (R_NORMAL, S_NORMAL.to_bits()),
            "r {r}, s {s:?}"
        );
    }

    /// A fixture star near the image border, so `r_max` is tight and the
    /// growth loop exercises a shorter, boundary-constrained walk.
    #[test]
    fn grow_region_incremental_matches_rescan_near_the_border() {
        let stars = [round(15.3, 12.7, 0.5)];
        let mut data = moffat_field(120, 120, &stars, 3.0, 0.04);
        add_noise(&mut data, 0.008, 43);
        let (cx, cy) = (15i64, 13i64);
        let to_border = cx.min(cy).min(120 - 1 - cx).min(120 - 1 - cy);
        assert!(to_border >= 3, "fixture must leave room to grow");
        // Task 5's recorded square medians at r = 3…13.
        let task5: [f64; 11] = [
            0.255771666765213,
            0.1849888265132904,
            0.12626828253269196,
            0.09833625704050064,
            0.07689442485570908,
            0.06416510790586472,
            0.05707979202270508,
            0.051649294793605804,
            0.048868581652641296,
            0.04728369787335396,
            0.04579973965883255,
        ];
        let (r, s) = assert_growth_matches(&data, 120, (cx, cy), (3, to_border), &task5);
        assert_eq!(
            (r, s.to_bits()),
            (R_BORDER, S_BORDER.to_bits()),
            "r {r}, s {s:?}"
        );
    }

    /// Plan C C1 (6a review minor 1): the near-border growth pin under a checkerboard mask. The independent rescan
    /// oracle (masked pixels absent), the incremental `region_median` / `rim_median` sequence and the production
    /// `grow_region` agree bit for bit.
    #[test]
    fn pin_rescan_sampling_radius_with_a_mask() {
        let stars = [round(15.3, 12.7, 0.5)];
        let mut data = moffat_field(120, 120, &stars, 3.0, 0.04);
        add_noise(&mut data, 0.008, 43);
        let mask: Vec<bool> = (0..120 * 120).map(|i| (i % 120 + i / 120) % 2 == 0).collect();
        let (cx, cy) = (15i64, 13i64);
        let to_border = cx.min(cy).min(120 - 1 - cx).min(120 - 1 - cy);
        assert!(to_border >= 3, "fixture must leave room to grow");
        let (_, _, seq) = assert_growth_agrees(&data, Some(&mask), 120, (cx, cy), (3, to_border));
        assert!(seq.len() > 2, "the growth visits several squares: {seq:?}");
    }

    // --- Plan A Task 5 (F-2): canonical axes and a conditioned fit ---

    fn grid(n: usize, alpha_x: f64, alpha_y: f64, theta: f64) -> (Vec<MoffatStar>, Vec<Seed>) {
        let stars: Vec<MoffatStar> = (0..n)
            .map(|i| MoffatStar {
                x: 30.0 + (i % 8) as f64 * 40.0,
                y: 30.0 + (i / 8) as f64 * 40.0,
                amp: 0.3,
                alpha_x,
                alpha_y,
                theta,
            })
            .collect();
        let seeds = stars
            .iter()
            .map(|s| Seed {
                x: s.x,
                y: s.y,
                peak: s.amp,
                flux: 1.0,
            })
            .collect();
        (stars, seeds)
    }

    /// Task 8c: the canonical axes, on the one fit. A fit of record reports the major axis on `fwhm_x` and a θ in
    /// `[-π/2, π/2)`.
    #[test]
    fn accepted_fits_have_canonical_axes() {
        // αx 3 / αy 6 at θ = 20°: the generator's u axis (θ) is the MINOR one; the canonical fit must report the major
        // axis on fwhm_x and θ_canonical = 20° + 90° (mod 180°)
        let (stars, seeds) = grid(40, 3.0, 6.0, 20f64.to_radians());
        // (The old plane was noiseless; on the one fit a noiseless plane makes the growth window refuse 28 of the 40 stars
        // `NoFlux`, the window reading its sigma floor: reported in task 8c, so the plane carries the other tests' noise.)
        let mut data = moffat_field(360, 240, &stars, 4.0, 0.05);
        add_noise(&mut data, 0.002, 21);
        let out = crate::star_measure::fit_stars_at(&data, 360, 240, &seeds, &FitStarsOptions::default(), None);
        assert!(out.fits.len() >= 36, "{} {:?}", out.fits.len(), out.refused);
        let want = (20f64 + 90.0).to_radians();
        for f in &out.fits {
            assert!(f.fwhm_x >= f.fwhm_y, "{f:?}");
            let d = ((f.theta - want + std::f64::consts::FRAC_PI_2).rem_euclid(std::f64::consts::PI)
                - std::f64::consts::FRAC_PI_2)
                .abs();
            assert!(d < 2f64.to_radians(), "theta {} vs {want}", f.theta);
            assert!((f.fwtm_x / f.fwhm_x - f.fwtm_y / f.fwhm_y).abs() < 1e-9);
            assert!(f.theta >= -std::f64::consts::FRAC_PI_2 && f.theta < std::f64::consts::FRAC_PI_2);
        }
    }

    /// A pin, not RED (ruling F28; review M4): `canonical_theta`, the one fit's fold of θ, at its boundaries. Every θ it
    /// returns lies in `[-π/2, π/2)`. (The old test's second half drove the deleted `accept`; the axis swap through the
    /// fit is `accepted_fits_have_canonical_axes`.)
    #[test]
    fn canonical_theta_holds_at_its_boundaries() {
        use std::f64::consts::{FRAC_PI_2, PI};
        let in_range = |t: f64| (-FRAC_PI_2..FRAC_PI_2).contains(&t);
        // The two ends: -π/2 stays, π/2 is the same axis and folds to -π/2.
        assert_eq!(canonical_theta(-FRAC_PI_2), -FRAC_PI_2);
        assert_eq!(canonical_theta(FRAC_PI_2), -FRAC_PI_2);
        // Just inside each end: returned exactly as given.
        let (lo, hi) = (-FRAC_PI_2 + 1e-12, FRAC_PI_2 - 1e-12);
        assert_eq!(canonical_theta(lo).to_bits(), lo.to_bits());
        assert_eq!(canonical_theta(hi).to_bits(), hi.to_bits());
        // Just outside each end: folded by π to just inside the other.
        let below = canonical_theta(-FRAC_PI_2 - 1e-9);
        assert!(in_range(below) && (below - (FRAC_PI_2 - 1e-9)).abs() < 1e-12, "{below}");
        let above = canonical_theta(FRAC_PI_2 + 1e-9);
        assert!(in_range(above) && (above - (-FRAC_PI_2 + 1e-9)).abs() < 1e-12, "{above}");
        // Whole turns either way: in range and the same axis (a multiple of π away).
        for k in -4..=4 {
            for t in [-FRAC_PI_2, -1.0, 0.0, 0.3, FRAC_PI_2 - 1e-15, FRAC_PI_2] {
                let c = canonical_theta(t + k as f64 * PI);
                let turns = (c - t) / PI;
                assert!(in_range(c) && (turns - turns.round()).abs() < 1e-9, "{t} + {k}π -> {c}");
            }
        }
    }

    #[test]
    fn aperture_follows_the_fitted_ellipse_orientation() {
        let s = MoffatStar {
            x: 100.4,
            y: 90.6,
            amp: 0.4,
            alpha_x: 6.0,
            alpha_y: 3.0,
            theta: 30f64.to_radians(),
        };
        let data = moffat_field(200, 200, &[s], 4.0, 0.05);
        let total = std::f64::consts::PI * s.amp * 18.0 / 3.0;
        let seeds = [Seed {
            x: s.x,
            y: s.y,
            peak: s.amp,
            flux: total,
        }];
        let out = crate::star_measure::fit_stars_at(&data, 200, 200, &seeds, &FitStarsOptions::default(), None);
        assert_eq!(out.fits.len(), 1, "{:?}", out.refused);
        let f = &out.fits[0];
        // The fit's working unit is ADU_SCALE x the plane's: the bare model flux in the FWTM (no `c` from one star)
        let expected = total * crate::star_measure::ADU_SCALE as f64 * (1.0 - 10f64.powf(0.25 - 1.0));
        assert!(
            (f.signal - expected).abs() < 0.06 * expected,
            "signal {} vs {expected} (the bare model flux, c = None under F-5): the aperture rotation must follow the fitter's θ convention",
            f.signal
        );
        assert!((f.fwhm().powi(2) - f.fwhm_x * f.fwhm_y).abs() < 1e-9);
        assert!(f.eccentricity() > 0.8 && f.eccentricity() < 0.9, "{}", f.eccentricity());
    }

    #[test]
    fn fit_is_translation_and_scale_invariant() {
        let star = |x, y, amp| MoffatStar {
            x,
            y,
            amp,
            alpha_x: 3.0,
            alpha_y: 4.5,
            theta: 0.5,
        };
        // The bright copy is ×1024, not ×1000: the planes are noiseless f32, so their only noise is f32 rounding, and a
        // factor that is not a power of two rounds the bright copy differently from the faint one. A power of two scales
        // every f32 value exactly. The sub-pixel phases are binary-exact (.25, .75): the far copy is an exact translate.
        const K: f64 = 1024.0;
        let near = moffat_field(80, 80, &[star(30.25, 20.75, 0.3)], 4.0, 0.05);
        let far = moffat_field(3100, 2100, &[star(3000.25, 2000.75, 0.3)], 4.0, 0.05);
        let bright = moffat_field(80, 80, &[star(30.25, 20.75, 0.3 * K)], 4.0, 0.05 * K as f32);
        let f = |d: &[f32], w, h, x, y, p, flux| {
            crate::star_measure::fit_stars_at(d, w, h, &[Seed { x, y, peak: p, flux }], &FitStarsOptions::default(), None).fits[0]
        };
        let a = f(&near, 80, 80, 30.25, 20.75, 0.3, 1.0);
        let b = f(&far, 3100, 2100, 3000.25, 2000.75, 0.3, 1.0);
        let c = f(&bright, 80, 80, 30.25, 20.75, 0.3 * K, K);
        let rel = |p: f64, q: f64| ((p - q) / q).abs();
        assert!(rel(b.x - 2970.0, a.x) < 1e-9 && rel(b.y - 1980.0, a.y) < 1e-9, "translation: {a:?} {b:?}");
        for (p, q) in [(a.fwhm_x, b.fwhm_x), (a.fwhm_y, b.fwhm_y), (a.theta, b.theta)] {
            assert!(rel(p, q) < 1e-9, "{p} vs {q}");
        }
        assert!(
            rel(c.amplitude, K * a.amplitude) < 1e-9 && rel(c.background, K * a.background) < 1e-9,
            "scale: amplitude {:e}, background {:e}",
            rel(c.amplitude, K * a.amplitude),
            rel(c.background, K * a.background)
        );
        assert!(rel(c.fwhm_x, a.fwhm_x) < 1e-9, "scale: fwhm_x {:e}", rel(c.fwhm_x, a.fwhm_x));
    }

    /// A pin, not RED (ruling F28): `fwhm()` and `eccentricity()` are symmetric in x/y by construction.
    #[test]
    fn eccentricity_and_fwhm_are_unchanged_by_the_swap() {
        let mut f = StarFit::test_at(1.0, 1.0, 1.0);
        f.fwhm_x = 2.0;
        f.fwhm_y = 3.0;
        let (fw, e) = (f.fwhm(), f.eccentricity());
        std::mem::swap(&mut f.fwhm_x, &mut f.fwhm_y);
        assert_eq!((f.fwhm(), f.eccentricity()), (fw, e));
    }

    // --- Plan A Task 6b (F-1 with F-7): the per-star width start, the region, the rim background, the refusals ---

    use crate::star_measure::{seeds};
    use crate::test_support::nan_border_field;

    fn one(x: f64, y: f64, amp: f64, alpha: f64) -> MoffatStar {
        MoffatStar {
            x,
            y,
            amp,
            alpha_x: alpha,
            alpha_y: alpha,
            theta: 0.0,
        }
    }
    fn seed(s: &MoffatStar) -> Seed {
        Seed {
            x: s.x,
            y: s.y,
            peak: s.amp,
            flux: 1.0,
        }
    }

    /// Adds an annulus (outer 6, obstruction 2.4) blurred by a Gaussian of σ 1.1 at `(cx, cy)` to `data`, the way
    /// `donut_is_refused_with_its_reason` renders one, over the 25×25 pixels about it only.
    fn add_donut(data: &mut [f32], w: usize, cx: usize, cy: usize) {
        add_donut_gain(data, w, cx, cy, 1.0);
    }

    /// Eight donuts and two sharp stars on a flat plane (330 x 100), the donuts' seeds first.
    fn donut_field() -> (Vec<f32>, usize, usize, Vec<Seed>) {
        let (w, h) = (330usize, 100usize);
        let mut data = vec![0.05f32; w * h];
        let donuts: Vec<(usize, usize)> = (0..8).map(|i| (30 + 35 * i, 30)).collect();
        for &(x, y) in &donuts {
            add_donut(&mut data, w, x, y);
        }
        let alpha = 2.6 / (2.0 * (2f64.powf(0.25) - 1.0).sqrt());
        let stars = [one(100.0, 75.0, 0.3, alpha), one(220.0, 75.0, 0.3, alpha)];
        let sharp = moffat_field(w, h, &stars, 4.0, 0.0);
        for (d, v) in data.iter_mut().zip(&sharp) {
            *d += *v;
        }
        crate::test_support::add_noise(&mut data, 0.002, 5);
        let mut seeds: Vec<Seed> = donuts
            .iter()
            .map(|&(x, y)| Seed {
                x: x as f64,
                y: y as f64,
                peak: 0.1,
                flux: 1.0,
            })
            .collect();
        seeds.extend(stars.iter().map(seed));
        (data, w, h, seeds)
    }

    fn alpha_of_fwhm(fwhm: f64, beta: f64) -> f64 {
        fwhm / (2.0 * (2f64.powf(1.0 / beta) - 1.0).sqrt())
    }

    /// Ruling A4-2 on a round star (Moffat FWHM 3, β 4): the half-maximum contour is today's 1.5 px — a seed 1.4 px
    /// off along x is the star's, 1.6 px is not.
    #[test]
    fn a_round_star_keeps_the_seed_within_half_its_fwhm() {
        let (beta, a) = (4.0, alpha_of_fwhm(3.0, 4.0));
        let p = FitParams::default();
        let at = |dx: f64| {
            placement(
                (50.0, 50.0),
                (a, a),
                beta,
                (50.0 + dx, 50.0),
                (50.0, 50.0, 20.0),
                0.0,
                &p,
            )
        };
        assert_eq!(at(1.4), Ok(()));
        assert_eq!(at(-1.4), Ok(()));
        assert_eq!(at(1.6), Err(RefusalReason::CentreMoved));
    }

    /// Ruling A4-2 on an elongated fit (FWHM 21 × 7, turned by 0.6 rad): a seed 3 px along the major axis is the
    /// star's, a seed 4 px across it (half-width 3.5) is not — the contour, not a fixed box.
    #[test]
    fn an_elongated_fit_owns_the_seeds_along_its_major_axis() {
        let beta = 4.0;
        let (ax, ay) = (alpha_of_fwhm(21.0, beta), alpha_of_fwhm(7.0, beta));
        let theta = 0.6f64;
        let p = FitParams::default();
        let off = |u: f64, v: f64| {
            // (u, v) in the fit's axes, back to image offsets.
            let (c, s) = (theta.cos(), theta.sin());
            placement(
                (100.0, 100.0),
                (ax, ay),
                beta,
                (100.0 + u * c - v * s, 100.0 + u * s + v * c),
                (100.0, 100.0, 40.0),
                theta,
                &p,
            )
        };
        assert_eq!(off(3.0, 0.0), Ok(()));
        assert_eq!(off(9.0, 0.0), Ok(()));
        assert_eq!(off(0.0, 4.0), Err(RefusalReason::CentreMoved));
        assert_eq!(off(0.0, 3.0), Ok(()));
    }

    // --- Task 6b round 3 (rulings R7/R8 final, R9 final) ---

    /// The brief's donut, noise-free: an annulus (outer 6, obstruction 2.4) blurred by a Gaussian of σ 1.1.
    fn donut_plane() -> (Vec<f32>, usize, usize) {
        let (w, h) = (80usize, 80usize);
        let mut data = vec![0.05f32; w * h];
        let ring = ring_samples(40.0, 40.0, 2.4, 6.0);
        for y in 0..h {
            for x in 0..w {
                let mut acc = 0.0f64;
                for &(ux, uy) in &ring {
                    let d2 = (x as f64 - ux).powi(2) + (y as f64 - uy).powi(2);
                    acc += (-d2 / (2.0 * 1.1 * 1.1)).exp();
                }
                data[y * w + x] += (0.3 * acc / 2000.0) as f32;
            }
        }
        (data, w, h)
    }

    /// R8 (round 3): the ring `(R − ½, R + ½]`. At R = 1.5 its bounds are the integers 1 and 2; a pixel-centred
    /// Gaussian of FWHM 3.5 has its four cross neighbours at exactly d = 1, which the half-open-below ring of round 1
    /// let in or out by a 1e-16 offset of the centre (core/ring 1.044 in, 1.21 out). The fold check's real-star bar is
    /// ≥ 1.08; it holds at a 0 and at a 1e-12 offset.
    #[test]
    fn the_ring_excludes_the_cross_neighbours_at_a_pixel_centre() {
        let sigma = 3.5 / GAUSSIAN_FWHM_PER_SIGMA;
        let data = crate::test_support::gaussian_field(120, 120, &[(60.0, 60.0, 0.3)], sigma, 0.05);
        for dx in [0.0, 1e-12] {
            let (core, ring) = core_and_ring(&data, None, 120, 120, (60.0 + dx, 60.0), 1.5, 0.05)
                .expect("core and ring present");
            assert!(
                core / ring >= 1.08,
                "offset {dx}: core {core} ring {ring} ({})",
                core / ring
            );
        }
    }

    /// Plan C R-PC-10: an otherwise-accepted fit with another seed of the plane inside its half-maximum contour, at
    /// least `0.5·F_field` from its own seed, is refused `Blend` (both fits of a merged pair), before the duplicate drop.
    mod blend {
        use super::*;
        use crate::test_support::trail_plane_fixture;

        /// The field width of every fixture here, px.
        const F: f64 = 4.0;

        fn alpha_of(fwhm: f64) -> f64 {
            fwhm / (2.0 * (2f64.powf(0.25) - 1.0).sqrt())
        }
        fn star(x: f64, y: f64, amp: f64) -> MoffatStar {
            one(x, y, amp, alpha_of(F))
        }
        fn plane(w: usize, h: usize, stars: &[MoffatStar], noise_seed: u64) -> Vec<f32> {
            let mut data = moffat_field(w, h, stars, 4.0, 0.05);
            add_noise(&mut data, 0.002, noise_seed);
            data
        }
        fn blends(refused: &RefusalCounts) -> usize {
            refused
                .by_reason
                .get(&RefusalReason::Blend)
                .copied()
                .unwrap_or(0)
        }

        /// Plan D D3 (PD-36): `mark_blend_neighbours` sets the one bit on a fit within the radius of a refused centre, the
        /// radius inclusive (the kd-tree's own test, `candidates`'), and moves nothing else; no refused centre, an empty list
        /// or a radius that is not a positive number marks nothing.
        #[test]
        fn mark_blend_neighbours_marks_inside_the_radius_inclusive_and_only_the_bit() {
            let fit = |x: f64, y: f64, flags: StarFlags| StarFit {
                x,
                y,
                background: 0.0,
                amplitude: 1.0,
                fwhm_x: F,
                fwhm_y: F,
                fwtm_x: 1.8 * F,
                fwtm_y: 1.8 * F,
                theta: 0.0,
                beta: 4.0,
                residual: 0.01,
                signal: 1.0,
                area: 50.0,
                peak5: f64::NAN,
                sky_ring: f64::NAN,
                sky_ring_sigma: f64::NAN,
                sky_ring_n: 0,
                ap_sum: 1.0,
                snr: f64::NAN,
                hfr: f64::NAN,
                flags,
                fwhm_eff: None,
                pre_snr: None,
                sigma_d: None,
                weight: 1.0,
            };
            // One refused centre at (100, 100); radius 24 px (6 x a field FWHM of 4).
            let refused = [(100.0, 100.0)];
            let radius = 6.0 * F;
            let mut fits = vec![
                fit(100.0 + radius, 100.0, StarFlags::default()), // exactly on the radius: marked
                fit(100.0 + radius + 0.01, 100.0, StarFlags::default()), // a hair beyond: not
                fit(100.0, 100.0 - radius + 0.5, StarFlags::EXTENDED), // inside: marked, EXTENDED kept
                fit(
                    100.0 + 3.0,
                    100.0 + 4.0,
                    StarFlags::SATURATED | StarFlags::BETA_AT_CAP,
                ), // 5 px: marked, the rest kept
                fit(400.0, 400.0, StarFlags::SIBLING_POINT),           // far: untouched
            ];
            let before = fits.clone();
            mark_blend_neighbours(&mut fits, &refused, radius);
            let marked: Vec<bool> = fits.iter().map(|f| f.flags.blend_neighbour()).collect();
            assert_eq!(marked, vec![true, false, true, true, false]);
            for (a, b) in fits.iter().zip(&before) {
                assert_eq!(
                    a.flags.bits() & !StarFlags::BLEND_NEIGHBOUR.bits(),
                    b.flags.bits(),
                    "no other flag moves"
                );
                assert_eq!(
                    format!(
                        "{:?}",
                        StarFit {
                            flags: b.flags,
                            ..*a
                        }
                    ),
                    format!("{b:?}"),
                    "no other field moves"
                );
            }
            for (list, centres, r) in [
                (&before, &[][..], radius),
                (&before, &refused[..], 0.0),
                (&before, &refused[..], f64::NAN),
                (&before, &refused[..], -1.0),
            ] {
                let mut untouched = list.clone();
                mark_blend_neighbours(&mut untouched, centres, r);
                assert_eq!(
                    format!("{untouched:?}"),
                    format!("{list:?}"),
                    "centres {centres:?}, radius {r}"
                );
            }
            let mut empty: Vec<StarFit> = Vec::new();
            mark_blend_neighbours(&mut empty, &refused, radius);
            assert!(empty.is_empty());
        }

    }

    /// The blend test over a list pass's two-part neighbours (a tree over the detected seeds, built once, less the own
    /// detections; the pass's list seeds beside it) refuses the fits, and only the fits, that one tree over the whole
    /// set refuses, with the same refusals in the same order.
    #[test]
    fn the_split_blend_test_equals_the_one_tree_over_both_parts() {
        let mut state = 0x9E37_79B9_7F4A_7C15u64;
        let mut next = move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state % 1_000_000) as f64 / 1_000_000.0
        };
        let (mut refused_in_all, mut fits_in_all) = (0usize, 0usize);
        for spacing in [1.6, 2.0, 2.6] {
            // The detected seeds: a jittered lattice; the list stars: a share of them, offset a little; the own
            // detections: the detected seed nearest each list star.
            let mut detected: Vec<Seed> = Vec::new();
            for gy in 0..40 {
                for gx in 0..40 {
                    let (x, y) = (gx as f64 * spacing + next(), gy as f64 * spacing + next());
                    detected.push(Seed { x, y, peak: 1.0, flux: 1.0 });
                }
            }
            let list: Vec<Seed> = detected
                .iter()
                .step_by(3)
                .map(|d| Seed { x: d.x + 0.3 * next(), y: d.y + 0.3 * next(), peak: 1.0, flux: 1.0 })
                .collect();
            let mut own = vec![false; detected.len()];
            for l in &list {
                let nearest = detected
                    .iter()
                    .enumerate()
                    .min_by(|a, b| (a.1.x - l.x).hypot(a.1.y - l.y).total_cmp(&(b.1.x - l.x).hypot(b.1.y - l.y)))
                    .map(|(j, _)| j)
                    .unwrap();
                own[nearest] = true;
            }
            let mut neighbours: Vec<Seed> =
                detected.iter().zip(&own).filter(|(_, &o)| !o).map(|(d, _)| *d).collect();
            let first = neighbours.len();
            neighbours.extend_from_slice(&list);
            let of_fit: Vec<usize> = (first..first + list.len()).collect();
            let points: Vec<(f64, f64)> = detected.iter().map(|s| (s.x, s.y)).collect();
            let tree = crate::geometry::kdtree::KdTree2::build(&points);
            let accepted: Vec<(usize, StarFit)> = list
                .iter()
                .enumerate()
                .map(|(i, l)| {
                    let mut f = StarFit::test_at(l.x + 0.1 * next(), l.y + 0.1 * next(), 1000.0);
                    f.fwhm_x = 2.0 + 3.0 * next();
                    f.fwhm_y = f.fwhm_x * (0.7 + 0.3 * next());
                    f.theta = 3.0 * next();
                    (i, f)
                })
                .collect();
            let fresh = || vec![Outcome::Refused(RefusalReason::Duplicate); list.len()];
            let (mut a1, mut o1) = (accepted.clone(), fresh());
            let r1 = refuse_blends(
                &mut a1,
                &mut o1,
                &list,
                Some(Neighbours { seeds: &neighbours, of_fit: &of_fit }),
                None,
                3.0,
                true,
            );
            let (mut a2, mut o2) = (accepted.clone(), fresh());
            let r2 = refuse_blends(
                &mut a2,
                &mut o2,
                &list,
                None,
                Some(NeighbourSplit { detected: &detected, tree: &tree, own: &own }),
                3.0,
                true,
            );
            refused_in_all += r1.len();
            fits_in_all += list.len();
            assert_eq!(r1, r2, "spacing {spacing}");
            assert_eq!(a1.iter().map(|a| a.0).collect::<Vec<_>>(), a2.iter().map(|a| a.0).collect::<Vec<_>>());
            assert_eq!(o1, o2);
        }
        assert!(refused_in_all > 20 && refused_in_all < fits_in_all, "{refused_in_all} refused of {fits_in_all}");
    }
}
