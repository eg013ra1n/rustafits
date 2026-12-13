//! Photometry (spec 2026-10-07 §2.1 `photometry`): the star's own sky annulus σ (PA-11 radii; owned here, I-2, and
//! reused by Task 11's `star_snr`) and the per-seed saturation test (F-3, spec §2.1 as revised 2026-10-09, PA-23,
//! ruling R-OSP-5).
//!
//! The saturation test is an established stacking program's method, adopted as is (owner ruling 2026-10-09); its
//! constants are that method's, not measured here. Per plane ([`SaturationPlane`], working units): `bg` = the module's
//! sky median, `σ` = the noise model's σ, `threshold = bg + 5σ`, `norm` = the plane's full scale and
//! `range = min(plane max, norm) − bg`. Per seed, on the seed's own region (F-1):
//! 1. **The plateau test at the seed pixel** ([`plateau_level`]): of pixel0's 8 neighbours, those at or above the
//!    threshold must number at least 3 (mono) or all 8 (a debayered colour plane), with `meanhigh − bg ≥ 0.7·range`
//!    and `pixel0 − minhigh ≤ 0.1·range`. The level is then `min(pixel0, norm) − 0.1·range`, else `norm`.
//! 2. **The verdict fit** ([`saturation_verdict`]): a free-β Moffat on the region's pixels below the level, the
//!    iteration limit ×3 when any pixel is excluded; no more pixels than the fit's 8 parameters refuses the seed
//!    [`RefusalReason::MostlySaturated`]. From Task 9 (F-4, ruling R-OSP-6) it is rustafits' bounded fit
//!    (`fit_moffat_2d_bounded`: ln β in [`BETA_BOUNDS`], start β [`BETA_START`], the corrected θ column), a point
//!    model; the unflagged bright seeds are the frame β's sample, each re-fitted on the same pixels from the same
//!    starts with the pixel-integrated model ([`integrated_beta`], the owner's E5; [`super::beta`]).
//! 3. **The flag**: the verdict fit's amplitude above the range, or (plateau-clip clause, owner 2026-10-09) a passed
//!    plateau test with `pixel0 − bg ≥ 0.9·range`, whatever the fitted amplitude and even when the fit failed.
//!
//! 4. **The cross-plane rule** (owner ruling 2026-10-09): on an image of more than one plane, a star flagged on any
//!    plane is flagged on every plane at that position (seeds within 1 px; [`super::cross_plane_flags`]), because the
//!    debayer mixes the channels.
//!
//! The order on the measure path is seeds → field width → verdicts → (every plane's verdicts, then the cross-plane
//! rule) → β sample → fits at β ([`super::prepare_plane`], [`super::finish_plane`]); every star is fitted at β and
//! carries its flag, and a flagged one (own or cross) is fitted without its pixels ≥ its level (Q6 as revised
//! 2026-10-09: an unflagged star is fitted with no exclusion).
//!
//! The star flux (F-5, Task 10, ruling R-OSP-7): a fit's `signal` is [`model_flux_in_fwtm`] (the fitted model's
//! analytic flux inside its own FWTM ellipse) times the plane's [`aperture_correction`] `c`, the median ratio of the
//! [`growth_curve_in`] flux at `5F` to the model flux over the 64 brightest isolated unsaturated fits — so the flux no
//! longer depends on how much of a profile its FWTM ellipse holds. The growth curve's sky is the star's stored B_i,
//! and a candidate whose fitted amplitude tops the plane's range is screened out (F-3's amplitude clause, on every
//! path; owner ruling R6, 2026-10-11). Round 4: off the measure path the screen's full scale is the caller's
//! ([`super::FitStarsOptions::full_scale`]), and a caller's footprint ([`super::FitStarsOptions::footprint`], LN's
//! `allowed` region) must hold a candidate's whole `12F` disc.
//!
//! One aperture-scale sky and noise per star (Task 10b, F-10, rulings B1–B4): every accepted fit carries B_i, the plain
//! mean of its present pixels at `10F ≤ d ≤ 12F` outside every seed's `3F` disc (R6's ring, [`ring_sky`], measured
//! once per fit after the duplicate drop, [`ring_skies`]), σ_i, the RMS of `v − B_i` over the same pixels, and n_i.
//! Every aperture consumer reads them and none re-estimates them: `c` now, Task 11's SNR and HFR later. The fit's own
//! local `b` stays free (B1): it is the model's scale, B_i the aperture's; `b − B_i` is the stored near/far diagnostic
//! ([`super::StarFit::sky_offset`]).

#[cfg(feature = "serde")]
use serde::{Deserialize, Serialize};
use std::collections::HashMap;

use crate::analysis::fitting::{fit_moffat_2d_bounded, PixelSample};
use rayon::prelude::*;

use super::beta::{BETA_BOUNDS, BETA_START};
use super::diagnostics::RefusalReason;
use super::analysis_mode::ListAperture;
use super::fit::{FitParams, FitScratch, Seed, StarFit};
use crate::stats;
#[cfg(test)]
use crate::stats::{median_in_place, MAD_TO_SIGMA};

/// PA-11: the annulus's inner radius is `max(3·FWHM, 6)` px …
#[cfg(test)]
pub const ANNULUS_INNER_PER_FWHM: f64 = 3.0;
#[cfg(test)]
pub const ANNULUS_INNER_MIN_PX: f64 = 6.0;
/// … and its width `max(FWHM, 3)` px.
#[cfg(test)]
pub const ANNULUS_WIDTH_MIN_PX: f64 = 3.0;
/// [`annulus_sigma`] reads nothing from fewer present pixels than this.
pub const ANNULUS_MIN_PIXELS: usize = 8;

/// The saturation test's detection threshold, `bg + THRESHOLD_SIGMA·σ` (spec §2.1).
pub const THRESHOLD_SIGMA: f64 = 5.0;
/// A plateau's neighbours stand at least this fraction of the range above `bg` on average (`meanhigh`).
pub const PLATEAU_MIN_LEVEL: f64 = 0.7;
/// A plateau's lowest high neighbour lies within this fraction of the range below pixel0; the level sits the same
/// fraction below pixel0.
pub const PLATEAU_RANGE: f64 = 0.1;
/// High neighbours a mono plane's plateau needs (of 8).
pub const PLATEAU_MONO_NEIGHBOURS: usize = 3;
/// High neighbours a colour plane's plateau needs: all of them.
pub const PLATEAU_COLOUR_NEIGHBOURS: usize = 8;
/// The verdict fit's iteration limit is this multiple of `FitParams::max_iter` when any pixel is excluded.
pub const EXCLUDED_ITERATION_FACTOR: usize = 3;
/// The verdict fit's free parameters (B, A, x0, y0, α_x, α_y, θ, β): no more unexcluded pixels than this refuses the
/// seed `MostlySaturated` (n ≤ p).
pub const VERDICT_FIT_PARAMS: usize = 8;

/// `2√(2 ln 2)`: a Gaussian's FWHM per σ (the verdict fit's start σ from `F_start`).
const GAUSSIAN_FWHM_PER_SIGMA: f64 = 2.354_820_045_030_949_3;

/// The star's own sky annulus (PA-11 radii: inner max(3·FWHM, 6), width max(FWHM, 3)): σ = 1.4826·MAD of the
/// finite, unmasked pixels present, and their count. Non-finite, masked and off-image pixels are absent (Review
/// Focus 1 and 5). `None` under 8 present pixels. Retired for the SNR by Task 10b's ruling B4 (no seed mask; its p90
/// read 1.09–1.32 of the truth): kept as a `#[cfg(test)]` function (a test is its only reader); Task 11 reads σ_i ([`ring_sky`]).
///
/// A pixel belongs to the ring when its centre lies at a distance `d` from `(x, y)` with `inner ≤ d < inner + width`.
#[cfg(test)]
pub fn annulus_sigma(
    plane: &[f32],
    w: usize,
    h: usize,
    x: f64,
    y: f64,
    fwhm: f64,
    mask: Option<&[bool]>,
) -> Option<(f64 /* sigma_sky */, usize /* n_sky */)> {
    let mut buf: Vec<f32> = Vec::new();
    if !(x.is_finite() && y.is_finite() && fwhm.is_finite()) || w == 0 || h == 0 {
        return None;
    }
    let inner = (ANNULUS_INNER_PER_FWHM * fwhm).max(ANNULUS_INNER_MIN_PX);
    let outer = inner + fwhm.max(ANNULUS_WIDTH_MIN_PX);
    let (in2, out2) = (inner * inner, outer * outer);
    let x0 = ((x - outer).floor() as i64).max(0);
    let x1 = ((x + outer).ceil() as i64).min(w as i64 - 1);
    let y0 = ((y - outer).floor() as i64).max(0);
    let y1 = ((y + outer).ceil() as i64).min(h as i64 - 1);
    for py in y0..=y1 {
        let dy = py as f64 - y;
        let row = py as usize * w;
        for px in x0..=x1 {
            let dx = px as f64 - x;
            let d2 = dx * dx + dy * dy;
            if d2 < in2 || d2 >= out2 {
                continue;
            }
            let i = row + px as usize;
            let v = plane[i];
            if v.is_finite() && mask.map_or(true, |m| m[i]) {
                buf.push(v);
            }
        }
    }
    let n = buf.len();
    if n < ANNULUS_MIN_PIXELS {
        return None;
    }
    let median = median_in_place(&mut buf);
    for v in buf.iter_mut() {
        *v = (*v - median).abs();
    }
    let mad = median_in_place(&mut buf);
    Some(((MAD_TO_SIGMA * mad) as f64, n))
}

/// The plane-level inputs of the saturation test (spec §2.1, PA-23), once per plane, in working units.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub struct SaturationPlane {
    /// The sky median (the module's sampled, clipped `SkyLevel::median`, PA-21), in working units.
    pub bg: f64,
    /// `bg + 5·σ`, σ the noise model's.
    pub threshold: f64,
    /// The plane's full scale: `ADU_SCALE` for a calibrated plane, the stored integer type's for raw ADU.
    pub norm: f64,
    /// `min(plane max, norm) − bg`.
    pub range: f64,
    /// A debayered colour plane: its plateau needs all 8 neighbours.
    pub colour: bool,
    /// The maximum of the plane's finite, unmasked pixels (uncapped by `norm`).
    pub plane_max: f64,
    /// How many present pixels equal [`SaturationPlane::plane_max`]: two or more is an exact clip.
    pub max_count: usize,
    /// The plane's near-clip floor (Task 10c, R10c-10), working units: derived once per plane after the verdict pass
    /// ([`derive_clip_floor`]); `None` until then and whenever the plane shows no clipped evidence, which leaves the
    /// near-clip clause with nothing to flag.
    pub clip_floor: Option<f64>,
    /// How many pieces of evidence set [`SaturationPlane::clip_floor`]: the tie (one) plus the certified cores.
    pub clip_evidence: usize,
}

impl SaturationPlane {
    /// No saturation test (F-4, Q7): every threshold, level and range infinite, so no seed has a plateau, no pixel is
    /// excluded and nothing is flagged. [`saturation_verdict`] on it is the bare bounded free-β fit from the verdict
    /// fit's own starts (a caller that ran no verdict takes its frame β from the pixel-integrated re-fit instead,
    /// [`super::beta::frame_beta`] via `integrated_beta_on_region`).
    pub const UNTESTED: SaturationPlane = SaturationPlane {
        bg: 0.0,
        threshold: f64::INFINITY,
        norm: f64::INFINITY,
        range: f64::INFINITY,
        colour: false,
        plane_max: f64::INFINITY,
        max_count: 0,
        clip_floor: None,
        clip_evidence: 0,
    };

    /// `threshold = bg + 5·sigma`, `range = min(plane_max, norm) − bg`; `plane_max` over the plane's finite,
    /// unmasked pixels. One pixel at the maximum, no floor ([`SaturationPlane::with_max_count`] says otherwise).
    pub fn new(bg: f64, sigma: f64, plane_max: f64, norm: f64, colour: bool) -> Self {
        SaturationPlane {
            bg,
            threshold: bg + THRESHOLD_SIGMA * sigma,
            norm,
            range: plane_max.min(norm) - bg,
            colour,
            plane_max,
            max_count: 1,
            clip_floor: None,
            clip_evidence: 0,
        }
    }

    /// The same plane with `n` present pixels at its maximum.
    pub fn with_max_count(mut self, n: usize) -> Self {
        self.max_count = n;
        self
    }

    /// The same plane with its near-clip floor set.
    pub fn with_clip_floor(mut self, floor: Option<f64>) -> Self {
        self.clip_floor = floor;
        self
    }

    /// The knot exemption's band test (Task 10c, R10c-1), read BEFORE any verdict exists: the maximum of the finite
    /// values `top3x3` stands within the plateau band of the clip, `max - bg >= (1 - PLATEAU_RANGE)·range`. An empty
    /// or all-non-finite set is not near the clip. On [`SaturationPlane::UNTESTED`] nothing is. The verdict's
    /// near-clip clause (class B) reads [`SaturationPlane::clip_floor`] instead; every floor is at or above this band
    /// (the plane max, or a pixel0 that passed clause 2's own band), so class B is a subset of what this test passes.
    pub(crate) fn near_clip(&self, top3x3: impl IntoIterator<Item = f64>) -> bool {
        let top = top3x3
            .into_iter()
            .filter(|v| v.is_finite())
            .fold(f64::NEG_INFINITY, f64::max);
        top - self.bg >= (1.0 - PLATEAU_RANGE) * self.range
    }
}

/// The plane's near-clip floor (Task 10c, R10c-10; owner: "adjust the threshold in the ideal case"): the lowest value
/// at which this plane's own clipped evidence shows a clip. Evidence is (1) the plane max, when two or more present
/// pixels equal it (an exact clip), and (2) `pixel0` of every verdict flagged by clause 1 (the fitted amplitude beyond
/// the range) AND clause 2 (a plateau with pixel0 within the band of the clip): a certified clipped core. The floor is
/// the minimum of the evidence, no margin (a 5σ margin changed no lab or real number); no evidence, no floor.
///
/// Why per plane: an exact clip collapses the floor onto the clip value, a flat-divided clip (calibrated frames) spans
/// the spread of its clipped values and the floor is its lowest, and a clip-free plane shows neither a tie nor a
/// certified core, so nothing is near a clip. Either clause alone certifies unclipped stars (clause 2 a big star with
/// a flat top, clause 1 the brightest star of a clip-free plane); together they certified none on the 11 clip-free
/// lab planes. `pixel0`, not the 3×3 maximum: on a debayered plane a core's 3×3 maximum is debayer overshoot.
///
/// Every floor is at least `bg + 0.9·range` (the tied maximum is the plane max; clause 2 holds pixel0 above the
/// band), so class B never flags a star the knot exemption's band test ([`SaturationPlane::near_clip`]) did not pass.
///
/// Limits: (a) a clipped plane whose clipped stars are all one-pixel clips has no tie and no certified core, so no
/// class B; (b) the floor never goes below the plateau band, so a clip lying below `bg + 0.9·range` (a mono plane
/// whose clip is 0.86 to 0.90 of the range) is not seen; (c) the floor is the frame-wide lowest clipped value, so an
/// unclipped star between it and a vignetted corner's clip is flagged; (d) one certified star can set the floor;
/// (e) clauses 1 and 2 keep their own clip-free false positives; (f) a `MostlySaturated` refusal (the heaviest clipped
/// core) has no verdict, so its pixel0 is never evidence: on a flat-divided clip whose lowest-clipped stars are all
/// refused, the floor sits too high (the miss side, never a false flag); (g) on an integer plane a chance tie at a
/// clip-free maximum sets a floor at the plane max, and class B then adds only the star(s) holding that pixel, which
/// clause 1 flags anyway (e).
pub(crate) fn derive_clip_floor<'a>(
    plane: &SaturationPlane,
    verdicts: impl IntoIterator<Item = &'a SaturationVerdict>,
) -> Option<(f64, usize)> {
    if !plane.range.is_finite() {
        return None;
    }
    let mut floor = (plane.max_count >= 2).then_some(plane.plane_max);
    let mut evidence = usize::from(floor.is_some());
    for v in verdicts {
        if v.by_amplitude && v.by_plateau_clip && v.pixel0.is_finite() {
            floor = Some(floor.map_or(v.pixel0, |f| f.min(v.pixel0)));
            evidence += 1;
        }
    }
    floor.map(|f| (f, evidence))
}

/// Re-reads clause 3 (class B) on a verdict that was made before the plane's floor existed: the plateau test did not
/// pass and the 3×3 maximum stands at or above [`SaturationPlane::clip_floor`]. Level and fit are untouched; `saturated`
/// is the star's own flag again (a cross flag is applied later).
pub(crate) fn mark_near_clip(plane: &SaturationPlane, v: &mut SaturationVerdict) {
    v.by_near_clip = !v.plateau && plane.clip_floor.is_some_and(|f| v.top3x3 >= f);
    v.saturated = v.by_amplitude || v.by_plateau_clip || v.by_near_clip;
}

/// The plateau test at the seed pixel: `region` is the unnormalised region in stamp coordinates (`x − cx`, `y − cy`,
/// plane values, as `fit_one` gathers it), so pixel0 is (0, 0) and `level` compares plane values; pixel0 = the
/// region's pixel at the rounded seed centre, its 8 neighbours from the region (an absent one is not above the
/// threshold); the neighbours ≥ `threshold` must number ≥ 3 (mono) or 8 (colour), with `meanhigh − bg ≥ 0.7·range`
/// and `pixel0 − minhigh ≤ 0.1·range`. `Some(level)` with `level = min(pixel0, norm) − 0.1·range` when it passes,
/// else `None` (the level is then `norm`).
///
/// The seed centre is rounded half up, `⌊s + 0.5⌋`: in stamp coordinates that is always (0, 0) for a seed whose
/// `cx = round(x)` (`fit_one`'s own pixel, rounded half away from zero on a positive image coordinate), including a
/// seed exactly between two pixels. A region without pixel0 has no plateau.
#[cfg(test)]
pub(crate) fn plateau_level(
    region: &[PixelSample],
    seed_x: f64,
    seed_y: f64,
    plane: &SaturationPlane,
) -> Option<f64> {
    plateau_test(region, seed_x, seed_y, plane).map(|(level, _)| level)
}

/// The plateau level with pixel0's value beside it: `Some((level, pixel0))` when the test passes. The plateau-clip clause readss
/// pixel0 against the clip band.
pub(crate) fn plateau_test(
    region: &[PixelSample],
    seed_x: f64,
    seed_y: f64,
    plane: &SaturationPlane,
) -> Option<(f64, f64)> {
    let (px0, py0) = ((seed_x + 0.5).floor(), (seed_y + 0.5).floor());
    let mut pixel0: Option<f64> = None;
    let (mut n_high, mut sum_high, mut min_high) = (0usize, 0.0f64, f64::INFINITY);
    for s in region {
        let (dx, dy) = (s.x - px0, s.y - py0);
        if dx.abs() > 1.0 || dy.abs() > 1.0 {
            continue;
        }
        if dx == 0.0 && dy == 0.0 {
            pixel0 = Some(s.value);
        } else if s.value >= plane.threshold {
            n_high += 1;
            sum_high += s.value;
            min_high = min_high.min(s.value);
        }
    }
    let pixel0 = pixel0?;
    let needed = if plane.colour {
        PLATEAU_COLOUR_NEIGHBOURS
    } else {
        PLATEAU_MONO_NEIGHBOURS
    };
    if n_high < needed {
        return None;
    }
    let mean_high = sum_high / n_high as f64;
    if mean_high - plane.bg < PLATEAU_MIN_LEVEL * plane.range
        || pixel0 - min_high > PLATEAU_RANGE * plane.range
    {
        return None;
    }
    Some((pixel0.min(plane.norm) - PLATEAU_RANGE * plane.range, pixel0))
}

/// One seed's saturation verdict (spec §2.1, PA-23). `saturated` is the flag the fit copies; `level` is the exclusion
/// the fit at β applies (Q6).
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub struct SaturationVerdict {
    /// The plateau test passed.
    pub plateau: bool,
    /// Its level, else norm (working units).
    pub level: f64,
    /// The region's pixels ≥ level, left out of the verdict fit.
    pub excluded: u32,
    /// The verdict fit's A (working units).
    pub amplitude: f64,
    /// Its free β, inside [`BETA_BOUNDS`]: the point model's, reported (the probe's verdict line). The frame β's
    /// sample does not read it: a sample star is re-fitted pixel-integrated ([`integrated_beta`], E5), because the
    /// point model reads an undersampled star's β high.
    pub beta: f64,
    /// Its FWHM, `√(fwhm_x·fwhm_y)` (the payoff reads it, C-d).
    pub fwhm: f64,
    /// The star's own flag or a cross flag: `by_amplitude || by_plateau_clip || by_near_clip || cross`.
    pub saturated: bool,
    /// Clause 1: the verdict fit succeeded and `amplitude > range`.
    pub by_amplitude: bool,
    /// Clause 2 (plateau-clip, owner 2026-10-09): the plateau test passed and `pixel0 − bg ≥ 0.9·range` (pixel0 within the
    /// test's own 0.1·range band of the clip), whatever the fitted amplitude. It needs no fit: a verdict whose fit
    /// failed (`fit = false`) with a passed plateau at the clip is flagged.
    pub by_plateau_clip: bool,
    /// Clause 3 (near-clip, Task 10c): the plateau test did NOT pass and the 3x3 maximum about the seed pixel stands
    /// within the plateau band of the clip ([`SaturationPlane::near_clip`]). An undersampled star clipped on about one
    /// pixel has no plateau (its neighbours are not high), so clause 2 cannot see it; its clipped pixel stays in the
    /// fit (level and fit unchanged) and the point model's beta rises instead of the amplitude passing the range.
    /// Like clause 2 it needs no fit: it holds when the verdict fit failed.
    pub by_near_clip: bool,
    /// The region's pixel at the rounded seed centre (working units), NaN when the region lacks it.
    pub pixel0: f64,
    /// The maximum of the region's finite pixels within the 3x3 about the seed pixel (working units); negative
    /// infinity when there are none. Clause 3 reads it against the plane's floor.
    pub top3x3: f64,
    /// `false` = the verdict fit failed (not n ≤ p): `amplitude`, `beta`, `fwhm` NaN, `saturated` false unless a cross
    /// flag. A β at a bound is a successful fit.
    pub fit: bool,
    /// The verdict fit's LM iterations (F-4: [`super::FitDiagnostics::iterations`]); 0 when the fitter returned
    /// nothing.
    pub iterations: u16,
    /// The flag came from another plane (the cross-plane rule, owner ruling 2026-10-09, ruling R-OSP-5): on an image of
    /// more than one plane a star flagged on any plane is flagged on every plane at that position
    /// ([`super::cross_plane_flags`]); `saturated` is then true and the rest of the verdict stays this plane's own.
    /// Always `false` on a single plane.
    pub cross: bool,
    /// The verdict fit passed the fit's own centre and region tests (Task 10b ruling A4; `CentreMoved`,
    /// `CentreAtRim`, `RegionTooSmall`, [`super::fit`]'s `placement`, on the seed's region): only a centred verdict
    /// joins the frame β's sample. `false` when the fit failed (`fit = false`).
    pub centred: bool,
}

/// Spec §2.1 per seed (PA-23): the plateau test, the level, then the free-β verdict fit (`fit_moffat_2d_bounded` in
/// [`BETA_BOUNDS`] from β [`BETA_START`], Task 9; `fit_moffat_2d` through Task 8) on the region's pixels below the
/// level, started at `b0`, the seed and `f_start` (PA-12), with `3 × params.max_iter` when any pixel is excluded.
/// `Err(MostlySaturated)` when ≤ 8 pixels remain (the fit's 8 parameters).
///
/// `region`, `seed_x`, `seed_y` are in stamp coordinates, as [`plateau_level`] reads them. The fit sees the module's
/// conditioned problem (F-2): the values `(v − b0)/a0` with `a0` = the region's maximum − `b0`, started at B = 0,
/// A = 1, round at `σ = f_start/2.3548`, θ = 0; the amplitude is mapped back to working units. A fit that returns
/// nothing (α < 0.3, A ≤ 0, a non-finite parameter, or a solve that never left its start — fix round A3), or a
/// non-finite or non-positive amplitude or width, is `fit = false` (no refusal; Q4; no amplitude flag, but the plateau-clip clause still applies); a β at a bound is a fit.
/// A successful fit is `centred` when it passes the fit's centre and region tests on the region of radius `r` about
/// the stamp origin (Task 10b ruling A4).
#[allow(clippy::too_many_arguments)]
pub(crate) fn saturation_verdict(
    region: &[PixelSample],
    seed_x: f64,
    seed_y: f64,
    b0: f64,
    f_start: f64,
    r: f64,
    plane: &SaturationPlane,
    params: &FitParams,
    scratch: &mut FitScratch,
) -> Result<SaturationVerdict, RefusalReason> {
    let test = plateau_test(region, seed_x, seed_y, plane);
    let plateau = test.map(|(level, _)| level);
    let level = plateau.unwrap_or(plane.norm);
    // plateau-clip clause: pixel0 within the plateau test's own band (0.1·range) of the clip
    let by_plateau_clip =
        test.is_some_and(|(_, pixel0)| pixel0 - plane.bg >= (1.0 - PLATEAU_RANGE) * plane.range);
    // near-clip clause (class B): no plateau and the 3x3 maximum at or above the plane's floor. The floor is derived
    // from the plane's verdicts after this pass ([`derive_clip_floor`]), so a plane without one yet flags nothing and
    // [`mark_near_clip`] re-reads this clause; the 3x3 maximum and pixel0 are kept for it.
    let (px0, py0) = ((seed_x + 0.5).floor(), (seed_y + 0.5).floor());
    let top3x3 = region
        .iter()
        .filter(|s| (s.x - px0).abs() <= 1.0 && (s.y - py0).abs() <= 1.0)
        .map(|s| s.value)
        .filter(|v| v.is_finite())
        .fold(f64::NEG_INFINITY, f64::max);
    let pixel0 = region
        .iter()
        .find(|s| s.x == px0 && s.y == py0)
        .map_or(f64::NAN, |s| s.value);
    let by_near_clip = plateau.is_none() && plane.clip_floor.is_some_and(|f| top3x3 >= f);
    let kept = &mut scratch.verdict;
    let Some((a0, excluded)) = verdict_pixels(region, level, b0, kept) else {
        return Err(RefusalReason::MostlySaturated);
    };
    let max_iter = verdict_max_iter(excluded, params);
    let sigma = f_start / GAUSSIAN_FWHM_PER_SIGMA;
    let mut verdict = SaturationVerdict {
        plateau: plateau.is_some(),
        level,
        excluded,
        amplitude: f64::NAN,
        beta: f64::NAN,
        fwhm: f64::NAN,
        saturated: by_plateau_clip || by_near_clip,
        by_amplitude: false,
        by_plateau_clip,
        by_near_clip,
        pixel0,
        top3x3,
        fit: false,
        cross: false,
        iterations: 0,
        centred: false,
    };
    let Some(m) = fit_moffat_2d_bounded(
        kept,
        0.0,
        1.0,
        seed_x,
        seed_y,
        sigma,
        sigma,
        0.0,
        BETA_START,
        BETA_BOUNDS,
        max_iter,
        params.conv_tol,
        params.max_rejects,
        1,
    ) else {
        return Ok(verdict);
    };
    verdict.iterations = u16::try_from(m.iters).unwrap_or(u16::MAX);
    let amplitude = m.a * a0;
    let fwhm = (m.fwhm_x() * m.fwhm_y()).sqrt();
    if !(amplitude.is_finite()
        && amplitude > 0.0
        && m.beta.is_finite()
        && fwhm.is_finite()
        && fwhm > 0.0)
    {
        return Ok(verdict);
    }
    verdict.amplitude = amplitude;
    verdict.beta = m.beta;
    verdict.fwhm = fwhm;
    verdict.by_amplitude = amplitude > plane.range;
    verdict.saturated = verdict.by_amplitude || by_plateau_clip || by_near_clip;
    verdict.fit = true;
    verdict.centred = super::fit::placement(
        (m.x0, m.y0),
        (m.alpha_x, m.alpha_y),
        m.beta,
        (seed_x, seed_y),
        (0.0, 0.0, r),
        m.theta,
        params,
    )
    .is_ok();
    Ok(verdict)
}

/// The verdict fit's pixels (spec §2.1): the region's pixels below `level`, conditioned `(v − b0)/a0` into `kept`
/// (cleared first), with `a0` = the region's maximum − `b0` (at least 1e-9) — the maximum over every region pixel, the
/// excluded ones included. `Some((a0, excluded))`, or `None` when no more pixels remain than the fit's 8 parameters.
fn verdict_pixels(
    region: &[PixelSample],
    level: f64,
    b0: f64,
    kept: &mut Vec<PixelSample>,
) -> Option<(f64, u32)> {
    kept.clear();
    let mut peak = f64::NEG_INFINITY;
    let mut excluded = 0u32;
    for s in region {
        peak = peak.max(s.value);
        if s.value >= level {
            excluded += 1;
        } else {
            kept.push(PixelSample {
                x: s.x,
                y: s.y,
                value: s.value,
            });
        }
    }
    if kept.len() <= VERDICT_FIT_PARAMS {
        return None;
    }
    let a0 = (peak - b0).max(1e-9);
    for s in kept.iter_mut() {
        s.value = (s.value - b0) / a0;
    }
    Some((a0, excluded))
}

/// The verdict fit's iteration limit: `params.max_iter`, ×[`EXCLUDED_ITERATION_FACTOR`] when any pixel is excluded.
fn verdict_max_iter(excluded: u32, params: &FitParams) -> usize {
    if excluded > 0 {
        EXCLUDED_ITERATION_FACTOR * params.max_iter
    } else {
        params.max_iter
    }
}

/// One sample star's β for the frame β (F-4 as revised by the owner's ruling E5, 2026-10-09; ruling R-OSP-6): the
/// verdict fit's own problem — the region's pixels below `level` (the verdict's level), conditioned as
/// [`saturation_verdict`] conditions them, started at B = 0, A = 1, the seed, round at `σ = f_start/2.3548`, θ = 0
/// and β [`BETA_START`], in [`BETA_BOUNDS`], with the verdict's iteration budget — fitted with the PIXEL-INTEGRATED
/// bounded free-β Moffat at `k = `[`super::beta::sample_subsample`]`(f_start)` sub-samples per pixel side. The point
/// model reads an undersampled star's β high (its pixels integrate a flatter core); the integrated one does not.
/// `None` when no more pixels remain than the fit's 8 parameters, or when the fit fails the verdict fit's own
/// acceptance (no fit — a solve that never left its start among them, fix round A3; a non-finite or non-positive
/// amplitude or width; a non-finite β): the caller counts the star out of the sample. A β at a bound is a fit.
#[allow(clippy::too_many_arguments)]
pub(crate) fn integrated_beta(
    region: &[PixelSample],
    seed_x: f64,
    seed_y: f64,
    b0: f64,
    f_start: f64,
    level: f64,
    params: &FitParams,
    scratch: &mut FitScratch,
) -> Option<f64> {
    let kept = &mut scratch.verdict;
    let (_, excluded) = verdict_pixels(region, level, b0, kept)?;
    let sigma = f_start / GAUSSIAN_FWHM_PER_SIGMA;
    let m = fit_moffat_2d_bounded(
        kept,
        0.0,
        1.0,
        seed_x,
        seed_y,
        sigma,
        sigma,
        0.0,
        BETA_START,
        BETA_BOUNDS,
        verdict_max_iter(excluded, params),
        params.conv_tol,
        params.max_rejects,
        super::beta::sample_subsample(f_start),
    )?;
    let fwhm = (m.fwhm_x() * m.fwhm_y()).sqrt();
    (m.a.is_finite() && m.a > 0.0 && m.beta.is_finite() && fwhm.is_finite() && fwhm > 0.0)
        .then_some(m.beta)
}

/// F-5 (Task 10, ruling R-OSP-7): the growth-curve aperture's radius per frame FWHM `F` — a star's growth-curve flux
/// is the sum over the pixels whose centres lie within `5F` of its fitted centre.
pub const GROWTH_RADIUS_PER_FWHM: f64 = 5.0;
/// The growth-curve aperture's local sky (owner ruling R6, 2026-10-11; from Task 10b every accepted star's B_i,
/// ruling B2, [`ring_sky`]): the plain mean of the present pixels at `10F ≤ d ≤ 12F` from the same centre that lie
/// outside every seed's [`GROWTH_RIM_SEED_MASK_PER_FWHM`] disc. Far enough out that a star's own wing barely reaches
/// it; the mask keeps the neighbours' cores out of it.
pub const GROWTH_RIM_INNER_PER_FWHM: f64 = 10.0;
pub const GROWTH_RIM_OUTER_PER_FWHM: f64 = 12.0;
/// The radius, per frame FWHM, of the disc about every seed of the call (the star's own included, by its seed
/// position) whose pixels the ring sky B_i leaves out (R6).
pub const GROWTH_RIM_SEED_MASK_PER_FWHM: f64 = 3.0;
/// A fit whose centre lies within this many FIELD widths (`FitOutcome::field_width`) of another seed handed to the
/// fitter, accepted or not, is not isolated and does not enter the aperture correction.
pub const CORRECTION_ISOLATION_PER_FIELD_FWHM: f64 = 6.0;
/// The aperture correction is the median over at most this many qualifying fits, the brightest by model flux.
pub const CORRECTION_STARS: usize = 64;
/// Fewer ratios than this: no correction (`c = 1`, `aperture_correction: None`, one `warn!` per plane).
pub const CORRECTION_MIN_RATIOS: usize = 5;
/// A candidate whose [`StarFit::snr`] is below this (or NaN) does not enter the aperture correction's sample (Plan B B4,
/// PB-13'): the faint end's growth / model ratio departs from the bright end's by an additive growth bias and by the fit
/// bias of a β-bound plane, neither of which is the aperture's captured fraction.
pub const CORRECTION_MIN_SNR: f64 = 20.0;
/// On an image of more than one plane a candidate with no seed of another plane within this many px of its fitted centre
/// is not a point source of the sky (a hot pixel the debayer left on one plane) and does not enter the aperture
/// correction (Plan B B4, PB-12'; the cross-plane rule's 1 px, [`super::CROSS_PLANE_MATCH_PX`], widened by the fit's own
/// centre scatter). This is the floor of the radius; see [`POINT_SOURCE_MATCH_PER_FIELD_FWHM`] for its growth with the FWHM.
pub const POINT_SOURCE_MATCH_PX: f64 = 1.5;
/// The point-source screen's radius also grows with the sampling (R-PB4-2): `max(POINT_SOURCE_MATCH_PX, this * field
/// FWHM)`. The R-G / G-B centroid offset of atmospheric dispersion and lateral colour scales with the seeing FWHM as the
/// fit's centre scatter does, while 1.5 px is fixed; on a fine-sampled image at low altitude a fixed radius would refuse
/// the real stars of the red or blue plane.
pub const POINT_SOURCE_MATCH_PER_FIELD_FWHM: f64 = 0.5;

/// The point-source screen's radius (R-PB4-2): `max(`[`POINT_SOURCE_MATCH_PX`]`, `[`POINT_SOURCE_MATCH_PER_FIELD_FWHM`]
/// ` * field_fwhm)`, the floor alone where the field FWHM is not a positive number. The colour sample's taking-back of an
/// extended candidate (Plan D D2, PD-9) reads the same radius.
pub fn point_source_match_px(field_fwhm: f64) -> f64 {
    if field_fwhm.is_finite() && field_fwhm > 0.0 {
        POINT_SOURCE_MATCH_PX.max(POINT_SOURCE_MATCH_PER_FIELD_FWHM * field_fwhm)
    } else {
        POINT_SOURCE_MATCH_PX
    }
}

/// Positions by `radius`-wide cell: whether any lies within `radius` of a point (Euclidean, inclusive), looking at the
/// 3 x 3 cells about it.
pub struct NearIndex {
    radius: f64,
    by_cell: HashMap<(i64, i64), Vec<(f64, f64)>>,
}

impl NearIndex {
    fn cell(&self, x: f64, y: f64) -> (i64, i64) {
        (
            (x / self.radius).floor() as i64,
            (y / self.radius).floor() as i64,
        )
    }

    /// `radius` must be a positive finite number ([`point_source_match_px`] is).
    pub fn new(points: impl Iterator<Item = (f64, f64)>, radius: f64) -> NearIndex {
        let mut index = NearIndex {
            radius,
            by_cell: HashMap::new(),
        };
        for (x, y) in points {
            let at = index.cell(x, y);
            index.by_cell.entry(at).or_default().push((x, y));
        }
        index
    }

    pub fn any_within(&self, x: f64, y: f64) -> bool {
        let (cx, cy) = self.cell(x, y);
        (cx - 1..=cx + 1).any(|gx| {
            (cy - 1..=cy + 1).any(|gy| {
                self.by_cell.get(&(gx, gy)).is_some_and(|at| {
                    at.iter()
                        .any(|&(sx, sy)| (sx - x).hypot(sy - y) <= self.radius)
                })
            })
        })
    }
}

/// One growth / model ratio of the aperture correction's sample: the candidate's [`model_flux_in_fwtm`] (the sort key)
/// and its [`growth_curve_in`] flux over it. Reported (the probe's `--dump-ratios`), never read.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ApertureRatio {
    pub model: f64,
    pub ratio: f64,
}

/// What [`aperture_correction`] left out of its candidates and the ratios it took the median over, brightest first
/// (Plan B B4, PB-12' / PB-13'). `point_source` counts the clip-screened candidates with no seed of another plane within
/// [`POINT_SOURCE_MATCH_PX`] (0 where no screen runs: one plane, LN's refits), `below_snr` those of the rest under
/// [`CORRECTION_MIN_SNR`]. `rescued` (Plan D D2, PD-9) counts the extended candidates the colour sample took back into the
/// list (0 where it takes none back). The ratios are those of floor (i) too (1 to 4 of them); empty where no ratio was
/// read. Reported, not persisted.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct ApertureScreens {
    pub point_source: usize,
    pub below_snr: usize,
    pub rescued: usize,
    pub ratios: Vec<ApertureRatio>,
}

/// The fitted Moffat's flux inside its own FWTM ellipse (F-5): the analytic integral
/// `A·π·αx·αy/(β−1)·(1 − 10^{(1−β)/β})` of the model, no pixel read — the same fraction `1 − 10^{(1−β)/β}` of the
/// model's total at every star of one β, which [`aperture_correction`] then scales to the star's measured light. The
/// α are the fitted FWHMs' (`α = FWHM / (2√(2^{1/β} − 1))`); at β = 1 the limit `ln 10` stands for
/// `(1 − 10^{(1−β)/β})/(β − 1)`.
pub fn model_flux_in_fwtm(f: &StarFit) -> f64 {
    let per_alpha = 2.0 * (2f64.powf(1.0 / f.beta) - 1.0).sqrt();
    let (ax, ay) = (f.fwhm_x / per_alpha, f.fwhm_y / per_alpha);
    let enclosed = if (f.beta - 1.0).abs() < 1e-12 {
        std::f64::consts::LN_10
    } else {
        (1.0 - 10f64.powf((1.0 - f.beta) / f.beta)) / (f.beta - 1.0)
    };
    f.amplitude * std::f64::consts::PI * ax * ay * enclosed
}

/// The plane-wide union of the discs of radius `r` about every seed of one fit call (F-5, owner ruling R6): a pixel is
/// covered when its centre lies within `r` of a seed's own position (`d² ≤ r²`; seed coordinates, not fitted centres).
/// One bit per pixel, built once per call; [`ring_sky`] leaves the covered pixels out.
pub(crate) struct SeedMask {
    bits: Vec<std::sync::atomic::AtomicU64>,
}

/// Seeds one painting task takes; a mask of fewer seeds than two tasks is painted on the calling thread.
const SEED_MASK_TASK: usize = 512;

impl SeedMask {
    /// The union is order-free (every seed ORs its own pixels in), so the seeds are painted in parallel chunks, each
    /// word an atomic OR: the bits are those of the one-thread loop, whichever thread paints which seed.
    pub(crate) fn new(w: usize, h: usize, seeds: &[Seed], r: f64) -> SeedMask {
        use std::sync::atomic::{AtomicU64, Ordering};
        let bits: Vec<AtomicU64> = std::iter::repeat_with(|| AtomicU64::new(0))
            .take((w * h).div_ceil(64))
            .collect();
        if r.is_finite() && r >= 0.0 && w > 0 && h > 0 {
            let (r2, ri) = (r * r, r.ceil() as i64);
            let (xmax, ymax) = (w as i64 - 1, h as i64 - 1);
            let paint = |chunk: &[Seed]| {
                for s in chunk.iter().filter(|s| s.x.is_finite() && s.y.is_finite()) {
                    let x0 = (s.x.floor() as i64).saturating_sub(ri).max(0);
                    let x1 = (s.x.ceil() as i64).saturating_add(ri).min(xmax);
                    let y0 = (s.y.floor() as i64).saturating_sub(ri).max(0);
                    let y1 = (s.y.ceil() as i64).saturating_add(ri).min(ymax);
                    for py in y0..=y1 {
                        let dy2 = (py as f64 - s.y).powi(2);
                        // A row's pixels are consecutive bits: one OR per word touched, not one per pixel.
                        let (mut word, mut acc) = (usize::MAX, 0u64);
                        for px in x0..=x1 {
                            if (px as f64 - s.x).powi(2) + dy2 <= r2 {
                                let i = py as usize * w + px as usize;
                                if i / 64 != word {
                                    if acc != 0 {
                                        bits[word].fetch_or(acc, Ordering::Relaxed);
                                    }
                                    word = i / 64;
                                    acc = 0;
                                }
                                acc |= 1u64 << (i % 64);
                            }
                        }
                        if acc != 0 {
                            bits[word].fetch_or(acc, Ordering::Relaxed);
                        }
                    }
                }
            };
            if seeds.len() >= 2 * SEED_MASK_TASK {
                seeds.par_chunks(SEED_MASK_TASK).for_each(paint);
            } else {
                paint(seeds);
            }
        }
        SeedMask { bits }
    }

    /// Pixel `i` (row-major) lies within `r` of a seed.
    fn covers(&self, i: usize) -> bool {
        (self.bits[i / 64].load(std::sync::atomic::Ordering::Relaxed) >> (i % 64)) & 1 == 1
    }
}

/// [`SeedMask`] over one rectangle of the plane, `(y0, y1, x0, x1)` inclusive, from the seeds that can reach it: the same
/// test per pixel (`d² <= r²` in the same arithmetic, finite seeds only), so inside the rectangle a pixel is covered
/// exactly when the plane-wide mask covers it, provided `seeds` holds every seed within `r` of the rectangle.
pub(crate) struct WindowMask {
    w: usize,
    x0: i64,
    y0: i64,
    cols: usize,
    rows: usize,
    bits: Vec<u64>,
}

impl WindowMask {
    pub(crate) fn new<'s>(
        w: usize,
        (y0, y1, x0, x1): (i64, i64, i64, i64),
        seeds: impl Iterator<Item = &'s Seed>,
        r: f64,
    ) -> WindowMask {
        let (cols, rows) = ((x1 - x0 + 1).max(0) as usize, (y1 - y0 + 1).max(0) as usize);
        let mut bits = vec![0u64; (cols * rows).div_ceil(64)];
        if r.is_finite() && r >= 0.0 {
            let (r2, ri) = (r * r, r.ceil() as i64);
            for s in seeds.filter(|s| s.x.is_finite() && s.y.is_finite()) {
                let sx0 = ((s.x.floor() as i64).saturating_sub(ri)).max(x0);
                let sx1 = ((s.x.ceil() as i64).saturating_add(ri)).min(x1);
                let sy0 = ((s.y.floor() as i64).saturating_sub(ri)).max(y0);
                let sy1 = ((s.y.ceil() as i64).saturating_add(ri)).min(y1);
                for py in sy0..=sy1 {
                    let dy2 = (py as f64 - s.y).powi(2);
                    for px in sx0..=sx1 {
                        if (px as f64 - s.x).powi(2) + dy2 <= r2 {
                            let k = (py - y0) as usize * cols + (px - x0) as usize;
                            bits[k / 64] |= 1u64 << (k % 64);
                        }
                    }
                }
            }
        }
        WindowMask { w, x0, y0, cols, rows, bits }
    }

    /// Pixel `i` (row-major on the plane) lies within `r` of a seed; a pixel outside the rectangle reads false.
    pub(crate) fn covers(&self, i: usize) -> bool {
        let (px, py) = ((i % self.w) as i64 - self.x0, (i / self.w) as i64 - self.y0);
        if px < 0 || py < 0 || px as usize >= self.cols || py as usize >= self.rows {
            return false;
        }
        let k = py as usize * self.cols + px as usize;
        (self.bits[k / 64] >> (k % 64)) & 1 == 1
    }
}

/// One star's aperture-scale sky and noise (Task 10b, F-10, rulings B2 and B4), in the plane's units: what
/// [`ring_sky`] reads over R6's ring.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RingSky {
    /// B_i: the plain mean of the ring's present pixels.
    pub mean: f64,
    /// σ_i: the RMS of `v − B_i` over the same pixels.
    pub sigma: f64,
    /// n_i: the present ring pixels read.
    pub n: u32,
}

/// A star's aperture-scale sky B_i and noise σ_i (Task 10b, F-10, rulings B2 and B4): R6's ring — the pixels whose
/// centres lie at `10F ≤ d ≤ 12F` from `(x, y)` ([`GROWTH_RIM_INNER_PER_FWHM`], [`GROWTH_RIM_OUTER_PER_FWHM`]) that
/// are present (finite, unmasked, and inside the caller's `footprint`), on the plane, and outside every seed's disc
/// (`seeds`, [`GROWTH_RIM_SEED_MASK_PER_FWHM`]` · F`, built once per call). `mean` is their plain mean, summed in
/// row-major order (the sum the growth curve's rim read before Task 10b, bit for bit, wherever the `12F` disc lies on
/// the plane and the footprint); `sigma` is the RMS of `v − mean` over the same pixels; a star near an edge reads its
/// partial ring. `None` under [`ANNULUS_MIN_PIXELS`] present pixels or for a non-finite centre or width.
#[allow(clippy::too_many_arguments)]
pub(crate) fn ring_sky(
    data: &[f32],
    mask: Option<&[bool]>,
    footprint: Option<&[bool]>,
    seeds: &SeedMask,
    w: usize,
    h: usize,
    x: f64,
    y: f64,
    fwhm: f64,
) -> Option<RingSky> {
    ring_sky_by(data, mask, footprint, &|i| seeds.covers(i), w, h, x, y, fwhm)
}

/// The window of the plane a star's ring can touch, `(y0, y1, x0, x1)` inclusive: the pixel rows and columns within the
/// ring's outer radius, on the plane. `None` for a non-finite centre or width, an empty plane or a window off the plane.
fn ring_window(w: usize, h: usize, x: f64, y: f64, fwhm: f64) -> Option<(i64, i64, i64, i64)> {
    let r_out = GROWTH_RIM_OUTER_PER_FWHM * fwhm;
    if !(x.is_finite() && y.is_finite() && r_out.is_finite() && r_out > 0.0) || w == 0 || h == 0 {
        return None;
    }
    let (y0, y1) = (
        (y - r_out).ceil().max(0.0),
        (y + r_out).floor().min((h - 1) as f64),
    );
    let (x0, x1) = (
        (x - r_out).ceil().max(0.0),
        (x + r_out).floor().min((w - 1) as f64),
    );
    if y1 < y0 || x1 < x0 {
        return None;
    }
    Some((y0 as i64, y1 as i64, x0 as i64, x1 as i64))
}

/// [`ring_sky`] with the seed discs as a predicate on the pixel's row-major index (`covered(i)`: pixel `i` lies within
/// the disc radius of a seed) instead of a plane-wide [`SeedMask`]; it is asked about the ring window's pixels only.
#[allow(clippy::too_many_arguments)]
fn ring_sky_by(
    data: &[f32],
    mask: Option<&[bool]>,
    footprint: Option<&[bool]>,
    covered: &dyn Fn(usize) -> bool,
    w: usize,
    h: usize,
    x: f64,
    y: f64,
    fwhm: f64,
) -> Option<RingSky> {
    let (r_in, r_out) = (
        GROWTH_RIM_INNER_PER_FWHM * fwhm,
        GROWTH_RIM_OUTER_PER_FWHM * fwhm,
    );
    let (y0, y1, x0, x1) = ring_window(w, h, x, y, fwhm)?;
    let (r_in2, r_out2) = (r_in * r_in, r_out * r_out);
    // The plain sum is the mean's (row-major, as the growth curve's rim summed it); the variance reads sums shifted by
    // the first ring value, so no large sky level cancels in them.
    let (mut sum, mut n) = (0.0f64, 0usize);
    let (mut shift, mut s1, mut s2) = (f64::NAN, 0.0f64, 0.0f64);
    for py in y0..=y1 {
        let dy2 = (py as f64 - y).powi(2);
        if dy2 > r_out2 {
            continue;
        }
        // The pixels surely inside the inner circle (one pixel of margin) are never read: every pixel left is tested
        // by the same `d²` as before, so the ring's set and order do not change.
        let half = if dy2 < r_in2 {
            (r_in2 - dy2).sqrt() - 1.0
        } else {
            0.0
        };
        let (skip_lo, skip_hi) = if half > 0.0 {
            ((x - half).floor() as i64 + 1, (x + half).ceil() as i64 - 1)
        } else {
            (i64::MAX, i64::MIN)
        };
        let row = py as usize * w;
        // (The margin holds while r_out < ~1e7 px, far beyond any ring: 10-12 F.)
        // The row's pixels past the outer circle (one pixel of margin) are never read either: each one fails the
        // `d2 > r_out2` test below, so the ring's set and order do not change.
        let reach = (r_out2 - dy2).sqrt() + 1.0;
        let (row_x0, row_x1) = (
            x0.max((x - reach).floor() as i64),
            x1.min((x + reach).ceil() as i64),
        );
        let mut px = row_x0;
        while px <= row_x1 {
            if px >= skip_lo && px <= skip_hi {
                px = skip_hi + 1;
                continue;
            }
            let d2 = (px as f64 - x).powi(2) + dy2;
            let i = row + px as usize;
            px += 1;
            if d2 < r_in2 || d2 > r_out2 || covered(i) {
                continue;
            }
            let v = data[i];
            if !(v.is_finite() && mask.map_or(true, |m| m[i]) && footprint.map_or(true, |f| f[i])) {
                continue;
            }
            let v = v as f64;
            sum += v;
            n += 1;
            if shift.is_nan() {
                shift = v;
            }
            let d = v - shift;
            s1 += d;
            s2 += d * d;
        }
    }
    if n < ANNULUS_MIN_PIXELS {
        return None;
    }
    let nf = n as f64;
    let mean = sum / nf;
    let var = (s2 / nf - (s1 / nf).powi(2)).max(0.0);
    Some(RingSky {
        mean,
        sigma: var.sqrt(),
        n: u32::try_from(n).unwrap_or(u32::MAX),
    })
}

/// The ring width a plane reads when the caller gives none: the mean FWHM of `fits` (the ones the frame statistic
/// reads: neither saturated nor extended), each weighted by `res_min / residual` (residuals floored at 1e-6), `None`
/// without a fit. A fit of the one path carries no residual (NaN, floored), so every weight is 1 and this is the plain
/// mean; the released fit's residual weights are kept here until that path goes.
pub(crate) fn ring_fwhm_of<'a>(fits: impl IntoIterator<Item = &'a StarFit>) -> Option<f64> {
    let fits: Vec<&StarFit> = fits.into_iter().collect();
    if fits.is_empty() {
        return None;
    }
    let res_min = fits.iter().map(|f| f.residual.max(1e-6)).fold(f64::INFINITY, f64::min);
    let (mut sw, mut sf) = (0.0, 0.0);
    for f in fits {
        let w = res_min / f.residual.max(1e-6);
        sw += w;
        sf += w * f.fwhm();
    }
    Some(sf / sw)
}

/// Every kept fit's B_i, σ_i and n_i (Task 10b, F-10, ruling B2: once per accepted fit, after the duplicate drop), at
/// the ring width `F` returned: the caller's `given` (LN's pair-common arm, [`super::FitStarsOptions::ring_fwhm`];
/// one that is not a positive number is refused with a `warn!`), else the plane's frame FWHM over the kept fits
/// neither saturated nor extended ([`ring_fwhm_of`]). The
/// seeds' `3F` discs are built once ([`SeedMask`]). `statistic` (Plan A Task 13b): per fit-call seed, whether the seed is in
/// the frame-statistic population (a) - the plane's own `F` then reads those fits alone; `None` = every fit. A fit without a ring (fewer than 8 present pixels, or no `F`: no
/// fit in the statistic) keeps NaN, NaN, 0 and is counted in the returned `missing`. `pool` as the fit's.
#[allow(clippy::too_many_arguments)]
pub(super) fn ring_skies(
    data: &[f32],
    mask: Option<&[bool]>,
    footprint: Option<&[bool]>,
    w: usize,
    h: usize,
    seeds: &[Seed],
    kept: &mut [(usize, StarFit)],
    given: Option<f64>,
    statistic: Option<&[bool]>,
    split: Option<(&super::fit::NeighbourSplit<'_>, &[Seed])>,
    pool: Option<&std::sync::Arc<rayon::ThreadPool>>,
    sub: Option<&super::SubSteps>,
) -> (Option<f64> /* F */, usize /* missing */) {
    for (_, f) in kept.iter_mut() {
        f.sky_ring = f64::NAN;
        f.sky_ring_sigma = f64::NAN;
        f.sky_ring_n = 0;
    }
    if kept.is_empty() {
        return (None, 0);
    }
    let own = || {
        ring_fwhm_of(
            kept.iter()
                .filter(|(seed, _)| statistic.map_or(true, |s| s[*seed]))
                .map(|(_, f)| f)
                .filter(|f| f.flags.in_statistic()),
        )
    };
    let fwhm = match given {
        Some(f) if f.is_finite() && f > 0.0 => Some(f),
        Some(bad) => {
            tracing::warn!(
                fwhm_px = bad,
                count = kept.len(),
                "ring sky: the given ring width is not a positive number; the plane's own frame FWHM is used"
            );
            own()
        }
        None => own(),
    }
    .filter(|f| f.is_finite() && *f > 0.0);
    let Some(f_ring) = fwhm else {
        tracing::debug!(
            count = kept.len(),
            "ring sky: no frame FWHM on the plane; no star carries a ring sky"
        );
        return (None, kept.len());
    };
    let r_disc = GROWTH_RIM_SEED_MASK_PER_FWHM * f_ring;
    let body = || match split {
        // A list pass: the neighbours are the detected seeds less the own detections and the pass's list stars (`list`,
        // the fit call's own seeds), held in the two parts the blend test reads. The few kept stars each read a ring
        // window, so the discs that can touch one are painted into a mask of that window alone, not into a plane-wide
        // mask of every seed: a pixel is covered in the window exactly when it is in the plane-wide mask.
        Some((split, list)) => kept.par_iter_mut().for_each(|(_, f)| {
            let _leaf = super::substeps::leaf(sub, super::Step::RingSky);
            let Some(window) = ring_window(w, h, f.x, f.y, f_ring) else {
                return;
            };
            let reach = GROWTH_RIM_OUTER_PER_FWHM * f_ring + r_disc + 2.0;
            let near = split
                .tree
                .within(f.x, f.y, reach)
                .into_iter()
                .filter(|&(j, _)| !split.own[j])
                .map(|(j, _)| &split.detected[j])
                .chain(list.iter().filter(|s| (s.x - f.x).hypot(s.y - f.y) <= reach));
            let local = WindowMask::new(w, window, near, r_disc);
            if let Some(r) = ring_sky_by(data, mask, footprint, &|i| local.covers(i), w, h, f.x, f.y, f_ring) {
                f.sky_ring = r.mean;
                f.sky_ring_sigma = r.sigma;
                f.sky_ring_n = r.n;
            }
        }),
        None => {
            let seed_mask = SeedMask::new(w, h, seeds, r_disc);
            kept.par_iter_mut().for_each(|(_, f)| {
                let _leaf = super::substeps::leaf(sub, super::Step::RingSky);
                if let Some(r) = ring_sky(data, mask, footprint, &seed_mask, w, h, f.x, f.y, f_ring) {
                    f.sky_ring = r.mean;
                    f.sky_ring_sigma = r.sigma;
                    f.sky_ring_n = r.n;
                }
            })
        }
    };
    super::install_in_span(pool, body);
    let missing = kept.iter().filter(|(_, f)| f.sky_ring_n == 0).count();
    tracing::debug!(
        count = kept.len(),
        missing,
        fwhm_px = f_ring,
        "ring sky measured"
    );
    (Some(f_ring), missing)
}

/// A star's growth-curve flux at `5F` (F-5; its sky the star's stored B_i from Task 10b, ruling B2): `Σ (v − b)` over
/// the pixels whose centres lie within [`GROWTH_RADIUS_PER_FWHM`]` · fwhm` of `(x, y)`, summed in row-major order, `b`
/// the caller's B_i ([`ring_sky`]). `None` — the star does not qualify (`c`'s own rule, unchanged) — when `b` is
/// missing (not finite), the `12F` disc leaves the plane or the caller's `footprint` (some pixel centre within `12F`
/// with `footprint[i] == false`: LN's region outside its `allowed` mask holds zero fill and unseeded stars, F-5 round
/// 4), or a pixel within `5F` is absent (it would bias the sum low by its missing light). `inside` is scratch.
/// This is [`growth_curve_in`]'s unmasked form; the one non-test caller ([`aperture_correction`]) goes through
/// `growth_curve_in`, so the existing tests keep calling this name.
#[cfg(test)]
#[allow(clippy::too_many_arguments)]
pub(crate) fn growth_curve(
    data: &[f32],
    mask: Option<&[bool]>,
    footprint: Option<&[bool]>,
    w: usize,
    h: usize,
    x: f64,
    y: f64,
    fwhm: f64,
    b: f64,
    inside: &mut Vec<f64>,
) -> Option<f64> {
    growth_curve_in(data, mask, footprint, w, h, x, y, fwhm, b, None, inside)
}

/// The growth flux with a choice of form. `masked` (OSC zero point, spec §5.1 as amended by task 1b, 2026-11-16): the
/// plane is a Bayer mosaic read on one colour's sites, and `Some(model)` is the star's own fitted model (point-sampled
/// at the pixel centres, exactly as the fit evaluated it; `x`, `y` are its centre). A pixel within `5F` that `mask`
/// marks absent is counted in the disc (`N_all`) and skipped, a present pixel that is not finite still refuses the
/// star, and a disc whose present share `N_present / N_all` is outside [`MASKED_GROWTH_SHARE`] refuses the star. The
/// sum `S_d = Σ (v − B_i)` over the present sites is then scaled by the MODEL's own green share, not a constant: the
/// result is `S_d · S_ma / S_mg`, `S_mg` the model summed over the same present sites and `S_ma` over every pixel
/// centre within `5F` (no sky in either). A star's green sum depends on where its centre falls on the checkerboard
/// (±10 % per star at FWHM 1.25 px, ±3 % at 1.5, ±0.5 % at 1.8); the dependence is in `S_d` and `S_mg` alike and
/// cancels, what remains is the real wings' excess over the model, which `c` is for. A model sum that is not finite
/// or not positive, or whose green share `S_mg / S_ma` is outside [`MASKED_MODEL_SHARE`], refuses the star. Footprint,
/// `12F` disc and `B_i` rules are unchanged. `None` is today's growth, bit for bit (the `#[cfg(test)]` `growth_curve`
/// wraps it).
#[allow(clippy::too_many_arguments)]
pub(crate) fn growth_curve_in(
    data: &[f32],
    mask: Option<&[bool]>,
    footprint: Option<&[bool]>,
    w: usize,
    h: usize,
    x: f64,
    y: f64,
    fwhm: f64,
    b: f64,
    masked: Option<&StarFit>,
    inside: &mut Vec<f64>,
) -> Option<f64> {
    let (r_ap, r_out) = (
        GROWTH_RADIUS_PER_FWHM * fwhm,
        GROWTH_RIM_OUTER_PER_FWHM * fwhm,
    );
    if !b.is_finite()
        || !(r_out.is_finite() && r_out > 0.0)
        || x - r_out < 0.0
        || y - r_out < 0.0
        || x + r_out > (w as f64 - 1.0)
        || y + r_out > (h as f64 - 1.0)
    {
        return None;
    }
    let (r_ap2, r_out2) = (r_ap * r_ap, r_out * r_out);
    inside.clear();
    let mut n_all = 0usize;
    let point_model = masked.map(PointModel::new);
    let (mut s_mg, mut s_ma) = (0.0f64, 0.0f64);
    let (y0, y1) = ((y - r_out).ceil() as usize, (y + r_out).floor() as usize);
    let (x0, x1) = ((x - r_out).ceil() as usize, (x + r_out).floor() as usize);
    for py in y0..=y1 {
        let dy2 = (py as f64 - y).powi(2);
        for px in x0..=x1 {
            let d2 = (px as f64 - x).powi(2) + dy2;
            let i = py * w + px;
            if d2 <= r_out2 && footprint.is_some_and(|f| !f[i]) {
                return None;
            }
            if d2 <= r_ap2 {
                if let Some(model) = &point_model {
                    n_all += 1;
                    let m = model.at(px as f64, py as f64);
                    s_ma += m;
                    if !mask.map_or(true, |m| m[i]) {
                        continue;
                    }
                    s_mg += m;
                    if !data[i].is_finite() {
                        return None;
                    }
                } else if !(data[i].is_finite() && mask.map_or(true, |m| m[i])) {
                    return None;
                }
                inside.push(data[i] as f64);
            }
        }
    }
    let sum: f64 = inside.iter().map(|v| v - b).sum();
    if point_model.is_none() {
        return Some(sum);
    }
    let share = inside.len() as f64 / n_all as f64;
    if !MASKED_GROWTH_SHARE.contains(&share) {
        return None;
    }
    if !(s_mg.is_finite() && s_ma.is_finite() && s_mg > 0.0 && s_ma > 0.0)
        || !MASKED_MODEL_SHARE.contains(&(s_mg / s_ma))
    {
        return None;
    }
    Some(sum * (s_ma / s_mg))
}

/// The squared radius a distance is compared with: `r²` for a radius that is not negative, else −1, which no squared
/// distance (never negative) reaches, as no distance reaches a negative radius.
fn sq(r: f64) -> f64 {
    if r >= 0.0 {
        r * r
    } else {
        -1.0
    }
}

/// The share of pixel `(px, py)` inside the circle of radius `r` about `(x, y)`, `d2` the pixel centre's squared
/// distance: 1 within `r − 0.75` and 0 beyond `r + 0.75` (a pixel's half-diagonal is 0.71), else the share of a 4 × 4
/// sub-sample of the pixel (cell centres at ±0.125 and ±0.375) inside the circle. Squared distances throughout: no
/// square root runs on the aperture pass's hot path.
fn disc_share(px: f64, py: f64, d2: f64, x: f64, y: f64, r: f64) -> f64 {
    if d2 <= sq(r - 0.75) {
        return 1.0;
    }
    let far = r + 0.75;
    if far <= 0.0 || d2 >= far * far {
        return 0.0;
    }
    let r2 = r * r;
    let mut inside = 0u32;
    for i in 0..4 {
        for j in 0..4 {
            let sx = px - 0.375 + 0.25 * f64::from(i);
            let sy = py - 0.375 + 0.25 * f64::from(j);
            let (dx, dy) = (sx - x, sy - y);
            if dx * dx + dy * dy <= r2 {
                inside += 1;
            }
        }
    }
    f64::from(inside) / 16.0
}

/// The plain median of `v` (finite values; reorders it), by selection, not a full sort; NaN when empty.
fn median_by_selection(v: &mut [f64]) -> f64 {
    let n = v.len();
    if n == 0 {
        return f64::NAN;
    }
    let mid = n / 2;
    let (lower, upper, _) = v.select_nth_unstable_by(mid, f64::total_cmp);
    let hi = *upper;
    if n % 2 == 1 {
        hi
    } else {
        let lo = lower.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        0.5 * (lo + hi)
    }
}

/// How many values on each side of the median [`quantum`] reads.
const QUANTUM_HALF_WINDOW: usize = 50;

/// The quantum of quantised data: the smallest positive difference between the values nearest the median (the 101
/// values by rank), when every gap between the window's neighbouring values is a whole multiple of it (to 1e-3 of the
/// quantum); `None` for data that is not quantised. The data are a camera's integers: 1 on a 16-bit camera, 4 or 16 on a
/// 14- or 12-bit one scaled to 16 bits. Each gap is tested on its own, not each value from one origin, so a lattice
/// coded in `f32` (a float file scaled to 16 bits; a ulp or two per value) does not drift out of the tolerance a few
/// levels from the origin. The window is read instead of every value because the one pass over the annulus' values is
/// the cost that counts (9 000 annuli a frame); it holds adjacent levels whenever the sky noise exceeds a quantum. A
/// window with no positive gap (the median's level holds all 101) takes the quantum from the median level's own
/// neighbours: the smaller of the gap up to the next level above and the gap down to the next level below, one linear
/// pass over `v`, no copy and no sort; no neighbour at all (every value equal) is `None`. `v` is partitioned about its
/// median (rank `n / 2` in place), as [`median_by_selection`] leaves it.
#[cfg(test)]
fn quantum(v: &mut [f64]) -> Option<f64> {
    quantum_in(v, &mut Vec::new())
}

/// [`quantum`] with the window's buffer the caller's (cleared here), so a pass over thousands of annuli allocates it once.
fn quantum_in(v: &mut [f64], window: &mut Vec<f64>) -> Option<f64> {
    let n = v.len();
    let mid = n / 2;
    window.clear();
    window.reserve(2 * QUANTUM_HALF_WINDOW + 1);
    window.push(v[mid]);
    let (lower, rest) = v.split_at_mut(mid);
    let upper = &mut rest[1..];
    if lower.len() > QUANTUM_HALF_WINDOW {
        let k = lower.len() - QUANTUM_HALF_WINDOW;
        lower.select_nth_unstable_by(k, f64::total_cmp);
        window.extend_from_slice(&lower[k..]);
    } else {
        window.extend_from_slice(lower);
    }
    if upper.len() > QUANTUM_HALF_WINDOW {
        upper.select_nth_unstable_by(QUANTUM_HALF_WINDOW, f64::total_cmp);
        window.extend_from_slice(&upper[..QUANTUM_HALF_WINDOW]);
    } else {
        window.extend_from_slice(upper);
    }
    // A total order: equal values are bit-identical, so the unstable sort's result is the stable one's.
    window.sort_unstable_by(f64::total_cmp);
    let smallest_gap = window
        .windows(2)
        .map(|p| p[1] - p[0])
        .filter(|&d| d > 0.0)
        .fold(None, |best: Option<f64>, d| Some(best.map_or(d, |b| b.min(d))));
    let q = match smallest_gap {
        Some(q) => q,
        None => {
            let level = v[mid];
            let (mut above, mut below) = (f64::INFINITY, f64::INFINITY);
            for &x in v.iter() {
                if x > level {
                    above = above.min(x - level);
                } else if x < level {
                    below = below.min(level - x);
                }
            }
            let q = above.min(below);
            if !q.is_finite() {
                return None;
            }
            q
        }
    };
    let whole = |gap: f64| {
        let r = gap / q;
        (r - r.round()).abs() <= 1e-3
    };
    (q.is_finite() && q > 0.0 && window.windows(2).all(|p| whole(p[1] - p[0]))).then_some(q)
}

/// The median of `v` (reorders it), as a grouped median when the data are quantised: `m − q/2 + q·(n/2 − below)/equal`,
/// `m` the median's quantum level, `below` the values under it and `equal` those on it, which reads a fractional sky
/// level out of integer data (continuous in the underlying level); the plain median otherwise. `q` is
/// [`quantum`]'s, from the data.
#[cfg(test)]
fn grouped_median(v: &mut [f64]) -> f64 {
    grouped_median_in(v, &mut Vec::new())
}

/// [`grouped_median`] with [`quantum_in`]'s window buffer.
fn grouped_median_in(v: &mut [f64], window: &mut Vec<f64>) -> f64 {
    let m = median_by_selection(v);
    if v.is_empty() {
        return m;
    }
    let Some(q) = quantum_in(v, window) else {
        return m;
    };
    // The median's level on the lattice of the data (the values are multiples of `q` about any one of them).
    let origin = v[v.len() / 2];
    let level = origin + ((m - origin) / q).round() * q;
    let half = 0.5 * q;
    let below = v.iter().filter(|&&x| x < level - half).count() as f64;
    let equal = v.iter().filter(|&&x| (x - level).abs() < half).count() as f64;
    if equal == 0.0 {
        return m;
    }
    level - half + q * (v.len() as f64 / 2.0 - below) / equal
}

/// The buffers one [`aperture_sums_in`] call works in, kept across calls so a pass over thousands of positions allocates
/// them once per worker.
#[derive(Default)]
pub(crate) struct ApertureScratch {
    sky: [Vec<f64>; 4],
    inner: Vec<(f64, f64, usize, f64, bool, f64)>,
    dev: Vec<f64>,
    window: Vec<f64>,
}

/// Plain aperture sums about one position on the plane the fits read (the working copy, `mask` the pixels that carry the
/// plane's colour: a mosaic's green sites; `None` = mono), forced-list zero point (R-OSP-19, spec §5.2): no fit, no
/// aperture correction.
///
/// - A pixel's share of a disc is [`disc_share`]'s: 1 / 0 away from the edge, a 4 × 4 sub-sample on it.
/// - The sky is read from the annulus of `annulus_area` px starting at `annulus_start`, from its present pixels (finite,
///   and on a site of `mask`) per phase (`(y & 1)·2 + (x & 1)` on a mosaic, one phase on mono): each phase's
///   [`grouped_median`], the sky their mean, `sky_scatter` 1.4826 times the median of the pooled `|pixel − its phase's
///   median|`.
/// - Each sum is `Σ share·(v − its phase's sky)` over the present pixels of the disc, times `Σ share` over every pixel
///   of the disc over `Σ share` over the present ones: the disc's area over its green area, 1 on a whole mono disc. The
///   first is `radius`'s, then one per `extra_radii` entry.
/// - `peak` is the highest present pixel within `peak_radius`, as stored (sky not subtracted).
///
/// `on_frame` is false, every number NaN, when the annulus or a disc leaves the plane, when a site pixel within the
/// largest radius is not finite (the sum short of it would read low), or when no annulus pixel is present.
#[cfg(test)]
#[allow(clippy::too_many_arguments)]
pub(crate) fn aperture_sums(
    working: &[f32],
    mask: Option<&[bool]>,
    w: usize,
    h: usize,
    at: (f64, f64),
    radius: f64,
    extra_radii: &[f64],
    annulus_start: f64,
    annulus_area: f64,
    peak_radius: f64,
) -> ListAperture {
    aperture_sums_in(
        &mut ApertureScratch::default(),
        working,
        mask,
        w,
        h,
        at,
        radius,
        extra_radii,
        annulus_start,
        annulus_area,
        peak_radius,
    )
}

/// [`aperture_sums`] on the caller's buffers (every number the same, bit for bit).
#[allow(clippy::too_many_arguments)]
pub(crate) fn aperture_sums_in(
    scratch: &mut ApertureScratch,
    working: &[f32],
    mask: Option<&[bool]>,
    w: usize,
    h: usize,
    (x, y): (f64, f64),
    radius: f64,
    extra_radii: &[f64],
    annulus_start: f64,
    annulus_area: f64,
    peak_radius: f64,
) -> ListAperture {
    let unusable = || ListAperture {
        sum: f64::NAN,
        extra_sums: vec![f64::NAN; extra_radii.len()],
        sky: f64::NAN,
        sky_scatter: f64::NAN,
        peak: f64::NAN,
        on_frame: false,
    };
    let r_out = (annulus_start * annulus_start + annulus_area / std::f64::consts::PI).sqrt();
    let r_max = extra_radii.iter().copied().fold(radius, f64::max);
    let reach = r_out.max(r_max + 0.75).max(peak_radius);
    if !(x.is_finite() && y.is_finite() && reach.is_finite()) {
        return unusable();
    }
    let (x0, x1) = ((x - reach).floor(), (x + reach).ceil());
    let (y0, y1) = ((y - reach).floor(), (y + reach).ceil());
    if x0 < 0.0 || y0 < 0.0 || x1 > (w - 1) as f64 || y1 > (h - 1) as f64 {
        return unusable();
    }
    let mosaic = mask.is_some();
    let phase_of = |px: usize, py: usize| if mosaic { (py & 1) * 2 + (px & 1) } else { 0 };
    let ApertureScratch { sky, inner, dev, window } = scratch;
    // About a quarter of the annulus' pixels per phase on a mosaic (the green sites), all of it on one phase of a mono
    // plane; the vectors never grow by push.
    let per_phase = (annulus_area / if mosaic { 4.0 } else { 1.0 }) as usize + 32;
    for s in sky.iter_mut() {
        s.clear();
    }
    for s in sky.iter_mut().take(if mosaic { 4 } else { 1 }) {
        s.reserve(per_phase);
    }
    // (px, py, phase, value, on a site, squared distance) of every pixel a disc can touch.
    let reach_px = r_max + 1.5;
    inner.clear();
    inner.reserve((std::f64::consts::PI * reach_px * reach_px) as usize + 16);
    let (start2, out2, peak2) = (sq(annulus_start), sq(r_out), sq(peak_radius));
    let near2 = sq(r_max + 0.75);
    // A pixel with `d2` beyond every one of these three does nothing below; the row's span is cut to the pixels that can
    // reach it (a pixel's own `d2` is still computed and tested as before, the cut only skips the ones that fail all).
    let far2 = out2.max(peak2).max(near2);
    let mut peak = f64::NAN;
    for py in y0 as usize..=y1 as usize {
        let dy = py as f64 - y;
        let half = (far2 - dy * dy).max(0.0).sqrt() + 1.0;
        let (sx0, sx1) = ((x - half).floor().max(x0) as usize, (x + half).ceil().min(x1) as usize);
        for px in sx0..=sx1 {
            let dx = px as f64 - x;
            let d2 = dx * dx + dy * dy;
            let i = py * w + px;
            let v = f64::from(working[i]);
            let site = mask.map_or(true, |m| m[i]);
            if d2 >= start2 && d2 <= out2 && site && v.is_finite() {
                sky[phase_of(px, py)].push(v);
            }
            if d2 <= peak2 && site && v.is_finite() && !(v <= peak) {
                peak = v;
            }
            if d2 < near2 {
                if site && !v.is_finite() {
                    return unusable();
                }
                inner.push((px as f64, py as f64, phase_of(px, py), v, site, d2));
            }
        }
    }
    let mut med = [f64::NAN; 4];
    dev.clear();
    dev.reserve(sky.iter().map(Vec::len).sum());
    for (p, s) in sky.iter_mut().enumerate() {
        if s.is_empty() {
            continue;
        }
        med[p] = grouped_median_in(s, window);
        dev.extend(s.iter().map(|v| (v - med[p]).abs()));
    }
    if dev.is_empty() {
        return unusable();
    }
    let sky_scatter = 1.4826 * median_by_selection(dev);
    let mut used = [0.0f64; 4];
    let mut n_used = 0;
    for &m in med.iter().filter(|m| m.is_finite()) {
        used[n_used] = m;
        n_used += 1;
    }
    let sky_level = used[..n_used].iter().sum::<f64>() / n_used as f64;
    let sum_at = |r: f64| {
        let (mut sum, mut wg, mut wa) = (0.0, 0.0, 0.0);
        for &(px, py, phase, v, site, d2) in inner.iter() {
            let share = disc_share(px, py, d2, x, y, r);
            if share == 0.0 {
                continue;
            }
            wa += share;
            if site && med[phase].is_finite() {
                sum += share * (v - med[phase]);
                wg += share;
            }
        }
        if wg > 0.0 {
            sum * wa / wg
        } else {
            f64::NAN
        }
    };
    ListAperture {
        sum: sum_at(radius),
        extra_sums: {
            let mut sums = Vec::with_capacity(extra_radii.len());
            sums.extend(extra_radii.iter().map(|&r| sum_at(r)));
            sums
        },
        sky: sky_level,
        sky_scatter,
        peak,
        on_frame: true,
    }
}

/// A fit's model as the fit evaluated it: the Moffat `A (1 + Q)^−β` at a pixel's centre, no sky (the Analysis-mode
/// green-site fit is point-sampled, `fit_moffat_2d_fixed_beta_conditioned`). `fwhm_x` / `theta` are the major axis's;
/// `u` runs along `theta`, as the solver's.
struct PointModel {
    x: f64,
    y: f64,
    amplitude: f64,
    beta: f64,
    cos_t: f64,
    sin_t: f64,
    inv_ax2: f64,
    inv_ay2: f64,
}

impl PointModel {
    fn new(f: &StarFit) -> PointModel {
        let per_alpha = 2.0 * (2f64.powf(1.0 / f.beta) - 1.0).sqrt();
        let (ax, ay) = (f.fwhm_x / per_alpha, f.fwhm_y / per_alpha);
        PointModel {
            x: f.x,
            y: f.y,
            amplitude: f.amplitude,
            beta: f.beta,
            cos_t: f.theta.cos(),
            sin_t: f.theta.sin(),
            inv_ax2: 1.0 / (ax * ax),
            inv_ay2: 1.0 / (ay * ay),
        }
    }

    fn at(&self, px: f64, py: f64) -> f64 {
        let (dx, dy) = (px - self.x, py - self.y);
        let u = dx * self.cos_t + dy * self.sin_t;
        let v = -dx * self.sin_t + dy * self.cos_t;
        let q = u * u * self.inv_ax2 + v * v * self.inv_ay2;
        self.amplitude * (1.0 + q).powf(-self.beta)
    }
}

/// The accepted green share of a star's own model within `5F` (`S_mg / S_ma`, a checkerboard's is 0.5 up to the star's
/// phase): a share outside this range is a model the phase-matched growth does not trust.
pub(crate) const MASKED_MODEL_SHARE: std::ops::RangeInclusive<f64> = 0.35..=0.65;

/// The present share of a masked growth disc that is accepted (the green sites of a Bayer mosaic are half of any
/// disc; a share outside this range is a mask the growth does not know how to scale).
pub(crate) const MASKED_GROWTH_SHARE: std::ops::RangeInclusive<f64> = 0.45..=0.55;

/// The clip screen's range on a path without a saturation verdict (F-5, owner ruling R6 / C6): F-3's
/// `range = min(plane max, norm) − bg` ([`SaturationPlane::new`]) from the fitted plane itself, in the plane's own
/// units — `plane max` over its present (finite, unmasked) pixels, `norm` the caller's `full_scale` in the same units
/// (F-5 round 4: LN's native planes 1.0; `None` = uncapped, `range = plane max − bg`) and `bg` the module's sky
/// median of the plane: the stratified sample ([`stats::stratified_sample`]) clipped to the open interval
/// `(0, plane max)` — `SkyLevel`'s clipped median (PA-21) without its one-count margins, which need the plane's units
/// (the refit paths hand native `[0, 1]` planes (LN) and ADU-scaled ones (the probe) alike). No in-range sample: `bg`
/// is 0, one `warn!`.
pub(crate) fn unverdicted_clip_range(
    data: &[f32],
    mask: Option<&[bool]>,
    w: usize,
    h: usize,
    full_scale: Option<f64>,
) -> f64 {
    let plane_max = data
        .iter()
        .enumerate()
        .filter(|&(i, v)| v.is_finite() && mask.map_or(true, |m| m[i]))
        .fold(f64::NEG_INFINITY, |m, (_, &v)| m.max(v as f64));
    let sample = stats::stratified_sample(data, w, h);
    let clipped = stats::clip_sample(&sample, 0.0, plane_max as f32);
    let bg = if clipped.is_empty() {
        tracing::warn!(
            samples = sample.len(),
            "aperture correction: no sky sample below the plane max; the clip screen's sky median is 0"
        );
        0.0
    } else {
        stats::median_of(&clipped) as f64
    };
    SaturationPlane::new(
        bg,
        0.0,
        plane_max,
        full_scale.unwrap_or(f64::INFINITY),
        false,
    )
    .range
}

/// The plane's aperture correction (F-5, ruling R-OSP-7; rim and screen by owner ruling R6, 2026-10-11; the rim read
/// once per star from Task 10b, ruling B2): `c = median(growth / model)` over the [`CORRECTION_STARS`] brightest
/// qualifying fits by [`model_flux_in_fwtm`] (ties by seed index), the growth the [`growth_curve_in`] flux at `5F` against
/// the fit's stored B_i ([`StarFit::sky_ring`], [`ring_skies`]), `F` = `ring_fwhm`, the ring width the B_i were read at
/// (the plane's frame FWHM over the fits neither saturated nor extended, or the caller's
/// [`super::FitStarsOptions::ring_fwhm`]). A qualifying fit is accepted (`fits` = the kept fits after the duplicate
/// drop, with their seed indices), not flagged saturated (own or cross-plane) nor extended (Task 10b, P3; unless taken
/// back, below), has a finite positive model flux, passes the clip screen (its fitted amplitude not above the range, F-3's amplitude
/// clause: `saturation`'s [`SaturationPlane::range`] on the measure path, else [`unverdicted_clip_range`] under the
/// caller's `full_scale`), has no other seed of `seeds` within [`CORRECTION_ISOLATION_PER_FIELD_FWHM`]` · field_fwhm`
/// of its fitted centre, and a [`growth_curve_in`] (its B_i present, its `12F` disc inside the plane and the caller's
/// `footprint`, no absent pixel within `5F`). Returns `(c, n, se, screens)`: `c` is `None` with no fit at all (`debug!`)
/// or with fewer than [`CORRECTION_MIN_RATIOS`] ratios (one `warn!`: the model flux is used uncorrected, `c = 1`); both
/// per-plane events count the clip-screened candidates (`skipped`) beside the two Plan B B4 screens (`point_source`,
/// `below_snr`). `own[k]` (Task 12, the budget fits a subset of `seeds`) is
/// the index into `seeds` of fit seed `k`, the one the isolation test skips; `None` = the identity.
///
/// `population` (Plan A Task 13b, R13b-6): only fits of population (a) are candidates (its screens, the ring's `F` = (a)'s
/// FWHM) and `c` is the median of the 64 brightest of them by model flux (ties by seed index); there is no per-stratum
/// cap (the faint strata's ratios are a fit-bias, not noise). The third return value is the median's standard error, `1.2533 * 1.4826 * MAD / sqrt(n)`, printed in the debug line and
/// reported on the frame line (`None` when `c` was not measured).
///
/// Plan B B4 (PB-12', PB-13'), two more screens on the candidates, after the clip screen and before the sort. (1) The
/// point-source screen, only where `siblings` is `Some` (an image of more than one plane: every OTHER plane's seeds, the
/// caller gathered them after the cross-plane flags): a candidate with no sibling seed within
/// `max(`[`POINT_SOURCE_MATCH_PX`]`, `[`POINT_SOURCE_MATCH_PER_FIELD_FWHM`]` * field_fwhm)` of its fitted centre is a defect of one plane, not a star, and leaves the list (`point_source`). One plane, LN's
/// refits: `None`, no screen. (2) The SNR floor: a candidate whose [`StarFit::snr`] is under [`CORRECTION_MIN_SNR`], or
/// NaN, leaves the list (`below_snr`); the caller computes every fit's SNR before this call (it reads the ring sky, never
/// `c`). `c` is then the median of the 64 brightest of the rest.
///
/// Plan D D2 (PD-9), `c`'s colour sample: on the same 3-plane image the point-like sibling seeds are `siblings` less the
/// seeds their own plane flags extended. A candidate this plane flags extended (the knot test took a star that a colour
/// image's other planes see as a point) re-enters the list when one of those seeds lies within the point-source screen's
/// radius of its fitted centre; the clip screen, the point-source screen, the isolation test and the SNR floor then treat it
/// as any candidate, and `rescued` counts the re-entries. Only `c`'s list changes: the fit keeps its `EXTENDED` flag, so the
/// frame statistic, the ring width `F` and the beta sample leave it out. Plan D D2c (PD-30): the caller has run that test
/// once for the plane on every extended fit and marked the ones it takes [`super::StarFlags::SIBLING_POINT`]; with
/// `rescue_extended` this function reads the mark instead of asking again. `rescue_extended` false (one or two planes, LN's
/// refits) takes nothing back. Where `population` is `Some` (probes) the population's (a) leaves extended seeds out by eligibility, so
/// nothing is taken back there; the stacking Measure runs without a population ([`super::Mode::All`] and
/// [`super::Mode::Brightest`]).
///
/// `masked` (OSC zero point, spec §5.1): every growth is [`growth_curve_in`]'s masked form (a Bayer mosaic read on its
/// green sites); every candidate screen above is unchanged, and the caller reports the result, never applies it.
#[allow(clippy::too_many_arguments)]
pub(crate) fn aperture_correction(
    data: &[f32],
    mask: Option<&[bool]>,
    w: usize,
    h: usize,
    fits: &[(usize, StarFit)],
    seeds: &[Seed],
    own: Option<&[usize]>,
    field_fwhm: f64,
    ring_fwhm: Option<f64>,
    saturation: Option<&SaturationPlane>,
    full_scale: Option<f64>,
    footprint: Option<&[bool]>,
    population: Option<super::population::PopulationView<'_>>,
    siblings: Option<&[Seed]>,
    rescue_extended: bool,
    masked: bool,
) -> (Option<f64>, usize, Option<f64>, ApertureScreens) {
    if fits.is_empty() {
        tracing::debug!(
            count = seeds.len(),
            "aperture correction: no fits on the plane; none measured"
        );
        return (None, 0, None, ApertureScreens::default());
    }
    let clip_range = saturation.map_or_else(
        || unverdicted_clip_range(data, mask, w, h, full_scale),
        |s| s.range,
    );
    let r_iso = CORRECTION_ISOLATION_PER_FIELD_FWHM * field_fwhm;
    let mut ratios: Vec<f64> = Vec::new();
    let mut taken: Vec<ApertureRatio> = Vec::new();
    let mut screened = 0usize;
    let mut screens = ApertureScreens::default();
    if let Some(f_ring) = ring_fwhm.filter(|f| f.is_finite() && *f > 0.0) {
        if r_iso.is_finite() && r_iso > 0.0 {
            // Every seed by its `r_iso` cell: a seed within `r_iso` of a centre lies in the 3×3 cells about it.
            let cell = |x: f64, y: f64| ((x / r_iso).floor() as i64, (y / r_iso).floor() as i64);
            let mut grid: HashMap<(i64, i64), Vec<usize>> = HashMap::new();
            for (j, s) in seeds.iter().enumerate() {
                grid.entry(cell(s.x, s.y)).or_default().push(j);
            }
            // `own[k]` = the index into `seeds` of fit k's seed (the budget fits a subset, Task 12); `None` = the identity.
            let isolated = |fit_seed: usize, f: &StarFit| -> bool {
                let own = own.map_or(fit_seed, |o| o[fit_seed]);
                let (cx, cy) = cell(f.x, f.y);
                !(cx - 1..=cx + 1).any(|gx| {
                    (cy - 1..=cy + 1).any(|gy| {
                        grid.get(&(gx, gy)).is_some_and(|at| {
                            at.iter().any(|&j| {
                                j != own && (seeds[j].x - f.x).hypot(seeds[j].y - f.y) <= r_iso
                            })
                        })
                    })
                })
            };
            let match_px = point_source_match_px(field_fwhm);
            // Not saturated (F-3), and not extended (F-10, P3) unless taken back (PD-9): an extended fit with a
            // point-like seed of another plane at its position is a star the knot flag took, not a knot, so it
            // re-enters this list alone; `StarFlags::in_statistic()`, the frame statistic and the beta sample still
            // leave it out.
            let mut candidates: Vec<(usize, &StarFit, f64)> = fits
                .iter()
                .filter(|(i, f)| {
                    !f.flags.saturated()
                        && (!f.flags.extended() || (rescue_extended && f.flags.sibling_point()))
                        && population.map_or(true, |p| p.statistic[*i])
                })
                .map(|(i, f)| (*i, f, model_flux_in_fwtm(f)))
                .filter(|&(_, _, m)| m.is_finite() && m > 0.0)
                .collect();
            // Counted at entry: only a taken-back fit is extended in the list.
            screens.rescued = candidates
                .iter()
                .filter(|&&(_, f, _)| f.flags.extended())
                .count();
            // The clip screen (R6 / C6): a candidate whose fitted amplitude tops the plane's range is clipped.
            candidates.retain(|&(_, f, _)| {
                let clipped = f.amplitude > clip_range;
                screened += usize::from(clipped);
                !clipped
            });
            // PB-12': a candidate with no seed of another plane at its position is one plane's defect, not a star.
            if let Some(siblings) = siblings {
                let counterparts = NearIndex::new(siblings.iter().map(|s| (s.x, s.y)), match_px);
                candidates.retain(|&(_, f, _)| {
                    let has_counterpart = counterparts.any_within(f.x, f.y);
                    screens.point_source += usize::from(!has_counterpart);
                    has_counterpart
                });
            }
            // PB-13': the faint end's ratios are a growth / fit bias, not the captured fraction (NaN fails).
            candidates.retain(|&(_, f, _)| {
                let bright = f.snr >= CORRECTION_MIN_SNR;
                screens.below_snr += usize::from(!bright);
                bright
            });
            candidates.sort_by(|a, b| b.2.total_cmp(&a.2).then(a.0.cmp(&b.0)));
            let mut inside = Vec::new();
            for (seed, f, model) in candidates {
                if ratios.len() == CORRECTION_STARS {
                    break;
                }
                if !isolated(seed, f) {
                    continue;
                }
                if let Some(growth) = growth_curve_in(
                    data,
                    mask,
                    footprint,
                    w,
                    h,
                    f.x,
                    f.y,
                    f_ring,
                    f.sky_ring,
                    masked.then_some(f),
                    &mut inside,
                ) {
                    ratios.push(growth / model);
                    taken.push(ApertureRatio {
                        model,
                        ratio: growth / model,
                    });
                }
            }
        }
    }
    let n = ratios.len();
    screens.ratios = taken;
    if n < CORRECTION_MIN_RATIOS {
        if masked {
            tracing::warn!(
                count = n,
                skipped = screened,
                point_source = screens.point_source,
                below_snr = screens.below_snr,
                rescued = screens.rescued,
                fwhm_px = ring_fwhm,
                "aperture correction on green sites: fewer than 5 isolated unsaturated stars; none reported, none applied"
            );
        } else {
            tracing::warn!(
                count = n,
                skipped = screened,
                point_source = screens.point_source,
                below_snr = screens.below_snr,
                rescued = screens.rescued,
                fwhm_px = ring_fwhm,
                "aperture correction: fewer than 5 isolated unsaturated stars; the star flux is the model's, uncorrected"
            );
        }
        return (None, n, None, screens);
    }
    let c = super::robust::median_f64(&mut ratios);
    // The median's standard error from the ratios' own spread (population (a) reports it; the rule is the same for any
    // set of ratios).
    let mut dev: Vec<f64> = ratios.iter().map(|r| (r - c).abs()).collect();
    let mad = super::robust::median_f64(&mut dev);
    let se = 1.2533 * 1.4826 * mad / (n as f64).sqrt();
    if masked {
        tracing::debug!(
            count = n,
            skipped = screened,
            point_source = screens.point_source,
            below_snr = screens.below_snr,
            rescued = screens.rescued,
            reported_aperture_correction = c,
            reported_aperture_se = se,
            fwhm_px = ring_fwhm,
            "aperture correction on green sites reported, not applied"
        );
    } else {
        tracing::debug!(
            count = n,
            skipped = screened,
            point_source = screens.point_source,
            below_snr = screens.below_snr,
            rescued = screens.rescued,
            aperture_correction = c,
            aperture_se = se,
            fwhm_px = ring_fwhm,
            "aperture correction measured"
        );
    }
    (Some(c), n, Some(se), screens)
}

/// The aperture SNR's radius per star FWHM (PA-11's aperture, unchanged): `r_ap = max(1.5 * fwhm, 3)` px about the
/// fitted centre, the pixels whose centres lie within it.
pub const SNR_APERTURE_PER_FWHM: f64 = 1.5;
/// … and its floor, px.
pub const SNR_APERTURE_MIN_PX: f64 = 3.0;

const _: () = assert!(
    super::seeds::NOISE_CORR_SIDE == 5,
    "ApertureNoise::rho is the noise read's 5 x 5"
);

/// What the aperture SNR needs to know about the plane's pixel noise beyond the star's own ring (Task 11, ruling
/// R11-1).
///
/// `rho` is the plane's noise correlation `rho(L) = C(L) / C(0)` (`rho[dy + 2][dx + 2]`), read ONCE per plane by the
/// matched filter's own noise read (Task 10b A1c; this module never reads or fits it): the variance of a sum over the
/// aperture's pixels is `sigma^2 * sum_{i,j} rho(i - j)` and not `N * sigma^2` once neighbouring pixels share noise
/// (a debayered, resampled or integrated plane). `None` = the pixels are white (a sensor plane the caller stated
/// white: `kappa` is 1, derived, nothing read) or the read failed (then `kappa` is 1 too and the frame line says so,
/// [`super::SnrNoise`]).
///
/// `shot_spread` is `s`: a flux-preserving interpolation (the debayer) spreads each CFA site's shot noise over
/// `1 / share` pixels, so an aperture's shot variance is `s` times the white `S / g` (R 4, G 2, B 4 on an RGGB
/// plane's `share` 0.25 / 0.5 / 0.25; 1 on every plane whose pixels are sites). Both are facts of the plane's
/// provenance, which the caller states.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ApertureNoise {
    pub rho: Option<[[f64; 5]; 5]>,
    pub shot_spread: f64,
}

impl ApertureNoise {
    /// White pixels, one site per pixel: `kappa = 1`, `s = 1`.
    pub const WHITE: ApertureNoise = ApertureNoise {
        rho: None,
        shot_spread: 1.0,
    };
}

impl Default for ApertureNoise {
    fn default() -> Self {
        ApertureNoise::WHITE
    }
}

/// The terms of one star's SNR variance (Task 11, ruling R11-1):
/// `sigma_S^2 = shot_spread * S / g + kappa * n_ap * sigma_sky^2 * (1 + n_ap / n_sky)`, the first term only with a gain
/// (`shot_term`). `s` is the aperture sum `S = sum (v - B_i)`, `n_ap` its present pixels, `(sigma_sky, n_sky)` the
/// star's own stored `(sky_ring_sigma, sky_ring_n)`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SnrTerms {
    pub s: f64,
    pub n_ap: usize,
    pub sigma_sky: f64,
    pub n_sky: u32,
    pub kappa: f64,
    pub shot_spread: f64,
    pub shot_term: bool,
}

/// `kappa(A) = sum_{i,j in A} rho(i - j) / N_ap` over the aperture's present pixels `pix` (integer pixel coordinates):
/// the variance of the aperture sum of correlated noise in units of its white value `N_ap * sigma^2`. 1 for white
/// pixels (`rho` = 1 at lag 0 and 0 elsewhere); only pairs within the read's reach (2 px) contribute, and a pixel
/// absent from the aperture (masked, non-finite, off the plane) contributes none.
fn aperture_kappa(pix: &[(i64, i64)], rho: &[[f64; 5]; 5]) -> f64 {
    if pix.is_empty() {
        return 1.0;
    }
    let (x0, x1) = pix
        .iter()
        .fold((i64::MAX, i64::MIN), |(a, b), p| (a.min(p.0), b.max(p.0)));
    let (y0, y1) = pix
        .iter()
        .fold((i64::MAX, i64::MIN), |(a, b), p| (a.min(p.1), b.max(p.1)));
    let gw = (x1 - x0 + 1) as usize;
    let mut grid = vec![false; gw * (y1 - y0 + 1) as usize];
    for &(px, py) in pix {
        grid[(py - y0) as usize * gw + (px - x0) as usize] = true;
    }
    let mut sum = 0.0f64;
    for &(px, py) in pix {
        for dy in -2i64..=2 {
            let qy = py + dy;
            if qy < y0 || qy > y1 {
                continue;
            }
            for dx in -2i64..=2 {
                let qx = px + dx;
                if qx >= x0 && qx <= x1 && grid[(qy - y0) as usize * gw + (qx - x0) as usize] {
                    sum += rho[(dy + 2) as usize][(dx + 2) as usize];
                }
            }
        }
    }
    sum / pix.len() as f64
}

/// A star's aperture SNR (F-6, Task 11, rulings R11-1 and R11-5): `S / sigma_S` over the pixels whose centres lie
/// within `max(1.5 * fwhm, 3)` px of the fitted centre that are present (finite and unmasked), `S = sum (v - B_i)`.
///
/// The sky and its noise are the star's own stored ring (`sky_ring`, `sky_ring_sigma`, `sky_ring_n`; Task 10b): this
/// function estimates neither. `sigma_S^2 = shot_spread * max(S, 0) / g + kappa(A) * N_ap * sigma_i^2 * (1 + N_ap /
/// n_i)`: the star's shot noise (`g` in e- per ADU of the plane's working units; without `gain`, or one that is not a
/// positive number, the term is omitted and [`SnrTerms::shot_term`] says so) and the sky's, the second factor being the
/// uncertainty of B_i itself. `kappa(A)` carries the correlation of the noise inside the aperture
/// ([`ApertureNoise::rho`]; 1 on a white plane); `shot_spread` the interpolation's spreading of the shot noise.
///
/// Recorded limits. (R11-2) the noise read under-reads the correlation on a debayered plane's R and B by 12 to 21 %.
/// (R11-3) on structured sky (nebula) the real flux error is 3.6 to 6 times this noise value: the annulus method's own
/// limit, the structure term was measured out of F-6. (R11-6) a gain from a header that is wrong moves the median
/// star's SNR 4 to 10 %, bright stars up to 64 %.
///
/// NaN (counted by the caller as `snr_missing`) where the star has no ring (`sky_ring` or its sigma not finite, no
/// ring pixel), no present aperture pixel, or a variance that is not positive. A saturated or extended star reads
/// like any other (R11-5): its `S` is the clipped pixels' sum.
pub fn star_snr(
    data: &[f32],
    w: usize,
    h: usize,
    f: &StarFit,
    gain: Option<f64>,
    mask: Option<&[bool]>,
    noise: &ApertureNoise,
) -> (f64, SnrTerms) {
    let gain = gain.filter(|g| g.is_finite() && *g > 0.0);
    let mut terms = SnrTerms {
        s: f64::NAN,
        n_ap: 0,
        sigma_sky: f.sky_ring_sigma,
        n_sky: f.sky_ring_n,
        kappa: 1.0,
        shot_spread: noise.shot_spread,
        shot_term: gain.is_some(),
    };
    let r = (SNR_APERTURE_PER_FWHM * f.fwhm()).max(SNR_APERTURE_MIN_PX);
    if !(f.sky_ring.is_finite()
        && f.sky_ring_sigma.is_finite()
        && f.sky_ring_n > 0
        && f.x.is_finite()
        && f.y.is_finite()
        && r.is_finite()
        && w > 0
        && h > 0)
    {
        return (f64::NAN, terms);
    }
    let r2 = r * r;
    let (y0, y1) = (
        (f.y - r).ceil().max(0.0),
        (f.y + r).floor().min((h - 1) as f64),
    );
    let (x0, x1) = (
        (f.x - r).ceil().max(0.0),
        (f.x + r).floor().min((w - 1) as f64),
    );
    let mut pix: Vec<(i64, i64)> = Vec::new();
    let mut s = 0.0f64;
    if y1 >= y0 && x1 >= x0 {
        for py in y0 as usize..=y1 as usize {
            let dy2 = (py as f64 - f.y).powi(2);
            for px in x0 as usize..=x1 as usize {
                if (px as f64 - f.x).powi(2) + dy2 > r2 {
                    continue;
                }
                let i = py * w + px;
                if data[i].is_finite() && mask.map_or(true, |m| m[i]) {
                    s += data[i] as f64 - f.sky_ring;
                    pix.push((px as i64, py as i64));
                }
            }
        }
    }
    terms.s = s;
    terms.n_ap = pix.len();
    if pix.is_empty() {
        return (f64::NAN, terms);
    }
    if let Some(rho) = &noise.rho {
        terms.kappa = aperture_kappa(&pix, rho);
    }
    let n = pix.len() as f64;
    let sky =
        terms.kappa * n * f.sky_ring_sigma * f.sky_ring_sigma * (1.0 + n / f64::from(f.sky_ring_n));
    let shot = gain.map_or(0.0, |g| noise.shot_spread * s.max(0.0) / g);
    let var = shot + sky;
    if var > 0.0 && var.is_finite() {
        (s / var.sqrt(), terms)
    } else {
        (f64::NAN, terms)
    }
}

/// A star's half-flux radius (F-6, Task 11, ruling R11-5): the distance about the fitted centre inside which the
/// background-subtracted cumulative sum reaches half of the star's `signal` (F-5's corrected flux). The present pixels
/// whose centres lie within `5 * ring_fwhm` ([`GROWTH_RADIUS_PER_FWHM`], the growth curve's aperture) are taken in order
/// of distance (ties in row-major order), summed as `v - B_i` (the star's stored ring sky), and the radius is
/// interpolated linearly between the two bracketing pixels' distances by the share of the last pixel's value it takes.
///
/// NaN where it is not defined: no ring sky, a `signal` that is not a positive number, no ring width, or the `5F`
/// circle holding less than half of the signal. By construction the value is at most `5 * ring_fwhm`. A saturated
/// star's pixels are clipped while its `signal` is the unclipped model's, so its HFR reads wide; an extended one's
/// reads what its pixels hold (R11-5: reported on every accepted fit, the frame median leaves both out).
///
/// This is [`hfr_scan`]'s `hfr`; the scan also returns the 3 F aperture sum the same pixel walk gives.
pub fn hfr(
    data: &[f32],
    w: usize,
    h: usize,
    f: &StarFit,
    ring_fwhm: f64,
    mask: Option<&[bool]>,
) -> f64 {
    hfr_scan(data, w, h, f, ring_fwhm, mask).hfr
}

/// The aperture sum's radius per ring FWHM (Plan D D2c, PD-30): `3 F`, the frame's ring width, one radius for every fit of
/// the frame (the fit's own width is not in it).
pub const AP_SUM_RADIUS_PER_FWHM: f64 = 3.0;

/// What [`hfr_scan`] reads off one star's pixels.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HfrScan {
    /// The half-flux radius, px ([`hfr`]).
    pub hfr: f64,
    /// The aperture sum (Plan D D2c, PD-30): `sum (v - B_i)` over the present pixels whose centres lie within `3 * ring_fwhm`
    /// ([`AP_SUM_RADIUS_PER_FWHM`]) of the fitted centre, `B_i` the star's stored ring sky, in the pixels' units, summed in
    /// row-major order. It is the sum of the very pixels the HFR walk already collects (the walk reaches `5 * ring_fwhm`),
    /// added in the one pass over them the HFR's ordering makes: the image is read once, and neither `signal` nor `c` is in
    /// it. NaN where the 3 F disc is not whole: a pixel centre of it
    /// outside the plane, or a non-finite or masked pixel in it (review M3 of D2b: a partial sum is not a flux), no ring
    /// sky, no ring width, or no pixel.
    pub ap_sum: f64,
}

impl HfrScan {
    const NAN: HfrScan = HfrScan {
        hfr: f64::NAN,
        ap_sum: f64::NAN,
    };
}

/// Whether every lattice point (pixel centre) within `r` of `(x, y)` is a pixel of a `w` x `h` plane. The nearest point
/// outside on each side is in the first column or row past that side, on the row or column nearest the centre, so four
/// distances decide it; no pixel is read.
fn disc_inside_plane(x: f64, y: f64, r: f64, w: usize, h: usize) -> bool {
    if !(x >= 0.0 && y >= 0.0 && x <= (w - 1) as f64 && y <= (h - 1) as f64) {
        return false;
    }
    let (r2, fx, fy) = (r * r, x - x.round(), y - y.round());
    (x + 1.0).powi(2) + fy * fy > r2
        && (w as f64 - x).powi(2) + fy * fy > r2
        && (y + 1.0).powi(2) + fx * fx > r2
        && (h as f64 - y).powi(2) + fx * fx > r2
}

/// [`hfr`] and the 3 F aperture sum ([`HfrScan::ap_sum`]) from one walk over the star's pixels (Plan D D2c, PD-30). The HFR is
/// bit-equal to the full stable sort's (`hfr_is_bit_equal_to_the_full_sort`).
pub fn hfr_scan(
    data: &[f32],
    w: usize,
    h: usize,
    f: &StarFit,
    ring_fwhm: f64,
    mask: Option<&[bool]>,
) -> HfrScan {
    let r = GROWTH_RADIUS_PER_FWHM * ring_fwhm;
    let target = 0.5 * f.signal;
    if !(f.sky_ring.is_finite()
        && f.x.is_finite()
        && f.y.is_finite()
        && r.is_finite()
        && r > 0.0
        && w > 0
        && h > 0)
    {
        return HfrScan::NAN;
    }
    let r2 = r * r;
    let r_sum = AP_SUM_RADIUS_PER_FWHM * ring_fwhm;
    let r_sum2 = r_sum * r_sum;
    let (y0, y1) = (
        (f.y - r).ceil().max(0.0),
        (f.y + r).floor().min((h - 1) as f64),
    );
    let (x0, x1) = (
        (f.x - r).ceil().max(0.0),
        (f.x + r).floor().min((w - 1) as f64),
    );
    if y1 < y0 || x1 < x0 {
        return HfrScan::NAN;
    }
    // The pixels in order of distance, ties in row-major order — the order of a stable sort by `d²`. The scan stops at
    // the pixel where the cumulative sum reaches half the signal (typically a small share of the circle), so the order
    // is produced lazily: the keys `(d², push index)` are a strict total order, and each round selects the next chunk of
    // smallest keys out of the rest and sorts only that chunk. The same pixels are summed in the same order.
    HFR_SCRATCH.with(|cell| {
        let mut px = cell.borrow_mut();
        px.clear();
        // One absent (non-finite or masked) pixel within `r_sum` makes the 3 F disc not whole (PD-30); the walk notes it where
        // it meets one (the rare branch), the sum itself is taken below.
        let mut whole = true;
        for py in y0 as usize..=y1 as usize {
            let dy2 = (py as f64 - f.y).powi(2);
            for pxl in x0 as usize..=x1 as usize {
                let d2 = (pxl as f64 - f.x).powi(2) + dy2;
                if d2 > r2 {
                    continue;
                }
                let i = py * w + pxl;
                if data[i].is_finite() && mask.map_or(true, |m| m[i]) {
                    let seq = px.len() as u32;
                    px.push((d2, seq, data[i] as f64 - f.sky_ring));
                } else if d2 <= r_sum2 {
                    whole = false;
                }
            }
        }
        let len = px.len();
        let by_distance =
            |a: &(f64, u32, f64), b: &(f64, u32, f64)| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1));
        let want_hfr = target.is_finite() && target > 0.0;
        // The 3 F sum (PD-30) rides the one pass over the collected pixels the order below needs anyway: the pixels are visited
        // in the walk's row-major order, the present ones within `r_sum` added as `v - B_i`. That pass also moves the near
        // pixels (`d2 <= HFR_NEAR_D2`) to the front: the first round of the ordering takes the smallest `HFR_FIRST_CHUNK` keys, and
        // when at least that many pixels are near, every one of them is near (a far pixel's `d2` is larger than any near
        // one's), so the round selects among the near ones alone. The same keys come out in the same order; only the selection
        // is over fewer pixels.
        let (mut ap, mut n_ap, mut near) = (0.0f64, 0usize, len);
        if want_hfr && len > HFR_FIRST_CHUNK {
            let mut m = 0usize;
            for k in 0..len {
                let (d2, _, v) = px[k];
                let inside = d2 <= r_sum2;
                ap += v * f64::from(inside);
                n_ap += usize::from(inside);
                if d2 <= HFR_NEAR_D2 {
                    px.swap(m, k);
                    m += 1;
                }
            }
            if m >= HFR_FIRST_CHUNK {
                near = m;
            }
        } else {
            for &(d2, _, v) in px.iter() {
                let inside = d2 <= r_sum2;
                ap += v * f64::from(inside);
                n_ap += usize::from(inside);
            }
        }
        let ap_sum = if whole && n_ap > 0 && disc_inside_plane(f.x, f.y, r_sum, w, h) {
            ap
        } else {
            f64::NAN
        };
        if !want_hfr {
            return HfrScan {
                hfr: f64::NAN,
                ap_sum,
            };
        }
        let (mut cum, mut prev_d2) = (0.0f64, f64::NAN);
        let (mut start, mut chunk) = (0usize, HFR_FIRST_CHUNK);
        while start < len {
            let end = len.min(start + chunk);
            if end < len {
                let hi = if start == 0 && near >= end { near } else { len };
                px[start..hi].select_nth_unstable_by(end - start - 1, by_distance);
            }
            px[start..end].sort_unstable_by(by_distance);
            for k in start..end {
                let (d2, _, v) = px[k];
                let before = cum;
                cum += v;
                if cum >= target {
                    let hfr = if k == 0 {
                        d2.sqrt()
                    } else {
                        let frac = if v != 0.0 { (target - before) / v } else { 0.0 };
                        let d_prev = prev_d2.sqrt();
                        d_prev + frac * (d2.sqrt() - d_prev)
                    };
                    return HfrScan { hfr, ap_sum };
                }
                prev_d2 = d2;
            }
            start = end;
            chunk *= 2;
        }
        HfrScan {
            hfr: f64::NAN,
            ap_sum,
        }
    })
}

/// [`hfr_scan`]'s first ordering round takes this many smallest keys (the following rounds double it).
const HFR_FIRST_CHUNK: usize = 48;
/// The near pixels of [`hfr_scan`]'s first round: `d²` at most 4.5² px², a disc of about 64 pixel centres (more than the
/// first round's 48 wherever the disc is whole and present; where it is not, the round selects among all, as before).
const HFR_NEAR_D2: f64 = 20.25;

thread_local! {
    /// [`hfr`]'s pixel scratch, one per thread: cleared at every call, so no value crosses calls.
    static HFR_SCRATCH: std::cell::RefCell<Vec<(f64, u32, f64)>> = const { std::cell::RefCell::new(Vec::new()) };
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::star_measure::tests::{grid30, grid30_spaced, median, seeds_of};
    use crate::star_measure::{
        measure_plane_released, ReleasedOptions, ReleasedMeasurement, PsfModel, SeedSpec, ADU_SCALE,
    };
    use crate::test_support::add_noise;
    use crate::test_support::{gaussian_field, moffat_field, MoffatStar};

    /// A hand-built region, stamp-centred as `fit_one` hands it (pixel0 at (0, 0)): the 3x3 `core` (row-major, centre at index 4, `None` = absent), then `ring_n`
    /// of the 16 pixels of the r = 2 ring at `ring`.
    fn hand_region(core: [Option<f32>; 9], ring: f32, ring_n: usize) -> Vec<PixelSample> {
        let mut px: Vec<PixelSample> = core
            .iter()
            .enumerate()
            .filter_map(|(i, v)| {
                v.map(|v| PixelSample {
                    x: -1.0 + (i % 3) as f64,
                    y: -1.0 + (i / 3) as f64,
                    value: v as f64,
                })
            })
            .collect();
        let ring_xy = (-2i64..=2)
            .flat_map(|dy| (-2i64..=2).map(move |dx| (dx, dy)))
            .filter(|&(dx, dy)| dx.abs() == 2 || dy.abs() == 2);
        px.extend(ring_xy.take(ring_n).map(|(dx, dy)| PixelSample {
            x: dx as f64,
            y: dy as f64,
            value: ring as f64,
        }));
        px
    }

    #[test]
    fn annulus_sigma_is_the_mad_of_the_present_pixels() {
        // PA-11 at FWHM 2.6: inner max(7.8, 6) = 7.8, width max(2.6, 3) = 3 — the ring 7.8..10.8 (180 pixels about an
        // interior pixel centre, counted). A star 4 px from the border: its ring is cut by the border to 119 in-image
        // pixels (counted), and σ comes from those only; the NaN corner holds the whole in-image ring of a star at (60, 60)
        let (w, h) = (64usize, 64usize);
        let mut data = vec![0.05f32; w * h];
        add_noise(&mut data, 0.004, 3);
        for y in 0..h {
            for x in 0..w {
                if x > 40 && y > 40 {
                    data[y * w + x] = f32::NAN;
                }
            }
        }
        let (sigma, n) = annulus_sigma(&data, w, h, 4.0, 32.0, 2.6, None).unwrap();
        assert!(n > 0 && n < 150, "{n}");
        assert!((sigma / 0.004 - 1.0).abs() < 0.35, "{sigma}");
        assert!(
            annulus_sigma(&data, w, h, 60.0, 60.0, 2.6, None).is_none(),
            "the NaN corner: nothing present"
        );
        let all = vec![false; w * h];
        assert!(
            annulus_sigma(&data, w, h, 32.0, 32.0, 2.6, Some(&all)).is_none(),
            "a fully masked annulus"
        );
    }

    #[test]
    fn the_range_is_the_plane_max_capped_at_full_scale_less_the_median() {
        let p = SaturationPlane::new(0.05, 0.002, 1.24, 1.0, false);
        assert!(
            (p.range - 0.95).abs() < 1e-12 && (p.threshold - 0.06).abs() < 1e-12,
            "{p:?}"
        );
        let p = SaturationPlane::new(0.05, 0.002, 0.6, 1.0, true);
        assert!((p.range - 0.55).abs() < 1e-12 && p.colour, "{p:?}");
    }

    #[test]
    fn the_plateau_test_needs_three_neighbours_on_mono_all_eight_on_colour_and_a_high_flat_top() {
        // range 0.9, threshold 0.06; `c` at the clip, `k` at the sky (under the threshold); the level is 0.95 − 0.09
        let (c, k) = (Some(0.95f32), Some(0.05f32));
        let mono = SaturationPlane::new(0.05, 0.002, 0.95, 1.0, false);
        let colour = SaturationPlane {
            colour: true,
            ..mono
        };
        let level = |core: [Option<f32>; 9], p: &SaturationPlane| {
            plateau_level(&hand_region(core, 0.3, 16), 0.0, 0.0, p)
        };
        assert!(
            level([c, c, c, k, c, k, k, k, k], &mono).is_some(),
            "mono: 3 of 8 above the threshold"
        );
        assert!(
            level([c, c, k, k, c, k, k, k, k], &mono).is_none(),
            "mono: 2 of 8"
        );
        let l = level([c; 9], &colour).expect("colour: 8 of 8");
        assert!((l - 0.86).abs() < 1e-6, "{l}");
        assert!(
            level([c, c, c, c, c, c, c, c, None], &colour).is_none(),
            "colour: 7 of 8, one absent"
        );
        assert!(
            level([c, c, c, c, c, Some(0.84), c, c, c], &mono).is_none(),
            "pixel0 − minhigh 0.11 > 0.1·range"
        );
        let (h, p0) = (Some(0.5f32), Some(0.55f32));
        assert!(
            level([h, h, h, h, p0, h, h, h, h], &mono).is_none(),
            "a flat top at half the range: meanhigh too low"
        );
    }

    #[test]
    fn no_more_unexcluded_pixels_than_parameters_refuses_the_seed_mostly_saturated() {
        // the 3x3 is a plateau at the clip, so the level excludes all nine and the ring's k pixels are left for the
        // 8-parameter fit: 8 → refused (n ≤ p, Q5), 9 → the fit runs
        let plane = SaturationPlane::new(0.05, 0.002, 0.95, 1.0, false);
        let mut s = FitScratch::default();
        let r = saturation_verdict(
            &hand_region([Some(0.95); 9], 0.3, 8),
            0.0,
            0.0,
            0.05,
            2.6,
            f64::INFINITY,
            &plane,
            &FitParams::default(),
            &mut s,
        );
        assert_eq!(r, Err(RefusalReason::MostlySaturated));
        let r = saturation_verdict(
            &hand_region([Some(0.95); 9], 0.3, 9),
            0.0,
            0.0,
            0.05,
            2.6,
            f64::INFINITY,
            &plane,
            &FitParams::default(),
            &mut s,
        );
        assert_ne!(
            r,
            Err(RefusalReason::MostlySaturated),
            "nine pixels left: the fit runs"
        );
    }

    /// A saturated star as a plane holds it (fix round A3): a round Moffat β 2.5, FWHM 2.2 px, 50 above a 0.04 sky,
    /// centred at (0.3, −0.2) in a 41 × 41 region about pixel0, each pixel the light it collects (15 × 15 sub-samples),
    /// clipped at the plane's full scale 1.0 and stored as `f32`. Its plateau's level (0.904) censors the top (50 pixels).
    fn censored_star_region() -> Vec<PixelSample> {
        let (amp, beta, fwhm) = (50.0, 2.5, 2.2);
        let alpha = fwhm / (2.0 * (2f64.powf(1.0 / beta) - 1.0).sqrt());
        let offsets: Vec<f64> = (0..15).map(|i| (i as f64 + 0.5) / 15.0 - 0.5).collect();
        let mut region = Vec::new();
        for y in -20..=20 {
            for x in -20..=20 {
                let (x, y) = (x as f64, y as f64);
                let mut sum = 0.0;
                for &oy in &offsets {
                    for &ox in &offsets {
                        let r2 = (x + ox - 0.3).powi(2) + (y + oy + 0.2).powi(2);
                        sum += (1.0 + r2 / (alpha * alpha)).powf(-beta);
                    }
                }
                let v = (0.04 + amp * sum / 225.0).min(1.0) as f32;
                region.push(PixelSample {
                    x,
                    y,
                    value: v as f64,
                });
            }
        }
        region
    }

    /// Fix round A3 (Task 9): a censored star's bounded fits leave their start. The star's top is censored (its plateau
    /// level excludes 50 pixels) and the fits start under it (B = 0, A = 1 — the clipped maximum, 50× under the truth —
    /// round at F 2.5 px, β 3), where every early step overshoots the fitter's centroid guard. Before, five such steps
    /// ended both fits on their start: the verdict read the start amplitude (the clipped maximum, not above the range,
    /// so the saturated star went unflagged into the β sample) and the sample fit read the start β, exactly 3. Now the
    /// verdict flags the star and the integrated sample fit, on the verdict's own pixels, reads β 2.5 within the
    /// module's 1 %.
    #[test]
    fn a_censored_star_is_flagged_and_its_integrated_fit_recovers_its_beta() {
        let region = censored_star_region();
        let bg = 0.04_f32 as f64;
        let plane = SaturationPlane::new(bg, 0.002, 1.0, 1.0, false);
        let params = FitParams::default();
        let mut s = FitScratch::default();
        let v = saturation_verdict(
            &region,
            0.0,
            0.0,
            bg,
            2.5,
            f64::INFINITY,
            &plane,
            &params,
            &mut s,
        )
        .expect("a verdict");
        println!("verdict: {v:?}");
        assert!(v.plateau && v.excluded == 50, "{v:?}");
        assert!(
            v.fit && v.saturated && v.amplitude > 40.0,
            "the verdict never left its start: {v:?}"
        );
        assert!(
            v.by_amplitude,
            "the amplitude clause carries this star: {v:?}"
        );
        let beta = integrated_beta(&region, 0.0, 0.0, bg, 2.5, v.level, &params, &mut s)
            .expect("a sample fit");
        println!("integrated sample beta {beta}");
        assert!(
            beta != 3.0_f64.ln().exp(),
            "the sample fit never left its start beta"
        );
        assert!((beta / 2.5 - 1.0).abs() < 0.01, "beta {beta}");
    }

    /// The plateau-clip clause needs no fit: with the verdict fit disabled (`max_iter: 0`, so `fit = false`) a passed
    /// plateau at the clip still flags the star.
    #[test]
    fn a_plateau_at_the_clip_flags_the_star_although_its_verdict_fit_failed() {
        let region = censored_star_region();
        let bg = 0.04_f32 as f64;
        let plane = SaturationPlane::new(bg, 0.002, 1.0, 1.0, false);
        let params = FitParams {
            max_iter: 0,
            ..FitParams::default()
        };
        let mut s = FitScratch::default();
        let v = saturation_verdict(
            &region,
            0.0,
            0.0,
            bg,
            2.5,
            f64::INFINITY,
            &plane,
            &params,
            &mut s,
        )
        .expect("a verdict");
        assert!(
            !v.fit && v.saturated && v.by_plateau_clip && !v.by_amplitude,
            "{v:?}"
        );
    }

    /// A pixel-integrated Moffat star (β 2.5, FWHM `fwhm`, amplitude `amp`, centre `(cx, cy)` in stamp coordinates) on
    /// a 41 x 41 stamp at sky 0.04, clipped at 1.0 (Task 10c's fixtures).
    fn clipped_star_region(amp: f64, fwhm: f64, cx: f64, cy: f64) -> Vec<PixelSample> {
        clipped_star_region_on(0.04, amp, fwhm, cx, cy)
    }

    /// [`clipped_star_region`] on a local background `sky` (the plane's own stays 0.04).
    fn clipped_star_region_on(sky: f64, amp: f64, fwhm: f64, cx: f64, cy: f64) -> Vec<PixelSample> {
        let beta = 2.5;
        let alpha = fwhm / (2.0 * (2f64.powf(1.0 / beta) - 1.0).sqrt());
        let offsets: Vec<f64> = (0..15).map(|i| (i as f64 + 0.5) / 15.0 - 0.5).collect();
        let mut region = Vec::new();
        for y in -20..=20 {
            for x in -20..=20 {
                let (x, y) = (x as f64, y as f64);
                let mut sum = 0.0;
                for &oy in &offsets {
                    for &ox in &offsets {
                        let r2 = (x + ox - cx).powi(2) + (y + oy - cy).powi(2);
                        sum += (1.0 + r2 / (alpha * alpha)).powf(-beta);
                    }
                }
                region.push(PixelSample {
                    x,
                    y,
                    value: (sky + amp * sum / 225.0).min(1.0),
                });
            }
        }
        region
    }

    /// The plane of the near-clip fixtures: bg 0.04, clip 1.0 (range 0.96), an exact clip (three pixels at the maximum),
    /// so its floor is the clip value itself.
    fn exact_clip_plane() -> SaturationPlane {
        let mut p = SaturationPlane::new(0.04, 0.002, 1.0, 1.0, false).with_max_count(3);
        let (floor, _) = derive_clip_floor(&p, []).expect("a tie is evidence");
        p.clip_floor = Some(floor);
        p
    }

    fn near_clip_verdict(region: &[PixelSample]) -> SaturationVerdict {
        near_clip_verdict_on(region, &exact_clip_plane())
    }

    fn near_clip_verdict_on(region: &[PixelSample], plane: &SaturationPlane) -> SaturationVerdict {
        let mut s = FitScratch::default();
        saturation_verdict(
            region,
            0.0,
            0.0,
            0.04,
            1.8,
            f64::INFINITY,
            plane,
            &FitParams::default(),
            &mut s,
        )
        .expect("a verdict")
    }

    /// Task 10c (R10c-1): an undersampled star (FWHM 1.8 px) clipped on about one pixel has no plateau (its neighbours
    /// sit well under 0.7·range), so clauses 1 and 2 may both miss; clause 3 flags it.
    #[test]
    fn an_undersampled_star_clipped_on_one_pixel_is_flagged_near_clip() {
        let region = clipped_star_region(1.6, 1.8, 0.1, 0.05);
        let v = near_clip_verdict(&region);
        assert!(!v.plateau && v.by_near_clip && v.saturated, "{v:?}");
    }

    /// The test reads the 3x3 maximum, not pixel0: the seed one pixel off the clipped pixel (pixel0 about 0.6·range).
    #[test]
    fn near_clip_reads_the_3x3_maximum() {
        let region = clipped_star_region(1.6, 1.8, 1.2, 0.0);
        let p0 = region
            .iter()
            .find(|s| s.x == 0.0 && s.y == 0.0)
            .expect("pixel0")
            .value;
        assert!(
            (p0 - 0.04) / 0.96 < 0.7 && (p0 - 0.04) / 0.96 > 0.45,
            "pixel0 {p0}"
        );
        let v = near_clip_verdict(&region);
        assert!(!v.plateau && v.by_near_clip && v.saturated, "{v:?}");
    }

    /// A star whose top stands at 0.85·range (below the plane's floor, the exact clip) stays unflagged by the near-clip
    /// clause.
    #[test]
    fn a_star_at_085_of_the_range_is_not_near_clip() {
        let mut region = clipped_star_region(0.9, 2.5, 0.0, 0.0);
        let top = region.iter().map(|s| s.value).fold(0.0, f64::max);
        let k = (0.04 + 0.85 * 0.96 - 0.04) / (top - 0.04);
        for s in region.iter_mut() {
            s.value = 0.04 + (s.value - 0.04) * k;
        }
        // the plane max (range setter) is a brighter star elsewhere: range 0.96
        let v = near_clip_verdict(&region);
        assert!(!v.by_near_clip && !v.by_plateau_clip, "{v:?}");
    }

    // ---- Task 10c (R10c-10): the near-clip floor derived per plane ----

    /// A hand-made verdict for the floor's evidence rules: only the fields the floor and clause 3 read are meaningful.
    fn hand_verdict(
        by_amplitude: bool,
        by_plateau_clip: bool,
        plateau: bool,
        pixel0: f64,
        top3x3: f64,
    ) -> SaturationVerdict {
        SaturationVerdict {
            plateau,
            level: 1.0,
            excluded: 0,
            amplitude: 1.0,
            beta: 3.0,
            fwhm: 3.0,
            saturated: by_amplitude || by_plateau_clip,
            by_amplitude,
            by_plateau_clip,
            by_near_clip: false,
            pixel0,
            top3x3,
            fit: true,
            iterations: 5,
            cross: false,
            centred: true,
        }
    }

    /// Plane of the floor tests: bg 0.04, clip 1.0, range 0.96, in range units `v = bg + u·0.96`.
    fn floor_plane() -> SaturationPlane {
        SaturationPlane::new(0.04, 0.002, 1.0, 1.0, false)
    }

    fn at(u: f64) -> f64 {
        0.04 + u * 0.96
    }

    /// With the floor derived, re-read clause 3 on a copy of `v`.
    fn class_b(plane: &SaturationPlane, mut v: SaturationVerdict) -> bool {
        mark_near_clip(plane, &mut v);
        v.by_near_clip
    }

    /// An exact clip (two or more pixels at the plane max): the floor is the plane max, so a no-plateau star at
    /// 0.95·range (inside the old fixed 0.9 band) is NOT class B, and one at the clip is.
    #[test]
    fn an_exact_clip_puts_the_floor_on_the_plane_max() {
        let mut plane = floor_plane().with_max_count(4);
        let (f, n) = derive_clip_floor(&plane, []).expect("a tie");
        assert_eq!((f, n), (1.0, 1));
        plane.clip_floor = Some(f);
        assert!(!class_b(
            &plane,
            hand_verdict(false, false, false, at(0.7), at(0.95))
        ));
        assert!(class_b(
            &plane,
            hand_verdict(false, false, false, at(0.7), 1.0)
        ));
    }

    /// A clip-free plane (a unique maximum; the brightest star at 0.9-0.99 of it flagged by one clause only) shows no
    /// evidence: no floor, no class B whatever the star.
    #[test]
    fn a_clip_free_plane_has_no_floor_and_no_class_b() {
        let plane = floor_plane();
        let verdicts = [
            hand_verdict(true, false, false, at(0.9), at(0.99)),
            hand_verdict(false, true, true, at(0.93), at(0.95)),
            hand_verdict(false, false, false, at(0.7), at(0.97)),
        ];
        assert_eq!(derive_clip_floor(&plane, &verdicts), None);
        for v in verdicts {
            assert!(!class_b(&plane, v), "{v:?}");
        }
    }

    /// A flat-divided clip: certified cores (clauses 1 AND 2) spread over 0.97-1.03·range, so the floor is the lowest
    /// pixel0; a one-pixel clip at 0.98 is class B, an unclipped no-plateau star at 0.93 is not.
    #[test]
    fn a_flat_divided_clip_spans_its_certified_cores() {
        let mut plane = floor_plane();
        plane.range = 1.04 * 0.96;
        let cores = [
            hand_verdict(true, true, true, at(1.03), at(1.03)),
            hand_verdict(true, true, true, at(0.97), at(0.98)),
            hand_verdict(true, true, true, at(1.0), at(1.01)),
        ];
        let (f, n) = derive_clip_floor(&plane, &cores).expect("three cores");
        assert_eq!(n, 3);
        assert!((f - at(0.97)).abs() < 1e-12, "{f}");
        plane.clip_floor = Some(f);
        assert!(class_b(
            &plane,
            hand_verdict(false, false, false, at(0.5), at(0.98))
        ));
        assert!(!class_b(
            &plane,
            hand_verdict(false, false, false, at(0.5), at(0.93))
        ));
    }

    /// An unclipped wide star (F 7.5) passes the plateau test with a fitted amplitude under the range: clause 2 alone,
    /// not clause 1, so it certifies nothing and the plane has no floor.
    #[test]
    fn an_unclipped_wide_plateau_star_sets_no_floor() {
        let plane = floor_plane();
        let region = clipped_star_region(0.93 * 0.96, 7.5, 0.0, 0.0);
        let v = near_clip_verdict_on(&region, &plane);
        assert!(v.plateau && v.by_plateau_clip && !v.by_amplitude, "{v:?}");
        assert_eq!(derive_clip_floor(&plane, [&v]), None);
    }

    /// A certified core whose 3x3 maximum overshoots pixel0 (debayer overshoot): the floor is pixel0, not the maximum.
    #[test]
    fn the_floor_reads_pixel0_not_the_3x3_maximum() {
        let plane = floor_plane();
        let core = hand_verdict(true, true, true, at(0.96), at(1.07));
        let (f, _) = derive_clip_floor(&plane, [&core]).expect("a core");
        assert!((f - at(0.96)).abs() < 1e-12, "{f}");
    }

    /// The pins: a floor is never below `bg + 0.9·range` (class B is inside the knot exemption's band), the UNTESTED
    /// plane has none, and a plane without evidence flags no class B.
    #[test]
    fn floor_pins() {
        let plane = floor_plane().with_max_count(2);
        let certified = hand_verdict(true, true, true, at(0.9), at(0.9));
        let (f, _) = derive_clip_floor(&plane, [&certified]).expect("evidence");
        assert!(f >= plane.bg + 0.9 * plane.range - 1e-12, "{f}");
        let (f, _) = derive_clip_floor(&plane, []).expect("tie");
        assert!(f >= plane.bg + 0.9 * plane.range - 1e-12, "{f}");
        assert_eq!(
            derive_clip_floor(&SaturationPlane::UNTESTED.with_max_count(5), [&certified]),
            None
        );
        let empty = floor_plane();
        assert_eq!(empty.clip_floor, None);
        assert!(!class_b(
            &empty,
            hand_verdict(false, false, false, at(0.9), 1.0)
        ));
    }

    /// I-1: clause 3 on its own. A sharp star on a RAISED local background, clipped on one or two pixels: the fitted
    /// amplitude (above the local sky) stays under the range and no plateau forms, so clauses 1 and 2 both miss and
    /// only the near-clip clause flags it. The lab has 27 such stars on neb3_4096 (the raised-background family) and
    /// 0 on any flat-sky family: the scan over flat sky below finds what it finds.
    #[test]
    fn a_clipped_star_on_a_raised_background_is_flagged_by_clause_3_alone() {
        let plane = exact_clip_plane();
        let mut found = Vec::new();
        for sky in [0.25, 0.35, 0.45] {
            for amp in [0.6, 0.7, 0.8] {
                for (cx, cy) in [(0.0, 0.0), (0.2, 0.1), (0.35, 0.3)] {
                    let region = clipped_star_region_on(sky, amp, 1.8, cx, cy);
                    let v = near_clip_verdict_on(&region, &plane);
                    if v.by_near_clip && !v.by_amplitude && !v.by_plateau_clip {
                        found.push((sky, amp, cx, cy));
                    }
                }
            }
        }
        assert!(
            !found.is_empty(),
            "no raised-background star isolates clause 3"
        );
    }

    /// The review's flat-sky scan (amplitude 1.0-1.3 × sub-pixel offsets, sky 0.04, FWHM 1.8): records how many stars
    /// only clause 3 flags there. The lab's count on its flat-sky families is 0 (27 on neb3_4096).
    #[test]
    fn the_flat_sky_scan_of_clause_3_alone() {
        let plane = exact_clip_plane();
        let mut only3 = 0;
        for amp in [1.0, 1.1, 1.2, 1.3] {
            for (cx, cy) in [(0.0, 0.0), (0.1, 0.05), (0.25, 0.2), (0.4, 0.4), (0.5, 0.5)] {
                let v = near_clip_verdict_on(&clipped_star_region(amp, 1.8, cx, cy), &plane);
                if v.by_near_clip && !v.by_amplitude && !v.by_plateau_clip {
                    only3 += 1;
                }
            }
        }
        assert_eq!(only3, 0, "flat sky: clause 3 never flags alone");
    }

    // ---- F-5 (Plan A Task 10): the star flux ----

    /// Plan tests 1 and 2's isolated-star field (F-5 round 4): their premise is an isolated star, and R6's footprint is
    /// `12F`, so [`grid30_spaced`] puts the stars 140 px apart (on round 2's 70-px grid, 12.1 F, the neighbours'
    /// wings fall in the far ring: [`r6_far_ring_takes_in_the_neighbours_wings_on_a_70_px_grid`]) on a plane sized so
    /// every star's `12F` disc of the widest profile (Moffat β 2.5, α 5: measured frame FWHM 5.78 px, 12F = 69.4 px)
    /// lies inside: a 70-px margin + 1 px for the last pixel centre. The range-setting star (see test 1) sits at a grid
    /// cell's centre, 99 px from its four stars. Returns `(stars, w, h, the range-setting star's position)`.
    fn isolated_grid30(alpha: f64) -> (Vec<MoffatStar>, usize, usize, (f64, f64)) {
        const PITCH: f64 = 140.0;
        const MARGIN: f64 = 70.0;
        let (w, h) = (
            (2.0 * MARGIN + 5.0 * PITCH) as usize + 1,
            (2.0 * MARGIN + 4.0 * PITCH) as usize + 1,
        );
        let cell = MARGIN + 0.5 * PITCH;
        (grid30_spaced(alpha, PITCH, MARGIN), w, h, (cell, cell))
    }

    /// Plan test 1's measurement: `stars` and the range-setting star (1.5x the grid amplitude at `range_at`, rendered,
    /// NOT seeded) on a `w × h` Moffat-2.5 plane, measured at the fixed β 2.5 on the stars' own seeds.
    fn moffat_2_5_field_measured(
        stars: &[MoffatStar],
        range_at: (f64, f64),
        w: usize,
        h: usize,
    ) -> ReleasedMeasurement {
        let mut field = stars.to_vec();
        field.push(MoffatStar {
            x: range_at.0,
            y: range_at.1,
            amp: 0.45,
            ..stars[0]
        });
        let data = moffat_field(w, h, &field, 2.5, 0.05);
        measure_plane_released(
            &data,
            w,
            h,
            &ReleasedOptions {
                seeds: SeedSpec::Given(seeds_of(stars)),
                psf_model: PsfModel::Fixed(2.5),
                ..Default::default()
            },
            None,
        )
    }

    /// RED before F-5 (ruling F28): a Moffat-2.5 star's `signal` is 0.749 of its total at the FWTM (D4); after F-5 it is
    /// the total. On the isolated-star field ([`isolated_grid30`], F-5 round 4).
    #[test]
    fn captured_flux_is_the_total_flux_on_a_moffat_2_5_field() {
        let (stars, w, h, range_at) = isolated_grid30(5.0); // α 5 at β 2.5: total π·A·α²/(β−1) = π·0.3·25/1.5
        let total = std::f64::consts::PI * 0.3 * 25.0 / 1.5;
        // F-3's verdict flags a star whose fitted amplitude tops the plane range, so a field of equal brightest stars
        // has no unsaturated star: one range-setting star (1.5x the grid amplitude, rendered, NOT seeded) sets it.
        let m = moffat_2_5_field_measured(&stars, range_at, w, h);
        assert_eq!(m.stars.len(), 30);
        let med = median(
            m.stars
                .iter()
                .map(|f| f.signal / (total * ADU_SCALE as f64)),
        );
        assert!((med - 1.0).abs() < 0.01, "captured fraction {med}");
        assert!(m.aperture_correction.is_some());
    }

    /// A pin (ruling F28; F-5 round 4): R6's neighbour-wing cost. On round 2's 70-px grid of a 480 × 400 plane (12.1 F
    /// at the measured frame FWHM 5.78 px) the neighbours' β-2.5 wings beyond their `3F` discs fall in the far ring
    /// `[10F, 12F]` and lift its mean, so plan test 1's captured fraction reads 0.98164 (the lab replica's
    /// `growth_mean_rim` reads the same) — on the isolated 140-px grid it is within 1 % of the total (test 1).
    #[test]
    fn r6_far_ring_takes_in_the_neighbours_wings_on_a_70_px_grid() {
        let stars = grid30(5.0);
        let total = std::f64::consts::PI * 0.3 * 25.0 / 1.5;
        let m = moffat_2_5_field_measured(&stars, (25.0, 25.0), 480, 400);
        assert_eq!(m.stars.len(), 30);
        let med = median(
            m.stars
                .iter()
                .map(|f| f.signal / (total * ADU_SCALE as f64)),
        );
        assert!((med - 0.98164).abs() < 1e-5, "captured fraction {med}");
    }

    #[test]
    fn captured_flux_spread_across_profiles_is_within_two_percent() {
        // the same field as Gaussian (σ 2.123 → FWHM 5), Moffat 2.5, 4, 10 at equal total flux; (max − min)/min of the four medians ≤ 2 %
        // F-5 round 4: on the isolated-star field (`isolated_grid30`, 140 px apart).
        // Plan B B4 (PB-13'): the stars must clear the SNR floor (20) or `c` floors at 1 and the medians measure the fit alone;
        // the planes carry noise 0.002 (a noiseless compact profile has no ring sigma and reads SNR NaN), the total flux is 10 (peak about 0.3, as test 1's), and the medians are read as fractions of it.
        let total = 10.0f64;
        let (_, w, h, range_at) = isolated_grid30(1.0);
        let mut meds = Vec::new();
        for (beta, alpha) in [
            (2.5, 5.0 / (2.0 * (2f64.powf(0.4) - 1.0).sqrt())),
            (4.0, 5.0 / (2.0 * (2f64.powf(0.25) - 1.0).sqrt())),
            (10.0, 5.0 / (2.0 * (2f64.powf(0.1) - 1.0).sqrt())),
        ] {
            let amp = total * (beta - 1.0) / (std::f64::consts::PI * alpha * alpha);
            let stars: Vec<MoffatStar> = isolated_grid30(alpha)
                .0
                .into_iter()
                .map(|s| MoffatStar { amp, ..s })
                .collect();
            // the range-setting star (see test 1): 1.5x amplitude at a cell centre, rendered, not seeded
            let mut field = stars.clone();
            field.push(MoffatStar {
                x: range_at.0,
                y: range_at.1,
                amp: 1.5 * amp,
                ..stars[0]
            });
            let mut data = moffat_field(w, h, &field, beta, 0.05);
            add_noise(&mut data, 0.002, 17);
            let m = measure_plane_released(
                &data,
                w,
                h,
                &ReleasedOptions {
                    seeds: SeedSpec::Given(seeds_of(&stars)),
                    ..Default::default()
                },
                None,
            );
            meds.push(median(
                m.stars.iter().map(|f| f.signal / ADU_SCALE as f64 / total),
            ));
        }
        let sigma = 5.0 / 2.354_820_045;
        let gstars: Vec<(f64, f64, f64)> = isolated_grid30(1.0)
            .0
            .iter()
            .map(|s| {
                (
                    s.x,
                    s.y,
                    total / (2.0 * std::f64::consts::PI * sigma * sigma),
                )
            })
            .collect();
        // the range-setting star (see test 1), rendered, not seeded
        let mut gfield = gstars.clone();
        gfield.push((range_at.0, range_at.1, 1.5 * gstars[0].2));
        let mut g = gaussian_field(w, h, &gfield, sigma, 0.05);
        add_noise(&mut g, 0.002, 17);
        let m = measure_plane_released(
            &g,
            w,
            h,
            &ReleasedOptions {
                seeds: SeedSpec::Given(
                    gstars
                        .iter()
                        .map(|&(x, y, p)| Seed {
                            x,
                            y,
                            peak: p,
                            flux: 1.0,
                        })
                        .collect(),
                ),
                ..Default::default()
            },
            None,
        );
        meds.push(median(
            m.stars.iter().map(|f| f.signal / ADU_SCALE as f64 / total),
        ));
        let (lo, hi) = (
            meds.iter().cloned().fold(f64::INFINITY, f64::min),
            meds.iter().cloned().fold(0.0, f64::max),
        );
        assert!((hi - lo) / lo < 0.02, "{meds:?}");
        assert!(meds.iter().all(|m| (m - 1.0).abs() < 0.01), "{meds:?}");
    }

    #[test]
    fn aperture_correction_without_an_unsaturated_isolated_star_is_one_and_flagged() {
        let stars = vec![
            MoffatStar {
                x: 40.0,
                y: 40.0,
                amp: 0.3,
                alpha_x: 3.0,
                alpha_y: 3.0,
                theta: 0.0,
            },
            MoffatStar {
                x: 52.0,
                y: 40.0,
                amp: 0.3,
                alpha_x: 3.0,
                alpha_y: 3.0,
                theta: 0.0,
            },
            MoffatStar {
                x: 46.0,
                y: 52.0,
                amp: 0.3,
                alpha_x: 3.0,
                alpha_y: 3.0,
                theta: 0.0,
            },
        ];
        let data = moffat_field(100, 100, &stars, 4.0, 0.05);
        let m = measure_plane_released(
            &data,
            100,
            100,
            &ReleasedOptions {
                seeds: SeedSpec::Given(seeds_of(&stars)),
                psf_model: PsfModel::Moffat4,
                ..Default::default()
            },
            None,
        );
        assert_eq!(m.aperture_correction, None);
        let f = &m.stars[0];
        let model = f.amplitude
            * std::f64::consts::PI
            * (f.fwhm_x / 2.0 / (2f64.powf(0.25) - 1.0).sqrt())
            * (f.fwhm_y / 2.0 / (2f64.powf(0.25) - 1.0).sqrt())
            / 3.0
            * (1.0 - 10f64.powf(-0.75));
        assert!(
            (f.signal / model - 1.0).abs() < 1e-9,
            "c = 1: signal is the bare model flux"
        );
    }

    /// A pin (ruling F28: true before the growth-curve code reads it): the model flux is the analytic FWTM fraction
    /// `1 − 10^{(1−β)/β}` of the Moffat's total `π·A·αx·αy/(β−1)`, and continuous through β = 1 (its limit `ln 10`).
    #[test]
    fn model_flux_in_fwtm_is_the_analytic_fwtm_fraction_of_the_total() {
        let fit_at = |beta: f64, ax: f64, ay: f64| {
            let k = 2.0 * (2f64.powf(1.0 / beta) - 1.0).sqrt();
            let mut f = StarFit {
                x: 0.0,
                y: 0.0,
                background: 0.0,
                amplitude: 2.0,
                fwhm_x: ax * k,
                fwhm_y: ay * k,
                fwtm_x: 0.0,
                fwtm_y: 0.0,
                theta: 0.0,
                beta,
                residual: 0.0,
                signal: 0.0,
                area: 0.0,
                peak5: f64::NAN,
                sky_ring: f64::NAN,
                sky_ring_sigma: f64::NAN,
                sky_ring_n: 0,
                ap_sum: f64::NAN,
                snr: f64::NAN,
                hfr: f64::NAN,
                flags: Default::default(),
                fwhm_eff: None,
                pre_snr: None,
                sigma_d: None,
                weight: 1.0,
            };
            f.fwtm_x = 2.0 * ax * (10f64.powf(1.0 / beta) - 1.0).sqrt();
            f.fwtm_y = 2.0 * ay * (10f64.powf(1.0 / beta) - 1.0).sqrt();
            f
        };
        for beta in [1.5, 2.5, 4.0, 10.0, 100.0] {
            let total = std::f64::consts::PI * 2.0 * 3.0 * 2.0 / (beta - 1.0);
            let got = model_flux_in_fwtm(&fit_at(beta, 3.0, 2.0));
            let want = total * (1.0 - 10f64.powf((1.0 - beta) / beta));
            assert!(
                (got / want - 1.0).abs() < 1e-12,
                "β {beta}: {got} vs {want}"
            );
        }
        let at_one = model_flux_in_fwtm(&fit_at(1.0, 3.0, 2.0));
        let near_one = model_flux_in_fwtm(&fit_at(1.0 + 1e-7, 3.0, 2.0));
        assert!(
            at_one.is_finite() && (at_one / near_one - 1.0).abs() < 1e-5,
            "{at_one} vs {near_one}"
        );
    }

    /// A round, point-sampled Moffat fit for the masked growth's tests: centre `(x, y)`, peak `amp`, `fwhm`, `beta`.
    fn round_fit(x: f64, y: f64, amp: f64, fwhm: f64, beta: f64) -> StarFit {
        StarFit {
            x,
            y,
            background: 0.0,
            amplitude: amp,
            fwhm_x: fwhm,
            fwhm_y: fwhm,
            fwtm_x: 0.0,
            fwtm_y: 0.0,
            theta: 0.0,
            beta,
            residual: 0.0,
            signal: 0.0,
            area: 0.0,
            peak5: f64::NAN,
            sky_ring: f64::NAN,
            sky_ring_sigma: f64::NAN,
            sky_ring_n: 0,
            ap_sum: f64::NAN,
            snr: f64::NAN,
            hfr: f64::NAN,
            flags: Default::default(),
            fwhm_eff: None,
            pre_snr: None,
            sigma_d: None,
            weight: 1.0,
        }
    }

    /// `A (1 + r^2 / alpha^2)^-beta` of a round Moffat of this FWHM, evaluated independently of [`PointModel`].
    fn round_moffat_at(f: &StarFit, px: f64, py: f64) -> f64 {
        let alpha = f.fwhm_x / (2.0 * (2f64.powf(1.0 / f.beta) - 1.0).sqrt());
        let r2 = (px - f.x).powi(2) + (py - f.y).powi(2);
        f.amplitude * (1.0 + r2 / (alpha * alpha)).powf(-f.beta)
    }

    /// OSC zero point, spec §5.1 as amended by task 1b: the phase-matched masked growth is exact on the model's own
    /// light. Data that IS the point-sampled model (no sky): `S_d · S_ma / S_mg` is the model summed over every pixel
    /// centre within `5F`, at every sub-pixel phase of the checkerboard and every FWHM, to rounding.
    #[test]
    fn masked_growth_on_the_models_own_light_is_the_models_flux_on_every_phase() {
        let (w, h) = (130usize, 130usize);
        let mask: Vec<bool> = (0..w * h).map(|i| (i % w + i / w) % 2 == 0).collect();
        let mut scratch = Vec::new();
        for fwhm in [1.25, 1.4, 1.6, 2.0, 3.0] {
            for j in 0..4 {
                for i in 0..4 {
                    let (x, y) = (
                        65.0 + (i as f64 + 0.5) / 4.0,
                        65.0 + (j as f64 + 0.5) / 4.0,
                    );
                    let fit = round_fit(x, y, 1.0, fwhm, 4.0);
                    let data: Vec<f32> = (0..w * h)
                        .map(|k| round_moffat_at(&fit, (k % w) as f64, (k / w) as f64) as f32)
                        .collect();
                    let g = growth_curve_in(
                        &data,
                        Some(&mask),
                        None,
                        w,
                        h,
                        x,
                        y,
                        fwhm,
                        0.0,
                        Some(&fit),
                        &mut scratch,
                    )
                    .unwrap_or_else(|| panic!("FWHM {fwhm} phase ({i}, {j}): refused"));
                    let r2 = (GROWTH_RADIUS_PER_FWHM * fwhm).powi(2);
                    let all: f64 = (0..w * h)
                        .filter(|k| {
                            ((k % w) as f64 - x).powi(2) + ((k / w) as f64 - y).powi(2) <= r2
                        })
                        .map(|k| round_moffat_at(&fit, (k % w) as f64, (k / w) as f64))
                        .sum();
                    assert!(
                        (g / all - 1.0).abs() < 1e-5,
                        "FWHM {fwhm} phase ({i}, {j}): {g} vs the model's flux within 5F {all}"
                    );
                }
            }
        }
    }

    /// The unmasked form is the code that was: a pixel absent by the mask refuses the star (the mask is never read as
    /// "skip"), the sum is the plain disc sum, and the masked form's own refusals leave it alone.
    #[test]
    fn growth_curve_unmasked_is_unchanged() {
        let (w, h) = (120usize, 120usize);
        let (x, y, fwhm, b) = (60.3, 59.6, 2.0, 5.0);
        let data = moffat_field(
            w,
            h,
            &[MoffatStar {
                x,
                y,
                amp: 100.0,
                alpha_x: 1.5,
                alpha_y: 1.5,
                theta: 0.0,
            }],
            4.0,
            10.0,
        );
        let mut scratch = Vec::new();
        let by_hand: f64 = {
            let r = GROWTH_RADIUS_PER_FWHM * fwhm;
            let mut sum = 0.0;
            for py in 0..h {
                for px in 0..w {
                    if (px as f64 - x).powi(2) + (py as f64 - y).powi(2) <= r * r {
                        sum += data[py * w + px] as f64 - b;
                    }
                }
            }
            sum
        };
        let plain = growth_curve_in(&data, None, None, w, h, x, y, fwhm, b, None, &mut scratch)
            .unwrap();
        assert_eq!(plain.to_bits(), by_hand.to_bits(), "the plain disc sum");
        assert_eq!(
            growth_curve(&data, None, None, w, h, x, y, fwhm, b, &mut scratch)
                .unwrap()
                .to_bits(),
            plain.to_bits()
        );
        let mut all = vec![true; w * h];
        all[60 * w + 60] = false;
        assert_eq!(
            growth_curve_in(&data, Some(&all), None, w, h, x, y, fwhm, b, None, &mut scratch),
            None,
            "unmasked: an absent pixel within 5F refuses the star"
        );
    }

    /// The masked form's refusals: a mask that is not half the disc, no mask at all, a present pixel that is not
    /// finite (while an absent one holding NaN is skipped), a missing B_i, and a model that cannot scale the sum (a
    /// green share outside 0.35 to 0.65, no light, a NaN amplitude). The scale is the model's own green share, never a
    /// constant and never the disc's count ratio.
    #[test]
    fn masked_growth_refuses_what_it_cannot_scale() {
        let (w, h) = (120usize, 120usize);
        let (x, y, fwhm) = (60.0, 60.0, 2.0);
        let fit = round_fit(x, y, 7.0, 2.0, 4.0);
        let mut data = vec![10.0f32; w * h];
        let checker: Vec<bool> = (0..w * h).map(|i| (i % w + i / w) % 2 == 0).collect();
        let mut scratch = Vec::new();
        let mut go = |data: &[f32], mask: Option<&[bool]>, b: f64, model: &StarFit| {
            growth_curve_in(data, mask, None, w, h, x, y, fwhm, b, Some(model), &mut scratch)
        };
        // Flat 10 over a half-present disc: the green sites' sum, 5 above a sky of 5 per site, scaled by the model's
        // own all-sites over green-sites ratio within 5F, evaluated here independently.
        let (mut n_green, mut s_mg, mut s_ma) = (0usize, 0.0f64, 0.0f64);
        for py in 0..h {
            for px in 0..w {
                if (px as f64 - x).powi(2) + (py as f64 - y).powi(2) <= (5.0 * fwhm).powi(2) {
                    let m = round_moffat_at(&fit, px as f64, py as f64);
                    s_ma += m;
                    if checker[py * w + px] {
                        n_green += 1;
                        s_mg += m;
                    }
                }
            }
        }
        let g = go(&data, Some(&checker), 5.0, &fit).unwrap();
        let want = 5.0 * n_green as f64 * s_ma / s_mg;
        assert!((g / want - 1.0).abs() < 1e-9, "{g} vs {want}");
        assert!(
            (s_mg / s_ma - 0.5).abs() > 1e-4,
            "premise: the model's green share is not the constant 0.5 ({})",
            s_mg / s_ma
        );
        assert_eq!(go(&data, None, 5.0, &fit), None, "no mask: share 1.0");
        assert_eq!(go(&data, Some(&vec![true; w * h]), 5.0, &fit), None, "all present");
        let rows: Vec<bool> = (0..w * h).map(|i| (i / w) % 4 != 0).collect();
        assert_eq!(go(&data, Some(&rows), 5.0, &fit), None, "three quarters present");
        assert_eq!(go(&data, Some(&checker), f64::NAN, &fit), None, "no B_i");
        // A model on one lattice alone (a centre pixel narrower than the sampling): green share far above 0.65.
        assert_eq!(
            go(&data, Some(&checker), 5.0, &round_fit(x, y, 7.0, 0.3, 4.0)),
            None,
            "a model almost wholly on the green sites"
        );
        assert_eq!(
            go(&data, Some(&checker), 5.0, &round_fit(x + 1.0, y, 7.0, 0.3, 4.0)),
            None,
            "a model almost wholly on the absent sites"
        );
        assert_eq!(go(&data, Some(&checker), 5.0, &round_fit(x, y, 0.0, 2.0, 4.0)), None, "no light");
        assert_eq!(go(&data, Some(&checker), 5.0, &round_fit(x, y, f64::NAN, 2.0, 4.0)), None, "NaN light");
        let present = (60 * w + 60, 60 * w + 61);
        let (on, off) = if checker[present.0] { present } else { (present.1, present.0) };
        data[off] = f32::NAN;
        assert!(go(&data, Some(&checker), 5.0, &fit).is_some(), "an absent NaN is skipped");
        data[on] = f32::NAN;
        assert_eq!(go(&data, Some(&checker), 5.0, &fit), None, "a present NaN refuses");
    }

    /// The parallel painting sets the bits the one-thread loop sets (the loop as it stood before the mask was built in
    /// parallel), on the plane's edges, with a seed off the plane and one that is not finite.
    #[test]
    fn the_seed_mask_equals_the_serial_loop() {
        let (w, h) = (700usize, 523usize);
        let mut state = 0x9E37_79B9_7F4A_7C15u64;
        let mut next = move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state % 1_000_000) as f64 / 1_000_000.0
        };
        let mut seeds: Vec<Seed> = (0..3000)
            .map(|_| seed_at(next() * (w as f64 + 40.0) - 20.0, next() * (h as f64 + 40.0) - 20.0))
            .collect();
        seeds.push(seed_at(f64::NAN, 5.0));
        seeds.push(seed_at(10.0, f64::INFINITY));
        for r in [0.0f64, 2.5, 9.0] {
            let mut want = vec![0u64; (w * h).div_ceil(64)];
            let (r2, ri) = (r * r, r.ceil() as i64);
            for s in seeds.iter().filter(|s| s.x.is_finite() && s.y.is_finite()) {
                let x0 = (s.x.floor() as i64).saturating_sub(ri).max(0);
                let x1 = (s.x.ceil() as i64).saturating_add(ri).min(w as i64 - 1);
                let y0 = (s.y.floor() as i64).saturating_sub(ri).max(0);
                let y1 = (s.y.ceil() as i64).saturating_add(ri).min(h as i64 - 1);
                for py in y0..=y1 {
                    let dy2 = (py as f64 - s.y).powi(2);
                    for px in x0..=x1 {
                        if (px as f64 - s.x).powi(2) + dy2 <= r2 {
                            let i = py as usize * w + px as usize;
                            want[i / 64] |= 1u64 << (i % 64);
                        }
                    }
                }
            }
            let got = SeedMask::new(w, h, &seeds, r);
            assert_eq!(got.bits.len(), want.len());
            for (k, (g, wnt)) in got.bits.iter().zip(&want).enumerate() {
                assert_eq!(g.load(std::sync::atomic::Ordering::Relaxed), *wnt, "r {r}, word {k}");
            }
        }
    }

    /// A star's ring read through a window mask of the seeds that can reach it is the ring read through the plane-wide
    /// mask of every seed, bit for bit, wherever the star sits (the plane's corners and edges included).
    #[test]
    fn a_window_mask_reads_the_ring_the_plane_wide_mask_does() {
        let (w, h) = (400usize, 330usize);
        let mut state = 0xD1B5_4A32_D192_ED03u64;
        let mut next = move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state % 1_000_000) as f64 / 1_000_000.0
        };
        let data: Vec<f32> = (0..w * h).map(|i| 1000.0 + (i % 251) as f32 + (next() * 40.0) as f32).collect();
        let seeds: Vec<Seed> = (0..1500)
            .map(|_| seed_at((next() * (w as f64 + 20.0) - 10.0).round() * 1.0, (next() * (h as f64 + 20.0) - 10.0) + 0.5))
            .collect();
        for fwhm in [2.2, 3.5] {
            let r = GROWTH_RIM_SEED_MASK_PER_FWHM * fwhm;
            let reach = GROWTH_RIM_OUTER_PER_FWHM * fwhm + r + 2.0;
            let wide = SeedMask::new(w, h, &seeds, r);
            let mut compared = 0;
            for k in 0..120 {
                let (x, y) = match k {
                    0 => (0.0, 0.0),
                    1 => (w as f64 - 1.0, h as f64 - 1.0),
                    2 => (3.3, h as f64 / 2.0),
                    _ => (next() * w as f64, next() * h as f64),
                };
                let want = ring_sky(&data, None, None, &wide, w, h, x, y, fwhm);
                let window = ring_window(w, h, x, y, fwhm);
                let got = window.and_then(|win| {
                    let near = seeds.iter().filter(|s| (s.x - x).hypot(s.y - y) <= reach);
                    let local = WindowMask::new(w, win, near, r);
                    ring_sky_by(&data, None, None, &|i| local.covers(i), w, h, x, y, fwhm)
                });
                match (want, got) {
                    (Some(a), Some(b)) => {
                        assert_eq!(a.mean.to_bits(), b.mean.to_bits(), "star {k} at {x},{y}");
                        assert_eq!(a.sigma.to_bits(), b.sigma.to_bits(), "star {k}");
                        assert_eq!(a.n, b.n, "star {k}");
                        compared += 1;
                    }
                    (None, None) => {}
                    other => panic!("star {k} at {x},{y}: {other:?}"),
                }
            }
            assert!(compared >= 60, "{compared} rings compared");
        }
    }

    /// A pin (C0's qualifying rules; rim and edge by owner ruling R6; the rim read by `ring_sky` and handed in as B_i
    /// from Task 10b, ruling B2): the growth-curve flux of a lone round Gaussian star is its total within its `5F` disc,
    /// measured against the `[10F, 12F]` ring mean; the `12F` disc leaving the plane, one absent pixel within `5F` or a
    /// missing B_i refuses it; an absent ring pixel is only left out of B_i.
    #[test]
    fn growth_curve_is_the_disc_sum_over_the_rim_and_refuses_an_edge_or_absent_pixel() {
        let (w, h) = (120usize, 120usize);
        let sigma = 2.0;
        let fwhm = sigma * 2.354_820_045;
        let amp = 1000.0;
        let data = gaussian_field(w, h, &[(60.3, 59.6, amp)], sigma, 50.0);
        let total = 2.0 * std::f64::consts::PI * sigma * sigma * amp;
        let none = SeedMask::new(w, h, &[], 0.0);
        let mut scratch = Vec::new();
        let b = ring_sky(&data, None, None, &none, w, h, 60.3, 59.6, fwhm)
            .unwrap()
            .mean;
        assert_eq!(b, 50.0, "the far ring is flat sky");
        let g = growth_curve(&data, None, None, w, h, 60.3, 59.6, fwhm, b, &mut scratch).unwrap();
        assert!((g / total - 1.0).abs() < 1e-3, "{g} vs {total}");
        // The 12F disc (56.5 px) leaves a 120-px plane from a centre 30 px off its edge.
        assert_eq!(
            growth_curve(&data, None, None, w, h, 30.0, 60.0, fwhm, b, &mut scratch),
            None
        );
        // A missing B_i (Task 10b): no qualifier.
        assert_eq!(
            growth_curve(
                &data,
                None,
                None,
                w,
                h,
                60.3,
                59.6,
                fwhm,
                f64::NAN,
                &mut scratch
            ),
            None
        );
        let mut holed = data.clone();
        holed[62 * w + 61] = f32::NAN; // 2.5 px from the centre, inside 5F (23.5 px)
        assert_eq!(
            growth_curve(&holed, None, None, w, h, 60.3, 59.6, fwhm, b, &mut scratch),
            None
        );
        let mut mask = vec![true; w * h];
        mask[62 * w + 61] = false;
        assert_eq!(
            growth_curve(
                &data,
                Some(&mask),
                None,
                w,
                h,
                60.3,
                59.6,
                fwhm,
                b,
                &mut scratch
            ),
            None
        );
        let mut rim_hole = data.clone();
        rim_hole[59 * w + (60 + 52)] = f32::NAN; // 51.7 px out: in the [10F, 12F] = [47.1, 56.5] rim
        let b2 = ring_sky(&rim_hole, None, None, &none, w, h, 60.3, 59.6, fwhm)
            .unwrap()
            .mean;
        let g2 = growth_curve(
            &rim_hole,
            None,
            None,
            w,
            h,
            60.3,
            59.6,
            fwhm,
            b2,
            &mut scratch,
        )
        .unwrap();
        assert!((g2 - g).abs() < 1e-6 * g, "{g2} vs {g}");
    }

    fn seed_at(x: f64, y: f64) -> Seed {
        Seed {
            x,
            y,
            peak: 1.0,
            flux: 1.0,
        }
    }

    /// R6 (owner ruling 2026-10-11): a neighbour inside the `[10F, 12F]` ring leaves the ring mean B_i where it is when
    /// its seed is handed to the call (its `3F` disc is masked out of the ring) and lifts it when it is not.
    #[test]
    fn a_seeded_neighbour_in_the_rim_ring_is_masked_out_of_the_rim_mean() {
        let (w, h) = (160usize, 160usize);
        let sigma = 2.0;
        // F 4.71 px: the ring [47.1, 56.5] px, the seed discs 3F = 14.1 px (the Gaussians are rendered out to 5σ = 10 px).
        let fwhm = sigma * 2.354_820_045;
        let (x, y) = (80.3, 79.6);
        let (nx, ny) = (117.0, 116.0); // 51.7 px from the star: inside the ring
        let lone = gaussian_field(w, h, &[(x, y, 1000.0)], sigma, 50.0);
        let pair = gaussian_field(w, h, &[(x, y, 1000.0), (nx, ny, 1000.0)], sigma, 50.0);
        let r = GROWTH_RIM_SEED_MASK_PER_FWHM * fwhm;
        let own = SeedMask::new(w, h, &[seed_at(x, y)], r);
        let both = SeedMask::new(w, h, &[seed_at(x, y), seed_at(nx, ny)], r);
        let b_lone = ring_sky(&lone, None, None, &own, w, h, x, y, fwhm)
            .unwrap()
            .mean;
        let b_masked = ring_sky(&pair, None, None, &both, w, h, x, y, fwhm)
            .unwrap()
            .mean;
        assert!(
            (b_masked - b_lone).abs() < 1e-9,
            "seeded neighbour: b {b_masked} vs {b_lone}"
        );
        let b_open = ring_sky(&pair, None, None, &own, w, h, x, y, fwhm)
            .unwrap()
            .mean;
        assert!(
            b_open - b_lone > 1.0,
            "unseeded neighbour: b {b_open} vs {b_lone}"
        );
    }

    /// R6: the growth curve needs the whole `12F` disc inside the plane — a star 52 px from an edge (its `8F` disc,
    /// 37.7 px, inside) is refused at every edge, one 57 px from it is measured.
    #[test]
    fn the_growth_curve_refuses_a_star_whose_12f_disc_leaves_the_plane() {
        let (w, h) = (160usize, 160usize);
        let sigma = 2.0;
        let fwhm = sigma * 2.354_820_045; // 12F = 56.5 px; the far edges are at 159
        let mut scratch = Vec::new();
        for (x, y, measured) in [
            (52.0, 80.0, false),
            (57.0, 80.0, true),
            (80.0, 52.0, false),
            (80.0, 57.0, true),
            (107.0, 80.0, false),
            (102.0, 80.0, true),
            (80.0, 107.0, false),
            (80.0, 102.0, true),
        ] {
            let data = gaussian_field(w, h, &[(x, y, 1000.0)], sigma, 50.0);
            let g = growth_curve(&data, None, None, w, h, x, y, fwhm, 50.0, &mut scratch);
            assert_eq!(g.is_some(), measured, "({x}, {y}): {g:?}");
        }
    }

    /// F-5 round 4: the caller's footprint holds the whole `12F` disc like the plane edge — one pixel outside the
    /// footprint 56 px from the centre (inside `12F` = 56.5 px) refuses the star, one 57 px from it does not, and the
    /// measured star's growth is that of the call without a footprint (the footprint is read, never summed).
    #[test]
    fn the_growth_curve_refuses_a_star_whose_12f_disc_leaves_the_footprint() {
        let (w, h) = (160usize, 160usize);
        let sigma = 2.0;
        let fwhm = sigma * 2.354_820_045; // 12F = 56.5 px
        let (x, y) = (80.0, 80.0);
        let data = gaussian_field(w, h, &[(x, y, 1000.0)], sigma, 50.0);
        let mut scratch = Vec::new();
        let bare = growth_curve(&data, None, None, w, h, x, y, fwhm, 50.0, &mut scratch).unwrap();
        for (px, measured) in [(136usize, false), (137, true)] {
            let mut footprint = vec![true; w * h];
            footprint[80 * w + px] = false;
            let g = growth_curve(
                &data,
                None,
                Some(&footprint),
                w,
                h,
                x,
                y,
                fwhm,
                50.0,
                &mut scratch,
            );
            assert_eq!(g.is_some(), measured, "outside at x = {px}: {g:?}");
            if let Some(g) = g {
                assert_eq!(g, bare, "the footprint changes no sum");
            }
        }
    }

    /// Task 10b (ruling B2): `ring_sky` reads exactly the pixels a plain scan of the plane finds in the ring — centres at
    /// `10F ≤ d ≤ 12F`, present (finite, unmasked, inside the footprint) and outside every seed's `3F` disc — summed in
    /// row-major order, so B_i is that scan's mean bit for bit (the inner circle it never visits is not in the ring);
    /// σ_i is their RMS about B_i; a star near a corner reads its partial ring; under 8 pixels there is none.
    #[test]
    fn ring_sky_is_the_plain_scan_of_the_ring_pixels() {
        use crate::test_support::add_noise;
        let (w, h) = (150usize, 130usize);
        let mut data = gaussian_field(w, h, &[(70.4, 61.7, 900.0), (101.0, 95.0, 700.0)], 1.6, 0.0);
        for v in data.iter_mut() {
            *v += 3000.0;
        }
        add_noise(&mut data, 12.0, 41);
        data[17 * w + 33] = f32::NAN;
        let mut mask = vec![true; w * h];
        mask[60 * w + 120] = false;
        let mut footprint = vec![true; w * h];
        footprint[100 * w + 30] = false;
        let seeds = [seed_at(70.4, 61.7), seed_at(101.0, 95.0)];
        for &(x, y, fwhm) in &[
            (70.4, 61.7, 4.1),
            (66.25, 58.5, 3.3),
            (8.6, 120.2, 2.7),
            (140.0, 4.0, 1.9),
        ] {
            let sm = SeedMask::new(w, h, &seeds, GROWTH_RIM_SEED_MASK_PER_FWHM * fwhm);
            let r_in2 = (GROWTH_RIM_INNER_PER_FWHM * fwhm).powi(2);
            let r_out2 = (GROWTH_RIM_OUTER_PER_FWHM * fwhm).powi(2);
            let mut picked: Vec<f64> = Vec::new();
            for py in 0..h {
                let dy2 = (py as f64 - y).powi(2);
                for px in 0..w {
                    let d2 = (px as f64 - x).powi(2) + dy2;
                    let i = py * w + px;
                    if d2 >= r_in2
                        && d2 <= r_out2
                        && !sm.covers(i)
                        && data[i].is_finite()
                        && mask[i]
                        && footprint[i]
                    {
                        picked.push(data[i] as f64);
                    }
                }
            }
            let got =
                ring_sky(&data, Some(&mask), Some(&footprint), &sm, w, h, x, y, fwhm).unwrap();
            assert_eq!(got.n as usize, picked.len(), "({x}, {y}) F {fwhm}");
            let mean = picked.iter().sum::<f64>() / picked.len() as f64;
            assert_eq!(
                got.mean, mean,
                "({x}, {y}) F {fwhm}: the scan's mean, bit for bit"
            );
            let rms = (picked.iter().map(|v| (v - mean).powi(2)).sum::<f64>()
                / picked.len() as f64)
                .sqrt();
            assert!(
                (got.sigma / rms - 1.0).abs() < 1e-9,
                "σ_i {} vs {rms}",
                got.sigma
            );
        }
        let none = SeedMask::new(w, h, &[], 0.0);
        assert_eq!(
            ring_sky(&data, None, None, &none, w, h, 70.0, 60.0, 0.1),
            None,
            "4 ring pixels: under 8"
        );
    }
}

/// F-6 (Task 11): the aperture SNR and the half-flux radius, on synthetic planes whose truth is analytic.
#[cfg(test)]
mod snr_hfr_tests {
    use super::*;
    use crate::star_measure::tests::median;
    use crate::star_measure::{
        fit_stars_at_beta, measure_plane_released, FitStarsOptions, ReleasedOptions, PixelNoise, SeedSpec,
        SnrNoise, ADU_SCALE,
    };
    use crate::test_support::{add_noise, gaussian_field, moffat_field, MoffatStar};

    /// The FWHM of a β = 4 Moffat of alpha 2.99 (the ring width the tests hand the fit, so the ring's pixel count is
    /// the same on every draw).
    fn f_true() -> f64 {
        2.0 * 2.99 * (2f64.powf(0.25) - 1.0).sqrt()
    }

    fn star(amp: f64) -> (MoffatStar, Seed) {
        let s = MoffatStar {
            x: 40.3,
            y: 39.7,
            amp,
            alpha_x: 2.99,
            alpha_y: 2.99,
            theta: 0.0,
        };
        let seed = Seed {
            x: s.x,
            y: s.y,
            peak: amp * ADU_SCALE as f64,
            flux: 1.0,
        };
        (s, seed)
    }

    fn scaled(v: &[f32]) -> Vec<f32> {
        v.iter().map(|x| x * ADU_SCALE).collect()
    }

    #[test]
    fn snr_matches_the_analytic_value_on_a_white_noise_star() {
        // sky 0.05, g 50000 e- per calibrated unit, read noise 0.0005: sigma_px = sqrt(0.05 / g + 0.0005^2) = 0.001118.
        // The analytic SNR on the star's own ring (R6: 10F..12F, 929 pixel centres at F = 2.6012, a count made by hand;
        // PA-11's annulus would give 168.03) and aperture (r_ap = 1.5 F = 3.902, 48 pixel centres): 178.97.
        let g = 50000.0;
        let (s, seed) = star(0.2);
        let clean = moffat_field(80, 80, &[s], 4.0, 0.05);
        let total = std::f64::consts::PI * 0.2 * 2.99 * 2.99 / 3.0;
        let sigma_px = (0.05 / g + 0.0005f64.powi(2)).sqrt();
        // the ring's pixel centres at 10F..12F about the exact centre, counted by hand
        let n_ring = (0..80usize)
            .flat_map(|y| (0..80usize).map(move |x| (x, y)))
            .filter(|&(x, y)| {
                let d = (x as f64 - s.x).hypot(y as f64 - s.y);
                d >= 10.0 * f_true() && d <= 12.0 * f_true()
            })
            .count();
        assert_eq!(n_ring, 929);
        let (n_ap, n_ring) = (48.0, n_ring as f64);
        let r_ap = 1.5 * f_true();
        let s_ap = total * (1.0 - (1.0 + (r_ap / 2.99).powi(2)).powi(-3));
        let analytic =
            s_ap / (s_ap / g + n_ap * sigma_px * sigma_px * (1.0 + n_ap / n_ring)).sqrt();
        assert!(
            (analytic - 178.97).abs() < 0.05,
            "the hand value {analytic}"
        );
        let opts = FitStarsOptions {
            gain_e_per_working_adu: Some(g / ADU_SCALE as f64),
            ring_fwhm: Some(f_true()),
            ..Default::default()
        };
        let mut snrs = Vec::new();
        for k in 0..20 {
            let mut noisy = clean.clone();
            add_noise(&mut noisy, sigma_px as f32, k);
            let data = scaled(&noisy);
            let out = fit_stars_at_beta(&data, 80, 80, &[seed], 4.0, &opts, None);
            assert_eq!(out.fits.len(), 1, "draw {k}");
            let f = out.fits[0];
            assert!(
                f.sky_ring_n.abs_diff(929) <= 4,
                "the ring's pixel count (929 about the exact centre, hand count), draw {k}: {}",
                f.sky_ring_n
            );
            let (snr, terms) = star_snr(
                &data,
                80,
                80,
                &f,
                opts.gain_e_per_working_adu,
                None,
                &ApertureNoise::WHITE,
            );
            assert_eq!(snr, f.snr, "the fit carries the same value");
            // 48 pixel centres at the exact centre and width; the fit's own centre and FWHM move one by a pixel
            assert!(terms.n_ap.abs_diff(48) <= 1, "draw {k}: {}", terms.n_ap);
            assert!(terms.shot_term && terms.kappa == 1.0 && terms.shot_spread == 1.0);
            snrs.push(f.snr);
        }
        let med = median(snrs.iter().cloned());
        assert!(
            (med / analytic - 1.0).abs() < 0.02,
            "snr {med} vs analytic {analytic}"
        );
    }

    #[test]
    fn snr_without_gain_omits_the_shot_term_and_says_so() {
        let (s, seed) = star(0.2);
        let mut clean = moffat_field(80, 80, &[s], 4.0, 0.05);
        add_noise(&mut clean, 0.002, 5);
        let data = scaled(&clean);
        let with = fit_stars_at_beta(
            &data,
            80,
            80,
            &[seed],
            4.0,
            &FitStarsOptions {
                gain_e_per_working_adu: Some(1.0),
                ..Default::default()
            },
            None,
        );
        let without = fit_stars_at_beta(
            &data,
            80,
            80,
            &[seed],
            4.0,
            &FitStarsOptions::default(),
            None,
        );
        assert!(with.fits[0].snr.is_finite() && without.fits[0].snr.is_finite());
        assert!(without.fits[0].snr > with.fits[0].snr);
        let (_, terms) = star_snr(
            &data,
            80,
            80,
            &without.fits[0],
            None,
            None,
            &ApertureNoise::WHITE,
        );
        assert!(!terms.shot_term);
        let (_, terms) = star_snr(
            &data,
            80,
            80,
            &with.fits[0],
            Some(1.0),
            None,
            &ApertureNoise::WHITE,
        );
        assert!(terms.shot_term);
        // a gain that is not a positive number is no gain
        let (snr, terms) = star_snr(
            &data,
            80,
            80,
            &with.fits[0],
            Some(f64::NAN),
            None,
            &ApertureNoise::WHITE,
        );
        assert!(!terms.shot_term && snr == without.fits[0].snr);
    }

    #[test]
    fn edge_star_snr_reads_the_stars_own_ring() {
        // a star 10 px from the border (a closer one is refused `outsideImage` by its fit region) with a NaN wedge beside
        // it: its ring holds what the plane gives it - the border and the wedge cut it - and the SNR reads exactly those
        // pixels' sigma and count
        let s = MoffatStar {
            x: 10.0,
            y: 40.0,
            amp: 0.3,
            alpha_x: 2.99,
            alpha_y: 2.99,
            theta: 0.0,
        };
        let mut data = moffat_field(80, 80, &[s], 4.0, 0.05);
        add_noise(&mut data, 0.002, 3);
        for y in 50..80 {
            for x in 0..20 {
                data[y * 80 + x] = f32::NAN;
            }
        }
        let data = scaled(&data);
        let seed = Seed {
            x: 10.0,
            y: 40.0,
            peak: 0.3 * ADU_SCALE as f64,
            flux: 1.0,
        };
        let opts = FitStarsOptions {
            ring_fwhm: Some(f_true()),
            ..Default::default()
        };
        let out = fit_stars_at_beta(&data, 80, 80, &[seed], 4.0, &opts, None);
        assert_eq!(out.fits.len(), 1, "the edge star fits: {:?}", out.refused);
        let f = out.fits[0];
        let (snr, terms) = star_snr(&data, 80, 80, &f, None, None, &ApertureNoise::WHITE);
        assert!(snr.is_finite() && snr > 0.0, "{snr}");
        assert_eq!(terms.sigma_sky, f.sky_ring_sigma);
        assert_eq!(terms.n_sky, f.sky_ring_n);
        assert!(
            f64::from(terms.n_sky) < 0.6 * 929.0,
            "the border and the wedge cut the ring: {}",
            terms.n_sky
        );
        assert!(terms.n_sky >= ANNULUS_MIN_PIXELS as u32);
    }

    #[test]
    fn snr_and_hfr_are_nan_and_counted_when_the_ring_is_missing() {
        // only the star's own 10F..12F ring (0.5 px wider on each side) is absent: the star itself fits, and the SNR
        // and the HFR alone have no sky to read. The open run reads both, so the test cannot pass on zero fits.
        let (s, seed) = star(0.2);
        // an unseeded brighter star sets the plane's range: a lone star would be flagged saturated by F-3's amplitude
        // clause (its fitted amplitude tops the plane max less the sky), leave the frame statistic empty and the plane
        // without a ring width (R11-5)
        let range = MoffatStar {
            x: 100.0,
            y: 40.0,
            amp: 0.45,
            ..s
        };
        let mut data = moffat_field(120, 80, &[s, range], 4.0, 0.05);
        add_noise(&mut data, 0.002, 9);
        let opts = |mask: Option<Vec<bool>>| ReleasedOptions {
            seeds: SeedSpec::Given(vec![seed]),
            mask,
            pixel_noise: PixelNoise::White,
            ..Default::default()
        };
        let open = measure_plane_released(&data, 120, 80, &opts(None), None);
        assert_eq!(open.stars.len(), 1);
        assert!(open.stars[0].snr.is_finite(), "snr {}", open.stars[0].snr);
        assert!(open.stars[0].hfr.is_finite(), "hfr {}", open.stars[0].hfr);
        assert_eq!(open.snr_missing, 0);
        assert!(open.frame.snr_median.is_some() && open.frame.hfr_median.is_some());
        let big_f = open.frame.fwhm_px.expect("the frame FWHM");
        let f = open.stars[0];
        let (lo, hi) = (10.0 * big_f - 0.5, 12.0 * big_f + 0.5);
        let mask: Vec<bool> = (0..120 * 80)
            .map(|i| {
                let d = ((i % 120) as f64 - f.x).hypot((i / 120) as f64 - f.y);
                d < lo || d > hi
            })
            .collect();
        let m = measure_plane_released(&data, 120, 80, &opts(Some(mask)), None);
        assert_eq!(m.stars.len(), 1, "the star itself is unmasked and fits");
        assert!(m.stars[0].snr.is_nan() && m.stars[0].hfr.is_nan());
        assert_eq!(m.snr_missing, 1);
        assert!(m.frame.snr_median.is_none() && m.frame.hfr_median.is_none());
        assert_eq!(m.snr_noise, SnrNoise::White);
    }

    /// Six isolated Gaussian stars (sigma 2, phase (0.3, 0.7)) fitted at beta 100: `c` is measured on six stars and
    /// `signal` is the total flux, so the HFR is the Gaussian's half-flux radius up to the pixel grid.
    fn gaussian_stars() -> (Vec<f32>, crate::star_measure::FitOutcome) {
        let sigma = 2.0;
        let stars: Vec<(f64, f64, f64)> = (0..6)
            .map(|i| {
                (
                    60.3 + (i % 3) as f64 * 60.0,
                    59.7 + (i / 3) as f64 * 60.0,
                    0.3,
                )
            })
            .collect();
        // an unseeded brighter star sets the plane's range (the clip screen), outside every seeded star's 12F disc
        let mut rendered = stars.clone();
        rendered.push((120.0, 290.0, 0.45));
        let g = gaussian_field(240, 330, &rendered, sigma, 0.0);
        let data = scaled(&g);
        let seeds: Vec<Seed> = stars
            .iter()
            .map(|&(x, y, p)| Seed {
                x,
                y,
                peak: p,
                flux: 1.0,
            })
            .collect();
        let out = fit_stars_at_beta(
            &data,
            240,
            330,
            &seeds,
            100.0,
            &FitStarsOptions::default(),
            None,
        );
        (data, out)
    }

    #[test]
    fn hfr_of_a_gaussian_is_the_half_flux_radius() {
        // six isolated stars, so the aperture correction is measured (>= 5 qualify, Task 10) and `signal` is the total
        // flux; one star would leave c = 1 and signal = 0.898 * total, the HFR 9 % low (computed). The phase (0.3, 0.7)
        // matters: this interpolated discrete HFR moves with the sub-pixel phase (sigma 2: up to +-8 % over a 0.1-px
        // phase grid, computed); at this phase it reads +0.2 % with c measured.
        let (_, out) = gaussian_stars();
        assert!(
            out.aperture_correction.is_some(),
            "c is measured on six isolated stars"
        );
        let want = 1.177_41 * 2.0; // the Gaussian's half-flux radius sqrt(2 ln 2) sigma
        assert_eq!(out.fits.len(), 6);
        let ring = out.ring_fwhm.expect("a ring width");
        for f in &out.fits {
            assert!((f.hfr / want - 1.0).abs() < 0.03, "hfr {} vs {want}", f.hfr);
            assert!(f.hfr <= 5.0 * ring, "HFR is at most 5F by construction");
        }
    }

    /// The pre-Task-13b-1a `hfr` (a full stable sort of the circle's pixels), verbatim, as the oracle of
    /// `hfr_is_bit_equal_to_the_full_sort`.
    fn hfr_reference(
        data: &[f32],
        w: usize,
        h: usize,
        f: &StarFit,
        ring_fwhm: f64,
        mask: Option<&[bool]>,
    ) -> f64 {
        let r = GROWTH_RADIUS_PER_FWHM * ring_fwhm;
        let target = 0.5 * f.signal;
        if !(f.sky_ring.is_finite()
            && f.x.is_finite()
            && f.y.is_finite()
            && r.is_finite()
            && r > 0.0
            && target.is_finite()
            && target > 0.0
            && w > 0
            && h > 0)
        {
            return f64::NAN;
        }
        let r2 = r * r;
        let (y0, y1) = (
            (f.y - r).ceil().max(0.0),
            (f.y + r).floor().min((h - 1) as f64),
        );
        let (x0, x1) = (
            (f.x - r).ceil().max(0.0),
            (f.x + r).floor().min((w - 1) as f64),
        );
        if y1 < y0 || x1 < x0 {
            return f64::NAN;
        }
        let mut px: Vec<(f64, f64)> = Vec::new();
        for py in y0 as usize..=y1 as usize {
            let dy2 = (py as f64 - f.y).powi(2);
            for pxl in x0 as usize..=x1 as usize {
                let d2 = (pxl as f64 - f.x).powi(2) + dy2;
                let i = py * w + pxl;
                if d2 <= r2 && data[i].is_finite() && mask.map_or(true, |m| m[i]) {
                    px.push((d2, data[i] as f64 - f.sky_ring));
                }
            }
        }
        px.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut cum = 0.0f64;
        for (k, &(d2, v)) in px.iter().enumerate() {
            let before = cum;
            cum += v;
            if cum >= target {
                if k == 0 {
                    return d2.sqrt();
                }
                let frac = if v != 0.0 { (target - before) / v } else { 0.0 };
                let d_prev = px[k - 1].0.sqrt();
                return d_prev + frac * (d2.sqrt() - d_prev);
            }
        }
        f64::NAN
    }

    /// Task 13b 1a: the lazily ordered `hfr` returns the full-sort value to the bit, across signals that reach half
    /// within the first chunk, in later chunks and never, with a masked and a NaN-holed plane and edge stars.
    #[test]
    fn hfr_is_bit_equal_to_the_full_sort() {
        let (data, out) = gaussian_stars();
        let ring = out.ring_fwhm.expect("a ring width");
        let (w, h) = (240usize, 330usize);
        let mask: Vec<bool> = (0..w * h).map(|i| i % 7 != 3).collect();
        let mut holed = data.clone();
        for i in (0..w * h).step_by(11) {
            holed[i] = f32::NAN;
        }
        let mut checked = 0;
        for base in &out.fits {
            for (dx, dy) in [(0.0, 0.0), (-base.x + 3.0, 0.0), (0.0, -base.y + 2.5)] {
                let mut f = *base;
                f.x += dx;
                f.y += dy;
                for scale in [0.002, 0.05, 0.3, 0.6, 1.0, 1.4, 2.2, 6.0] {
                    f.signal = base.signal * scale;
                    for r in [ring, 0.4 * ring, 1.7 * ring] {
                        for (d, m) in [(&data, None), (&data, Some(&mask[..])), (&holed, None)] {
                            let (a, b) = (hfr(d, w, h, &f, r, m), hfr_reference(d, w, h, &f, r, m));
                            assert_eq!(a.to_bits(), b.to_bits(), "scale {scale} r {r}: {a} vs {b}");
                            checked += 1;
                        }
                    }
                }
            }
        }
        assert!(checked > 500);
    }

    /// Plan D D2c: the first ordering round selects among the pixels within 4.5 px of the star when they hold a round's worth
    /// (48), and among all otherwise; both are the full sort's value to the bit. A mask that removes every other pixel of that
    /// disc (about 32 left) forces the second kind on whole discs of plenty pixels; a mask that removes only a sixth leaves the
    /// first.
    #[test]
    fn hfr_is_bit_equal_to_the_full_sort_whichever_pixels_the_first_round_selects_among() {
        let (data, out) = gaussian_stars();
        let ring = out.ring_fwhm.expect("a ring width");
        let (w, h) = (240usize, 330usize);
        let near_sparse = |f: &StarFit| -> Vec<bool> {
            (0..w * h)
                .map(|i| {
                    let (x, y) = ((i % w) as f64, (i / w) as f64);
                    let d2 = (x - f.x).powi(2) + (y - f.y).powi(2);
                    !(d2 <= 20.25 && (i % w + i / w) % 2 == 1)
                })
                .collect()
        };
        let near_thin = |f: &StarFit| -> Vec<bool> {
            (0..w * h)
                .map(|i| {
                    let (x, y) = ((i % w) as f64, (i / w) as f64);
                    let d2 = (x - f.x).powi(2) + (y - f.y).powi(2);
                    !(d2 <= 20.25 && (i % w + i / w) % 6 == 1)
                })
                .collect()
        };
        let mut checked = 0;
        for f in &out.fits {
            for mask in [near_sparse(f), near_thin(f)] {
                for scale in [0.002, 0.05, 0.3, 0.6, 1.0, 1.4, 2.2, 6.0] {
                    let mut g = *f;
                    g.signal = f.signal * scale;
                    for r in [0.4 * ring, ring, 1.7 * ring] {
                        let (a, b) = (
                            hfr(&data, w, h, &g, r, Some(&mask)),
                            hfr_reference(&data, w, h, &g, r, Some(&mask)),
                        );
                        assert_eq!(a.to_bits(), b.to_bits(), "scale {scale} r {r}: {a} vs {b}");
                        checked += 1;
                    }
                }
            }
        }
        assert!(checked > 250);
    }

    #[test]
    fn hfr_is_nan_when_the_5f_circle_holds_less_than_half_the_signal() {
        let (data, out) = gaussian_stars();
        let ring = out.ring_fwhm.expect("a ring width");
        let mut f = out.fits[0];
        assert!(hfr(&data, 240, 330, &f, ring, None).is_finite());
        f.signal *= 2.5; // half of 2.5 x the flux is more than the circle holds
        assert!(hfr(&data, 240, 330, &f, ring, None).is_nan());
        f.signal = out.fits[0].signal;
        f.sky_ring = f64::NAN; // no ring sky
        assert!(hfr(&data, 240, 330, &f, ring, None).is_nan());
        assert!(
            hfr(&data, 240, 330, &out.fits[0], f64::NAN, None).is_nan(),
            "no ring width"
        );
    }

    /// Plan D D2c (PD-30): the 3 F aperture sum, independently: every lattice point within `3 * ring_fwhm` of the fit's
    /// centre, tested over a box that reaches past the plane (no clipping, no bounding-box shortcut), summed row-major as
    /// `v - B_i`. NaN where a point of the disc lies outside the plane or holds an absent pixel, where there is no ring
    /// sky or no pixel.
    fn ap_sum_reference(
        data: &[f32],
        w: usize,
        h: usize,
        f: &StarFit,
        ring_fwhm: f64,
        mask: Option<&[bool]>,
    ) -> f64 {
        let r = 3.0 * ring_fwhm;
        if !(f.sky_ring.is_finite()
            && f.x.is_finite()
            && f.y.is_finite()
            && r.is_finite()
            && r > 0.0)
        {
            return f64::NAN;
        }
        let (mut sum, mut n) = (0.0f64, 0usize);
        for py in (f.y - r).floor() as i64 - 1..=(f.y + r).ceil() as i64 + 1 {
            for px in (f.x - r).floor() as i64 - 1..=(f.x + r).ceil() as i64 + 1 {
                let d2 = (px as f64 - f.x).powi(2) + (py as f64 - f.y).powi(2);
                if d2 > r * r {
                    continue;
                }
                if px < 0 || py < 0 || px >= w as i64 || py >= h as i64 {
                    return f64::NAN;
                }
                let i = py as usize * w + px as usize;
                if !(data[i].is_finite() && mask.map_or(true, |m| m[i])) {
                    return f64::NAN;
                }
                sum += data[i] as f64 - f.sky_ring;
                n += 1;
            }
        }
        if n == 0 {
            f64::NAN
        } else {
            sum
        }
    }

    /// Plan D D2c (PD-30): the scan's `ap_sum` is the 3 F disc sum of the star's ring sky, to the bit, and its `hfr` is
    /// `hfr()`'s, across the conditions of `hfr_is_bit_equal_to_the_full_sort` (edge stars, a masked plane, a NaN-holed
    /// plane, rings of 0.4 / 1 / 1.7 times the plane's): finite where the disc is whole and present, NaN where it leaves
    /// the plane or holds an absent pixel. The sum reads neither `signal` (its scale) nor the ring width but through the radius.
    #[test]
    fn the_scan_returns_the_3f_disc_sum_to_the_bit() {
        let (data, out) = gaussian_stars();
        let ring = out.ring_fwhm.expect("a ring width");
        let (w, h) = (240usize, 330usize);
        let mask: Vec<bool> = (0..w * h).map(|i| i % 7 != 3).collect();
        let mut holed = data.clone();
        for i in (0..w * h).step_by(11) {
            holed[i] = f32::NAN;
        }
        // One absent pixel 5 px from each star: inside 3 F (about 14 px), nowhere else.
        let one: Vec<bool> = {
            let mut m = vec![true; w * h];
            for f in &out.fits {
                m[(f.y.round() as usize) * w + f.x.round() as usize + 5] = false;
            }
            m
        };
        let (mut finite, mut nan) = (0usize, 0usize);
        for base in &out.fits {
            for (dx, dy) in [
                (0.0, 0.0),
                (-base.x + 3.0, 0.0),
                (0.0, -base.y + 2.5),
                (w as f64 - base.x - 4.0, 0.0),
                (0.0, h as f64 - base.y - 1.2),
            ] {
                let mut f = *base;
                f.x += dx;
                f.y += dy;
                for scale in [0.05, 1.0, 6.0] {
                    f.signal = base.signal * scale;
                    for r in [ring, 0.4 * ring, 1.7 * ring] {
                        for (d, m) in [
                            (&data, None),
                            (&data, Some(&mask[..])),
                            (&holed, None),
                            (&data, Some(&one[..])),
                        ] {
                            let got = hfr_scan(d, w, h, &f, r, m);
                            let want = ap_sum_reference(d, w, h, &f, r, m);
                            assert_eq!(
                                got.ap_sum.to_bits(),
                                want.to_bits(),
                                "dx {dx} dy {dy} scale {scale} r {r}: {} vs {want}",
                                got.ap_sum
                            );
                            assert_eq!(got.hfr.to_bits(), hfr(d, w, h, &f, r, m).to_bits());
                            if want.is_finite() {
                                finite += 1;
                            } else {
                                nan += 1;
                            }
                        }
                    }
                }
            }
        }
        assert!(finite > 40 && nan > 100, "finite {finite}, nan {nan}");
    }

    /// Plan D D2c (PD-30): a noiseless Gaussian star (sigma 2, 7 sigma inside 3 F) carries its whole flux in the 3 F disc:
    /// the sum is `signal` (c measured on six stars), and it does not move when `signal` does (the scan reads the pixels).
    #[test]
    fn the_3f_sum_of_a_synthetic_star_is_its_flux_and_does_not_read_signal() {
        let (data, out) = gaussian_stars();
        let ring = out.ring_fwhm.expect("a ring width");
        assert_eq!(out.fits.len(), 6);
        for f in &out.fits {
            let s = hfr_scan(&data, 240, 330, f, ring, None);
            assert!(s.ap_sum.is_finite(), "{s:?}");
            assert!(
                (s.ap_sum / f.signal - 1.0).abs() < 0.02,
                "S {} vs signal {}",
                s.ap_sum,
                f.signal
            );
            let mut g = *f;
            g.signal *= 3.0;
            assert_eq!(
                hfr_scan(&data, 240, 330, &g, ring, None).ap_sum.to_bits(),
                s.ap_sum.to_bits()
            );
        }
    }

    /// Plan D D2c (PD-30): the sum is whole or it is NaN. A star within 3 F of the edge, a masked pixel and a NaN pixel inside
    /// the 3 F disc each give NaN; an absent pixel between 3 F and 5 F, where the HFR scan still reads, does not; no ring
    /// sky gives NaN; a non-positive signal leaves the HFR NaN and the sum alone.
    #[test]
    fn the_3f_sum_is_nan_unless_the_whole_disc_is_there() {
        let (data, out) = gaussian_stars();
        let ring = out.ring_fwhm.expect("a ring width");
        let (w, h) = (240usize, 330usize);
        let f = out.fits[0];
        let whole = hfr_scan(&data, w, h, &f, ring, None).ap_sum;
        assert!(whole.is_finite());
        // The disc leaves the plane: 3 F is about 14 px, the star is moved to 9 px from the left edge, and to 9 from the top.
        for (dx, dy) in [(9.0 - f.x, 0.0), (0.0, 9.0 - f.y)] {
            let g = StarFit {
                x: f.x + dx,
                y: f.y + dy,
                ..f
            };
            assert!(
                hfr_scan(&data, w, h, &g, ring, None).ap_sum.is_nan(),
                "{dx} {dy}"
            );
        }
        // ... and 2 px beyond 3 F of the edge it does not.
        let g = StarFit {
            x: 3.0 * ring + 2.0,
            ..f
        };
        assert!(hfr_scan(&data, w, h, &g, ring, None).ap_sum.is_finite());
        // One masked pixel inside 3 F, one outside it (4 F): only the first takes the sum.
        let at = |dx: i64| (f.y.round() as usize) * w + (f.x.round() as i64 + dx) as usize;
        let mut mask = vec![true; w * h];
        mask[at((3.8 * ring) as i64)] = false;
        let outside = hfr_scan(&data, w, h, &f, ring, Some(&mask));
        assert_eq!(
            outside.ap_sum.to_bits(),
            whole.to_bits(),
            "an absent pixel past 3 F is not in the sum"
        );
        assert_eq!(
            outside.hfr.to_bits(),
            hfr(&data, w, h, &f, ring, None).to_bits()
        );
        mask[at(5)] = false;
        assert!(hfr_scan(&data, w, h, &f, ring, Some(&mask)).ap_sum.is_nan());
        let mut holed = data.clone();
        holed[at(-4)] = f32::NAN;
        assert!(hfr_scan(&holed, w, h, &f, ring, None).ap_sum.is_nan());
        // No ring sky: NaN. A signal that is not positive: no HFR, the sum stands.
        let g = StarFit {
            sky_ring: f64::NAN,
            ..f
        };
        let s = hfr_scan(&data, w, h, &g, ring, None);
        assert!(s.ap_sum.is_nan() && s.hfr.is_nan());
        let g = StarFit { signal: -1.0, ..f };
        let s = hfr_scan(&data, w, h, &g, ring, None);
        assert!(s.hfr.is_nan());
        assert_eq!(s.ap_sum.to_bits(), whole.to_bits());
        // No ring width: nothing.
        assert!(hfr_scan(&data, w, h, &f, f64::NAN, None).ap_sum.is_nan());
    }

    /// 512 x 512 white noise smoothed by the separable [1, 2, 1] / 4 (a correlated plane: lag-1 rho 2/3 per axis, lag-2
    /// 1/6) and one star, measured with the seed given and the noise stated mixed.
    fn smoothed_plane() -> (Vec<f32>, Seed) {
        let n = 512usize;
        let mut noise = vec![0.0f32; n * n];
        add_noise(&mut noise, 0.004, 21);
        let at = |x: i64, y: i64| {
            noise[y.clamp(0, n as i64 - 1) as usize * n + x.clamp(0, n as i64 - 1) as usize]
        };
        let k = [0.25f32, 0.5, 0.25];
        let mut rows = vec![0.0f32; n * n];
        for y in 0..n as i64 {
            for x in 0..n as i64 {
                rows[y as usize * n + x as usize] =
                    (0..3).map(|j| k[j] * at(x + j as i64 - 1, y)).sum();
            }
        }
        let at2 = |x: i64, y: i64| {
            rows[y.clamp(0, n as i64 - 1) as usize * n + x.clamp(0, n as i64 - 1) as usize]
        };
        let mut sm = vec![0.0f32; n * n];
        for y in 0..n as i64 {
            for x in 0..n as i64 {
                sm[y as usize * n + x as usize] =
                    (0..3).map(|j| k[j] * at2(x, y + j as i64 - 1)).sum();
            }
        }
        let s = MoffatStar {
            x: 256.3,
            y: 255.7,
            amp: 0.3,
            alpha_x: 2.99,
            alpha_y: 2.99,
            theta: 0.0,
        };
        // an unseeded brighter star sets the plane's range (R11-5: a lone star flags itself saturated)
        let range = MoffatStar {
            x: 100.0,
            y: 100.0,
            amp: 0.6,
            ..s
        };
        let sky = moffat_field(n, n, &[s, range], 4.0, 0.05);
        // the native (unit-domain) plane: `measure_plane_released` scales it by `ADU_SCALE` itself
        let data: Vec<f32> = sky.iter().zip(&sm).map(|(a, b)| a + b).collect();
        (
            data,
            Seed {
                x: s.x,
                y: s.y,
                peak: 0.3 * ADU_SCALE as f64,
                flux: 1.0,
            },
        )
    }

    #[test]
    fn snr_on_a_mixed_plane_reads_the_aperture_correlation() {
        let (native, seed) = smoothed_plane();
        let data = scaled(&native); // the working-unit plane the fits and the aperture read
        let n = 512usize;
        let pm = measure_plane_released(
            &native,
            n,
            n,
            &ReleasedOptions {
                seeds: SeedSpec::Given(vec![seed]),
                pixel_noise: PixelNoise::Mixed,
                ..Default::default()
            },
            None,
        );
        assert_eq!(
            pm.snr_noise,
            SnrNoise::Read,
            "the correlation is read once for a given-seed mixed plane"
        );
        assert_eq!(pm.stars.len(), 1);
        let f = pm.stars[0];
        // the same plane through a white aperture: the ratio is sqrt(kappa) of the star's own aperture
        let (white, wt) = star_snr(&data, n, n, &f, None, None, &ApertureNoise::WHITE);
        assert_eq!(wt.kappa, 1.0);
        assert_eq!(wt.shot_spread, 1.0);
        let (mixed, mt) = (f.snr, {
            let rho = crate::star_measure::seeds::read_noise_correlation(
                &data,
                n,
                n,
                None,
                &crate::star_measure::domain::background_mesh(&data, n, n, None, true),
            )
            .expect("the read")
            .rho();
            star_snr(
                &data,
                n,
                n,
                &f,
                None,
                None,
                &ApertureNoise {
                    rho: Some(rho),
                    shot_spread: 1.0,
                },
            )
            .1
        });
        assert!(
            (white / mixed - mt.kappa.sqrt()).abs() < 1e-9 * mt.kappa.sqrt(),
            "{white} / {mixed} vs {}",
            mt.kappa
        );
        // kappa analytic over the star's aperture pixels: rho(dx, dy) = r(dx) r(dy), r = 1, 2/3, 1/6
        let r = |d: i64| match d.abs() {
            0 => 1.0,
            1 => 2.0 / 3.0,
            2 => 1.0 / 6.0,
            _ => 0.0,
        };
        let r_ap = (1.5 * f.fwhm()).max(3.0);
        let mut pix = Vec::new();
        for y in 0..n as i64 {
            for x in 0..n as i64 {
                if ((x as f64 - f.x).powi(2) + (y as f64 - f.y).powi(2)) <= r_ap * r_ap
                    && (x - 256).abs() < 8
                    && (y - 256).abs() < 8
                {
                    pix.push((x, y));
                }
            }
        }
        let mut analytic = 0.0;
        for &(x, y) in &pix {
            for &(x2, y2) in &pix {
                analytic += r(x - x2) * r(y - y2);
            }
        }
        analytic /= pix.len() as f64;
        assert_eq!(pix.len(), mt.n_ap);
        assert!(analytic > 4.5 && analytic < 7.2, "{analytic}");
        assert!(
            (mt.kappa / analytic - 1.0).abs() < 0.03,
            "kappa read {} vs analytic {analytic}",
            mt.kappa
        );
    }
}

/// Plan B B4 (PB-12', PB-13'): the point-source screen and the SNR-floored sample of the aperture correction `c`, on
/// synthetic planes whose stars (Moffat β 4, α 5: FWHM 4.35 px) sit on a 100-px lattice, far enough apart that every
/// star is isolated and its `12F` disc lies inside the plane.
#[cfg(test)]
mod b4_tests {
    use super::*;
    use crate::star_measure::tests::seeds_of;
    use crate::star_measure::{
        cross_plane_flags, finish_plane, measure_plane_released, point_like_sibling_seeds, prepare_plane,
        sibling_seeds, BetaSource, ReleasedOptions, ReleasedMeasurement, PsfModel, SeedSpec,
    };
    use crate::test_support::{add_noise, moffat_field, MoffatStar};

    const PITCH: f64 = 100.0;
    const MARGIN: f64 = 80.0;
    const SIGMA: f32 = 0.002;

    fn star(x: f64, y: f64, amp: f64) -> MoffatStar {
        MoffatStar {
            x,
            y,
            amp,
            alpha_x: 5.0,
            alpha_y: 5.0,
            theta: 0.0,
        }
    }

    /// Lattice node `(i, j)`, the sub-pixel offset varying from node to node.
    fn node(i: usize, j: usize) -> (f64, f64) {
        (
            MARGIN + i as f64 * PITCH + 0.13 * ((i + 2 * j) % 5) as f64,
            MARGIN + j as f64 * PITCH + 0.21 * ((2 * i + j) % 4) as f64,
        )
    }

    fn size(cols: usize, rows: usize) -> (usize, usize) {
        (
            (2.0 * MARGIN + (cols - 1) as f64 * PITCH) as usize + 1,
            (2.0 * MARGIN + (rows - 1) as f64 * PITCH) as usize + 1,
        )
    }

    /// The first `n` nodes of a `cols`-wide lattice, row by row.
    fn lattice(cols: usize, n: usize) -> Vec<(f64, f64)> {
        (0..n).map(|k| node(k % cols, k / cols)).collect()
    }

    /// Hot pixels between horizontally adjacent nodes of a 8-wide lattice: 50 px from every star.
    fn hot_pixels(n: usize) -> Vec<(f64, f64)> {
        (0..n)
            .map(|k| {
                let (a, b) = (node(k % 7, k / 7), node(k % 7 + 1, k / 7));
                (0.5 * (a.0 + b.0), a.1)
            })
            .collect()
    }

    /// `stars` plus one unseeded star 1.5x the brightest at `range_at` (it sets the plane's clip range: F-3's verdict
    /// flags a fit above it), on sky 0.05 with Gaussian noise `SIGMA`.
    fn render(
        w: usize,
        h: usize,
        stars: &[MoffatStar],
        range_at: (f64, f64),
        noise_seed: u64,
    ) -> Vec<f32> {
        let mut field = stars.to_vec();
        field.push(star(range_at.0, range_at.1, 0.45));
        let mut data = moffat_field(w, h, &field, 4.0, 0.05);
        add_noise(&mut data, SIGMA, noise_seed);
        data
    }

    /// Adds `f(r)` at every pixel within `reach` px of `(x, y)`.
    fn add_radial(
        data: &mut [f32],
        w: usize,
        h: usize,
        (x, y): (f64, f64),
        reach: f64,
        f: impl Fn(f64) -> f64,
    ) {
        for py in (y - reach).ceil().max(0.0) as usize..=((y + reach).floor() as usize).min(h - 1) {
            for px in
                (x - reach).ceil().max(0.0) as usize..=((x + reach).floor() as usize).min(w - 1)
            {
                let r = (px as f64 - x).hypot(py as f64 - y);
                if r <= reach {
                    data[py * w + px] += f(r) as f32;
                }
            }
        }
    }

    /// A hot pixel the debayer spread over its neighbours: a Gaussian of sigma 0.65 px (FWHM 1.5 px).
    fn add_hot_pixel(data: &mut [f32], w: usize, h: usize, at: (f64, f64), amp: f64) {
        add_radial(data, w, h, at, 4.0, |r| {
            amp * (-r * r / (2.0 * 0.65 * 0.65)).exp()
        });
    }

    /// Light the fit's stamp does not hold and the star's far ring does not see: a Gaussian annulus (radius 14 px,
    /// sigma 3 px) of peak `amp`, inside the growth aperture's 5F. It lifts `growth / model` of a faint star by an
    /// additive amount, as the faint end of a real plane is lifted.
    fn add_annulus(data: &mut [f32], w: usize, h: usize, at: (f64, f64), amp: f64) {
        add_radial(data, w, h, at, 26.0, |r| {
            amp * (-(r - 14.0) * (r - 14.0) / (2.0 * 9.0)).exp()
        });
    }

    fn opts(seeds: Vec<Seed>, colour: bool) -> ReleasedOptions {
        ReleasedOptions {
            seeds: SeedSpec::Given(seeds),
            psf_model: PsfModel::Fixed(4.0),
            colour,
            ..Default::default()
        }
    }

    fn hot_seeds(at: &[(f64, f64)], amp: f64) -> Vec<Seed> {
        at.iter()
            .map(|&(x, y)| Seed {
                x,
                y,
                peak: amp,
                flux: 1.0,
            })
            .collect()
    }

    fn measure_one(w: usize, h: usize, data: &[f32], seeds: Vec<Seed>) -> ReleasedMeasurement {
        measure_plane_released(data, w, h, &opts(seeds, false), None)
    }

    /// One image of three planes through the stacking halves, as the adapter runs them: every plane prepared, the
    /// cross-plane rule, each plane's siblings' seeds, every plane finished. No seed is flagged extended.
    fn measure_three(
        w: usize,
        h: usize,
        planes: &[Vec<f32>],
        seeds: &[Vec<Seed>],
    ) -> Vec<ReleasedMeasurement> {
        let o: Vec<ReleasedOptions> = seeds.iter().map(|s| opts(s.clone(), true)).collect();
        measure_three_opts(w, h, planes, &o)
    }

    /// [`measure_three`] on options the caller built (the knot flags, the PSF model); each plane's list of point-like
    /// siblings is gathered beside the other, as the adapter gathers them.
    fn measure_three_opts(
        w: usize,
        h: usize,
        planes: &[Vec<f32>],
        o: &[ReleasedOptions],
    ) -> Vec<ReleasedMeasurement> {
        let mut preps: Vec<_> = planes
            .iter()
            .zip(o)
            .map(|(p, o)| prepare_plane(p, w, h, o, None))
            .collect();
        cross_plane_flags(&mut preps);
        let siblings = sibling_seeds(&preps);
        let refs: Vec<&ReleasedOptions> = o.iter().collect();
        let point_like = point_like_sibling_seeds(&preps, &refs);
        planes
            .iter()
            .zip(o)
            .zip(preps)
            .zip(siblings.iter().zip(&point_like))
            .map(|(((p, o), prep), (sib, point))| {
                finish_plane(p, w, h, o, prep, sib.as_deref(), point.as_deref(), None)
            })
            .collect()
    }

    /// 40 stars on every plane of an 8 x 5 lattice and 30 hot pixels on plane 0 alone, the planes `(clean, spiked)`.
    fn three_planes(spiked: bool) -> (usize, usize, Vec<Vec<f32>>, Vec<Vec<Seed>>) {
        let (w, h) = size(8, 5);
        let nodes = lattice(8, 40);
        let stars: Vec<MoffatStar> = nodes.iter().map(|&(x, y)| star(x, y, 0.3)).collect();
        let hot = hot_pixels(30);
        let range_at = (node(0, 0).0 + 50.0, node(0, 0).1 + 50.0);
        let mut planes = Vec::new();
        let mut seeds = Vec::new();
        for p in 0..3u64 {
            let mut data = render(w, h, &stars, range_at, 11 + p);
            let mut s = seeds_of(&stars);
            if spiked && p == 0 {
                for &at in &hot {
                    add_hot_pixel(&mut data, w, h, at, 0.2);
                }
                s.extend(hot_seeds(&hot, 0.2));
            }
            planes.push(data);
            seeds.push(s);
        }
        (w, h, planes, seeds)
    }

    #[test]
    fn point_source_screen_refuses_a_candidate_with_no_sibling_plane_fit() {
        let (w, h, planes, seeds) = three_planes(true);
        let m = measure_three(w, h, &planes, &seeds);
        let (w, h, clean_planes, clean_seeds) = three_planes(false);
        let clean = measure_three(w, h, &clean_planes, &clean_seeds);
        assert_eq!(
            m[0].point_source_screened, 30,
            "the 30 hot pixels of plane 0"
        );
        assert_eq!(
            m[0].aperture_stars, 40,
            "the 40 stars, none of the hot pixels, are the sample"
        );
        assert_eq!(
            (m[1].point_source_screened, m[2].point_source_screened),
            (0, 0),
            "every star of planes 1 and 2 has its counterpart"
        );
        assert_eq!(clean[0].point_source_screened, 0);
        let (c, clean_c) = (
            m[0].aperture_correction.expect("a c on the spiked plane"),
            clean[0]
                .aperture_correction
                .expect("a c on the clean plane"),
        );
        assert!(
            (c / clean_c - 1.0).abs() < 0.01,
            "c {c} against the clean field's {clean_c}"
        );
    }

    /// Three planes of 40 stars of Moffat alpha `alpha`; plane 0's stars (and seeds) sit `dx` px off the others'.
    fn offset_planes(alpha: f64, dx: f64) -> (usize, usize, Vec<Vec<f32>>, Vec<Vec<Seed>>) {
        let (w, h) = size(8, 5);
        let nodes = lattice(8, 40);
        let mk = |shift: f64| -> Vec<MoffatStar> {
            nodes
                .iter()
                .map(|&(x, y)| MoffatStar {
                    alpha_x: alpha,
                    alpha_y: alpha,
                    ..star(x + shift, y, 0.3)
                })
                .collect()
        };
        let range_at = (node(0, 0).0 + 50.0, node(0, 0).1 + 50.0);
        let (mut planes, mut seeds) = (Vec::new(), Vec::new());
        for p in 0..3u64 {
            let stars = mk(if p == 0 { dx } else { 0.0 });
            let mut field = stars.clone();
            field.push(MoffatStar {
                alpha_x: alpha,
                alpha_y: alpha,
                ..star(range_at.0, range_at.1, 0.45)
            });
            let mut data = moffat_field(w, h, &field, 4.0, 0.05);
            add_noise(&mut data, SIGMA, 11 + p);
            planes.push(data);
            seeds.push(seeds_of(&stars));
        }
        (w, h, planes, seeds)
    }

    #[test]
    fn point_source_screen_radius_grows_with_the_field_fwhm() {
        // FWHM 8 px (alpha 9.2): radius 4 px, the 2.5 px dispersion offset is no hot pixel.
        let (w, h, planes, seeds) = offset_planes(9.2, 2.5);
        let wide = measure_three(w, h, &planes, &seeds);
        assert_eq!(wide[0].point_source_screened, 0, "FWHM 8: radius 4 px");
        assert!(wide[0].aperture_stars >= 15, "{}", wide[0].aperture_stars);
        // FWHM 2 px (alpha 2.3): radius stays 1.5 px, the same offset is screened.
        let (w, h, planes, seeds) = offset_planes(2.3, 2.5);
        let narrow = measure_three(w, h, &planes, &seeds);
        assert!(
            narrow[0].point_source_screened >= 20,
            "FWHM 2: radius 1.5 px: {}",
            narrow[0].point_source_screened
        );
    }

    #[test]
    fn point_source_screen_leaves_a_two_plane_image_alone() {
        let (w, h, planes, seeds) = three_planes(true);
        let o: Vec<ReleasedOptions> = seeds[..2].iter().map(|s| opts(s.clone(), true)).collect();
        let mut preps: Vec<_> = planes[..2]
            .iter()
            .zip(&o)
            .map(|(p, o)| prepare_plane(p, w, h, o, None))
            .collect();
        cross_plane_flags(&mut preps);
        assert_eq!(sibling_seeds(&preps), vec![None, None]);
    }

    #[test]
    fn point_source_screen_leaves_a_mono_plane_alone() {
        let (w, h, planes, seeds) = three_planes(true);
        let m = measure_one(w, h, &planes[0], seeds[0].clone());
        assert_eq!(
            m.point_source_screened, 0,
            "one plane: no sibling, no screen"
        );
        assert!(
            m.aperture_stars > 40,
            "the hot pixels stay in the sample: {}",
            m.aperture_stars
        );
        // The stacking halves of one plane hand no siblings either.
        let o = opts(seeds[0].clone(), false);
        let mut preps = vec![prepare_plane(&planes[0], w, h, &o, None)];
        cross_plane_flags(&mut preps);
        assert_eq!(sibling_seeds(&preps), vec![None]);
        let again = finish_plane(&planes[0], w, h, &o, preps.remove(0), None, None, None);
        assert_eq!(
            (again.point_source_screened, again.aperture_stars),
            (0, m.aperture_stars)
        );
    }

    #[test]
    fn point_source_screen_refusing_every_star_floors_c_and_warns() {
        // Plane 0 holds the hot pixels alone; planes 1 and 2 hold the stars, nothing within 1.5 px of a hot pixel.
        let (w, h, mut planes, mut seeds) = three_planes(false);
        let hot = hot_pixels(30);
        let range_at = (node(0, 0).0 + 50.0, node(0, 0).1 + 50.0);
        let mut only = render(w, h, &[], range_at, 11);
        for &at in &hot {
            add_hot_pixel(&mut only, w, h, at, 0.2);
        }
        planes[0] = only;
        seeds[0] = hot_seeds(&hot, 0.2);
        let (m, text) =
            crate::test_support::capture_logs(|| measure_three(w, h, &planes, &seeds));
        assert!(
            m[0].stars.len() >= 20,
            "the fixture's hot pixels are fitted: {}",
            m[0].stars.len()
        );
        assert_eq!(m[0].aperture_correction, None, "floor (i): c = 1");
        assert_eq!(m[0].aperture_stars, 0);
        assert!(
            m[0].point_source_screened >= 20,
            "{}",
            m[0].point_source_screened
        );
        assert_eq!(
            m[0].aperture_below_snr, 0,
            "the screen comes first: nothing is left for the floor"
        );
        let warn = text
            .lines()
            .find(|l| l.contains("fewer than 5 isolated unsaturated stars"))
            .unwrap_or_else(|| panic!("the floor-(i) warn:\n{text}"));
        assert!(
            warn.contains(&format!("point_source={}", m[0].point_source_screened)),
            "{warn}"
        );
        assert!(m[1].aperture_correction.is_some() && m[2].aperture_correction.is_some());
    }

    /// 70 stars of a 10 x 7 lattice, 30 bright (0.3) and 40 faint (0.01, SNR about 10), each faint one on an annulus of
    /// additive light, and a copy of the field holding the 30 bright stars alone, the same noise.
    fn bright_and_faint(n_bright: usize, n_faint: usize) -> (usize, usize, Vec<f32>, Vec<Seed>) {
        let (cols, n) = (10, n_bright + n_faint);
        let (w, h) = size(cols, n.div_ceil(cols));
        let nodes = lattice(cols, n);
        // Interleaved: node k is bright when k mod 7 < 3 (30 of 70), else faint; for other counts the first n_bright
        // of the nodes in that order.
        let mut order: Vec<usize> = (0..n).collect();
        order.sort_by_key(|&k| (k % 7 >= 3, k));
        let bright_nodes: Vec<usize> = order[..n_bright].to_vec();
        let mut stars = Vec::new();
        for (k, &(x, y)) in nodes.iter().enumerate() {
            stars.push(star(
                x,
                y,
                if bright_nodes.contains(&k) { 0.3 } else { 0.01 },
            ));
        }
        let range_at = (node(0, 0).0 + 50.0, node(0, 0).1 + 50.0);
        let mut data = render(w, h, &stars, range_at, 21);
        for (k, &(x, y)) in nodes.iter().enumerate() {
            if !bright_nodes.contains(&k) {
                add_annulus(&mut data, w, h, (x, y), 0.002);
            }
        }
        (w, h, data, seeds_of(&stars))
    }

    #[test]
    fn c_sample_skips_candidates_below_snr_twenty() {
        let (w, h, data, seeds) = bright_and_faint(30, 40);
        let m = measure_one(w, h, &data, seeds);
        assert_eq!(m.aperture_below_snr, 40, "the 40 faint stars");
        assert_eq!(m.aperture_stars, 30, "the 30 bright stars are the sample");
        assert!(
            m.aperture_ratios.iter().all(|r| r.ratio < 2.0),
            "no faint star's lifted ratio in the sample: {:?}",
            m.aperture_ratios
        );
        // The bright-only field: the same 30 stars, the same noise, no faint star at all.
        let (bw, bh, bdata, bseeds) = {
            let (w, h) = size(10, 7);
            let nodes = lattice(10, 70);
            let bright: Vec<MoffatStar> = nodes
                .iter()
                .enumerate()
                .filter(|&(k, _)| k % 7 < 3)
                .map(|(_, &(x, y))| star(x, y, 0.3))
                .collect();
            let range_at = (node(0, 0).0 + 50.0, node(0, 0).1 + 50.0);
            (w, h, render(w, h, &bright, range_at, 21), seeds_of(&bright))
        };
        let only = measure_one(bw, bh, &bdata, bseeds);
        assert_eq!(only.aperture_below_snr, 0);
        let (c, c_only) = (
            m.aperture_correction.expect("c"),
            only.aperture_correction.expect("the bright-only c"),
        );
        assert!(
            (c / c_only - 1.0).abs() < 0.005,
            "c {c} against the bright-only median {c_only}"
        );
    }

    #[test]
    fn c_sample_with_six_candidates_above_snr_twenty_takes_all_six_once() {
        let (w, h, data, seeds) = bright_and_faint(6, 26);
        let m = measure_one(w, h, &data, seeds);
        assert_eq!(m.aperture_below_snr, 26);
        assert_eq!(m.aperture_stars, 6);
        assert_eq!(m.aperture_ratios.len(), 6);
        assert!(
            m.aperture_ratios
                .windows(2)
                .all(|p| p[0].model > p[1].model),
            "brightest first, each once: {:?}",
            m.aperture_ratios
        );
        assert!(
            m.aperture_stars >= CORRECTION_MIN_RATIOS && m.aperture_correction.is_some(),
            "six is enough for a c"
        );
    }

    /// A pin (ruling F28, true before and after B4): a field of exactly 64 equal-flux qualifiers, every one above SNR 20
    /// and with a counterpart, is the sample whole, and `c` is the median of its 64 ratios.
    #[test]
    fn c_on_a_bright_only_field_equals_the_top_sixty_four_median() {
        let (w, h) = size(8, 8);
        let stars: Vec<MoffatStar> = lattice(8, 64)
            .iter()
            .map(|&(x, y)| star(x, y, 0.3))
            .collect();
        let data = render(w, h, &stars, (node(0, 0).0 + 50.0, node(0, 0).1 + 50.0), 31);
        let m = measure_one(w, h, &data, seeds_of(&stars));
        assert_eq!(m.aperture_stars, CORRECTION_STARS);
        assert_eq!(m.aperture_ratios.len(), CORRECTION_STARS);
        assert_eq!((m.point_source_screened, m.aperture_below_snr), (0, 0));
        let mut ratios: Vec<f64> = m.aperture_ratios.iter().map(|r| r.ratio).collect();
        let median = crate::star_measure::robust::median_f64(&mut ratios);
        assert_eq!(m.aperture_correction, Some(median));
    }

    // ---- Plan D D2 (PD-9): `c`'s colour sample takes back the point-like stars the knot flag took ----

    /// The 40-node colour image of the D2 tests (the PB-12' fixtures' lattice, every star Moffat alpha 5 and amplitude
    /// 0.3 unless stated). Plane `p` neither renders nor seeds the nodes `absent[p]`; the nodes `faint` are faint (0.01,
    /// SNR about 10) on every plane; plane 0's nodes `wide` are wide (alpha 8); `extended[p]` are the nodes plane `p`
    /// flags extended (`given_extended`, in seed order); `stray` are seeds without a star, on plane 0 alone.
    #[derive(Default)]
    struct Case<'a> {
        absent: [&'a [usize]; 3],
        extended: [&'a [usize]; 3],
        faint: &'a [usize],
        wide: &'a [usize],
        stray: &'a [Seed],
        auto_beta: bool,
    }

    fn measure_case(case: &Case) -> Vec<ReleasedMeasurement> {
        let (w, h) = size(8, 5);
        let nodes = lattice(8, 40);
        let range_at = (node(0, 0).0 + 50.0, node(0, 0).1 + 50.0);
        let (mut planes, mut o) = (Vec::new(), Vec::new());
        for p in 0..3 {
            let kept: Vec<usize> = (0..40).filter(|k| !case.absent[p].contains(k)).collect();
            let stars: Vec<MoffatStar> = kept
                .iter()
                .map(|&k| {
                    let amp = if case.faint.contains(&k) { 0.01 } else { 0.3 };
                    let alpha = if p == 0 && case.wide.contains(&k) {
                        8.0
                    } else {
                        5.0
                    };
                    MoffatStar {
                        alpha_x: alpha,
                        alpha_y: alpha,
                        ..star(nodes[k].0, nodes[k].1, amp)
                    }
                })
                .collect();
            planes.push(render(w, h, &stars, range_at, 11 + p as u64));
            let mut seeds = seeds_of(&stars);
            let mut flags: Vec<bool> = kept.iter().map(|k| case.extended[p].contains(k)).collect();
            if p == 0 {
                seeds.extend_from_slice(case.stray);
                flags.extend(case.stray.iter().map(|_| false));
            }
            o.push(ReleasedOptions {
                given_extended: flags,
                psf_model: if case.auto_beta {
                    PsfModel::Auto
                } else {
                    PsfModel::Fixed(4.0)
                },
                ..opts(seeds, true)
            });
        }
        measure_three_opts(w, h, &planes, &o)
    }

    /// `(aperture_stars, aperture_rescued, point_source_screened, aperture_below_snr)` of a plane.
    fn counts(m: &ReleasedMeasurement) -> (usize, usize, usize, usize) {
        (
            m.aperture_stars,
            m.aperture_rescued,
            m.point_source_screened,
            m.aperture_below_snr,
        )
    }

    const KNOTS: [usize; 8] = [3, 8, 12, 17, 21, 26, 30, 35];

    #[test]
    fn an_extended_candidate_with_a_point_like_sibling_seed_joins_c() {
        // Plane 0 flags eight stars extended; planes 1 and 2 hold the same stars point-like.
        let m = measure_case(&Case {
            extended: [&KNOTS, &[], &[]],
            ..Default::default()
        });
        assert_eq!(
            m[0].extended_seeds,
            KNOTS.len(),
            "premise: the flags reach the fit"
        );
        assert_eq!(
            counts(&m[0]),
            (40, KNOTS.len(), 0, 0),
            "the 8 knots rejoin the 32 point-like stars; none was screened"
        );
        assert_eq!(m[0].aperture_ratios.len(), 40);
        assert_eq!(counts(&m[1]), (40, 0, 0, 0), "planes 1 and 2 flag nothing");
        assert_eq!(counts(&m[2]), (40, 0, 0, 0));
        // One point-like sibling is enough: planes 0 and 1 flag the knots, plane 2 does not.
        let m = measure_case(&Case {
            extended: [&KNOTS, &KNOTS, &[]],
            ..Default::default()
        });
        assert_eq!(counts(&m[0]), (40, KNOTS.len(), 0, 0));
        assert_eq!(counts(&m[1]), (40, KNOTS.len(), 0, 0));
        assert_eq!(counts(&m[2]), (40, 0, 0, 0));
    }

    #[test]
    fn an_extended_candidate_whose_siblings_are_extended_too_stays_out() {
        // The knots are extended on planes 0 and 1 and plane 2 holds no star there: the only sibling seeds within the
        // radius are extended on their own plane.
        let m = measure_case(&Case {
            absent: [&[], &[], &KNOTS],
            extended: [&KNOTS, &KNOTS, &[]],
            ..Default::default()
        });
        assert_eq!(
            m[0].extended_seeds,
            KNOTS.len(),
            "premise: the flags reach the fit"
        );
        assert_eq!(counts(&m[0]), (32, 0, 0, 0), "nothing is taken back");
        assert_eq!(counts(&m[1]), (32, 0, 0, 0));
        assert_eq!(
            counts(&m[2]),
            (32, 0, 0, 0),
            "plane 2's 32 stars all have counterparts"
        );
        // All three planes flag them: the same.
        let m = measure_case(&Case {
            extended: [&KNOTS, &KNOTS, &KNOTS],
            ..Default::default()
        });
        assert_eq!(counts(&m[0]), (32, 0, 0, 0));
        assert_eq!(counts(&m[1]), (32, 0, 0, 0));
        assert_eq!(counts(&m[2]), (32, 0, 0, 0));
    }

    #[test]
    fn an_extended_candidate_with_no_sibling_at_all_stays_out() {
        // A knot of plane 0 with no seed of the other planes within the radius is a defect of one plane.
        let m = measure_case(&Case {
            absent: [&[], &KNOTS, &KNOTS],
            extended: [&KNOTS, &[], &[]],
            ..Default::default()
        });
        assert_eq!(
            counts(&m[0]),
            (32, 0, 0, 0),
            "the knots are neither taken back nor screened"
        );
    }

    #[test]
    fn a_rescued_candidate_still_meets_isolation() {
        // A seed without a star 20 px from node 12 (inside 6 field FWHM) on plane 0: the knot is taken back and then
        // refused by the isolation test, as a point-like star there is.
        let (x, y) = node(4, 1);
        let stray = hot_seeds(&[(x + 20.0, y)], 0.001);
        let control = measure_case(&Case {
            stray: &stray,
            ..Default::default()
        });
        assert_eq!(
            control[0].aperture_stars, 39,
            "premise: the stray defeats node 12's isolation"
        );
        let m = measure_case(&Case {
            extended: [&[12], &[], &[]],
            stray: &stray,
            ..Default::default()
        });
        assert_eq!(m[0].aperture_rescued, 1, "the knot re-entered the list");
        assert_eq!(m[0].aperture_stars, 39, "and left it at the isolation test");
    }

    #[test]
    fn a_rescued_candidate_still_meets_the_snr_floor() {
        // Node 7 is faint (SNR about 10) on every plane and plane 0 flags it extended.
        let m = measure_case(&Case {
            faint: &[7],
            extended: [&[7], &[], &[]],
            ..Default::default()
        });
        assert_eq!(
            m[1].aperture_below_snr, 1,
            "premise: the faint star is under the floor"
        );
        assert_eq!(
            counts(&m[0]),
            (39, 1, 0, 1),
            "taken back, then refused by the floor with the point-like faint stars of planes 1 and 2"
        );
        assert!(m[0].aperture_ratios.len() == 39);
    }

    #[test]
    fn a_mono_plane_keeps_extended_candidates_out_of_c() {
        let (w, h) = size(8, 5);
        let nodes = lattice(8, 40);
        let stars: Vec<MoffatStar> = nodes.iter().map(|&(x, y)| star(x, y, 0.3)).collect();
        let range_at = (node(0, 0).0 + 50.0, node(0, 0).1 + 50.0);
        let data = render(w, h, &stars, range_at, 11);
        let flags: Vec<bool> = (0..40).map(|k| KNOTS.contains(&k)).collect();
        let o = ReleasedOptions {
            given_extended: flags,
            ..opts(seeds_of(&stars), false)
        };
        let m = measure_plane_released(&data, w, h, &o, None);
        assert_eq!(
            m.extended_seeds,
            KNOTS.len(),
            "premise: the flags reach the fit"
        );
        assert_eq!(
            counts(&m),
            (32, 0, 0, 0),
            "one plane: no sibling, the knots stay out"
        );
        // The stacking halves of one plane hand no list of either kind.
        let mut preps = vec![prepare_plane(&data, w, h, &o, None)];
        cross_plane_flags(&mut preps);
        assert_eq!(point_like_sibling_seeds(&preps, &[&o]), vec![None]);
        let again = finish_plane(&data, w, h, &o, preps.remove(0), None, None, None);
        assert_eq!(counts(&again), (32, 0, 0, 0));
    }

    /// The lattice nodes (of the 8-wide, 40-node image of `measure_case`) whose fitted star in `m` has a flag `pick` accepts:
    /// a star belongs to the node within 3 px of it.
    fn nodes_with(
        m: &ReleasedMeasurement,
        pick: impl Fn(crate::star_measure::StarFlags) -> bool,
    ) -> Vec<usize> {
        let nodes = lattice(8, 40);
        (0..40)
            .filter(|&k| {
                m.stars
                    .iter()
                    .any(|f| (f.x - nodes[k].0).hypot(f.y - nodes[k].1) < 3.0 && pick(f.flags))
            })
            .collect()
    }

    #[test]
    fn an_extended_fit_with_a_point_like_sibling_seed_is_flagged_sibling_point() {
        // Plan D D2c (PD-30): plane 0 flags eight stars extended; planes 1 and 2 hold the same stars point-like. Exactly
        // those eight fits carry SIBLING_POINT beside EXTENDED; the statistic still leaves them out, the common set takes them.
        let m = measure_case(&Case {
            extended: [&KNOTS, &[], &[]],
            ..Default::default()
        });
        assert_eq!(nodes_with(&m[0], |f| f.extended()), KNOTS.to_vec());
        assert_eq!(nodes_with(&m[0], |f| f.sibling_point()), KNOTS.to_vec());
        assert_eq!(nodes_with(&m[0], |f| !f.in_statistic()), KNOTS.to_vec());
        assert_eq!(
            nodes_with(&m[0], |f| !f.in_common_set()),
            Vec::<usize>::new()
        );
        for p in [1, 2] {
            assert!(
                m[p].stars.iter().all(|f| f.flags.is_empty()),
                "plane {p} flags nothing"
            );
        }
        // One point-like sibling is enough: planes 0 and 1 flag the knots, plane 2 does not. Both flagging planes are rescued.
        let m = measure_case(&Case {
            extended: [&KNOTS, &KNOTS, &[]],
            ..Default::default()
        });
        for p in [0, 1] {
            assert_eq!(
                nodes_with(&m[p], |f| f.sibling_point()),
                KNOTS.to_vec(),
                "plane {p}"
            );
        }
        assert!(m[2].stars.iter().all(|f| f.flags.is_empty()));
    }

    #[test]
    fn sibling_point_is_set_on_every_extended_fit_not_only_on_cs_candidates() {
        // Node 12 loses c's list at the isolation test (a stray seed 20 px away) and node 7 at the SNR floor (faint on every
        // plane); the knot test took both on plane 0. Both carry SIBLING_POINT all the same.
        let (x, y) = node(4, 1);
        let stray = hot_seeds(&[(x + 20.0, y)], 0.001);
        let m = measure_case(&Case {
            faint: &[7],
            extended: [&[7, 12], &[], &[]],
            stray: &stray,
            ..Default::default()
        });
        assert_eq!(
            m[0].aperture_rescued, 2,
            "premise: both were taken back into c's list"
        );
        assert_eq!(m[0].aperture_stars, 38, "premise: and both left it again");
        assert_eq!(nodes_with(&m[0], |f| f.sibling_point()), vec![7, 12]);
    }

    #[test]
    fn an_extended_fit_whose_siblings_are_extended_too_is_not_flagged_sibling_point() {
        // The knots are extended on planes 0 and 1 and plane 2 holds no star there: the only sibling seeds within the radius
        // are extended on their own plane. Then all three planes flag them.
        let m = measure_case(&Case {
            absent: [&[], &[], &KNOTS],
            extended: [&KNOTS, &KNOTS, &[]],
            ..Default::default()
        });
        for p in 0..2 {
            assert_eq!(
                nodes_with(&m[p], |f| f.extended()),
                KNOTS.to_vec(),
                "premise: plane {p}"
            );
            assert!(
                nodes_with(&m[p], |f| f.sibling_point()).is_empty(),
                "plane {p}"
            );
        }
        let m = measure_case(&Case {
            extended: [&KNOTS, &KNOTS, &KNOTS],
            ..Default::default()
        });
        for p in 0..3 {
            assert!(
                nodes_with(&m[p], |f| f.sibling_point()).is_empty(),
                "plane {p}"
            );
        }
    }

    #[test]
    fn an_extended_fit_with_no_sibling_seed_at_all_is_not_flagged_sibling_point() {
        let m = measure_case(&Case {
            absent: [&[], &KNOTS, &KNOTS],
            extended: [&KNOTS, &[], &[]],
            ..Default::default()
        });
        assert_eq!(
            m[0].extended_seeds,
            KNOTS.len(),
            "premise: the flags reach the fit"
        );
        assert!(nodes_with(&m[0], |f| f.sibling_point()).is_empty());
    }

    #[test]
    fn a_plane_of_a_one_or_two_plane_image_sets_no_sibling_point() {
        let (w, h) = size(8, 5);
        let nodes = lattice(8, 40);
        let stars: Vec<MoffatStar> = nodes.iter().map(|&(x, y)| star(x, y, 0.3)).collect();
        let range_at = (node(0, 0).0 + 50.0, node(0, 0).1 + 50.0);
        let flags: Vec<bool> = (0..40).map(|k| KNOTS.contains(&k)).collect();
        // One plane.
        let data = render(w, h, &stars, range_at, 11);
        let o = ReleasedOptions {
            given_extended: flags.clone(),
            ..opts(seeds_of(&stars), false)
        };
        let m = measure_plane_released(&data, w, h, &o, None);
        assert_eq!(m.extended_seeds, KNOTS.len(), "premise");
        assert!(m.stars.iter().all(|f| !f.flags.sibling_point()));
        assert_eq!(
            m.stars.iter().filter(|f| f.flags.extended()).count(),
            KNOTS.len()
        );
        // Two planes: the knots are extended on plane 0 alone, so plane 1 sees a point-like star at each of them and WOULD
        // rescue them if a two-plane image had point-like lists. It has none (they exist for exactly three planes), so
        // nothing is flagged: the gate in `point_like_sibling_seeds` is what this checks (review m2 of D2c).
        let o: Vec<ReleasedOptions> = (0..2)
            .map(|p| ReleasedOptions {
                given_extended: if p == 0 {
                    flags.clone()
                } else {
                    vec![false; flags.len()]
                },
                ..opts(seeds_of(&stars), true)
            })
            .collect();
        let planes: Vec<Vec<f32>> = (0..2)
            .map(|p| render(w, h, &stars, range_at, 11 + p))
            .collect();
        let m = measure_three_opts(w, h, &planes, &o);
        assert_eq!(
            m[0].extended_seeds,
            KNOTS.len(),
            "premise: the knots reach plane 0"
        );
        assert_eq!(m[1].extended_seeds, 0, "premise: plane 1 flags none");
        for plane in &m {
            assert!(plane.stars.iter().all(|f| !f.flags.sibling_point()));
        }
        assert_eq!(
            m[0].stars.iter().filter(|f| f.flags.extended()).count(),
            KNOTS.len(),
            "the knots keep their flag"
        );
    }

    #[test]
    fn a_two_plane_image_keeps_extended_candidates_out_of_c() {
        // The knots are extended on plane 0 alone: plane 1 holds a point-like seed at each, so a two-plane image with
        // point-like lists would take them back into `c` (review m2 of D2c). It has none, and the lists are what
        // `finish_plane` is fed with here, as the adapter feeds them.
        let (w, h) = size(8, 5);
        let nodes = lattice(8, 40);
        let stars: Vec<MoffatStar> = nodes.iter().map(|&(x, y)| star(x, y, 0.3)).collect();
        let range_at = (node(0, 0).0 + 50.0, node(0, 0).1 + 50.0);
        let flags: Vec<bool> = (0..40).map(|k| KNOTS.contains(&k)).collect();
        let o: Vec<ReleasedOptions> = (0..2)
            .map(|p| ReleasedOptions {
                given_extended: if p == 0 {
                    flags.clone()
                } else {
                    vec![false; flags.len()]
                },
                ..opts(seeds_of(&stars), true)
            })
            .collect();
        let planes: Vec<Vec<f32>> = (0..2)
            .map(|p| render(w, h, &stars, range_at, 11 + p))
            .collect();
        let mut preps: Vec<_> = planes
            .iter()
            .zip(&o)
            .map(|(p, o)| prepare_plane(p, w, h, o, None))
            .collect();
        cross_plane_flags(&mut preps);
        assert_eq!(
            point_like_sibling_seeds(&preps, &[&o[0], &o[1]]),
            vec![None, None]
        );
        let m = measure_three_opts(w, h, &planes, &o);
        assert_eq!(
            counts(&m[0]),
            (32, 0, 0, 0),
            "the 32 point-like stars, no rescue"
        );
        assert_eq!(counts(&m[1]), (40, 0, 0, 0));
    }

    #[test]
    fn the_point_like_lists_hold_each_planes_unflagged_seeds_in_plane_order() {
        let (w, h) = size(8, 5);
        let nodes = lattice(8, 40);
        let o: Vec<ReleasedOptions> = (0..3)
            .map(|p| {
                let stars: Vec<MoffatStar> = nodes[p * 4..p * 4 + 4]
                    .iter()
                    .map(|&(x, y)| star(x, y, 0.3))
                    .collect();
                ReleasedOptions {
                    // Plane p flags its own seed p.
                    given_extended: (0..4).map(|k| k == p).collect(),
                    ..opts(seeds_of(&stars), true)
                }
            })
            .collect();
        let range_at = (node(0, 0).0 + 50.0, node(0, 0).1 + 50.0);
        let planes: Vec<Vec<f32>> = (0..3usize)
            .map(|p| {
                let stars: Vec<MoffatStar> = nodes[p * 4..p * 4 + 4]
                    .iter()
                    .map(|&(x, y)| star(x, y, 0.3))
                    .collect();
                render(w, h, &stars, range_at, 11 + p as u64)
            })
            .collect();
        let preps: Vec<_> = planes
            .iter()
            .zip(&o)
            .map(|(p, o)| prepare_plane(p, w, h, o, None))
            .collect();
        let refs: Vec<&ReleasedOptions> = o.iter().collect();
        let point_like = point_like_sibling_seeds(&preps, &refs);
        let all = sibling_seeds(&preps);
        let nodes = &nodes;
        for q in 0..3 {
            let all_q = all[q].as_ref().expect("a three-plane list");
            let point_q = point_like[q].as_ref().expect("a three-plane list");
            assert_eq!(all_q.len(), 8);
            assert_eq!(
                point_q.len(),
                6,
                "each of the two siblings drops its one flagged seed"
            );
            let expected: Vec<Seed> = (0..3)
                .filter(|&p| p != q)
                .flat_map(|p| {
                    (0..4).filter(move |&k| k != p).map(move |k| Seed {
                        x: nodes[p * 4 + k].0,
                        y: nodes[p * 4 + k].1,
                        peak: 0.3,
                        flux: 1.0,
                    })
                })
                .collect();
            assert_eq!(point_q, &expected);
        }
    }

    #[test]
    fn the_frame_statistic_and_the_beta_sample_still_leave_extended_fits_out() {
        // 24 of plane 0's 40 stars are wide (alpha 8) and flagged extended: a majority, so they would set the median
        // FWHM and fill the beta sample if they were read. They are taken back into `c` and nowhere else.
        let wide: Vec<usize> = (0..24).map(|k| k + 8).collect();
        let m = measure_case(&Case {
            wide: &wide,
            extended: [&wide, &[], &[]],
            auto_beta: true,
            ..Default::default()
        });
        assert_eq!(
            (m[0].aperture_stars, m[0].aperture_rescued),
            (40, wide.len()),
            "premise: the lever fires on plane 0"
        );
        let extended = m[0].stars.iter().filter(|s| s.flags.extended()).count();
        assert_eq!(
            extended,
            wide.len(),
            "the knots are fitted and keep their flag"
        );
        let (f0, f1) = (
            m[0].frame.fwhm_px.expect("plane 0"),
            m[1].frame.fwhm_px.expect("plane 1"),
        );
        assert!(
            (f0 / f1 - 1.0).abs() < 0.015,
            "the frame FWHM of the 16 point-like stars ({f0}) is the all-point-like plane's ({f1})"
        );
        let sample = |m: &ReleasedMeasurement| match m.beta_source {
            BetaSource::Fitted { sample } => sample,
            other => panic!("beta source {other:?}"),
        };
        assert!(
            sample(&m[0]) <= 16,
            "the beta sample holds no knot: {}",
            sample(&m[0])
        );
        assert!(sample(&m[1]) > 16, "premise: plane 1 samples all its stars");
    }

    // ---- Aperture sums (forced-list zero point, R-OSP-19) ----

    /// A plane of `value` everywhere but a round star of `amp` and `alpha` (a β 2.5 Moffat, the pixel-integrated render)
    /// cut at `reach` px about `(x, y)`, on `sky`.
    fn star_plane(
        w: usize,
        h: usize,
        (x, y): (f64, f64),
        (amp, fwhm): (f64, f64),
        sky: f32,
    ) -> Vec<f32> {
        use crate::test_support::{integrated_field, IntegratedProfile};
        integrated_field(
            w,
            h,
            &[(x, y, amp)],
            IntegratedProfile::Moffat { fwhm, beta: 2.5 },
            5,
            sky,
        )
    }

    /// A mosaic's green mask by hand: sites with `(x + y)` even (the two greens of any Bayer pattern lie on the
    /// checkerboard).
    fn checker(w: usize, h: usize) -> Vec<bool> {
        (0..w * h).map(|i| (i % w + i / w) % 2 == 0).collect()
    }

    #[test]
    fn the_sub_pixel_edge_is_continuous() {
        // A disc of 1 on a plane of 0, reaching past r + 0.75 and short of the annulus: the sky is 0, so the sum is the
        // sum of the shares, `pi r^2` at any sub-pixel position (4 x 4 sub-sampling is good to about 1.3e-3 at 8 px; a
        // flat plane of 1 would sum to 0 after its sky).
        let (w, h) = (120usize, 120usize);
        let r = 8.0;
        for k in 0..20 {
            let (x, y) = (60.0 + 0.0537 * k as f64, 60.0 + 0.0911 * k as f64);
            let mut p = vec![0.0f32; w * h];
            for py in 0..h {
                for px in 0..w {
                    if (px as f64 - x).hypot(py as f64 - y) <= r + 1.0 {
                        p[py * w + px] = 1.0;
                    }
                }
            }
            let a = aperture_sums(&p, None, w, h, (x, y), r, &[], 20.0, 2000.0, 3.0);
            assert!(a.on_frame && a.sky == 0.0, "{a:?}");
            let want = std::f64::consts::PI * r * r;
            assert!(
                (a.sum / want - 1.0).abs() < 5e-3,
                "position {k}: {} against {want}",
                a.sum
            );
        }
    }

    #[test]
    fn an_aperture_off_the_frame_is_not_on_frame() {
        let (w, h) = (200usize, 200usize);
        let p = vec![1000.0f32; w * h];
        // The annulus (out to about 31 px) leaves the plane.
        let a = aperture_sums(&p, None, w, h, (20.0, 100.0), 8.0, &[6.0, 10.0], 20.0, 2000.0, 3.0);
        assert!(!a.on_frame);
        assert!(a.sum.is_nan() && a.sky.is_nan() && a.sky_scatter.is_nan() && a.peak.is_nan());
        assert_eq!(a.extra_sums.len(), 2);
        assert!(a.extra_sums.iter().all(|v| v.is_nan()));
        let ok = aperture_sums(&p, None, w, h, (100.0, 100.0), 8.0, &[6.0, 10.0], 20.0, 2000.0, 3.0);
        assert!(ok.on_frame && ok.sum.abs() < 1e-9 && (ok.sky - 1000.0).abs() < 1e-9);
        assert_eq!(ok.peak, 1000.0);
        let nan = aperture_sums(&p, None, w, h, (f64::NAN, 100.0), 8.0, &[], 20.0, 2000.0, 3.0);
        assert!(!nan.on_frame);
    }

    #[test]
    fn a_non_finite_pixel_in_the_disc_makes_the_aperture_unusable() {
        let (w, h) = (200usize, 200usize);
        let mut p = star_plane(w, h, (100.0, 100.0), (3000.0, 3.0), 1000.0);
        let ok = aperture_sums(&p, None, w, h, (100.0, 100.0), 12.0, &[18.0], 22.0, 2000.0, 4.5);
        assert!(ok.on_frame && ok.sum.is_finite());
        p[103 * w + 98] = f32::NAN;
        let bad = aperture_sums(&p, None, w, h, (100.0, 100.0), 12.0, &[18.0], 22.0, 2000.0, 4.5);
        assert!(!bad.on_frame && bad.sum.is_nan());
        // A pixel in the annulus is left out of the sky, not a reason to refuse; so is a non-site pixel of a mosaic.
        let mut q = star_plane(w, h, (100.0, 100.0), (3000.0, 3.0), 1000.0);
        q[100 * w + 125] = f32::NAN;
        let annulus = aperture_sums(&q, None, w, h, (100.0, 100.0), 12.0, &[18.0], 22.0, 2000.0, 4.5);
        assert!(annulus.on_frame && (annulus.sum / ok.sum - 1.0).abs() < 1e-3);
        let mask = checker(w, h);
        let mut m = star_plane(w, h, (100.0, 100.0), (3000.0, 3.0), 1000.0);
        m[100 * w + 101] = f32::NAN; // (101 + 100) odd: not a site
        let off_site = aperture_sums(&m, Some(&mask), w, h, (100.0, 100.0), 12.0, &[], 22.0, 2000.0, 4.5);
        assert!(off_site.on_frame);
    }

    #[test]
    fn a_mosaic_stars_sum_is_twice_its_green_sum_inside_the_disc() {
        let (w, h) = (200usize, 200usize);
        let (x, y, r) = (100.3, 99.7, 12.0);
        let p = star_plane(w, h, (x, y), (3000.0, 3.0), 1000.0);
        let mask = checker(w, h);
        let mono = aperture_sums(&p, None, w, h, (x, y), r, &[], 22.0, 2000.0, 4.5);
        let mosaic = aperture_sums(&p, Some(&mask), w, h, (x, y), r, &[], 22.0, 2000.0, 4.5);
        assert!(
            (mosaic.sum / mono.sum - 1.0).abs() < 5e-3,
            "mosaic {} mono {}",
            mosaic.sum,
            mono.sum
        );
        // The green sites alone, a whole-pixel disc, less the sky: about half of the whole, and the sum is twice it.
        let mut green_only = 0.0;
        for py in 0..h {
            for px in 0..w {
                if mask[py * w + px] && (px as f64 - x).hypot(py as f64 - y) <= r {
                    green_only += f64::from(p[py * w + px]) - mosaic.sky;
                }
            }
        }
        assert!(
            (mosaic.sum / (2.0 * green_only) - 1.0).abs() < 0.03,
            "sum {} against twice the green sum {}",
            mosaic.sum,
            2.0 * green_only
        );
    }

    #[test]
    fn each_green_phase_is_less_its_own_sky() {
        let (w, h) = (200usize, 200usize);
        let mut base = star_plane(w, h, (100.0, 100.0), (3000.0, 3.0), 1000.0);
        add_noise(&mut base, 4.0, 3);
        let mask = checker(w, h);
        // The two greens of an RGGB frame sit on even rows (x even + y even) and odd rows; +3 ADU on the odd-row greens.
        let mut shifted = base.clone();
        for py in (1..h).step_by(2) {
            for px in 0..w {
                if mask[py * w + px] {
                    shifted[py * w + px] += 3.0;
                }
            }
        }
        let a = aperture_sums(&base, Some(&mask), w, h, (100.0, 100.0), 12.0, &[], 22.0, 2000.0, 4.5);
        let b = aperture_sums(&shifted, Some(&mask), w, h, (100.0, 100.0), 12.0, &[], 22.0, 2000.0, 4.5);
        assert!(
            (b.sum / a.sum - 1.0).abs() < 5e-3,
            "{} against {}",
            b.sum,
            a.sum
        );
        assert!((b.sky - a.sky - 1.5).abs() < 0.05, "the sky is the phases' mean");
    }

    #[test]
    fn the_grouped_median_follows_a_fractional_level() {
        // Integer data about 100.3: a deterministic uniform spread of 10 levels, rounded.
        let n = 4000usize;
        let mut ints: Vec<f64> = (0..n)
            .map(|i| (100.3 + ((i as f64 + 0.5) / n as f64 - 0.5) * 10.0).round())
            .collect();
        let m = grouped_median(&mut ints);
        assert!((m - 100.3).abs() < 0.05, "integer data: {m}");
        // Steps of 16 about 1604.8: the quantum is read from the data, not taken to be 1.
        let mut steps: Vec<f64> = (0..n)
            .map(|i| {
                let v = 1604.8 + ((i as f64 + 0.5) / n as f64 - 0.5) * 100.0;
                16.0 * (v / 16.0).round()
            })
            .collect();
        let m = grouped_median(&mut steps);
        assert!((m - 1604.8).abs() < 0.8, "steps of 16: {m}");
        // Data that are not quantised: the plain median.
        let mut cont: Vec<f64> = (0..n).map(|i| 50.0 + (i as f64 * 0.7311).sin()).collect();
        let mut again = cont.clone();
        assert_eq!(grouped_median(&mut cont), median_by_selection(&mut again));
        // A single level, and a short sample.
        assert_eq!(grouped_median(&mut [7.0; 5]), 7.0);
        assert!(grouped_median(&mut []).is_nan());
        assert_eq!(grouped_median(&mut [3.0]), 3.0);
    }

    /// Noise of about `sigma` from twelve uniforms (a deterministic stand-in for a Gaussian), from `rng`.
    fn gauss(rng: &mut crate::geometry::ransac::SplitMix64, sigma: f64) -> f64 {
        sigma * ((0..12).map(|_| rng.next_f64()).sum::<f64>() - 6.0)
    }

    /// A camera's plane: integer levels `round(sky + noise + stars)` times `scale` (1 on 16 bits, 4 on 14, 16 on 12), a
    /// round Gaussian star of FWHM 3 at each of `stars`.
    fn integer_plane(
        w: usize,
        h: usize,
        sky: f64,
        sigma: f64,
        scale: f64,
        stars: &[(f64, f64, f64)],
        seed: u64,
    ) -> Vec<f32> {
        let mut rng = crate::geometry::ransac::SplitMix64(seed);
        let s2 = 2.0 * (3.0f64 / 2.3548).powi(2);
        (0..w * h)
            .map(|i| {
                let (px, py) = ((i % w) as f64, (i / w) as f64);
                let star: f64 = stars
                    .iter()
                    .map(|&(x, y, a)| a * (-((px - x).powi(2) + (py - y).powi(2)) / s2).exp())
                    .sum();
                ((sky + gauss(&mut rng, sigma) + star).round() * scale) as f32
            })
            .collect()
    }

    /// Two apertures as bits, NaN equal to NaN.
    fn aperture_bits(a: &ListAperture) -> Vec<u64> {
        let mut v = vec![a.sum.to_bits(), a.sky.to_bits(), a.sky_scatter.to_bits(), a.peak.to_bits()];
        v.extend(a.extra_sums.iter().map(|x| x.to_bits()));
        v.push(u64::from(a.on_frame));
        v
    }

    /// The cost fix moves no bit: squared distances in place of `hypot`, the O(n) gap search in place of the copy and
    /// sort, pre-sized vectors. The aperture pass is compared with the first round's own arithmetic ([`aperture_sums_r0`])
    /// on the same pixels, mono and mosaic, 16-, 14- and 12-bit data (quantum 1, 4, 16), a noise under one quantum (the
    /// window holds one level: the quantum's fallback runs), centres on whole and half pixels and a fractional ones,
    /// several radii, a pixel that is not finite on a site and off it, and a disc at the frame's edge.
    #[test]
    fn the_cost_fix_moves_no_bit_of_the_aperture_pass() {
        let (w, h) = (130usize, 130usize);
        let stars = [(64.3, 63.8, 3000.0), (40.5, 90.0, 1500.0)];
        let mask = checker(w, h);
        let centres = [
            (64.3, 63.8),
            (64.0, 64.0),
            (64.5, 64.5),
            (40.5, 90.0),
            (60.77, 70.13),
            (36.0, 36.0),
            (35.2, 94.9),
            (20.0, 20.0),
            (3.0, 60.0),
            (95.0, 40.0),
        ];
        let setups: [(f64, f64, &[f64], f64, f64, f64); 4] = [
            (12.0, 22.0, &[9.0, 18.0], 2000.0, 4.5, 1.0),
            (3.2, 6.0, &[2.0, 4.5], 400.0, 2.5, 0.0),
            (9.0, 15.0, &[6.0], 900.0, 4.5, 3.0),
            (0.6, 3.0, &[], 120.0, 0.0, 2.0),
        ];
        let mut compared = 0;
        for (scale, sigma, sky) in [
            (1.0, 25.0, 1000.3),
            (1.0, 1.5, 1000.3),
            (1.0, 0.3, 700.0),
            (4.0, 40.0, 1000.3),
            (4.0, 2.0, 1000.3),
            (16.0, 60.0, 2000.0),
            (16.0, 3.0, 2000.0),
        ] {
            let plane = integer_plane(w, h, sky, sigma, scale, &stars, 17 + sigma as u64);
            for with_mask in [false, true] {
                let m = with_mask.then_some(mask.as_slice());
                for &(radius, start, extra, area, peak_r, _) in &setups {
                    for &c in &centres {
                        let new = aperture_sums(&plane, m, w, h, c, radius, extra, start, area, peak_r);
                        let old = aperture_sums_r0(&plane, m, w, h, c, radius, extra, start, area, peak_r);
                        assert_eq!(
                            aperture_bits(&new),
                            aperture_bits(&old),
                            "scale {scale} sigma {sigma} mask {with_mask} centre {c:?} radius {radius}: {new:?} against {old:?}"
                        );
                        compared += usize::from(new.on_frame);
                    }
                }
            }
        }
        assert!(compared > 400, "the comparison ran on {compared} usable apertures");
        // A pixel that is not finite: on a green site inside the disc the aperture is refused; off a site it is not,
        // and in the annulus it is left out of the sky.
        let mut plane = integer_plane(w, h, 1000.3, 25.0, 1.0, &stars, 3);
        let (cx, cy) = (64usize, 64usize);
        for (px, py) in [(cx + 3, cy + 1), (cx + 3, cy), (cx + 20, cy + 5)] {
            let was = plane[py * w + px];
            plane[py * w + px] = f32::NAN;
            for with_mask in [false, true] {
                let m = with_mask.then_some(mask.as_slice());
                let new = aperture_sums(&plane, m, w, h, (64.3, 63.8), 12.0, &[9.0], 22.0, 2000.0, 4.5);
                let old = aperture_sums_r0(&plane, m, w, h, (64.3, 63.8), 12.0, &[9.0], 22.0, 2000.0, 4.5);
                assert_eq!(aperture_bits(&new), aperture_bits(&old), "nan at {px},{py} mask {with_mask}");
            }
            plane[py * w + px] = was;
        }
    }

    /// The quantum's two paths and the plain median, against the first round's quantum on the same values: a wide spread
    /// (the window holds neighbouring levels: the window path), one level over 101 values (the O(n) neighbour search),
    /// one level and nothing else, float data.
    #[test]
    fn the_quantum_reads_its_window_and_its_fallback_as_the_first_round_did() {
        for q in [1.0, 4.0, 16.0] {
            // 4 000 values over 400 levels of `q`: about ten to a level, so the 101 nearest the median span a dozen.
            let n = 4000usize;
            let levels = |i: usize| q * (1500.0 + (i * 400 / n) as f64);
            let mut v: Vec<f64> = (0..n).map(levels).collect();
            let m = grouped_median(&mut v);
            assert!((m - (q * 1700.0 - 0.5 * q + 0.5 * q)).abs() <= q, "q {q}: {m}");
            let mut a: Vec<f64> = (0..n).map(levels).collect();
            let mut b = a.clone();
            assert_eq!(quantum(&mut a), Some(q), "q {q}: the window holds adjacent levels");
            assert_eq!(quantum(&mut a), quantum_r0(&mut b));
            assert_eq!(grouped_median(&mut a).to_bits(), grouped_median_r0(&mut b).to_bits(), "q {q}");
            // A gap inside the window: no value on every seventh level near the median (the window's smallest gap is
            // still the quantum, the others are whole multiples of it).
            let mut gapped: Vec<f64> = (0..n)
                .map(|i| 1500 + (i * 400 / n))
                .filter(|l| l % 7 != 0)
                .flat_map(|l| std::iter::repeat(q * l as f64).take(10))
                .collect();
            let mut gapped_r0 = gapped.clone();
            assert_eq!(quantum(&mut gapped), Some(q), "q {q}: a missing level inside the window");
            assert_eq!(quantum(&mut gapped), quantum_r0(&mut gapped_r0));
            assert_eq!(
                grouped_median(&mut gapped).to_bits(),
                grouped_median_r0(&mut gapped_r0).to_bits()
            );
            // One level holds the whole window (the noise is under a quantum): the neighbours give the quantum.
            let mut flat: Vec<f64> = std::iter::repeat(q * 100.0).take(1900).collect();
            flat.extend(std::iter::repeat(q * 99.0).take(50));
            flat.extend(std::iter::repeat(q * 101.0).take(50));
            let mut flat_r0 = flat.clone();
            assert_eq!(quantum(&mut flat), Some(q), "q {q}: the fallback");
            assert_eq!(quantum(&mut flat), quantum_r0(&mut flat_r0));
            let m = grouped_median(&mut flat);
            assert!((m - 100.0 * q).abs() < 1e-9 * q, "q {q}: balanced shoulders put the median on the level: {m}");
            assert_eq!(m.to_bits(), grouped_median_r0(&mut flat_r0).to_bits());
            // One shoulder only: the level above.
            let mut one: Vec<f64> = std::iter::repeat(q * 100.0).take(1950).collect();
            one.extend(std::iter::repeat(q * 101.0).take(50));
            let mut one_r0 = one.clone();
            assert_eq!(quantum(&mut one), Some(q));
            let m = grouped_median(&mut one);
            assert!((m - q * (99.5 + 1000.0 / 1950.0)).abs() < 1e-9 * q, "q {q}: {m}");
            assert_eq!(m.to_bits(), grouped_median_r0(&mut one_r0).to_bits());
        }
        // A flat annulus: no neighbour at all, nothing to group, the plain median.
        let mut flat = vec![123.0; 700];
        assert_eq!(quantum(&mut flat), None);
        assert_eq!(grouped_median(&mut flat), 123.0);
        // Float data: no whole multiples, the plain median.
        let float: Vec<f64> = (0..4000).map(|i| 5000.0 + 30.0 * (i as f64 * 0.7311).sin()).collect();
        let (mut a, mut b) = (float.clone(), float);
        assert_eq!(quantum(&mut a), None);
        assert_eq!(grouped_median(&mut a), median_by_selection(&mut b));
        // Fewer values than the window.
        let mut few = vec![5.0, 6.0, 6.0, 7.0, 6.0, 5.0, 9.0];
        let mut few_r0 = few.clone();
        assert_eq!(quantum(&mut few), quantum_r0(&mut few_r0));
    }

    /// A lattice coded in `f32` is still quantised: a 12-bit camera's float file (`k` of 4095, scaled by the reader to
    /// 65535: a quantum of 16.0037 ADU, each level rounded to the f32 grid, an ulp or two of 2.4e-4 at 3 000 ADU) has
    /// every gap a whole multiple of the quantum, however far the levels run from the window's lowest (a window of 101 values over as many levels, as on a bright, noisy sky). The first round
    /// measured each value from that lowest one, so the rounding accumulated past its 1e-3 some levels out and the
    /// sky fell back to the plain median.
    #[test]
    fn an_f32_coded_lattice_is_still_quantised() {
        let step = 65535.0 / 4095.0;
        let levels: Vec<f64> = (180..300u32).map(|k| f64::from((f64::from(k) * step) as f32)).collect();
        let gaps: Vec<f64> = levels.windows(2).map(|p| p[1] - p[0]).collect();
        assert!(
            gaps.iter().any(|g| (g - gaps[0]).abs() > 1e-6),
            "premise: the levels are not evenly spaced to the bit"
        );
        let values = || -> Vec<f64> { levels.iter().flat_map(|&l| std::iter::repeat(l).take(1)).collect() };
        let q = quantum(&mut values()).expect("quantised");
        assert!((q - step).abs() < 1e-3, "{q}");
        assert!(quantum_r0(&mut values()).is_none(), "the first round's origin test lost it");
        let m = grouped_median(&mut values());
        assert!((m - levels[levels.len() / 2]).abs() < step, "{m}");
    }

    // ---- The aperture pass as the first round wrote it (hypot, a full copy and sort in the quantum's fallback), kept
    // as the bit reference of the cost fix. ----

    fn disc_share_r0(px: f64, py: f64, d: f64, x: f64, y: f64, r: f64) -> f64 {
        if d <= r - 0.75 {
            return 1.0;
        }
        if d >= r + 0.75 {
            return 0.0;
        }
        let mut inside = 0u32;
        for i in 0..4 {
            for j in 0..4 {
                let sx = px - 0.375 + 0.25 * f64::from(i);
                let sy = py - 0.375 + 0.25 * f64::from(j);
                if (sx - x).hypot(sy - y) <= r {
                    inside += 1;
                }
            }
        }
        f64::from(inside) / 16.0
    }

    fn quantum_r0(v: &mut [f64]) -> Option<f64> {
        let n = v.len();
        let mid = n / 2;
        let mut window: Vec<f64> = Vec::with_capacity(2 * QUANTUM_HALF_WINDOW + 1);
        window.push(v[mid]);
        let (lower, rest) = v.split_at_mut(mid);
        let upper = &mut rest[1..];
        if lower.len() > QUANTUM_HALF_WINDOW {
            let k = lower.len() - QUANTUM_HALF_WINDOW;
            lower.select_nth_unstable_by(k, f64::total_cmp);
            window.extend_from_slice(&lower[k..]);
        } else {
            window.extend_from_slice(lower);
        }
        if upper.len() > QUANTUM_HALF_WINDOW {
            upper.select_nth_unstable_by(QUANTUM_HALF_WINDOW, f64::total_cmp);
            window.extend_from_slice(&upper[..QUANTUM_HALF_WINDOW]);
        } else {
            window.extend_from_slice(upper);
        }
        let smallest_gap = |w: &mut Vec<f64>| {
            w.sort_by(f64::total_cmp);
            w.windows(2)
                .map(|p| p[1] - p[0])
                .filter(|&d| d > 0.0)
                .fold(None, |best: Option<f64>, d| Some(best.map_or(d, |b| b.min(d))))
        };
        let q = match smallest_gap(&mut window) {
            Some(q) => q,
            None => {
                let mut all: Vec<f64> = v.to_vec();
                smallest_gap(&mut all)?
            }
        };
        let origin = window[0];
        let whole = |x: f64| {
            let r = (x - origin) / q;
            (r - r.round()).abs() <= 1e-3
        };
        (q.is_finite() && q > 0.0 && window.iter().all(|&x| whole(x))).then_some(q)
    }


    fn grouped_median_r0(v: &mut [f64]) -> f64 {
        let m = median_by_selection(v);
        if v.is_empty() {
            return m;
        }
        let Some(q) = quantum_r0(v) else {
            return m;
        };
        // The median's level on the lattice of the data (the values are multiples of `q` about any one of them).
        let origin = v[v.len() / 2];
        let level = origin + ((m - origin) / q).round() * q;
        let half = 0.5 * q;
        let below = v.iter().filter(|&&x| x < level - half).count() as f64;
        let equal = v.iter().filter(|&&x| (x - level).abs() < half).count() as f64;
        if equal == 0.0 {
            return m;
        }
        level - half + q * (v.len() as f64 / 2.0 - below) / equal
    }


    fn aperture_sums_r0(
        working: &[f32],
        mask: Option<&[bool]>,
        w: usize,
        h: usize,
        (x, y): (f64, f64),
        radius: f64,
        extra_radii: &[f64],
        annulus_start: f64,
        annulus_area: f64,
        peak_radius: f64,
    ) -> ListAperture {
        let unusable = || ListAperture {
            sum: f64::NAN,
            extra_sums: vec![f64::NAN; extra_radii.len()],
            sky: f64::NAN,
            sky_scatter: f64::NAN,
            peak: f64::NAN,
            on_frame: false,
        };
        let r_out = (annulus_start * annulus_start + annulus_area / std::f64::consts::PI).sqrt();
        let r_max = extra_radii.iter().copied().fold(radius, f64::max);
        let reach = r_out.max(r_max + 0.75).max(peak_radius);
        if !(x.is_finite() && y.is_finite() && reach.is_finite()) {
            return unusable();
        }
        let (x0, x1) = ((x - reach).floor(), (x + reach).ceil());
        let (y0, y1) = ((y - reach).floor(), (y + reach).ceil());
        if x0 < 0.0 || y0 < 0.0 || x1 > (w - 1) as f64 || y1 > (h - 1) as f64 {
            return unusable();
        }
        let mosaic = mask.is_some();
        let phase_of = |px: usize, py: usize| if mosaic { (py & 1) * 2 + (px & 1) } else { 0 };
        let mut sky: [Vec<f64>; 4] = Default::default();
        // (px, py, phase, value, on a site, distance) of every pixel a disc can touch.
        let mut inner: Vec<(f64, f64, usize, f64, bool, f64)> = Vec::new();
        let mut peak = f64::NAN;
        for py in y0 as usize..=y1 as usize {
            for px in x0 as usize..=x1 as usize {
                let d = (px as f64 - x).hypot(py as f64 - y);
                let i = py * w + px;
                let v = f64::from(working[i]);
                let site = mask.map_or(true, |m| m[i]);
                if d >= annulus_start && d <= r_out && site && v.is_finite() {
                    sky[phase_of(px, py)].push(v);
                }
                if d <= peak_radius && site && v.is_finite() && !(v <= peak) {
                    peak = v;
                }
                if d < r_max + 0.75 {
                    if site && !v.is_finite() {
                        return unusable();
                    }
                    inner.push((px as f64, py as f64, phase_of(px, py), v, site, d));
                }
            }
        }
        let mut med = [f64::NAN; 4];
        let mut dev: Vec<f64> = Vec::new();
        for (p, s) in sky.iter_mut().enumerate() {
            if s.is_empty() {
                continue;
            }
            med[p] = grouped_median_r0(s);
            dev.extend(s.iter().map(|v| (v - med[p]).abs()));
        }
        if dev.is_empty() {
            return unusable();
        }
        let sky_scatter = 1.4826 * median_by_selection(&mut dev);
        let used: Vec<f64> = med.iter().copied().filter(|m| m.is_finite()).collect();
        let sky_level = used.iter().sum::<f64>() / used.len() as f64;
        let sum_at = |r: f64| {
            let (mut sum, mut wg, mut wa) = (0.0, 0.0, 0.0);
            for &(px, py, phase, v, site, d) in &inner {
                let share = disc_share_r0(px, py, d, x, y, r);
                if share == 0.0 {
                    continue;
                }
                wa += share;
                if site && med[phase].is_finite() {
                    sum += share * (v - med[phase]);
                    wg += share;
                }
            }
            if wg > 0.0 {
                sum * wa / wg
            } else {
                f64::NAN
            }
        };
        ListAperture {
            sum: sum_at(radius),
            extra_sums: extra_radii.iter().map(|&r| sum_at(r)).collect(),
            sky: sky_level,
            sky_scatter,
            peak,
            on_frame: true,
        }
    }


}
