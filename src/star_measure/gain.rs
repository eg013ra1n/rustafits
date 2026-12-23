//! The frame's gain, one for the whole frame (starloom #5, E4 and OY1 step 3; spec §4.3).
//!
//! The star SNR's shot term, the fit's pixel weights and its clipping, and the aperture correction all read the gain
//! `g` (e⁻ per working ADU): a pixel of level `x` above the sky has variance `σ² + x / g`. One rule gives it, and the
//! rule records which of its four sources answered ([`GainSource`]):
//!
//! 1. **Stated.** The domain's own gain (header `EGAIN`, in the data's units, [`Domain::gain_e_per_working_adu`]).
//! 2. **Cells.** On a raw frame, the photon-transfer slope across the frame's own background cells ([`cell_gain`]):
//!    for each 64 px cell the level (median) and the pixel variance from neighbour differences, the cells grouped into
//!    32 equal-count level bins, and `var = c + level / g` fitted by weighted least squares with one round that drops
//!    the bins more than 4 standard errors off the line (Janesick 2007). Only the slope is read, so a pedestal (bias
//!    offset, read noise, dark) moves the intercept and not the gain.
//! 3. **Sky ratio.** On a calibrated frame (its bias and dark are removed, so the cells' curve is not the camera's), or
//!    when the cells' estimate fails: `g = sky / σ²`, the sky level over its variance, which holds for a sky-limited
//!    pixel (Howell 1989, the CCD equation without read noise; Merline & Howell 1995). Read noise makes it low, which
//!    is a conservative shot term. A raw frame's sky carries the bias pedestal, which biases this ratio high, so the
//!    raw frame goes through the cells first.
//! 4. **Fallback.** 16 000 e⁻ per calibrated unit on a calibrated frame, 1.0 e⁻ per ADU on a raw one.
//!
//! The gain is never "sky only" (an infinite gain that drops the shot term): a frame whose header says nothing reads
//! the same shot term as one whose header does, so two identical cameras read the same star SNR whether or not the
//! capture software writes `EGAIN` (controller, 2026-12-12, V1b R7a).
//!
//! # References
//!
//! - Janesick, J. R. (2007). *Photon Transfer: DN → λ*. SPIE Press. (As cited by the diag code; not checked.)
//! - Howell, S. B. (1989). Two-dimensional aperture photometry: signal-to-noise ratio of point-source observations and
//!   optimal data-extraction techniques. *Publications of the Astronomical Society of the Pacific*, 101, 616.
//!   doi:10.1086/132477
//! - Merline, W. J., & Howell, S. B. (1995). A realistic model for point-sources imaged on array detectors: The model
//!   and initial results. *Experimental Astronomy*, 6, 163.

use std::sync::Arc;

use rayon::prelude::*;
#[cfg(feature = "serde")]
use serde::{Deserialize, Serialize};

use super::domain::{Domain, NoiseModel, SkyLevel, ADU_SCALE};
use super::fit::window::median;

/// The fallback gain of a calibrated frame, e⁻ per calibrated unit.
pub(crate) const FALLBACK_E_PER_CALIBRATED_UNIT: f64 = 16_000.0;
/// The fallback gain of a raw frame, e⁻ per ADU.
pub(crate) const FALLBACK_E_PER_ADU: f64 = 1.0;
/// The side of a background cell, px.
const CELL_PX: usize = 64;
/// The fewest cells the photon-transfer curve is read from (also the fewest that survive the cell filters).
const MIN_CELLS: usize = 64;
/// The level bins the cells are grouped into (equal counts).
const LEVEL_BINS: usize = 32;
/// A bin farther than this many standard errors from the line is dropped, once.
const DROP_SE: f64 = 4.0;
/// A cell's pixel differences are clipped at this many σ (from their MAD) before their variance is taken.
const DIFF_CLIP_SIGMA: f64 = 4.0;
/// A Gaussian's σ per MAD.
const MAD_TO_SIGMA: f64 = 1.4826;

/// Which source gave a frame's gain.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[cfg_attr(feature = "serde", serde(rename_all = "camelCase"))]
pub enum GainSource {
    /// The domain's own gain (header `EGAIN`).
    Stated,
    /// The photon-transfer slope over the frame's background cells (a raw frame without a stated gain).
    Cells,
    /// The sky level over its variance.
    SkyRatio,
    /// The fixed fallback: 16 000 e⁻ per calibrated unit, 1.0 e⁻ per raw ADU.
    Fallback,
}

/// The frame's gain in e⁻ per working ADU and the source that gave it. `working` is the plane in working units
/// ([`super::domain::to_working_units`]), `mask` its present pixels (`true` = present, `false` = absent), `sat_level`
/// the level from which a pixel is left out of the cells (infinite when the plane has no clipped level), `sky` the
/// native plane's sky ([`SkyLevel`], in the plane's own units) and `noise` the working plane's noise. See the module
/// for the rule; the result is finite and positive.
///
/// The record's two calls, which the driver must repeat to keep the gain's bits:
///
/// - **Mono:** `working` is the plane, `mask` its mask, `sat_level` the plane's saturation level
///   (`plane::saturation_level`: the plane's maximum when at least two pixels sit at it, a calibrated plane's clip floor
///   when nothing ties and its cores certify one (Athenaeum #35), else infinite); `sky` and `noise` are the plane's.
/// - **OSC (a mosaic):** the gain is read on the green phase plane (one green site per 2 × 2 cell, in working units)
///   with NO mask (`None`) and `sat_level` infinite, and `sky` and `noise` are that phase plane's. The mosaic's own
///   `sat_level` and its green-site mask go to the fits only: passing them here would drop the plane's maximum pixels
///   from the cells and move the slope's bits on a raw frame without `EGAIN` that has two or more saturated green
///   pixels (3aaab3a `oy.rs` 1269-1276).
#[allow(clippy::too_many_arguments)]
pub(crate) fn frame_gain(
    working: &[f32],
    w: usize,
    h: usize,
    mask: Option<&[bool]>,
    sat_level: f64,
    domain: &Domain,
    sky: &SkyLevel,
    noise: &NoiseModel,
    pool: Option<&Arc<rayon::ThreadPool>>,
) -> (f64, GainSource) {
    if let Some(g) = domain.gain_e_per_working_adu() {
        return (g, GainSource::Stated);
    }
    if matches!(domain, Domain::RawAdu { .. }) {
        if let Some(g) = cell_gain(working, mask, w, h, sat_level, pool) {
            return (g, GainSource::Cells);
        }
    }
    if let Some(g) = sky_ratio_gain(sky, domain, noise.sigma) {
        return (g, GainSource::SkyRatio);
    }
    (fallback_gain(domain), GainSource::Fallback)
}

/// The fixed fallback, e⁻ per working ADU.
fn fallback_gain(domain: &Domain) -> f64 {
    match domain {
        Domain::Calibrated { .. } => FALLBACK_E_PER_CALIBRATED_UNIT / ADU_SCALE as f64,
        Domain::RawAdu { .. } => FALLBACK_E_PER_ADU,
    }
}

/// The sky level over its variance in working units, `sky / σ²`; `None` unless both are positive and finite.
///
/// The final `.filter` is the port's own guard: the record (`oy.rs` ~3511) takes any `Some(g)` as the sky ratio, so a
/// sky or noise of infinity, or a σ under about 1e-154 (σ² underflows), would give it an infinite gain, i.e. sky only.
/// The record's inputs never reach it (the sky median is finite and non-negative, σ is MRS's f32 σ or N* or 0, which is
/// refused), so no real frame reads a different bit.
fn sky_ratio_gain(sky: &SkyLevel, domain: &Domain, sigma: f64) -> Option<f64> {
    let scale = match domain {
        Domain::Calibrated { .. } => ADU_SCALE as f64,
        Domain::RawAdu { .. } => 1.0,
    };
    let s = sky.median * scale;
    (s > 0.0 && sigma > 0.0).then(|| s / (sigma * sigma)).filter(|g| g.is_finite() && *g > 0.0)
}

#[inline]
fn present(data: &[f32], mask: Option<&[bool]>, i: usize) -> bool {
    data[i].is_finite() && mask.map_or(true, |m| m[i])
}

/// The gain from the photon-transfer curve read across the frame's background cells (Janesick 2007; its spatial form,
/// one exposure's cells at different sky and nebula levels). Per [`CELL_PX`] cell: the level (median of the present
/// pixels below `sat`) and the pixel variance from horizontal neighbour differences (smooth structure cancels in a
/// difference): a 4σ-clipped mean square about their median, halved. The cells are grouped into [`LEVEL_BINS`]
/// equal-count level bins (median level and variance per bin); `var = c + level / g` by weighted least squares (weights
/// `n / V²`), one round dropping the bins off the line by more than [`DROP_SE`] standard errors. `None` when fewer
/// than [`MIN_CELLS`] cells remain or the slope is not positive.
pub(crate) fn cell_gain(
    data: &[f32],
    mask: Option<&[bool]>,
    w: usize,
    h: usize,
    sat: f64,
    pool: Option<&Arc<rayon::ThreadPool>>,
) -> Option<f64> {
    let (cw, ch) = (w / CELL_PX, h / CELL_PX);
    if cw * ch < MIN_CELLS {
        return None;
    }
    let run = || -> Vec<(f64, f64)> {
        (0..cw * ch)
            .into_par_iter()
            .map_init(
                || (Vec::<f64>::new(), Vec::<f64>::new()),
                |(lv, dv), c| {
                    let (x0, y0) = ((c % cw) * CELL_PX, (c / cw) * CELL_PX);
                    lv.clear();
                    dv.clear();
                    for y in y0..y0 + CELL_PX {
                        let row = y * w;
                        for x in x0..x0 + CELL_PX - 1 {
                            let (i, j) = (row + x, row + x + 1);
                            if !(present(data, mask, i) && present(data, mask, j)) {
                                continue;
                            }
                            let (a, b) = (data[i] as f64, data[j] as f64);
                            if a >= sat || b >= sat {
                                continue;
                            }
                            lv.push(a);
                            dv.push(b - a);
                        }
                    }
                    if lv.len() < CELL_PX * CELL_PX / 4 {
                        return (f64::NAN, f64::NAN);
                    }
                    let level = median(lv);
                    // the differences' variance: a clipped mean square about their median (σ from the MAD), so an
                    // integer frame's quantized MAD does not step the curve
                    let md = median(&mut dv.clone());
                    lv.clear();
                    lv.extend(dv.iter().map(|v| (v - md).abs()));
                    let s = MAD_TO_SIGMA * median(lv);
                    let (mut ss, mut nn) = (0.0, 0usize);
                    for v in dv.iter() {
                        let d = v - md;
                        if d.abs() <= DIFF_CLIP_SIGMA * s.max(1e-12) {
                            ss += d * d;
                            nn += 1;
                        }
                    }
                    (level, ss / nn.max(1) as f64 / 2.0)
                },
            )
            .filter(|v| v.0.is_finite() && v.1.is_finite() && v.1 > 0.0)
            .collect()
    };
    let mut cells = match pool {
        Some(p) => p.install(run),
        None => run(),
    };
    if cells.len() < MIN_CELLS {
        return None;
    }
    cells.sort_by(|a, b| a.0.total_cmp(&b.0));
    let per = cells.len() / LEVEL_BINS;
    // (median level, median variance, cells) per bin
    let mut rows: Vec<(f64, f64, f64)> = Vec::with_capacity(LEVEL_BINS);
    for k in 0..LEVEL_BINS {
        let chunk = &cells[k * per..if k + 1 == LEVEL_BINS { cells.len() } else { (k + 1) * per }];
        let mut l: Vec<f64> = chunk.iter().map(|v| v.0).collect();
        let mut v: Vec<f64> = chunk.iter().map(|v| v.1).collect();
        rows.push((median(&mut l), median(&mut v), chunk.len() as f64));
    }
    // the line `var = a + b · level` over the kept bins: (a, b)
    let fit = |keep: &[bool]| -> Option<(f64, f64)> {
        let (mut s0, mut s1, mut s2, mut t0, mut t1) = (0.0, 0.0, 0.0, 0.0, 0.0);
        for (r, &k) in rows.iter().zip(keep) {
            if !k {
                continue;
            }
            let wt = r.2 / (r.1 * r.1).max(1e-300);
            s0 += wt;
            s1 += wt * r.0;
            s2 += wt * r.0 * r.0;
            t0 += wt * r.1;
            t1 += wt * r.0 * r.1;
        }
        let det = s0 * s2 - s1 * s1;
        if !(det > 0.0) {
            return None;
        }
        let b = (s0 * t1 - s1 * t0) / det;
        let a = (t0 - b * s1) / s0;
        Some((a, b))
    };
    let mut keep = vec![true; rows.len()];
    let (a, b) = fit(&keep)?;
    // a bin's variance estimate has variance 2 V² / n, so its standard error is √(2 / n) · V
    for (r, k) in rows.iter().zip(keep.iter_mut()) {
        let pred = a + b * r.0;
        let se_r = (2.0 / r.2).sqrt() * pred.abs();
        if (r.1 - pred).abs() > DROP_SE * se_r {
            *k = false;
        }
    }
    let (_, b) = fit(&keep)?;
    (b > 0.0).then(|| 1.0 / b)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geometry::ransac::SplitMix64;
    use crate::star_measure::domain::NoiseSource;

    fn sky(median: f64) -> SkyLevel {
        SkyLevel {
            median,
            mad: 0.0,
            median_mean_dev: 0.0,
            location: median,
            scale: 1.0,
            noise_scale_low: 1.0,
            noise_scale_high: 1.0,
        }
    }

    fn noise(sigma: f64) -> NoiseModel {
        NoiseModel { sigma, source: NoiseSource::Mrs, m_star: 0.0, n_star: 0.0 }
    }

    fn raw(gain: Option<f64>) -> Domain {
        Domain::RawAdu { clip: 65535.0, full_scale: 65535.0, gain_e_per_adu: gain }
    }

    /// A raw frame of integer ADU whose electrons are Poisson with mean `level · gain` and whose level climbs
    /// from `lo` to `hi` ADU corner to corner; the Poisson draw is its normal approximation (exact mean and variance,
    /// indistinguishable at 1000 e⁻ and more), then divided by the gain and rounded to ADU.
    fn poisson_frame(n: usize, gain: f64, lo: f64, hi: f64, seed: u64) -> Vec<f32> {
        let mut rng = SplitMix64(seed);
        let mut normal = move || {
            let (u1, u2) = (rng.next_f64().max(1e-12), rng.next_f64());
            (-2.0 * u1.ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos()
        };
        (0..n * n)
            .map(|i| {
                let (x, y) = ((i % n) as f64, (i / n) as f64);
                let level = lo + (hi - lo) * (x + y) / (2.0 * n as f64);
                let e = level * gain;
                ((e + e.sqrt() * normal()) / gain).round() as f32
            })
            .collect()
    }

    #[test]
    fn the_stated_gain_wins() {
        // a frame that would read 2.0 from its cells; the header's 1.25 is taken
        let n = 1024;
        let d = poisson_frame(n, 2.0, 500.0, 5000.0, 3);
        let (g, src) = frame_gain(&d, n, n, None, f64::INFINITY, &raw(Some(1.25)), &sky(500.0), &noise(10.0), None);
        assert_eq!((g, src), (1.25, GainSource::Stated));
        // a calibrated frame states e⁻ per calibrated unit; the working unit is `ADU_SCALE` times smaller
        let cal = Domain::Calibrated { gain_e_per_unit: Some(65535.0 * 1.5), ceiling: None };
        let (g, src) = frame_gain(&d, n, n, None, f64::INFINITY, &cal, &sky(0.01), &noise(10.0), None);
        assert_eq!(src, GainSource::Stated);
        assert!((g - 1.5).abs() < 1e-12, "{g}");
        // a stated gain that is no number is no statement
        let (_, src) = frame_gain(&d, n, n, None, f64::INFINITY, &raw(Some(f64::NAN)), &sky(500.0), &noise(10.0), None);
        assert_ne!(src, GainSource::Stated);
        let (_, src) = frame_gain(&d, n, n, None, f64::INFINITY, &raw(Some(0.0)), &sky(500.0), &noise(10.0), None);
        assert_ne!(src, GainSource::Stated);
    }

    #[test]
    fn a_raw_frame_without_egain_reads_the_photon_transfer_slope() {
        let n = 1024;
        let d = poisson_frame(n, 2.0, 500.0, 5000.0, 3);
        // the sky ratio alone would read the pedestal-free sky over the noise: here 500 / 10² = 5, not 2
        let (g, src) = frame_gain(&d, n, n, None, f64::INFINITY, &raw(None), &sky(500.0), &noise(10.0), None);
        assert_eq!(src, GainSource::Cells);
        assert!((g - 2.0).abs() < 0.05 * 2.0, "gain {g}");
        // a pedestal moves the intercept, not the slope
        let shifted: Vec<f32> = d.iter().map(|v| v + 1000.0).collect();
        let (g2, src2) = frame_gain(&shifted, n, n, None, f64::INFINITY, &raw(None), &sky(1500.0), &noise(10.0), None);
        assert_eq!(src2, GainSource::Cells);
        assert!((g2 - 2.0).abs() < 0.05 * 2.0, "gain with a pedestal {g2}");
    }

    #[test]
    fn a_raw_frame_whose_cells_fail_takes_the_sky_ratio() {
        // too few cells (a 256 px frame holds 16)
        let n = 256;
        let d = poisson_frame(n, 2.0, 500.0, 5000.0, 3);
        let (g, src) = frame_gain(&d, n, n, None, f64::INFINITY, &raw(None), &sky(500.0), &noise(10.0), None);
        assert_eq!(src, GainSource::SkyRatio);
        assert_eq!(g, 500.0 / 100.0);
        // enough cells, but the mask leaves none
        let n = 1024;
        let d = poisson_frame(n, 2.0, 500.0, 5000.0, 3);
        let none = vec![false; n * n];
        let (_, src) = frame_gain(&d, n, n, Some(&none), f64::INFINITY, &raw(None), &sky(500.0), &noise(10.0), None);
        assert_eq!(src, GainSource::SkyRatio);
        // enough cells, but every pixel is at or over the saturation level
        let (_, src) = frame_gain(&d, n, n, None, 0.0, &raw(None), &sky(500.0), &noise(10.0), None);
        assert_eq!(src, GainSource::SkyRatio);
    }

    #[test]
    fn a_calibrated_frame_without_egain_takes_the_sky_ratio() {
        // a frame that the cells could read (it is a raw-looking Poisson plane) is not read: the calibrated rule is the ratio
        let n = 1024;
        let d = poisson_frame(n, 2.0, 500.0, 5000.0, 3);
        let cal = Domain::Calibrated { gain_e_per_unit: None, ceiling: None };
        // sky 0.01 calibrated units = 655.35 working ADU, noise 10: 655.35 / 100
        let (g, src) = frame_gain(&d, n, n, None, f64::INFINITY, &cal, &sky(0.01), &noise(10.0), None);
        assert_eq!(src, GainSource::SkyRatio);
        assert!((g - 0.01 * 65535.0 / 100.0).abs() < 1e-12, "{g}");
    }

    #[test]
    fn the_gain_is_never_sky_only() {
        let n = 128;
        let d = vec![0.0f32; n * n];
        let cal = Domain::Calibrated { gain_e_per_unit: None, ceiling: None };
        // no usable sky or noise: the fallbacks, finite and positive
        // (the last three reach the port's own non-finite filter: the record's `s > 0 && sigma > 0` lets them through)
        for (s, sg) in [
            (0.0, 10.0),
            (-5.0, 10.0),
            (500.0, 0.0),
            (f64::NAN, 10.0),
            (500.0, f64::NAN),
            (f64::INFINITY, 10.0),
            (500.0, f64::INFINITY),
            (500.0, 1e-200),
        ] {
            let (g, src) = frame_gain(&d, n, n, None, f64::INFINITY, &raw(None), &sky(s), &noise(sg), None);
            assert_eq!((g, src), (1.0, GainSource::Fallback), "raw sky {s} sigma {sg}");
            let (g, src) = frame_gain(&d, n, n, None, f64::INFINITY, &cal, &sky(s), &noise(sg), None);
            assert_eq!(src, GainSource::Fallback, "calibrated sky {s} sigma {sg}");
            assert!((g - 16_000.0 / 65535.0).abs() < 1e-12, "{g}");
        }
        // and whatever the answer, it is a finite positive number
        for dom in [raw(None), raw(Some(2.0)), cal] {
            let (g, _) = frame_gain(&d, n, n, None, f64::INFINITY, &dom, &sky(100.0), &noise(3.0), None);
            assert!(g.is_finite() && g > 0.0, "{g}");
        }
    }
}
