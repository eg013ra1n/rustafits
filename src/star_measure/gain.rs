//! The gain of a frame, in electrons per ADU.
//!
//! The star SNR, the weights of the fit and the aperture correction all need it: a pixel of level `x` above the sky has the
//! variance `σ² + x / g`. [`GainSource`] records where it came from, in this order:
//!
//! 1. **Stated.** The gain the caller states or the file's header does ([`Domain::gain_e_per_working_adu`]).
//! 2. **Cells.** On a raw frame, the slope of the pixel variance against the level over the background: 64 px cells are
//!    grouped into 32 bins of level, and `var = c + level / g` is fitted by weighted least squares, once more without the
//!    bins more than 4 standard errors off the line (Janesick 2007). Only the slope is read, so the bias offset and the read
//!    noise do not matter.
//! 3. **Sky ratio.** On a calibrated frame, or when the cells give no answer: `g = sky / σ²`, which holds where the noise is
//!    the sky's (Howell 1989; Merline & Howell 1995). Read noise makes it too low, a bias pedestal too high.
//! 4. **None.** The sky or the noise is not positive. The figures then carry no photon noise.
//!
//! One frame's cells are a weak estimate. With several raw frames of one night use [`super::night_gain`].
//!
//! **Limits.** Without a stated gain, a sky near zero gives a gain far too low. A header can be wrong and nothing in the
//! pixels shows it: a camera that bins 2 × 2 by averaging and keeps its unbinned `EGAIN` states 4 times too little.
//!
//! # References
//!
//! - Janesick, J. R. (2007). *Photon Transfer: DN → λ*. SPIE Press.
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

/// The side of a background cell, px.
pub(super) const CELL_PX: usize = 64;
/// The fewest cells the photon-transfer curve is read from (also the fewest that survive the cell filters).
const MIN_CELLS: usize = 64;
/// The level bins the cells are grouped into (equal counts).
const LEVEL_BINS: usize = 32;
/// A bin farther than this many standard errors from the line is dropped, once.
const DROP_SE: f64 = 4.0;
/// A cell's pixel differences are clipped at this many σ (from their MAD) before their variance is taken.
pub(super) const DIFF_CLIP_SIGMA: f64 = 4.0;
/// A Gaussian's σ per MAD.
pub(super) const MAD_TO_SIGMA: f64 = 1.4826;
/// A pixel of the smoothed cell this many σ over the cell's median is a star's.
const MASK_SIGMA: f64 = 3.0;
/// The star mask is grown by this many pixels on every side.
const MASK_GROW: usize = 6;
/// The margin read around a cell: the mask's growth and the smoothing's one pixel.
const MARGIN: usize = MASK_GROW + 1;
/// The fewest neighbour differences a cell's variance is read from: a tenth of its pixels.
pub(super) const MIN_DIFFS: usize = CELL_PX * CELL_PX / 10;
/// A slope under this many of its own standard errors is not told from zero.
const SLOPE_SE: f64 = 3.0;
/// The mean count at which half of a Poisson sky's pixels hold no electron: under it the median is 0.
const MEDIAN_ELECTRON: f64 = std::f64::consts::LN_2;

/// Which source gave a frame's gain.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[cfg_attr(feature = "serde", serde(rename_all = "camelCase"))]
pub enum GainSource {
    /// The domain's own gain (the caller's, or the header's).
    Stated,
    /// The photon-transfer slope over the frame's background cells (a raw frame without a stated gain).
    Cells,
    /// The sky level over its variance.
    SkyRatio,
    /// No source: the frame has no photon term.
    None,
}

/// The frame's gain in e⁻ per working ADU and the source that gave it. `working` is the plane in working units
/// ([`super::domain::to_working_units`]), `mask` its present pixels (`true` = present, `false` = absent), `sat_level`
/// the level from which a pixel is left out of the cells (infinite when the plane has no clipped level), `sky` the
/// native plane's sky ([`SkyLevel`], in the plane's own units) and `noise` the working plane's noise. See the module
/// for the rule; the result is positive, and infinite ([`GainSource::None`]) when the frame has no photon term: every
/// consumer reads `x / g`, which is then 0.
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
    (f64::INFINITY, GainSource::None)
}

/// The sky level over its variance in working units, `sky / σ²`; `None` unless both are positive and the ratio is a
/// positive finite number.
///
/// The ratio takes the noise for the sky's own, which then holds `(sky / σ)²` electrons per pixel. Under `ln 2` of them
/// more than half of the pixels of such a sky would hold none and its median would be 0, not the level that was read: the
/// noise is not the sky's, and the ratio says nothing. A frame whose background was subtracted is one.
fn sky_ratio_gain(sky: &SkyLevel, domain: &Domain, sigma: f64) -> Option<f64> {
    let scale = match domain {
        Domain::Calibrated { .. } => ADU_SCALE as f64,
        Domain::RawAdu { .. } => 1.0,
    };
    let s = sky.median * scale;
    // the electrons per pixel a sky of this level stands for when all of the noise is its own
    let electrons = (s / sigma).powi(2);
    (s > 0.0 && sigma > 0.0 && electrons >= MEDIAN_ELECTRON)
        .then(|| s / (sigma * sigma))
        .filter(|g| g.is_finite() && *g > 0.0)
}

#[inline]
fn present(data: &[f32], mask: Option<&[bool]>, i: usize) -> bool {
    data[i].is_finite() && mask.map_or(true, |m| m[i])
}

/// The stars of a background cell, found on the cell smoothed 3 x 3: every pixel over its median by [`MASK_SIGMA`] of its
/// own scatter, grown by [`MASK_GROW`] pixels.
#[derive(Default)]
pub(super) struct CellStars {
    /// One flag per pixel of the cell, row by row: a star's.
    pub star: Vec<bool>,
    window: Vec<f64>,
    smooth: Vec<f64>,
    row_star: Vec<bool>,
    values: Vec<f64>,
}

impl CellStars {
    /// Mark the stars of the cell at `(x0, y0)` of a `w x h` plane whose pixel `i` is `at(i)`, NaN where it is absent.
    pub(super) fn find(&mut self, w: usize, h: usize, x0: usize, y0: usize, at: impl Fn(usize) -> f64) {
        // the cell with its margin, inside the plane
        let (wx0, wy0) = (x0.saturating_sub(MARGIN), y0.saturating_sub(MARGIN));
        let (wx1, wy1) = ((x0 + CELL_PX + MARGIN).min(w), (y0 + CELL_PX + MARGIN).min(h));
        let (ww, wh) = (wx1 - wx0, wy1 - wy0);
        let (cx, cy) = (x0 - wx0, y0 - wy0);
        self.window.clear();
        for y in wy0..wy1 {
            self.window.extend((wx0..wx1).map(|x| at(y * w + x)));
        }
        self.smooth.clear();
        for y in 0..wh {
            for x in 0..ww {
                let (mut sum, mut n) = (0.0, 0.0);
                for yy in y.saturating_sub(1)..(y + 2).min(wh) {
                    for xx in x.saturating_sub(1)..(x + 2).min(ww) {
                        sum += self.window[yy * ww + xx];
                        n += 1.0;
                    }
                }
                self.smooth.push(sum / n);
            }
        }
        self.values.clear();
        for y in cy..cy + CELL_PX {
            let row = &self.smooth[y * ww + cx..y * ww + cx + CELL_PX];
            self.values.extend(row.iter().filter(|v| v.is_finite()));
        }
        let bar = if self.values.is_empty() {
            f64::INFINITY
        } else {
            let sky = median(&mut self.values);
            self.values.iter_mut().for_each(|v| *v = (*v - sky).abs());
            sky + MASK_SIGMA * MAD_TO_SIGMA * median(&mut self.values)
        };
        self.row_star.clear();
        for y in 0..wh {
            let row = &self.smooth[y * ww..(y + 1) * ww];
            self.row_star.extend((0..CELL_PX).map(|x| {
                let x = cx + x;
                row[x.saturating_sub(MASK_GROW)..(x + MASK_GROW + 1).min(ww)].iter().any(|&v| v > bar)
            }));
        }
        self.star.clear();
        for y in cy..cy + CELL_PX {
            let rows = y.saturating_sub(MASK_GROW)..(y + MASK_GROW + 1).min(wh);
            self.star.extend((0..CELL_PX).map(|x| rows.clone().any(|yy| self.row_star[yy * CELL_PX + x])));
        }
    }
}

/// The gain from the photon-transfer curve read across the frame's background cells (Janesick 2007; its spatial form,
/// one exposure's cells at different sky and nebula levels). Per [`CELL_PX`] cell, over the present pixels below `sat` that
/// are no star's ([`CellStars`]): the pixel variance from horizontal neighbour differences (smooth structure cancels in a
/// difference), a 4σ-clipped mean square about their median, halved, and the level, the mean of the pixels it kept. The line through them
/// is [`line_gain`]'s; `None` when it has none, or when its slope is within [`SLOPE_SE`] of its standard errors of zero:
/// the cells of a flat sky stand at one level and draw no line. The stars are left out because they raise a cell's level
/// and its variance together, which passes for a slope.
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
                || (Vec::<f64>::new(), Vec::<f64>::new(), CellStars::default()),
                |(lv, dv, stars), c| {
                    let (x0, y0) = ((c % cw) * CELL_PX, (c / cw) * CELL_PX);
                    lv.clear();
                    dv.clear();
                    stars.find(w, h, x0, y0, |i| if present(data, mask, i) { f64::from(data[i]) } else { f64::NAN });
                    for y in y0..y0 + CELL_PX {
                        let row = y * w;
                        for x in x0..x0 + CELL_PX - 1 {
                            let (i, j) = (row + x, row + x + 1);
                            let s = (y - y0) * CELL_PX + x - x0;
                            if !(present(data, mask, i) && present(data, mask, j)) || stars.star[s] || stars.star[s + 1] {
                                continue;
                            }
                            let (a, b) = (data[i] as f64, data[j] as f64);
                            if a >= sat || b >= sat {
                                continue;
                            }
                            lv.push(0.5 * (a + b));
                            dv.push(b - a);
                        }
                    }
                    if lv.len() < MIN_DIFFS {
                        return (f64::NAN, f64::NAN);
                    }
                    // the differences' variance: a clipped mean square about their median (σ from the MAD), and the level
                    // the mean of the same pixels: an integer frame's quantized medians would step the curve
                    let md = median(&mut dv.clone());
                    let s = MAD_TO_SIGMA * median(&mut dv.iter().map(|v| (v - md).abs()).collect::<Vec<_>>());
                    let (mut ss, mut sum, mut nn) = (0.0, 0.0, 0usize);
                    for (v, l) in dv.iter().zip(lv.iter()) {
                        let d = v - md;
                        if d.abs() <= DIFF_CLIP_SIGMA * s.max(1e-12) {
                            ss += d * d;
                            sum += l;
                            nn += 1;
                        }
                    }
                    (sum / nn as f64, ss / nn as f64 / 2.0)
                },
            )
            .filter(|v| v.0.is_finite() && v.1.is_finite() && v.1 > 0.0)
            .collect()
    };
    line_gain(match pool {
        Some(p) => p.install(run),
        None => run(),
    })
    .filter(|line| line.slope_se > SLOPE_SE)
    .map(|line| line.gain)
}

/// What [`line_gain`] reads off its line.
pub(super) struct Line {
    pub gain: f64,
    /// Every bin the line rests on stands at one level.
    pub one_level: bool,
    /// The slope over its standard error, the error from the scatter of the bins about the line.
    pub slope_se: f64,
}

/// The gain of the photon-transfer line `var = c + level / g` through `cells` (each a level and a pixel variance): the
/// cells grouped into [`LEVEL_BINS`] equal-count level bins (median level and variance per bin), weighted least squares
/// (weights `n / V²`), one round dropping the bins off the line by more than [`DROP_SE`] standard errors. `None` when
/// there are fewer than [`MIN_CELLS`] cells or the slope is not positive. Bins at one level draw no line, but the rounding
/// of their determinant can pass for a slope: [`Line::one_level`] says so.
pub(super) fn line_gain(mut cells: Vec<(f64, f64)>) -> Option<Line> {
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
    let (a, b) = fit(&keep)?;
    // the slope's standard error in the weighted fit: s² S0 / det, with s² the weighted scatter about the line
    let (mut n, mut s0, mut s1, mut s2, mut chi) = (0usize, 0.0, 0.0, 0.0, 0.0);
    for (r, _) in rows.iter().zip(&keep).filter(|(_, &k)| k) {
        let wt = r.2 / (r.1 * r.1).max(1e-300);
        n += 1;
        s0 += wt;
        s1 += wt * r.0;
        s2 += wt * r.0 * r.0;
        chi += wt * (r.1 - a - b * r.0).powi(2);
    }
    let slope_se = if n > 2 { b / (chi / (n - 2) as f64 * s0 / (s0 * s2 - s1 * s1)).sqrt() } else { 0.0 };
    let mut levels = rows.iter().zip(&keep).filter(|(_, &k)| k).map(|(r, _)| r.0);
    let first = levels.next()?;
    let one_level = levels.all(|l| l == first);
    (b > 0.0).then(|| Line { gain: 1.0 / b, one_level, slope_se })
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
    fn a_frame_with_no_source_has_no_photon_term() {
        let n = 128;
        let d = vec![0.0f32; n * n];
        let cal = Domain::Calibrated { gain_e_per_unit: None, ceiling: None };
        // no usable sky or noise: no photon term (the last three reach the non-finite filter)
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
            for domain in [raw(None), cal] {
                let (g, src) = frame_gain(&d, n, n, None, f64::INFINITY, &domain, &sky(s), &noise(sg), None);
                assert_eq!((g, src), (f64::INFINITY, GainSource::None), "{domain:?} sky {s} sigma {sg}");
            }
        }
        // a stated or estimated gain is a finite positive number
        for dom in [raw(None), raw(Some(2.0)), cal] {
            let (g, _) = frame_gain(&d, n, n, None, f64::INFINITY, &dom, &sky(100.0), &noise(3.0), None);
            assert!(g.is_finite() && g > 0.0, "{g}");
        }
    }
}
