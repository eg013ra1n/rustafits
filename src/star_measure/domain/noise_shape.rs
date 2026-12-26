//! The plane's noise by position (Athenaeum issue #42): a smooth map of how much the pixel noise differs from place to
//! place, relative to the plane's one noise figure.
//!
//! The plane's noise ([`super::noise_model`]) is one number for the whole frame. On a plane divided by a flat the pixel
//! noise is not one number: it follows the flat (the corners of a vignetted sky-limited frame are noisier than its
//! centre by `1 / sqrt(flat)`, a read-limited one by `1 / flat`). A star's window, pre-screen, fit weights, χ², SkyNotFlat
//! test and vote SNR read the plane's one figure, so a corner star reads its own noise too low and loses its vote. This
//! module measures the shape of the noise over the plane, from the data alone (Measure has no flat for an externally
//! calibrated light), and a star reads the plane's figure times the shape at its position.
//!
//! The shape is the finest à-trous coefficient `w1 = d - (B3 ⊗ B3)(d)` (the layer the plane's own MRS noise reads),
//! taken at every present pixel whose 5 x 5 neighbourhood is present and inside the plane. It is blind to anything
//! smoother than a few pixels (a nebula, a gradient, the sky's own structure) and not quantised where an integer plane
//! is (the smoothing fills the levels between). Each cell of the 128-px mesh ([`super::BACKGROUND_MODEL_CELL_PX`], the
//! background mesh's own grid) keeps the scatter of its `w1`, `1.4826 MAD` after iterated 3σ clipping about the median;
//! a cell with fewer than 100 samples takes its nearest valid cell's, the grid's interior cells go through a 3 x 3
//! median as the background mesh's do (an edge cell keeps its own value: see [`NoiseShape::build`]), and it is divided by the median of the valid cells (so the shape has median 1 and keeps the
//! plane's noise level). A position reads the grid by the mesh's own bicubic (Catmull-Rom) interpolation, clamped to
//! `[0.25, 4]`. No plane-sized buffer is made: each cell's `w1` is computed from the data over the cell's rows with a
//! 2-px apron, the cells in parallel.
//!
//! A plane with no valid cell, or whose valid cells' median is not positive, has no shape: every factor is 1.
//!
//! # References
//!
//! - Starck, J.-L. & Murtagh, F. (1998). "Automatic Noise Estimation from the Multiresolution Support." Publications of
//!   the Astronomical Society of the Pacific 110, 193-199 (the noise from the finest layer of the multiresolution
//!   support, here read per cell and not over the plane).
//! - Holschneider, M., Kronland-Martinet, R., Morlet, J. & Tchamitchian, P. (1989). "A real-time algorithm for signal
//!   analysis with the help of the wavelet transform." In Wavelets: Time-Frequency Methods and Phase Space, Springer,
//!   286-297 (the à trous transform and the B3-spline kernel).
//! - Bertin, E. & Arnouts, S. (1996). "SExtractor: Software for source extraction." Astronomy & Astrophysics
//!   Supplement Series 117, 393-404 (a mesh of cell statistics, the median filter over the grid and the interpolation
//!   of the grid to a position).
//! - Keys, R. G. (1981). "Cubic convolution interpolation for digital image processing." IEEE Transactions on
//!   Acoustics, Speech, and Signal Processing 29(6), 1153-1160 (the cubic kernel, Catmull-Rom for a = -1/2).
//! - Rousseeuw, P. J. & Croux, C. (1993). "Alternatives to the Median Absolute Deviation." Journal of the American
//!   Statistical Association 88(424), 1273-1283 (the MAD and its 1.4826 factor).

use rayon::prelude::*;

use super::mesh::cubic_weights;
use super::mrs::B3_K;
use super::{NoiseModel, BACKGROUND_MODEL_CELL_PX};
use crate::processing::stretch::find_median;

/// A cell with fewer present `w1` samples than this has no scatter of its own.
const MIN_CELL_SAMPLES: usize = 100;
/// Rounds and half-width (in σ) of the clipping about the median, as the background mesh's.
const CLIP_ROUNDS: usize = 3;
const CLIP_KAPPA: f32 = 3.0;
/// The factor's bounds: a position never reads the plane's noise less than a quarter or more than four times.
const FACTOR_MIN: f64 = 0.25;
const FACTOR_MAX: f64 = 4.0;

/// The grid of the plane's noise by position, relative to the median of its valid cells.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct NoiseShape {
    nx: usize,
    ny: usize,
    cell: usize,
    grid: Vec<f32>,
}

/// `1.4826 MAD` of `samples` after up to [`CLIP_ROUNDS`] rounds of [`CLIP_KAPPA`]-σ clipping about the median; `None`
/// when under 10 samples remain or the scatter is not a positive number.
fn clipped_sigma(samples: &mut Vec<f32>) -> Option<f32> {
    let mut dev: Vec<f32> = Vec::with_capacity(samples.len());
    let stats = |s: &[f32], dev: &mut Vec<f32>| -> (f32, f32) {
        let mut tmp: Vec<f32> = s.to_vec();
        let k = tmp.len() / 2;
        let median = *tmp.select_nth_unstable_by(k, f32::total_cmp).1;
        dev.clear();
        dev.extend(s.iter().map(|&x| (x - median).abs()));
        let mad = *dev.select_nth_unstable_by(k, f32::total_cmp).1;
        (median, 1.4826 * mad)
    };
    for _ in 0..CLIP_ROUNDS {
        if samples.len() < 10 {
            break;
        }
        let (median, sigma) = stats(samples, &mut dev);
        if sigma < 1e-6 {
            break;
        }
        let (lo, hi) = (median - CLIP_KAPPA * sigma, median + CLIP_KAPPA * sigma);
        samples.retain(|&x| x >= lo && x <= hi);
    }
    if samples.len() < 10 {
        return None;
    }
    let (_, sigma) = stats(samples, &mut dev);
    (sigma.is_finite() && sigma > 0.0).then_some(sigma)
}

/// The scatter of the finest à-trous coefficient over the cell `[x0, x1) x [y0, y1)`, `None` where the cell has too few
/// present samples. A pixel counts when it is present (finite, and `mask` and `footprint` true) with its whole 5 x 5 neighbourhood
/// present and inside the plane: an absent pixel is NaN in the cell's local copy, which the smoothing carries to every
/// output that taps it.
#[allow(clippy::too_many_arguments)]
fn cell_scatter(
    data: &[f32],
    masks: [Option<&[bool]>; 2],
    w: usize,
    h: usize,
    x0: usize,
    x1: usize,
    y0: usize,
    y1: usize,
) -> Option<f32> {
    if w < 5 || h < 5 {
        return None;
    }
    // the outputs: 2 px inside the plane's edge so that every tap is a pixel of the plane
    let (xa, xb) = (x0.max(2), x1.min(w - 2));
    let (ya, yb) = (y0.max(2), y1.min(h - 2));
    if xa >= xb || ya >= yb {
        return None;
    }
    let (cw, ch) = (xb - xa, yb - ya);
    let (lw, lh) = (cw + 4, ch + 4);
    // the local copy of rows ya-2..yb+2 and columns xa-2..xb+2, an absent pixel NaN
    let mut local = vec![0.0f32; lw * lh];
    for r in 0..lh {
        let row = (ya - 2 + r) * w + (xa - 2);
        let dst = &mut local[r * lw..(r + 1) * lw];
        for (c, v) in dst.iter_mut().enumerate() {
            let i = row + c;
            let x = data[i];
            *v = if x.is_finite() && masks.iter().all(|m| m.is_none_or(|m| m[i])) { x } else { f32::NAN };
        }
    }
    // horizontal pass: the five taps at spacing 1, for the cw output columns of every local row
    let mut hbuf = vec![0.0f32; cw * lh];
    for r in 0..lh {
        let src = &local[r * lw..(r + 1) * lw];
        let dst = &mut hbuf[r * cw..(r + 1) * cw];
        for (x, d) in dst.iter_mut().enumerate() {
            let mut sum = 0.0f32;
            for (k, &kv) in B3_K.iter().enumerate() {
                sum += src[x + k] * kv;
            }
            *d = sum;
        }
    }
    // vertical pass and the coefficient `d - smooth`
    let mut samples: Vec<f32> = Vec::with_capacity(cw * ch);
    for y in 0..ch {
        for x in 0..cw {
            let mut sum = 0.0f32;
            for (k, &kv) in B3_K.iter().enumerate() {
                sum += hbuf[(y + k) * cw + x] * kv;
            }
            let w1 = local[(y + 2) * lw + (x + 2)] - sum;
            if w1.is_finite() {
                samples.push(w1);
            }
        }
    }
    if samples.len() < MIN_CELL_SAMPLES {
        return None;
    }
    clipped_sigma(&mut samples)
}

impl NoiseShape {
    /// The shape of `data` over its present pixels (finite, and `mask` true), `None` when no cell is valid or the valid
    /// cells' median scatter is not positive. `data.len()` and a mask's length are `w * h`.
    #[cfg(test)]
    pub(crate) fn build(data: &[f32], mask: Option<&[bool]>, w: usize, h: usize) -> Option<Self> {
        Self::build_within(data, mask, None, w, h)
    }

    /// [`Self::build`] with a second region: a pixel outside `footprint` is absent too (the plane holds zero fill
    /// there, which is not data), the two masks read per pixel and never combined into a copy.
    pub(crate) fn build_within(
        data: &[f32],
        mask: Option<&[bool]>,
        footprint: Option<&[bool]>,
        w: usize,
        h: usize,
    ) -> Option<Self> {
        if w == 0
            || h == 0
            || data.len() != w * h
            || mask.is_some_and(|m| m.len() != w * h)
            || footprint.is_some_and(|m| m.len() != w * h)
        {
            return None;
        }
        let masks = [mask, footprint];
        let cell = BACKGROUND_MODEL_CELL_PX;
        let nx = w.div_ceil(cell);
        let ny = h.div_ceil(cell);
        let cells: Vec<Option<f32>> = (0..nx * ny)
            .into_par_iter()
            .map(|c| {
                let (cy, cx) = (c / nx, c % nx);
                let (x0, y0) = (cx * cell, cy * cell);
                cell_scatter(data, masks, w, h, x0, (x0 + cell).min(w), y0, (y0 + cell).min(h))
            })
            .collect();
        let valid: Vec<bool> = cells.iter().map(Option::is_some).collect();
        if !valid.iter().any(|&v| v) {
            return None;
        }
        let mut sigma: Vec<f32> = cells.iter().map(|c| c.unwrap_or(0.0)).collect();
        // an invalid cell takes its nearest valid neighbour (expanding rings, Manhattan distance, the first found), as the
        // background mesh's
        let raw = sigma.clone();
        for cy in 0..ny {
            for cx in 0..nx {
                let idx = cy * nx + cx;
                if valid[idx] {
                    continue;
                }
                let mut best_dist = usize::MAX;
                let mut best = raw[idx];
                for r in 1..=nx.max(ny) {
                    let mut found = false;
                    for sy in cy.saturating_sub(r)..(cy + r + 1).min(ny) {
                        for sx in cx.saturating_sub(r)..(cx + r + 1).min(nx) {
                            let sidx = sy * nx + sx;
                            if valid[sidx] {
                                let d = cx.abs_diff(sx) + cy.abs_diff(sy);
                                if d < best_dist {
                                    best_dist = d;
                                    best = raw[sidx];
                                    found = true;
                                }
                            }
                        }
                    }
                    if found {
                        break;
                    }
                }
                sigma[idx] = best;
            }
        }
        // a 3 x 3 median over the grid. The plane's edge cells keep their own value: their neighbourhood is one-sided, and
        // on a gradient (a vignetting rises toward the very corner, where the filter's median of 4 to 6 cells pulls it
        // back to the interior's) that median reads a cell less than the plane there. The scatter of a cell's `w1` is
        // already robust (a MAD after clipping), so the filter's job, the stars' and the sky's contamination, is the
        // interior's.
        let mut filtered = sigma.clone();
        let mut nb = [0.0f32; 9];
        for cy in 1..ny.saturating_sub(1) {
            for cx in 1..nx.saturating_sub(1) {
                let mut n = 0;
                for sy in cy - 1..=cy + 1 {
                    for sx in cx - 1..=cx + 1 {
                        nb[n] = sigma[sy * nx + sx];
                        n += 1;
                    }
                }
                filtered[cy * nx + cx] = find_median(&mut nb[..n]);
            }
        }
        // divided by the median of the valid cells (after the filter)
        let mut vals: Vec<f32> = filtered.iter().zip(&valid).filter(|(_, &v)| v).map(|(&s, _)| s).collect();
        let median = find_median(&mut vals);
        if !(median.is_finite() && median > 0.0) {
            return None;
        }
        let grid: Vec<f32> = filtered.iter().map(|&s| s / median).collect();
        Some(NoiseShape { nx, ny, cell, grid })
    }

    /// The shape at `(x, y)`, in the plane's pixels (a pixel's centre at its integer coordinate): the mesh's own
    /// Catmull-Rom interpolation of the grid over the cell centres, clamped to `[0.25, 4]`. 1 for a position that is not
    /// a number.
    pub(crate) fn factor_at(&self, x: f64, y: f64) -> f64 {
        if !(x.is_finite() && y.is_finite()) {
            return 1.0;
        }
        // a grid of one cell is constant; a grid one cell wide or tall varies along its other axis, which the clamped
        // cubic below reads (its weights on the one-cell axis all land on that cell and sum to 1)
        if self.nx < 2 && self.ny < 2 {
            return f64::from(self.grid[0]).clamp(FACTOR_MIN, FACTOR_MAX);
        }
        let half = self.cell as f32 * 0.5;
        let inv = 1.0 / self.cell as f32;
        let (fx, fy) = ((x as f32 - half) * inv, (y as f32 - half) * inv);
        let (ix, iy) = (fx.floor() as i32, fy.floor() as i32);
        let wx = cubic_weights((fx - ix as f32).clamp(0.0, 1.0));
        let wy = cubic_weights((fy - iy as f32).clamp(0.0, 1.0));
        let (nx, ny) = (self.nx as i32, self.ny as i32);
        let mut val = 0.0f32;
        for (j, &wyj) in wy.iter().enumerate() {
            let jy = (iy + j as i32 - 1).clamp(0, ny - 1) as usize;
            for (i, &wxi) in wx.iter().enumerate() {
                let jx = (ix + i as i32 - 1).clamp(0, nx - 1) as usize;
                val += wyj * wxi * self.grid[jy * self.nx + jx];
            }
        }
        f64::from(val).clamp(FACTOR_MIN, FACTOR_MAX)
    }
}

/// A plane's [`NoiseShape`] with the map from the native pixels a seed is in to the pixels of the plane the shape was
/// measured on: the plane itself (`step` 1, `offset` 0), or a mosaic's green phase plane, whose pixel `i` is the
/// super-pixel at native `2i + 0.5` (`step` 2, `offset` 0.5, [`crate::star_measure::SUPERPIXEL_CENTRE_OFFSET`]).
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct PositionNoise {
    shape: NoiseShape,
    step: f64,
    offset: f64,
}

impl PositionNoise {
    /// The shape of `plane` (the plane the noise model was measured on), read at native position `step * p + offset`.
    pub(crate) fn build(
        plane: &[f32],
        mask: Option<&[bool]>,
        w: usize,
        h: usize,
        footprint: Option<&[bool]>,
        step: f64,
        offset: f64,
    ) -> Option<Self> {
        NoiseShape::build_within(plane, mask, footprint, w, h).map(|shape| PositionNoise { shape, step, offset })
    }

    /// The factor at the native position `(x, y)`.
    pub(crate) fn factor_at(&self, x: f64, y: f64) -> f64 {
        self.shape.factor_at((x - self.offset) / self.step, (y - self.offset) / self.step)
    }
}

/// The noise a fit at native position `(x, y)` reads: the plane's own where it has no shape (the very same bits), else
/// its σ times the shape's factor there.
pub(crate) fn noise_at(noise: &NoiseModel, shape: Option<&PositionNoise>, x: f64, y: f64) -> NoiseModel {
    match shape {
        None => *noise,
        Some(p) => NoiseModel { sigma: noise.sigma * p.factor_at(x, y), ..*noise },
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_support::add_noise;

    const W: usize = 640;
    const H: usize = 512;
    const SIGMA0: f32 = 20.0;

    /// A plane of white noise of σ `sigma0 * g(x, y)` on a level of 3000.
    fn plane_with(g: impl Fn(f64, f64) -> f64, sigma0: f32, seed: u64) -> Vec<f32> {
        let mut unit = vec![0.0f32; W * H];
        add_noise(&mut unit, 1.0, seed);
        (0..W * H)
            .map(|i| {
                let (x, y) = ((i % W) as f64, (i / W) as f64);
                3000.0 + unit[i] * sigma0 * g(x, y) as f32
            })
            .collect()
    }

    /// 1.0 at the centre to 1.6 at the corners, as `1 + 0.6 (r / r_corner)^2`.
    fn radial(x: f64, y: f64) -> f64 {
        let (dx, dy) = (x - W as f64 / 2.0, y - H as f64 / 2.0);
        1.0 + 0.6 * (dx * dx + dy * dy) / ((W * W + H * H) as f64 / 4.0)
    }

    /// Every factor within `tol` of 1, and within `tol + 1 %` in the edge cells, which keep their own value (a cell's
    /// scatter carries about 1 % of sampling noise that the grid's 3 x 3 median takes out of the interior's).
    fn assert_flat(shape: &NoiseShape, tol: f64, what: &str) {
        for y in (0..H).step_by(37) {
            for x in (0..W).step_by(41) {
                let f = shape.factor_at(x as f64, y as f64);
                let edge = x < 128 || y < 128 || x >= W - 128 || y >= H - 128;
                let tol = if edge { tol + 0.01 } else { tol };
                assert!((f - 1.0).abs() < tol, "{what}: factor {f} at ({x}, {y})");
            }
        }
    }

    #[test]
    fn the_factors_follow_a_radial_noise() {
        let d = plane_with(radial, SIGMA0, 1);
        let shape = NoiseShape::build(&d, None, W, H).expect("a shape");
        let centre = shape.factor_at(W as f64 / 2.0, H as f64 / 2.0);
        // the cells inside the corner ones (centres 192 + 128 k): within 3 % of the radial's rise
        for (x, y) in [(192.0, 192.0), (448.0, 192.0), (192.0, 320.0), (448.0, 320.0)] {
            let want = radial(x, y) / radial(W as f64 / 2.0, H as f64 / 2.0);
            let got = shape.factor_at(x, y) / centre;
            assert!((got / want - 1.0).abs() < 0.03, "({x}, {y}): {got} against {want}");
        }
        // the corner cells themselves (centres 64 and W - 64): their own value, unfiltered, over a cell the noise rises
        // across (a MAD reads a mix of scales a little under the cell centre's): within 8 %
        for (x, y) in [(64.0, 64.0), (576.0, 448.0)] {
            let want = radial(x, y) / radial(W as f64 / 2.0, H as f64 / 2.0);
            let got = shape.factor_at(x, y) / centre;
            assert!((got / want - 1.0).abs() < 0.08, "({x}, {y}): {got} against {want}");
        }
        // the plane's own corner reads the rise on to the edge
        assert!(shape.factor_at(0.0, 0.0) / centre > 1.25);
    }

    #[test]
    fn an_evenly_noisy_plane_reads_one() {
        let d = plane_with(|_, _| 1.0, SIGMA0, 2);
        assert_flat(&NoiseShape::build(&d, None, W, H).unwrap(), 0.02, "even noise");
    }

    #[test]
    fn an_integer_plane_reads_one() {
        let d: Vec<f32> = plane_with(|_, _| 1.0, 3.0, 3).iter().map(|v| v.round()).collect();
        assert_flat(&NoiseShape::build(&d, None, W, H).unwrap(), 0.03, "integer plane");
    }

    #[test]
    fn a_large_smooth_gradient_is_not_noise() {
        let amp = 50.0 * f64::from(SIGMA0);
        let mut d = plane_with(|_, _| 1.0, SIGMA0, 4);
        for (i, v) in d.iter_mut().enumerate() {
            let (x, y) = ((i % W) as f64 / W as f64, (i / W) as f64 / H as f64);
            *v += (amp * (0.5 * x + 0.3 * y * y + 0.2 * (3.0 * x * y).sin())) as f32;
        }
        assert_flat(&NoiseShape::build(&d, None, W, H).unwrap(), 0.02, "gradient");
    }

    #[test]
    fn absent_pixels_are_left_out() {
        let mut d = plane_with(radial, SIGMA0, 5);
        let mut mask = vec![true; W * H];
        // a masked band and a NaN block, each wider than a cell
        for y in 0..H {
            for x in 200..340 {
                mask[y * W + x] = false;
                d[y * W + x] = 1.0e6;
            }
        }
        for y in 300..440 {
            for x in 400..560 {
                d[y * W + x] = f32::NAN;
            }
        }
        let shape = NoiseShape::build(&d, Some(&mask), W, H).expect("a shape");
        let reference = NoiseShape::build(&plane_with(radial, SIGMA0, 5), None, W, H).unwrap();
        for (x, y) in [(64.0, 64.0), (W as f64 - 64.0, 64.0), (320.0, 450.0), (64.0, 450.0)] {
            let (a, b) = (shape.factor_at(x, y), reference.factor_at(x, y));
            assert!((a / b - 1.0).abs() < 0.06, "({x}, {y}): {a} against {b}");
        }
        assert!(NoiseShape::build(&vec![f32::NAN; W * H], None, W, H).is_none());
        assert!(NoiseShape::build(&d, Some(&vec![false; W * H]), W, H).is_none());
        // a plane smaller than a tap window has no shape
        assert!(NoiseShape::build(&[1.0; 16], None, 4, 4).is_none());
    }

    #[test]
    fn the_shape_is_deterministic() {
        let d = plane_with(radial, SIGMA0, 6);
        let (a, b) = (NoiseShape::build(&d, None, W, H).unwrap(), NoiseShape::build(&d, None, W, H).unwrap());
        assert_eq!(a, b);
        let bits = |s: &NoiseShape| s.grid.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
        assert_eq!(bits(&a), bits(&b));
        assert_eq!(a.factor_at(123.4, 56.7).to_bits(), b.factor_at(123.4, 56.7).to_bits());
    }

    #[test]
    fn a_mosaic_phase_maps_native_positions() {
        // a phase plane of half the size reads at native 2 p + 0.5
        let d = plane_with(radial, SIGMA0, 7);
        let p = PositionNoise::build(&d, None, W, H, None, 2.0, 0.5).unwrap();
        let direct = NoiseShape::build(&d, None, W, H).unwrap();
        assert_eq!(p.factor_at(2.0 * 100.0 + 0.5, 2.0 * 70.0 + 0.5).to_bits(), direct.factor_at(100.0, 70.0).to_bits());
    }

    #[test]
    fn a_plane_one_cell_tall_is_read_along_its_length() {
        // 640 x 128: five cells wide, one tall; the noise rises along x
        let (w, h) = (640usize, 128usize);
        let g = |x: f64| 1.0 + 0.6 * x / w as f64;
        let mut unit = vec![0.0f32; w * h];
        add_noise(&mut unit, 1.0, 8);
        let d: Vec<f32> = (0..w * h).map(|i| 3000.0 + unit[i] * SIGMA0 * g((i % w) as f64) as f32).collect();
        let shape = NoiseShape::build(&d, None, w, h).expect("a shape");
        assert_eq!((shape.nx, shape.ny), (5, 1));
        let got = shape.factor_at(600.0, 64.0) / shape.factor_at(40.0, 64.0);
        let want = g(600.0) / g(40.0);
        assert!((got / want - 1.0).abs() < 0.05, "{got} against {want}");
        // the same along y for a plane one cell wide
        let (tw, th) = (128usize, 640usize);
        let d2: Vec<f32> = (0..tw * th).map(|i| 3000.0 + unit[i % (w * h)] * SIGMA0 * g((i / tw) as f64) as f32).collect();
        let shape = NoiseShape::build(&d2, None, tw, th).expect("a shape");
        assert_eq!((shape.nx, shape.ny), (1, 5));
        let got = shape.factor_at(64.0, 600.0) / shape.factor_at(64.0, 40.0);
        assert!((got / want - 1.0).abs() < 0.05, "{got} against {want}");
    }
}
