//! Detection of a Bayer mosaic (starloom #5, E5f / E5g; spec §4.2 rule O, §4.7).
//!
//! A mosaic is searched on **plane 2**: the `R + G1 + G2 + B` sum of every 2 × 2 cell, at pitch 2. The four sites of a
//! cell are independent, so the sum is a white-noise plane, detected as a mono plane is; it keeps all of a star's
//! light, where the `G1 + G2` sum it replaces kept half of the sites and a quarter of the sample grid. A seed on it
//! maps back to native pixels as `2x + offset`, with a peak a quarter of the sum's ([`to_native`]).
//!
//! **The event mask runs on the native mosaic** ([`native_events`]), before the plane is made. Run on a colour lattice
//! at pitch 2, the single-pixel test of [`super::event_mask`] cannot tell a star of FWHM 1.7 px from a hot pixel (the
//! star is as sharp as an event at that pitch); on the mosaic a star's light lies in all eight neighbours of its core
//! and a hot pixel's does not. The four colours have different skies and noise, so:
//!
//! 1. each colour (the parity of the column and the row) has a grid of [`CELL`]-pixel cells, each with a robust sky and
//!    noise read from a [`STRIDE`]-spaced sample of that colour's own pixels; a pixel's sky and noise are the bilinear
//!    interpolation of its colour's grid;
//! 2. a pixel is read as `z = (value - sky of its colour) / noise of its colour`, so every colour is on the scale of
//!    its own σ, and the 8 neighbours (other colours) are on the scale of the pixel itself;
//! 3. the two tests of [`super::event_mask`] ([`Z`], [`THETA`]) run on the native 5 × 5 of `z`;
//! 4. an event is in-painted with the median of its 8 same-colour neighbours (two pixels away), read on the mosaic as
//!    it was.
//!
//! `z` is never built as a plane: a pre-test against the least threshold of the 3 × 3 cells round the pixel picks the
//! candidates, and each is judged on its own 5 × 5 stamp. The in-painting reaches the detection plane as a patch to the
//! sums of the cells the events lie in ([`patch_super_sum`]), the plane the corrected mosaic would give, to rounding.
//! The fit reads the mosaic as it was.
//!
//! # References
//!
//! - van Dokkum, P. G. (2001). Cosmic-Ray Rejection by Laplacian Edge Detection. *Publications of the Astronomical
//!   Society of the Pacific*, 113, 1420. doi:10.1086/323894
//! - Bosch, J., Armstrong, R., Bickerton, S., Furusawa, H., et al. (2018). The Hyper Suprime-Cam software pipeline.
//!   *Publications of the Astronomical Society of Japan*, 70, S5. doi:10.1093/pasj/psx080

use std::sync::Arc;
use std::time::Instant;

use rayon::prelude::*;
use tracing::{debug, warn};

use crate::star_measure::fit::Seed;
use crate::star_measure::green::SUPERPIXEL_CENTRE_OFFSET;
use crate::star_measure::{domain, install_in_span, PixelNoise};

use super::event_mask::{median16, median8, EventOverlay, MAD_SIGMA, THETA, Z};
use super::{detect_with, near_clip, DetectionReport, FieldWidth, SaturationPlane};

/// The grid's cell, native pixels (128 lattice pixels).
pub(crate) const CELL: usize = 256;
/// The spacing of a cell's samples of one colour, native pixels (every 4th pixel of the lattice, each way).
pub(crate) const STRIDE: usize = 8;

/// The colour index of the pixel `(x, y)`: the parity of the column, and twice that of the row.
#[inline(always)]
fn colour(x: usize, y: usize) -> usize {
    (x & 1) | ((y & 1) << 1)
}

/// The `R + G1 + G2 + B` sum of every 2 × 2 cell of a `w` × `h` mosaic: `(plane, w / 2, h / 2)`. The sites are
/// independent, so the plane's noise is white by construction. An odd last row or column is left out.
///
/// # Panics
/// When `mosaic.len() != w * h`.
pub(crate) fn super_sum(mosaic: &[f32], w: usize, h: usize) -> (Vec<f32>, usize, usize) {
    assert_eq!(mosaic.len(), w * h, "mosaic does not match its geometry");
    let (sw, sh) = (w / 2, h / 2);
    let mut out = vec![0f32; sw * sh];
    if sw == 0 {
        return (out, sw, sh);
    }
    out.par_chunks_mut(sw).enumerate().for_each(|(j, row)| {
        let a = &mosaic[2 * j * w..2 * j * w + 2 * sw];
        let b = &mosaic[(2 * j + 1) * w..(2 * j + 1) * w + 2 * sw];
        for (i, v) in row.iter_mut().enumerate() {
            *v = (a[2 * i] + a[2 * i + 1]) + (b[2 * i] + b[2 * i + 1]);
        }
    });
    (out, sw, sh)
}

/// A seed of the super-pixel plane in native pixels: positions × 2 plus the centre offset (super-pixel `i` covers
/// native columns `2i` and `2i + 1`, so its centre is `2i + 0.5`); the peak is a 4-site sum, so one site's is a quarter.
/// The flux stays: the fit measures it again.
pub(crate) fn to_native(s: &Seed) -> Seed {
    Seed {
        x: 2.0 * s.x + SUPERPIXEL_CENTRE_OFFSET,
        y: 2.0 * s.y + SUPERPIXEL_CENTRE_OFFSET,
        peak: s.peak / 4.0,
        flux: s.flux,
    }
}

/// The 3σ-clipped median and σ of `s` (3 rounds, then the final statistics), as the mesh reads a cell; `None` under 10
/// finite samples.
fn clipped(s: &mut Vec<f32>) -> Option<(f32, f32)> {
    let med = |v: &mut [f32]| -> f32 {
        let k = v.len() / 2;
        *v.select_nth_unstable_by(k, f32::total_cmp).1
    };
    let mut m = 0.0f32;
    let mut sg = 0.0f32;
    let mut dev: Vec<f32> = Vec::with_capacity(s.len());
    for round in 0..4 {
        if s.len() < 10 {
            break;
        }
        m = med(s);
        dev.clear();
        dev.extend(s.iter().map(|v| (v - m).abs()));
        sg = MAD_SIGMA * med(&mut dev);
        if round == 3 || sg < 1e-6 {
            break;
        }
        let (lo, hi) = (m - 3.0 * sg, m + 3.0 * sg);
        s.retain(|&v| v >= lo && v <= hi);
    }
    (s.len() >= 10).then_some((m, sg.max(0.001)))
}

/// The sky and the noise of each colour on a grid of cells.
struct Grid {
    nx: usize,
    ny: usize,
    /// `[colour][cell]`.
    bg: [Vec<f32>; 4],
    sigma: [Vec<f32>; 4],
    /// `[colour][cell]`: the least of `sky + Z σ` over the cell and its 8 neighbours, the pre-test's threshold.
    thr: [Vec<f32>; 4],
}

impl Grid {
    /// `None` when no cell of some colour holds ten finite samples (a plane that small has no sky to read). A cell
    /// with fewer takes the median of its colour's other cells.
    fn build(mosaic: &[f32], w: usize, h: usize) -> Option<Grid> {
        let (nx, ny) = (w.div_ceil(CELL), h.div_ceil(CELL));
        let n = nx * ny;
        let cells: Vec<Option<(f32, f32)>> = (0..4 * n)
            .into_par_iter()
            .map(|k| {
                let (c, ci) = (k / n, k % n);
                let (ox, oy) = (c & 1, c >> 1);
                let (x0, y0) = ((ci % nx) * CELL, (ci / nx) * CELL);
                let (x1, y1) = ((x0 + CELL).min(w), (y0 + CELL).min(h));
                let mut s: Vec<f32> = Vec::with_capacity((CELL / STRIDE) * (CELL / STRIDE));
                // CELL and STRIDE are even: the first sample of the colour in the cell is at (x0 + ox, y0 + oy).
                let mut y = y0 + oy;
                while y < y1 {
                    let row = &mosaic[y * w..(y + 1) * w];
                    let mut x = x0 + ox;
                    while x < x1 {
                        let v = row[x];
                        if v.is_finite() {
                            s.push(v);
                        }
                        x += STRIDE;
                    }
                    y += STRIDE;
                }
                clipped(&mut s)
            })
            .collect();
        let mut bg: [Vec<f32>; 4] = Default::default();
        let mut sigma: [Vec<f32>; 4] = Default::default();
        for c in 0..4 {
            let valid: Vec<(f32, f32)> = cells[c * n..(c + 1) * n].iter().flatten().copied().collect();
            if valid.is_empty() {
                return None;
            }
            let mut b: Vec<f32> = valid.iter().map(|v| v.0).collect();
            let mut s: Vec<f32> = valid.iter().map(|v| v.1).collect();
            let (kb, ks) = (b.len() / 2, s.len() / 2);
            let mb = *b.select_nth_unstable_by(kb, f32::total_cmp).1;
            let ms = *s.select_nth_unstable_by(ks, f32::total_cmp).1;
            bg[c] = cells[c * n..(c + 1) * n].iter().map(|v| v.map_or(mb, |p| p.0)).collect();
            sigma[c] = cells[c * n..(c + 1) * n].iter().map(|v| v.map_or(ms, |p| p.1)).collect();
        }
        let mut thr: [Vec<f32>; 4] = Default::default();
        for c in 0..4 {
            thr[c] = (0..n)
                .map(|ci| {
                    let (cx, cy) = (ci % nx, ci / nx);
                    let mut t = f32::INFINITY;
                    for yy in cy.saturating_sub(1)..=(cy + 1).min(ny - 1) {
                        for xx in cx.saturating_sub(1)..=(cx + 1).min(nx - 1) {
                            t = t.min(bg[c][yy * nx + xx] + Z * sigma[c][yy * nx + xx]);
                        }
                    }
                    t
                })
                .collect();
        }
        Some(Grid { nx, ny, bg, sigma, thr })
    }

    /// Each colour's `(sky, noise)` at the pixel `(x, y)`: the bilinear interpolation of the cells' values, which sit at
    /// the cells' centres.
    fn at(&self, x: usize, y: usize) -> [(f32, f32); 4] {
        let half = (CELL / 2) as f32;
        let (fx, fy) = ((x as f32 - half) / CELL as f32, (y as f32 - half) / CELL as f32);
        let (ix, iy) = (fx.floor(), fy.floor());
        let (tx, ty) = (fx - ix, fy - iy);
        let cl = |i: f32, n: usize| (i.max(0.0) as usize).min(n - 1);
        let (x0, x1) = (cl(ix, self.nx), cl(ix + 1.0, self.nx));
        let (y0, y1) = (cl(iy, self.ny), cl(iy + 1.0, self.ny));
        let (w00, w10, w01, w11) = ((1.0 - tx) * (1.0 - ty), tx * (1.0 - ty), (1.0 - tx) * ty, tx * ty);
        let lerp = |g: &[f32]| {
            w00 * g[y0 * self.nx + x0]
                + w10 * g[y0 * self.nx + x1]
                + w01 * g[y1 * self.nx + x0]
                + w11 * g[y1 * self.nx + x1]
        };
        std::array::from_fn(|c| (lerp(&self.bg[c]), lerp(&self.sigma[c])))
    }
}

/// The height test of [`super::event_mask`] on a 5 × 5 stamp of `z` values (centre `z[2][2]`, local σ 1): the cheap
/// 3 × 3 count first, then the median of the 8 neighbours and their scatter. `true`: the pixel stands over its
/// neighbours and goes on to the rim test.
fn stands_out(c: f32, n8: &[f32; 8]) -> bool {
    let below: usize = n8.iter().map(|&v| usize::from(c - v > Z)).sum();
    let nan = n8.iter().any(|v| v.is_nan());
    if !nan && below < 4 {
        return false;
    }
    let mut s = *n8;
    let m8 = median8(&mut s);
    let mut dev = [0f32; 8];
    for (a, v) in dev.iter_mut().zip(n8) {
        *a = (v - m8).abs();
    }
    let s8 = MAD_SIGMA * median8(&mut dev);
    c - m8 > Z * 1.0f32.max(s8)
}

/// The sharpness test of [`super::event_mask`]: the 8 neighbours without their largest, above the median of the 5 × 5
/// rim, hold less than [`THETA`] of the pixel's height above that rim. `true`: an event.
fn holds_no_light(c: f32, n8: &[f32; 8], rim: &mut [f32; 16]) -> bool {
    let sum8: f32 = n8.iter().sum();
    let max8 = n8.iter().copied().fold(f32::NEG_INFINITY, f32::max);
    let b = median16(rim);
    (sum8 - max8) - 7.0 * b < THETA * (c - b)
}

/// Both tests on the 5 × 5 stamp `z`.
fn is_event(z: &[[f32; 5]; 5]) -> bool {
    let c = z[2][2];
    let n8 = [z[1][1], z[1][2], z[1][3], z[2][1], z[2][3], z[3][1], z[3][2], z[3][3]];
    if !stands_out(c, &n8) {
        return false;
    }
    let mut rim = [0f32; 16];
    let mut k = 0;
    for (j, row) in z.iter().enumerate() {
        for (i, &v) in row.iter().enumerate() {
            if j == 0 || j == 4 || i == 0 || i == 4 {
                rim[k] = v;
                k += 1;
            }
        }
    }
    holds_no_light(c, &n8, &mut rim)
}

/// The events of a mosaic (in working units) under the rule in the module doc, with their same-colour in-painted values
/// (the median of the 8 neighbours two pixels away, read on the mosaic as it was). Empty for a mosaic under 5 px or
/// with no readable sky on some colour. A pixel within 2 px of the edge is never an event.
pub(crate) fn native_events(mosaic: &[f32], w: usize, h: usize) -> EventOverlay {
    let started = Instant::now();
    let none = || EventOverlay::from_events(w * h, Vec::new());
    if w < 5 || h < 5 {
        return none();
    }
    let Some(grid) = Grid::build(mosaic, w, h) else {
        warn!(
            width = w,
            height = h,
            "native event mask: no readable sky on a colour; no events"
        );
        return none();
    };
    let grid = &grid;
    let rows: Vec<(Vec<(usize, f32)>, usize)> = (2..h - 2)
        .into_par_iter()
        .map(|y| {
            let mut out = Vec::new();
            let mut pre = 0usize;
            let row = &mosaic[y * w..(y + 1) * w];
            let cy = y / CELL;
            for cx in 0..grid.nx {
                let (x0, x1) = (cx * CELL, ((cx + 1) * CELL).min(w));
                let cell = cy * grid.nx + cx;
                let t = [grid.thr[colour(0, y)][cell], grid.thr[colour(1, y)][cell]];
                // 16 pixels at a time: the per-pixel work only inside a chunk that holds a candidate.
                for (k, ch) in row[x0..x1].chunks(16).enumerate() {
                    let mut any = false;
                    for (j, &v) in ch.iter().enumerate() {
                        any |= v > t[j & 1];
                    }
                    if !any {
                        continue;
                    }
                    for (j, &v) in ch.iter().enumerate() {
                        let x = x0 + 16 * k + j;
                        if !(v > t[j & 1]) || x < 2 || x + 2 >= w {
                            continue;
                        }
                        let sk = grid.at(x, y);
                        let (b0, s0) = sk[colour(x, y)];
                        if !((v - b0) / s0 > Z) {
                            continue;
                        }
                        pre += 1;
                        let mut z = [[0f32; 5]; 5];
                        for (dj, zr) in z.iter_mut().enumerate() {
                            let yy = y + dj - 2;
                            for (di, zv) in zr.iter_mut().enumerate() {
                                let xx = x + di - 2;
                                let (b, s) = sk[colour(xx, yy)];
                                *zv = (mosaic[yy * w + xx] - b) / s;
                            }
                        }
                        if is_event(&z) {
                            let mut nb = [0f32; 8];
                            let mut q = 0;
                            for dj in [-2i64, 0, 2] {
                                for di in [-2i64, 0, 2] {
                                    if dj != 0 || di != 0 {
                                        nb[q] = mosaic[(y as i64 + dj) as usize * w + (x as i64 + di) as usize];
                                        q += 1;
                                    }
                                }
                            }
                            out.push((y * w + x, median8(&mut nb)));
                        }
                    }
                }
            }
            (out, pre)
        })
        .collect();
    let pretest: usize = rows.iter().map(|r| r.1).sum();
    let events: Vec<(usize, f32)> = rows.into_iter().flat_map(|r| r.0).collect();
    let overlay = EventOverlay::from_events(w * h, events);
    debug!(
        width = w,
        height = h,
        pretest,
        events = overlay.len(),
        duration_ms = started.elapsed().as_millis() as u64,
        "detection native event mask built"
    );
    overlay
}

/// Patch the super-pixel sum `sum` (`sw` × `sh`, made from `mosaic`, `w` wide) with the in-painting of `events`: each
/// event's change lands in the sum of its own cell. The plane the corrected mosaic would give, to rounding, without a
/// copy of the mosaic.
pub(crate) fn patch_super_sum(
    sum: &mut [f32],
    sw: usize,
    sh: usize,
    events: &EventOverlay,
    mosaic: &[f32],
    w: usize,
) {
    for &(idx, new) in events.events() {
        let delta = new - mosaic[idx];
        let (x, y) = (idx % w, idx / w);
        if x / 2 < sw && y / 2 < sh {
            sum[(y / 2) * sw + x / 2] += delta;
        }
    }
}

/// The seeds of a mosaic (in working units, `w` × `h`) on the super-pixel plane with the native mask, in native pixels,
/// brightest first, with the detection's field width (in super-pixel units: the caller doubles it) and its report.
/// The events are found on the mosaic and reach the plane as a patch; the plane is then detected as a white-noise mono
/// plane without the mono mask (its events are already out).
///
/// `green` is the green sites' mask and the saturation plane read on them: a seed near the clip is no extended object,
/// as on a mono plane. It is judged on the mosaic's own green pixels, since the clip is a pixel's and not a sum's: of the
/// 3 × 3 about the nearest pixel, which always holds the green site nearest the seed. A star clipped in red or blue alone is
/// not named; the sum keeps a star's shape there until red is about ten times green.
pub(crate) fn detect_osc(
    working: &[f32],
    w: usize,
    h: usize,
    threshold: f64,
    max_stars: usize,
    green: Option<(&[bool], &SaturationPlane)>,
    pool: Option<&Arc<rayon::ThreadPool>>,
) -> (Vec<Seed>, FieldWidth, DetectionReport) {
    let near = |s: &Seed| {
        green.is_some_and(|(mask, sat)| near_clip(working, Some(mask), w, h, &to_native(s), sat))
    };
    let events = install_in_span(pool, || native_events(working, w, h));
    let (mut sum, sw, sh) = super_sum(working, w, h);
    patch_super_sum(&mut sum, sw, sh, &events, working, w);
    drop(events);
    let (noise, _) = domain::noise_model(&sum, sw, sh, None, pool);
    // `event_mask` false: the mono mask is not run on the sum, whose events the native mask has already taken out.
    let (found, width, report) = detect_with(
        &sum,
        sw,
        sh,
        &noise,
        threshold,
        max_stars,
        None,
        pool,
        PixelNoise::White,
        None,
        Some(&near),
        false,
    );
    (found.iter().map(to_native).collect(), width, report)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A deterministic Gaussian-ish noise stream.
    struct Rng(u64);
    impl Rng {
        fn g(&mut self) -> f32 {
            let mut a = 0.0f32;
            for _ in 0..12 {
                self.0 ^= self.0 << 13;
                self.0 ^= self.0 >> 7;
                self.0 ^= self.0 << 17;
                a += (self.0 >> 40) as f32 / (1u64 << 24) as f32;
            }
            a - 6.0
        }
    }

    /// The colour index of a pixel: the parity of the column, and twice that of the row.
    fn colour(x: usize, y: usize) -> usize {
        (x & 1) | ((y & 1) << 1)
    }

    /// An RGGB mosaic of per-colour sky and noise (R 500 ± 6, G 1200 ± 9, B 300 ± 5) and Gaussian stars of equal flux
    /// in every colour, `(cx, cy, fwhm, amp)`.
    fn scene(w: usize, h: usize, stars: &[(f64, f64, f64, f64)], seed: u64) -> Vec<f32> {
        let mut r = Rng(seed);
        let mut m = vec![0f32; w * h];
        for y in 0..h {
            for x in 0..w {
                let (sky, sg) = match colour(x, y) {
                    0 => (500.0, 6.0),
                    3 => (300.0, 5.0),
                    _ => (1200.0, 9.0),
                };
                let mut v = sky + sg * r.g();
                for &(cx, cy, fwhm, amp) in stars {
                    let s = fwhm / 2.354_820_045;
                    let r2 = (x as f64 - cx).powi(2) + (y as f64 - cy).powi(2);
                    v += (amp * (-0.5 * r2 / (s * s)).exp()) as f32;
                }
                m[y * w + x] = v;
            }
        }
        m
    }

    #[test]
    fn the_super_sum_adds_the_four_sites_of_each_cell() {
        let (w, h) = (9usize, 7usize);
        let m: Vec<f32> = (0..w * h).map(|i| (i * i % 97) as f32 + 0.5).collect();
        let (s, sw, sh) = super_sum(&m, w, h);
        assert_eq!((sw, sh, s.len()), (4, 3, 12), "an odd edge is left out");
        for cy in 0..sh {
            for cx in 0..sw {
                let at = |dx: usize, dy: usize| m[(2 * cy + dy) * w + 2 * cx + dx];
                let want = (at(0, 0) + at(1, 0)) + (at(0, 1) + at(1, 1));
                assert_eq!(s[cy * sw + cx].to_bits(), want.to_bits(), "cell ({cx}, {cy})");
            }
        }
        assert_eq!(super_sum(&m[..1], 1, 1).1, 0);
    }

    #[test]
    fn a_seed_maps_back_to_native_pixels() {
        let s = Seed {
            x: 10.0,
            y: 7.5,
            peak: 400.0,
            flux: 1234.0,
        };
        let n = to_native(&s);
        let off = crate::star_measure::green::SUPERPIXEL_CENTRE_OFFSET;
        assert_eq!(n.x, 20.0 + off);
        assert_eq!(n.y, 15.0 + off);
        assert_eq!(n.peak, 100.0, "the peak is a 4-site sum: one site's is a quarter");
        assert_eq!(n.flux, 1234.0, "the flux stays: the fit measures it again");
    }

    #[test]
    fn a_single_site_event_on_the_mosaic_is_masked() {
        let (w, h) = (128, 96);
        let mut m = scene(w, h, &[], 7);
        // one R, one G1 and one B pixel, each 15 sigma of its own colour above its sky
        let hot = [(40usize, 30usize, 90.0f32), (61, 30, 135.0), (81, 41, 75.0)];
        for &(x, y, a) in &hot {
            m[y * w + x] += a;
        }
        let e = native_events(&m, w, h);
        let at: Vec<usize> = e.events().iter().map(|v| v.0).collect();
        for &(x, y, _) in &hot {
            assert!(at.contains(&(y * w + x)), "hot pixel ({x}, {y}) is an event; events {at:?}");
        }
        for &(idx, v) in e.events() {
            let (x, y) = (idx % w, idx / w);
            let want = match colour(x, y) {
                0 => 500.0,
                3 => 300.0,
                _ => 1200.0,
            };
            assert!((v - want).abs() < 30.0, "pixel ({x}, {y}) in-painted with {v}, its colour's sky {want}");
        }
        assert!(e.len() <= 4, "no flood of events: {}", e.len());
    }

    #[test]
    fn a_star_of_fwhm_1_7_px_on_the_mosaic_is_not_masked() {
        let (w, h) = (96, 64);
        let mut n = 0;
        for (a, b) in [(0.0, 0.0), (0.5, 0.0), (0.0, 0.5), (0.5, 0.5), (0.25, 0.75), (1.0, 1.0)] {
            for fwhm in [1.7, 2.0] {
                let m = scene(w, h, &[(40.0 + a, 30.0 + b, fwhm, 900.0)], 11 + n);
                n += 1;
                let e = native_events(&m, w, h);
                let near: Vec<_> = e
                    .events()
                    .iter()
                    .map(|v| ((v.0 % w) as f64, (v.0 / w) as f64))
                    .filter(|p| (p.0 - 40.0 - a).hypot(p.1 - 30.0 - b) < 4.0)
                    .collect();
                assert!(near.is_empty(), "star FWHM {fwhm} phase ({a}, {b}) lost pixels {near:?}");
            }
        }
    }

    #[test]
    fn the_patched_sum_is_the_sum_of_the_corrected_mosaic() {
        let (w, h) = (130, 98);
        let mut m = scene(w, h, &[(60.0, 40.0, 2.4, 600.0)], 3);
        for &(x, y, a) in &[(20usize, 20usize, 120.0f32), (21, 20, 150.0), (99, 71, 100.0), (4, 4, 90.0)] {
            m[y * w + x] += a;
        }
        let e = native_events(&m, w, h);
        assert!(e.len() >= 2, "events found");
        let mut c = m.clone();
        for &(i, v) in e.events() {
            c[i] = v;
        }
        let (mut s, sw, sh) = super_sum(&m, w, h);
        patch_super_sum(&mut s, sw, sh, &e, &m, w);
        let want = super_sum(&c, w, h).0;
        assert!(s.iter().zip(&want).all(|(a, b)| (a - b).abs() < 1e-2), "patched sum");
    }

    /// Rule R through the mosaic detection: three stars of FWHM 40 px native, 20 px on the super-pixel sum the detector
    /// reads, and a pool under `POOL_N_MIN`, so rule W leaves the field at 3 px and pass 2 splits each star into
    /// fragments; only the own-scale rescue brings back one seed per star.
    #[test]
    fn rule_r_gives_a_wide_mosaic_star_one_seed() {
        let (w, h) = (512, 384);
        let at = [(120.0, 120.0, 40.0, 10.0), (260.0, 220.0, 40.0, 10.0), (400.0, 140.0, 40.0, 10.0)];
        let m = scene(w, h, &at, 5);
        let (seeds, width, report) = detect_osc(&m, w, h, 6.0, 24576, None, None);
        assert_eq!(width.fwhm_px, 3.0, "the small pool leaves the field at 3 px (super-pixel units): {width:?}");
        assert!(report.structure_dropped > 0, "pass 2 split the stars into fragments: {}", report.structure_dropped);
        assert_eq!(seeds.len(), at.len(), "one seed per star: {seeds:?}");
        for &(x, y, ..) in &at {
            assert!(seeds.iter().any(|s| (s.x - x).hypot(s.y - y) < 2.0), "no seed on the star at ({x}, {y}): {seeds:?}");
        }
    }
}
