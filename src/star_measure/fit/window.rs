//! The fit's window follows the star (starloom #5, OY2 / E4; spec §4.3).
//!
//! A star's own light decides how much of the frame its fit reads. The growth curve of the star (ring means about the
//! seed, outward to the radius where the profile has reached the sky; Stetson 1990) gives its half-flux radius
//! `s_half`, and the fit's window is a square of half-size `ceil(2 · 2 · s_half)` px, clamped to
//! [`HALF_MIN`]..=[`HALF_MAX`]. The curve is cut at [`GROWTH_CAP_PX`], not at half the distance to the nearest brighter
//! seed: a brighter neighbour's own pixels are masked from the rings instead (`nb_mask`, `nb_all`, see
//! [`brighter_nb`]), so a close pair no longer shrinks the fainter star's window. A window that crosses the frame's
//! edge is refused [`WindowStatus::Border`].
//!
//! A crowded star's curve reads only the apertures the star owns (Stetson 1990): where the neighbours' masks and the
//! frame's edge leave no pixel in the outer 30 % of its rings, the curve goes back to half its rings and ends there
//! (`growth`), so a star with room for 16 rings or more is not refused `NoFlux` for the rings it never owned.
//!
//! The sky edge is read in two ways and the glow rule picks between them (E4c, `edge_flat` 1 and `edge_glow` 2): the
//! first ring from which the profile stops falling by more than the rings' own noise ([`flat_edge`]), and the first
//! ring at which the profile is within the noise of the sky (the median of the outer 30 % of the rings). The profile's
//! own edge stands only where the sky edge lies more than [`EDGE_GLOW`] times beyond it and the profile past it never
//! falls again as a star's inner profile does ([`EDGE_POST`]); then the local sky is the annulus just past the edge.
//!
//! # References
//!
//! - Stetson, P. B. (1990). On the growth-curve method for calibrating stellar photometry with CCDs. *Publications of
//!   the Astronomical Society of the Pacific*, 102, 932. doi:10.1086/132719
//! - Moffat, A. F. J. (1969). A Theoretical Investigation of Focal Stellar Images in the Photographic Emulsion and
//!   Application to Photographic Photometry. *Astronomy and Astrophysics*, 3, 455. (No DOI; the profile whose wing's
//!   fall [`EDGE_SLOPE`] and [`EDGE_POST`] are drawn from.)

use std::sync::Arc;

use crate::star_measure::nearest_px;
use super::Seed;

/// The smallest window half-size, px.
pub(crate) const HALF_MIN: usize = 5;
/// The largest window half-size, px (the half-cap of the record).
pub(crate) const HALF_MAX: usize = 64;
/// The window's half-size is this many times twice the star's half-flux radius (the record's `--factor 2`).
pub(crate) const WINDOW_FACTOR: f64 = 2.0;
/// The growth curve is read out to this radius at most, px.
pub(crate) const GROWTH_CAP_PX: f64 = 64.0;
/// The brighter neighbours that mask a star's rings are searched within this reach, px.
pub(crate) const NB_REACH_PX: f64 = 128.0;
/// The first ring count of the growth curve; it doubles up to [`RINGS_MAX`] while no sky edge is found.
const RINGS_START: usize = 16;
/// The most rings of the growth curve (one px each).
const RINGS_MAX: usize = 64;
/// The cell of the grid of seeds, px.
const SEED_CELL_PX: f64 = 64.0;
/// E4c `edge_flat` (the record's 1): two falls in a row within this many times their noise are a flat profile.
const EDGE_FLAT: f64 = 1.0;
/// E4c `edge_glow` (the record's 2): the profile's own edge stands only where the sky edge lies beyond this many times it.
const EDGE_GLOW: f64 = 2.0;
/// A ring's fall that shows the profile falling, in units of its noise.
const EDGE_FALL: f64 = 3.0;
/// A fall under this share of the steepest one is the star's wing ending. A Moffat profile of β 3 falls at 1.3 % of its
/// steepest rate 2 FWHM out, β 2 at 1.7 % 3 FWHM out (Moffat 1969).
const EDGE_SLOPE: f64 = 0.02;
/// Past the star's own edge, a ring's fall over this share of the steepest is the star's inner profile (a Moffat of β 3
/// falls at 27 % of its steepest rate 1 FWHM out), so the edge was noise, not the wing's end.
const EDGE_POST: f64 = 0.25;

/// What the window of one seed is.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Window {
    /// The half-flux radius of the star's growth curve, px (`NaN` when the curve holds no flux).
    pub s_half: f64,
    /// The growth curve's sky (the fit's starting background).
    pub bg: f64,
    /// The window's half-size, px.
    pub half: usize,
    /// Whether the window can be fitted.
    pub status: WindowStatus,
}

/// Whether a seed's window can be fitted.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum WindowStatus {
    Ok,
    /// The growth curve holds no flux above its sky.
    NoFlux,
    /// The window crosses the frame's edge.
    Border,
}

/// A grid of the seeds' indices (cells of [`SEED_CELL_PX`]), for the nearest-brighter questions. The seeds are in flux
/// order, the brightest first: a seed's place in the list is what says which of two is the brighter ([`brighter_nb`]).
pub(crate) struct SeedGrid {
    cols: usize,
    rows: usize,
    cells: Arc<Vec<Vec<u32>>>,
    /// Seeds left out of every answer, sorted.
    left_out: Vec<u32>,
}

impl SeedGrid {
    pub(crate) fn new(seeds: &[Seed], w: usize, h: usize) -> SeedGrid {
        debug_assert!(seeds.windows(2).all(|p| p[0].flux >= p[1].flux), "a seed's place in the list is its brightness: the list is in flux order");
        let cols = (w as f64 / SEED_CELL_PX) as usize + 1;
        let rows = (h as f64 / SEED_CELL_PX) as usize + 1;
        let mut cells = vec![Vec::new(); cols * rows];
        for (i, s) in seeds.iter().enumerate() {
            let cx = ((s.x / SEED_CELL_PX).max(0.0) as usize).min(cols - 1);
            let cy = ((s.y / SEED_CELL_PX).max(0.0) as usize).min(rows - 1);
            cells[cy * cols + cx].push(i as u32);
        }
        SeedGrid { cols, rows, cells: Arc::new(cells), left_out: Vec::new() }
    }

    /// The same grid without the seeds `out` (their places in the list, sorted).
    pub(crate) fn without(&self, out: &[u32]) -> SeedGrid {
        SeedGrid { cols: self.cols, rows: self.rows, cells: self.cells.clone(), left_out: out.to_vec() }
    }

    /// Calls `f` with the index of every seed in a cell within `reach` px of `(x, y)` (the cells' square, not the disc).
    pub(super) fn near(&self, x: f64, y: f64, reach: f64, mut f: impl FnMut(usize)) {
        let c0 = (((x - reach) / SEED_CELL_PX).floor().max(0.0)) as usize;
        let c1 = ((((x + reach) / SEED_CELL_PX).floor().max(0.0)) as usize).min(self.cols - 1);
        let r0 = (((y - reach) / SEED_CELL_PX).floor().max(0.0)) as usize;
        let r1 = ((((y + reach) / SEED_CELL_PX).floor().max(0.0)) as usize).min(self.rows - 1);
        for r in r0..=r1 {
            for c in c0..=c1 {
                for &i in &self.cells[r * self.cols + c] {
                    if self.left_out.binary_search(&i).is_err() {
                        f(i as usize);
                    }
                }
            }
        }
    }
}

/// The growth curve's buffers, one per worker.
#[derive(Default)]
pub(crate) struct RingScratch {
    sum: Vec<f64>,
    cnt: Vec<u32>,
    tmp: Vec<f64>,
    /// The brighter neighbours' buffer: `window_of` and the fit of record (`fit::one`) both reuse it.
    pub(crate) nb: Vec<(f64, f64, f64)>,
}

/// The median of `v` (the mean of the two middle values for an even count), reordering it.
pub(crate) fn median(v: &mut [f64]) -> f64 {
    let n = v.len();
    let mid = n / 2;
    let (_, m, _) = v.select_nth_unstable_by(mid, f64::total_cmp);
    let hi = *m;
    if n % 2 == 1 {
        hi
    } else {
        let lo = v[..mid].iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        0.5 * (lo + hi)
    }
}

#[inline]
fn present(data: &[f32], mask: Option<&[bool]>, i: usize) -> bool {
    data[i].is_finite() && mask.map_or(true, |m| m[i])
}

/// The first ring at which the star's own profile stops falling, if any, with the steepest fall seen. The profile must
/// first be seen falling (one ring's fall over [`EDGE_FALL`] times its noise; a wide star's core is flat); the edge is
/// then the first ring from which two falls in a row are within [`EDGE_FLAT`] times their noise or under
/// [`EDGE_SLOPE`] of the steepest fall.
fn flat_edge(sum: &[f64], cnt: &[u32], nr: usize, sigma: f64) -> Option<(usize, f64)> {
    let mean = |k: usize| sum[k] / cnt[k] as f64;
    let dn = |a: usize, c: usize| sigma * (1.0 / cnt[a] as f64 + 1.0 / cnt[c] as f64).sqrt();
    let (mut steep, mut seen) = (0.0f64, false);
    for k in 0..nr.saturating_sub(2) {
        if cnt[k] == 0 || cnt[k + 1] == 0 || cnt[k + 2] == 0 {
            continue;
        }
        let (d0, n0) = (mean(k) - mean(k + 1), dn(k, k + 1));
        let (d1, n1) = (mean(k + 1) - mean(k + 2), dn(k + 1, k + 2));
        steep = steep.max(d0);
        if d0 > EDGE_FALL * n0 {
            seen = true;
        }
        if seen && d0 <= (EDGE_FLAT * n0).max(EDGE_SLOPE * steep) && d1 <= (EDGE_FLAT * n1).max(EDGE_SLOPE * steep) {
            return Some((k, steep));
        }
    }
    None
}

/// The local sky past the edge `k`: the median of the ring means of rings `k` to `k + max(3, k/2)`.
fn annulus_sky(sc: &mut RingScratch, k: usize, nr: usize) -> Option<f64> {
    sc.tmp.clear();
    for j in k..(k + 3.max(k / 2)).min(nr) {
        if sc.cnt[j] > 0 {
            sc.tmp.push(sc.sum[j] / sc.cnt[j] as f64);
        }
    }
    if sc.tmp.is_empty() {
        None
    } else {
        Some(median(&mut sc.tmp))
    }
}

/// The growth curve of one star (Stetson 1990): ring means about the seed `s`, out to the star's sky edge (at most
/// [`GROWTH_CAP_PX`]), and the half-flux radius with the sky. `sigma` is the plane's pixel noise; `nb` the brighter
/// neighbours whose pixels are left out of the rings ([`brighter_nb`], offsets from the seed). Returns
/// `(half-flux radius, sky)`; the radius is `NaN` when the curve holds no flux above its sky, both when no ring holds
/// a pixel.
///
/// A crowded star owns only the apertures that hold its pixels: when the outer 30 % of a curve's rings hold none (the
/// neighbours' masks and the frame's edge take them all), the curve goes back to half its rings and ends there, as at
/// [`RINGS_MAX`] (the glow rule, else the last sky-free ring), instead of giving up. A curve already at [`RINGS_START`]
/// rings with no pixel in its sky rings is `NaN` (the cell is too small to read a sky).
pub(crate) fn growth(
    data: &[f32],
    mask: Option<&[bool]>,
    w: usize,
    h: usize,
    s: &Seed,
    sigma: f64,
    sc: &mut RingScratch,
    nb: &[(f64, f64, f64)],
) -> (f64, f64) {
    let mut big_r = RINGS_START;
    // the most rings this star's curve may use: `RINGS_MAX`, until a sky ring holds no pixel and the curve is sent back
    let mut cap = RINGS_MAX;
    let mut near: Vec<(f64, f64, f64)> = Vec::new();
    loop {
        let nr = big_r;
        // a neighbour farther than 2 nr owns no pixel within nr of the seed
        near.clear();
        near.extend(nb.iter().filter(|v| v.0 * v.0 + v.1 * v.1 < 4.0 * (nr * nr) as f64).copied());
        sc.sum.clear();
        sc.sum.resize(nr, 0.0);
        sc.cnt.clear();
        sc.cnt.resize(nr, 0);
        let (cx, cy) = (nearest_px(s.x), nearest_px(s.y));
        let (x0, x1) = ((cx - nr as i64).max(0), (cx + nr as i64).min(w as i64 - 1));
        let (y0, y1) = ((cy - nr as i64).max(0), (cy + nr as i64).min(h as i64 - 1));
        for y in y0..=y1 {
            let dy = y as f64 - s.y;
            let row = y as usize * w;
            for x in x0..=x1 {
                let dx = x as f64 - s.x;
                let k = (dx * dx + dy * dy).sqrt() as usize;
                if k < nr && !nb_masked(&near, dx, dy) {
                    let i = row + x as usize;
                    if present(data, mask, i) {
                        sc.sum[k] += data[i] as f64;
                        sc.cnt[k] += 1;
                    }
                }
            }
        }
        let last = nr * 7 / 10;
        // the sky: the median of the outer 30 % of the rings (rings with pixels)
        sc.tmp.clear();
        for k in (nr * 7 / 10)..nr {
            if sc.cnt[k] > 0 {
                sc.tmp.push(sc.sum[k] / sc.cnt[k] as f64);
            }
        }
        if sc.tmp.is_empty() {
            // the neighbours' masks and the frame's edge cut the star's area short of the outer rings: the star owns
            // only the apertures that hold pixels, so the curve goes back to half its rings and ends there
            if nr > RINGS_START {
                cap = nr / 2;
                big_r = cap;
                continue;
            }
            return (f64::NAN, f64::NAN);
        }
        let mut b = median(&mut sc.tmp);
        // the sky edge: the first ring whose excess over the sky is within its noise, two rings in a row
        let mut edge = None;
        for k in 1..last.saturating_sub(1) {
            let (c0, c1) = (sc.cnt[k], sc.cnt[k + 1]);
            if c0 == 0 || c1 == 0 {
                continue;
            }
            let e0 = sc.sum[k] / c0 as f64 - b;
            let e1 = sc.sum[k + 1] / c1 as f64 - b;
            if e0 <= sigma / (c0 as f64).sqrt() && e1 <= sigma / (c1 as f64).sqrt() {
                edge = Some(k);
                break;
            }
        }
        if edge.is_none() && nr < cap {
            big_r = (nr * 2).min(RINGS_MAX);
            continue;
        }
        // the glow rule: past the star's own edge the profile never falls as a star's inner profile does (a fall over
        // EDGE_POST of the steepest one there is the star's own core: its early "edge" was noise)
        if let Some((kf, steep)) = flat_edge(&sc.sum, &sc.cnt, nr, sigma) {
            let eo = edge.unwrap_or(last).min(nr - 1);
            let mut post = 0.0f64;
            for k in kf..eo {
                if sc.cnt[k] > 0 && sc.cnt[k + 1] > 0 {
                    post = post.max(sc.sum[k] / sc.cnt[k] as f64 - sc.sum[k + 1] / sc.cnt[k + 1] as f64);
                }
            }
            if edge.unwrap_or(last) as f64 > EDGE_GLOW * kf as f64 && post <= EDGE_POST * steep {
                if let Some(bl) = annulus_sky(sc, kf, nr) {
                    b = bl;
                    edge = Some(kf);
                }
            }
        }
        let r_e = (edge.unwrap_or(last) as f64).min(GROWTH_CAP_PX.max(3.0)).max(2.0) as usize;
        // flux inside r_e by ring (area-corrected, so a ring cut by the border or a mask keeps its weight)
        let ring_area = |k: usize| std::f64::consts::PI * (((k + 1) * (k + 1)) as f64 - (k * k) as f64);
        let mut total = 0.0;
        for k in 0..r_e.min(nr) {
            if sc.cnt[k] > 0 {
                total += ring_area(k) * (sc.sum[k] / sc.cnt[k] as f64 - b);
            }
        }
        if !(total > 0.0) {
            return (f64::NAN, b);
        }
        let mut cum = 0.0;
        for k in 0..r_e.min(nr) {
            if sc.cnt[k] > 0 {
                let f = ring_area(k) * (sc.sum[k] / sc.cnt[k] as f64 - b);
                if cum + f >= 0.5 * total {
                    let frac = ((0.5 * total - cum) / f).clamp(0.0, 1.0);
                    return ((k as f64 + frac).max(0.5), b);
                }
                cum += f;
            }
        }
        return (r_e as f64 * 0.5, b);
    }
}

/// The seeds that mask seed `i`'s rings, within `reach` px of it, as `(ux, uy, rho²)` with `u` the offset from seed `i`:
/// every brighter seed (earlier in the list; `rho² = 1`, the bisector), and with `all` every other seed too, a fainter
/// one at `rho² = min(1, its peak / the seed's peak)`, so a faint neighbour owns only the pixels it is nearest in
/// proportion to its brightness. A pixel at offset `q` is the neighbour's when `|q - u| < rho |q|` ([`nb_masked`]). Only
/// the seeds in `grid` are neighbours: the list entry puts a position where nothing was detected after them, in no cell.
pub(crate) fn brighter_nb(
    seeds: &[Seed],
    grid: &SeedGrid,
    i: usize,
    reach: f64,
    all: bool,
    out: &mut Vec<(f64, f64, f64)>,
) {
    out.clear();
    let s = &seeds[i];
    grid.near(s.x, s.y, reach, |j| {
        if j < i || (all && j != i) {
            debug_assert!(if j < i { seeds[j].flux >= s.flux } else { s.flux >= seeds[j].flux }, "the list is in flux order");
            let (ux, uy) = (seeds[j].x - s.x, seeds[j].y - s.y);
            let d2 = ux * ux + uy * uy;
            if d2 <= reach * reach && d2 > 0.0 {
                let rho2 = if j < i || !(s.peak > 0.0) { 1.0 } else { (seeds[j].peak.max(0.0) / s.peak).min(1.0) };
                out.push((ux, uy, rho2));
            }
        }
    });
}

/// Whether the pixel at offset `(qx, qy)` from the seed is a neighbour's: `|q - u| < rho |q|` for one of `nb`, that is
/// `(1 - rho²) |q|² - 2 q·u + |u|² < 0` (`rho = 1`: the bisector, `q·u > |u|² / 2`).
#[inline]
pub(crate) fn nb_masked(nb: &[(f64, f64, f64)], qx: f64, qy: f64) -> bool {
    nb.iter().any(|&(ux, uy, rho2)| (1.0 - rho2) * (qx * qx + qy * qy) - 2.0 * (qx * ux + qy * uy) + (ux * ux + uy * uy) < 0.0)
}

/// The fit's window of seed `i` (spec §4.3): the growth curve with the neighbours' cells masked, its half-flux radius,
/// and the half-size `ceil(WINDOW_FACTOR · 2 · s_half)` clamped to [`HALF_MIN`]..=[`HALF_MAX`]. `sigma` is the plane's
/// pixel noise, in the plane's units.
#[allow(clippy::too_many_arguments)]
pub(crate) fn window_of(
    data: &[f32],
    mask: Option<&[bool]>,
    w: usize,
    h: usize,
    seeds: &[Seed],
    grid: &SeedGrid,
    i: usize,
    sigma: f64,
    sc: &mut RingScratch,
) -> Window {
    let s = &seeds[i];
    let mut nb = std::mem::take(&mut sc.nb);
    brighter_nb(seeds, grid, i, NB_REACH_PX, true, &mut nb);
    let (sh, bg) = growth(data, mask, w, h, s, sigma, sc, &nb);
    sc.nb = nb;
    if !(sh.is_finite() && sh > 0.0) {
        return Window { s_half: f64::NAN, bg, half: 0, status: WindowStatus::NoFlux };
    }
    let half = half_size(sh);
    let status = if crosses_edge(nearest_px(s.x), nearest_px(s.y), half, w, h) {
        WindowStatus::Border
    } else {
        WindowStatus::Ok
    };
    Window { s_half: sh, bg, half, status }
}

/// Whether the square of half-size `half` about the pixel `(cx, cy)` reaches outside the `w × h` frame (its last row and
/// column included: the window holds `2 half + 1` pixels, all of them inside).
fn crosses_edge(cx: i64, cy: i64, half: usize, w: usize, h: usize) -> bool {
    let hh = half as i64;
    cx - hh < 0 || cy - hh < 0 || cx + hh >= w as i64 || cy + hh >= h as i64
}

/// The window's half-size for a half-flux radius `s_half`: `ceil(WINDOW_FACTOR · 2 · s_half)` px, clamped to
/// [`HALF_MIN`]..=[`HALF_MAX`].
pub(crate) fn half_size(s_half: f64) -> usize {
    ((WINDOW_FACTOR * 2.0 * s_half).ceil() as usize).clamp(HALF_MIN, HALF_MAX)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_support::{add_noise, gaussian_field};

    const BG: f32 = 100.0;
    const NOISE: f32 = 1.0;

    fn plane(n: usize, stars: &[(f64, f64, f64)], sigma_psf: f64) -> Vec<f32> {
        let mut d = gaussian_field(n, n, stars, sigma_psf, BG);
        add_noise(&mut d, NOISE, 7);
        d
    }

    fn seed(x: f64, y: f64, peak: f64) -> Seed {
        Seed { x, y, peak, flux: peak }
    }

    fn window(d: &[f32], n: usize, seeds: &[Seed], i: usize) -> Window {
        let grid = SeedGrid::new(seeds, n, n);
        window_of(d, None, n, n, seeds, &grid, i, NOISE as f64, &mut RingScratch::default())
    }

    #[test]
    fn the_window_half_size_is_ceil_4_s_half_clamped_5_to_64() {
        let n = 401;
        for (sigma_psf, want_clamp) in [(0.8, Some(HALF_MIN)), (3.0, None), (6.0, None), (30.0, Some(HALF_MAX))] {
            let d = plane(n, &[(200.0, 200.0, 2000.0)], sigma_psf);
            let seeds = [seed(200.0, 200.0, 2000.0)];
            let win = window(&d, n, &seeds, 0);
            assert_eq!(win.status, WindowStatus::Ok, "sigma {sigma_psf}: {win:?}");
            let expect = ((4.0 * win.s_half).ceil() as usize).clamp(5, 64);
            assert_eq!(win.half, expect, "sigma {sigma_psf}: {win:?}");
            if let Some(c) = want_clamp {
                assert_eq!(win.half, c, "sigma {sigma_psf} sits on the clamp: {win:?}");
            } else {
                // a Gaussian's half-flux radius is 1.1774 sigma; the rings read it within 6 %
                let truth = 1.1774 * sigma_psf;
                assert!((win.s_half - truth).abs() < 0.06 * truth, "sigma {sigma_psf}: s_half {}", win.s_half);
                assert!(win.half > HALF_MIN && win.half < HALF_MAX, "{win:?}");
            }
        }
        // the rule itself, at its edges
        assert_eq!(half_size(0.1), 5);
        assert_eq!(half_size(1.25), 5);
        assert_eq!(half_size(1.26), 6);
        assert_eq!(half_size(10.0), 40);
        assert_eq!(half_size(16.0), 64);
        assert_eq!(half_size(16.01), 64);
        assert_eq!(half_size(100.0), 64);
    }

    #[test]
    fn a_window_crossing_the_edge_is_refused_border() {
        let n = 301;
        // sigma 3: s_half 3.5, half 14; a seed 10 px from the left edge reaches past it
        let d = plane(n, &[(10.0, 150.0, 2000.0), (150.0, 150.0, 2000.0), (150.0, 290.0, 2000.0)], 3.0);
        let seeds = [seed(150.0, 150.0, 2000.0), seed(10.0, 150.0, 2000.0), seed(150.0, 290.0, 2000.0)];
        let inside = window(&d, n, &seeds, 0);
        assert_eq!(inside.status, WindowStatus::Ok, "{inside:?}");
        for i in [1, 2] {
            let win = window(&d, n, &seeds, i);
            assert_eq!(win.status, WindowStatus::Border, "seed {i}: {win:?}");
            assert!(win.half >= 11, "the half-size is still read: {win:?}");
        }
    }

    #[test]
    fn the_border_test_is_exact_at_the_frames_first_and_last_pixel() {
        // half 14 about 14 reaches pixel 0; about 13 it reaches pixel -1
        assert!(!crosses_edge(14, 100, 14, 301, 301));
        assert!(crosses_edge(13, 100, 14, 301, 301));
        assert!(!crosses_edge(100, 14, 14, 301, 301));
        assert!(crosses_edge(100, 13, 14, 301, 301));
        // about 286 it reaches pixel 300, the last; about 287 pixel 301, outside
        assert!(!crosses_edge(286, 100, 14, 301, 301));
        assert!(crosses_edge(287, 100, 14, 301, 301));
        assert!(!crosses_edge(100, 286, 14, 301, 301));
        assert!(crosses_edge(100, 287, 14, 301, 301));
    }

    #[test]
    fn a_field_without_a_star_has_no_flux() {
        let n = 201;
        // a flat, noiseless plane: every ring sits at the sky, the profile holds no flux whatever the noise draw
        let d = vec![BG; n * n];
        let win = window(&d, n, &[seed(100.0, 100.0, 1.0)], 0);
        assert_eq!(win.status, WindowStatus::NoFlux, "{win:?}");
        assert!(win.s_half.is_nan() && win.half == 0);
    }

    #[test]
    fn a_brighter_neighbours_cells_are_masked_and_the_window_is_not_shrunk() {
        let n = 301;
        let sigma_psf = 3.0;
        // a star five times brighter 14 px away (4.7 sigma), listed first: its core lies in the faint star's rings from 7 px (the bisector) on
        let lone = plane(n, &[(150.0, 150.0, 600.0)], sigma_psf);
        let pair = plane(n, &[(150.0, 150.0, 600.0), (164.0, 150.0, 3000.0)], sigma_psf);
        let w_lone = window(&lone, n, &[seed(150.0, 150.0, 600.0)], 0);
        let seeds = [seed(164.0, 150.0, 3000.0), seed(150.0, 150.0, 600.0)];
        let w_pair = window(&pair, n, &seeds, 1);
        assert_eq!(w_pair.status, WindowStatus::Ok);
        assert!(
            (w_pair.s_half - w_lone.s_half).abs() < 0.15 * w_lone.s_half,
            "pair {} lone {} {w_pair:?}",
            w_pair.s_half,
            w_lone.s_half
        );
        assert!(w_pair.half >= 12, "the window is not cut at half the distance to the neighbour (7 px): {w_pair:?}");
    }

    #[test]
    fn a_neighbour_of_higher_peak_listed_later_masks_the_star_too() {
        let n = 301;
        let lone = plane(n, &[(150.0, 150.0, 600.0)], 3.0);
        let pair = plane(n, &[(150.0, 150.0, 600.0), (164.0, 150.0, 3000.0)], 3.0);
        let w_lone = window(&lone, n, &[seed(150.0, 150.0, 600.0)], 0);
        // the list is in flux order, not in peak order: the later seed is only a neighbour through `nb_all`, and its
        // higher peak owns no more than the bisector gives it
        let seeds = [Seed { flux: 4000.0, ..seed(150.0, 150.0, 600.0) }, seed(164.0, 150.0, 3000.0)];
        let w_pair = window(&pair, n, &seeds, 0);
        assert_eq!(w_pair.status, WindowStatus::Ok);
        assert!(
            (w_pair.s_half - w_lone.s_half).abs() < 0.15 * w_lone.s_half,
            "pair {} lone {} {w_pair:?}",
            w_pair.s_half,
            w_lone.s_half
        );
    }

    /// The eight brighter seeds of a square grid of `step` px about the target at `(cx, cy)`; the target is listed last,
    /// so each of them masks it at the bisector. Their light is not in the plane: only the masks matter here.
    fn grid_around(cx: f64, cy: f64, step: f64, target_peak: f64) -> Vec<Seed> {
        let mut seeds = Vec::new();
        for dy in [-1.0, 0.0, 1.0] {
            for dx in [-1.0, 0.0, 1.0] {
                if dx != 0.0 || dy != 0.0 {
                    seeds.push(seed(cx + dx * step, cy + dy * step, 10.0 * target_peak));
                }
            }
        }
        seeds.push(seed(cx, cy, target_peak));
        seeds
    }

    /// Issue #24: a star whose neighbours' masks leave no pixel in the outer 30 % of its 64 rings was refused `NoFlux`
    /// (its sky was `NaN`); its curve goes back to 32 rings and ends there. The same star alone is the reference.
    #[test]
    fn a_crowded_stars_curve_goes_back_when_its_sky_rings_hold_no_pixel() {
        let n = 301;
        // a broad, bright star: no sky edge within 32 rings, so the curve doubles to 64
        let d = plane(n, &[(150.0, 150.0, 20000.0)], 5.0);
        let lone = window(&d, n, &[seed(150.0, 150.0, 20000.0)], 0);
        assert_eq!(lone.status, WindowStatus::Ok, "{lone:?}");
        // eight brighter seeds 48 px about it: its cell is a square of half-width 24, whose corners reach 34 px
        let seeds = grid_around(150.0, 150.0, 48.0, 20000.0);
        let crowded = window(&d, n, &seeds, seeds.len() - 1);
        assert_eq!(crowded.status, WindowStatus::Ok, "{crowded:?}");
        assert!(crowded.s_half.is_finite());
        assert!(
            (crowded.s_half - lone.s_half).abs() < 0.15 * lone.s_half,
            "crowded {} lone {} {crowded:?}",
            crowded.s_half,
            lone.s_half
        );
    }

    /// A cell too small for even 16 rings' sky (rings 11 to 15) has no sky to read: still `NoFlux`.
    #[test]
    fn a_cell_without_a_sky_at_16_rings_still_has_no_flux() {
        let n = 301;
        let d = plane(n, &[(150.0, 150.0, 20000.0)], 5.0);
        // neighbours 14 px about it: its cell is a square of half-width 7, whose corners reach 9.9 px
        let seeds = grid_around(150.0, 150.0, 14.0, 20000.0);
        let win = window(&d, n, &seeds, seeds.len() - 1);
        assert_eq!(win.status, WindowStatus::NoFlux, "{win:?}");
        assert!(win.s_half.is_nan());
    }

    #[test]
    fn the_neighbour_list_holds_brighter_seeds_at_the_bisector_and_the_rest_by_peak() {
        let seeds = [
            seed(100.0, 100.0, 1000.0), // 0: brighter than 1 (listed earlier)
            seed(110.0, 100.0, 400.0),  // 1: the seed asked about
            seed(100.0, 118.0, 100.0),  // 2: fainter, later
            seed(400.0, 400.0, 90.0),   // 3: out of reach
        ];
        let grid = SeedGrid::new(&seeds, 512, 512);
        let mut out = Vec::new();
        brighter_nb(&seeds, &grid, 1, NB_REACH_PX, true, &mut out);
        out.sort_by(|a, b| a.0.total_cmp(&b.0));
        assert_eq!(out.len(), 2, "{out:?}");
        assert_eq!(out[0], (-10.0, 0.0, 1.0));
        assert_eq!(out[1], (-10.0, 18.0, 100.0 / 400.0));
        // without `all`, only the brighter one
        brighter_nb(&seeds, &grid, 1, NB_REACH_PX, false, &mut out);
        assert_eq!(out, vec![(-10.0, 0.0, 1.0)]);
        // the bisector: the pixel 6 px toward the neighbour (u = (-10, 0)) is the neighbour's, 4 px is the seed's
        assert!(nb_masked(&[(-10.0, 0.0, 1.0)], -6.0, 0.0));
        assert!(!nb_masked(&[(-10.0, 0.0, 1.0)], -4.0, 0.0));
        // a faint neighbour (rho² 1/4, rho 1/2) owns a smaller disc about itself: |q - u| < |q| / 2
        assert!(nb_masked(&[(-10.0, 0.0, 0.25)], -9.0, 0.0));
        assert!(!nb_masked(&[(-10.0, 0.0, 0.25)], -6.0, 0.0));
    }
}
