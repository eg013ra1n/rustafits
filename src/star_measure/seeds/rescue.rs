//! The own-scale rescue of structure seeds (starloom #5, E8a; spec §4.2 rule R).
//!
//! On frames of 18-25 px stars the field width reads 1.5 or 3 px: a wide star's peak pixel is under the readability
//! gate, so the pool holds hot pixels or nothing. Pass 2 at that width breaks each wide star into 2-18 local maxima,
//! and the knot tests at the same width call almost every one of them structure (the plain ratio `snr_2f / snr` stands
//! near 1.76 against bounds of 0.97-1.35, and no compact source stands at F). 45-87 % of the stars that could vote lose
//! every seed there, and the survivors blend with their own fragments.
//!
//! The rescue reads each seed the knot tests called structure itself, in the seeds' order:
//!
//! 1. **Its own scale.** The plain matched-filter response `Σk·d / √Σk²` at the seed (Gaussian kernel, reach 3σ, the
//!    knot metrics' sums) along a ladder of kernel widths from the field width up in steps of √2. The response of a
//!    source peaks where the kernel matches it (Lindeberg 1998; for a Gaussian star exactly at its width), so the scale
//!    is the ladder's first maximum, refined by a parabola in log width. A response that falls at the first step has
//!    no scale wider than the field (the record's verdict stands); one that is not falling at the ladder's top
//!    ([`F_TOP_PX`]) is wider than any star the fit's window holds, or sits on such a source (the record's verdict
//!    stands; the top is read first). From a kernel σ of 4 px up (level 1 needs [`BLOCKS_PER_SIGMA`] = 2 blocks per σ of
//!    2 px blocks) the sums run on 2^L × 2^L block sums (L the largest with at least [`BLOCKS_PER_SIGMA`] blocks per σ,
//!    at most [`MAX_LEVEL`]), the kernel read at each block's centre.
//! 2. **Its own centre.** The iterated Gaussian-windowed centroid at that scale (σ = scale / 2.355; the windowed
//!    position of Bertin & Arnouts 1996, here our own code), on block sums with at least
//!    [`CENTROID_BLOCKS_PER_SIGMA`] blocks per σ. A centroid that walks beyond half the scale from the seed is another
//!    source's: the record's verdict stands.
//! 3. **Its own knot test.** The record's knot metrics and verdict at its own scale, the bounds drawn at that scale
//!    (`knot_bounds(F, F)`), the noise from the plane's map at that kernel, and the plain response at its own scale at
//!    or above the detection threshold. A star or an extended source there is kept at its own centre (peak and flux:
//!    the least-squares Gaussian at its own scale, as pass 2 gives them at the field width); structure stays dropped.
//! 4. **One star, one seed.** A structure seed inside half the own scale of a seed kept in step 3 is that star's
//!    fragment (not examined; it stays dropped). The seeds the record kept within half the own scale of the rescued
//!    centre are read as in step 1: when one of them is a compact source (no scale, or under half the rescued one's)
//!    the rescue landed on a source the record already holds (a star's wing knot walks onto the star) and is
//!    withdrawn; otherwise they are the wide star's fragments and are dropped.
//!
//! Steps 1, 2 and step 4's compact test read the record's seeds only and run on every structure seed in parallel; the
//! fragments and step 3 follow the seeds' order. The seeds' order, their filter SNRs and every other seed are untouched:
//! only verdicts flip, and a rescued seed takes its own centre, peak and flux. A rescued extended source is flagged
//! extended by the verdict (the flag is [`super::KnotVerdict::Extended`], read where the report is built); no seed's
//! vote is withdrawn here.
//!
//! # References
//!
//! - Lindeberg, T. (1998). Feature detection with automatic scale selection. *International Journal of Computer
//!   Vision*, 30(2), 79-116. doi:10.1023/A:1008045108935
//! - Bertin, E., & Arnouts, S. (1996). SExtractor: Software for source extraction. *Astronomy and Astrophysics
//!   Supplement Series*, 117, 393-404. doi:10.1051/aas:1996164

use std::collections::HashMap;
use std::f64::consts::{PI, SQRT_2};

use rayon::prelude::*;
use tracing::debug;

use super::{
    knot_bounds, knot_metrics, knot_verdict, KnotVerdict, GAUSSIAN_FWHM_PER_SIGMA, KERNEL_REACH_SIGMAS,
};
use crate::star_measure::fit::Seed;

/// The widest star the fit's window holds: its half-size cap (64 px) over the acceptance's `hw >= 2 FWHM`.
const FIT_MAX_FWHM_PX: f64 = 32.0;
/// The ladder's top: twice the widest star the fit holds. A Moffat star's Gaussian-kernel response peaks above its
/// FWHM (β 2: about 1.5 ×), so a 32 px star of β 2 peaks near 48 px and its fall is seen at the next step.
const F_TOP_PX: f64 = 2.0 * FIT_MAX_FWHM_PX;
/// The block sums of the response: at least this many blocks per kernel σ.
const BLOCKS_PER_SIGMA: f64 = 2.0;
/// The pyramid's deepest level: 8 × 8 blocks serve σ from 16 px, and `F_TOP_PX`'s σ is 27 px.
const MAX_LEVEL: usize = 3;
/// The centroid's block sums: at least this many blocks per σ.
const CENTROID_BLOCKS_PER_SIGMA: f64 = 4.0;
/// The centroid's iterations and its stop, px.
const CENTROID_MAX_ITER: usize = 16;
const CENTROID_STOP_PX: f64 = 0.01;
/// The cell of the grid of kept seeds (step 4), px.
const KEPT_CELL_PX: f64 = 64.0;

/// What the rescue did, for the detection's debug line and the tests.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub(super) struct Counts {
    /// Seeds the knot tests called structure.
    pub structure: usize,
    /// Rescued at their own scale and kept.
    pub rescued: usize,
    /// Rescues withdrawn: they landed on a compact source the record kept.
    pub withdrawn: usize,
    /// Structure seeds left out as fragments of a rescued seed.
    pub fragments: usize,
    /// Seeds the record kept, dropped as fragments of a rescued seed.
    pub kept_dropped: usize,
}

/// The plane the knot tests read and what the rescue needs beside it.
pub(super) struct Ctx<'a> {
    /// The background-subtracted detection plane (an absent pixel is 0).
    pub d: &'a [f32],
    pub present: Option<&'a [bool]>,
    pub w: usize,
    pub h: usize,
    /// The field width, px.
    pub field: f64,
    pub threshold: f64,
    /// The detection noise at a seed for a kernel of the given FWHM on the full-resolution plane (the knot tests' own).
    pub sigma_at: &'a (dyn Fn(&Seed, f64) -> f64 + Sync),
}

/// One level of block sums: blocks of `b × b` pixels, their sums of `d` and (with a mask) their present-pixel counts.
struct Level {
    b: usize,
    w: usize,
    h: usize,
    sum: Vec<f32>,
    cnt: Option<Vec<f32>>,
}

/// Levels 1..=[`MAX_LEVEL`] of 2^L block sums, each made from the one below (level 0 is the plane itself).
struct Pyramid {
    levels: Vec<Level>,
}

impl Pyramid {
    /// An absent pixel is 0 in `d` (the detection plane's own rule), so a block's sum needs no mask; its count does.
    fn new(c: &Ctx) -> Pyramid {
        let mut levels: Vec<Level> = Vec::with_capacity(MAX_LEVEL);
        for l in 1..=MAX_LEVEL {
            let (pw, ph, src, src_cnt): (usize, usize, &[f32], Option<&[f32]>) = if l == 1 {
                (c.w, c.h, c.d, None)
            } else {
                let lo = &levels[l - 2];
                (lo.w, lo.h, &lo.sum, lo.cnt.as_deref())
            };
            let (nw, nh) = (pw.div_ceil(2), ph.div_ceil(2));
            let mut sum = vec![0.0f32; nw * nh];
            sum.par_chunks_mut(nw).enumerate().for_each(|(y, out)| pair_sums(out, src, pw, ph, y));
            let cnt = match (l, c.present, src_cnt) {
                (1, Some(p), _) => {
                    let mut n = vec![0.0f32; nw * nh];
                    n.par_chunks_mut(nw).enumerate().for_each(|(y, out)| {
                        for yy in 2 * y..(2 * y + 2).min(ph) {
                            let row = &p[yy * pw..(yy + 1) * pw];
                            let (pairs, rest) = row.split_at(pw & !1);
                            for (x, o) in out.iter_mut().enumerate().take(pw / 2) {
                                *o += (pairs[2 * x] as u8 + pairs[2 * x + 1] as u8) as f32;
                            }
                            if let (Some(&k), Some(o)) = (rest.first(), out.last_mut()) {
                                *o += k as u8 as f32;
                            }
                        }
                    });
                    Some(n)
                }
                (_, _, Some(sc)) => {
                    let mut n = vec![0.0f32; nw * nh];
                    n.par_chunks_mut(nw).enumerate().for_each(|(y, out)| pair_sums(out, sc, pw, ph, y));
                    Some(n)
                }
                _ => None,
            };
            levels.push(Level { b: 1 << l, w: nw, h: nh, sum, cnt });
        }
        Pyramid { levels }
    }

    /// The deepest level with at least `per_sigma` blocks per σ, if any.
    fn level(&self, sigma: f64, per_sigma: f64) -> Option<&Level> {
        self.levels.iter().rev().find(|l| sigma / l.b as f64 >= per_sigma)
    }
}

/// Output row `y` of a 2 × 2 block sum of `src` (`pw` × `ph`): input rows 2y and 2y + 1, columns in pairs (an odd last
/// row or column sums alone).
fn pair_sums(out: &mut [f32], src: &[f32], pw: usize, ph: usize, y: usize) {
    for yy in 2 * y..(2 * y + 2).min(ph) {
        let row = &src[yy * pw..(yy + 1) * pw];
        let half = pw / 2;
        for x in 0..half {
            out[x] += row[2 * x] + row[2 * x + 1];
        }
        if pw % 2 == 1 {
            out[half] += row[pw - 1];
        }
    }
}

/// `(Σk·d, Σk²)` of the Gaussian kernel of FWHM `f` (reach 3σ) centred at `(x, y)` over the present pixels: on the plane
/// for a σ under `2 × BLOCKS_PER_SIGMA` px (or with no pyramid), else on the deepest block level with at least
/// [`BLOCKS_PER_SIGMA`] blocks per σ (each block's kernel value at its centre: `Σk·sum`, `Σk²·count`).
fn sums(c: &Ctx, py: Option<&Pyramid>, x: f64, y: f64, f: f64) -> (f64, f64) {
    let s = f / GAUSSIAN_FWHM_PER_SIGMA;
    let level = py.and_then(|p| p.level(s, BLOCKS_PER_SIGMA));
    let (b, gw, gh) = level.map_or((1usize, c.w, c.h), |l| (l.b, l.w, l.h));
    let bf = b as f64;
    // block (i, j) covers pixels [i b, i b + b); its centre is i b + (b - 1) / 2
    let (ux, uy) = ((x - (bf - 1.0) / 2.0) / bf, (y - (bf - 1.0) / 2.0) / bf);
    let sb = s / bf;
    let r = (KERNEL_REACH_SIGMAS * sb).ceil() as i64;
    let (px, py0) = (ux.round() as i64, uy.round() as i64);
    let axis = |c0: i64, at: f64| -> Vec<f64> {
        (-r..=r)
            .map(|k| {
                let e = (c0 + k) as f64 - at;
                (-e * e / (2.0 * sb * sb)).exp()
            })
            .collect()
    };
    let (gx, gy) = (axis(px, ux), axis(py0, uy));
    let (x0, x1) = ((px - r).max(0), (px + r).min(gw as i64 - 1));
    let (y0, y1) = ((py0 - r).max(0), (py0 + r).min(gh as i64 - 1));
    let (mut num, mut den) = (0.0f64, 0.0f64);
    for yy in y0..=y1 {
        let ky = gy[(yy - py0 + r) as usize];
        let row = yy as usize * gw;
        for xx in x0..=x1 {
            let i = row + xx as usize;
            let k = ky * gx[(xx - px + r) as usize];
            match level {
                None => {
                    if c.present.is_some_and(|p| !p[i]) {
                        continue;
                    }
                    num += k * c.d[i] as f64;
                    den += k * k;
                }
                Some(l) => {
                    let n = l.cnt.as_ref().map_or((b * b) as f64, |n| n[i] as f64);
                    num += k * l.sum[i] as f64;
                    den += k * k * n;
                }
            }
        }
    }
    (num, den)
}

/// The plain matched-filter response at `(x, y)` for a kernel of FWHM `f` (NaN with no present pixel under it).
fn response(c: &Ctx, py: Option<&Pyramid>, x: f64, y: f64, f: f64) -> f64 {
    let (num, den) = sums(c, py, x, y, f);
    if den > 0.0 {
        num / den.sqrt()
    } else {
        f64::NAN
    }
}

/// The seed's own scale (step 1): the first maximum of the response along `field · √2^k` (k = 0 ..= K, K the last step
/// at or under [`F_TOP_PX`]), refined by a parabola in k; `None` when the response falls at the first step, or is not
/// falling at the top step (read first).
fn own_scale(c: &Ctx, py: Option<&Pyramid>, x: f64, y: f64) -> Option<f64> {
    let f0 = c.field;
    let rung = |k: i32| f0 * SQRT_2.powi(k);
    let top = ((F_TOP_PX / f0).log2() * 2.0 + 1e-9).floor() as i32;
    if top < 2 {
        return None;
    }
    let (r_top, r_below) = (response(c, py, x, y, rung(top)), response(c, py, x, y, rung(top - 1)));
    if !(r_top < r_below) {
        return None;
    }
    let mut r = [f64::NAN, f64::NAN, response(c, py, x, y, f0)];
    for k in 1..=top {
        let v = if k == top - 1 {
            r_below
        } else if k == top {
            r_top
        } else {
            response(c, py, x, y, rung(k))
        };
        if !v.is_finite() || !r[2].is_finite() {
            return None;
        }
        if v <= r[2] {
            if k == 1 {
                return None;
            }
            // the maximum is at k - 1: a parabola through k - 2, k - 1, k (unit steps)
            let (a, b, cc) = (r[1], r[2], v);
            let den = a - 2.0 * b + cc;
            let delta = if den < 0.0 { (0.5 * (a - cc) / den).clamp(-1.0, 1.0) } else { 0.0 };
            return Some(f0 * SQRT_2.powf((k - 1) as f64 + delta));
        }
        r = [r[1], r[2], v];
    }
    None
}

/// The Gaussian-windowed centroid at σ = `f / 2.355` from `(x, y)` (step 2), on the deepest block level with at least
/// [`CENTROID_BLOCKS_PER_SIGMA`] blocks per σ (the plane under it; each block's weight at its centre); `None` when the
/// window holds no light or the centroid leaves half the scale from the start.
fn centroid(c: &Ctx, py: Option<&Pyramid>, x: f64, y: f64, f: f64) -> Option<(f64, f64)> {
    let s = f / GAUSSIAN_FWHM_PER_SIGMA;
    let level = py.and_then(|p| p.level(s, CENTROID_BLOCKS_PER_SIGMA));
    let (b, gw, gh, data): (f64, usize, usize, &[f32]) =
        level.map_or((1.0, c.w, c.h, c.d), |l| (l.b as f64, l.w, l.h, &l.sum));
    let sb = s / b;
    let r = (KERNEL_REACH_SIGMAS * sb).ceil() as i64;
    let to_grid = |v: f64| (v - (b - 1.0) / 2.0) / b;
    let (gx0, gy0) = (to_grid(x), to_grid(y));
    let (mut cx, mut cy) = (gx0, gy0);
    for _ in 0..CENTROID_MAX_ITER {
        let (px, py0) = (cx.round() as i64, cy.round() as i64);
        let (x0, x1) = ((px - r).max(0), (px + r).min(gw as i64 - 1));
        let (y0, y1) = ((py0 - r).max(0), (py0 + r).min(gh as i64 - 1));
        let (mut sw, mut sx, mut sy) = (0.0f64, 0.0f64, 0.0f64);
        for yy in y0..=y1 {
            let ey = yy as f64 - cy;
            let row = yy as usize * gw;
            for xx in x0..=x1 {
                let ex = xx as f64 - cx;
                let wv = (-(ex * ex + ey * ey) / (2.0 * sb * sb)).exp() * data[row + xx as usize] as f64;
                sw += wv;
                sx += wv * ex;
                sy += wv * ey;
            }
        }
        if !(sw > 0.0) {
            return None;
        }
        let (dx, dy) = (sx / sw, sy / sw);
        cx += dx;
        cy += dy;
        if (cx - gx0).hypot(cy - gy0) * b > 0.5 * f {
            return None;
        }
        if dx.hypot(dy) * b < CENTROID_STOP_PX {
            break;
        }
    }
    Some((cx * b + (b - 1.0) / 2.0, cy * b + (b - 1.0) / 2.0))
}

/// The record's kept seeds by [`KEPT_CELL_PX`] cell (step 4).
struct KeptGrid {
    cells: HashMap<(i64, i64), Vec<usize>>,
}

impl KeptGrid {
    fn new(seeds: &[(Seed, f64)], verdicts: &[KnotVerdict]) -> KeptGrid {
        let mut cells: HashMap<(i64, i64), Vec<usize>> = HashMap::new();
        for (i, (s, _)) in seeds.iter().enumerate() {
            if verdicts[i] != KnotVerdict::Structure {
                let cell = ((s.x / KEPT_CELL_PX).floor() as i64, (s.y / KEPT_CELL_PX).floor() as i64);
                cells.entry(cell).or_default().push(i);
            }
        }
        KeptGrid { cells }
    }

    /// The record's kept seeds within `reach` of `(x, y)`.
    fn near(&self, seeds: &[(Seed, f64)], x: f64, y: f64, reach: f64) -> Vec<usize> {
        let mut out = Vec::new();
        let cell = |v: f64| (v / KEPT_CELL_PX).floor() as i64;
        for gy in cell(y - reach)..=cell(y + reach) {
            for gx in cell(x - reach)..=cell(x + reach) {
                if let Some(list) = self.cells.get(&(gx, gy)) {
                    out.extend(list.iter().copied().filter(|&j| (seeds[j].0.x - x).hypot(seeds[j].0.y - y) <= reach));
                }
            }
        }
        out
    }
}

/// A structure seed after steps 1, 2 and the compact test of step 4.
enum Found {
    /// No own scale (step 1).
    NoScale,
    /// No own centre (step 2).
    NoCentre,
    /// The centre landed on a compact source the record kept: withdrawn.
    Compact,
    /// A candidate at its own centre and scale, with the record's kept seeds (its fragments) within half its scale.
    At { x: f64, y: f64, f: f64, fragments: Vec<usize> },
}

/// Steps 1, 2 and step 4's compact test for one structure seed. They read the record's seeds and verdicts only (no
/// other rescue), so every structure seed runs in parallel.
fn find(c: &Ctx, py: Option<&Pyramid>, grid: &KeptGrid, seeds: &[(Seed, f64)], s: &Seed) -> Found {
    let Some(f) = own_scale(c, py, s.x, s.y) else {
        return Found::NoScale;
    };
    let Some((x, y)) = centroid(c, py, s.x, s.y, f) else {
        return Found::NoCentre;
    };
    let near = grid.near(seeds, x, y, 0.5 * f);
    let compact = near.iter().any(|&j| {
        let q = &seeds[j].0;
        !own_scale(c, py, q.x, q.y).is_some_and(|g| g >= 0.5 * f)
    });
    if compact {
        Found::Compact
    } else {
        Found::At { x, y, f, fragments: near }
    }
}

/// Step 3 at a candidate's own centre and scale: the seed and verdict when it is a star or an extended source there.
fn knot_at(c: &Ctx, x: f64, y: f64, f: f64) -> Option<(Seed, KnotVerdict)> {
    let probe = Seed { x, y, peak: 0.0, flux: 0.0 };
    let sigma = (c.sigma_at)(&probe, f);
    if !(sigma.is_finite() && sigma > 0.0) {
        return None;
    }
    let m = knot_metrics(c.d, c.present, c.w, c.h, x, y, f, sigma);
    let v = knot_verdict(&m, knot_bounds(f, f), c.threshold, false);
    if v == KnotVerdict::Structure || !(m.snr >= c.threshold) {
        return None;
    }
    let (num, den) = sums(c, None, x, y, f);
    if !(den > 0.0 && num > 0.0) {
        return None;
    }
    let sg = f / GAUSSIAN_FWHM_PER_SIGMA;
    let amp = num / den;
    Some((Seed { x, y, peak: amp, flux: 2.0 * PI * sg * sg * amp }, v))
}

/// The rescue on pass 2's seeds and their knot verdicts (steps 1-4). The seeds' order and filter SNRs are kept; only
/// verdicts flip, and a rescued seed's position, peak and flux change.
pub(super) fn rescue(c: &Ctx, seeds: &mut [(Seed, f64)], verdicts: &mut [KnotVerdict]) -> Counts {
    let mut counts = Counts::default();
    let structure: Vec<usize> = (0..seeds.len()).filter(|&i| verdicts[i] == KnotVerdict::Structure).collect();
    counts.structure = structure.len();
    if structure.is_empty() {
        return counts;
    }
    let pyramid = Pyramid::new(c);
    let py = Some(&pyramid);
    let grid = KeptGrid::new(seeds, verdicts);
    let found: Vec<Found> = {
        let record: &[(Seed, f64)] = seeds;
        structure.par_iter().map(|&i| find(c, py, &grid, record, &record[i].0)).collect()
    };
    // In the seeds' order: a seed inside an earlier rescued seed's half scale is a fragment; step 3 runs on the rest.
    let mut rescued: Vec<(f64, f64, f64)> = Vec::new(); // (x, y, own scale)
    for (&i, found) in structure.iter().zip(found) {
        let s = seeds[i].0;
        if rescued.iter().any(|&(x, y, f)| (s.x - x).hypot(s.y - y) <= 0.5 * f) {
            counts.fragments += 1;
            continue;
        }
        let (x, y, f, fragments) = match found {
            Found::NoScale | Found::NoCentre => continue,
            Found::Compact => {
                counts.withdrawn += 1;
                continue;
            }
            Found::At { x, y, f, fragments } => (x, y, f, fragments),
        };
        if rescued.iter().any(|&(rx, ry, g)| (x - rx).hypot(y - ry) <= 0.5 * g.max(f)) {
            counts.fragments += 1;
            continue;
        }
        let Some((seed, verdict)) = knot_at(c, x, y, f) else {
            continue;
        };
        for &j in &fragments {
            if verdicts[j] != KnotVerdict::Structure {
                verdicts[j] = KnotVerdict::Structure;
                counts.kept_dropped += 1;
            }
        }
        seeds[i].0 = seed;
        verdicts[i] = verdict;
        rescued.push((x, y, f));
        counts.rescued += 1;
    }
    debug!(
        structure = counts.structure,
        rescued = counts.rescued,
        withdrawn = counts.withdrawn,
        fragments = counts.fragments,
        kept_dropped = counts.kept_dropped,
        "own-scale rescue of structure seeds"
    );
    counts
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A noiseless Moffat (β 3) star of FWHM `fwhm` at `(x0, y0)` on an `n × n` plane.
    fn star(n: usize, x0: f64, y0: f64, fwhm: f64, amp: f64) -> Vec<f32> {
        let beta = 3.0f64;
        let a = fwhm / (2.0 * (2f64.powf(1.0 / beta) - 1.0).sqrt());
        (0..n * n)
            .map(|i| {
                let (x, y) = ((i % n) as f64 - x0, (i / n) as f64 - y0);
                (amp * (1.0 + (x * x + y * y) / (a * a)).powf(-beta)) as f32
            })
            .collect()
    }

    fn seed(x: f64, y: f64) -> (Seed, f64) {
        (Seed { x, y, peak: 1.0, flux: 1.0 }, 10.0)
    }

    const SIGMA: &(dyn Fn(&Seed, f64) -> f64 + Sync) = &|_, _| 0.001;

    fn ctx(d: &[f32], n: usize) -> Ctx<'_> {
        Ctx { d, present: None, w: n, h: n, field: 1.5, threshold: 6.0, sigma_at: SIGMA }
    }

    #[test]
    fn a_wide_star_split_by_pass_2_is_rescued_as_one_seed() {
        let n = 301;
        let d = star(n, 150.3, 149.6, 20.0, 1.0);
        let c = ctx(&d, n);
        // four fragments of one star at the field width: all structure
        let mut seeds = vec![seed(152.0, 151.0), seed(147.0, 149.0), seed(150.0, 155.0), seed(154.0, 147.0)];
        let mut verdicts = vec![KnotVerdict::Structure; 4];
        let counts = rescue(&c, &mut seeds, &mut verdicts);
        let kept: Vec<usize> = (0..4).filter(|&i| verdicts[i] != KnotVerdict::Structure).collect();
        assert_eq!(kept.len(), 1, "{verdicts:?}");
        let s = seeds[kept[0]].0;
        assert!((s.x - 150.3).abs() < 1.0 && (s.y - 149.6).abs() < 1.0, "centre {} {}", s.x, s.y);
        assert!(s.flux > 0.0 && s.peak > 0.0);
        assert_eq!((counts.rescued, counts.withdrawn), (1, 0));
        // the own scale and centre themselves
        let pyramid = Pyramid::new(&c);
        let f = own_scale(&c, Some(&pyramid), 154.0, 147.0).expect("a 20 px star has a scale on the ladder");
        assert!(f > 15.0 && f < 40.0, "own scale {f}");
        // a star at the field width falls at the first step: no own scale wider than the field
        let p = star(n, 150.0, 150.0, 1.5, 1.0);
        let cp = ctx(&p, n);
        let py = Pyramid::new(&cp);
        assert_eq!(own_scale(&cp, Some(&py), 150.0, 150.0), None);
    }

    #[test]
    fn a_wing_knot_that_walks_onto_a_kept_star_is_withdrawn() {
        let n = 301;
        let wide = star(n, 150.0, 150.0, 20.0, 1.0);
        // a bright compact star 6 px from the wide one's centre, kept by the record: a wing knot walks onto it
        let narrow = star(n, 156.0, 150.0, 2.0, 100.0);
        let d: Vec<f32> = wide.iter().zip(&narrow).map(|(a, b)| a + b).collect();
        let c = ctx(&d, n);
        let mut seeds = vec![seed(156.0, 150.0), seed(150.0, 146.0)];
        let mut verdicts = vec![KnotVerdict::Star, KnotVerdict::Structure];
        let counts = rescue(&c, &mut seeds, &mut verdicts);
        assert_eq!((verdicts[0], verdicts[1]), (KnotVerdict::Star, KnotVerdict::Structure));
        assert_eq!((counts.rescued, counts.withdrawn), (0, 1));
        assert_eq!((seeds[0].0.x, seeds[1].0.x), (156.0, 150.0), "no seed moved");
    }

    #[test]
    fn a_response_still_rising_at_the_ladder_top_keeps_the_record_verdict() {
        // a compact 4 px star on a source far wider than any star the fit holds: the response has a maximum low on the
        // ladder (near the star's own width) and rises again toward the top, where the wide source takes over. Without
        // the top-first check the loop would stop at the low maximum and call the seed a 4 px star; with it the
        // record's verdict stands.
        let n = 401;
        let wide = star(n, 200.0, 200.0, 140.0, 1.0);
        let compact = star(n, 200.0, 200.0, 4.0, 25.0);
        let d: Vec<f32> = wide.iter().zip(&compact).map(|(a, b)| a + b).collect();
        let c = ctx(&d, n);
        let pyramid = Pyramid::new(&c);
        // the scenario checks itself: a maximum at rung 4 (6 px), a fall to rung 8, then a rise to the top
        let at = |k: i32| response(&c, Some(&pyramid), 200.0, 200.0, 1.5 * SQRT_2.powi(k));
        let top = ((F_TOP_PX / 1.5).log2() * 2.0 + 1e-9).floor() as i32;
        assert!(at(4) > at(3) && at(4) > at(5), "no maximum at rung 4: {} {} {}", at(3), at(4), at(5));
        assert!(at(top) > at(top - 1), "the response is not rising at the top: {} {}", at(top - 1), at(top));
        assert_eq!(own_scale(&c, Some(&pyramid), 200.0, 200.0), None);
        let mut seeds = vec![seed(200.0, 200.0)];
        let mut verdicts = vec![KnotVerdict::Structure];
        let counts = rescue(&c, &mut seeds, &mut verdicts);
        assert_eq!(verdicts[0], KnotVerdict::Structure);
        assert_eq!((seeds[0].0.x, seeds[0].0.y), (200.0, 200.0));
        assert_eq!((counts.rescued, counts.withdrawn), (0, 0));
    }

    #[test]
    fn the_rescue_leaves_every_other_seed_and_their_order() {
        let n = 301;
        let d = star(n, 150.0, 150.0, 20.0, 1.0);
        let c = ctx(&d, n);
        let mut seeds = vec![
            seed(30.0, 30.0),    // empty sky, structure: no scale
            seed(152.0, 151.0),  // a fragment of the wide star
            seed(260.0, 40.0),   // a kept star elsewhere
            seed(147.0, 149.0),  // another fragment
            seed(40.0, 250.0),   // an extended source the record kept
            seed(150.0, 155.0),  // a kept fragment of the wide star's scale
        ];
        for (k, s) in seeds.iter_mut().enumerate() {
            s.1 = 10.0 + k as f64; // distinct filter SNRs
        }
        let mut verdicts = vec![
            KnotVerdict::Structure,
            KnotVerdict::Structure,
            KnotVerdict::Star,
            KnotVerdict::Structure,
            KnotVerdict::Extended,
            KnotVerdict::Extended,
        ];
        let before = seeds.clone();
        let verdicts_before = verdicts.clone();
        let counts = rescue(&c, &mut seeds, &mut verdicts);
        // three structure seeds: one rescued, one dropped as its fragment, none withdrawn, and the kept fragment dropped
        // (the record's test pinned (rescued, fragments, kept_dropped, withdrawn) = (1, 1, 1, 0) as well)
        assert_eq!(
            counts,
            Counts { structure: 3, rescued: 1, withdrawn: 0, fragments: 1, kept_dropped: 1 },
            "{counts:?}"
        );
        assert_eq!(seeds.len(), before.len());
        for (k, (a, b)) in seeds.iter().zip(&before).enumerate() {
            assert_eq!(a.1, b.1, "filter SNR of seed {k}");
            if k != 1 {
                assert_eq!((a.0.x, a.0.y, a.0.peak, a.0.flux), (b.0.x, b.0.y, b.0.peak, b.0.flux), "seed {k}");
            }
        }
        // the rescue took the first fragment; the other two are dropped; the rest are as they were
        assert_ne!(verdicts[1], KnotVerdict::Structure);
        assert_eq!(verdicts[3], KnotVerdict::Structure);
        assert_eq!(verdicts[5], KnotVerdict::Structure, "a kept seed of the same scale is a fragment");
        for k in [0, 2, 4] {
            assert_eq!(verdicts[k], verdicts_before[k], "verdict of seed {k}");
        }
    }
}
