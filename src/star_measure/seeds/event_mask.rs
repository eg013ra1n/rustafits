//! The event mask of the detector (starloom #5, E5b / E5c): a pixel sharper than any star can be is an event, and is
//! in-painted before pass 2, the width reads, the centroids, the neighbour test and the knot tests read the plane.
//!
//! A pixel is an **event** (a hot pixel, one pixel of a hot pair, a cosmic-ray hit) when, judged against its own 5×5
//! neighbourhood only:
//!
//! 1. it stands [`Z`] local σ above the median of its 8 neighbours, the local σ being the larger of the plane's noise
//!    map at the pixel and the 8 neighbours' own scatter ([`MAD_SIGMA`] × their MAD), after a pre-test `d > Z σ`; and
//! 2. its 8 neighbours without their largest, above the median of the 5×5 rim, hold less than [`THETA`] of the pixel
//!    above that rim. [`THETA`] is half of [`BOUND_FWHM_1`], the least that share can be for a pixel-integrated
//!    Gaussian star of FWHM 1.0 px at any sub-pixel phase (the narrowest star the module reads). Leaving the largest
//!    neighbour out is what lets both pixels of a pair be flagged.
//!
//! Every event is in-painted with the median of its 8 neighbours, read on the plane as it was (one pass: no event is
//! in-painted from another's in-painted value). Two planes are patched: the background-subtracted plane `d` the second
//! pass, the neighbour test, the centroids and the knot tests read (in place), and the plane itself, which only the
//! half-maximum width reads take, through the [`EventOverlay`] (a bit per pixel and the sparse event list, no copy of
//! the plane). Pass 1 searches the 3×3 median of `d` as it was; the saturation test and the fit read the original plane:
//! the mask changes detection only.
//!
//! The tests run cheapest first (E5c): a branch-free scan of 16 pixels for the pre-test, a 3×3 count (an event stands
//! over at least 4 of its 8 neighbours by Z σ, the median of 8 being the mean of the 4th and 5th), the 8-neighbour
//! median and scatter, and the 5×5 rim and the sharpness test last. The tests are a conjunction, so the order changes
//! no result.
//!
//! The mask runs on a plane stated White (a debayered plane's events are blobs, and its correlated noise has no
//! derived median) and measured as a mono plane; the caller says so ([`super::detect_with`]). The constants were set
//! by R5 before any result (`docs/superpowers/research/2026-12-09-star-detection-references.md`, row 1 and section 2).
//!
//! # References
//!
//! - van Dokkum, P. G. (2001). Cosmic-Ray Rejection by Laplacian Edge Detection. *Publications of the Astronomical
//!   Society of the Pacific*, 113, 1420. doi:10.1086/323894
//! - Bosch, J., Armstrong, R., Bickerton, S., Furusawa, H., et al. (2018). The Hyper Suprime-Cam software pipeline.
//!   *Publications of the Astronomical Society of Japan*, 70, S5. doi:10.1093/pasj/psx080

use rayon::prelude::*;
use tracing::debug;

/// The height test: the pixel over the median of its 8 neighbours, in local σ (R5).
pub(crate) const Z: f32 = 5.0;
/// For a pixel-integrated Gaussian of FWHM 1.0 px, the least (sum of the 8 neighbours − their largest) ÷ the peak
/// pixel over 41 × 41 sub-pixel phases in [−½, ½]² (R5's `evmask.py`, `theta7(1.0)`).
pub(crate) const BOUND_FWHM_1: f32 = 0.510_729;
/// The sharpness test's bound: half of [`BOUND_FWHM_1`] (R5).
pub(crate) const THETA: f32 = 0.5 * BOUND_FWHM_1;
/// The MAD-to-σ factor of a normal distribution.
pub(crate) const MAD_SIGMA: f32 = 1.4826;

/// A float's key in `f32::total_cmp`'s order: the keys compare as the floats do under `total_cmp`.
#[inline(always)]
fn key(f: f32) -> u32 {
    let b = f.to_bits();
    b ^ ((((b as i32) >> 31) as u32) | 0x8000_0000)
}

/// The float of a [`key`].
#[inline(always)]
fn unkey(k: u32) -> f32 {
    f32::from_bits(if k & 0x8000_0000 != 0 {
        k ^ 0x8000_0000
    } else {
        !k
    })
}

/// Median of 8 values (the mean of the 4th and 5th in `total_cmp` order): a 19-comparator sorting network on the
/// order keys (branch-free), the same two values a sort by `total_cmp` leaves in the 4th and 5th places.
#[inline]
pub(super) fn median8(v: &mut [f32; 8]) -> f32 {
    let mut k = v.map(key);
    macro_rules! cx {
        ($a:literal, $b:literal) => {
            let (lo, hi) = (k[$a].min(k[$b]), k[$a].max(k[$b]));
            k[$a] = lo;
            k[$b] = hi;
        };
    }
    cx!(0, 2);
    cx!(1, 3);
    cx!(4, 6);
    cx!(5, 7);
    cx!(0, 4);
    cx!(1, 5);
    cx!(2, 6);
    cx!(3, 7);
    cx!(0, 1);
    cx!(2, 3);
    cx!(4, 5);
    cx!(6, 7);
    cx!(2, 4);
    cx!(3, 5);
    cx!(1, 4);
    cx!(3, 6);
    cx!(1, 2);
    cx!(3, 4);
    cx!(5, 6);
    0.5 * (unkey(k[3]) + unkey(k[4]))
}

/// Median of 16 values (the mean of the 8th and 9th in `total_cmp` order), without sorting all of them.
#[inline]
pub(super) fn median16(v: &mut [f32; 16]) -> f32 {
    let (lower, mid, _) = v.select_nth_unstable_by(8, f32::total_cmp);
    let m8 = *mid;
    let m7 = lower
        .iter()
        .copied()
        .reduce(|a, b| if a.total_cmp(&b).is_lt() { b } else { a })
        .unwrap();
    0.5 * (m7 + m8)
}

/// The pre-test `d > Z σ`, σ the noise map's value where it is finite and positive, else the plane's.
#[inline(always)]
fn pre_ok(d: f32, s: f32, sigma_plane: f32) -> bool {
    let sig = if s.is_finite() && s > 0.0 {
        s
    } else {
        sigma_plane
    };
    d > Z * sig
}

/// The pixels of one row's interior (x in 2..w-2) that pass the pre-test `d > Z σ`, as offsets into the interior
/// (x = 2 + offset), appended to `out`: a branch-free scan of 16 pixels at a time, the per-pixel test only inside a
/// chunk that holds one.
fn scan_row(d_int: &[f32], nm_int: Option<&[f32]>, sigma_plane: f32, out: &mut Vec<u32>) {
    match nm_int {
        Some(sr) => {
            let (dc, sc) = (d_int.chunks_exact(16), sr.chunks_exact(16));
            let n = d_int.len() - dc.remainder().len();
            for (c, (dk, sk)) in dc.zip(sc).enumerate() {
                let mut any = false;
                for k in 0..16 {
                    any |= pre_ok(dk[k], sk[k], sigma_plane);
                }
                if any {
                    out.extend(
                        (0..16)
                            .filter(|&k| pre_ok(dk[k], sk[k], sigma_plane))
                            .map(|k| (c * 16 + k) as u32),
                    );
                }
            }
            out.extend(
                (n..d_int.len())
                    .filter(|&k| pre_ok(d_int[k], sr[k], sigma_plane))
                    .map(|k| k as u32),
            );
        }
        None => out.extend(
            (0..d_int.len())
                .filter(|&k| d_int[k] > Z * sigma_plane)
                .map(|k| k as u32),
        ),
    }
}

/// The pre-test candidates of every interior row (index `y - 2`).
fn scan_candidates(
    d: &[f32],
    noise_map: Option<&[f32]>,
    sigma_plane: f32,
    w: usize,
    h: usize,
) -> Vec<Vec<u32>> {
    (2..h - 2)
        .into_par_iter()
        .map(|y| {
            let (lo, hi) = (y * w + 2, y * w + w - 2);
            let mut out = Vec::new();
            scan_row(
                &d[lo..hi],
                noise_map.map(|m| &m[lo..hi]),
                sigma_plane,
                &mut out,
            );
            out
        })
        .collect()
}

/// The pre-test candidates of every interior row (index `y - 2`), as [`scan_candidates`] returns them.
pub(super) type Candidates = Vec<Vec<u32>>;

/// The detection plane `d`, the plane less its background `bg` (a pixel that is not finite, or outside `mask`, is 0),
/// built row by row; with `scan` (the noise map and the plane's σ) each interior row's pre-test candidates are scanned
/// while the row is warm, the record's `e5b::build_d`. The candidates are those [`scan_candidates`] reads from the
/// finished plane: the same rows, the same test, in row order.
pub(super) fn build_d(
    plane: &[f32],
    bg: &[f32],
    mask: Option<&[bool]>,
    w: usize,
    h: usize,
    scan: Option<(Option<&[f32]>, f32)>,
) -> (Vec<f32>, Option<Candidates>) {
    let mut d = vec![0f32; w * h];
    if w == 0 {
        return (d, scan.map(|_| Vec::new()));
    }
    let rows: Vec<Vec<u32>> = d
        .par_chunks_mut(w)
        .enumerate()
        .map(|(y, row)| {
            let base = y * w;
            for (x, v) in row.iter_mut().enumerate() {
                let i = base + x;
                if plane[i].is_finite() && mask.map_or(true, |m| m[i]) {
                    *v = plane[i] - bg[i];
                }
            }
            let mut out = Vec::new();
            if let Some((noise_map, sigma_plane)) = scan {
                if y >= 2 && y + 2 < h && w >= 5 {
                    scan_row(&row[2..w - 2], noise_map.map(|m| &m[base + 2..base + w - 2]), sigma_plane, &mut out);
                }
            }
            out
        })
        .collect();
    let cands = scan.map(|_| rows.into_iter().skip(2).take(h.saturating_sub(4)).collect());
    (d, cands)
}

/// One event: the pixel's index, its in-painted value on `d` and on the plane.
type Event = (usize, f32, f32);

/// The events of `d` (background-subtracted, absent pixels 0) with their in-painted values on `d` and on `plane`, in
/// pixel order, and the count of pixels over the pre-test. A pixel within 2 px of the edge, or whose 5×5 holds an
/// absent pixel, is never an event. `cands` are the pre-test candidates when the plane's build scanned them
/// ([`build_d`]), else they are scanned here.
#[allow(clippy::too_many_arguments)]
fn find(
    d: &[f32],
    plane: &[f32],
    present: Option<&[bool]>,
    noise_map: Option<&[f32]>,
    sigma_plane: f32,
    w: usize,
    h: usize,
    cands: Option<Candidates>,
) -> (Vec<Event>, usize) {
    if w < 5 || h < 5 {
        return (Vec::new(), 0);
    }
    let cands = cands.unwrap_or_else(|| scan_candidates(d, noise_map, sigma_plane, w, h));
    debug_assert_eq!(cands.len(), h - 4);
    let is_present = |i: usize| present.map_or(true, |p| p[i]);
    let rows: Vec<(Vec<Event>, usize)> = (2..h - 2)
        .into_par_iter()
        .zip(cands.par_iter())
        .map(|(y, cands)| {
            let mut out = Vec::new();
            let mut pre = 0usize;
            for &k in cands {
                let x = 2 + k as usize;
                let i = y * w + x;
                if !is_present(i) {
                    continue;
                }
                pre += 1;
                let sig = noise_map
                    .map(|m| m[i])
                    .filter(|s| s.is_finite() && *s > 0.0)
                    .unwrap_or(sigma_plane);
                let c = d[i];
                // The 3×3 first: its 8 neighbours (raster order) and how many stand under the pixel by Z σ.
                let (up, mid, dn) = (i - w - 1, i - 1, i + w - 1);
                let whole = present.map_or(true, |p| {
                    p[up..up + 3]
                        .iter()
                        .chain(&p[mid..mid + 3])
                        .chain(&p[dn..dn + 3])
                        .all(|&b| b)
                });
                let (ru, rm, rd) = (&d[up..up + 3], &d[mid..mid + 3], &d[dn..dn + 3]);
                let n8 = [ru[0], ru[1], ru[2], rm[0], rm[2], rd[0], rd[1], rd[2]];
                let zs = Z * sig;
                let below: usize = n8.iter().map(|&v| usize::from(c - v > zs)).sum();
                let nan = n8.iter().any(|v| v.is_nan());
                if !whole || (!nan && below < 4) {
                    continue;
                }
                let mut s = n8;
                let m8 = median8(&mut s);
                let mut dev = [0f32; 8];
                for (a, v) in dev.iter_mut().zip(&n8) {
                    *a = (v - m8).abs();
                }
                let s8 = MAD_SIGMA * median8(&mut dev);
                if !(c - m8 > Z * sig.max(s8)) {
                    continue;
                }
                // The 5×5: the rim (16 pixels) and the plane's 3×3, only for the pixels left.
                let mut p8 = [0f32; 8];
                let mut rim = [0f32; 16];
                let (mut k8, mut kr) = (0usize, 0usize);
                let mut whole = true;
                'stamp: for dy in -2i64..=2 {
                    for dx in -2i64..=2 {
                        if dx == 0 && dy == 0 {
                            continue;
                        }
                        let j = (y as i64 + dy) as usize * w + (x as i64 + dx) as usize;
                        if !is_present(j) {
                            whole = false;
                            break 'stamp;
                        }
                        if dx.abs() <= 1 && dy.abs() <= 1 {
                            p8[k8] = plane[j];
                            k8 += 1;
                        } else {
                            rim[kr] = d[j];
                            kr += 1;
                        }
                    }
                }
                if !whole {
                    continue;
                }
                let sum8: f32 = n8.iter().sum();
                let max8 = n8.iter().copied().fold(f32::NEG_INFINITY, f32::max);
                let b = median16(&mut rim);
                if (sum8 - max8) - 7.0 * b < THETA * (c - b) {
                    out.push((i, m8, median8(&mut p8)));
                }
            }
            (out, pre)
        })
        .collect();
    let pretest = rows.iter().map(|r| r.1).sum();
    (rows.into_iter().flat_map(|r| r.0).collect(), pretest)
}

/// The in-painted plane the width reads take, without a copy of the plane: one bit per pixel for "an event is here"
/// and the events' in-painted values, sorted by pixel index. A pixel that is not an event reads the plane itself.
pub(crate) struct EventOverlay {
    bits: Vec<u64>,
    /// `(pixel index, in-painted value on the plane)`, ascending by index (`find` yields rows, then columns, in order).
    ev: Vec<(usize, f32)>,
}

impl EventOverlay {
    /// The overlay of `ev` (`(pixel index, in-painted value)`, ascending by index) on a plane of `len` pixels.
    pub(super) fn from_events(len: usize, ev: Vec<(usize, f32)>) -> EventOverlay {
        let mut bits = vec![0u64; len.div_ceil(64)];
        for &(i, _) in &ev {
            bits[i >> 6] |= 1u64 << (i & 63);
        }
        EventOverlay { bits, ev }
    }

    /// The events, ascending by pixel index: `(pixel index, in-painted value)`.
    pub(super) fn events(&self) -> &[(usize, f32)] {
        &self.ev
    }

    /// The number of events.
    pub(crate) fn len(&self) -> usize {
        self.ev.len()
    }

    /// The event bits of the index range `[lo, hi)`, word by word: `f(word index, the word's bits in the range)`; `f`
    /// returns true to stop.
    #[inline]
    fn words_in(&self, lo: usize, hi: usize, mut f: impl FnMut(usize, u64) -> bool) {
        let (wl, wh) = (lo >> 6, (hi - 1) >> 6);
        for wd in wl..=wh {
            let mut m = self.bits[wd];
            if wd == wl {
                m &= !0u64 << (lo & 63);
            }
            if wd == wh {
                m &= !0u64 >> (63 - ((hi - 1) & 63));
            }
            if m != 0 && f(wd, m) {
                return;
            }
        }
    }

    /// Whether any event lies in the pixel rectangle `[x0, x1) × [y0, y1)` of a `w`-wide plane (non-empty).
    pub(super) fn any_in(&self, w: usize, x0: usize, x1: usize, y0: usize, y1: usize) -> bool {
        let mut any = false;
        for y in y0..y1 {
            self.words_in(y * w + x0, y * w + x1, |_, _| {
                any = true;
                true
            });
            if any {
                break;
            }
        }
        any
    }

    /// The plane's pixels of the rectangle `[x0, x1) × [y0, y1)`, row by row (`(x1 - x0)` wide), with the events'
    /// in-painted values: what a read of that rectangle of the in-painted plane sees.
    pub(super) fn crop(
        &self,
        plane: &[f32],
        w: usize,
        x0: usize,
        x1: usize,
        y0: usize,
        y1: usize,
    ) -> Vec<f32> {
        let mut buf = Vec::with_capacity((x1 - x0) * (y1 - y0));
        for y in y0..y1 {
            let (lo, hi) = (y * w + x0, y * w + x1);
            let start = buf.len();
            buf.extend_from_slice(&plane[lo..hi]);
            self.words_in(lo, hi, |wd, mut m| {
                while m != 0 {
                    let i = wd * 64 + m.trailing_zeros() as usize;
                    if let Ok(k) = self.ev.binary_search_by_key(&i, |e| e.0) {
                        buf[start + (i - lo)] = self.ev[k].1;
                    }
                    m &= m - 1;
                }
                false
            });
        }
        buf
    }

    /// The plane's value at pixel `i` as the width reads take it: the in-painted value of an event, the plane's own
    /// elsewhere.
    #[inline(always)]
    pub(crate) fn value(&self, plane: &[f32], i: usize) -> f32 {
        if self.bits[i >> 6] >> (i & 63) & 1 != 0 {
            match self.ev.binary_search_by_key(&i, |e| e.0) {
                Ok(k) => self.ev[k].1,
                Err(_) => plane[i],
            }
        } else {
            plane[i]
        }
    }
}

/// The event mask on one detection plane: the events of `d` (the plane less its background, absent pixels 0) are
/// in-painted in `d` in place, and the overlay the width reads take the plane's in-painted values from is returned.
/// `plane` is read as it was; `present` marks the present pixels (`None`: all); `noise_map` is the mesh's noise map
/// and `sigma_plane` the plane's own σ where the map is absent or not positive there. `cands` are `d`'s pre-test
/// candidates when its build scanned them with the same map and σ ([`build_d`]), else `None`.
#[allow(clippy::too_many_arguments)]
pub(crate) fn event_overlay(
    d: &mut [f32],
    plane: &[f32],
    present: Option<&[bool]>,
    noise_map: Option<&[f32]>,
    sigma_plane: f32,
    w: usize,
    h: usize,
    cands: Option<Candidates>,
) -> EventOverlay {
    let started = std::time::Instant::now();
    let (events, pretest) = find(d, plane, present, noise_map, sigma_plane, w, h, cands);
    let mut bits = vec![0u64; (w * h).div_ceil(64)];
    let mut ev = Vec::with_capacity(events.len());
    for &(i, vd, vp) in &events {
        d[i] = vd;
        bits[i >> 6] |= 1u64 << (i & 63);
        ev.push((i, vp));
    }
    let overlay = EventOverlay { bits, ev };
    debug!(
        width = w,
        height = h,
        pretest,
        events = overlay.len(),
        duration_ms = started.elapsed().as_millis() as u64,
        "detection event mask built"
    );
    overlay
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A pixel-integrated Gaussian of FWHM `f` at sub-pixel phase (ox, oy) on a 7×7 stamp, by 64× sub-sampling.
    fn stamp(f: f64, ox: f64, oy: f64, n: usize) -> [[f64; 7]; 7] {
        let s = f / 2.354_820_045_030_949_3;
        let mut t = [[0.0; 7]; 7];
        for (j, row) in t.iter_mut().enumerate() {
            for (i, v) in row.iter_mut().enumerate() {
                let mut a = 0.0;
                for q in 0..n {
                    for r in 0..n {
                        let x = i as f64 - 3.0 - 0.5 + (r as f64 + 0.5) / n as f64 - ox;
                        let y = j as f64 - 3.0 - 0.5 + (q as f64 + 0.5) / n as f64 - oy;
                        a += (-(x * x + y * y) / (2.0 * s * s)).exp();
                    }
                }
                *v = a / (n * n) as f64;
            }
        }
        t
    }

    /// A deterministic pseudo-noise plane of σ ≈ `sigma`.
    fn field(w: usize, h: usize, sigma: f32) -> Vec<f32> {
        let mut s = 0x2545_f491_4f6c_dd1du64;
        (0..w * h)
            .map(|_| {
                let mut a = 0.0f32;
                for _ in 0..12 {
                    s ^= s << 13;
                    s ^= s >> 7;
                    s ^= s << 17;
                    a += (s >> 40) as f32 / (1u64 << 24) as f32;
                }
                sigma * (a - 6.0)
            })
            .collect()
    }

    fn median_of_8(d: &[f32], w: usize, i: usize) -> f32 {
        let mut n8 = [
            d[i - w - 1],
            d[i - w],
            d[i - w + 1],
            d[i - 1],
            d[i + 1],
            d[i + w - 1],
            d[i + w],
            d[i + w + 1],
        ];
        n8.sort_by(f32::total_cmp);
        0.5 * (n8[3] + n8[4])
    }

    #[test]
    fn the_bound_is_the_fwhm_one_stars_least_share() {
        let mut m = f64::INFINITY;
        for a in 0..=10 {
            for b in 0..=10 {
                let t = stamp(1.0, -0.5 + a as f64 / 10.0, -0.5 + b as f64 / 10.0, 64);
                let (mut pj, mut pi, mut pv) = (0, 0, f64::NEG_INFINITY);
                for (j, row) in t.iter().enumerate() {
                    for (i, &v) in row.iter().enumerate() {
                        if v > pv {
                            (pj, pi, pv) = (j, i, v);
                        }
                    }
                }
                let mut n8 = Vec::new();
                for dj in -1i64..=1 {
                    for di in -1i64..=1 {
                        if dj != 0 || di != 0 {
                            n8.push(t[(pj as i64 + dj) as usize][(pi as i64 + di) as usize]);
                        }
                    }
                }
                let mx = n8.iter().copied().fold(f64::NEG_INFINITY, f64::max);
                m = m.min((n8.iter().sum::<f64>() - mx) / pv);
            }
        }
        assert!((m - BOUND_FWHM_1 as f64).abs() < 2e-3, "bound {m}");
    }

    #[test]
    fn the_medians_are_the_sorted_ones() {
        let mut r = 0x9e37_79b9_7f4a_7c15u64;
        let mut next = || {
            r ^= r << 13;
            r ^= r >> 7;
            r ^= r << 17;
            // a spread of values with ties, both zeros, negatives and a large range
            match r % 9 {
                0 => 0.0f32,
                1 => -0.0,
                2 => 1.0,
                _ => ((r >> 11) as f32 / (1u64 << 53) as f32 - 0.5) * 10f32.powi((r >> 3) as i32 % 7),
            }
        };
        for _ in 0..20000 {
            let mut a: [f32; 8] = std::array::from_fn(|_| next());
            let mut b = a;
            b.sort_unstable_by(f32::total_cmp);
            assert_eq!(median8(&mut a).to_bits(), (0.5 * (b[3] + b[4])).to_bits());
            let mut c: [f32; 16] = std::array::from_fn(|_| next());
            let mut e = c;
            e.sort_unstable_by(f32::total_cmp);
            assert_eq!(median16(&mut c).to_bits(), (0.5 * (e[7] + e[8])).to_bits());
        }
    }

    #[test]
    fn an_isolated_hot_pixel_is_an_event() {
        let (w, h) = (40usize, 40usize);
        let mut plane = field(w, h, 10.0);
        let i = 20 * w + 20;
        plane[i] += 200.0 * 10.0;
        let before = plane.clone();
        let mut d = plane.clone();
        let o = event_overlay(&mut d, &plane, None, None, 10.0, w, h, None);
        assert_eq!(o.len(), 1);
        let want = median_of_8(&before, w, i);
        assert_eq!(o.value(&plane, i).to_bits(), want.to_bits());
        assert_eq!(d[i].to_bits(), want.to_bits());
        // every other pixel reads the plane itself
        assert_eq!(o.value(&plane, i + 1).to_bits(), plane[i + 1].to_bits());
        assert_eq!(plane, before, "the plane is read, never written");
    }

    #[test]
    fn both_pixels_of_a_hot_pair_are_events() {
        let (w, h) = (40usize, 40usize);
        let mut plane = field(w, h, 10.0);
        plane[20 * w + 20] += 2000.0;
        plane[20 * w + 21] += 2000.0;
        let mut d = plane.clone();
        let o = event_overlay(&mut d, &plane, None, None, 10.0, w, h, None);
        assert_eq!(o.len(), 2);
        // one pass, read on the plane as it was: each value is the median of the ORIGINAL 8 neighbours (the other hot
        // pixel among them), never one taken from the other's in-painted value
        let before = plane.clone();
        for i in [20 * w + 20, 20 * w + 21] {
            let want = median_of_8(&before, w, i);
            assert_eq!(o.value(&plane, i).to_bits(), want.to_bits(), "plane value at {i}");
            assert_eq!(d[i].to_bits(), want.to_bits(), "d value at {i}");
        }
    }

    #[test]
    fn no_star_of_fwhm_1_px_is_an_event_at_any_phase() {
        // 41 × 41 sub-pixel phases of a pixel-integrated Gaussian of FWHM 1.0 px, peak pixel at SNR ~200 on noise σ 1.
        let (w, h) = (15usize, 15usize);
        let noise = field(w, h, 1.0);
        let mut worst = 0usize;
        for a in 0..41 {
            for b in 0..41 {
                let (ox, oy) = (-0.5 + a as f64 / 40.0, -0.5 + b as f64 / 40.0);
                let t = stamp(1.0, ox, oy, 16);
                let peak = t.iter().flatten().copied().fold(0.0, f64::max);
                let mut plane = noise.clone();
                for (j, row) in t.iter().enumerate() {
                    for (i, &v) in row.iter().enumerate() {
                        plane[(4 + j) * w + 4 + i] += (200.0 * v / peak) as f32;
                    }
                }
                let mut d = plane.clone();
                let o = event_overlay(&mut d, &plane, None, None, 1.0, w, h, None);
                worst = worst.max(o.len());
            }
        }
        assert_eq!(worst, 0);
    }

    #[test]
    fn an_absent_pixel_in_the_five_by_five_is_never_an_event() {
        let (w, h) = (40usize, 40usize);
        let mut plane = field(w, h, 10.0);
        plane[20 * w + 20] += 2000.0;
        let mut present = vec![true; w * h];
        present[22 * w + 22] = false;
        let mut d = plane.clone();
        d[22 * w + 22] = 0.0;
        let o = event_overlay(&mut d, &plane, Some(&present), None, 10.0, w, h, None);
        assert_eq!(o.len(), 0);
    }

    #[test]
    fn the_fused_build_gives_the_planes_and_the_candidates_of_the_separate_passes() {
        // a plane with stars, hot pixels, non-finite pixels and a mask; the noise map with holes, zeros and NaNs
        for (w, h) in [(53usize, 37usize), (5, 5), (4, 9), (9, 4), (16, 7), (1, 1)] {
            let mut plane = field(w, h, 2.0);
            let bg: Vec<f32> = (0..w * h).map(|i| 100.0 + (i % 7) as f32 * 0.25).collect();
            for (k, v) in plane.iter_mut().enumerate() {
                *v += bg[k];
                if k % 97 == 13 {
                    *v += 80.0;
                }
                if k % 131 == 7 {
                    *v = f32::NAN;
                }
                if k % 151 == 3 {
                    *v = f32::INFINITY;
                }
            }
            let mask: Vec<bool> = (0..w * h).map(|i| i % 89 != 5).collect();
            let map: Vec<f32> = (0..w * h)
                .map(|i| match i % 41 {
                    0 => f32::NAN,
                    1 => 0.0,
                    2 => -1.0,
                    _ => 1.5 + (i % 5) as f32 * 0.5,
                })
                .collect();
            for m in [None, Some(&mask[..])] {
                let present_at = |i: usize| plane[i].is_finite() && m.map_or(true, |m| m[i]);
                let want: Vec<f32> = (0..w * h).map(|i| if present_at(i) { plane[i] - bg[i] } else { 0.0 }).collect();
                for nm in [None, Some(&map[..])] {
                    for sigma in [2.0f32, 0.5] {
                        let (d, cands) = build_d(&plane, &bg, m, w, h, Some((nm, sigma)));
                        assert_eq!(
                            d.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
                            want.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
                            "{w}x{h}"
                        );
                        let cands = cands.expect("scanned");
                        if w >= 5 && h >= 5 {
                            assert_eq!(cands, scan_candidates(&d, nm, sigma, w, h), "{w}x{h}");
                            let present: Vec<bool> = (0..w * h).map(present_at).collect();
                            let (mut d1, mut d2) = (d.clone(), d.clone());
                            let a = event_overlay(&mut d1, &plane, Some(&present), nm, sigma, w, h, Some(cands));
                            let b = event_overlay(&mut d2, &plane, Some(&present), nm, sigma, w, h, None);
                            assert_eq!(a.ev, b.ev);
                            assert_eq!(a.bits, b.bits);
                            assert_eq!(
                                d1.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
                                d2.iter().map(|v| v.to_bits()).collect::<Vec<_>>()
                            );
                        } else {
                            assert!(cands.iter().all(|r| r.is_empty()), "{w}x{h}");
                        }
                    }
                }
                let (d, cands) = build_d(&plane, &bg, m, w, h, None);
                assert!(cands.is_none());
                assert_eq!(d.len(), want.len());
            }
        }
    }

    #[test]
    fn the_overlay_reads_what_a_patched_copy_reads() {
        let (w, h) = (70usize, 41usize);
        let mut plane = field(w, h, 1.0);
        for (x, y) in [(20, 20), (40, 30), (41, 30), (3, 3), (66, 37)] {
            plane[y * w + x] += 150.0;
        }
        let mut d = plane.clone();
        let o = event_overlay(&mut d, &plane, None, None, 1.0, w, h, None);
        // every one of the five is 2 px or more inside the plane
        assert_eq!(o.len(), 5);
        let mut copy = plane.clone();
        for &(i, v) in &o.ev {
            copy[i] = v;
        }
        for i in 0..w * h {
            assert_eq!(o.value(&plane, i).to_bits(), copy[i].to_bits());
        }
        for (x0, x1, y0, y1) in [
            (0, w, 0, h),
            (15, 50, 12, 38),
            (38, 44, 28, 33),
            (66, 70, 35, 41),
            (2, 3, 2, 3),
        ] {
            let c = o.crop(&plane, w, x0, x1, y0, y1);
            for y in y0..y1 {
                for x in x0..x1 {
                    assert_eq!(
                        c[(y - y0) * (x1 - x0) + (x - x0)].to_bits(),
                        copy[y * w + x].to_bits()
                    );
                }
            }
            let any = (y0..y1).any(|y| (x0..x1).any(|x| o.ev.iter().any(|e| e.0 == y * w + x)));
            assert_eq!(o.any_in(w, x0, x1, y0, y1), any);
        }
    }
}
