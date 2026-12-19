//! The ring census (Athenaeum #34): which of a plane's brightest stars are rings, the evidence of the Defocused verdict
//! ([`crate::star_measure::verdict::judge`]).
//!
//! **Physics.** By geometric optics a star far from focus is the image of the telescope's pupil: a filled annulus whose central hole is the
//! shadow of the central obstruction (Tokovinin and Heathcote 2006: the "donut" comes from the shadow at the centre caused by the central
//! obscuration; the image's radius grows with the defocus, not with the star's flux). With outer radius `R` and obstruction ratio `eps` the
//! annulus spans `[eps R, R]`; seeing blurs it and fills a small hole, so the hole reads as a central dip, not a zero. The test uses five
//! consequences: (1) the star's centre is the centroid of its whole light, which lies in the hole, not on the rim where the detection's seed
//! sits; (2) the hole shows as a central mean below the radial profile's maximum; (3) the light surrounds the hole (an annulus, not an arc or a
//! pair of stars); (4) the annulus is filled: its area is `1 - eps^2` of the disc of radius `R`, at least 0.64 for `eps <= 0.6`, which covers the
//! common obstructed astrographs; (5) a clipped core hides the hole (its mean is a lower bound), a clipped rim does not.
//!
//! **The test, per star.** The census takes the plane's detection seeds in decreasing seed flux (all of them, not the star limit's sample); a seed
//! within [`MERGE_PAD`] px of the extent of a star already built is that star. A star is read in a box of half side [`BOX_HALF`] px about its seed
//! (clipped to the image) over the pixels present on the plane's mask:
//! - `sky` is the median of the box's outer [`SKY_BAND`] + 1 pixels (Chebyshev distance at least `BOX_HALF - SKY_BAND` from the seed) and
//!   `sigma` the larger of the plane's pixel noise and 1.4826 x the MAD of that band;
//! - the 3x3 mean of the present pixels smooths the box; the star's height is the largest smoothed value within [`PEAK_REACH`] px of the seed
//!   above the sky, and a star under `sigma` is faint (not testable);
//! - the footprint is the 8-connected set of pixels, grown from that peak, whose smoothed value is at least `sky + max(sigma, FOOTPRINT_FRAC x
//!   height)`; one that reaches the box's edge (or the image's) is not testable;
//! - the centre is the centroid of the footprint weighted by `max(v - sky, 0)`, `r_max` the footprint's largest distance from it;
//! - the radial profile is the mean of `v - sky` over 1-px bins about the centre: the core is the mean over `d <` [`CORE_RADIUS`] px, the ring
//!   the highest bin at `r >=` [`RING_MIN_RADIUS`] px (at radius `kmax`), and the octants count how many of the 8 octants of the band
//!   `|d - kmax| <= 1` have a mean at least halfway from the core to the ring.
//!
//! A star is *testable* when its footprint is inside the box, its height is at least `sigma`, no core pixel is at the plane's saturation level,
//! and a hole of depth `(1 - HOLE_RATIO) x max(core, ring)` would stand [`HOLE_SIGMAS`] sigma above the noise of the two means
//! (`sigma sqrt(1/n_core + 1/n_ring)`). A testable star is a *ring* when `core < HOLE_RATIO x ring`, at least [`MIN_OCTANTS`] octants are lit
//! and the footprint fills at least [`MIN_FILL`] of the disc of radius `r_max`. Stars are built until [`TESTED_WANTED`] of them are testable
//! or [`BUILT_MAX`] are built (an in-focus frame's brightest stars are mostly clipped: such a frame needed up to 680 built stars for 60
//! testable ones), and the frame's counts are the testable stars and the rings among them: the Defocused rule reads them.
//!
//! Reported only: no measured figure reads the census, and the stacking Measure does not run it ([`crate::star_measure::MeasureOptions::ring_census`]).
//!
//! # References
//!
//! - Tokovinin, A., & Heathcote, S. (2006). Donut: measuring optical aberrations from a single extrafocal image. *Publications of the
//!   Astronomical Society of the Pacific*, 118, 1165-1175. (A far-defocused star is the pupil's image, the obstruction's shadow at its centre.)
//! - The difference of two means of `n1` and `n2` pixels of noise `sigma` has the noise `sigma sqrt(1/n1 + 1/n2)`, and the normal-consistent
//!   MAD is 1.4826 x the median absolute deviation: textbook statistics, cited by no paper here. The thresholds are Athenaeum's own, set on the
//!   catalog's frames (the numbers' reasons are on their constants).

use super::fit::Seed;

/// The half side of the box a star is read in, px: a ring up to about 90 px across fits.
const BOX_HALF: i64 = 48;
/// The sky band is the box's outer `SKY_BAND + 1` pixels: Chebyshev distance at least `BOX_HALF - SKY_BAND` from the seed.
const SKY_BAND: i64 = 3;
/// The fewest present pixels the sky band needs for a sky and a noise; fewer and the star is not testable.
const MIN_BAND_PIXELS: usize = 20;
/// The normal-consistent factor of the median absolute deviation.
const MAD_TO_SIGMA: f64 = 1.4826;
/// The seed's peak is the largest smoothed value within this many px of it.
const PEAK_REACH: i64 = 2;
/// The footprint's level above the sky is at least this fraction of the star's height: low enough to hold the whole pupil image of a lopsided
/// ring (at 0.2 the dim side of a catalog frame's rings fell out of the footprint and the frame read 7 rings of 30; at 0.1 it reads 16).
const FOOTPRINT_FRAC: f64 = 0.1;
/// A seed this many px beyond the extent of a built star is still that star.
const MERGE_PAD: f64 = 1.5;
/// The core: the pixels whose centres lie within this distance of the star's centre, px.
const CORE_RADIUS: f64 = 1.5;
/// The ring is the profile's highest bin from this radius, px (the core's own bins are not a ring).
const RING_MIN_RADIUS: usize = 2;
/// A star is a ring when its core is under this fraction of its ring: from the least-defocused ring frames of the catalog (core / ring 0.80 to
/// 0.96 at a FWHM of 9 to 9.7 px; a bar of 0.8 loses 6 of them).
const HOLE_RATIO: f64 = 0.9;
/// The hole's depth must stand this many sigma above the noise of the core's and the ring's means: a conventional detection bar.
const HOLE_SIGMAS: f64 = 5.0;
/// A ring has at least this many of its 8 octants lit (the catalog's lopsided rings read 4 to 8; a satellite trail fires without it).
const MIN_OCTANTS: u32 = 4;
/// A ring's footprint fills at least this fraction of the disc of radius `r_max`: `1 - eps^2 >= 0.64` for `eps <= 0.6`, and the catalog's ring
/// stars read 0.78 to 1.01 where trails, trail loops and merged pairs read 0.10 to 0.60 (one close pair 0.67).
const MIN_FILL: f64 = 0.6;
/// The census builds stars until this many are testable.
pub(crate) const TESTED_WANTED: u32 = 30;
/// The census builds at most this many stars.
const BUILT_MAX: usize = 1000;

/// The census of one plane: the testable stars among the brightest ones (at most [`TESTED_WANTED`]) and the rings among them.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Census {
    pub tested: u32,
    pub rings: u32,
}

/// What one star's reading came to.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Reading {
    /// Not testable: faint, at the box's edge, no sky or light, a clipped core or a hole too shallow to stand out of the noise.
    Untestable,
    Testable { ring: bool },
}

/// A built star: its merge disc (centre and extent) and its reading.
#[derive(Debug, Clone, Copy)]
struct Built {
    cx: f64,
    cy: f64,
    extent: f64,
    reading: Reading,
}

struct Plane<'a> {
    data: &'a [f32],
    mask: Option<&'a [bool]>,
    w: usize,
    h: usize,
    /// The plane's pixel noise.
    sigma: f64,
    /// The level from which a pixel is saturated; infinite when the plane has none.
    sat_level: f64,
}

impl Plane<'_> {
    fn present(&self, i: usize) -> bool {
        self.data[i].is_finite() && self.mask.map_or(true, |m| m[i])
    }

    /// The 3x3 mean of the present pixels about `(x, y)`, NaN where none.
    fn smooth_at(&self, x: i64, y: i64) -> f64 {
        let (mut sum, mut n) = (0.0f64, 0u32);
        for yy in (y - 1).max(0)..=(y + 1).min(self.h as i64 - 1) {
            for xx in (x - 1).max(0)..=(x + 1).min(self.w as i64 - 1) {
                let i = yy as usize * self.w + xx as usize;
                if self.present(i) {
                    sum += f64::from(self.data[i]);
                    n += 1;
                }
            }
        }
        if n > 0 {
            sum / f64::from(n)
        } else {
            f64::NAN
        }
    }
}

/// The buffers one census reuses from star to star: the box's smoothed values and footprint marks (valid where their stamp is the current star's),
/// the footprint's pixels, the flood fill's stack and the sky band.
struct Scratch {
    sm: Vec<f64>,
    sm_stamp: Vec<u32>,
    fp_stamp: Vec<u32>,
    generation: u32,
    stack: Vec<(i64, i64)>,
    footprint: Vec<(i64, i64)>,
    band: Vec<f64>,
}

impl Scratch {
    fn new() -> Scratch {
        let side = (2 * BOX_HALF + 1) as usize;
        Scratch {
            sm: vec![f64::NAN; side * side],
            sm_stamp: vec![0; side * side],
            fp_stamp: vec![0; side * side],
            generation: 0,
            stack: Vec::new(),
            footprint: Vec::new(),
            band: Vec::new(),
        }
    }
}

/// The ring census of a plane: `seeds` are its detection seeds (every one, in any order), `sigma` its pixel noise and `sat_level` its saturation
/// level (infinite when it has none). The first [`TESTED_WANTED`] testable stars by decreasing seed flux are counted; a plane with none counts
/// `(0, 0)`.
#[cfg(test)]
pub(crate) fn census(
    data: &[f32],
    mask: Option<&[bool]>,
    w: usize,
    h: usize,
    seeds: &[Seed],
    sigma: f64,
    sat_level: f64,
) -> Census {
    census_by(data, mask, w, h, seeds, sigma, |_| sat_level)
}

/// [`census`] with each seed's own saturation level, `level_of(i)` for seed `i` (Athenaeum #35: its floor, negative
/// infinity for a star the per-star test flagged, which is built, so its footprint is not read again, and is never
/// testable).
pub(crate) fn census_by(
    data: &[f32],
    mask: Option<&[bool]>,
    w: usize,
    h: usize,
    seeds: &[Seed],
    sigma: f64,
    level_of: impl Fn(usize) -> f64,
) -> Census {
    let mut plane = Plane { data, mask, w, h, sigma, sat_level: f64::INFINITY };
    let mut order: Vec<usize> = (0..seeds.len()).filter(|&i| seeds[i].x.is_finite() && seeds[i].y.is_finite()).collect();
    order.sort_by(|a, b| seeds[*b].flux.total_cmp(&seeds[*a].flux).then(a.cmp(b)));
    let mut scratch = Scratch::new();
    let mut built: Vec<(f64, f64, f64)> = Vec::new();
    let mut out = Census { tested: 0, rings: 0 };
    for &si in &order {
        if out.tested >= TESTED_WANTED || built.len() >= BUILT_MAX {
            break;
        }
        let s = &seeds[si];
        if built.iter().any(|&(cx, cy, e)| (s.x - cx).hypot(s.y - cy) <= e + MERGE_PAD) {
            continue;
        }
        plane.sat_level = level_of(si);
        let Some(star) = read_star(&plane, &mut scratch, s) else { continue };
        built.push((star.cx, star.cy, star.extent));
        if let Reading::Testable { ring } = star.reading {
            out.tested += 1;
            out.rings += u32::from(ring);
        }
    }
    out
}

/// One star read from its seed; `None` for a seed whose pixel is outside the plane (no star is built).
fn read_star(p: &Plane, sc: &mut Scratch, s: &Seed) -> Option<Built> {
    sc.generation += 1;
    let gen = sc.generation;
    let (sx, sy) = (s.x.round() as i64, s.y.round() as i64);
    if sx < 0 || sy < 0 || sx >= p.w as i64 || sy >= p.h as i64 {
        return None;
    }
    // the seed's own disc until the footprint says better
    let mut built = Built { cx: s.x, cy: s.y, extent: 2.0, reading: Reading::Untestable };
    let (x0, x1) = ((sx - BOX_HALF).max(0), (sx + BOX_HALF).min(p.w as i64 - 1));
    let (y0, y1) = ((sy - BOX_HALF).max(0), (sy + BOX_HALF).min(p.h as i64 - 1));
    let side = (2 * BOX_HALF + 1) as usize;
    let li = |x: i64, y: i64| ((y - (sy - BOX_HALF)) as usize) * side + (x - (sx - BOX_HALF)) as usize;

    // the sky and its noise from the box's outer band
    let inner = BOX_HALF - SKY_BAND;
    sc.band.clear();
    for y in y0..=y1 {
        let take = |x: i64, band: &mut Vec<f64>| {
            let i = y as usize * p.w + x as usize;
            if p.present(i) {
                band.push(f64::from(p.data[i]));
            }
        };
        if (y - sy).abs() >= inner {
            for x in x0..=x1 {
                take(x, &mut sc.band);
            }
        } else {
            for x in x0..=(sx - inner).min(x1) {
                take(x, &mut sc.band);
            }
            for x in (sx + inner).max(x0)..=x1 {
                take(x, &mut sc.band);
            }
        }
    }
    if sc.band.len() < MIN_BAND_PIXELS {
        return Some(built);
    }
    let mid = sc.band.len() / 2;
    let sky = *sc.band.select_nth_unstable_by(mid, f64::total_cmp).1;
    for v in sc.band.iter_mut() {
        *v = (*v - sky).abs();
    }
    let sigma = p.sigma.max(MAD_TO_SIGMA * *sc.band.select_nth_unstable_by(mid, f64::total_cmp).1);
    if !(sigma > 0.0) {
        return Some(built);
    }

    // the seed's smoothed peak
    let (mut peak, mut q) = (f64::NEG_INFINITY, (sx, sy));
    for y in (sy - PEAK_REACH).max(y0)..=(sy + PEAK_REACH).min(y1) {
        for x in (sx - PEAK_REACH).max(x0)..=(sx + PEAK_REACH).min(x1) {
            let k = li(x, y);
            if sc.sm_stamp[k] != gen {
                sc.sm[k] = p.smooth_at(x, y);
                sc.sm_stamp[k] = gen;
            }
            if sc.sm[k] > peak {
                peak = sc.sm[k];
                q = (x, y);
            }
        }
    }
    let height = peak - sky;
    if !(height >= sigma) {
        return Some(built);
    }

    // the footprint, 8-connected from the peak
    let level = sky + sigma.max(FOOTPRINT_FRAC * height);
    let mut touches = false;
    let (mut sw, mut swx, mut swy) = (0.0f64, 0.0f64, 0.0f64);
    sc.stack.clear();
    sc.footprint.clear();
    sc.stack.push(q);
    sc.fp_stamp[li(q.0, q.1)] = gen;
    while let Some((x, y)) = sc.stack.pop() {
        sc.footprint.push((x, y));
        if x == x0 || x == x1 || y == y0 || y == y1 {
            touches = true;
        }
        let i = y as usize * p.w + x as usize;
        if p.present(i) {
            let wt = (f64::from(p.data[i]) - sky).max(0.0);
            sw += wt;
            swx += wt * x as f64;
            swy += wt * y as f64;
        }
        for dy in -1i64..=1 {
            for dx in -1i64..=1 {
                let (nx, ny) = (x + dx, y + dy);
                if (dx == 0 && dy == 0) || nx < x0 || nx > x1 || ny < y0 || ny > y1 {
                    continue;
                }
                let k = li(nx, ny);
                if sc.fp_stamp[k] == gen {
                    continue;
                }
                if sc.sm_stamp[k] != gen {
                    sc.sm[k] = p.smooth_at(nx, ny);
                    sc.sm_stamp[k] = gen;
                }
                if sc.sm[k] >= level {
                    sc.fp_stamp[k] = gen;
                    sc.stack.push((nx, ny));
                }
            }
        }
    }
    let area = sc.footprint.len() as f64;
    if !(sw > 0.0) {
        return Some(built);
    }
    let (cx, cy) = (swx / sw, swy / sw);
    let r_max = sc.footprint.iter().map(|&(x, y)| (x as f64 - cx).hypot(y as f64 - cy)).fold(0.0, f64::max);
    built.cx = cx;
    built.cy = cy;
    built.extent = r_max + 0.5;
    if touches {
        return Some(built);
    }

    // the radial profile about the centre, 1-px bins out to the extent + 1
    let kout = (built.extent.ceil() as i64 + 1).min(BOX_HALF);
    let nb = kout as usize + 1;
    let (mut bs, mut bn) = (vec![0.0f64; nb], vec![0u32; nb]);
    let (mut core_sum, mut core_n, mut core_clipped) = (0.0f64, 0u32, false);
    let reach = kout + 1;
    let (px, py) = (cx.round() as i64, cy.round() as i64);
    for y in (py - reach).max(0)..=(py + reach).min(p.h as i64 - 1) {
        for x in (px - reach).max(0)..=(px + reach).min(p.w as i64 - 1) {
            let i = y as usize * p.w + x as usize;
            if !p.present(i) {
                continue;
            }
            let d = (x as f64 - cx).hypot(y as f64 - cy);
            let v = f64::from(p.data[i]) - sky;
            if d < CORE_RADIUS {
                core_sum += v;
                core_n += 1;
                core_clipped |= f64::from(p.data[i]) >= p.sat_level;
            }
            let k = (d + 0.5).floor() as usize;
            if k < nb {
                bs[k] += v;
                bn[k] += 1;
            }
        }
    }
    if core_n == 0 || core_clipped {
        return Some(built);
    }
    let core = core_sum / f64::from(core_n);
    let mut best: Option<(usize, f64)> = None;
    for k in RING_MIN_RADIUS..nb {
        if bn[k] == 0 {
            continue;
        }
        let m = bs[k] / f64::from(bn[k]);
        if best.map_or(true, |(_, b)| m > b) {
            best = Some((k, m));
        }
    }
    let Some((kmax, ring)) = best else { return Some(built) };
    let n_ring = bn[kmax];

    // testable: a hole of depth (1 - HOLE_RATIO) x the star's highest mean would stand out of the two means' noise
    let top = core.max(ring);
    let noise = sigma * (1.0 / f64::from(core_n) + 1.0 / f64::from(n_ring)).sqrt();
    if !((1.0 - HOLE_RATIO) * top >= HOLE_SIGMAS * noise) {
        return Some(built);
    }

    // the octants of the band |d - kmax| <= 1 at least halfway from the core to the ring
    let halfway = 0.5 * (core + ring);
    let (mut os, mut on) = ([0.0f64; 8], [0u32; 8]);
    for y in (py - reach).max(0)..=(py + reach).min(p.h as i64 - 1) {
        for x in (px - reach).max(0)..=(px + reach).min(p.w as i64 - 1) {
            let i = y as usize * p.w + x as usize;
            if !p.present(i) {
                continue;
            }
            let (dx, dy) = (x as f64 - cx, y as f64 - cy);
            if (dx.hypot(dy) - kmax as f64).abs() > 1.0 {
                continue;
            }
            let o = (((dy.atan2(dx) + std::f64::consts::PI) / std::f64::consts::FRAC_PI_4).floor() as usize).min(7);
            os[o] += f64::from(p.data[i]) - sky;
            on[o] += 1;
        }
    }
    let octants = (0..8).filter(|&o| on[o] > 0 && os[o] / f64::from(on[o]) >= halfway).count() as u32;
    let r = r_max.max(0.5);
    let ring_star = core < HOLE_RATIO * ring && octants >= MIN_OCTANTS && area >= MIN_FILL * std::f64::consts::PI * r * r;
    built.reading = Reading::Testable { ring: ring_star };
    Some(built)
}

#[cfg(test)]
mod tests {
    use super::*;

    const SKY: f32 = 1000.0;
    const NOISE: f64 = 4.0;

    /// A deterministic noise (a hash of the pixel index) of standard deviation about `NOISE`.
    fn noise(i: usize) -> f32 {
        let mut z = (i as u64).wrapping_add(0x9E37_79B9_7F4A_7C15).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z ^= z >> 31;
        z = z.wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^= z >> 29;
        let u = (z >> 11) as f64 / (1u64 << 53) as f64;
        ((u - 0.5) * 12f64.sqrt() * NOISE) as f32
    }

    fn flat(w: usize, h: usize) -> Vec<f32> {
        (0..w * h).map(|i| SKY + noise(i)).collect()
    }

    /// Add the pupil image of an obstructed telescope: a filled annulus `[eps r_out, r_out]` of `amp` per pixel, blurred by a Gaussian of
    /// `blur` sigma (a sunflower sampling of the annulus, as `test_support`'s donut), clipped at `clip` when given.
    fn add_annulus(data: &mut [f32], w: usize, cx: f64, cy: f64, r_out: f64, eps: f64, blur: f64, amp: f64, clip: Option<f32>) {
        let n = 3000usize;
        let golden = std::f64::consts::PI * (3.0 - 5f64.sqrt());
        let r_in = eps * r_out;
        let pts: Vec<(f64, f64)> = (0..n)
            .map(|k| {
                let t = (k as f64 + 0.5) / n as f64;
                let r = (r_in * r_in + t * (r_out * r_out - r_in * r_in)).sqrt();
                let (s, c) = (k as f64 * golden).sin_cos();
                (cx + r * c, cy + r * s)
            })
            .collect();
        let reach = (r_out + 5.0 * blur).ceil() as i64;
        let h = data.len() / w;
        let norm = amp / n as f64 * (std::f64::consts::PI * (r_out * r_out - r_in * r_in)) / (2.0 * std::f64::consts::PI * blur * blur);
        for y in (cy as i64 - reach).max(0)..=(cy as i64 + reach).min(h as i64 - 1) {
            for x in (cx as i64 - reach).max(0)..=(cx as i64 + reach).min(w as i64 - 1) {
                let acc: f64 = pts.iter().map(|&(ux, uy)| (-((x as f64 - ux).powi(2) + (y as f64 - uy).powi(2)) / (2.0 * blur * blur)).exp()).sum();
                let i = y as usize * w + x as usize;
                let v = data[i] + (acc * norm) as f32;
                data[i] = clip.map_or(v, |c| v.min(c));
            }
        }
    }

    fn add_moffat(data: &mut [f32], w: usize, cx: f64, cy: f64, fwhm: f64, amp: f64, clip: Option<f32>) {
        let beta = 3.0;
        let alpha = fwhm / (2.0 * (2f64.powf(1.0 / beta) - 1.0).sqrt());
        let reach = (4.0 * fwhm).ceil() as i64;
        for y in (cy as i64 - reach)..=(cy as i64 + reach) {
            for x in (cx as i64 - reach)..=(cx as i64 + reach) {
                let r2 = (x as f64 - cx).powi(2) + (y as f64 - cy).powi(2);
                let i = y as usize * w + x as usize;
                let v = data[i] + (amp * (1.0 + r2 / (alpha * alpha)).powf(-beta)) as f32;
                data[i] = clip.map_or(v, |c| v.min(c));
            }
        }
    }

    fn seed(x: f64, y: f64, flux: f64) -> Seed {
        Seed { x, y, peak: 1.0, flux }
    }

    fn run(data: &[f32], w: usize, h: usize, seeds: &[Seed], sat: f64) -> Census {
        census(data, None, w, h, seeds, NOISE, sat)
    }

    const W: usize = 160;
    const H: usize = 160;

    #[test]
    fn an_obstructed_annulus_is_a_ring() {
        let mut d = flat(W, H);
        // outer 8 px, obstruction ratio 0.4, seeing 1 px: the hole is 3.2 px across
        add_annulus(&mut d, W, 80.0, 80.0, 8.0, 0.4, 1.0, 400.0, None);
        // the seed sits on the rim, not in the hole
        assert_eq!(run(&d, W, H, &[seed(87.0, 80.0, 1.0)], f64::INFINITY), Census { tested: 1, rings: 1 });
    }

    #[test]
    fn a_saturated_annulus_is_a_ring_because_only_a_clipped_core_hides_the_hole() {
        let mut d = flat(W, H);
        add_annulus(&mut d, W, 80.0, 80.0, 8.0, 0.4, 1.0, 400.0, Some(SKY + 300.0));
        // the rim is clipped (the plane's saturation level is the clip), the hole is not
        let sat = f64::from(SKY) + 300.0;
        assert!(d.iter().any(|&v| f64::from(v) >= sat));
        assert_eq!(run(&d, W, H, &[seed(87.0, 80.0, 1.0)], sat), Census { tested: 1, rings: 1 });
    }

    #[test]
    fn a_moffat_star_is_not_a_ring_at_fwhm_3_or_10() {
        for fwhm in [3.0, 10.0] {
            let mut d = flat(W, H);
            add_moffat(&mut d, W, 80.0, 80.0, fwhm, 2000.0, None);
            assert_eq!(run(&d, W, H, &[seed(80.0, 80.0, 1.0)], f64::INFINITY), Census { tested: 1, rings: 0 }, "fwhm {fwhm}");
        }
    }

    #[test]
    fn a_saturated_in_focus_star_is_not_testable() {
        let mut d = flat(W, H);
        let sat = f64::from(SKY) + 3000.0;
        add_moffat(&mut d, W, 80.0, 80.0, 3.0, 9000.0, Some(sat as f32));
        assert!(d.iter().any(|&v| f64::from(v) >= sat));
        assert_eq!(run(&d, W, H, &[seed(80.0, 80.0, 1.0)], sat), Census { tested: 0, rings: 0 });
    }

    /// A pair of sharp stars is two blobs, not an annulus: where the bridge between them joins the footprint, its fill is low (under 0.6) or
    /// its octants few; apart, each is a star of its own. (A pair of FWHM 2.5 to 3 px 5 to 7 px apart can fill 0.64 of its disc and read as one
    /// ring: the fill bar is the lab's, set between the annuli's 0.78 and the pairs' mostly lower fills, and the frame rule needs five rings
    /// and a quarter of the testable stars.)
    #[test]
    fn a_close_pair_of_sharp_stars_is_not_a_ring() {
        for sep in [4.0, 5.0, 6.0, 7.0, 8.0, 10.0] {
            let mut d = flat(W, H);
            add_moffat(&mut d, W, 80.0 - sep / 2.0, 80.0, 2.0, 3000.0, None);
            add_moffat(&mut d, W, 80.0 + sep / 2.0, 80.0, 2.0, 3000.0, None);
            let seeds = [seed(80.0 - sep / 2.0, 80.0, 2.0), seed(80.0 + sep / 2.0, 80.0, 1.0)];
            let c = run(&d, W, H, &seeds, f64::INFINITY);
            assert!(c.tested >= 1 && c.rings == 0, "sep {sep}: {c:?}");
        }
    }

    #[test]
    fn a_faint_annulus_under_the_significance_bar_is_not_testable() {
        let mut d = flat(W, H);
        // an annulus a few sigma tall: its hole (a tenth of the top) cannot stand 5 sigma above the noise of the two means
        add_annulus(&mut d, W, 80.0, 80.0, 8.0, 0.4, 1.0, 14.0, None);
        assert_eq!(run(&d, W, H, &[seed(87.0, 80.0, 1.0)], f64::INFINITY), Census { tested: 0, rings: 0 });
        // the same annulus, bright, is read
        let mut d = flat(W, H);
        add_annulus(&mut d, W, 80.0, 80.0, 8.0, 0.4, 1.0, 400.0, None);
        assert_eq!(run(&d, W, H, &[seed(87.0, 80.0, 1.0)], f64::INFINITY).tested, 1);
    }

    /// A plane of `n_ring` annuli and `n_round` Moffat stars on a 45-px grid (the seeds on the rim for an annulus), brightest seeds first for
    /// the stars named in `first`.
    fn grid_plane(n_ring: usize, n_round: usize) -> (Vec<f32>, usize, usize, Vec<Seed>) {
        let cols = 12usize;
        let n = n_ring + n_round;
        let rows = n.div_ceil(cols);
        let (w, h) = (cols * 45 + 40, rows * 45 + 40);
        let mut d = flat(w, h);
        let mut seeds = Vec::new();
        for k in 0..n {
            let (cx, cy) = (45.0 + 45.0 * (k % cols) as f64, 45.0 + 45.0 * (k / cols) as f64);
            // the rings are the first n_ring grid slots; the flux order interleaves them with the round stars
            if k % (n / n_ring.max(1)).max(1) == 0 && seeds.iter().filter(|s: &&Seed| s.peak == 2.0).count() < n_ring {
                add_annulus(&mut d, w, cx, cy, 8.0, 0.4, 1.0, 400.0, None);
                seeds.push(Seed { x: cx + 7.0, y: cy, peak: 2.0, flux: 1000.0 - k as f64 });
            } else {
                add_moffat(&mut d, w, cx, cy, 3.0, 2000.0, None);
                seeds.push(Seed { x: cx, y: cy, peak: 1.0, flux: 1000.0 - k as f64 });
            }
        }
        (d, w, h, seeds)
    }

    #[test]
    fn a_plane_of_forty_annuli_fires_the_frame_rule() {
        use crate::star_measure::verdict::{judge, FrameSignals, Verdict};
        let (d, w, h, seeds) = grid_plane(40, 0);
        let c = run(&d, w, h, &seeds, f64::INFINITY);
        assert_eq!(c, Census { tested: TESTED_WANTED, rings: TESTED_WANTED });
        let f = FrameSignals { measured: true, ring_tested: Some(c.tested), rings: Some(c.rings), ..Default::default() };
        assert!(judge(&f).verdicts.iter().any(|(v, _)| *v == Verdict::Defocused));
    }

    #[test]
    fn a_plane_of_a_hundred_round_stars_with_three_annuli_does_not_fire() {
        use crate::star_measure::verdict::{judge, FrameSignals};
        let (d, w, h, seeds) = grid_plane(3, 97);
        let c = run(&d, w, h, &seeds, f64::INFINITY);
        // the three annuli are among the brightest seeds' first 30 only when they are bright enough: they are, by the grid's flux order
        assert_eq!(c.tested, TESTED_WANTED);
        assert!(c.rings <= 3, "{c:?}");
        let f = FrameSignals { measured: true, ring_tested: Some(c.tested), rings: Some(c.rings), ..Default::default() };
        assert!(judge(&f).verdicts.is_empty(), "{c:?}");
    }

    #[test]
    fn the_census_reads_the_plane_alone_a_seed_outside_it_or_a_blank_plane_counts_nothing() {
        let d = flat(W, H);
        assert_eq!(run(&d, W, H, &[], f64::INFINITY), Census { tested: 0, rings: 0 });
        assert_eq!(run(&d, W, H, &[seed(-5.0, 20.0, 1.0), seed(f64::NAN, 3.0, 1.0)], f64::INFINITY), Census { tested: 0, rings: 0 });
        // a seed on blank sky is faint: built, not testable
        assert_eq!(run(&d, W, H, &[seed(80.0, 80.0, 1.0)], f64::INFINITY), Census { tested: 0, rings: 0 });
    }

    #[test]
    fn a_seed_within_the_extent_of_a_built_star_is_that_star() {
        let mut d = flat(W, H);
        add_annulus(&mut d, W, 80.0, 80.0, 8.0, 0.4, 1.0, 400.0, None);
        // four seeds on the one annulus's rim: one star
        let seeds = [seed(87.0, 80.0, 4.0), seed(80.0, 87.0, 3.0), seed(73.0, 80.0, 2.0), seed(80.0, 73.0, 1.0)];
        assert_eq!(run(&d, W, H, &seeds, f64::INFINITY), Census { tested: 1, rings: 1 });
    }

    #[test]
    fn a_footprint_at_the_images_edge_is_not_testable() {
        let mut d = flat(W, H);
        add_annulus(&mut d, W, 80.0, 20.0, 8.0, 0.4, 1.0, 400.0, None);
        assert_eq!(run(&d, W, H, &[seed(87.0, 20.0, 1.0)], f64::INFINITY).tested, 1);
        let mut d = flat(W, H);
        add_annulus(&mut d, W, 80.0, 6.0, 8.0, 0.4, 1.0, 400.0, None);
        assert_eq!(run(&d, W, H, &[seed(87.0, 6.0, 1.0)], f64::INFINITY).tested, 0);
    }

    #[test]
    fn the_masks_absent_pixels_are_not_read() {
        // a plane whose odd columns are absent (a mosaic's other sites): the annulus still reads
        let mut d = flat(W, H);
        add_annulus(&mut d, W, 80.0, 80.0, 9.0, 0.4, 1.0, 400.0, None);
        let mask: Vec<bool> = (0..W * H).map(|i| (i % W + i / W) & 1 == 0).collect();
        let c = census(&d, Some(&mask), W, H, &[seed(88.0, 80.0, 1.0)], NOISE, f64::INFINITY);
        assert_eq!(c, Census { tested: 1, rings: 1 });
    }
}
