//! Adaptive multi-level star detection — the detector used by plate solving.
//!
//! A single global threshold either drowns in the diffuse light of a bright
//! nebula/galaxy or thresholds the diffuse light itself as one giant blob, so
//! it under-detects exactly the long-focal-length / extended-object frames
//! the solver most needs to handle. This detector instead deepens
//! adaptively:
//!
//!  1. **Falling-threshold ladder with an occupancy mask.** Bright stars are
//!     found first at a high, star-count-derived level and their `3·HFD`
//!     disks marked claimed; progressively lower thresholds then add only
//!     fainter, not-yet-claimed stars. The deepest pass recomputes
//!     background/noise on a 12×N mesh, so faint stars sitting *on top of*
//!     nebulosity clear a local threshold instead of a global one.
//!  2. **Saturation-aware level clip** `level = max(3.5σ, level − bg − 1)` so
//!     a flat-topped saturated core still presents supra-threshold pixels
//!     and is detected/centroided rather than vanishing.
//!  3. **MAD-annulus local background + flux-weighted centroid in the star's
//!     own aperture**, which moves from the pixel the scan met onto the star's
//!     centre ([`Aperture::of_star`]); peak, flux and HFD are measured there.
//!     A ≥2/4 cross-neighbour hot-pixel gate and `snr>10`, `hfd∈(hfd_min,30]`
//!     accept tests, for clean centroids on a contaminated/gradient background.

use super::detection::DetectedStar;

/// One detected star (superset of what the solver consumes).
struct Star {
    x: f32,
    y: f32,
    peak: f32,
    flux: f32,
    hfd: f32,
    snr: f32,
}

/// How the values of a plane are brought to camera counts, the unit every level below is written in: `v * factor + offset`,
/// and `blank` for a pixel of exactly 0, which is no data.
///
/// It is `(1, 0, 0)` for a plane whose sky lies inside the 16-bit range, and such a plane is read as it is.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct ToCounts {
    pub factor: f32,
    pub offset: f32,
    pub blank: f32,
}

/// The end of the background histogram: a sky at or above it is not seen.
const SKY_LIMIT: f32 = 65000.0;
/// Where a sky that lies outside the histogram is put: the middle of the range from above, a camera's pedestal from below.
const SKY_MIDDLE: f32 = SKY_LIMIT / 2.0;
const PEDESTAL: f32 = 1000.0;
/// About so many pixels are read to see where the sky lies.
const SKY_SAMPLES: usize = 1 << 16;

impl ToCounts {
    /// `unit`: the counts one unit of the plane stands for (65535 for a plane in the range 0 to 1, else 1).
    ///
    /// The sky (median) and its noise (MAD) are read from a sample of the finite pixels that are not 0.
    /// - A sky at or above the histogram's end is scaled into its middle. It covers half of the finite pixels at least:
    ///   clipped stars on a black sky of 0 are no sky.
    /// - A sky less than 3 sigma above zero, in a plane that has negative values, is lifted by a pedestal: the histogram
    ///   starts at 1 and would see only the upper half of the noise. A noise wider than the pedestal is scaled into it.
    ///   Where 0 is more than 3 sigma above the sky, the pixels of 0 are put on the sky: they would stand above it as one
    ///   bright field.
    pub(crate) fn of(lum: &[f32], unit: f32) -> ToCounts {
        let stride = (lum.len() / SKY_SAMPLES) | 1;
        let mut v: Vec<f32> = lum.iter().step_by(stride).filter(|v| v.is_finite()).map(|v| v * unit).collect();
        let finite = v.len();
        v.retain(|&v| v != 0.0);
        let covers_half = v.len() * 2 >= finite;
        let negative = v.iter().any(|&v| v < 0.0);
        let sky = median(&mut v);
        v.iter_mut().for_each(|v| *v = (*v - sky).abs());
        let reach = 3.0 * 1.4826 * median(&mut v);
        if sky >= SKY_LIMIT && covers_half {
            ToCounts { factor: unit * (SKY_MIDDLE / (sky + reach)), offset: 0.0, blank: 0.0 }
        } else if negative && sky < reach.max(f32::MIN_POSITIVE) {
            let shrink = (PEDESTAL / reach).min(1.0);
            let offset = (PEDESTAL + (reach - sky) * shrink).round();
            // half a count beside the sky: no pixel of a plane of whole numbers has that value
            let blank = if sky < -reach { sky * shrink + offset + 0.5 } else { offset };
            ToCounts { factor: unit * shrink, offset, blank }
        } else {
            ToCounts { factor: unit, offset: 0.0, blank: 0.0 }
        }
    }

    pub(crate) fn is_identity(self) -> bool {
        self.factor == 1.0 && self.offset == 0.0
    }

    pub(crate) fn apply(self, lum: &[f32]) -> Vec<f32> {
        use rayon::prelude::*;
        lum.par_iter().map(|&v| if v == 0.0 { self.blank } else { v * self.factor + self.offset }).collect()
    }
}

/// Histogram-mode background + sigma-clipped global noise σ, of a plane in
/// camera counts; pixels of the value `blank` ([`ToCounts::blank`]) are no data. The histogram
/// mode is robust to the bright extended light of a nebula/galaxy (which a
/// mean would chase); the noise is a 3σ-clipped RMS about that background.
pub(crate) fn background_and_noise(
    lum: &[f32],
    width: usize,
    height: usize,
    blank: f32,
) -> (f32, f32) {
    // Integer histogram, bins 1..=64999 (ignore 0 and ≥65000). Built as
    // per-row partial `u32` histograms (`par_chunks`) merged by an
    // element-wise integer add: `u32` addition is associative and
    // commutative, so the merged counts are bit-for-bit identical to the
    // old single-threaded build no matter how rayon splits the rows — no
    // per-row alignment is even required for that guarantee, it is just a
    // natural chunk granularity for an image.
    //
    // `sum`/`n` stay their OWN sequential, single-pass loop below — `sum`
    // is an `f64` running total, and float addition is NOT associative, so
    // parallel partial sums (however they are combined back together)
    // are not guaranteed to reproduce the exact sequential total `mean`
    // below is computed from. Splitting the sequential pass out of the
    // (now parallel) histogram build costs one extra linear scan of
    // `lum`, which is cheap next to the histogram build it replaces
    // (sequential, cache-hostile random writes into a 65000-entry array).
    use rayon::prelude::*;
    let hist: Vec<u32> = lum
        .par_chunks(width.max(1))
        .fold(
            || vec![0u32; 65000],
            |mut acc, row| {
                for &v in row {
                    if v <= 0.0 || v >= SKY_LIMIT || v == blank {
                        continue;
                    }
                    let b = v.round() as usize;
                    if b >= 1 && b < 65000 {
                        acc[b] += 1;
                    }
                }
                acc
            },
        )
        .reduce(
            || vec![0u32; 65000],
            |mut a, b| {
                for (x, y) in a.iter_mut().zip(b.iter()) {
                    *x += y;
                }
                a
            },
        );
    let mut sum = 0.0f64;
    let mut n = 0u64;
    for &v in lum {
        if v <= 0.0 || v >= SKY_LIMIT || v == blank {
            continue;
        }
        let b = v.round() as usize;
        if b >= 1 && b < 65000 {
            sum += v as f64;
            n += 1;
        }
    }
    if n == 0 {
        return (0.0, 1.0);
    }
    let mut mode = 1usize;
    let mut best = 0u32;
    for (b, &c) in hist.iter().enumerate().take(65000).skip(1) {
        if c > best {
            best = c;
            mode = b;
        }
    }
    let mean = (sum / n as f64) as f32;
    // Strange low-value spike → use the mean instead.
    let backgr = if mean > 1.5 * mode as f32 { mean } else { mode as f32 };

    // Sigma-clipped RMS about the background, sparse global sample.
    let mut step = (height as f32 / 71.0).round() as usize;
    if step < 1 {
        step = 1;
    }
    if step % 2 == 0 {
        step += 1;
    }
    let mut sd = 0.0f32;
    for iter in 0..7 {
        let mut acc = 0.0f64;
        let mut cnt = 0u64;
        let mut y = 0;
        while y < height {
            let mut x = 0;
            while x < width {
                let v = lum[y * width + x];
                if v != blank && v < 2.0 * backgr && v.is_finite() {
                    let d = v - backgr;
                    if iter == 0 || d.abs() <= 3.0 * sd {
                        acc += (d as f64) * (d as f64);
                        cnt += 1;
                    }
                }
                x += step;
            }
            y += step;
        }
        let sd_new = if cnt > 0 {
            (acc / cnt as f64).sqrt() as f32
        } else {
            sd.max(1.0)
        };
        let converged = iter > 0 && (sd - sd_new).abs() < 0.05 * sd_new.max(1e-6);
        sd = sd_new.max(1e-6);
        if converged {
            break;
        }
    }
    (backgr, sd.max(1e-6))
}

/// How the fast detector picks the levels it looks for stars at.
///
/// - `RankBudget` (the default) starts at the levels above which the `6·max_stars` and `24·max_stars` brightest pixels lie,
///   and goes deeper, down to a local threshold per tile, until `max_stars` stars are found. It pays no regard to the noise.
/// - `NoiseRelative` uses two levels, `background + k·noise`, and stops there. The threshold decides how many stars there
///   are.
/// - `Absolute` uses two levels the caller gives, in the image's own unit above the background, and stops there. It serves a
///   caller that filtered the image first and measured the noise before that.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub enum DetectionLevels {
    #[default]
    RankBudget,
    NoiseRelative { k1: f32, k2: f32 },
    Absolute { above_bg_1: f32, above_bg_2: f32 },
}

/// Count-driven `star_level` / `star_level2` with the saturation-aware clip.
/// Levels are picked so the brightest ~`6·max_stars` / `24·max_stars` pixels
/// fall above them, then pulled below the saturation ceiling (`− bg − 1`) so
/// flat-topped cores still register.
fn star_levels(
    lum: &[f32],
    width: usize,
    backgr: f32,
    sd: f32,
    max_stars: usize,
) -> (f32, f32) {
    // Same per-row partial-histogram + integer-reduce shape as
    // `background_and_noise` — this function has no `sum`/`n` accumulator
    // at all, so unlike that one there is nothing to keep sequential.
    use rayon::prelude::*;
    let hist: Vec<u32> = lum
        .par_chunks(width.max(1))
        .fold(
            || vec![0u32; 65536],
            |mut acc, row| {
                for &v in row {
                    if v > 0.0 && v < 65535.0 {
                        acc[v.round() as usize] += 1;
                    }
                }
                acc
            },
        )
        .reduce(
            || vec![0u32; 65536],
            |mut a, b| {
                for (x, y) in a.iter_mut().zip(b.iter()) {
                    *x += y;
                }
                a
            },
        );
    let factor = max_stars.saturating_mul(6) as u64;
    let factor2 = max_stars.saturating_mul(24) as u64;
    let mut cum = 0u64;
    let mut level1 = backgr;
    let mut level2 = backgr;
    let mut got1 = false;
    for b in (1..65535).rev() {
        cum += hist[b] as u64;
        if !got1 && cum >= factor {
            level1 = b as f32;
            got1 = true;
        }
        if cum >= factor2 {
            level2 = b as f32;
            break;
        }
    }
    let floor = (3.5 * sd).max(1.0);
    let clip = |lvl: f32| (lvl - backgr - 1.0).max(floor);
    (clip(level1), clip(level2))
}

/// Sigma-clipped (background, noise) over an explicit sample slice.
fn local_bg_noise(samples: &[f32]) -> (f32, f32) {
    if samples.is_empty() {
        return (0.0, 1.0);
    }
    let mut mean = samples.iter().sum::<f32>() / samples.len() as f32;
    let mut sd = 1.0f32;
    for it in 0..5 {
        let mut acc = 0.0f64;
        let mut cnt = 0u64;
        for &v in samples {
            if it == 0 || (v - mean).abs() <= 3.0 * sd {
                acc += (v - mean) as f64 * (v - mean) as f64;
                cnt += 1;
            }
        }
        if cnt == 0 {
            break;
        }
        let sd_new = (acc / cnt as f64).sqrt() as f32;
        // recompute clipped mean
        let mut msum = 0.0f64;
        let mut mcnt = 0u64;
        for &v in samples {
            if (v - mean).abs() <= 3.0 * sd_new.max(1e-6) {
                msum += v as f64;
                mcnt += 1;
            }
        }
        if mcnt > 0 {
            mean = (msum / mcnt as f64) as f32;
        }
        let converged = it > 0 && (sd - sd_new).abs() < 0.1 * sd_new.max(1e-6);
        sd = sd_new.max(1e-6);
        if converged {
            break;
        }
    }
    (mean, sd.max(1e-6))
}

/// Selection median: the value `select_nth_unstable_by` places at index
/// `len/2` is, by definition, the same value a full sort would place there
/// (duplicates make the position ambiguous, never the VALUE at it) — same
/// odd/even rule as before (no averaging either way: this always reads a
/// single element at `len/2`, truncating division). `total_cmp` is a
/// genuine total order (unlike `partial_cmp`), so it never panics; a
/// standalone 500k-trial fuzz harness (same rustc, all-finite `f32` inputs
/// incl. duplicate/tied values, reported alongside this task) found it
/// returns the exact same value as the old
/// `sort_by(|a,b| a.partial_cmp(b).unwrap_or(Equal))[len/2]` in every
/// trial. A NaN-containing input is NOT the same story:
/// `partial_cmp().unwrap_or(Equal)` is not a total order, and on this
/// toolchain `sort_by` with it PANICS on a large fraction of
/// NaN-containing inputs (the same harness measured ~73% of 200k
/// single-NaN trials) — a pre-existing, Task-4-unrelated defect in the old
/// code, not a behaviour this function preserves.
/// `select_nth_unstable_by(total_cmp)` never panics on any input.
fn median(v: &mut [f32]) -> f32 {
    if v.is_empty() {
        return 0.0;
    }
    let mid = v.len() / 2;
    let (_, elem, _) = v.select_nth_unstable_by(mid, f32::total_cmp);
    *elem
}

/// The largest aperture of a star, and the width of the annulus around it that shows the local sky.
const APERTURE_MAX: usize = 14;
const ANNULUS_W: usize = 3;
/// Half the side of the square of pixels a star is measured in, and its whole side.
const HALF: usize = APERTURE_MAX + ANNULUS_W;
const SIDE: usize = 2 * HALF + 1;

/// The pixels of the square by their distance `d` from its centre, as rings: ring 0 is the centre, ring `k` the pixels with
/// `k - 1 < d <= k`. [`RING_START`]`[k]` is where ring `k` begins, and its last entry where ring `HALF` ends.
const RING_START: [usize; HALF + 2] = ring_start();
static RINGS: [u16; RING_START[HALF + 1]] = rings();

/// The ring of the pixel `i` of the square: the smallest `k` with `d <= k`.
const fn ring_of(i: usize) -> usize {
    let (dx, dy) = ((i % SIDE).abs_diff(HALF), (i / SIDE).abs_diff(HALF));
    let mut k = 0;
    while k * k < dx * dx + dy * dy {
        k += 1;
    }
    k
}

const fn ring_start() -> [usize; HALF + 2] {
    let mut start = [0; HALF + 2];
    let mut i = 0;
    while i < SIDE * SIDE {
        let mut k = ring_of(i) + 1;
        while k < HALF + 2 {
            start[k] += 1;
            k += 1;
        }
        i += 1;
    }
    start
}

const fn rings() -> [u16; RING_START[HALF + 1]] {
    let mut out = [0; RING_START[HALF + 1]];
    let mut next = RING_START;
    let mut i = 0;
    while i < SIDE * SIDE {
        let k = ring_of(i);
        if k <= HALF {
            out[next[k]] = i as u16;
            next[k] += 1;
        }
        i += 1;
    }
    out
}

/// The square of pixels about `(x, y)`, row by row; NaN beyond the image's edge.
fn square(lum: &[f32], width: usize, height: usize, x: usize, y: usize) -> [f32; SIDE * SIDE] {
    let mut px = [f32::NAN; SIDE * SIDE];
    // the part of a square row that lies in the image
    let (left, right) = (HALF.saturating_sub(x), SIDE.min(width + HALF - x));
    for (iy, row) in px.chunks_exact_mut(SIDE).enumerate() {
        if y + iy >= HALF && y + iy - HALF < height {
            let from = (y + iy - HALF) * width + x + left - HALF;
            row[left..right].copy_from_slice(&lum[from..from + right - left]);
        }
    }
    px
}

/// The aperture of a star about one pixel, and the centroid of the light in it. A pixel without a value takes no part.
struct Aperture {
    px: [f32; SIDE * SIDE],
    /// The pixel it is centred on.
    x: usize,
    y: usize,
    radius: usize,
    /// The highest pixel, as read.
    top: f32,
    sky: f32,
    sky_sd: f32,
    cx: f32,
    cy: f32,
}

impl Aperture {
    /// The sky is the median of the annulus outside [`APERTURE_MAX`], its noise the annulus' MAD. The aperture grows until the
    /// mean of the next ring falls to a tenth of the peak: it ends in the gap before a neighbour. The centroid is that of the
    /// pixels more than 3 sigma above the sky (the modified moment of Stone 1989), that ring included. `None` where there is too
    /// little light for a star.
    fn at(lum: &[f32], width: usize, height: usize, x: usize, y: usize) -> Option<Aperture> {
        let px = square(lum, width, height, x, y);
        let ring = |k: usize| RINGS[RING_START[k]..RING_START[k + 1]].iter().map(|&i| px[i as usize]).filter(|v| v.is_finite());

        let mut annulus = [0.0f32; RING_START[HALF + 1] - RING_START[APERTURE_MAX + 1]];
        let mut n = 0;
        for v in (APERTURE_MAX + 1..=HALF).flat_map(ring) {
            annulus[n] = v;
            n += 1;
        }
        let annulus = &mut annulus[..n];
        if annulus.len() < 8 {
            return None;
        }
        let sky = median(annulus);
        annulus.iter_mut().for_each(|v| *v = (*v - sky).abs());
        let sky_sd = (1.4826 * median(annulus)).max(1.0);

        let mut radius = 1;
        let mut top = ring(0).chain(ring(1)).fold(sky, f32::max);
        while radius < APERTURE_MAX {
            let (mut sum, mut count, mut next_top) = (0.0f32, 0u32, top);
            for v in ring(radius + 1) {
                sum += v - sky;
                count += 1;
                next_top = next_top.max(v);
            }
            if sum <= 0.1 * (next_top - sky) * count as f32 {
                break;
            }
            top = next_top;
            radius += 1;
        }

        let (mut sum, mut sum_x, mut sum_y, mut signal) = (0.0f64, 0.0f64, 0.0f64, 0u32);
        let reach = (radius + 1).min(APERTURE_MAX);
        for iy in HALF - reach..=HALF + reach {
            for ix in HALF - reach..=HALF + reach {
                let v = px[iy * SIDE + ix] - sky;
                if v > 3.0 * sky_sd && v.is_finite() {
                    sum += v as f64;
                    sum_x += v as f64 * ix as f64;
                    sum_y += v as f64 * iy as f64;
                    signal += 1;
                }
            }
        }
        if sum <= 12.0 * sky_sd as f64 || signal <= 1 {
            return None;
        }
        let cx = (x as f64 + sum_x / sum - HALF as f64) as f32;
        let cy = (y as f64 + sum_y / sum - HALF as f64) as f32;
        Some(Aperture { px, x, y, radius, top, sky, sky_sd, cx, cy })
    }

    /// The aperture about the centre of the star that the pixel `(x, y)` belongs to. The scan meets a star at its upper edge, so
    /// the aperture moves onto the centroid of its own light until it stays where it is (the mean shift of Fukunaga & Hostetler
    /// 1975; `docs/detection.md`, References). A step is a pixel at least, so a star no wider than the largest aperture needs no
    /// more steps than that has pixels.
    fn of_star(lum: &[f32], width: usize, height: usize, x: usize, y: usize) -> Option<Aperture> {
        let mut star = Aperture::at(lum, width, height, x, y)?;
        for _ in 0..APERTURE_MAX {
            let (x, y) = (star.cx.round() as usize, star.cy.round() as usize);
            if (x, y) == (star.x, star.y) {
                break;
            }
            match Aperture::at(lum, width, height, x, y) {
                Some(next) => star = next,
                None => break,
            }
        }
        Some(star)
    }

    /// Flux, half-flux diameter and SNR of the light in the aperture.
    fn photometry(&self) -> (f32, f32, f32) {
        let r = self.radius;
        let (cx, cy) = (self.cx - self.x as f32 + HALF as f32, self.cy - self.y as f32 + HALF as f32);
        let (mut sum, mut sum_r) = (0.0f64, 0.0f64);
        for iy in HALF - r..=HALF + r {
            for ix in HALF - r..=HALF + r {
                let v = self.px[iy * SIDE + ix] - self.sky;
                if v > 0.0 && v.is_finite() {
                    let d = ((ix as f32 - cx).powi(2) + (iy as f32 - cy).powi(2)).sqrt();
                    sum += v as f64;
                    sum_r += v as f64 * d as f64;
                }
            }
        }
        let flux = sum as f32;
        let hfd = ((2.0 * sum_r / sum) as f32).max(0.8);
        let sky_var = std::f32::consts::PI * (r as f32).powi(2) * self.sky_sd * self.sky_sd;
        let snr = if flux >= 1.0 { flux / (flux + sky_var).sqrt() } else { 0.0 };
        (flux, hfd, snr)
    }
}

/// Claim the disc of radius `r` about a star. A pixel above `top`, the star's highest one and 3 sigma of the sky, is not its
/// light: it stays free, so that a faint star found first does not hide a bright neighbour.
#[allow(clippy::too_many_arguments)]
fn stamp(mask: &mut [u8], lum: &[f32], width: usize, height: usize, cx: f32, cy: f32, r: f32, top: f32) {
    let r = r.max(1.0);
    let ri = r.ceil() as i32;
    let cxi = cx.round() as i32;
    let cyi = cy.round() as i32;
    for dy in -ri..=ri {
        for dx in -ri..=ri {
            if ((dx * dx + dy * dy) as f32) <= r * r {
                let x = cxi + dx;
                let y = cyi + dy;
                if x >= 0 && y >= 0 && (x as usize) < width && (y as usize) < height {
                    let i = y as usize * width + x as usize;
                    if lum[i] > top {
                        continue;
                    }
                    mask[i] = 1;
                }
            }
        }
    }
}

/// Scan a rectangular region at a fixed detection level, appending accepted
/// stars and masking their disks. `bg`/`noise` are the reference background
/// and global noise for the hot-pixel cross test.
#[allow(clippy::too_many_arguments)]
fn scan_region(
    lum: &[f32],
    width: usize,
    height: usize,
    x0: usize,
    y0: usize,
    x1: usize,
    y1: usize,
    bg: f32,
    detection_level: f32,
    noise: f32,
    hfd_min: f32,
    mask: &mut [u8],
    out: &mut Vec<Star>,
    budget: usize,
) {
    let cross = 4.0 * noise;
    for y in y0.max(1)..y1.min(height.saturating_sub(1)) {
        for x in x0.max(1)..x1.min(width.saturating_sub(1)) {
            let i = y * width + x;
            if mask[i] != 0 {
                continue;
            }
            let v = lum[i] - bg;
            // an infinite pixel is no star's
            if v <= detection_level || v == f32::INFINITY {
                continue;
            }
            // ≥2 of 4 cross-neighbours above bg+4σ (hot-pixel rejection).
            let n = ((lum[i - 1] - bg > cross) as u32)
                + ((lum[i + 1] - bg > cross) as u32)
                + ((lum[i - width] - bg > cross) as u32)
                + ((lum[i + width] - bg > cross) as u32);
            if n < 2 {
                continue;
            }
            if let Some(star) = Aperture::of_star(lum, width, height, x, y) {
                let (cx, cy) = (star.cx, star.cy);
                let (flux, hfd, snr) = star.photometry();
                if hfd > hfd_min && hfd <= 30.0 && snr > 10.0 {
                    let mi = (cy.round() as i32).clamp(0, height as i32 - 1) as usize
                        * width
                        + (cx.round() as i32).clamp(0, width as i32 - 1) as usize;
                    if mask[mi] == 0 {
                        stamp(mask, lum, width, height, cx, cy, (3.0 * hfd).round(), star.top + 3.0 * star.sky_sd);
                        out.push(Star {
                            x: cx,
                            y: cy,
                            peak: star.top - star.sky,
                            flux,
                            hfd,
                            snr,
                        });
                        // Safety bound only — the star cap is applied AFTER a
                        // completed scan (flux sort + truncate). Returning at
                        // max_stars here truncated dense frames in row-major
                        // scan order: cocoon.fits came back as a horizontal
                        // stripe (all 500 stars at y < 1470 of 4176).
                        if out.len() >= budget {
                            return;
                        }
                    }
                }
            }
        }
    }
}

/// Adaptive multi-level detection on a plane in camera counts ([`ToCounts`]). Returns stars sorted brightest-first
/// (by flux), trimmed to `max_stars`.
///
/// `precomputed_bg_noise`: a caller that already computed
/// `background_and_noise(lum, width, height)` over this exact buffer (same
/// values, unmodified in between) may pass that pair here to skip the
/// second, identical computation. `None` recomputes it internally — the
/// only correct choice for any caller that cannot prove the pair is over
/// the same buffer at the same point (a prefiltered detection copy, an
/// in-place edit, or simply not having computed it already).
pub fn detect_stars_adaptive(
    lum: &[f32],
    width: usize,
    height: usize,
    max_stars: usize,
    hfd_min: f32,
    levels: DetectionLevels,
    precomputed_bg_noise: Option<(f32, f32)>,
) -> Vec<(DetectedStar, f32)> {
    if width < 8 || height < 8 {
        return Vec::new();
    }
    // The levels are budgeted for 8 stars at least; the list is cut to the count asked for.
    let asked = max_stars;
    let max_stars = max_stars.max(8);
    // Per-scan safety bound: well above any real frame's star count at the
    // ladder levels, only there to bound memory on pathological input.
    let scan_budget = max_stars.saturating_mul(64).max(8192);
    let (bg, noise) =
        precomputed_bg_noise.unwrap_or_else(|| background_and_noise(lum, width, height, 0.0));
    // `scan_region` compares `lum[i] - bg` against its level, so both
    // arms below are ABOVE-background levels: `k·noise` here is the
    // absolute level `bg + k·noise`. No saturation clip is needed on the
    // noise-relative arm — a few-σ level can never land above the
    // saturation ceiling the way a rank-derived one can.
    let (star_level, star_level2) = match levels {
        DetectionLevels::RankBudget => star_levels(lum, width, bg, noise, max_stars),
        DetectionLevels::NoiseRelative { k1, k2 } => (k1 * noise, k2 * noise),
        DetectionLevels::Absolute {
            above_bg_1,
            above_bg_2,
        } => (above_bg_1, above_bg_2),
    };
    // Both caller-chosen variants run the two requested arms and stop.
    let caller_levels = !matches!(levels, DetectionLevels::RankBudget);

    let mut mask = vec![0u8; width * height];
    let mut stars: Vec<Star> = Vec::new();

    // retries 4 → 1, stop once we have enough or the ladder is exhausted.
    // A caller-chosen level stops after the two arms it asked for (4 and 3):
    // the fixed `30·noise` arm and the per-tile adaptive pass exist to keep
    // descending until `max_stars` is reached, which would refill the
    // population regardless of the threshold the caller asked for.
    let deepest = if caller_levels { 3i32 } else { 1i32 };
    let mut retries = 4i32;
    while retries >= deepest && stars.len() < max_stars {
        match retries {
            4 => {
                // The `> 30·noise` guard is the rank-budget ladder's own:
                // a budget level that low means the budget already reaches
                // the noise, and arm 2's fixed level covers it. A
                // caller-chosen level is never skipped.
                if star_level > 30.0 * noise || caller_levels {
                    scan_region(
                        lum, width, height, 0, 0, width, height, bg, star_level,
                        noise, hfd_min, &mut mask, &mut stars, scan_budget,
                    );
                }
            }
            3 => {
                if star_level2 > 30.0 * noise || caller_levels {
                    scan_region(
                        lum, width, height, 0, 0, width, height, bg,
                        star_level2, noise, hfd_min, &mut mask, &mut stars,
                        scan_budget,
                    );
                }
            }
            2 => {
                scan_region(
                    lum, width, height, 0, 0, width, height, bg,
                    30.0 * noise, noise, hfd_min, &mut mask, &mut stars,
                    scan_budget,
                );
            }
            _ => {
                // retry 1: per-tile adaptive (12 columns on the long axis).
                let raster = 12usize;
                let (nx, ny) = if width >= height {
                    (raster, (raster * height / width).max(1))
                } else {
                    ((raster * width / height).max(1), raster)
                };
                let tw = width.div_ceil(nx);
                let th = height.div_ceil(ny);
                for ty in 0..ny {
                    for tx in 0..nx {
                        let x0 = tx * tw;
                        let y0 = ty * th;
                        let x1 = (x0 + tw).min(width);
                        let y1 = (y0 + th).min(height);
                        if x1 <= x0 || y1 <= y0 {
                            continue;
                        }
                        // Local bg/noise from a strided tile sample.
                        let mut samp: Vec<f32> = Vec::new();
                        let sstep = (((x1 - x0).max(y1 - y0)) / 64).max(1);
                        let mut yy = y0;
                        while yy < y1 {
                            let mut xx = x0;
                            while xx < x1 {
                                let v = lum[yy * width + xx];
                                if v.is_finite() {
                                    samp.push(v);
                                }
                                xx += sstep;
                            }
                            yy += sstep;
                        }
                        let (lbg, lnoise) = local_bg_noise(&samp);
                        scan_region(
                            lum, width, height, x0, y0, x1, y1, lbg,
                            7.0 * lnoise, lnoise.max(noise), hfd_min, &mut mask,
                            &mut stars, scan_budget,
                        );
                    }
                }
            }
        }
        retries -= 1;
    }

    // Brightest-first; trim to max_stars.
    stars.sort_by(|a, b| {
        b.flux.partial_cmp(&a.flux).unwrap_or(std::cmp::Ordering::Equal)
    });
    stars.truncate(asked);

    // Shape, for every survivor. The fast path used to leave
    // `eccentricity` at zero, which made a trail indistinguishable from a star
    // to everything downstream — a plate solver would happily build quads out
    // of streak fragments and "solve" a wind-shaken frame at a wildly wrong
    // scale. Measured on a 26 MP frame this costs a fraction of a millisecond
    // for 600 stars: one pass over an 11×11 stamp each.
    let bg_at = |_x: usize, _y: usize| bg;
    let threshold = 3.0 * noise;
    stars
        .into_iter()
        .map(|s| {
            let cx_i = s.x.round() as i32;
            let cy_i = s.y.round() as i32;
            // The stamp has to be bigger than the thing it measures: a window
            // narrower than the star sees only its core and reports it round.
            // Scale with the detected size (HFD), clamped so a hot pixel still
            // gets a usable window and a bloated blob does not cost a scan of
            // the frame.
            let want = ((2.0 * s.hfd).ceil() as i32).clamp(STAMP_RADIUS_MIN, STAMP_RADIUS_MAX);
            let stamp_r = want
                .min(cx_i)
                .min(cy_i)
                .min(width as i32 - 1 - cx_i)
                .min(height as i32 - 1 - cy_i)
                .max(0);
            let eccentricity = if stamp_r >= 2 {
                crate::analysis::detection::shape_from_moments(
                    lum, width, cx_i, cy_i, stamp_r, threshold, &bg_at,
                )
            } else {
                0.0
            };
            (
                DetectedStar {
                    x: s.x,
                    y: s.y,
                    peak: s.peak,
                    flux: s.flux,
                    eccentricity,
                },
                s.snr,
            )
        })
        .collect()
}

/// Half-width bounds of the stamp the shape moments are measured over. The
/// window follows the star's own size (2 × HFD) between these.
const STAMP_RADIUS_MIN: i32 = 4;
const STAMP_RADIUS_MAX: i32 = 24;

#[cfg(test)]
mod tests {
    use super::*;

    /// A synthetic frame of five stars: one whose square of pixels reaches past the corner (12, 12), two of different widths
    /// (sigma 1.6 at 80, 60 and 3.2 at 160, 60), a clipped one (240, 60) and one with a NaN pixel in its wing (80, 160).
    fn hfd_pin_fixture() -> (Vec<f32>, usize, usize) {
        let width = 300usize;
        let height = 220usize;
        let mut data = vec![300.0_f32; width * height];

        add_star(&mut data, width, 12.0, 12.0, 6000.0, 1.6);
        add_star(&mut data, width, 80.0, 60.0, 5000.0, 1.6);
        add_star(&mut data, width, 160.0, 60.0, 5000.0, 3.2);
        add_star(&mut data, width, 240.0, 60.0, 200000.0, 2.0);
        add_star(&mut data, width, 80.0, 160.0, 5000.0, 1.6);
        data[165 * width + 85] = f32::NAN;

        let mut rng = 24601u64;
        for v in data.iter_mut() {
            if v.is_nan() {
                continue;
            }
            rng = rng.wrapping_mul(6364136223846793005).wrapping_add(1);
            *v += ((rng >> 40) as f32 / (1u64 << 24) as f32 - 0.5) * 6.0;
        }
        for v in data.iter_mut() {
            if !v.is_nan() && *v > 60000.0 {
                *v = 60000.0;
            }
        }
        (data, width, height)
    }

    /// Whichever of its pixels a star is found by, it is measured about its own centre: the same centre, flux, peak and size.
    #[test]
    fn a_star_is_the_same_from_every_pixel_of_it() {
        let (data, width, height) = hfd_pin_fixture();
        // the light of the star in the image, and the radius of its light above 30 sigma of the sky
        let stars = [(12, 12, 6000.0, 1.6, 4), (80, 60, 5000.0, 1.6, 4), (160, 60, 5000.0, 3.2, 9), (240, 60, 200_000.0, 2.0, 7), (80, 160, 5000.0, 1.6, 4)];
        for (x, y, amplitude, sigma, reach) in stars {
            let centre = Aperture::of_star(&data, width, height, x, y).expect("a star");
            assert!((centre.cx - x as f32).hypot(centre.cy - y as f32) < 0.03, "({x}, {y}): {} {}", centre.cx, centre.cy);
            let (flux, hfd, _) = centre.photometry();
            if amplitude < 60_000.0 {
                let light = 2.0 * std::f32::consts::PI * sigma * sigma * amplitude;
                assert!((0.9..1.02).contains(&(flux / light)), "({x}, {y}): flux {flux} of {light}");
                assert!((hfd / (2.3548 * sigma) - 1.0).abs() < 0.12, "({x}, {y}): HFD {hfd}, sigma {sigma}");
                assert!((centre.top - centre.sky - amplitude).abs() < 10.0, "({x}, {y}): peak {}", centre.top - centre.sky);
            }
            for sy in y - reach..=y + reach {
                for sx in x - reach..=x + reach {
                    if sx.abs_diff(x).pow(2) + sy.abs_diff(y).pow(2) > reach * reach {
                        continue;
                    }
                    let star = Aperture::of_star(&data, width, height, sx, sy).unwrap_or_else(|| panic!("({x}, {y}) from ({sx}, {sy})"));
                    assert_eq!((star.cx, star.cy, star.photometry()), (centre.cx, centre.cy, centre.photometry()), "({x}, {y}) from ({sx}, {sy})");
                }
            }
        }
    }

    /// The rings hold every pixel of the square no farther than its half side once, by distance.
    #[test]
    fn the_rings_are_the_pixels_by_distance() {
        let mut seen = [false; SIDE * SIDE];
        for k in 0..=HALF {
            for &i in &RINGS[RING_START[k]..RING_START[k + 1]] {
                let d = ((i as usize % SIDE) as f64 - HALF as f64).hypot((i as usize / SIDE) as f64 - HALF as f64);
                assert!(d <= k as f64 && (k == 0 || d > k as f64 - 1.0), "ring {k}, distance {d}");
                assert!(!std::mem::replace(&mut seen[i as usize], true));
            }
        }
        assert_eq!(seen.iter().filter(|&&s| s).count(), (0..SIDE * SIDE).filter(|i| (i % SIDE).abs_diff(HALF).pow(2) + (i / SIDE).abs_diff(HALF).pow(2) <= HALF * HALF).count());
    }

    /// A flat sky with a little noise.
    fn sky(width: usize, height: usize) -> Vec<f32> {
        let mut rng = 142u64;
        (0..width * height)
            .map(|_| {
                rng = rng.wrapping_mul(6364136223846793005).wrapping_add(1);
                1000.0 + ((rng >> 40) as f32 / (1u64 << 24) as f32 - 0.5) * 20.0
            })
            .collect()
    }

    fn detect(data: &[f32], width: usize) -> Vec<DetectedStar> {
        let stars = detect_stars_adaptive(data, width, data.len() / width, 600, 0.8, DetectionLevels::RankBudget, None);
        stars.into_iter().map(|s| s.0).collect()
    }

    /// In a sparse frame the levels lie far under a bright star's peak, so the scan meets it far out in its wing. It still leads
    /// the list, with its light and at its place, sharp or wide, clipped or not.
    #[test]
    fn a_sparse_field_is_listed_by_light() {
        let width = 600;
        for sigma in [1.0f32, 1.5, 2.5, 4.0] {
            let mut data = sky(width, 480);
            let mut truth = Vec::new();
            for k in 0..20 {
                let (x, y) = (60.3 + (k % 5) as f32 * 120.2, 60.7 + (k / 5) as f32 * 120.1);
                let amplitude = 400.0 * 1.45f32.powi((k * 7) % 20);
                add_star(&mut data, width, x, y, amplitude, sigma);
                truth.push((x, y, amplitude));
            }
            data.iter_mut().for_each(|v| *v = v.min(65535.0));
            truth.sort_by(|a, b| b.2.total_cmp(&a.2));
            let stars = detect(&data, width);
            assert_eq!(stars.len(), truth.len(), "sigma {sigma}");
            for (i, (star, &(x, y, amplitude))) in stars.iter().zip(&truth).enumerate() {
                assert!((star.x - x).hypot(star.y - y) < 0.15, "sigma {sigma}, star {i}: {} {} for {x} {y}", star.x, star.y);
                let share = star.flux / (2.0 * std::f32::consts::PI * sigma * sigma * amplitude);
                assert!(amplitude > 60_000.0 || (0.8..1.03).contains(&share), "sigma {sigma}, star {i}: {share} of its light");
            }
        }
    }

    /// Two stars side by side are two stars, at their places, whichever the scan meets first.
    #[test]
    fn a_pair_is_two_stars() {
        let width = 400;
        for (dx, dy) in [(0.0, -10.0), (0.0, 10.0), (10.0, 0.0), (7.0, -7.0)] {
            for ratio in [1.0, 5.0, 20.0] {
                let mut data = sky(width, 100);
                for (k, amplitude) in [3000.0, 10_000.0, 40_000.0].into_iter().enumerate() {
                    add_star(&mut data, width, 60.0 + k as f32 * 130.0, 50.0, amplitude, 1.2);
                    add_star(&mut data, width, 60.0 + k as f32 * 130.0 + dx, 50.0 + dy, amplitude / ratio, 1.2);
                }
                let stars = detect(&data, width);
                for k in 0..3 {
                    for (x, y) in [(60.0 + k as f32 * 130.0, 50.0), (60.0 + k as f32 * 130.0 + dx, 50.0 + dy)] {
                        let near = stars.iter().filter(|s| (s.x - x).hypot(s.y - y) < 0.5).count();
                        assert_eq!(near, 1, "a companion at {dx} {dy}, 1/{ratio}, pair {k}: the star at {x} {y}");
                    }
                }
            }
        }
    }

    /// A trailed star that the largest aperture holds is one detection, at its middle.
    #[test]
    fn a_trail_is_one_detection_at_its_middle() {
        let width = 400;
        for (ux, uy) in [(1.0f32, 0.0f32), (0.0, 1.0), (0.8, 0.6)] {
            let mut data = sky(width, 100);
            for k in 0..3 {
                for t in -10..=10 {
                    let amplitude = [300.0, 1500.0, 6000.0][k as usize];
                    add_star(&mut data, width, 60.0 + k as f32 * 130.0 + t as f32 * ux, 50.0 + t as f32 * uy, amplitude, 1.3);
                }
            }
            let stars = detect(&data, width);
            assert_eq!(stars.len(), 3, "along {ux} {uy}");
            for s in &stars {
                let off = (0..3).map(|k| (s.x - 60.0 - k as f32 * 130.0).hypot(s.y - 50.0)).fold(f32::MAX, f32::min);
                assert!(off < 1.5 && s.eccentricity > 0.8, "along {ux} {uy}: {off} px off the middle, eccentricity {}", s.eccentricity);
            }
        }
    }

    /// D11 RED/GREEN oracle: `background_and_noise` and `star_levels`
    /// recorded from the pre-Task-4 (sequential-histogram) code on
    /// [`hfd_pin_fixture`]. The counts must stay integer-exact under the
    /// parallel per-row histogram + reduce.
    #[test]
    fn histograms_match_pre_task4_recording() {
        let (data, width, height) = hfd_pin_fixture();
        let bgn = background_and_noise(&data, width, height, 0.0);
        assert_eq!(
            bgn,
            (299.0, 2.0045419),
            "background_and_noise diverged from the pre-Task-4 recording"
        );
        let sl = star_levels(&data, width, bgn.0, bgn.1, 24);
        assert_eq!(
            sl,
            (3385.0, 148.0),
            "star_levels diverged from the pre-Task-4 recording"
        );
    }

    fn add_star(data: &mut [f32], width: usize, x: f32, y: f32, amp: f32, sigma: f32) {
        let height = data.len() / width;
        let r = (4.0 * sigma).ceil() as i32;
        let inv = 1.0 / (2.0 * sigma * sigma);
        for dy in -r..=r {
            for dx in -r..=r {
                let px = x as i32 + dx;
                let py = y as i32 + dy;
                if px >= 1 && (px as usize) < width - 1 && py >= 1 && (py as usize) < height - 1 {
                    let ddx = px as f32 - x;
                    let ddy = py as f32 - y;
                    data[py as usize * width + px as usize] +=
                        amp * (-(ddx * ddx + ddy * ddy) * inv).exp();
                }
            }
        }
    }

    /// The max_stars cap must select the BRIGHTEST stars frame-wide, not the
    /// first ones in scan order. Regression: on dense frames the row-major
    /// scan filled the cap from the top of the image and returned — the fast
    /// detector only ever saw a horizontal stripe (cocoon.fits: all 500
    /// stars at y < 1470 of 4176, 3% overlap with the slow path's top-100).
    #[test]
    fn cap_keeps_brightest_not_first_in_scan_order() {
        // Dense-frame regression (cocoon.fits): one bright wide halo eats the
        // brightest-pixel budget the ladder levels derive from, the working
        // level drops below hundreds of ordinary stars, and the row-major
        // scan fills the max_stars cap from the TOP of the frame and returns
        // — the fast detector only ever saw a horizontal stripe (all 500
        // cocoon stars at y < 1470 of 4176; 3% overlap with the slow path's
        // top-100). The cap must keep the brightest stars frame-wide.
        let width = 512;
        let height = 512;
        let mut data = vec![100.0_f32; width * height];
        // Wide bright halo: keeps levels 1-2 high (they only ever see it).
        add_star(&mut data, width, 256.0, 40.0, 30000.0, 12.0);
        // 10×18 grid of EQUAL ordinary stars over the whole frame — far more
        // than max_stars, all admitted by the same ladder level.
        for gy in 0..18 {
            for gx in 0..10 {
                add_star(
                    &mut data, width,
                    30.0 + gx as f32 * 48.0,
                    85.0 + gy as f32 * 21.0,
                    6000.0,
                    1.6,
                );
            }
        }
        // A row of clearly BRIGHTER stars at the very bottom — scanned last,
        // below the halo-driven levels 1-2, above the ordinary grid.
        for gx in 0..8 {
            add_star(&mut data, width, 50.0 + gx as f32 * 56.0, 486.0, 12000.0, 1.6);
        }
        // Deterministic mild noise so levels are sane.
        let mut rng = 12345u64;
        for v in data.iter_mut() {
            rng = rng.wrapping_mul(6364136223846793005).wrapping_add(1);
            *v += ((rng >> 40) as f32 / (1u64 << 24) as f32 - 0.5) * 6.0;
        }

        let max_stars = 24;
        let stars = detect_stars_adaptive(
            &data,
            width,
            height,
            max_stars,
            1.0,
            DetectionLevels::RankBudget,
            None,
        );
        assert!(stars.len() >= 16, "expected detections, got {}", stars.len());
        let bright_bottom = stars.iter().filter(|(s, _)| s.y > 470.0).count();
        assert!(
            bright_bottom >= 6,
            "scan-order bias: only {}/8 of the brightest (bottom-row) stars made the cap; got {} stars, y range [{:.0},{:.0}]",
            bright_bottom,
            stars.len(),
            stars.iter().map(|(s, _)| s.y).fold(f32::MAX, f32::min),
            stars.iter().map(|(s, _)| s.y).fold(f32::MIN, f32::max),
        );
    }

    /// The caller-chosen levels must actually decide the population: at
    /// `5σ`/`2.5σ` both the bright and the faint half of a synthetic field
    /// are found; at `20σ`/`10σ` the faint half sits below both levels and
    /// only the bright half survives. `RankBudget` with a budget larger
    /// than the field reproduces the deep answer, which is exactly the
    /// sky-blind behaviour `NoiseRelative` exists to replace.
    #[test]
    fn noise_relative_levels_decide_the_population() {
        let (width, height) = (512usize, 512usize);
        let mut data = vec![1000.0_f32; width * height];
        // 20×20 grid: alternate bright (peak 300) and faint (peak 60)
        // stars, 200 of each, well clear of the borders.
        let mut bright = 0;
        let mut faint = 0;
        for gy in 0..20 {
            for gx in 0..20 {
                let x = 16.0 + gx as f32 * 24.0;
                let y = 16.0 + gy as f32 * 24.0;
                if (gx + gy) % 2 == 0 {
                    add_star(&mut data, width, x, y, 300.0, 1.6);
                    bright += 1;
                } else {
                    add_star(&mut data, width, x, y, 60.0, 1.6);
                    faint += 1;
                }
            }
        }
        assert_eq!((bright, faint), (200, 200));
        // Deterministic Gaussian-ish noise, σ = 8 ADU (sum of 4 uniforms,
        // whose own σ is 1/√12 per term). σ has to leave the FAINT half
        // above the detector's OWN accept gate (`snr > 10` on the aperture
        // flux) — at σ = 20 a peak-60 star scores ≈ 6 and never survives
        // any level, so the fixture would test the gate, not the levels.
        const NOISE: f32 = 8.0;
        let mut rng = 987_654_321u64;
        for v in data.iter_mut() {
            let mut acc = 0.0f32;
            for _ in 0..4 {
                rng = rng.wrapping_mul(6364136223846793005).wrapping_add(1);
                acc += (rng >> 40) as f32 / (1u64 << 24) as f32 - 0.5;
            }
            *v += acc * NOISE / (1.0 / 12.0f32 * 4.0).sqrt();
        }

        let max_stars = 24576;
        let deep = detect_stars_adaptive(
            &data,
            width,
            height,
            max_stars,
            1.0,
            DetectionLevels::NoiseRelative { k1: 5.0, k2: 2.5 },
            None,
        );
        assert!(
            deep.len() >= 380,
            "5σ/2.5σ should reach the faint half: {}",
            deep.len()
        );

        let shallow = detect_stars_adaptive(
            &data,
            width,
            height,
            max_stars,
            1.0,
            DetectionLevels::NoiseRelative { k1: 20.0, k2: 10.0 },
            None,
        );
        assert!(
            shallow.len() <= 220,
            "20σ/10σ is above the faint half's peak: {}",
            shallow.len()
        );
        assert!(
            shallow.len() >= 150,
            "20σ/10σ must still find the bright half: {}",
            shallow.len()
        );

        // `Absolute` takes the caller's two levels verbatim, in ADU above
        // background — nothing is multiplied by the detector's own noise.
        // 200/100 sits between the faint half's peak (60) and the bright
        // half's (300); 40/20 is under both.
        let bright_only = detect_stars_adaptive(
            &data,
            width,
            height,
            max_stars,
            1.0,
            DetectionLevels::Absolute {
                above_bg_1: 200.0,
                above_bg_2: 100.0,
            },
            None,
        );
        assert!(
            bright_only.len() <= 220 && bright_only.len() >= 150,
            "an absolute 200/100 level keeps the bright half only: {}",
            bright_only.len()
        );
        let both = detect_stars_adaptive(
            &data,
            width,
            height,
            max_stars,
            1.0,
            DetectionLevels::Absolute {
                above_bg_1: 40.0,
                above_bg_2: 20.0,
            },
            None,
        );
        assert!(
            both.len() >= 380,
            "an absolute 40/20 level reaches the faint half: {}",
            both.len()
        );
        // And with NOISE = 8 the two spellings agree: `Absolute{5σ, 2.5σ}`
        // is exactly what `NoiseRelative{5, 2.5}` computes for itself.
        assert_eq!(
            deep.len(),
            detect_stars_adaptive(
                &data,
                width,
                height,
                max_stars,
                1.0,
                DetectionLevels::Absolute {
                    above_bg_1: 5.0 * NOISE,
                    above_bg_2: 2.5 * NOISE,
                },
                None,
            )
            .len(),
            "absolute k·σ must reproduce the noise-relative answer"
        );

        // The rank budget is blind to the caller's threshold: a budget
        // larger than the whole field puts both its levels at the noise
        // floor and the ladder's deeper arms run anyway, so it lands near
        // the DEEP answer no matter what threshold a caller wanted (331 of
        // 400 as measured — the per-tile arm's own local-noise estimate is
        // inflated inside the star-dense tiles, which costs the rest).
        let budget = detect_stars_adaptive(
            &data,
            width,
            height,
            max_stars,
            1.0,
            DetectionLevels::RankBudget,
            None,
        );
        assert!(
            budget.len() >= 300 && budget.len() > shallow.len(),
            "the budget ladder descends past the faint half regardless of any \
             threshold: {} (shallow {})",
            budget.len(),
            shallow.len()
        );
    }

    /// A caller-supplied `(bg, noise)` pair, computed the same way over the
    /// same buffer, must reproduce exactly what the detector computes for
    /// itself when passed `None` — the whole point of D3 (skip the caller's
    /// duplicate `background_and_noise` call) is that this substitution is
    /// invisible in the output.
    #[test]
    fn precomputed_bg_noise_matches_internal_computation() {
        let (width, height) = (256usize, 256usize);
        let mut data = vec![500.0_f32; width * height];
        // A real-shaped field: a grid of stars over flat sky, same fixture
        // style as the tests above.
        for gy in 0..8 {
            for gx in 0..8 {
                let x = 16.0 + gx as f32 * 30.0;
                let y = 16.0 + gy as f32 * 30.0;
                add_star(&mut data, width, x, y, 4000.0, 1.8);
            }
        }
        let mut rng = 42u64;
        for v in data.iter_mut() {
            rng = rng.wrapping_mul(6364136223846793005).wrapping_add(1);
            *v += ((rng >> 40) as f32 / (1u64 << 24) as f32 - 0.5) * 10.0;
        }

        let max_stars = 128;
        let with_none = detect_stars_adaptive(
            &data,
            width,
            height,
            max_stars,
            1.0,
            DetectionLevels::RankBudget,
            None,
        );
        let bg_noise = background_and_noise(&data, width, height, 0.0);
        let with_precomputed = detect_stars_adaptive(
            &data,
            width,
            height,
            max_stars,
            1.0,
            DetectionLevels::RankBudget,
            Some(bg_noise),
        );

        assert!(!with_none.is_empty(), "fixture should detect stars");

        // `DetectedStar` derives neither `PartialEq` nor `Debug`; compare
        // its fields (plus the paired SNR) as plain tuples instead of
        // widening the struct's derives just for this test.
        let flatten =
            |v: &[(DetectedStar, f32)]| -> Vec<(f32, f32, f32, f32, f32, f32)> {
                v.iter()
                    .map(|(s, snr)| {
                        (s.x, s.y, s.peak, s.flux, s.eccentricity, *snr)
                    })
                    .collect()
            };
        assert_eq!(
            flatten(&with_none),
            flatten(&with_precomputed),
            "a caller-supplied (bg, noise) pair must reproduce the internally \
             computed one exactly"
        );
    }
}
