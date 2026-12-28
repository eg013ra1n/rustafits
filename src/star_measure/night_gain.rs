//! Measure a camera's gain from the raw frames of one night, for cameras whose files state none.
//!
//! No bias, dark or flat is needed. Photon noise grows with the level: over the background of raw frames a pixel's variance
//! is `c + level / g`, with the gain `g` in electrons per ADU of the file. The bias offset, the read noise and the dark
//! signal all sit in the constant `c`; the slope alone gives the gain. The frames of a night give the range of levels the
//! line needs.
//!
//! A pair of consecutive frames ([`pair_cells`]) is read in 64 px cells:
//!
//! 1. Stars are masked, with a margin around them.
//! 2. The level is the mean of the other pixels over the two frames. A pixel's variance is linear in its level, so
//!    the average variance of a cell belongs to its average level. The median lies below that where faint stars crowd, and
//!    makes the gain too low.
//! 3. The variance is that of the change from frame to frame, in which the fixed pattern of the pixels cancels. It cancels only
//!    between frames of one level, so the second is scaled to the first: at dawn the sky can triple in between. The light of
//!    the stars too faint for the mask does not cancel in it when the frames are dithered. It is spread over a star's width,
//!    while the noise is each pixel's own, so the change is taken by its second difference across and down, over 3 × 3
//!    pixels (Immerkær 1996). That also removes a gradient or a change of the sky.
//! 4. A cell with a clipped pixel outside the mask is left out, so an overexposed twilight frame drops out whole.
//!
//! [`cells_gain`] puts one line through the cells of all pairs. The offset, the read noise and the dark signal are the
//! camera's, the same in every pair, so the pairs share the constant too: what they differ in is the level, and that is what
//! the line is drawn from.
//!
//! Compared with photon transfer on flats over 312 nights of 9 cameras, it gave 0.99 of that gain in the median, and was
//! within 20 % on 307 nights. Of runs of two pairs 97 in 100 were, of single pairs 90.
//!
//! **Limits.** The line needs a range of levels. A few pairs under one steady sky give a rougher gain: eight frames of an
//! ATR2600M in a row read a third too high, a night of the same camera 1 %. Where the levels span a couple of electrons (Hα
//! at a dark site) the pattern of the camera's offset passes for light, and the gain came out twice too high. With a colour
//! camera at a short focal length a star is about one green site wide, and its light passes for noise. Two frames hours
//! apart, one of night and one of dawn, are no pair: so close to the offset the scale is not that of the light.
//!
//! Use the frames of one night and one camera setting: a camera's gain can change with nothing in the header to say so.
//!
//! # References
//!
//! - Janesick, J. R. (2007). *Photon Transfer: DN → λ*. SPIE Press.
//! - Immerkær, J. (1996). Fast noise variance estimation. *Computer Vision and Image Understanding*, 64(2), 300–302.
//!   doi:10.1006/cviu.1996.0060. (The second difference across and down.)
//! - Foi, A., Trimeche, M., Katkovnik, V., & Egiazarian, K. (2008). Practical Poissonian-Gaussian noise modeling and
//!   fitting for single-image raw-data. *IEEE Transactions on Image Processing*, 17(10), 1737–1754. (The gain from the
//!   image itself, with an unknown pedestal in the constant term.)
//! - The SHOBS-P project's public issue 104 (idea of M. Fitzgerald): a night's frames, differences of consecutive ones and a
//!   star mask. Only the issue's text was read, none of its code.

use std::borrow::Cow;
use std::convert::Infallible;
use std::sync::Arc;

use rayon::prelude::*;

use super::domain::covered_pixels;
use super::fit::window::median;
use super::gain::{line_gain, CellStars, CELL_PX, DIFF_CLIP_SIGMA, MAD_TO_SIGMA, MIN_DIFFS};
use super::raw::{RawFrame, RawPlanes};
use super::Domain;
use crate::processing::cfa::green_phase;

/// The version of the figure: a change that moves it raises this, and a host measures its nights again. 2: a cell's noise
/// without the starlight that a dither leaves, and its mean level (Athenaeum issue #152).
pub const NIGHT_GAIN_VERSION: u32 = 2;

/// One background cell of a pair: its mean level and its pixel variance, in the file's ADU.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PairCell {
    pub level: f64,
    pub variance: f64,
}

/// The background cells of two consecutive raw frames of one camera setting. Empty when they are not two raw frames
/// ([`Domain::RawAdu`], one plane or a mosaic, whose green sites are read) of one size and one pattern, or one of them was
/// aligned by another program.
pub fn pair_cells(a: &RawFrame, b: &RawFrame, pool: Option<&Arc<rayon::ThreadPool>>) -> Vec<PairCell> {
    let (Some((pa, w, h)), Some((pb, wb, hb))) = (raw_plane(a), raw_plane(b)) else {
        return Vec::new();
    };
    if (w, h) != (wb, hb) || pattern(a) != pattern(b) {
        return Vec::new();
    }
    let run = || {
        let (clip_a, clip_b) = (clipped_level(&pa), clipped_level(&pb));
        let (cw, ch) = (w / CELL_PX, h / CELL_PX);
        (0..cw * ch)
            .into_par_iter()
            .map_init(Buffers::default, |buffers, c| {
                let (x0, y0) = ((c % cw) * CELL_PX, (c / cw) * CELL_PX);
                cell(&pa, &pb, w, h, x0, y0, clip_a, clip_b, buffers)
            })
            .flatten()
            .collect()
    };
    match pool {
        Some(p) => p.install(run),
        None => run(),
    }
}

/// The gain in e⁻ per ADU of the files from the cells of the night's pairs; `None` when there are too few cells or the
/// variance does not grow with the level, or when they all stand at one level.
pub fn cells_gain(cells: &[PairCell]) -> Option<f64> {
    line_gain(cells.iter().map(|c| (c.level, c.variance)).collect())
}

fn pattern(frame: &RawFrame) -> Option<crate::BayerPattern> {
    match &frame.planes {
        RawPlanes::Cfa { pattern, .. } => Some(*pattern),
        _ => None,
    }
}

/// The plane the cells are read on: a mono frame's, a mosaic's green sites; `None` for any other frame. A mono frame with
/// an empty border ([`covered_pixels`]) was aligned by another program, and interpolation took part of its noise.
fn raw_plane(frame: &RawFrame) -> Option<(Cow<'_, [f32]>, usize, usize)> {
    if !matches!(frame.domain, Domain::RawAdu { .. }) {
        return None;
    }
    match &frame.planes {
        RawPlanes::Mono(v) => {
            let covered = covered_pixels(1, frame.w, frame.h, |_| Ok::<_, Infallible>(Cow::Borrowed(&v[..])));
            matches!(covered, Ok(None)).then(|| (Cow::Borrowed(&v[..]), frame.w, frame.h))
        }
        RawPlanes::Cfa { mosaic, pattern } => {
            let (phase, w, h) = green_phase(mosaic, frame.w, frame.h, *pattern);
            Some((Cow::Owned(phase), w, h))
        }
        RawPlanes::Rgb(_) => None,
    }
}

/// The maximum of the plane's finite pixels when two or more sit at it, else infinite: nothing is clipped.
fn clipped_level(plane: &[f32]) -> f32 {
    let (max, ties) = plane
        .par_iter()
        .filter(|v| v.is_finite())
        .fold(|| (f32::NEG_INFINITY, 0usize), |acc, &v| join(acc, (v, 1)))
        .reduce(|| (f32::NEG_INFINITY, 0), join);
    if ties >= 2 {
        max
    } else {
        f32::INFINITY
    }
}

fn join(a: (f32, usize), b: (f32, usize)) -> (f32, usize) {
    if a.0 == b.0 {
        (a.0, a.1 + b.1)
    } else if a.0 > b.0 {
        a
    } else {
        b
    }
}

/// A worker's scratch space, over a cell and its margin.
#[derive(Default)]
struct Buffers {
    stars: CellStars,
    values: Vec<f64>,
    change: Vec<f64>,
    across: Vec<f64>,
    diffs: Vec<f64>,
}

#[allow(clippy::too_many_arguments)]
fn cell(
    a: &[f32],
    b: &[f32],
    w: usize,
    h: usize,
    x0: usize,
    y0: usize,
    clip_a: f32,
    clip_b: f32,
    buf: &mut Buffers,
) -> Option<PairCell> {
    buf.stars.find(w, h, x0, y0, |i| 0.5 * (f64::from(a[i]) + f64::from(b[i])));

    // the level of either frame off the stars
    let (mut sum_a, mut sum_b, mut n) = (0.0, 0.0, 0usize);
    for y in 0..CELL_PX {
        let r = (y0 + y) * w + x0;
        for x in (0..CELL_PX).filter(|x| !buf.stars.star[y * CELL_PX + x]) {
            let (va, vb) = (a[r + x], b[r + x]);
            if va >= clip_a || vb >= clip_b {
                return None;
            }
            sum_a += f64::from(va);
            sum_b += f64::from(vb);
            n += 1;
        }
    }
    let (level_a, level_b) = (sum_a / n as f64, sum_b / n as f64);
    let scale = if level_a > 0.0 && level_b > 0.0 { level_a / level_b } else { 1.0 };
    // the change from frame to frame, the second at the level of the first, NaN at a star
    buf.change.clear();
    for y in 0..CELL_PX {
        let r = (y0 + y) * w + x0;
        buf.change.extend((0..CELL_PX).map(|x| {
            if buf.stars.star[y * CELL_PX + x] {
                f64::NAN
            } else {
                f64::from(a[r + x]) - scale * f64::from(b[r + x])
            }
        }));
    }
    // the change's second difference, across and then down
    buf.across.clear();
    for row in buf.change.chunks_exact(CELL_PX) {
        buf.across.extend(row.windows(3).map(|v| v[0] - 2.0 * v[1] + v[2]));
    }
    buf.diffs.clear();
    let (first, second) = (&buf.across[..], &buf.across[CELL_PX - 2..]);
    let down = first.iter().zip(second).zip(&second[CELL_PX - 2..]).map(|((a, b), c)| a - 2.0 * b + c);
    buf.diffs.extend(down.filter(|d| d.is_finite()));
    if buf.diffs.len() < MIN_DIFFS {
        return None;
    }
    buf.values.clone_from(&buf.diffs);
    let mid = median(&mut buf.values);
    buf.values.iter_mut().for_each(|v| *v = (*v - mid).abs());
    let reach = DIFF_CLIP_SIGMA * MAD_TO_SIGMA * median(&mut buf.values);
    let (mut sum, mut n) = (0.0, 0usize);
    for d in buf.diffs.iter().map(|d| d - mid).filter(|d| d.abs() <= reach) {
        sum += d * d;
        n += 1;
    }
    // the change holds the first frame's variance and `scale²` of the second's, so it stands at their levels' mean of those
    // weights; the squares of the second difference's nine weights sum to 36
    let weight = 1.0 + scale * scale;
    let level = (level_a + scale * scale * level_b) / weight;
    let variance = sum / n as f64 / (36.0 * weight);
    (variance > 0.0 && level.is_finite()).then_some(PairCell { level, variance })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geometry::ransac::SplitMix64;
    use crate::BayerPattern;

    const N: usize = 1024;
    const GAIN: f64 = 0.25;
    const OFFSET: f64 = 500.0;

    fn frame(planes: RawPlanes, w: usize, h: usize) -> RawFrame {
        RawFrame {
            planes,
            w,
            h,
            domain: Domain::RawAdu { clip: 65535.0, full_scale: 65535.0, gain_e_per_adu: None },
            flip_vertical: false,
            channels: 1,
        }
    }

    /// The stars of the test's dense field: 6000 of them, faint to bright, on a frame of [`N`] px.
    fn stars() -> Vec<(f64, f64, f64)> {
        let mut rng = SplitMix64(11);
        (0..6000)
            .map(|_| {
                let (x, y) = (rng.next_f64() * N as f64, rng.next_f64() * N as f64);
                (x, y, 150.0 / (rng.next_f64() + 0.003))
            })
            .collect()
    }

    /// A raw frame of the sky level `sky` ADU over the offset with a gradient of a fifth of it ([`exposure`]).
    fn light(sky: f64, stars: &[(f64, f64, f64)], dither: f64, seed: u64) -> Vec<f32> {
        exposure(|x| sky * (0.9 + 0.2 * x), stars, dither, seed)
    }

    /// A raw frame of the sky level `sky(x)` ADU over the offset, `x` from 0 to 1 across, a fixed pattern of 1 % (the
    /// same in every frame), read noise of 3 e⁻ and `stars` moved by `dither` px; the electrons are the normal
    /// approximation of Poisson's, the values rounded to ADU and clipped at 65535.
    fn exposure(sky: impl Fn(f64) -> f64, stars: &[(f64, f64, f64)], dither: f64, seed: u64) -> Vec<f32> {
        let mut level: Vec<f64> = (0..N * N).map(|i| sky((i % N) as f64 / N as f64)).collect();
        for &(x, y, peak) in stars {
            let (x, y) = (x + dither, y);
            for yy in (y as isize - 9).max(0)..(y as isize + 10).min(N as isize) {
                for xx in (x as isize - 9).max(0)..(x as isize + 10).min(N as isize) {
                    let r2 = (xx as f64 - x).powi(2) + (yy as f64 - y).powi(2);
                    level[yy as usize * N + xx as usize] += peak * (-r2 / (2.0 * 1.4 * 1.4)).exp();
                }
            }
        }
        let normals = |seed: u64| {
            let mut rng = SplitMix64(seed);
            move || {
                let (u1, u2) = (rng.next_f64().max(1e-12), rng.next_f64());
                (-2.0 * u1.ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos()
            }
        };
        let (mut noise, mut fixed) = (normals(seed), normals(1));
        level
            .iter()
            .map(|&l| {
                let e = l * (1.0 + 0.01 * fixed()) * GAIN;
                ((e + (e.max(0.0) + 9.0).sqrt() * noise()) / GAIN + OFFSET).round().clamp(0.0, 65535.0) as f32
            })
            .collect()
    }

    fn mono(sky: f64, stars: &[(f64, f64, f64)], dither: f64, seed: u64) -> RawFrame {
        frame(RawPlanes::Mono(light(sky, stars, dither, seed)), N, N)
    }

    fn close(gain: Option<f64>, tolerance: f64) {
        let gain = gain.expect("a gain");
        assert!((gain / GAIN - 1.0).abs() < tolerance, "gain {gain}, true {GAIN}");
    }

    /// Cells at one level draw no line: the rounding of its determinant is no gain.
    #[test]
    fn cells_at_one_level_give_no_gain() {
        for level in [1000.0, 1000.1, 31234.567] {
            for spread in [1, 7] {
                let cells: Vec<PairCell> =
                    (0..640).map(|i| PairCell { level, variance: 9.0 + (i % spread) as f64 }).collect();
                assert_eq!(cells_gain(&cells), None, "level {level}");
                assert_eq!(cells_gain(&cells[..64]), None, "level {level}");
            }
        }
    }

    #[test]
    fn the_night_gives_the_gain_with_no_calibration_frame() {
        let cells: Vec<PairCell> = [300.0, 900.0]
            .iter()
            .enumerate()
            .flat_map(|(i, &sky)| {
                let seed = 100 * (i as u64 + 1);
                pair_cells(&mono(sky, &[], 0.0, seed), &mono(1.05 * sky, &[], 0.0, seed + 1), None)
            })
            .collect();
        assert_eq!(cells.len(), 2 * (N / CELL_PX) * (N / CELL_PX));
        close(cells_gain(&cells), 0.05);
    }

    #[test]
    fn stars_that_moved_between_the_frames_are_not_noise() {
        let field = stars();
        let night: Vec<(RawFrame, RawFrame)> = [300.0, 900.0]
            .iter()
            .enumerate()
            .map(|(i, &sky)| {
                let seed = 100 * (i as u64 + 1);
                (mono(sky, &field, 0.0, seed), mono(sky, &field, 3.7, seed + 1))
            })
            .collect();
        let cells: Vec<PairCell> = night.iter().flat_map(|(a, b)| pair_cells(a, b, None)).collect();
        println!("dense field: {} cells, gain {:?}", cells.len(), cells_gain(&cells));
        close(cells_gain(&cells), 0.1);
    }

    /// Stars too faint for the mask, fewer where the background is brighter, as over a nebula whose dust hides them. What a
    /// dither leaves of them in the change is largest at the low levels and turns the line, unless it is no noise.
    #[test]
    fn faint_stars_under_a_dither_do_not_turn_the_line() {
        let mut rng = SplitMix64(5);
        let field: Vec<(f64, f64, f64)> = (0..40_000)
            .map(|_| (rng.next_f64(), rng.next_f64() * N as f64, 40.0 + 160.0 * rng.next_f64()))
            .map(|(u, y, peak)| ((1.0 - u.sqrt()) * N as f64, y, peak))
            .collect();
        let shot = |dither: f64, seed: u64| {
            frame(RawPlanes::Mono(exposure(|x| 600.0 + 600.0 * x, &field, dither, seed)), N, N)
        };
        let night: Vec<Vec<PairCell>> = [0.0, 1.7, 3.0, 9.0]
            .iter()
            .enumerate()
            .map(|(i, &dither)| {
                let seed = 100 * (i as u64 + 1);
                pair_cells(&shot(0.0, seed), &shot(dither, seed + 1), None)
            })
            .collect();
        // the noise of a pixel is the camera's, 9 / g² + level / g, however far the pair moved
        for cells in &night {
            let mut over: Vec<f64> = cells.iter().map(|c| c.variance / (144.0 + (c.level - OFFSET) / GAIN)).collect();
            let ratio = median(&mut over);
            println!("{} cells, variance {ratio:.3} of the camera's, gain {:?}", cells.len(), cells_gain(cells));
            assert!((ratio - 1.0).abs() < 0.03, "{ratio}");
        }
        println!("the night {:?}", cells_gain(&night.concat()));
        close(cells_gain(&night.concat()), 0.06);
    }

    /// One sky, and faint stars that crowd towards one side: their light raises the level of a few pixels much and of most
    /// little. The noise of a cell is that of its mean level; read against the median, the gain comes out too low.
    #[test]
    fn a_cell_stands_at_its_mean_level() {
        let mut rng = SplitMix64(9);
        let field: Vec<(f64, f64, f64)> = (0..50_000)
            .map(|_| (rng.next_f64().sqrt() * N as f64, rng.next_f64() * N as f64, 100.0 + 500.0 * rng.next_f64()))
            .collect();
        let shot = |seed: u64| frame(RawPlanes::Mono(exposure(|_| 300.0, &field, 0.0, seed)), N, N);
        let cells: Vec<PairCell> = [100, 200].iter().flat_map(|&s| pair_cells(&shot(s), &shot(s + 1), None)).collect();
        println!("crowded faint stars: {} cells, gain {:?}", cells.len(), cells_gain(&cells));
        close(cells_gain(&cells), 0.05);
    }

    /// At dawn the sky triples between the two frames of a pair: their fixed pattern of 1 % is not the same in ADU, and does
    /// not cancel unless they are brought to one level.
    #[test]
    fn a_sky_that_rises_within_a_pair_leaves_no_fixed_pattern() {
        let mut cells = pair_cells(&mono(400.0, &[], 0.0, 1), &mono(400.0, &[], 0.0, 2), None);
        cells.extend(pair_cells(&mono(4000.0, &[], 0.0, 3), &mono(12_000.0, &[], 0.0, 4), None));
        println!("a dawn pair: {} cells, gain {:?}", cells.len(), cells_gain(&cells));
        close(cells_gain(&cells), 0.02);
    }

    #[test]
    fn an_overexposed_frame_adds_no_cell() {
        let night = pair_cells(&mono(400.0, &[], 0.0, 1), &mono(500.0, &[], 0.0, 2), None);
        let white = frame(RawPlanes::Mono(vec![65535.0; N * N]), N, N);
        assert_eq!(pair_cells(&mono(60_000.0, &[], 0.0, 3), &white, None), Vec::new());
        // half white: a level with less noise than its photons have
        let bright = pair_cells(&mono(64_500.0, &[], 0.0, 4), &mono(64_500.0, &[], 0.0, 5), None);
        let all: Vec<PairCell> = night.into_iter().chain(bright).collect();
        close(cells_gain(&all), 0.08);
    }

    #[test]
    fn a_clipped_star_core_costs_no_cell() {
        let field = [(200.0, 200.0, 90_000.0), (201.0, 700.0, 90_000.0)];
        let (a, b) = (mono(400.0, &field, 0.0, 1), mono(400.0, &field, 0.0, 2));
        assert!(matches!(&a.planes, RawPlanes::Mono(v) if v.iter().filter(|v| **v == 65535.0).count() >= 2));
        assert_eq!(pair_cells(&a, &b, None).len(), (N / CELL_PX) * (N / CELL_PX));
    }

    #[test]
    fn a_mosaic_is_read_on_its_green_sites() {
        // red and blue at another level: a cell that mixed the colours would read their step as noise
        let mosaic = |sky: f64, seed: u64| {
            let (green, other) = (light(sky, &[], 0.0, seed), light(3.0 * sky, &[], 0.0, seed + 50));
            let v = (0..N * N)
                .map(|i| if (i % N + i / N) % 2 == 1 { green[i] } else { other[i] })
                .collect();
            frame(RawPlanes::Cfa { mosaic: v, pattern: BayerPattern::Rggb }, N, N)
        };
        let mut cells = pair_cells(&mosaic(300.0, 1), &mosaic(300.0, 2), None);
        cells.extend(pair_cells(&mosaic(900.0, 3), &mosaic(900.0, 4), None));
        assert_eq!(cells.len(), 2 * (N / 2 / CELL_PX) * (N / 2 / CELL_PX));
        assert!(cells.iter().all(|c| c.level < 1600.0));
        close(cells_gain(&cells), 0.1);
    }

    #[test]
    fn frames_that_do_not_belong_together_give_no_cell() {
        let a = mono(400.0, &[], 0.0, 1);
        let small = frame(RawPlanes::Mono(vec![500.0; 512 * 512]), 512, 512);
        assert!(pair_cells(&a, &small, None).is_empty());
        let RawPlanes::Mono(v) = &a.planes else { unreachable!() };
        let cfa = frame(RawPlanes::Cfa { mosaic: v.clone(), pattern: BayerPattern::Rggb }, N, N);
        assert!(pair_cells(&a, &cfa, None).is_empty());
        let mut calibrated = a.clone();
        calibrated.domain = Domain::Calibrated { gain_e_per_unit: None, ceiling: None };
        assert!(pair_cells(&a, &calibrated, None).is_empty());
        // two copies of one frame differ in nothing
        assert!(pair_cells(&a, &a, None).is_empty());
        assert_eq!(cells_gain(&[]), None);
    }

    /// Another program that aligns frames fills what it has no pixel for with zeros, and its interpolation takes part of
    /// the noise. A raw frame keeps its cells with counts at zero and with a dark frame around its picture.
    #[test]
    fn a_frame_that_another_program_aligned_gives_no_cell() {
        let (a, b) = (mono(400.0, &[], 0.0, 1), mono(400.0, &[], 0.0, 2));
        let changed = |f: &RawFrame, change: &dyn Fn(usize, usize, f32) -> f32| {
            let RawPlanes::Mono(v) = &f.planes else { unreachable!() };
            let v = v.iter().enumerate().map(|(i, &v)| change(i % N, i / N, v)).collect();
            frame(RawPlanes::Mono(v), N, N)
        };
        let moved = |x: usize, y: usize, v: f32| if x < 3 || y < 5 { 0.0 } else { v };
        for (a, b) in [(changed(&a, &moved), changed(&b, &moved)), (a.clone(), changed(&b, &moved))] {
            assert!(pair_cells(&a, &b, None).is_empty());
        }
        // one pixel in seven at zero, and a dark frame of the offset's level
        let zeros = |x: usize, y: usize, v: f32| if (x + 3 * y) % 7 == 0 { 0.0 } else { v };
        let framed = |x: usize, y: usize, v: f32| if x.min(y).min(N - 1 - x).min(N - 1 - y) < 80 { 500.0 + v % 3.0 } else { v };
        for change in [&zeros as &dyn Fn(usize, usize, f32) -> f32, &framed] {
            assert!(!pair_cells(&changed(&a, change), &changed(&b, change), None).is_empty());
        }
    }
}
