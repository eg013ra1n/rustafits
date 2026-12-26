//! The clipped-star cases one saturation level per plane missed (Athenaeum #35, Done when item 3; `plane.rs:940-985`
//! at rustafits ae3a8a1 and the review's L1), each a synthetic sensor frame measured by the public entries
//! (`measure_plane`, `green::measure_green_sites`) and judged against the raw frame's own clip. Every test here but
//! [`the_brightest_star_of_a_clip_free_plane_votes`] fails on ae3a8a1 (recorded in the #35 phase A return); that one
//! guards the released verdict's clip-free false positive, which the per-star test does not repeat. The #35 A4 tests
//! (a calibrated 14-bit clip, a clipped star near an edge) fail on 59afb62; their guards (the brightest star of a
//! clip-free calibrated plane at 0.3 of full scale, the all-clipped field) pass there and hold the new paths. The #35 A5
//! guards of the supported anchor: that clip-free plane with a lone 0.8 pixel added (passes on dbc88a8 too) and a
//! near-equal 2 x 2 blob above a low clip (fails on dbc88a8, which anchored the band on the blob's maximum).
//!
//! The sensor: the sky and the stars times the flat, plus a dark and read noise, clipped at the ADC code (a tie) or at
//! each pixel's full well (no tie); a calibrated frame is the dark subtracted and divided by the master flat (the flat
//! times a pixel noise), in `[0, 1]` units.

use super::green::measure_green_sites;
use super::fit::Seed;
use super::plane::{measure_plane, measure_plane_by, MeasureOptions, PlaneMeasurement};
use super::sat::{StarSat, Verdict};
use super::{fit_stars_at, FitStarsOptions};
use super::Domain;
use crate::test_support::{add_noise, moffat_field, MoffatStar};
use crate::BayerPattern;

const W: usize = 360;
const H: usize = 300;
const SKY: f64 = 1000.0;
const DARK: f64 = 400.0;
const FS: f64 = 65535.0;
const READ: f32 = 6.0;

/// A Moffat of β 4 at `(x, y)`, amplitude `amp`, FWHM `fwhm`.
fn star(x: f64, y: f64, amp: f64, fwhm: f64) -> MoffatStar {
    let alpha = fwhm / (2.0 * (2f64.powf(0.25) - 1.0).sqrt());
    MoffatStar { x, y, amp, alpha_x: alpha, alpha_y: alpha, theta: 0.0 }
}

/// How the sensor clips.
#[derive(Clone, Copy)]
enum Clip {
    /// Every pixel at the ADC code: a tie.
    Adc,
    /// Each pixel at its own full well, `well · (1 + 0.003 n)`: no tie.
    FullWell(f64),
    /// Every pixel at an ADC code under full scale (a 14-bit camera's 16 383 in a 16-bit file): a tie on the raw.
    Code(f64),
}

/// The vignetting flat `centre` at the plane's centre, `centre - vig` at its corners.
fn vignetting(w: usize, h: usize, centre: f64, vig: f64) -> impl Fn(usize) -> f64 {
    move |i: usize| {
        let (x, y) = ((i % w) as f64 - w as f64 / 2.0, (i / w) as f64 - h as f64 / 2.0);
        centre - vig * (x * x + y * y) / ((w * w + h * h) as f64 / 4.0)
    }
}

/// The raw frame of `stars` (in sky-signal units) through `flat`, and which pixels clipped.
fn raw_frame(w: usize, h: usize, stars: &[MoffatStar], flat: &dyn Fn(usize) -> f64, clip: Clip, seed: u64) -> (Vec<f64>, Vec<bool>) {
    let signal = moffat_field(w, h, stars, 4.0, SKY as f32);
    let mut raw: Vec<f32> = signal.iter().enumerate().map(|(i, &v)| (f64::from(v) * flat(i) + DARK) as f32).collect();
    add_noise(&mut raw, READ, seed);
    let mut well = vec![0.0f32; w * h];
    add_noise(&mut well, 0.003, seed ^ 0x51);
    let mut clipped = vec![false; w * h];
    let raw = raw
        .iter()
        .enumerate()
        .map(|(i, &v)| {
            let top = match clip {
                Clip::Adc => FS,
                Clip::FullWell(c) => c * (1.0 + f64::from(well[i])),
                Clip::Code(c) => c,
            };
            clipped[i] = f64::from(v) >= top;
            f64::from(v).min(top).round()
        })
        .collect();
    (raw, clipped)
}

/// The calibrated frame: the dark subtracted and divided by the master flat (`flat` times a pixel noise `flat_noise`),
/// in `[0, 1]` units.
fn calibrate(raw: &[f64], flat: &dyn Fn(usize) -> f64, flat_noise: f32, seed: u64) -> Vec<f32> {
    let mut n = vec![0.0f32; raw.len()];
    add_noise(&mut n, flat_noise, seed ^ 0x9e37_79b9);
    raw.iter().enumerate().map(|(i, &v)| ((v - DARK) / (flat(i) * (1.0 + f64::from(n[i]))) / FS) as f32).collect()
}

fn cal_opts() -> MeasureOptions {
    MeasureOptions { domain: Domain::Calibrated { gain_e_per_unit: Some(FS), ceiling: None }, ..MeasureOptions::with_limit(9000) }
}

fn raw_opts() -> MeasureOptions {
    MeasureOptions {
        domain: Domain::RawAdu { clip: FS, full_scale: FS, gain_e_per_adu: Some(1.0) },
        ..MeasureOptions::with_limit(9000)
    }
}

/// The seeds within `r` px of `(x, y)`.
fn seeds_near(pm: &PlaneMeasurement, x: f64, y: f64, r: f64) -> Vec<usize> {
    (0..pm.stars.len()).filter(|&i| (pm.stars[i].seed.x - x).hypot(pm.stars[i].seed.y - y) <= r).collect()
}

/// A star is clipped on the raw frame when a pixel of its 3 x 3 clipped.
fn raw_clipped(s: &MoffatStar, clipped: &[bool], w: usize) -> bool {
    let (cx, cy) = (s.x.round() as usize, s.y.round() as usize);
    (cy - 1..=cy + 1).any(|y| (cx - 1..=cx + 1).any(|x| clipped[y * w + x]))
}

/// Every raw-clipped star of `stars` is flagged (a seed within 2 px carries SATURATED) and no seed within 2 px votes;
/// returns how many clipped stars there were.
fn assert_clipped_flagged(pm: &PlaneMeasurement, stars: &[MoffatStar], clipped: &[bool], w: usize, what: &str) -> usize {
    let mut n = 0usize;
    let mut bad = Vec::new();
    for s in stars.iter().filter(|s| raw_clipped(s, clipped, w)) {
        n += 1;
        let near = seeds_near(pm, s.x, s.y, 2.0);
        let flagged = near.iter().any(|&i| pm.stars[i].fit.flags.saturated());
        let votes = near.iter().any(|&i| pm.stars[i].voter());
        if near.is_empty() || !flagged || votes {
            bad.push(format!("({:.1}, {:.1}) amp {:.0}: seeds {} flagged {flagged} votes {votes}", s.x, s.y, s.amp, near.len()));
        }
    }
    assert!(bad.is_empty(), "{what}: {} of {n} clipped stars not flagged or voting:\n{}", bad.len(), bad.join("\n"));
    n
}

/// 56 stars on a 40 px grid: every third clipped on the raw (150 000 to 250 000), the rest 2 000 to 40 500 (unclipped).
fn grid(fwhm: f64) -> Vec<MoffatStar> {
    (0..56)
        .map(|k| {
            let amp = if k % 3 == 0 { 150_000.0 + 25_000.0 * (k % 5) as f64 } else { 2_000.0 + 700.0 * k as f64 };
            star(30.3 + 40.0 * (k % 8) as f64, 30.6 + 40.0 * (k / 8) as f64, amp, fwhm)
        })
        .collect()
}

/// A clip under 0.9 of full scale: a flat of 1.18 at the centre and 1.12 at the corners (a mean-normalised flat whose
/// centre stands high) puts every calibrated clip at 0.84 to 0.89 of full scale, where ae3a8a1's band (anchored at full
/// scale) certified no core, so the plane took no level and flagged none of its clipped stars. The per-star test reads the
/// plane's own range (it shows plateau evidence) and flags each one.
#[test]
fn a_clip_under_090_of_full_scale_is_flagged() {
    let stars = grid(4.0);
    let flat = vignetting(W, H, 1.18, 0.06);
    let (raw, clipped) = raw_frame(W, H, &stars, &flat, Clip::Adc, 61);
    let cal = calibrate(&raw, &flat, 0.003, 61);
    let cal_max = (0..W * H).filter(|&i| clipped[i]).map(|i| f64::from(cal[i]) * FS).fold(f64::NEG_INFINITY, f64::max);
    assert!(cal_max < 0.9 * FS, "the premise: every clip under 0.9 of full scale ({cal_max})");
    let pm = measure_plane(&cal, W, H, &cal_opts(), None);
    let n = assert_clipped_flagged(&pm, &stars, &clipped, W, "clip under 0.9");
    assert!(n >= 15 && pm.frame.voters >= 10, "{n} clipped, {} voters", pm.frame.voters);
}

/// A raw plane with no tie at its clip: a full-well clip at 52 000 ADU (each pixel's well 0.3 % apart), under the ADC
/// maximum, and two hot pixels tied at 65 535 in empty sky. ae3a8a1 took the tie as the level, above every burnt star,
/// and flagged none of them; the per-star test flags them by the censored fit's amplitude beyond the range.
#[test]
fn a_full_well_clip_under_the_adc_maximum_is_flagged_on_a_raw_plane() {
    let stars = grid(4.0);
    let flat = vignetting(W, H, 1.0, 0.08);
    let (mut raw, clipped) = raw_frame(W, H, &stars, &flat, Clip::FullWell(52_000.0), 62);
    for (x, y) in [(50usize, 50usize), (210, 130)] {
        raw[y * W + x] = FS;
    }
    let plane: Vec<f32> = raw.iter().map(|&v| v as f32).collect();
    assert_eq!(plane.iter().filter(|&&v| f64::from(v) == FS).count(), 2, "the premise: the two hot pixels tie");
    let pm = measure_plane(&plane, W, H, &raw_opts(), None);
    let n = assert_clipped_flagged(&pm, &stars, &clipped, W, "full well");
    assert!(n >= 15 && pm.frame.voters >= 10, "{n} clipped, {} voters", pm.frame.voters);
}

/// Small stars (FWHM 2.2 px, 1.6 times the clip) clipped where the flat is 0.4 % higher than at the cores around them:
/// their clipped pixels lie under every certified core's `pixel0`, so under ae3a8a1's one level (the plane's lowest
/// core), and they were not flagged (5 of 6 voted). The per-star floor sits the clip's own scatter under the local
/// clip and flags them.
#[test]
fn a_star_clipped_where_the_flat_is_high_is_flagged_under_the_planes_lowest_floor() {
    let mut stars = grid(4.0);
    let base = vignetting(W, H, 1.0, 0.08);
    // the small stars between the grid's, near the centre, where the flat is highest
    let small: Vec<(f64, f64)> = vec![(150.4, 130.7), (190.6, 130.2), (150.2, 170.5), (190.3, 170.8), (110.5, 150.6), (230.7, 150.3)];
    let bumps = small.clone();
    let flat = move |i: usize| {
        let (x, y) = ((i % W) as f64, (i / W) as f64);
        let bump: f64 = bumps.iter().map(|&(sx, sy)| (-((x - sx).powi(2) + (y - sy).powi(2)) / 18.0).exp()).sum();
        base(i) * (1.0 + 0.004 * bump)
    };
    let clip_raw = FS - DARK;
    for &(x, y) in &small {
        stars.push(star(x, y, 1.6 * clip_raw, 2.2));
    }
    let (raw, clipped) = raw_frame(W, H, &stars, &flat, Clip::Adc, 63);
    let cal = calibrate(&raw, &flat, 0.0005, 63);
    let pm = measure_plane(&cal, W, H, &cal_opts(), None);
    let small_stars: Vec<MoffatStar> = stars[56..].to_vec();
    let n = assert_clipped_flagged(&pm, &small_stars, &clipped, W, "flat high");
    assert_eq!(n, small.len(), "every small star is clipped on the raw");
    assert_clipped_flagged(&pm, &stars[..56], &clipped, W, "the grid");
}

/// Cores clipped on 1 to 4 pixels (FWHM 2.0 px, 1.5 to 2.1 times the clip) on a vignetted plane whose flat carries a
/// 0.3 % pixel noise: no plateau, so no core of theirs is certified, and the 3 x 3 maximum of some lies under the
/// plane's lowest certified `pixel0` (one sample of a noisy plateau), where ae3a8a1 did not flag them.
#[test]
fn a_core_clipped_on_one_to_four_pixels_is_flagged() {
    let mut stars = grid(4.0);
    let clip_raw = FS - DARK;
    let mut small = Vec::new();
    for k in 0..24 {
        let (x, y) = (50.45 + 40.0 * (k % 7) as f64, 50.35 + 40.0 * (k / 7) as f64);
        small.push(star(x, y, (1.5 + 0.6 * (k % 4) as f64 / 3.0) * clip_raw, 2.0));
    }
    stars.extend(small.iter().copied());
    let flat = vignetting(W, H, 1.0, 0.08);
    let (raw, clipped) = raw_frame(W, H, &stars, &flat, Clip::Adc, 64);
    let cal = calibrate(&raw, &flat, 0.003, 64);
    let sizes: Vec<usize> = small
        .iter()
        .map(|s| {
            let (cx, cy) = (s.x.round() as usize, s.y.round() as usize);
            (cy - 2..=cy + 2).flat_map(|y| (cx - 2..=cx + 2).map(move |x| (x, y))).filter(|&(x, y)| clipped[y * W + x]).count()
        })
        .collect();
    assert!(sizes.iter().all(|&n| (1..=4).contains(&n)), "the premise: 1 to 4 clipped pixels each, {sizes:?}");
    let pm = measure_plane(&cal, W, H, &cal_opts(), None);
    let n = assert_clipped_flagged(&pm, &small, &clipped, W, "small cores");
    assert_eq!(n, small.len());
}

/// An unclipped corner star above the centre's clip votes: a flat of 1 at the centre and 0.75 at the corners puts the
/// centre's calibrated clip near 65 100 and the corner cores' near 74 000 to 79 000. A FWHM-4 corner star peaking at 1.06
/// times the centre's clip is unclipped (raw about 57 500); ae3a8a1's one level (the centre's lowest core) made it no
/// candidate. Its local clip is its corner's, so it votes.
#[test]
fn an_unclipped_corner_star_above_the_centres_clip_votes() {
    let clip_raw = FS - DARK;
    let mut stars: Vec<MoffatStar> = Vec::new();
    // clipped cores at the centre and around each corner, unclipped field stars between
    for k in 0..9 {
        stars.push(star(140.3 + 40.0 * (k % 3) as f64, 110.6 + 40.0 * (k / 3) as f64, 200_000.0, 4.0));
    }
    let corners = [(28.0, 28.0), (332.0, 28.0), (28.0, 272.0), (332.0, 272.0)];
    for &(cx, cy) in &corners {
        let (sx, sy) = (if cx < 180.0 { 1.0 } else { -1.0 }, if cy < 150.0 { 1.0 } else { -1.0 });
        for (dx, dy) in [(16.3, 0.4), (0.6, 16.2), (16.4, 16.7), (32.2, 0.3), (0.5, 32.6), (32.7, 16.1)] {
            stars.push(star(cx + sx * dx, cy + sy * dy, 220_000.0, 4.0));
        }
    }
    for k in 0..20 {
        stars.push(star(100.2 + 40.0 * (k % 5) as f64 + 7.0, 40.4 + 55.0 * (k / 5) as f64 + 9.0, 3_000.0 + 800.0 * k as f64, 4.0));
    }
    let first_corner = stars.len();
    for &(cx, cy) in &corners {
        stars.push(star(cx, cy, 1.06 * clip_raw - SKY, 4.0));
    }
    let flat = vignetting(W, H, 1.0, 0.25);
    let (raw, clipped) = raw_frame(W, H, &stars, &flat, Clip::Adc, 65);
    let cal = calibrate(&raw, &flat, 0.0005, 65);
    let pm = measure_plane(&cal, W, H, &cal_opts(), None);
    for s in &stars[first_corner..] {
        assert!(!raw_clipped(s, &clipped, W), "the premise: the corner star is unclipped");
        let (cx, cy) = (s.x.round() as usize, s.y.round() as usize);
        let peak = f64::from(cal[cy * W + cx]) * FS;
        assert!(peak > clip_raw, "the premise: its peak {peak} stands above the centre's clip");
        let near = seeds_near(&pm, s.x, s.y, 2.0);
        assert!(near.iter().any(|&i| pm.stars[i].voter()), "the corner star at ({}, {}) does not vote: {:?}", s.x, s.y,
            near.iter().map(|&i| (pm.stars[i].reason, pm.stars[i].fit.flags)).collect::<Vec<_>>());
    }
    assert_clipped_flagged(&pm, &stars[..first_corner], &clipped, W, "the clipped cores");
}

/// A mosaic seed not centred on a green site: an RGGB calibrated mosaic whose clip a flat of 1.18 puts under 0.9 of
/// full scale (ae3a8a1 took no level), seven of its clipped stars centred on red sites and six on green sites (whose
/// cores give the local clip). A seed whose rounded centre is a red or blue site has no `pixel0` (no plateau, no
/// clause 2); the amplitude and near-clip clauses flag it.
#[test]
fn a_mosaic_seed_not_centred_on_a_green_site_is_flagged() {
    const N: usize = 240;
    let p = BayerPattern::Rggb;
    let mut stars = Vec::new();
    for k in 0..25 {
        // RGGB: a green site has x + y odd; every fourth star is centred on one, the other clipped ones on a red site
        let x = 24.0 + 46.0 * (k % 5) as f64 + if k % 4 == 2 { 1.0 } else { 0.0 };
        let y = 24.0 + 46.0 * (k / 5) as f64;
        let amp = if k % 2 == 0 { 180_000.0 } else { 3_000.0 + 1_500.0 * k as f64 };
        stars.push(star(x, y, amp, 5.0));
    }
    let flat = vignetting(N, N, 1.18, 0.06);
    let (raw, clipped) = raw_frame(N, N, &stars, &flat, Clip::Adc, 66);
    let cal = calibrate(&raw, &flat, 0.003, 66);
    let pm = measure_green_sites(&cal, N, N, p, &cal_opts(), None);
    let green = |x: usize, y: usize| (x + y) % 2 == 1;
    let off_green = stars
        .iter()
        .filter(|s| raw_clipped(s, &clipped, N))
        .flat_map(|s| seeds_near(&pm, s.x, s.y, 2.0))
        .filter(|&i| {
            let s = &pm.stars[i].seed;
            !green((s.x + 0.5).floor() as usize, (s.y + 0.5).floor() as usize)
        })
        .count();
    assert!(off_green >= 1, "the premise: a clipped star's seed rounds to a red or blue site");
    let n = assert_clipped_flagged(&pm, &stars, &clipped, N, "mosaic");
    assert!(n >= 10, "{n} clipped");
}

/// The brightest star of a clip-free plane votes, raw and calibrated: with no clip evidence the range is full scale's,
/// so its own peak does not set it. The released verdict read the plane's own range and flagged it
/// (`a_planes_brightest_unclipped_star_is_flagged_because_its_own_peak_sets_the_range`); ae3a8a1 let it vote too, so
/// this test guards the new rule rather than failing on the old one.
#[test]
fn the_brightest_star_of_a_clip_free_plane_votes() {
    let mut stars: Vec<MoffatStar> =
        (0..30).map(|k| star(30.3 + 50.0 * (k % 6) as f64, 30.6 + 50.0 * (k / 6) as f64, 2_000.0 + 400.0 * k as f64, 3.5)).collect();
    stars.push(star(185.4, 155.7, 0.6 * FS, 3.5));
    let flat = vignetting(W, H, 1.0, 0.08);
    let (raw, clipped) = raw_frame(W, H, &stars, &flat, Clip::Adc, 67);
    assert!(!clipped.contains(&true));
    let plane: Vec<f32> = raw.iter().map(|&v| v as f32).collect();
    let cal = calibrate(&raw, &flat, 0.003, 67);
    for (pm, what) in [(measure_plane(&plane, W, H, &raw_opts(), None), "raw"), (measure_plane(&cal, W, H, &cal_opts(), None), "calibrated")] {
        let near = seeds_near(&pm, 185.4, 155.7, 2.0);
        assert!(near.iter().any(|&i| pm.stars[i].voter()), "{what}: the brightest star does not vote");
        assert!(!pm.stars.iter().any(|o| o.fit.flags.saturated()), "{what}: a clip-free plane flags a star");
    }
}

/// A raw plane of a reader that inferred its full scale from its own maximum (BITPIX 32, XISF UInt32 and Float32, a float
/// FITS above 1.0 read as raw: `raw::finite_max_full_scale`): the samples times `k`, and the domain whose `clip` and
/// `full_scale` are the plane's finite maximum.
fn inferred_raw(raw: &[f64], k: f64) -> (Vec<f32>, MeasureOptions) {
    let plane: Vec<f32> = raw.iter().map(|&v| (v * k) as f32).collect();
    let max = plane.iter().copied().filter(|v| v.is_finite()).fold(f32::NEG_INFINITY, f32::max);
    let opts = MeasureOptions {
        domain: Domain::RawAdu { clip: f64::from(max), full_scale: f64::from(max), gain_e_per_adu: Some(1.0) },
        ..MeasureOptions::with_limit(9000)
    };
    (plane, opts)
}

/// The clip-free plane of [`the_brightest_star_of_a_clip_free_plane_votes`] as a raw sample frame.
fn clip_free_raw() -> Vec<f64> {
    let mut stars: Vec<MoffatStar> =
        (0..30).map(|k| star(30.3 + 50.0 * (k % 6) as f64, 30.6 + 50.0 * (k / 6) as f64, 2_000.0 + 400.0 * k as f64, 3.5)).collect();
    stars.push(star(185.4, 155.7, 0.6 * FS, 3.5));
    let flat = vignetting(W, H, 1.0, 0.08);
    let (raw, clipped) = raw_frame(W, H, &stars, &flat, Clip::Adc, 67);
    assert!(!clipped.contains(&true));
    raw
}

/// A raw plane above 65535 whose full scale the reader took from its own maximum (#35 A9, Codex r6 P2): the clip-free
/// plane's samples times four, `full_scale` = the maximum, which is the brightest star's peak. `norm` stood on that
/// pixel and clause 1 flagged the unclipped brightest star (its subpixel peak is above its brightest pixel); `norm` is
/// now the width of the integer type, `2^18 - 1`, so the star votes and nothing is flagged.
#[test]
fn the_brightest_star_of_a_clip_free_plane_votes_when_the_reader_inferred_the_full_scale() {
    let raw = clip_free_raw();
    let (plane, opts) = inferred_raw(&raw, 4.0);
    let Domain::RawAdu { full_scale, .. } = opts.domain else { unreachable!() };
    assert!(full_scale > 131_071.0 && full_scale < 0.9 * 262_143.0, "the premise: an inferred full scale ({full_scale})");
    let pm = measure_plane(&plane, W, H, &opts, None);
    let near = seeds_near(&pm, 185.4, 155.7, 2.0);
    assert!(near.iter().any(|&i| pm.stars[i].voter()), "the brightest star does not vote");
    assert!(!pm.stars.iter().any(|o| o.fit.flags.saturated()), "a clip-free plane flags a star");
}

/// The same plane scaled so that its maximum lies at 0.95 to 0.99 of `2^18 - 1`: the inferred full scale is then nearly
/// the width itself, and the brightest star still votes.
#[test]
fn the_brightest_star_votes_when_the_inferred_full_scale_is_near_the_width() {
    let raw = clip_free_raw();
    let top = raw.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    for frac in [0.95, 0.97, 0.99] {
        let (plane, opts) = inferred_raw(&raw, frac * 262_143.0 / top);
        let Domain::RawAdu { full_scale, .. } = opts.domain else { unreachable!() };
        assert!(full_scale >= 0.9499 * 262_143.0 && full_scale <= 0.9901 * 262_143.0, "the premise ({frac}): {full_scale}");
        let pm = measure_plane(&plane, W, H, &opts, None);
        let near = seeds_near(&pm, 185.4, 155.7, 2.0);
        assert!(near.iter().any(|&i| pm.stars[i].voter()), "{frac}: the brightest star does not vote");
        assert!(!pm.stars.iter().any(|o| o.fit.flags.saturated()), "{frac}: a clip-free plane flags a star");
    }
}

/// Guard: a plane at four times the ADC code ties at 4 x 65535 (the inferred full scale); every clipped star is flagged
/// by the tie and none votes, before and after `norm` is the width.
#[test]
fn a_tie_at_four_times_the_adc_code_is_flagged_and_does_not_vote() {
    let mut stars = nine_cores();
    stars.extend(field_rows());
    let flat = vignetting(W, H, 1.0, 0.0);
    let (raw, clipped) = raw_frame(W, H, &stars, &flat, Clip::Adc, 73);
    let (plane, opts) = inferred_raw(&raw, 4.0);
    let Domain::RawAdu { full_scale, .. } = opts.domain else { unreachable!() };
    assert_eq!(full_scale, 4.0 * FS, "the premise: the maximum is the tie");
    let pm = measure_plane(&plane, W, H, &opts, None);
    let n = assert_clipped_flagged(&pm, &stars[..9], &clipped, W, "the tie");
    assert_eq!(n, 9);
    assert!(pm.frame.voters >= 10, "{} voters", pm.frame.voters);
}

/// Guard: a full-well clip with no tie, its plateau at 0.97 of the width (`2^18 - 1`) after the samples are times four,
/// is flagged as on the 16-bit raw: the plateau is within 0.1 of the width and every certified core is flagged.
#[test]
fn a_full_well_plateau_at_097_of_the_width_is_flagged_when_the_full_scale_is_inferred() {
    let mut stars = nine_cores();
    stars.extend(field_rows());
    let flat = vignetting(W, H, 1.0, 0.0);
    let (raw, clipped) = raw_frame(W, H, &stars, &flat, Clip::FullWell(0.97 * FS), 74);
    let (plane, opts) = inferred_raw(&raw, 4.0);
    let Domain::RawAdu { full_scale, .. } = opts.domain else { unreachable!() };
    assert!(full_scale >= 0.9 * 262_143.0 && full_scale <= 262_143.0, "the premise: {full_scale}");
    assert_eq!(plane.iter().filter(|&&v| f64::from(v) == full_scale).count(), 1, "the premise: no tie");
    let pm = measure_plane(&plane, W, H, &opts, None);
    assert_clipped_flagged(&pm, &stars[..9], &clipped, W, "the full-well plateau");
}

/// Nine clipped cores (FWHM 4, 200 000) at integer centres on a 50 px grid about the plane's centre: each a plateau
/// whose 3 x 3 is clipped.
fn nine_cores() -> Vec<MoffatStar> {
    (0..9).map(|k| star(120.0 + 50.0 * (k % 3) as f64, 100.0 + 50.0 * (k / 3) as f64, 200_000.0, 4.0)).collect()
}

/// Eighteen unclipped field stars on two rows, clear of the cores.
fn field_rows() -> Vec<MoffatStar> {
    (0..18).map(|k| star(30.3 + 40.0 * (k % 9) as f64, if k < 9 { 30.6 } else { 270.4 }, 3_000.0 + 900.0 * k as f64, 4.0)).collect()
}

/// The median of the calibrated values of the raw-clipped pixels, in working units.
fn clipped_median(cal: &[f32], clipped: &[bool]) -> f64 {
    let mut v: Vec<f64> = (0..cal.len()).filter(|&i| clipped[i]).map(|i| f64::from(cal[i]) * FS).collect();
    v.sort_by(f64::total_cmp);
    v[v.len() / 2]
}

/// A certified core whose seed pixel stands under its clip does not lower the local clip (#35 A3: set 174's unclipped
/// voters lost at radius 0.66 and beyond, raw peaks 0.94 to 0.98 of the clip, under a core whose `pixel0` was an edge
/// pixel of its plateau): a core's clip sample is the median of its 3 x 3 pixels at or above its plateau level. The
/// nine cores of a flat plane (calibrated clip near 65 135), the seed pixel of the one nearest an unclipped star
/// lowered to 0.95 of its value; the star peaks at 0.975 of the clip. a3def30 took that core's `pixel0` as the star's
/// local clip and flagged the star by its 3 x 3 maximum (clause 3); the core's sample is now its clip.
#[test]
fn a_cores_clip_sample_is_its_plateaus_median_not_its_seed_pixel() {
    let mut stars = nine_cores();
    stars.extend(field_rows());
    let clip_raw = FS - DARK;
    let probe = star(170.0, 172.0, 0.975 * clip_raw - SKY, 4.0);
    stars.push(probe);
    let flat = vignetting(W, H, 1.0, 0.0);
    let (raw, clipped) = raw_frame(W, H, &stars, &flat, Clip::Adc, 71);
    let mut cal = calibrate(&raw, &flat, 0.0005, 71);
    let c = clipped_median(&cal, &clipped);
    // the core at (170, 150), nearest the probe: its seed pixel 5 % under its clip, its plateau otherwise intact
    let j = 150 * W + 170;
    assert!(clipped[j] && clipped[j - 1] && clipped[j + W], "the premise: the core's 3 x 3 is clipped");
    cal[j] *= 0.95;
    assert!(!raw_clipped(&probe, &clipped, W), "the premise: the probe is unclipped");
    let peak = f64::from(cal[172 * W + 170]) * FS;
    assert!(peak > f64::from(cal[j]) * FS && peak < 0.98 * c, "the premise: the probe's peak {peak} lies between the core's seed pixel and its clip {c}");
    let pm = measure_plane(&cal, W, H, &cal_opts(), None);
    assert_clipped_flagged(&pm, &stars[..9], &clipped, W, "the cores");
    let near = seeds_near(&pm, probe.x, probe.y, 2.0);
    let what = near.iter().map(|&i| (pm.stars[i].reason, pm.stars[i].fit.flags, pm.stars[i].sat_clip, pm.stars[i].sat_floor)).collect::<Vec<_>>();
    assert!(near.iter().any(|&i| pm.stars[i].voter()), "the probe does not vote: {what:?}");
    assert!(near.iter().all(|&i| pm.stars[i].sat_clip >= 0.998 * c), "the probe's local clip is not the clip {c}: {what:?}");
}

/// A core clipped on one pixel where the flat stands 0.75 % above the flat at the cores around it is flagged (#35 A3,
/// Codex r1 P1-1: set 174 frame 79964's one-pixel clips at (2250, 2901) and (2994, 1643) read 0.16 % and 0.06 % of the
/// clip under their floors and voted). It has no plateau. Two clauses flag it, and either is enough: its 3 x 3 maximum
/// at its floor (clause 3), and the amplitude the verdict fit reads without that pixel (clause 1). Both read the floor,
/// which stands [`super::sat::FLOOR_SCATTER`] of the clip under the local clip, 1 % (the clip's scatter after the flat
/// on set 174's raw truth); at a3def30's 0.5 % the clipped pixel lay under it.
#[test]
fn a_core_clipped_on_one_pixel_where_the_flat_is_high_is_flagged() {
    let mut stars = nine_cores();
    stars.extend(field_rows());
    let clip_raw = FS - DARK;
    let small: Vec<(f64, f64)> = vec![(145.0, 125.0), (195.0, 125.0), (145.0, 175.0), (195.0, 175.0), (95.0, 150.0), (245.0, 150.0)];
    let first = stars.len();
    for &(x, y) in &small {
        stars.push(star(x, y, 1.4 * clip_raw, 2.0));
    }
    let bumps = small.clone();
    let flat = move |i: usize| {
        let (x, y) = ((i % W) as f64, (i / W) as f64);
        1.0 + 0.0075 * bumps.iter().map(|&(sx, sy)| (-((x - sx).powi(2) + (y - sy).powi(2)) / 18.0).exp()).sum::<f64>()
    };
    let (raw, clipped) = raw_frame(W, H, &stars, &flat, Clip::Adc, 72);
    let cal = calibrate(&raw, &flat, 0.0005, 72);
    for s in &stars[first..] {
        let (cx, cy) = (s.x as usize, s.y as usize);
        let n = (cy - 2..=cy + 2).flat_map(|y| (cx - 2..=cx + 2).map(move |x| (x, y))).filter(|&(x, y)| clipped[y * W + x]).count();
        assert_eq!(n, 1, "the premise: one clipped pixel at ({}, {})", s.x, s.y);
    }
    let pm = measure_plane(&cal, W, H, &cal_opts(), None);
    let n = assert_clipped_flagged(&pm, &stars[first..], &clipped, W, "one-pixel clips");
    assert_eq!(n, small.len());
    assert_clipped_flagged(&pm, &stars[..9], &clipped, W, "the cores");
    assert!(pm.frame.voters >= 10, "the unclipped stars vote: {}", pm.frame.voters);
}

/// An unclipped undersampled star whose pixels flat division lifted above full scale votes (#35 A3, Codex r1 P2: set
/// 174 frame 80021's off-green seed (5354.55, 973.29) peaks at 65 735, under its floor 66 276.5). A star of FWHM 2
/// centred on a pixel corner, its four central pixels near 67 000, where a vignetting flat puts the local clip near
/// 73 000: a3def30's verdict censored it at full scale (65 535), left those four pixels out, and the censored fit's
/// amplitude (above the star's range) flagged it by clause 1. The verdict now censors at the star's own floor, the
/// level its refit reads, and leaves no pixel of it out.
#[test]
fn an_unclipped_star_above_full_scale_and_under_its_floor_votes() {
    let (px, py) = (50.5, 50.5);
    let mut stars: Vec<MoffatStar> = (0..6)
        .map(|k| {
            let a = std::f64::consts::PI / 3.0 * k as f64 + 0.1;
            star(px + 22.0 * a.cos(), py + 22.0 * a.sin(), 220_000.0, 4.0)
        })
        .collect();
    stars.extend(nine_cores());
    for k in 0..12 {
        stars.push(star(100.3 + 40.0 * (k % 6) as f64, if k < 6 { 30.6 } else { 270.4 }, 3_000.0 + 900.0 * k as f64, 4.0));
    }
    let fwhm = 2.0;
    let alpha = fwhm / (2.0 * (2f64.powf(0.25) - 1.0).sqrt());
    let corner = (1.0 + 0.5 / (alpha * alpha)).powf(-4.0);
    let probe = star(px, py, (67_000.0 - SKY) / corner, fwhm);
    stars.push(probe);
    let flat = vignetting(W, H, 1.0, 0.25);
    let (raw, clipped) = raw_frame(W, H, &stars, &flat, Clip::Adc, 73);
    let cal = calibrate(&raw, &flat, 0.0005, 73);
    assert!(!raw_clipped(&probe, &clipped, W), "the premise: the probe is unclipped");
    let four: Vec<f64> = [(50, 50), (51, 50), (50, 51), (51, 51)].iter().map(|&(x, y)| f64::from(cal[y * W + x]) * FS).collect();
    assert!(four.iter().all(|&v| v > FS), "the premise: the four central pixels stand above full scale: {four:?}");
    let pm = measure_plane(&cal, W, H, &cal_opts(), None);
    assert_clipped_flagged(&pm, &stars[..15], &clipped, W, "the cores");
    let near = seeds_near(&pm, px, py, 2.0);
    let what = near.iter().map(|&i| (pm.stars[i].reason, pm.stars[i].fit.flags, pm.stars[i].sat_clip, pm.stars[i].sat_floor)).collect::<Vec<_>>();
    assert!(near.iter().all(|&i| four.iter().all(|&v| v < pm.stars[i].sat_floor)), "the premise: the pixels lie under the floor: {what:?}");
    assert!(near.iter().any(|&i| pm.stars[i].voter()), "the probe does not vote: {what:?}");
}

/// A calibrated 14-bit clip (#35 A4, Codex r2 P1-2): a camera whose ADC clips at 16 383 in a 16-bit file, calibrated to
/// float, clips near 0.25 of full scale with no tie (the flat spread it). The plateau test on the plane anchored at full
/// scale needs neighbours at 0.7 of it, so 59afb62 found no core, gave no star a floor and flagged none of them; the
/// plane's own band certifies its cores.
#[test]
fn a_calibrated_14_bit_clip_at_025_of_full_scale_is_flagged() {
    let code = 16_383.0;
    let stars: Vec<MoffatStar> = grid(4.0).iter().map(|s| MoffatStar { amp: 0.25 * s.amp, ..*s }).collect();
    let flat = vignetting(W, H, 1.0, 0.08);
    let (raw, clipped) = raw_frame(W, H, &stars, &flat, Clip::Code(code), 81);
    let cal = calibrate(&raw, &flat, 0.003, 81);
    let max = cal.iter().map(|&v| f64::from(v) * FS).fold(f64::NEG_INFINITY, f64::max);
    assert!(max < 0.3 * FS, "the premise: the clip under 0.3 of full scale ({max})");
    assert_eq!(cal.iter().filter(|&&v| f64::from(v) * FS == max).count(), 1, "the premise: no tie");
    let pm = measure_plane(&cal, W, H, &cal_opts(), None);
    let n = assert_clipped_flagged(&pm, &stars, &clipped, W, "14-bit clip");
    assert!(n >= 15 && pm.frame.voters >= 10, "{n} clipped, {} voters", pm.frame.voters);
}

/// The third evidence's guard (#35 A4): a clip-free calibrated plane whose brightest star (FWHM 3) peaks at 0.3 of full
/// scale votes. Its own band holds that star alone, which is no plateau, so no core is certified and the plane keeps the
/// range anchored at full scale. 59afb62 let it vote too: the test guards the new path rather than failing on the old.
#[test]
fn the_brightest_star_of_a_clip_free_calibrated_plane_at_030_of_full_scale_votes() {
    let mut stars: Vec<MoffatStar> =
        (0..30).map(|k| star(30.3 + 50.0 * (k % 6) as f64, 30.6 + 50.0 * (k / 6) as f64, 2_000.0 + 400.0 * k as f64, 3.0)).collect();
    stars.push(star(185.4, 155.7, 0.3 * FS - SKY, 3.0));
    let flat = vignetting(W, H, 1.0, 0.08);
    let (raw, clipped) = raw_frame(W, H, &stars, &flat, Clip::Adc, 82);
    assert!(!clipped.contains(&true));
    let cal = calibrate(&raw, &flat, 0.003, 82);
    // and the same plane with a lone pixel at 0.8 of full scale, away from every star (#35 A5: the supported anchor's
    // walk passes it, and no star of the plane is a supported top whose band certifies a core)
    let mut lone = cal.clone();
    lone[280 * W + 330] = 0.8;
    for (cal, what) in [(&cal, "clip-free"), (&lone, "clip-free with a lone 0.8 pixel")] {
        let pm = measure_plane(cal, W, H, &cal_opts(), None);
        let near = seeds_near(&pm, 185.4, 155.7, 2.0);
        assert!(near.iter().any(|&i| pm.stars[i].voter()), "{what}: the brightest star does not vote: {:?}",
            near.iter().map(|&i| (pm.stars[i].reason, pm.stars[i].fit.flags)).collect::<Vec<_>>());
        assert!(!pm.stars.iter().any(|o| o.fit.flags.saturated()), "{what}: a clip-free plane flags a star");
        assert_eq!(pm.sat_evidence, 0, "{what}: no clip evidence");
    }
}

/// A 4-pixel blob of near-equal pixels above a low clip does not capture the range (#35 A5, the supported anchor's
/// guard): the calibrated 14-bit clip near 0.25 of full scale with a 2 x 2 blob at 0.5, away from every star. The blob
/// is a plateau on its own range (three neighbours within a tenth of it), but its censored fit, every blob pixel left
/// out, has no amplitude beyond that range, so its band certifies no core and the walk goes on to the clipped cores:
/// every clipped star is flagged and the plane's lowest floor is the 14-bit clip's, not the blob's.
#[test]
fn a_near_equal_blob_above_a_low_clip_does_not_capture_the_range() {
    let code = 16_383.0;
    let stars: Vec<MoffatStar> = grid(4.0).iter().map(|s| MoffatStar { amp: 0.25 * s.amp, ..*s }).collect();
    let flat = vignetting(W, H, 1.0, 0.08);
    let (raw, clipped) = raw_frame(W, H, &stars, &flat, Clip::Code(code), 81);
    let mut cal = calibrate(&raw, &flat, 0.003, 81);
    let max = cal.iter().map(|&v| f64::from(v) * FS).fold(f64::NEG_INFINITY, f64::max);
    assert!(max < 0.3 * FS, "the premise: the clip under 0.3 of full scale ({max})");
    for (k, v) in [(0usize, 0.500f32), (1, 0.503), (W, 0.498), (W + 1, 0.501)] {
        cal[290 * W + 340 + k] = v;
    }
    let pm = measure_plane(&cal, W, H, &cal_opts(), None);
    let n = assert_clipped_flagged(&pm, &stars, &clipped, W, "14-bit clip beside a blob");
    assert!(n >= 15 && pm.frame.voters >= 10, "{n} clipped, {} voters", pm.frame.voters);
    assert!(pm.sat_level < 0.3 * FS, "the lowest floor {} is not the 14-bit clip's", pm.sat_level);
}

/// A clipped star 3 to 6 px from an edge is flagged (#35 A4, Codex r2 P2; set 174 frame 79979, seed (6241.60, 774.00):
/// a 3 x 3 maximum above its floor, `Unfitted`, flags 0). Its width-start box leaves the image, so the verdict has no
/// region; 59afb62 read that as clear. The pixel-only clauses judge it on its 3 x 3: a plateau at 0.9 R (clause 2) or a
/// plateau-free maximum at its floor (clause 3). Its refusal is the flagged fit's, and it never votes.
#[test]
fn a_clipped_star_near_an_edge_is_flagged() {
    let mut stars = grid(4.0);
    let first_edge = stars.len();
    for &(x, y) in &[(4.4, 75.3), (355.2, 120.6), (150.3, 5.6), (250.7, 295.4), (3.6, 215.2), (95.5, 296.7)] {
        stars.push(star(x, y, 200_000.0, 4.0));
    }
    let flat = vignetting(W, H, 1.0, 0.08);
    let (raw, clipped) = raw_frame(W, H, &stars, &flat, Clip::Adc, 83);
    let cal = calibrate(&raw, &flat, 0.003, 83);
    for (pm, what) in [(measure_plane(&cal, W, H, &cal_opts(), None), "calibrated"), (measure_plane(&raw.iter().map(|&v| v as f32).collect::<Vec<_>>(), W, H, &raw_opts(), None), "raw")] {
        let n = assert_clipped_flagged(&pm, &stars[first_edge..], &clipped, W, what);
        assert_eq!(n, stars.len() - first_edge, "{what}: every edge star is clipped on the raw");
        assert_clipped_flagged(&pm, &stars[..first_edge], &clipped, W, what);
    }
}

/// An all-clipped field leaves the frame figures empty, never read from a clipped star (the port of
/// `all_saturated_sample_leaves_the_frame_statistic_empty_not_wrong`, #35 A4, Codex r2 P3): every star clipped on the
/// raw, raw (a tie) and calibrated (no tie). Every clipped star is flagged and listed, its accepted flagged fit kept in
/// the list (reason none, SATURATED, not a voter); the plane has no voter and no FWHM.
#[test]
fn all_saturated_sample_leaves_the_frame_statistic_empty_not_wrong() {
    let stars: Vec<MoffatStar> = (0..42)
        .map(|k| star(30.3 + 50.0 * (k % 7) as f64, 30.6 + 45.0 * (k / 7) as f64, 150_000.0 + 20_000.0 * (k % 6) as f64, 4.0))
        .collect();
    let flat = vignetting(W, H, 1.0, 0.08);
    let (raw, clipped) = raw_frame(W, H, &stars, &flat, Clip::Adc, 84);
    let cal = calibrate(&raw, &flat, 0.003, 84);
    let plane: Vec<f32> = raw.iter().map(|&v| v as f32).collect();
    for (pm, what) in [(measure_plane(&plane, W, H, &raw_opts(), None), "raw"), (measure_plane(&cal, W, H, &cal_opts(), None), "calibrated")] {
        let n = assert_clipped_flagged(&pm, &stars, &clipped, W, what);
        assert_eq!(n, stars.len(), "{what}: the premise, every star clipped on the raw");
        let accepted = pm.stars.iter().filter(|o| o.fit.flags.saturated() && o.reason.is_none() && o.fitted).count();
        let flagged_near = stars
            .iter()
            .filter(|s| seeds_near(&pm, s.x, s.y, 2.0).iter().any(|&i| pm.stars[i].reason.is_none() && pm.stars[i].fit.flags.saturated()))
            .count();
        assert!(flagged_near >= stars.len() * 3 / 4, "{what}: {flagged_near} of {} clipped stars have an accepted flagged fit listed", stars.len());
        assert!(accepted >= flagged_near, "{what}: {accepted} accepted flagged fits");
        assert_eq!(pm.frame.voters, 0, "{what}: a clipped star votes");
        assert!(pm.frame.fwhm_px.is_none() && pm.frame.fwhm_prepixel_px.is_none() && pm.frame.beta.is_none(), "{what}: a frame figure from clipped stars: {:?}", pm.frame);
    }
}

/// Athenaeum issue #46: `all_saturated_sample_leaves_the_frame_statistic_empty_not_wrong`. The deleted scene (12 Moffat stars of
/// alpha 3 and beta 4, FWHM 2.6, at 3.3 times the range, clipped at 0.95 of full scale on a 220 x 170 plane of sky 0.05, noise 0.002
/// added after the clip so that nothing ties, scaled to a 65535 ADC) read through `measure_plane`, which detects its own seeds, lists
/// all 12 as accepted fits (no refusal, fitted apart) flagged SATURATED and none a voter, so the frame has no voter, no FWHM and no
/// beta. The deleted test gave seeds: `fit_stars_at` on the 12 given positions with the plane's clip stated (`sat_level`) fits all 12,
/// flags all 12, and none votes. The call reads no level of its own beyond the plane's tie: with no `sat_level` the same 12 come back
/// fitted and unflagged, and with the noise added before the clip (a tie) at 0.95 of full scale they are refused for their amplitude
/// (`Amp`, 12 of 12), so the clip is the caller's to state. The 42-star scene of the test above has every one of its 42 stars an
/// accepted flagged fit in both domains, a stricter count than that test's three quarters.
#[test]
fn an_all_clipped_field_lists_every_star_as_an_accepted_flagged_fit() {
    let stars: Vec<MoffatStar> = (0..12)
        .map(|i| MoffatStar { x: 30.0 + (i % 4) as f64 * 50.0, y: 30.0 + (i / 4) as f64 * 50.0, amp: 3.0, alpha_x: 3.0, alpha_y: 3.0, theta: 0.0 })
        .collect();
    let (w, h) = (220usize, 170usize);
    let mut d = moffat_field(w, h, &stars, 4.0, 0.05);
    for v in &mut d {
        *v = v.min(0.95);
    }
    add_noise(&mut d, 0.002, 5);
    let adu: Vec<f32> = d.iter().map(|&v| (f64::from(v) * FS) as f32).collect();
    let pm = measure_plane(&adu, w, h, &raw_opts(), None);
    assert_eq!(pm.seeds, 12, "the detection finds every star");
    assert_eq!(pm.stars.len(), 12);
    for s in &stars {
        let near = seeds_near(&pm, s.x, s.y, 2.0);
        assert_eq!(near.len(), 1, "one seed at ({}, {})", s.x, s.y);
        let o = &pm.stars[near[0]];
        assert!(o.reason.is_none() && o.fitted, "an accepted fit at ({}, {}): {:?}", s.x, s.y, o.reason);
        assert!(o.fit.flags.saturated() && !o.voter(), "flagged and no voter at ({}, {}): {o:?}", s.x, s.y);
    }
    assert_eq!(pm.refused.total(), 0, "{:?}", pm.refused);
    assert_eq!(pm.frame.voters, 0);
    assert!(pm.frame.fwhm_px.is_none() && pm.frame.fwhm_prepixel_px.is_none() && pm.frame.beta.is_none(), "{:?}", pm.frame);

    // the deleted test's given seeds, the plane's clip stated
    let seeds: Vec<Seed> = stars.iter().map(|s| Seed { x: s.x, y: s.y, peak: 0.9 * FS, flux: s.amp * FS }).collect();
    let given = FitStarsOptions { domain: Domain::RawAdu { clip: FS, full_scale: FS, gain_e_per_adu: Some(1.0) }, sat_level: Some(0.95 * FS), ..Default::default() };
    let out = fit_stars_at(&adu, w, h, &seeds, &given, None);
    assert_eq!(out.fits.len(), 12, "{:?}", out.refused);
    assert_eq!(out.refused.total(), 0);
    assert!(out.fits.iter().all(|f| f.flags.saturated() && !f.flags.voter()), "every given clipped star is flagged and votes for nothing");

    // the 42-star scene: every star an accepted flagged fit, in both domains
    let stars: Vec<MoffatStar> = (0..42)
        .map(|k| star(30.3 + 50.0 * (k % 7) as f64, 30.6 + 45.0 * (k / 7) as f64, 150_000.0 + 20_000.0 * (k % 6) as f64, 4.0))
        .collect();
    let flat = vignetting(W, H, 1.0, 0.08);
    let (raw, clipped) = raw_frame(W, H, &stars, &flat, Clip::Adc, 84);
    let cal = calibrate(&raw, &flat, 0.003, 84);
    let plane: Vec<f32> = raw.iter().map(|&v| v as f32).collect();
    for (pm, what) in [(measure_plane(&plane, W, H, &raw_opts(), None), "raw"), (measure_plane(&cal, W, H, &cal_opts(), None), "calibrated")] {
        assert_eq!(assert_clipped_flagged(&pm, &stars, &clipped, W, what), 42, "{what}");
        assert_eq!(pm.stars.len(), 42, "{what}");
        let accepted = pm.stars.iter().filter(|o| o.fit.flags.saturated() && o.reason.is_none() && o.fitted && !o.voter()).count();
        assert_eq!(accepted, 42, "{what}: accepted flagged fits, refused {:?}", pm.refused);
    }
}

/// The scenes of the deleted `star_measure/mod.rs` saturation tests (calibrated planes in `[0, 1]` units, the deleted helper's
/// default domain), measured through `measure_plane_by` with the production pass's own per-star saturation passed through
/// unchanged and kept for the test to read: the verdict that sets each flagged star's level.
fn measured_with_star_sat(data: &[f32], w: usize, h: usize) -> (PlaneMeasurement, StarSat) {
    let opts = MeasureOptions { domain: Domain::Calibrated { gain_e_per_unit: None, ceiling: None }, ..MeasureOptions::with_limit(1_000_000) };
    let mut kept = None;
    let pm = measure_plane_by(data, w, h, &opts, None, true, |_, s| {
        kept = Some(s.clone());
        s
    });
    (pm, kept.expect("the per-star test ran"))
}

/// The least and the greatest pixel of the 3 x 3 about `(x, y)` rounded, in working units.
fn span3(data: &[f32], w: usize, x: f64, y: f64) -> (f64, f64) {
    let (cx, cy) = (x.round() as usize, y.round() as usize);
    let v: Vec<f64> = (cy - 1..=cy + 1).flat_map(|yy| (cx - 1..=cx + 1).map(move |xx| f64::from(data[yy * w + xx]) * FS)).collect();
    (v.iter().copied().fold(f64::INFINITY, f64::min), v.iter().copied().fold(f64::NEG_INFINITY, f64::max))
}

/// Athenaeum issue #46: `the_capped_range_flags_a_small_core_star_beside_a_plateau_lifted_above_full_scale`. The deleted scene (a
/// 240 x 160 calibrated plane of sky 0.05: a small-core star of FWHM 2.6 at beta 4, amplitude 2.85, at (40.3, 40.7), and a full
/// plateau of alpha 3, amplitude 3.0, at (190, 120), both clipped at 0.95, then a vignetting flat 1 + 0.3 d^2 / 28900 about
/// (40, 40) that lifts the plateau to about 1.24, above full scale, and noise 0.002) through `measure_plane`, which detects its own
/// two seeds. Both are flagged SATURATED, fitted apart, and neither votes. The lifted plateau is the plane's one certified core, so
/// its clip sample (about 1.235) is the local clip of both seeds, above full scale, and their floor stands 1 % of the clip under it
/// (about 1.223), above the small-core star's 3 x 3 maximum (0.95): clause 3 cannot flag that star. Clause 1 does, on the star's own
/// range, the local clip less the sky (about 1.18), not the deleted test's range capped at full scale (`#35`: each star at the clip
/// read where it is): its 3 x 3 passes the plateau test on that range and its fit censored at the plateau's level reads about 2.9.
/// Each is flagged at a level under its own clipped pixels, so its list fit leaves them out: the small-core star's top, and every
/// pixel of the lifted plateau's 3 x 3 (the deleted test's `excluded >= 9`).
#[test]
fn a_small_core_star_beside_a_plateau_lifted_above_full_scale_is_flagged_on_the_measure_path() {
    let (w, h) = (240usize, 160usize);
    let small = MoffatStar { x: 40.3, y: 40.7, amp: 2.85, alpha_x: 2.99, alpha_y: 2.99, theta: 0.0 };
    let lifted = MoffatStar { x: 190.0, y: 120.0, amp: 3.0, alpha_x: 3.0, alpha_y: 3.0, theta: 0.0 };
    let mut data = moffat_field(w, h, &[small, lifted], 4.0, 0.05);
    for v in &mut data {
        *v = v.min(0.95);
    }
    for y in 0..h {
        for x in 0..w {
            let d2 = (x as f64 - 40.0).powi(2) + (y as f64 - 40.0).powi(2);
            data[y * w + x] *= (1.0 + 0.3 * d2 / 28900.0) as f32;
        }
    }
    add_noise(&mut data, 0.002, 3);
    let (pm, ss) = measured_with_star_sat(&data, w, h);
    assert_eq!(pm.seeds, 2, "the detection finds the two stars");
    assert_eq!(pm.sat_evidence, 1, "the lifted plateau is the one certified core");
    assert_eq!(pm.frame.voters, 0);
    let one = |s: &MoffatStar| -> usize {
        let near = seeds_near(&pm, s.x, s.y, 2.0);
        assert_eq!(near.len(), 1, "one seed at ({}, {})", s.x, s.y);
        near[0]
    };
    let (is, il) = (one(&small), one(&lifted));
    for (i, what) in [(is, "the small-core star"), (il, "the lifted plateau")] {
        let o = &pm.stars[i];
        assert!(o.reason.is_none() && o.clip_flagged() && !o.voter(), "{what}: flagged, fitted apart, no voter: {:?} {:?}", o.reason, o.fit.flags);
        assert!(o.sat_clip > FS && o.sat_floor < o.sat_clip, "{what}: the local clip {} above full scale, the floor {} under it", o.sat_clip, o.sat_floor);
    }
    assert_eq!(pm.stars[is].sat_clip.to_bits(), pm.stars[il].sat_clip.to_bits(), "the lifted core's clip is the small-core star's");
    let (small_lo, small_hi) = span3(&data, w, small.x, small.y);
    let (lifted_lo, _) = span3(&data, w, lifted.x, lifted.y);
    assert!(small_hi < pm.stars[is].sat_floor, "the premise: the small-core star's top {small_hi} lies under its floor {}", pm.stars[is].sat_floor);
    let level = |i: usize| match ss.verdict(i) {
        Verdict::Flagged { level } => level,
        other => panic!("seed {i} is not flagged: {other:?}"),
    };
    assert!(level(is) <= small_hi, "the small-core star's level {} leaves out its top {small_hi} (3 x 3 from {small_lo})", level(is));
    assert!(level(il) <= lifted_lo, "the lifted plateau's level {} leaves out its whole 3 x 3 (from {lifted_lo})", level(il));
}

/// Athenaeum issue #46: `a_full_clipped_plateau_is_censored_flagged_and_keeps_its_width`. The deleted scene (twelve Moffat stars of
/// alpha 3 and beta 4, FWHM 2.61, amplitude 3.0, on a 220 x 170 calibrated plane of sky 0.05, clipped at 0.95 with noise 0.002 added
/// after the clip, so nothing ties) through `measure_plane`, which detects its own seeds: all twelve are certified cores, each flagged
/// SATURATED at a level under every pixel of its 3 x 3 (the deleted test's `excluded >= 9`), fitted apart and not voting, and their
/// list fits, which leave those pixels out, read the width: the median |dF| / F under 3 %, the deleted test's bar on its verdict
/// fits (the head reads about 1.5 %). The scene's flags are held on the same stars in ADU too
/// (`an_all_clipped_field_lists_every_star_as_an_accepted_flagged_fit`); this test holds their width.
#[test]
fn twelve_full_clipped_plateaus_are_flagged_censored_and_keep_their_width_on_the_measure_path() {
    let (w, h) = (220usize, 170usize);
    let stars: Vec<MoffatStar> = (0..12)
        .map(|i| MoffatStar { x: 30.0 + (i % 4) as f64 * 50.0, y: 30.0 + (i / 4) as f64 * 50.0, amp: 3.0, alpha_x: 3.0, alpha_y: 3.0, theta: 0.0 })
        .collect();
    let mut data = moffat_field(w, h, &stars, 4.0, 0.05);
    for v in &mut data {
        *v = v.min(0.95);
    }
    add_noise(&mut data, 0.002, 5);
    let (pm, ss) = measured_with_star_sat(&data, w, h);
    assert_eq!(pm.seeds, 12, "the detection finds every star");
    assert_eq!(pm.sat_evidence, 12, "every star is a certified core");
    assert_eq!(pm.frame.voters, 0);
    let truth = 2.0 * 3.0 * (2f64.powf(0.25) - 1.0).sqrt();
    let mut err: Vec<f64> = stars
        .iter()
        .map(|s| {
            let near = seeds_near(&pm, s.x, s.y, 2.0);
            assert_eq!(near.len(), 1, "one seed at ({}, {})", s.x, s.y);
            let i = near[0];
            let o = &pm.stars[i];
            assert!(o.reason.is_none() && o.clip_flagged() && !o.voter(), "({}, {}): flagged, fitted apart, no voter: {:?}", s.x, s.y, o.reason);
            let (lo, _) = span3(&data, w, s.x, s.y);
            match ss.verdict(i) {
                Verdict::Flagged { level } => assert!(level <= lo, "({}, {}): the level {level} leaves out the whole 3 x 3 (from {lo})", s.x, s.y),
                other => panic!("({}, {}) is not flagged: {other:?}", s.x, s.y),
            }
            (o.fit.fwhm() / truth - 1.0).abs()
        })
        .collect();
    err.sort_by(f64::total_cmp);
    assert!(err[6] < 0.03, "median |dF|/F {} (each {err:?})", err[6]);
}

/// Athenaeum issue #46: plateau_clip_a_seed_inside_a_large_clipped_area_is_flagged_by_the_plateau_clip_clause. The deleted scene (a
/// 120 x 120 calibrated plane of sky 0.45 with a faint broad swell, 0.1 exp(-r^2 / 400), and a 6 px disc lifted by 0.5, clipped at
/// 0.95 with noise 0.002 added after the clip, so nothing ties) through `measure_plane`, which detects its own seeds: two, at (61, 61)
/// and (59, 59), both inside the clipped area. The measure path flags both SATURATED, fitted apart, and neither votes, and it does so
/// by the plateau clip alone. What reads that: the plane has no certified core and no tie (`sat_evidence` 0), so the floor is
/// infinite and clause 3 has nothing to flag by; a verdict does not name its clause, but a plateau's level is the verdict fit's
/// own, under every pixel of the seed's 3 x 3 (about 58 860 and 58 720 against pixels from about 62 000), where the other levels
/// are the floor or the full scale, so the level is the plateau clip's. The seeds' pixels (about 0.9487 and 0.9464) lie under the
/// plane maximum (about 0.9563): a plateau clip that asked for `pixel0 >= plane_max` would lose both, and this test fails under it.
#[test]
fn a_seed_inside_a_large_clipped_area_is_flagged_by_the_plateau_clip_on_the_measure_path() {
    let (w, h) = (120usize, 120usize);
    let mut data = vec![0.45f32; w * h];
    for y in 0..h {
        for x in 0..w {
            let r2 = (x as f64 - 60.0).powi(2) + (y as f64 - 60.0).powi(2);
            data[y * w + x] += (0.1 * (-(r2 / 400.0f64)).exp() + if r2 < 36.0 { 0.5 } else { 0.0 }) as f32;
        }
    }
    for v in &mut data {
        *v = v.min(0.95);
    }
    add_noise(&mut data, 0.002, 4);
    let (pm, ss) = measured_with_star_sat(&data, w, h);
    assert_eq!(pm.seeds, 2, "the detection finds the two centres of the clipped area");
    assert_eq!(pm.sat_evidence, 0, "no tie and no certified core: only the plateau clip can flag");
    assert_eq!(pm.frame.voters, 0);
    let plane_max = data.iter().copied().map(f64::from).fold(f64::NEG_INFINITY, f64::max);
    assert!((0.955..0.958).contains(&plane_max), "the plane maximum {plane_max}");
    for (i, o) in pm.stars.iter().enumerate() {
        let (cx, cy) = (o.seed.x.round() as usize, o.seed.y.round() as usize);
        assert!(cx.abs_diff(60) <= 1 && cy.abs_diff(60) <= 1, "seed {i} at ({}, {}) is inside the clipped area", o.seed.x, o.seed.y);
        let pixel0 = f64::from(data[cy * w + cx]);
        assert!((0.94..0.95).contains(&pixel0) && pixel0 < plane_max - 0.005, "seed {i}: centre pixel {pixel0} under the plane maximum {plane_max}");
        assert!(o.clip_flagged() && !o.voter(), "seed {i}: flagged SATURATED and not voting: {:?}", o.fit.flags);
        assert!(o.sat_floor.is_infinite(), "seed {i}: no floor for clause 3, got {}", o.sat_floor);
        let (lo, _) = span3(&data, w, o.seed.x, o.seed.y);
        match ss.verdict(i) {
            Verdict::Flagged { level } => assert!(level.is_finite() && level <= lo, "seed {i}: the plateau's level {level} leaves out the whole 3 x 3 (from {lo})"),
            other => panic!("seed {i} is not flagged: {other:?}"),
        }
    }
}

/// Athenaeum issue #46: `a_clipped_star_without_a_full_3x3_plateau_is_fitted_uncensored_and_still_flagged`. The deleted scene (a
/// 60 x 60 calibrated plane of sky 0.05 with one small-core star of FWHM 2.60 at beta 4, amplitude 2.85, at (30.3, 30.7), clipped
/// at 0.95 with noise 0.002 added after the clip, so nothing ties) through `measure_plane`, which detects its one seed. The deleted
/// test flagged the star by its amplitude on a fit that excluded no pixel; on the measure path it reads Clear, by #35's rule that
/// clause 1 counts only a fit censored on the star's own 3 x 3 (`docs/stacking/history.md`, #35 close). The plane has no tie and no
/// certified core (`sat_evidence` 0; the star's 3 x 3 is no plateau), so there is no floor and the star is judged at full scale:
/// its 3 x 3 maximum (about 0.954) lies under full scale, so the verdict's fit leaves no pixel out, and its amplitude, about 1.36 x
/// the full-scale range, would pass clause 1 only on that uncensored fit. Unflagged, it is fitted on all its pixels: the fit of
/// record goes to the Gaussian limit and reads FWHM about 3.62 against 2.60 (the deleted test's known limit, spec section 2.1),
/// is accepted and in the block, and does not vote, so the frame has no figure. The test fails when clause 1 counts an uncensored
/// fit (`sat.rs:574`).
#[test]
fn a_lone_clipped_star_without_a_full_plateau_reads_clear_uncensored_and_does_not_vote_on_the_measure_path() {
    let (w, h) = (60usize, 60usize);
    let mut data = moffat_field(w, h, &[MoffatStar { x: 30.3, y: 30.7, amp: 2.85, alpha_x: 2.99, alpha_y: 2.99, theta: 0.0 }], 4.0, 0.05);
    for v in &mut data {
        *v = v.min(0.95);
    }
    add_noise(&mut data, 0.002, 1);
    let (pm, ss) = measured_with_star_sat(&data, w, h);
    assert_eq!(pm.seeds, 1, "the detection finds the one star");
    assert_eq!(pm.sat_evidence, 0, "no tie and no certified core: no clip evidence");
    let o = &pm.stars[0];
    assert!((o.seed.x - 30.3).abs() < 1.0 && (o.seed.y - 30.7).abs() < 1.0, "the seed at ({}, {})", o.seed.x, o.seed.y);
    let (_, hi) = span3(&data, w, o.seed.x, o.seed.y);
    assert!(hi > 0.94 * FS && hi < FS, "the 3 x 3 reaches the clip ({hi}) and stays under full scale, so nothing is censored");
    assert!(o.sat_floor.is_infinite(), "no floor, got {}", o.sat_floor);
    assert_eq!(ss.verdict(0), Verdict::Clear, "clause 1 does not count the uncensored fit");
    assert!(!o.clip_flagged() && o.reason.is_none(), "an accepted fit, not flagged: {:?} {:?}", o.reason, o.fit.flags);
    let range = FS - 0.05 * FS;
    assert!(o.fit.amplitude > 1.3 * range, "the uncensored fit's amplitude {} over the full-scale range {range}", o.fit.amplitude);
    assert!(o.fit.flags.gaussian() && o.fit.flags.block(), "fitted at the Gaussian limit, in the block: {:?}", o.fit.flags);
    assert!((3.4..3.8).contains(&o.fit.fwhm()), "the uncensored fit's FWHM {} against 2.60", o.fit.fwhm());
    assert!(!o.voter(), "the star does not vote");
    assert_eq!(pm.frame.voters, 0);
    assert!(pm.frame.fwhm_px.is_none(), "no frame figure: {:?}", pm.frame.fwhm_px);
}
