//! Frames that are not plain raw lights, and inputs at the edge of what a caller can hand over: each scene has a known
//! truth, and each test failed before the repair it stands for (Athenaeum issue #143).

use super::analysis_mode::{measure_raw_frame, FrameOptions, FrameSummary};
use super::night_gain::{cells_gain, pair_cells};
use super::raw::{RawFrame, RawPlanes};
use super::seeds::{halfmax_width, knot_metrics};
use super::*;
use crate::geometry::ransac::SplitMix64;
use crate::test_support::{add_noise, moffat_field, MoffatStar};
use crate::BayerPattern;

const RAW: Domain = Domain::RawAdu { clip: f64::INFINITY, full_scale: 65535.0, gain_e_per_adu: None };

fn frame(planes: RawPlanes, w: usize, h: usize, domain: Domain) -> RawFrame {
    RawFrame { planes, w, h, domain, flip_vertical: false, channels: 1 }
}

fn alpha(fwhm: f64, beta: f64) -> f64 {
    fwhm / (2.0 * (2f64.powf(1.0 / beta) - 1.0).sqrt())
}

fn round_star(x: f64, y: f64, amp: f64, fwhm: f64, beta: f64) -> MoffatStar {
    let a = alpha(fwhm, beta);
    MoffatStar { x, y, amp, alpha_x: a, alpha_y: a, theta: 0.0 }
}

/// The stars of a frame, one in each cell of a grid of `pitch` px, `margin` px from the edge, their peaks spread evenly in
/// the logarithm between `lo` and `hi`.
fn star_grid((w, h): (usize, usize), margin: f64, pitch: f64, (lo, hi): (f64, f64), fwhm: f64, seed: u64) -> Vec<MoffatStar> {
    let mut rng = SplitMix64(seed);
    let across = |n: usize| ((n as f64 - 2.0 * margin) / pitch) as usize;
    let mut stars = Vec::new();
    for j in 0..across(h) {
        for i in 0..across(w) {
            let x = margin + (i as f64 + 0.3 + 0.4 * rng.next_f64()) * pitch;
            let y = margin + (j as f64 + 0.3 + 0.4 * rng.next_f64()) * pitch;
            stars.push(round_star(x, y, lo * (hi / lo).powf(rng.next_f64()), fwhm, 3.0));
        }
    }
    stars
}

fn bilinear(t: f64) -> f64 {
    (1.0 - t.abs()).max(0.0)
}

fn bicubic(t: f64) -> f64 {
    match t.abs() {
        t if t <= 1.0 => 1.5 * t.powi(3) - 2.5 * t * t + 1.0,
        t if t < 2.0 => -0.5 * t.powi(3) + 2.5 * t * t - 4.0 * t + 2.0,
        _ => 0.0,
    }
}

fn lanczos3(t: f64) -> f64 {
    let p = std::f64::consts::PI * t;
    match t.abs() {
        t if t < 1e-9 => 1.0,
        t if t < 3.0 => 3.0 * p.sin() * (p / 3.0).sin() / (p * p),
        _ => 0.0,
    }
}

/// The plane as a registration program writes it: moved by `(mx + fx, my + fy)` px, resampled with the kernel, and exactly
/// 0 where it holds no image.
fn registered(d: &[f32], (w, h): (usize, usize), (mx, my): (usize, usize), (fx, fy): (f64, f64), k: fn(f64) -> f64) -> Vec<f32> {
    let taps = |f: f64| -> Vec<f64> {
        let t: Vec<f64> = (-2..=3).map(|i| k(f64::from(i) + f)).collect();
        let sum: f64 = t.iter().sum();
        t.iter().map(|v| v / sum).collect()
    };
    let (kx, ky) = (taps(fx), taps(fy));
    let mut out = vec![0.0f32; w * h];
    for y in my + 2..h {
        for x in mx + 2..w {
            let (sx, sy) = (x - mx, y - my);
            if sx + 3 >= w || sy + 3 >= h {
                continue;
            }
            let mut sum = 0.0;
            for (j, b) in ky.iter().enumerate() {
                for (i, a) in kx.iter().enumerate() {
                    sum += a * b * f64::from(d[(sy + j - 2) * w + sx + i - 2]);
                }
            }
            out[y * w + x] = sum as f32;
        }
    }
    out
}

fn scatter(v: &[f32], keep: impl Fn(usize) -> bool) -> f64 {
    let v: Vec<f64> = v.iter().enumerate().filter(|(i, _)| keep(*i)).map(|(_, &v)| f64::from(v)).collect();
    let mean = v.iter().sum::<f64>() / v.len() as f64;
    (v.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / v.len() as f64).sqrt()
}

fn near(got: f64, want: f64, part: f64, what: &str) {
    assert!((got / want - 1.0).abs() <= part, "{what}: {got} for {want}, allowed {part}");
}

/// R30 and R31: a registered mono frame has the noise, the stars and the figures of its image, whatever the kernel and
/// however wide the empty border: no false star, no star lost, the pixels' own scatter as the noise.
#[test]
fn a_registered_frame_measures_as_the_image_it_holds() {
    let (w, h) = (1100, 900);
    let stars = star_grid((w, h), 40.0, 48.0, (150.0, 8000.0), 3.4, 5);
    let mut noise = vec![0.0f32; w * h];
    add_noise(&mut noise, 12.0, 9);
    let sky = moffat_field(w, h, &stars, 3.0, 1000.0);
    let light: Vec<f32> = sky.iter().zip(&noise).map(|(s, n)| s + n).collect();
    let domain = Domain::RawAdu { clip: f64::INFINITY, full_scale: 65535.0, gain_e_per_adu: Some(100.0) };
    let opts = FrameOptions::default();
    let raw = measure_raw_frame(&frame(RawPlanes::Mono(light.clone()), w, h, domain), &opts, None);
    let raw = (FrameSummary::from_measurement(&raw, &opts), raw);
    for (name, k) in [("bilinear", bilinear as fn(f64) -> f64), ("bicubic", bicubic), ("lanczos3", lanczos3)] {
        for f in [(0.3, 0.7), (0.5, 0.5)] {
            let (mx, my) = (150, 90);
            let own = registered(&noise, (w, h), (mx, my), f, k);
            let own = scatter(&own, |i| own[i] != 0.0);
            let moved = registered(&light, (w, h), (mx, my), f, k);
            let pm = measure_raw_frame(&frame(RawPlanes::Mono(moved), w, h, domain), &opts, None);
            let s = FrameSummary::from_measurement(&pm, &opts);
            let what = format!("{name} {f:?}");
            let at = |s: &MoffatStar| (s.x + mx as f64 - f.0, s.y + my as f64 - f.1);
            let false_seeds = pm
                .stars
                .iter()
                .filter(|o| !stars.iter().any(|t| (at(t).0 - o.seed.x).hypot(at(t).1 - o.seed.y) < 3.0))
                .count();
            assert_eq!(false_seeds, 0, "{what}: seeds with no star");
            let inside: Vec<_> = stars.iter().filter(|s| at(s).0 < w as f64 - 8.0 && at(s).1 < h as f64 - 8.0).collect();
            let found = inside
                .iter()
                .filter(|t| pm.stars.iter().any(|o| (at(t).0 - o.seed.x).hypot(at(t).1 - o.seed.y) < 3.0))
                .count();
            assert!(found as f64 >= 0.97 * inside.len() as f64, "{what}: {found} of {} stars", inside.len());
            near(pm.noise.sigma, own, 0.05, &format!("{what} noise"));
            near(pm.sky.median, 1000.0, 0.002, &format!("{what} sky"));
            // the stars that moved out of the frame are no part of the median: the figures are compared, not equal
            near(s.median_snr.unwrap(), raw.0.median_snr.unwrap(), 0.12, &format!("{what} SNR"));
        }
    }
    near(raw.1.noise.sigma, 12.0, 0.02, "the raw frame's noise");
}

/// What the empty border is: exact zeros in every plane, joined to an edge. Neither a clipped sky nor a hole in the image is
/// one, and a plane without a border is handed back untouched.
#[test]
fn the_empty_border_is_the_zeros_joined_to_an_edge() {
    let (w, h) = (300usize, 200usize);
    let covered = |planes: &[Vec<f32>]| {
        domain::covered_pixels(planes.len(), w, h, |p| Ok::<_, ()>(std::borrow::Cow::Borrowed(&planes[p][..]))).unwrap()
    };
    let image = |inside: &dyn Fn(f64, f64) -> bool| -> Vec<f32> {
        (0..w * h).map(|i| if inside((i % w) as f64, (i / w) as f64) { 100.0 } else { 0.0 }).collect()
    };
    // turned by 12 degrees and moved: every pixel outside, and none inside
    let (s, c) = 12f64.to_radians().sin_cos();
    let turned = |x: f64, y: f64| {
        let (x, y) = (x - 160.0, y - 90.0);
        (x * c + y * s).abs() < 130.0 && (y * c - x * s).abs() < 80.0
    };
    let mut d = image(&turned);
    for y in 80..90 {
        for x in 100..200 {
            d[y * w + x] = 0.0;
        }
    }
    let want: Vec<bool> = (0..w * h).map(|i| turned((i % w) as f64, (i / w) as f64)).collect();
    assert_eq!(covered(&[d.clone()]), Some(want), "a turned image with a hole in it");
    // one row and three columns
    let moved = image(&|x, y| y >= 1.0 && x < 297.0);
    assert_eq!(covered(&[moved.clone()]).unwrap().iter().filter(|&&c| !c).count(), w + 3 * h - 3);
    // a colour image: 0 in one plane is a colour, 0 in all three is no image
    let other = image(&|_, y| y >= 1.0);
    assert_eq!(covered(&[moved.clone(), other.clone(), moved.clone()]).unwrap().iter().filter(|&&c| !c).count(), w);
    assert_eq!(covered(&[moved.clone(), vec![5.0; w * h], moved]), None);
    // a sky of which half, and four fifths, is clipped at 0; a canvas with nothing on it
    for level in [0.0, -0.84] {
        let mut sky = vec![level; w * h];
        add_noise(&mut sky, 1.0, 12);
        sky.iter_mut().for_each(|v| *v = v.max(0.0));
        assert_eq!(covered(&[sky]), None, "a sky of {level} sigma clipped at 0");
    }
    assert_eq!(covered(&[vec![0.0; w * h]]), None);
}

/// R36: the same calibrated scene on a sky just above zero, on one of a few noise widths and on a real one. The stars are
/// there in all three, and a sky that the noise cannot come from gives no gain.
#[test]
fn a_calibrated_frame_with_its_sky_near_zero_keeps_its_stars() {
    let (w, h) = (900, 700);
    let sigma = 0.0004f32;
    let stars = star_grid((w, h), 40.0, 48.0, (0.01, 0.3), 3.4, 3);
    let mut noise = vec![0.0f32; w * h];
    add_noise(&mut noise, sigma, 4);
    let opts = FrameOptions::default();
    let measured = |pedestal: f32| {
        let mut d = moffat_field(w, h, &stars, 3.0, pedestal);
        d.iter_mut().zip(&noise).for_each(|(v, n)| *v += n);
        measure_raw_frame(&frame(RawPlanes::Mono(d), w, h, Domain::Calibrated { gain_e_per_unit: None, ceiling: None }), &opts, None)
    };
    // the last two stand on either side of the sky from which on the ratio is taken: (sky / noise)² = ln 2 = 0.69
    for (pedestal, electrons, source) in
        [(0.02, 0.01, GainSource::None), (0.3, 0.14, GainSource::None), (0.72, 0.64, GainSource::None), (0.79, 0.76, GainSource::SkyRatio)]
    {
        let pm = measured(pedestal * sigma);
        let (sky, noise) = (pm.sky.median * pm.working_scale, pm.noise.sigma);
        assert!(((sky / noise).powi(2) - electrons).abs() < 0.02, "a sky of {pedestal} sigma: {}", (sky / noise).powi(2));
        assert_eq!(pm.gain_source, source, "a sky of {pedestal} sigma");
        match pm.gain {
            Some(g) => near(g, sky / (noise * noise), 1e-9, "the ratio"),
            None => assert_eq!(source, GainSource::None),
        }
        let s = FrameSummary::from_measurement(&pm, &opts);
        // the ratio is far too low a gain here, and takes the faintest stars' votes
        let voters = if source == GainSource::None { 0.98 } else { 0.85 };
        assert!(s.voters as f64 > voters * stars.len() as f64, "a sky of {pedestal} sigma: {} of {} stars", s.voters, stars.len());
        near(s.median_fwhm.unwrap(), 3.4, 0.03, "FWHM");
    }
    assert_eq!(measured(50.0 * sigma).gain_source, GainSource::SkyRatio);
}

/// A raw frame of `gain` e⁻/ADU over an offset of 500 ADU, 3 e⁻ of read noise, whole ADU.
fn exposed(level: Vec<f32>, gain: f64, seed: u64) -> Vec<f32> {
    let mut n = vec![0.0f32; level.len()];
    add_noise(&mut n, 1.0, seed);
    let e = |l: f32, n: f32| {
        let e = f64::from(l) * gain;
        ((e + (e + 9.0).sqrt() * f64::from(n)) / gain + 500.0).round() as f32
    };
    level.iter().zip(&n).map(|(&l, &n)| e(l, n)).collect()
}

/// R35: what the stars' SNR is worth on a frame that states no gain, against the same stars with the camera's gain stated. On
/// a gradient it is the same. A flat sky holds little to read a gain from: the SNR is a rough one, within a third. The stars
/// in the cells used to pass for a slope, and the SNR came out 0.59 of the truth on each of these flat frames.
#[test]
fn the_snr_of_a_frame_that_states_no_gain_is_near_the_truth() {
    let (w, h, gain) = (1280, 1024, 0.25);
    let stars = star_grid((w, h), 12.0, 21.0, (15.0, 12000.0), 3.4, 21);
    let ratio = |level: Vec<f32>, seed: u64| {
        let d = exposed(level, gain, seed);
        let read = |stated: Option<f64>| {
            let domain = Domain::RawAdu { clip: f64::INFINITY, full_scale: 65535.0, gain_e_per_adu: stated };
            measure_raw_frame(&frame(RawPlanes::Mono(d.clone()), w, h, domain), &FrameOptions::default(), None)
        };
        let (own, truth) = (read(None), read(Some(gain)));
        assert_eq!(own.stars.len(), truth.stars.len());
        let mut r: Vec<f64> = own.stars.iter().zip(&truth.stars).map(|(o, t)| o.fit.snr / t.fit.snr).collect();
        super::robust::median_f64(&mut r)
    };
    for seed in 1..4 {
        near(ratio(moffat_field(w, h, &stars, 3.0, 800.0), seed), 1.0, 0.33, &format!("SNR under a flat sky, seed {seed}"));
    }
    let mut level = moffat_field(w, h, &stars, 3.0, 0.0);
    level.iter_mut().enumerate().for_each(|(i, v)| *v += 500.0 + 900.0 * (i % w) as f32 / w as f32);
    near(ratio(level, 1), 1.0, 0.02, "SNR over a gradient");
}

/// R33: the light and the half-light radius of the same stars do not depend on whether five of them stand alone.
#[test]
fn the_half_light_radius_does_not_need_five_lone_stars() {
    let (w, h, fwhm) = (640, 480, 5.0);
    let domain = Domain::RawAdu { clip: f64::INFINITY, full_scale: 65535.0, gain_e_per_adu: Some(1.0) };
    // twelve stars far from each other; then each with a companion within 6 FWHM, which leaves none alone
    let lone: Vec<MoffatStar> =
        (0..12).map(|k| round_star(95.3 + 148.4 * (k % 4) as f64, 90.6 + 148.7 * (k / 4) as f64, 4000.0 + 500.0 * k as f64, fwhm, 3.0)).collect();
    let mut paired = lone.clone();
    paired.extend(lone.iter().map(|s| MoffatStar { x: s.x + 24.0, ..*s }));
    let opts = FrameOptions::default();
    for mosaic in [false, true] {
        let read = |stars: &[MoffatStar]| {
            let mut d = moffat_field(w, h, stars, 3.0, 1000.0);
            add_noise(&mut d, 8.0, 2);
            let planes = if mosaic { RawPlanes::Cfa { mosaic: d, pattern: BayerPattern::Rggb } } else { RawPlanes::Mono(d) };
            let pm = measure_raw_frame(&frame(planes, w, h, domain), &opts, None);
            let c = if mosaic { pm.reported_aperture_correction } else { pm.aperture_correction };
            (c, pm)
        };
        let ((c, pa), (none, pb)) = (read(&lone), read(&paired));
        assert!(c.is_some() && none.is_none(), "mosaic {mosaic}: {c:?}, {none:?}");
        // half of a Moffat's light: r = alpha sqrt(2^(1 / (beta - 1)) - 1)
        let truth = alpha(fwhm, 3.0) * (2f64.sqrt() - 1.0).sqrt();
        let hfr = |pm: &PlaneMeasurement| {
            let mut v: Vec<f64> = lone
                .iter()
                .filter_map(|s| pm.stars.iter().find(|o| (o.seed.x - s.x).hypot(o.seed.y - s.y) < 2.0))
                .map(|o| o.fit.hfr)
                .collect();
            super::robust::median_f64(&mut v)
        };
        near(hfr(&pa), truth, 0.04, "half-light radius of lone stars");
        near(hfr(&pb), truth, 0.06, "half-light radius of paired stars");
        if !mosaic {
            let flux = |pm: &PlaneMeasurement| pm.frame.flux_median.unwrap();
            near(flux(&pb), flux(&pa), 0.06, "flux");
        }
    }
}

/// R34: the angle is periodic, so no star may end at a limit of it: every elongated star reads its own axis.
#[test]
fn an_elongated_star_reads_its_own_axis() {
    let (w, h) = (640, 640);
    let (major, minor, beta) = (1.79, 1.432, 1.6);
    let mut stars = Vec::new();
    for k in 0..144usize {
        let (x, y) = (45.0 + 50.0 * (k % 12) as f64, 45.0 + 50.0 * (k / 12) as f64);
        stars.push(MoffatStar {
            x: x + 0.1 * (k % 7) as f64,
            y: y + 0.13 * (k % 5) as f64,
            amp: 20000.0,
            alpha_x: alpha(major, beta),
            alpha_y: alpha(minor, beta),
            theta: (7.0 + 13.0 * k as f64).to_radians() % std::f64::consts::PI,
        });
    }
    // the light each pixel collects: the mean over 8 x 8 points of it
    let mut d = vec![0.0f32; w * h];
    for k in 0..64 {
        let (ox, oy) = (f64::from(k % 8) / 8.0 - 0.4375, f64::from(k / 8) / 8.0 - 0.4375);
        let at: Vec<MoffatStar> = stars.iter().map(|s| MoffatStar { x: s.x - ox, y: s.y - oy, ..*s }).collect();
        d.iter_mut().zip(moffat_field(w, h, &at, beta, 1000.0)).for_each(|(v, p)| *v += p / 64.0);
    }
    add_noise(&mut d, 5.0, 3);
    let seeds: Vec<Seed> = stars.iter().map(|s| Seed { x: s.x, y: s.y, peak: 20000.0, flux: 20000.0 }).collect();
    let opts = FitStarsOptions { gain_e_per_working_adu: Some(1.0), domain: RAW, ..Default::default() };
    let out = fit_stars_at(&d, w, h, &seeds, &opts, None);
    assert!(out.fits.len() >= 140, "{} stars fitted", out.fits.len());
    for (f, &i) in out.fits.iter().zip(&out.fit_seeds) {
        let off = (f.theta - stars[i].theta).rem_euclid(std::f64::consts::PI);
        let off = off.min(std::f64::consts::PI - off).to_degrees();
        assert!(off < 8.0, "star {i}: {off} degrees off");
        near(f.fwhm_y.min(f.fwhm_x) / f.fwhm_x.max(f.fwhm_y), 0.8, 0.05, "axis ratio");
    }
}

/// R92: the background of a strip follows its sky along the strip.
#[test]
fn a_strips_background_follows_its_sky() {
    for (w, h) in [(1024, 100), (100, 1024)] {
        let along = |i: usize| if w > h { i % w } else { i / w };
        let mut d: Vec<f32> = (0..w * h).map(|i| 1000.0 + 2000.0 * along(i) as f32 / 1024.0).collect();
        add_noise(&mut d, 10.0, 8);
        let sky = domain::background_mesh(&d, w, h, None, false).background.unwrap();
        // away from the ends, where the filter over neighbouring cells holds the outermost level back
        for at in [320, 512, 704] {
            let v: Vec<f32> = (0..w * h).filter(|&i| along(i).abs_diff(at) < 16).map(|i| sky[i]).collect();
            let mean = v.iter().sum::<f32>() / v.len() as f32;
            let truth = 1000.0 + 2000.0 * at as f32 / 1024.0;
            assert!((mean - truth).abs() < 40.0, "{w} x {h} at {at}: {mean} for {truth}");
        }
    }
}

/// R94: a star reads the same in any unit of the plane.
#[test]
fn a_star_reads_the_same_in_any_unit() {
    let (w, h) = (96, 96);
    let mut d = moffat_field(w, h, &[MoffatStar { alpha_y: 2.4, theta: 0.4, ..round_star(47.3, 48.1, 5000.0, 3.4, 3.0) }], 3.0, 500.0);
    add_noise(&mut d, 5.0, 6);
    let read = |k: f64| {
        let d: Vec<f32> = d.iter().map(|&v| (f64::from(v) * k) as f32).collect();
        let domain = Domain::RawAdu { clip: f64::INFINITY, full_scale: 65535.0 * k, gain_e_per_adu: Some(1.0 / k) };
        let opts = FitStarsOptions { gain_e_per_working_adu: Some(1.0 / k), domain, ..Default::default() };
        let peak = 5000.0 * k;
        fit_stars_at(&d, w, h, &[Seed { x: 47.0, y: 48.0, peak, flux: peak }], &opts, None).fits[0]
    };
    let one = read(1.0);
    for k in [1e6, 1e9, 1e12] {
        let f = read(k);
        near(f.fwhm_x, one.fwhm_x, 1e-3, &format!("width at {k}"));
        near(f.beta, one.beta, 5e-3, &format!("beta at {k}"));
    }
}

/// R102: a pixel that is no number does not hide the level the frame clips at.
#[test]
fn a_nan_pixel_does_not_hide_the_clipped_level() {
    let (w, h) = (1040, 1024);
    let light = |seed: u64| {
        // in a quarter of the frame every cell climbs through the clip
        let level = |x: usize| if x < 768 { 400.0 + x as f32 } else { 55000.0 + 230.0 * (x % 64) as f32 };
        let mut d = exposed((0..w * h).map(|i| level(i % w)).collect(), 2.0, seed);
        d.iter_mut().for_each(|v| *v = v.min(65535.0));
        d
    };
    let gain = |nan: bool| {
        let read = |seed| {
            let mut d = light(seed);
            if nan {
                d[w * h - 1] = f32::NAN;
            }
            let domain = Domain::RawAdu { clip: 65535.0, full_scale: 65535.0, gain_e_per_adu: None };
            frame(RawPlanes::Mono(d), w, h, domain)
        };
        let cells = pair_cells(&read(1), &read(2), None);
        (cells.len(), cells_gain(&cells).unwrap())
    };
    assert_eq!(gain(true).0, gain(false).0);
    near(gain(true).1, gain(false).1, 1e-6, "the gain");
}

/// R32: a frame too small for the noise estimate has no noise and no stars, like any other frame without them.
#[test]
fn a_frame_of_one_or_two_pixels_measures_nothing() {
    for (w, h) in [(1, 1), (1, 50), (50, 1), (2, 2), (2, 300), (300, 2), (0, 0), (0, 9)] {
        let d = vec![1000.0f32; w * h];
        for planes in [RawPlanes::Mono(d.clone()), RawPlanes::Rgb([d.clone(), d.clone(), d.clone()])] {
            let pm = measure_raw_frame(&frame(planes, w, h, RAW), &FrameOptions::default(), None);
            assert_eq!((pm.stars.len(), pm.noise.source), (0, NoiseSource::None), "{w} x {h}");
        }
    }
    for (w, h) in [(1, 1), (1, 8), (2, 2), (4, 4), (5, 60)] {
        let planes = RawPlanes::Cfa { mosaic: vec![1000.0f32; w * h], pattern: BayerPattern::Rggb };
        let pm = measure_raw_frame(&frame(planes, w, h, RAW), &FrameOptions::default(), None);
        assert_eq!(pm.stars.len(), 0, "a mosaic of {w} x {h}");
    }
}

/// R100, R105, R110: a position that no plane holds, a plane or a mask that is too short: nothing is measured there.
#[test]
fn what_no_plane_holds_is_not_measured() {
    let (w, h) = (128, 96);
    let mut d = moffat_field(w, h, &[round_star(60.0, 48.0, 5000.0, 3.4, 3.0)], 3.0, 500.0);
    add_noise(&mut d, 5.0, 6);
    let opts = FitStarsOptions { domain: RAW, ..Default::default() };
    let seed = |x: f64, y: f64| Seed { x, y, peak: 5000.0, flux: 5000.0 };
    for far in [f64::INFINITY, f64::NEG_INFINITY, f64::NAN, 1e19, -1e19, 9.3e18] {
        for s in [seed(far, 48.0), seed(60.0, far)] {
            let out = fit_stars_at(&d, w, h, &[seed(60.0, 48.0), s], &opts, None);
            assert_eq!(out.fits.len(), 1, "{far}");
            assert_eq!(halfmax_width(&d, w, h, s.x, s.y, 8, None), None);
            assert!(!(knot_metrics(&d, None, w, h, s.x, s.y, 3.4, 5.0).snr > 0.0), "{far}");
        }
    }
    let short = &d[..w * h - 1];
    let out = fit_stars_at(short, w, h, &[seed(60.0, 48.0)], &opts, None);
    assert_eq!((out.fits.len(), out.seeds), (0, 0), "a plane without its last pixel");
    let mask = vec![true; w * h - w * 60];
    assert_eq!(halfmax_width(&d, w, h, 60.0, 48.0, 8, Some(&mask)), None, "a short mask");
}

/// R101: the widths of a mosaic's detection are in the mosaic's own pixels, as every width of its measurement is.
#[test]
fn a_mosaics_detection_reports_its_own_pixels() {
    let (w, h) = (900, 700);
    let stars = star_grid((w, h), 60.0, 96.0, (2000.0, 9000.0), 10.0, 5);
    let mut d = moffat_field(w, h, &stars, 3.0, 1000.0);
    add_noise(&mut d, 8.0, 2);
    let planes = RawPlanes::Cfa { mosaic: d, pattern: BayerPattern::Rggb };
    let pm = measure_raw_frame(&frame(planes, w, h, RAW), &FrameOptions::default(), None);
    near(pm.detection.unwrap().envelope.fwhm_px, 10.0, 0.15, "the detection's width");
}
