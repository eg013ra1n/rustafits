//! A plane on a canvas larger than what it covers (Athenaeum issue #129): the noise, the sky, the star list and the
//! figures are those of the covered pixels, whatever the canvas holds around them.

use super::domain::{noise_model, sky_level, NoiseSource};
use super::*;
use crate::stats::ScaleEstimator;
use crate::test_support::{add_noise, moffat_field, MoffatStar};

const SKY: f64 = 0.02;
const SIGMA: f32 = 0.0004;
/// The canvas the frame lies in the middle of.
const CW: usize = 1600;
const CH: usize = 1300;

/// A calibrated field over the whole canvas: 0.02 of sky, Gaussian noise, a star every 53 x 47 px.
fn field() -> (Vec<f32>, Vec<(f64, f64)>) {
    let mut at = Vec::new();
    let mut stars = Vec::new();
    for j in 0..CH / 47 {
        for i in 0..CW / 53 {
            let k = j * 31 + i * 7;
            let (x, y) = (26.0 + 53.0 * i as f64 + 0.13 * (k % 7) as f64, 23.0 + 47.0 * j as f64 + 0.11 * (k % 5) as f64);
            at.push((x, y));
            stars.push(MoffatStar { x, y, amp: 0.02 + 0.01 * (k % 11) as f64, alpha_x: 2.6, alpha_y: 2.6, theta: 0.0 });
        }
    }
    let mut d = moffat_field(CW, CH, &stars, 3.0, SKY as f32);
    add_noise(&mut d, SIGMA, 129);
    (d, at)
}

/// `plane` with `fill` outside `mask`.
fn filled(plane: &[f32], mask: &[bool], fill: f32) -> Vec<f32> {
    plane.iter().zip(mask).map(|(&v, &k)| if k { v } else { fill }).collect()
}

/// The canvas pixels of a `fw x fh` frame turned by `deg` about the canvas' centre.
fn turned(fw: f64, fh: f64, deg: f64) -> Vec<bool> {
    let (s, c) = deg.to_radians().sin_cos();
    (0..CW * CH)
        .map(|i| {
            let (x, y) = ((i % CW) as f64 - CW as f64 / 2.0, (i / CW) as f64 - CH as f64 / 2.0);
            (x * c + y * s).abs() < fw / 2.0 && (y * c - x * s).abs() < fh / 2.0
        })
        .collect()
}

fn opts(mask: Option<Vec<bool>>) -> MeasureOptions {
    MeasureOptions { mask, pixel_noise: PixelNoise::Mixed, ..MeasureOptions::with_limit(9000) }
}

/// No mask and a mask with every pixel present are the same bits, in the preparation and in the whole measurement.
#[test]
fn an_all_present_mask_changes_no_bit() {
    let (d, _) = field();
    let all = vec![true; CW * CH];
    let working = to_working_units(&d, &Domain::default());
    let (a, _) = noise_model(&working, CW, CH, None, None);
    let (b, _) = noise_model(&working, CW, CH, Some(&all), None);
    assert_eq!(format!("{a:?}"), format!("{b:?}"));
    for est in [ScaleEstimator::Bwmv, ScaleEstimator::Mad, ScaleEstimator::AvgDev] {
        let a = sky_level(&d, CW, CH, None, &Domain::default(), est);
        let b = sky_level(&d, CW, CH, Some(&all), &Domain::default(), est);
        assert_eq!(format!("{a:?}"), format!("{b:?}"));
    }
    // f64's Debug prints the shortest text that reads back to the same bits
    let whole = measure_plane(&d, CW, CH, &opts(None), None);
    let masked = measure_plane(&d, CW, CH, &opts(Some(all)), None);
    assert!(whole.stars.len() > 500, "{}", whole.stars.len());
    assert_eq!(format!("{whole:?}"), format!("{masked:?}"));
}

/// The noise and the sky of a covered area are the input's, square to the canvas or turned, down to a few percent of the
/// canvas; what the canvas holds outside is not read, to the bit.
#[test]
fn the_noise_and_the_sky_are_the_covered_pixels() {
    let (d, _) = field();
    for (fw, fh, deg) in [(1600.0, 1300.0, 0.0), (800.0, 650.0, 0.0), (320.0, 260.0, 0.0), (800.0, 650.0, 45.0), (320.0, 260.0, 45.0)] {
        let mask = turned(fw, fh, deg);
        let read = |fill: f32| {
            let p = filled(&d, &mask, fill);
            let working = to_working_units(&p, &Domain::default());
            let n = noise_model(&working, CW, CH, Some(&mask), None).0;
            (n, sky_level(&p, CW, CH, Some(&mask), &Domain::default(), ScaleEstimator::Bwmv))
        };
        let (n, sky) = read(0.0);
        for other in [f32::NAN, 0.9] {
            assert_eq!(format!("{:?}", read(other)), format!("{:?}", (n, sky)), "{fw} x {fh} at {deg}: fill {other}");
        }
        assert_eq!(n.source, NoiseSource::Mrs);
        let sigma = n.sigma / f64::from(ADU_SCALE) / f64::from(SIGMA);
        assert!((sigma - 1.0).abs() < 0.03, "{fw} x {fh} at {deg}: sigma {sigma} of the input's");
        assert!((sky.median - SKY).abs() < 0.2 * f64::from(SIGMA), "{fw} x {fh} at {deg}: sky {}", sky.median);
    }
    // the defect: the same plane read without its mask has no wavelet noise (the zeros' own is the floor)
    let mask = turned(320.0, 260.0, 0.0);
    let working: Vec<f32> = to_working_units(&filled(&d, &mask, 0.0), &Domain::default()).into_owned();
    let n = noise_model(&working, CW, CH, None, None).0;
    assert_ne!(n.source, NoiseSource::Mrs, "{n:?}");
}

/// Too little covered area to have a noise is said, never read as one: under 100 whole supports the source is not MRS,
/// and with nothing covered there is none at all.
#[test]
fn a_covered_area_too_small_to_have_a_noise_says_so() {
    let (d, _) = field();
    for (fw, fh) in [(12.0, 12.0), (3.0, 1200.0), (0.0, 0.0)] {
        let mask = turned(fw, fh, 0.0);
        let working = to_working_units(&d, &Domain::default()).into_owned();
        let n = noise_model(&working, CW, CH, Some(&mask), None).0;
        assert_ne!(n.source, NoiseSource::Mrs, "{fw} x {fh}: {n:?}");
        if fw == 0.0 {
            assert_eq!((n.source, n.sigma), (NoiseSource::None, 0.0));
        }
    }
}

/// The stars of a covered area are the ones that lie in it: every one well inside is found, and the edge, straight or
/// slanted, seeds none of its own.
#[test]
fn the_star_list_is_the_covered_fields_and_the_edge_seeds_none() {
    let (d, at) = field();
    for (fw, fh, deg) in [(800.0, 650.0, 0.0), (800.0, 650.0, 45.0), (420.0, 340.0, 30.0)] {
        let mask = turned(fw, fh, deg);
        let inner = turned(fw - 24.0, fh - 24.0, deg);
        let m = measure_plane(&filled(&d, &mask, 0.0), CW, CH, &opts(Some(mask)), None);
        let near = |x: f64, y: f64, r: f64| m.accepted().any(|s| (s.fit.x - x).hypot(s.fit.y - y) < r);
        let missed: Vec<_> = at.iter().filter(|p| inner[p.1.round() as usize * CW + p.0.round() as usize] && !near(p.0, p.1, 0.5)).collect();
        assert!(missed.is_empty(), "{fw} x {fh} at {deg}: missed {missed:?}");
        let false_ones: Vec<_> = m
            .accepted()
            .filter(|s| !at.iter().any(|p| (s.fit.x - p.0).hypot(s.fit.y - p.1) < 3.0))
            .map(|s| (s.fit.x, s.fit.y))
            .collect();
        assert!(false_ones.is_empty(), "{fw} x {fh} at {deg}: {} seeds, false {false_ones:?}", m.seeds);
        let truth = 2.0 * 2.6 * (2f64.powf(1.0 / 3.0) - 1.0).sqrt();
        let fwhm = m.frame.fwhm_px.expect("measured");
        assert!((fwhm / truth - 1.0).abs() < 0.02, "{fw} x {fh} at {deg}: fwhm {fwhm}, truth {truth}");
    }
}

/// A disc sum near the coverage's edge is absent from the step that reaches past it, as at a plane's edge; the smaller
/// steps are the ones the full plane gives.
#[test]
fn a_disc_sum_stops_at_the_coverages_edge() {
    let (d, _) = field();
    let (x, y) = (800.3, 650.4);
    let whole = photometry::disc_sums(&d, CW, CH, x, y, None);
    // absent from column 821 on: 20.7 px from the centre, inside r_5 (22.6 px) and outside r_4 (16 px)
    let present: Vec<bool> = (0..CW * CH).map(|i| i % CW < 821).collect();
    let got = photometry::disc_sums_within(&d, CW, CH, x, y, &present);
    for k in 0..photometry::DISC_STEPS {
        if k + 2 < 5 {
            assert_eq!(got[k].to_bits(), whole[k].to_bits(), "step {k}");
        } else {
            assert!(got[k].is_nan(), "step {k}: {}", got[k]);
        }
    }
}
