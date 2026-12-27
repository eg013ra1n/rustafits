//! `detect_fast*` does not depend on the unit an image is written in, nor on where its sky lies (Athenaeum issue #141).

use astroimage::{DetectionLevels, FastAnalysisResult, FastStar, ImageAnalyzer, ImageConverter, PixelData};

const W: usize = 512;
const H: usize = 400;
const NOISE: f32 = 12.0;

/// Stars of many brightnesses on a sky of `sky` with a Gaussian noise of [`NOISE`].
fn field(sky: f32) -> Vec<f32> {
    let mut state = 141u64;
    let mut uniform = || {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (state >> 40) as f32 / (1u64 << 24) as f32
    };
    // the sum of twelve uniform numbers has the variance 1
    let mut img: Vec<f32> = (0..W * H).map(|_| sky + NOISE * ((0..12).map(|_| uniform()).sum::<f32>() - 6.0)).collect();
    for k in 0..80 {
        let (cx, cy) = (30.3 + (k % 10) as f32 * 50.1, 30.7 + (k / 10) as f32 * 48.2);
        let peak = 1500.0 * 1.04f32.powi(k);
        for y in cy as usize - 12..=cy as usize + 12 {
            for x in cx as usize - 12..=cx as usize + 12 {
                let r2 = (x as f32 - cx).powi(2) + (y as f32 - cy).powi(2);
                img[y * W + x] += peak * (-r2 / (2.0 * 1.8 * 1.8)).exp();
            }
        }
    }
    img
}

/// [`field`] with one of its stars, less than 1 in 1000 of the pixels.
fn one_star(sky: f32) -> Vec<f32> {
    let mut img = field(sky);
    for i in 0..img.len() {
        if (i % W < 465 || i / W < 350) && img[i] > sky + 40.0 {
            img[i] = sky + 0.5;
        }
    }
    img
}

fn detect(img: &[f32]) -> FastAnalysisResult {
    ImageAnalyzer::new().detect_fast_data(img, W, H, 1).unwrap()
}

/// The same stars (two of nearly one flux may change places); peak and flux of `b` are those of `a` times `k`.
fn assert_same_stars(a: &FastAnalysisResult, b: &FastAnalysisResult, k: f32, what: &str) {
    assert_eq!(a.stars.len(), b.stars.len(), "{what}: count");
    for (i, s) in a.stars.iter().enumerate() {
        let near = b.stars.iter().find(|t| (s.x - t.x).abs() < 0.02 && (s.y - t.y).abs() < 0.02);
        let t = near.unwrap_or_else(|| panic!("{what}: star {i} is missing: {s:?}"));
        assert!((t.flux / k / s.flux - 1.0).abs() < 1e-3, "{what}: star {i} flux: {s:?} {t:?}");
        assert!((t.peak / k / s.peak - 1.0).abs() < 1e-3, "{what}: star {i} peak: {s:?} {t:?}");
        assert!((t.snr / s.snr - 1.0).abs() < 1e-3, "{what}: star {i} SNR: {s:?} {t:?}");
    }
}

fn assert_near(got: f32, want: f32, within: f32, what: &str) {
    assert!((got - want).abs() <= within, "{what}: {got}, expected {want} within {within}");
}

/// R3: 0 to 1 instead of 0 to 65535.
#[test]
fn a_unit_range_image_lists_the_stars_of_its_counts() {
    let counts = field(900.0);
    let unit: Vec<f32> = counts.iter().map(|v| v / 65535.0).collect();
    let (a, b) = (detect(&counts), detect(&unit));
    assert_eq!(a.stars.len(), 80);
    assert_same_stars(&a, &b, 1.0 / 65535.0, "unit range");
    assert_near(b.background * 65535.0, a.background, 0.01, "background");
    assert_near(b.noise * 65535.0, a.noise, 0.01, "noise");

    let refined = |img: &[f32]| ImageAnalyzer::new().with_centroid_refine(true).detect_fast_data(img, W, H, 1).unwrap();
    let (a, b) = (refined(&counts), refined(&unit));
    assert!(a.stars.iter().filter(|s| s.fwhm > 0.0).count() > 60);
    assert_same_stars(&a, &b, 1.0 / 65535.0, "refined");

    // the caller's own levels are in the image's unit
    let above = |k: f32| {
        ImageAnalyzer::new()
            .with_detection_levels(DetectionLevels::Absolute { above_bg_1: 9000.0 * k, above_bg_2: 6000.0 * k })
    };
    let a = above(1.0).detect_fast_data(&counts, W, H, 1).unwrap();
    let b = above(1.0 / 65535.0).detect_fast_data(&unit, W, H, 1).unwrap();
    assert!(!a.stars.is_empty() && a.stars.len() < 80);
    assert_same_stars(&a, &b, 1.0 / 65535.0, "absolute levels");
}

/// R9: a sky above the 16-bit range, and 32-bit integers that fill their range.
#[test]
fn a_sky_above_65000_is_measured() {
    let r = detect(&field(71_000.0));
    assert_eq!(r.stars.len(), 80);
    assert_near(r.background, 71_000.0, NOISE, "background");
    assert_near(r.noise, NOISE, 0.1 * NOISE, "noise");

    let wide: Vec<f32> = field(900.0).iter().map(|v| v * 65537.0).collect();
    let r = detect(&wide);
    assert_eq!(r.stars.len(), 80);
    assert_near(r.background / 65537.0, 900.0, 0.5 * NOISE, "background, 32 bits");
    assert_near(r.noise / 65537.0, NOISE, 0.1 * NOISE, "noise, 32 bits");
}

/// R38: a calibrated image without a pedestal, in counts and in 0 to 1; one whose sky is below zero; one in large units.
#[test]
fn a_sky_near_zero_is_measured() {
    for (sky, k) in [(0.0, 1.0), (0.0, 1.0 / 65535.0), (10.0, 1.0), (-300.0, 1.0), (0.0, 65537.0)] {
        let img: Vec<f32> = field(sky).iter().map(|v| v * k).collect();
        let what = format!("sky {sky} x {k}");
        let r = detect(&img);
        assert_eq!(r.stars.len(), 80, "{what}");
        assert_near(r.background / k, sky, 0.5 * NOISE, &what);
        assert_near(r.noise / k, NOISE, 0.15 * NOISE, &what);
    }
}

/// R41: pixels that are no number are no sky, wherever they stand.
#[test]
fn non_finite_pixels_do_not_spoil_the_sky() {
    for (sky, k) in [(900.0, 1.0), (900.0, 1.0 / 65535.0), (0.0, 1.0)] {
        let clean: Vec<f32> = field(sky).iter().map(|v| v * k).collect();
        let want = detect(&clean);
        for bad in [f32::NEG_INFINITY, f32::INFINITY, f32::NAN] {
            let mut img = clean.clone();
            // the first rows, no star's
            img[..6 * W].fill(bad);
            let got = detect(&img);
            let what = format!("sky {sky} x {k}, {bad}");
            assert_eq!(got.stars.len(), want.stars.len(), "{what}");
            assert_near(got.background / k, want.background / k, 0.5 * NOISE, &what);
            assert_near(got.noise / k, want.noise / k, 0.1 * NOISE, &what);
        }
    }
    // a pixel of minus infinity does not make a counts image one with negative values
    let mut img = field(20.0);
    img.iter_mut().for_each(|v| *v = v.max(1.0));
    img[0] = f32::NAN;
    let want = detect(&img);
    img[0] = f32::NEG_INFINITY;
    let got = detect(&img);
    assert_eq!((got.background, got.noise), (want.background, want.noise));
}

/// The empty border of an aligned frame (pixels of exactly 0) is no star and no sky where the sky lies below zero.
#[test]
fn an_empty_border_is_not_brighter_than_a_sky_below_zero() {
    for (sky, k) in [(-300.0, 1.0), (-300.0, 1.0 / 65535.0), (-30.0, 1.0), (-5000.0, 1.0), (0.0, 1.0)] {
        let mut img: Vec<f32> = field(sky).iter().map(|v| v * k).collect();
        let want = detect(&img);
        for (i, v) in img.iter_mut().enumerate() {
            let (x, y) = (i % W, i / W);
            if x < 16 || y < 16 || x >= W - 16 || y >= H - 16 {
                *v = 0.0;
            }
        }
        let got = detect(&img);
        let what = format!("sky {sky} x {k}");
        assert_near(got.background / k, sky, 0.5 * NOISE, &what);
        assert_near(got.noise / k, NOISE, 0.15 * NOISE, &what);
        assert_eq!(got.stars.len(), 80, "{what}");
        for s in &want.stars {
            assert!(got.stars.iter().any(|t| (s.x - t.x).abs() < 0.1 && (s.y - t.y).abs() < 0.1), "{what}: {s:?}");
        }
    }
}

/// A sky below zero says counts as surely as one above 2, however few pixels the stars cover.
#[test]
fn a_sky_far_below_zero_is_in_counts() {
    let img = one_star(-40.0);
    assert!(img.iter().filter(|v| **v > 2.0).count() * 1000 < img.len());
    let (a, b) = (detect(&img), detect(&img.iter().map(|v| v + 1040.0).collect::<Vec<f32>>()));
    assert_eq!(b.stars.len(), 1);
    assert_near(a.background, -40.0, 0.5 * NOISE, "background");
    assert_near(a.noise, b.noise, 0.05 * NOISE, "noise");
    assert_same_stars(&b, &a, 1.0, "sky -40");
}

/// Clipped stars on a sky of exactly 0: the few pixels that are not 0 are no sky.
#[test]
fn clipped_stars_on_a_black_sky_are_found() {
    for k in [1.0, 1.0 / 65535.0] {
        let mut img = vec![0.0f32; W * H];
        for (cx, cy) in [(60, 60), (200, 90), (330, 250), (450, 340)] {
            for y in cy - 3..=cy + 3usize {
                for x in cx - 3..=cx + 3usize {
                    img[y * W + x] = 65535.0 * k;
                }
            }
        }
        // one value below 0 and one fraction
        img[0] = -0.5 * k;
        assert_eq!(detect(&img).stars.len(), 4, "x {k}");
    }
}

/// Planes with nothing in them give no star and finite figures.
#[test]
fn planes_without_a_sky_give_finite_figures() {
    for value in [0.0, 0.5, 1.0, -0.3, -7.0, 900.5, 65535.0, 3.0e9, f32::NAN, f32::NEG_INFINITY] {
        for (w, h) in [(0, 0), (1, 1), (1, 9), (7, 7), (64, 48)] {
            for channels in [1, 3] {
                let img = vec![value; w * h * channels];
                let finder = ImageAnalyzer::new().with_centroid_refine(true);
                let r = finder.detect_fast_data(&img, w, h, channels).unwrap();
                let what = format!("{value} {w}x{h}x{channels}: {} {}", r.background, r.noise);
                assert!(r.stars.is_empty(), "{what}");
                assert!(r.background.is_finite() && r.noise.is_finite(), "{what}");
                if value.is_finite() && w * h > 0 && value != 0.0 {
                    assert!((r.background - value).abs() <= 1e-3 * value.abs().max(1.0), "{what}");
                }
            }
        }
    }
}

/// A dark image in counts from the XISF reader, handed over as pixels: nothing says that it is in counts, and its star is
/// found all the same.
#[test]
fn a_dark_image_in_counts_read_as_the_unit_range_keeps_its_star() {
    for sky in [0.0, 1.0] {
        let img: Vec<f32> = one_star(0.0).iter().map(|v| sky + v / NOISE * 0.2).collect();
        let r = detect(&img);
        let what = format!("sky {sky}: {:?}", r.stars);
        assert_eq!(r.stars.len(), 1, "{what}");
        assert_near(r.stars[0].x, 30.3 + 9.0 * 50.1, 0.3, &what);
        assert_near(r.stars[0].y, 30.7 + 7.0 * 48.2, 0.3, &what);
        assert_near(r.background, sky, 0.1, &what);
        assert_near(r.noise, 0.2, 0.03, &what);
    }
}

/// A dark image of whole counts is in counts, though almost all of its pixels are 2 or less.
#[test]
fn whole_numbers_are_counts() {
    let mut img: Vec<f32> = field(0.0).iter().map(|v| if *v > 300.0 { v.round() } else { 1.0 }).collect();
    let bright: Vec<usize> = (0..img.len()).filter(|&i| img[i] > 2.0).collect();
    for &i in &bright[150..] {
        img[i] = 1.0;
    }
    let (mut meta, _) = ImageConverter::read_raw("tests/fixtures/one_path/mono_raw_lab_512.fits").unwrap();
    (meta.width, meta.height) = (W, H);
    let integers = PixelData::Uint16(img.iter().map(|&v| v as u16).collect());
    let (a, b) = (ImageAnalyzer::new().detect_fast_raw(&meta, &integers).unwrap(), detect(&img));
    assert!(!a.stars.is_empty());
    assert_eq!((a.background, a.noise), (b.background, b.noise));
    assert_same_stars(&a, &b, 1.0, "whole numbers");
}

/// Two real frames, mono and mosaic, divided by 65535. The division rounds: a pixel that equals a level in whole counts can
/// fall on its other side, and that star is then measured from the pixel beside it.
#[test]
fn real_frames_in_the_unit_range() {
    for file in ["tests/mono.fits", "tests/osc.fits"] {
        let Ok((meta, PixelData::Uint16(counts))) = ImageConverter::read_raw(file) else {
            eprintln!("SKIP: {file} not found");
            continue;
        };
        let unit = PixelData::Float32(counts.iter().map(|&v| f32::from(v) / 65535.0).collect());
        let finder = ImageAnalyzer::new();
        let a = finder.detect_fast_raw(&meta, &PixelData::Uint16(counts)).unwrap();
        let b = finder.detect_fast_raw(&meta, &unit).unwrap();
        let same = |s: &&FastStar| b.stars.iter().any(|t| (s.x - t.x).abs() < 0.02 && (s.y - t.y).abs() < 0.02);
        let found = a.stars.iter().filter(same).count();
        eprintln!("{file}: {found} of {} the same", a.stars.len());
        assert_eq!(a.stars.len(), b.stars.len(), "{file}");
        assert!(found * 100 >= a.stars.len() * 98, "{file}: {found} of {}", a.stars.len());
    }
}

/// The XISF reader gives counts for values from 0 to 1, so a dark XISF image is in counts whatever its values are: the SNR
/// is that of its own count, at most the root of the flux.
#[test]
fn a_dark_xisf_file_is_in_counts() {
    let img: Vec<f32> = one_star(0.0).iter().map(|v| v / NOISE * 0.2 / 65535.0).collect();
    let xml = |at: usize| {
        format!(
            "<?xml version=\"1.0\" encoding=\"UTF-8\"?><xisf version=\"1.0\" xmlns=\"http://www.pixinsight.com/xisf\">\
             <Image geometry=\"{W}:{H}:1\" sampleFormat=\"Float32\" bounds=\"0:1\" colorSpace=\"Gray\" \
             location=\"attachment:{at}:{}\"/></xisf>",
            img.len() * 4
        )
    };
    let at = 4096;
    let mut bytes = b"XISF0100".to_vec();
    bytes.extend((xml(at).len() as u32).to_le_bytes());
    bytes.extend([0; 4]);
    bytes.extend(xml(at).bytes());
    bytes.resize(at, 0);
    bytes.extend(img.iter().flat_map(|v| v.to_le_bytes()));
    let path = std::env::temp_dir().join(format!("rustafits_dark_{}.xisf", std::process::id()));
    std::fs::write(&path, bytes).unwrap();
    let r = ImageAnalyzer::new().detect_fast(&path);
    std::fs::remove_file(&path).unwrap();
    let r = r.unwrap();
    assert_eq!(r.stars.len(), 1);
    assert_near(r.background, 0.0, 0.5, "background");
    let s = &r.stars[0];
    assert!(s.snr <= s.flux.sqrt(), "{s:?}");
}
