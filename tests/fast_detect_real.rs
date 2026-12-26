//! `ImageAnalyzer::detect_fast` on the real FITS/XISF files in `tests/`, against the star measurement
//! (`star_measure::analysis_mode`): does the plate solver's star source find the stars the measurement trusts?
//!
//! Method: fast runs with max_stars = 2000 (the cap ranking itself is pinned by
//! `adaptive_detection::tests::cap_keeps_brightest_not_first_in_scan_order`); for each of the 100 brightest measured
//! stars (accepted fits, by the model flux `signal`) the test asks whether a fast star sits within 2 px.
//!
//! `cocoon.fits` (local only) is a known deficiency: on a strong nebula the detector's flux-weighted centroid drags
//! 3-8 px on the nebula's pedestal. Its floor is a tripwire against the scan-order truncation this gate once caught,
//! which scored 1-3 %.
//!
//!     cargo test -p rustafits --test fast_detect_real --release -- --nocapture

use std::path::Path;
use std::sync::Arc;

use astroimage::star_measure::analysis_mode::{measure_raw_frame, FrameOptions};
use astroimage::star_measure::raw::read_raw_frame;
use astroimage::{FastAnalysisResult, FastStar, ImageAnalyzer, ImageConverter, ThreadPoolBuilder};

/// (file, the least share of the 100 brightest measured stars with a fast star within 2 px)
const TEST_FILES: &[(&str, f32)] = &[
    ("tests/cocoon.fits", 0.15),
    ("tests/mono.fits", 0.85),
    ("tests/osc.fits", 0.85),
    ("tests/test.xisf", 0.85),
];

/// The positions of the `n` brightest accepted fits, native pixels in file row order as `FastStar`'s are.
fn brightest_measured(file: &str, n: usize) -> Vec<(f32, f32)> {
    let frame = read_raw_frame(Path::new(file)).unwrap_or_else(|e| panic!("read {file}: {e}"));
    let pm = measure_raw_frame(&frame, &FrameOptions::default(), None);
    let mut stars: Vec<(f64, f64, f64)> = pm.accepted().map(|s| (s.fit.signal, s.fit.x, s.fit.y)).collect();
    stars.sort_by(|a, b| b.0.total_cmp(&a.0));
    stars.iter().take(n).map(|s| (s.1 as f32, s.2 as f32)).collect()
}

fn covered(measured: &[(f32, f32)], fast: &[FastStar], tol_px: f32) -> f32 {
    let hits = measured
        .iter()
        .filter(|(x, y)| fast.iter().any(|f| (f.x - x).powi(2) + (f.y - y).powi(2) < tol_px * tol_px))
        .count();
    hits as f32 / measured.len().max(1) as f32
}

#[test]
fn fast_detect_finds_the_measured_stars_on_real_data() {
    for &(file, floor) in TEST_FILES {
        if !Path::new(file).exists() {
            eprintln!("SKIP: {file} not found");
            continue;
        }
        let fast = ImageAnalyzer::new()
            .with_max_stars(2000)
            .detect_fast(file)
            .unwrap_or_else(|e| panic!("detect_fast {file}: {e}"));
        let measured = brightest_measured(file, 100);
        assert!(measured.len() >= 10, "{file}: {} measured stars", measured.len());
        assert!(fast.stars.len() >= measured.len(), "{file}: {} fast stars", fast.stars.len());
        let share = covered(&measured, &fast.stars, 2.0);
        eprintln!("{file}: fast {}, measured {}, covered {share:.2} (floor {floor})", fast.stars.len(), measured.len());
        assert!(share >= floor, "{file}: covered {share:.2} < {floor}");
    }
}

fn bits(r: &FastAnalysisResult) -> Vec<[u32; 6]> {
    r.stars.iter().map(|s| [s.x, s.y, s.peak, s.flux, s.snr, s.eccentricity].map(f32::to_bits)).collect()
}

/// The path entry, the raw entry and a caller's own pool list the same stars; `without_debayer` reads the mosaic as it
/// is, at the same size.
#[test]
fn every_entry_lists_the_same_stars() {
    for file in ["tests/mono.fits", "tests/osc.fits"] {
        if !Path::new(file).exists() {
            eprintln!("SKIP: {file} not found");
            continue;
        }
        let by_path = ImageAnalyzer::new().detect_fast(file).unwrap();
        assert!(!by_path.stars.is_empty(), "{file}");
        let (meta, pixels) = ImageConverter::read_raw(file).unwrap();
        let by_raw = ImageAnalyzer::new().detect_fast_raw(&meta, &pixels).unwrap();
        assert_eq!(bits(&by_path), bits(&by_raw), "{file}: raw entry");
        let pool = Arc::new(ThreadPoolBuilder::new().num_threads(2).build().unwrap());
        let in_pool = ImageAnalyzer::new().with_thread_pool(pool).detect_fast(file).unwrap();
        assert_eq!(bits(&by_path), bits(&in_pool), "{file}: own pool");
        let native = ImageAnalyzer::new().without_debayer().detect_fast(file).unwrap();
        assert_eq!((native.width, native.height), (by_path.width, by_path.height), "{file}");
        assert_eq!(bits(&native) == bits(&by_path), file == "tests/mono.fits", "{file}: without_debayer");
    }
}
