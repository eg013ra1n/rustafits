//! End-to-end tests of the `rustafits` binary on small synthetic FITS files
//! written by the tests themselves (no fixtures needed).
#![cfg(feature = "cli")]

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use astroimage::star_measure::analysis_mode::{measure_raw_frame, FrameOptions, FrameSummary};
use astroimage::star_measure::raw::{read_measurement_frame, RawFrame, RawPlanes};
use astroimage::star_measure::{PlaneMeasurement, MEASURE_VERSION};
use astroimage::{
    annotate_image_with, encode_png, AnnotationConfig, ImageConverter, PngCompression, StarOverlay,
};

const BIN: &str = env!("CARGO_BIN_EXE_rustafits");

/// A fresh, empty scratch directory per test.
fn scratch(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("rustafits-cli-{}-{name}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

/// Minimal 16-bit FITS (BZERO 32768) with a gradient, a few "stars" and an
/// optional Bayer pattern — enough structure for a non-flat stretch.
fn write_fits(path: &Path, w: usize, h: usize, bayer: Option<&str>) {
    let mut extra = Vec::new();
    if let Some(p) = bayer {
        extra.push(format!("BAYERPAT= '{p}'"));
    }
    write_fits_with(path, w, h, &extra, |x, y| {
        let noise = ((x * 7919 + y * 104_729) % 97) as f64;
        let star = if (x % 17 == 5) && (y % 13 == 4) { 20_000.0 } else { 0.0 };
        1500.0 + (x + y) as f64 * 3.0 + noise + star
    });
}

/// A star field the analyzer measures: round Moffat stars (beta 4, the profile of a real star) of FWHM 2.3548 `sigma`
/// on a 24 px grid over a noisy background, plus header keywords. (A Gaussian star is a profile no real star has: the
/// one path's fit finds its beta at the upper bound for a well-sampled one, and such a star does not vote.)
fn write_star_field(path: &Path, sigma: f64, extra: &[String]) {
    write_fits_with(path, 320, 240, extra, |x, y| star_field_pixel(x, y, sigma));
}

fn star_field_pixel(x: usize, y: usize, sigma: f64) -> f64 {
    let noise = (((x * 7919 + y * 104_729) % 61) as f64 - 30.0) * 1.5;
    let (cx, cy) = (((x / 24) * 24 + 12) as f64, ((y / 24) * 24 + 12) as f64);
    let amp = 4000.0 + ((x / 24 * 7 + y / 24 * 13) % 9) as f64 * 1500.0;
    let r2 = (x as f64 - cx).powi(2) + (y as f64 - cy).powi(2);
    // a Moffat of beta 4: FWHM = 2 alpha sqrt(2^(1/4) - 1)
    let alpha = 2.354_820_045 * sigma / (2.0 * (2f64.powf(0.25) - 1.0).sqrt());
    1000.0 + noise + amp * (1.0 + r2 / (alpha * alpha)).powi(-4)
}

/// [`write_star_field`] plus faint stars on the grid's corners, between the bright ones (12 px from the nearest), with
/// amplitudes from 40 to 160 ADU above the background in nine steps: the detection threshold decides how many of them
/// are found, so a test of the threshold can see it reach the measurement.
fn write_star_field_with_faint_stars(path: &Path, sigma: f64, extra: &[String]) {
    write_fits_with(path, 320, 240, extra, |x, y| {
        let (i, j) = ((x + 12) / 24, (y + 12) / 24);
        let faint = if i >= 1 && j >= 1 && i * 24 < 320 && j * 24 < 240 {
            let amp = 40.0 + ((i * 5 + j * 3) % 9) as f64 * 15.0;
            let r2 = (x as f64 - (i * 24) as f64).powi(2) + (y as f64 - (j * 24) as f64).powi(2);
            let alpha = 2.354_820_045 * sigma / (2.0 * (2f64.powf(0.25) - 1.0).sqrt());
            amp * (1.0 + r2 / (alpha * alpha)).powi(-4)
        } else {
            0.0
        };
        star_field_pixel(x, y, sigma) + faint
    });
}

fn write_fits_with(path: &Path, w: usize, h: usize, extra: &[String], pixel: impl Fn(usize, usize) -> f64) {
    let mut cards = vec![
        "SIMPLE  =                    T".to_string(),
        "BITPIX  =                   16".to_string(),
        "NAXIS   =                    2".to_string(),
        format!("NAXIS1  = {w:>20}"),
        format!("NAXIS2  = {h:>20}"),
        "BZERO   =                32768".to_string(),
        "BSCALE  =                    1".to_string(),
    ];
    cards.extend(extra.iter().cloned());
    cards.push("END".to_string());
    let header: String = cards.iter().map(|c| format!("{c:<80}")).collect();
    let mut bytes = format!("{header:<width$}", width = header.len().next_multiple_of(2880)).into_bytes();
    for y in 0..h {
        for x in 0..w {
            let v = pixel(x, y).round().clamp(0.0, 65_535.0) as i64;
            bytes.extend_from_slice(&((v - 32_768) as i16).to_be_bytes());
        }
    }
    bytes.resize(bytes.len().next_multiple_of(2880), 0);
    std::fs::write(path, bytes).unwrap();
}

fn run(dir: &Path, args: &[&str]) -> Output {
    Command::new(BIN).args(args).current_dir(dir).output().unwrap()
}

fn stderr(o: &Output) -> String {
    String::from_utf8_lossy(&o.stderr).into_owned()
}

fn jpeg_size(path: &Path) -> (u16, u16) {
    let mut d = jpeg_decoder::Decoder::new(std::io::BufReader::new(std::fs::File::open(path).unwrap()));
    d.decode().unwrap();
    let info = d.info().unwrap();
    (info.width, info.height)
}

#[test]
fn classic_form_writes_what_the_library_writes() {
    let dir = scratch("classic");
    write_fits(&dir.join("m.fits"), 64, 48, None);
    let o = run(&dir, &["m.fits", "out.jpg"]);
    assert!(o.status.success(), "{}", stderr(&o));
    assert!(o.stdout.is_empty() && o.stderr.is_empty(), "a single conversion stays silent");

    ImageConverter::new().convert(dir.join("m.fits"), dir.join("lib.jpg")).unwrap();
    assert_eq!(std::fs::read(dir.join("out.jpg")).unwrap(), std::fs::read(dir.join("lib.jpg")).unwrap());

    // Extensionless output (classic form) is still a JPEG.
    assert!(run(&dir, &["m.fits", "noext"]).status.success());
    assert_eq!(&std::fs::read(dir.join("noext")).unwrap()[..2], &[0xFF, 0xD8]);
}

#[test]
fn default_output_lands_next_to_the_input() {
    let dir = scratch("default");
    write_fits(&dir.join("m.fits"), 64, 48, None);
    assert!(run(&dir, &["m.fits"]).status.success());
    assert!(dir.join("m.jpg").is_file());

    assert!(run(&dir, &["m.fits", "-f", "png"]).status.success());
    assert_eq!(&std::fs::read(dir.join("m.png")).unwrap()[..8], b"\x89PNG\r\n\x1a\n");
}

#[test]
fn two_existing_inputs_are_a_batch_not_input_and_output() {
    let dir = scratch("two-inputs");
    write_fits(&dir.join("a.fits"), 64, 48, None);
    write_fits(&dir.join("b.fits"), 64, 48, None);
    let o = run(&dir, &["a.fits", "b.fits", "--quiet"]);
    assert!(o.status.success(), "{}", stderr(&o));
    assert!(dir.join("a.jpg").is_file() && dir.join("b.jpg").is_file());
}

#[test]
fn directories_batch_and_recursion_mirrors_the_tree() {
    let dir = scratch("dirs");
    std::fs::create_dir_all(dir.join("in/sub")).unwrap();
    write_fits(&dir.join("in/a.fits"), 64, 48, None);
    write_fits(&dir.join("in/sub/b.FIT"), 64, 48, None);
    std::fs::write(dir.join("in/notes.txt"), "not an image").unwrap();

    let o = run(&dir, &["in", "-o", "flat/", "--quiet"]);
    assert!(o.status.success(), "{}", stderr(&o));
    assert!(dir.join("flat/a.jpg").is_file());
    assert!(!dir.join("flat/sub").exists(), "no recursion without -r");

    let o = run(&dir, &["in", "-r", "-o", "tree"]);
    assert!(o.status.success(), "{}", stderr(&o));
    assert!(dir.join("tree/a.jpg").is_file() && dir.join("tree/sub/b.jpg").is_file());
    assert!(stderr(&o).contains("2 converted"), "{}", stderr(&o));
    let leftovers: Vec<_> = std::fs::read_dir(dir.join("tree")).unwrap().flatten()
        .filter(|e| e.file_name().to_string_lossy().ends_with(".tmp"))
        .collect();
    assert!(leftovers.is_empty(), "temp files left behind");
}

#[test]
fn skip_existing_leaves_outputs_untouched() {
    let dir = scratch("skip");
    write_fits(&dir.join("a.fits"), 64, 48, None);
    write_fits(&dir.join("b.fits"), 64, 48, None);
    std::fs::create_dir_all(dir.join("out")).unwrap();
    std::fs::write(dir.join("out/a.jpg"), "sentinel").unwrap();

    let o = run(&dir, &["a.fits", "b.fits", "-o", "out", "-n"]);
    assert!(o.status.success(), "{}", stderr(&o));
    assert_eq!(std::fs::read_to_string(dir.join("out/a.jpg")).unwrap(), "sentinel");
    assert!(dir.join("out/b.jpg").is_file());
    assert!(stderr(&o).contains("1 converted, 1 skipped"), "{}", stderr(&o));
}

#[test]
fn stdout_carries_the_same_bytes_as_a_file() {
    let dir = scratch("stdout");
    write_fits(&dir.join("m.fits"), 64, 48, None);
    let o = run(&dir, &["m.fits", "-o", "-"]);
    assert!(o.status.success(), "{}", stderr(&o));
    assert!(run(&dir, &["m.fits", "-o", "f.jpg"]).status.success());
    assert_eq!(o.stdout, std::fs::read(dir.join("f.jpg")).unwrap());

    let o = run(&dir, &["m.fits", "-o", "-", "-f", "png"]);
    assert_eq!(&o.stdout[..8], b"\x89PNG\r\n\x1a\n");
}

#[test]
fn bad_output_names_fail_before_any_work() {
    let dir = scratch("bad-names");
    write_fits(&dir.join("m.fits"), 64, 48, None);
    std::fs::create_dir_all(dir.join("d1")).unwrap();
    std::fs::create_dir_all(dir.join("d2")).unwrap();
    write_fits(&dir.join("d1/x.fits"), 64, 48, None);
    write_fits(&dir.join("d2/x.fits"), 64, 48, None);

    let o = run(&dir, &["m.fits", "out.tif"]);
    assert!(!o.status.success() && stderr(&o).contains("unsupported output format"));
    assert!(!dir.join("out.tif").exists());

    let o = run(&dir, &["m.fits", "-o", "x.png", "-f", "jpg"]);
    assert!(!o.status.success() && stderr(&o).contains("conflicts"));

    let o = run(&dir, &["d1/x.fits", "d2/x.fits", "-o", "out/"]);
    assert!(!o.status.success() && stderr(&o).contains("would both be written"));
    assert!(!dir.join("out").exists(), "nothing may be written");

    let o = run(&dir, &["m.fits", "d1/x.fits", "-o", "-"]);
    assert!(!o.status.success() && stderr(&o).contains("exactly one input"));

    let o = run(&dir, &["missing.fits"]);
    assert!(!o.status.success() && stderr(&o).contains("input not found"));
}

#[test]
fn a_failing_file_does_not_stop_the_batch() {
    let dir = scratch("partial");
    write_fits(&dir.join("good1.fits"), 64, 48, None);
    write_fits(&dir.join("good2.fits"), 64, 48, None);
    std::fs::write(dir.join("broken.fits"), b"SIMPLE  =                    T").unwrap();

    let o = run(&dir, &["good1.fits", "broken.fits", "good2.fits", "-o", "out", "-j", "1"]);
    assert_eq!(o.status.code(), Some(1), "any failure → exit 1");
    assert!(dir.join("out/good1.jpg").is_file() && dir.join("out/good2.jpg").is_file());
    assert!(!dir.join("out/broken.jpg").exists());
    let err = stderr(&o);
    assert!(err.contains("broken.fits") && err.contains("2 converted, 1 failed"), "{err}");
}

#[test]
fn debayer_flags_set_the_output_size() {
    let dir = scratch("debayer");
    write_fits(&dir.join("osc.fits"), 64, 48, Some("RGGB"));
    for (args, size) in [
        (vec!["osc.fits", "sp.jpg"], (32, 24)),
        (vec!["osc.fits", "vng.jpg", "--vng"], (64, 48)),
        (vec!["osc.fits", "raw.jpg", "--no-debayer"], (64, 48)),
        (vec!["osc.fits", "ds.jpg", "-d", "4"], (16, 12)),
    ] {
        let o = run(&dir, &args);
        assert!(o.status.success(), "{args:?}: {}", stderr(&o));
        assert_eq!(jpeg_size(&dir.join(args[1])), size, "{args:?}");
    }
    let o = run(&dir, &["osc.fits", "--vng", "--no-debayer"]);
    assert_eq!(o.status.code(), Some(2), "clap usage error");
}

#[test]
fn verbose_reports_each_file_on_stderr() {
    let dir = scratch("verbose");
    write_fits(&dir.join("m.fits"), 64, 48, None);
    for flag in ["-v", "--log"] {
        let o = run(&dir, &["m.fits", "out.jpg", flag]);
        assert!(o.status.success());
        assert!(o.stdout.is_empty(), "logs never go to stdout");
        let err = stderr(&o);
        assert!(err.contains("m.fits -> out.jpg") && err.contains("64x48"), "{flag}: {err}");
    }
}

fn stdout(o: &Output) -> String {
    String::from_utf8_lossy(&o.stdout).into_owned()
}

#[test]
fn info_summarises_headers_without_pixels() {
    let dir = scratch("info");
    let extra = |exp: &str, filter: &str| {
        vec![
            format!("EXPTIME = {exp:>20} / [s]"),
            format!("FILTER  = '{filter}'"),
            "FOCALLEN=                448.0".to_string(),
            "COMMENT  synthetic".to_string(),
        ]
    };
    write_star_field(&dir.join("a.fits"), 1.5, &extra("30.0", "Ha"));
    write_star_field(&dir.join("b.fits"), 1.5, &extra("120.0", "OIII"));

    let o = run(&dir, &["info", "a.fits", "b.fits", "-k", "FOCALLEN"]);
    assert!(o.status.success(), "{}", stderr(&o));
    let out = stdout(&o);
    let lines: Vec<&str> = out.lines().collect();
    assert_eq!(lines.len(), 3, "{out}");
    assert!(lines[0].starts_with("FILE") && lines[0].contains("EXP") && lines[0].ends_with("FOCALLEN"));
    assert!(lines[1].contains("a.fits") && lines[1].contains("320x240") && lines[1].contains("30.0") && lines[1].contains("Ha"));
    assert!(lines[2].contains("120.0") && lines[2].contains("OIII") && lines[2].contains("448.0"));

    let o = run(&dir, &["info", "a.fits", "--csv"]);
    assert_eq!(stdout(&o).lines().nth(1).unwrap(), "a.fits,320x240,u16,-,30.0,Ha,-,-,-,-");

    let o = run(&dir, &["info", "a.fits", "--json"]);
    let json = stdout(&o);
    assert!(json.contains("\"width\": 320") && json.contains("\"bayer\": null"), "{json}");
    assert!(json.contains("{\"key\": \"FILTER\", \"value\": \"Ha\", \"comment\": \"\"}"), "{json}");

    let o = run(&dir, &["info", "a.fits", "--all"]);
    let all = stdout(&o);
    assert!(all.contains("EXPTIME  = 30.0  / [s]") && all.contains("COMMENT  = synthetic"), "{all}");
}

/// `info --facts` prints one JSON object per file, in the order given: the file as given, then the frame facts as the
/// catalog reads them (camelCase), one line each; a file that cannot be read gives a `{"file", "error"}` line.
#[test]
fn info_facts_prints_one_json_object_per_file() {
    let dir = scratch("info-facts");
    let extra = |exp: &str| {
        vec![
            format!("EXPOSURE= {exp:>20}"),
            "IMAGETYP= 'LIGHT'".to_string(),
            "BAYERPAT= 'RGGB'".to_string(),
            "XBAYROFF= 1".to_string(),
            "XORGSUBF= 100".to_string(),
            "YORGSUBF= 8".to_string(),
        ]
    };
    write_star_field(&dir.join("a.fits"), 1.5, &extra("30.0"));
    write_star_field(&dir.join("b.fits"), 1.5, &extra("120.0"));
    let o = run(&dir, &["info", "a.fits", "b.fits", "--facts"]);
    assert!(o.status.success(), "{}", stderr(&o));
    let out = stdout(&o);
    let lines: Vec<&str> = out.lines().collect();
    assert_eq!(lines.len(), 2, "{out}");
    for ((line, exp), file) in lines.iter().zip([30.0, 120.0]).zip(["a.fits", "b.fits"]) {
        assert!(line.starts_with(&format!("{{\"file\":\"{file}\",")), "the file comes first: {line}");
        let v: serde_json::Value = serde_json::from_str(line).unwrap_or_else(|e| panic!("{e}: {line}"));
        assert_eq!(v["file"], file);
        assert_eq!(v["format"], "fits");
        assert_eq!((v["width"].as_i64(), v["height"].as_i64()), (Some(320), Some(240)));
        assert_eq!(v["imagetyp"], "Light");
        assert_eq!(v["exptimeS"].as_f64(), Some(exp));
        assert_eq!(v["bayerpat"], "RGGB");
        assert_eq!(v["xbayroff"].as_i64(), Some(1));
        assert!(v["ybayroff"].is_null());
        assert_eq!(v["origin"], serde_json::json!([100, 8]));
    }
    // `--facts` excludes the other output forms.
    assert!(!run(&dir, &["info", "a.fits", "--facts", "--csv"]).status.success());
    // A file that cannot be read gives its own line, in place, and a failing exit.
    std::fs::write(dir.join("c.xisf"), b"not an xisf file").unwrap();
    let o = run(&dir, &["info", "a.fits", "c.xisf", "b.fits", "--facts"]);
    assert!(!o.status.success());
    let out = stdout(&o);
    let lines: Vec<&str> = out.lines().collect();
    assert_eq!(lines.len(), 3, "{out}");
    let bad: serde_json::Value = serde_json::from_str(lines[1]).unwrap();
    assert_eq!(bad["file"], "c.xisf");
    assert!(bad["error"].as_str().is_some_and(|e| !e.is_empty()), "{}", lines[1]);
    assert!(lines[2].contains("\"file\":\"b.fits\""), "{out}");
}

/// `info` shows the Bayer pattern with the offsets folded in by Athenaeum's catalog rule: a quoted
/// `XBAYROFF= '1'` counts (RGGB -> GRBG), the first of a repeated card wins, and the plain card is as before.
#[test]
fn info_folds_quoted_and_repeated_bayer_offsets_like_the_catalog() {
    let dir = scratch("info-bayroff");
    let cases: [(&str, &[&str], &str); 4] = [
        ("plain.fits", &["XBAYROFF= 1"], "GRBG"),
        ("quoted.fits", &["XBAYROFF= '1'"], "GRBG"),
        ("repeated.fits", &["XBAYROFF= 0", "XBAYROFF= 1"], "RGGB"),
        ("quoted_both.fits", &["XBAYROFF= '1'", "YBAYROFF= '1'"], "BGGR"),
    ];
    for (name, cards, _) in cases {
        let mut extra = vec!["BAYERPAT= 'RGGB'".to_string()];
        extra.extend(cards.iter().map(|c| c.to_string()));
        write_star_field(&dir.join(name), 1.5, &extra);
    }
    for (name, _, want) in cases {
        let o = run(&dir, &["info", name, "--csv"]);
        assert!(o.status.success(), "{}", stderr(&o));
        let row = stdout(&o).lines().nth(1).unwrap().to_string();
        let bayer = row.split(',').nth(3).unwrap();
        assert_eq!(bayer, want, "{name}: {row}");
    }
}

/// Parse `analyze --csv` into (header, rows).
fn analyze_csv(dir: &Path, args: &[&str]) -> (Vec<String>, Vec<Vec<String>>) {
    let mut full = vec!["analyze", "--csv", "--quiet"];
    full.extend_from_slice(args);
    let o = run(dir, &full);
    assert!(o.status.success(), "{}", stderr(&o));
    let out = stdout(&o);
    let mut lines = out.lines().map(|l| l.split(',').map(str::to_string).collect::<Vec<_>>());
    let header = lines.next().unwrap();
    (header, lines.collect())
}

/// The CSV header: the columns the CLI always had, in their order, less `possibly_trailed` and `psf_model` (the one
/// path has neither a trailed verdict nor a PSF model to choose), then the ones `analysis_mode` adds.
const CSV_COLUMNS: [&str; 25] = [
    "file", "width", "height", "stars_detected", "stars_measured", "median_fwhm", "median_hfr",
    "median_eccentricity", "median_snr", "median_beta", "snr_weight", "psf_signal", "frame_snr",
    "background", "noise", "trail_r_squared", "median_fwhm_arcsec", "median_hfr_arcsec",
    "channels", "stars_refused", "frame_verdict", "measure_version", "detection_threshold",
    "sky", "sky_snr",
];

/// What the library says about `path`: `read_measurement_frame` + `measure_raw_frame` +
/// `FrameSummary::from_measurement`. No result reads a thread count (G-6), so `None` for the pool equals the CLI's.
fn lib_measure(path: &Path, opts: &FrameOptions) -> (RawFrame, PlaneMeasurement, FrameSummary) {
    let frame = read_measurement_frame(path).unwrap();
    let pm = measure_raw_frame(&frame, opts, None);
    let summary = FrameSummary::from_measurement(&pm, opts);
    (frame, pm, summary)
}

/// `FrameOptions` from the two CLI knobs (it is `#[non_exhaustive]`: no struct literal outside the crate).
fn frame_options(detection_threshold: f64, max_stars: usize) -> FrameOptions {
    let mut opts = FrameOptions::default();
    opts.detection_threshold = detection_threshold;
    opts.max_stars = max_stars;
    opts
}

/// `stars_detected` of the library's measurement of `path` at `threshold` sigma: the cell a threshold that reaches
/// the detector moves. A test that sends a non-default threshold through the CLI first asserts that this differs from
/// the default's, or it would pass with the threshold dropped on the way.
fn detected_at(path: &Path, threshold: f64) -> usize {
    lib_measure(path, &frame_options(threshold, 1000)).2.stars_detected
}

/// The CSV row the library's numbers make (no optics: the two arcsec cells are empty), cell by cell as
/// `f64::to_string()`; a figure the frame does not have is an empty cell. `file` is the first cell as the CLI prints it.
fn lib_row(file: &str, path: &Path, opts: &FrameOptions) -> Vec<String> {
    let (frame, pm, s) = lib_measure(path, opts);
    let opt = |v: Option<f64>| v.map_or(String::new(), |v| v.to_string());
    vec![
        file.to_string(),
        frame.w.to_string(),
        frame.h.to_string(),
        s.stars_detected.to_string(),
        pm.accepted().count().to_string(),
        opt(s.median_fwhm),
        opt(s.median_hfr),
        opt(s.median_eccentricity),
        opt(s.median_snr),
        opt(s.median_beta),
        opt(s.snr_weight),
        opt(s.psf_signal),
        s.frame_snr.to_string(),
        s.background.to_string(),
        s.noise.to_string(),
        opt(s.trail_r_squared),
        String::new(),
        String::new(),
        frame.channels.to_string(),
        s.stars_refused.to_string(),
        if s.measured { "" } else { "no_stars" }.to_string(),
        MEASURE_VERSION.to_string(),
        opts.detection_threshold.to_string(),
        s.sky.to_string(),
        s.sky_snr.to_string(),
    ]
}

/// Compare a CLI row with the library's, cell by cell, naming the column that differs.
fn assert_row_eq(got: &[String], want: &[String], what: &str) {
    assert_eq!(got.len(), want.len(), "{what}: {got:?}");
    for ((g, w), name) in got.iter().zip(want).zip(CSV_COLUMNS) {
        assert_eq!(g, w, "{what}: column {name}");
    }
}

#[test]
fn analyze_reports_exactly_what_the_library_measures() {
    let dir = scratch("analyze");
    write_star_field(&dir.join("sharp.fits"), 1.2, &[]);
    write_star_field(&dir.join("soft.fits"), 1.8, &[]);

    let (header, rows) = analyze_csv(&dir, &["sharp.fits", "soft.fits"]);
    assert_eq!(header, CSV_COLUMNS);
    let opts = FrameOptions::default();
    for (row, file) in rows.iter().zip(["sharp.fits", "soft.fits"]) {
        let (_, pm, s) = lib_measure(&dir.join(file), &opts);
        assert!(pm.accepted().count() >= 20 && s.measured, "{file}: the field must be measurable ({s:?})");
        assert_row_eq(row, &lib_row(file, &dir.join(file), &opts), file);
        // Named, so a drift in the defaults shows here and not only in the row comparison.
        let col = |name: &str| header.iter().position(|h| h == name).unwrap();
        assert_eq!(row[col("median_beta")], s.median_beta.map_or(String::new(), |b| b.to_string()));
        assert_eq!(row[col("frame_verdict")], "");
        assert_eq!(row[col("measure_version")], MEASURE_VERSION.to_string());
    }

    // Best-first by FWHM puts the sharp field first whatever the input order.
    let (_, rows) = analyze_csv(&dir, &["soft.fits", "sharp.fits", "--sort", "fwhm"]);
    assert_eq!((rows[0][0].as_str(), rows[1][0].as_str()), ("sharp.fits", "soft.fits"));
    let (_, rows) = analyze_csv(&dir, &["sharp.fits", "soft.fits", "--sort", "fwhm", "--reverse"]);
    assert_eq!(rows[0][0], "soft.fits");

    // Table and JSON carry the same frames; the table ends in VERDICT.
    let o = run(&dir, &["analyze", "sharp.fits", "soft.fits", "--quiet"]);
    let table = stdout(&o);
    assert!(table.starts_with("FILE") && table.contains("sharp.fits") && table.contains("soft.fits"), "{table}");
    assert!(table.lines().next().unwrap().ends_with("VERDICT"), "{table}");
    assert!(!table.contains("TRAIL"), "VERDICT replaces TRAIL: {table}");
    let o = run(&dir, &["analyze", "sharp.fits", "--json"]);
    let json = stdout(&o);
    assert!(json.contains("\"file\": \"sharp.fits\""), "{json}");
    assert!(json.contains("\"frame_verdict\": null") && !json.contains("psf_model"), "{json}");
    assert!(json.contains(&format!("\"measure_version\": {MEASURE_VERSION}")) && json.contains("\"detection_threshold\": 6"), "{json}");
}

#[test]
fn analyze_options_reach_the_measurement() {
    let dir = scratch("analyze-options");
    write_star_field_with_faint_stars(&dir.join("sharp.fits"), 1.2, &[]);
    let path = dir.join("sharp.fits");

    // --psf-model is accepted and says it does nothing: the row is the default's.
    let (_, rows) = analyze_csv(&dir, &["sharp.fits", "--psf-model", "auto"]);
    assert_row_eq(&rows[0], &lib_row("sharp.fits", &path, &FrameOptions::default()), "--psf-model auto");
    let o = run(&dir, &["analyze", "sharp.fits", "--psf-model", "auto", "--csv"]);
    assert!(stderr(&o).contains("--psf-model has no effect"), "{}", stderr(&o));

    // --detection-threshold: the library's detection at 12.0. The field must find a different number of stars at 12
    // than at 6, or the comparison below could not see the threshold reach the measurement.
    let (at_6, at_12) = (detected_at(&path, 6.0), detected_at(&path, 12.0));
    eprintln!("stars_detected on sharp.fits: {at_6} at 6.0, {at_12} at 12.0");
    assert_ne!(at_6, at_12, "the fixture does not tell 6 sigma from 12");
    let high = frame_options(12.0, 1000);
    let (_, rows) = analyze_csv(&dir, &["sharp.fits", "--detection-threshold", "12"]);
    assert_row_eq(&rows[0], &lib_row("sharp.fits", &path, &high), "--detection-threshold 12");
    assert_eq!(rows[0][CSV_COLUMNS.iter().position(|c| *c == "detection_threshold").unwrap()], "12");

    // --max-stars: the star limit. The default fits every candidate of this field, so a limit of 10 bites.
    let (_, rows) = analyze_csv(&dir, &["sharp.fits"]);
    let measured = CSV_COLUMNS.iter().position(|c| *c == "stars_measured").unwrap();
    let all: usize = rows[0][measured].parse().unwrap();
    assert!(all > 20, "{:?}", rows[0]);
    let small = frame_options(6.0, 10);
    let (_, rows) = analyze_csv(&dir, &["sharp.fits", "--max-stars", "10"]);
    assert_row_eq(&rows[0], &lib_row("sharp.fits", &path, &small), "--max-stars 10");
    assert!(rows[0][measured].parse::<usize>().unwrap() < all, "{:?}", rows[0]);

    // Optics add the arcsec cells: px x pixel size / focal length x 206.265.
    let (_, rows) = analyze_csv(&dir, &["sharp.fits", "--focal-length", "448", "--pixel-size", "3.76"]);
    let (_, _, s) = lib_measure(&path, &FrameOptions::default());
    let scale = 3.76 / 448.0 * 206.265;
    let cell = |name: &str| rows[0][CSV_COLUMNS.iter().position(|c| *c == name).unwrap()].parse::<f64>().unwrap();
    assert!((cell("median_fwhm_arcsec") - s.median_fwhm.unwrap() * scale).abs() < 1e-9);
    assert!((cell("median_hfr_arcsec") - s.median_hfr.unwrap() * scale).abs() < 1e-9);
}

#[test]
fn analyze_measures_a_mosaic_on_its_green_sites() {
    let dir = scratch("analyze-mosaic");
    write_star_field(&dir.join("mosaic.fits"), 1.2, &["BAYERPAT= 'RGGB'".to_string()]);
    let path = dir.join("mosaic.fits");
    let opts = FrameOptions::default();
    let (frame, pm, s) = lib_measure(&path, &opts);
    assert!(matches!(frame.planes, RawPlanes::Cfa { .. }), "the file reads as a mosaic");
    assert!(pm.accepted().count() >= 20 && s.measured, "the mosaic must be measurable ({s:?})");

    let (_, rows) = analyze_csv(&dir, &["mosaic.fits"]);
    assert_row_eq(&rows[0], &lib_row("mosaic.fits", &path, &opts), "mosaic");
    // The native size, one channel: not the half-size super-pixel render.
    let cell = |name: &str| rows[0][CSV_COLUMNS.iter().position(|c| *c == name).unwrap()].as_str();
    assert_eq!((cell("width"), cell("height"), cell("channels")), ("320", "240", "1"));
}

/// A frame of noise and no star: pseudo-random pixels from a hash of the position.
fn write_noise_frame(path: &Path) {
    write_fits_with(path, 320, 240, &[], |x, y| {
        let mut h = (x as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ (y as u64).wrapping_mul(0xC2B2_AE3D_27D4_EB4F);
        h = (h ^ (h >> 29)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        h ^= h >> 32;
        1000.0 + ((h % 61) as f64 - 30.0) * 1.5
    });
}

/// Athenaeum issue #131: a calibrated frame (float, 0 to 1) shows its sky in the unit of its noise, the numbers of the same
/// scene in 16-bit ADU; the table once printed a `BG` of 0.
#[test]
fn a_calibrated_frame_shows_its_sky_in_the_unit_of_its_noise() {
    let dir = scratch("analyze-calibrated");
    let (w, h) = (320usize, 240usize);
    write_star_field(&dir.join("adu.fits"), 1.2, &[]);
    let cards = ["SIMPLE  = T", "BITPIX  = -32", "NAXIS   = 2", "NAXIS1  = 320", "NAXIS2  = 240", "END"];
    let header: String = cards.iter().map(|c| format!("{c:<80}")).collect();
    let mut bytes = format!("{header:<2880}").into_bytes();
    for (x, y) in (0..h).flat_map(|y| (0..w).map(move |x| (x, y))) {
        let v = (star_field_pixel(x, y, 1.2).round() / 65_535.0) as f32;
        bytes.extend_from_slice(&v.to_be_bytes());
    }
    bytes.resize(bytes.len().next_multiple_of(2880), 0);
    std::fs::write(dir.join("unit.fits"), bytes).unwrap();

    let o = run(&dir, &["analyze", "adu.fits", "unit.fits", "--quiet"]);
    assert!(o.status.success(), "{}", stderr(&o));
    let table = stdout(&o);
    let bg: Vec<f64> = table.lines().skip(1).map(|l| l.split_whitespace().nth(7).unwrap().parse().unwrap()).collect();
    assert!(bg.len() == 2 && (bg[0] - 1000.0).abs() < 20.0 && (bg[1] - bg[0]).abs() <= 1.0, "{table}");

    let (_, rows) = analyze_csv(&dir, &["unit.fits"]);
    assert_row_eq(&rows[0], &lib_row("unit.fits", &dir.join("unit.fits"), &FrameOptions::default()), "unit range");
    let cell = |name: &str| rows[0][CSV_COLUMNS.iter().position(|c| *c == name).unwrap()].parse::<f64>().unwrap();
    assert!((cell("sky") / cell("noise") / cell("sky_snr") - 1.0).abs() < 1e-9, "{:?}", rows[0]);
    assert!(cell("background") < 0.1, "the file's own values: {:?}", rows[0]);

    let json = stdout(&run(&dir, &["analyze", "unit.fits", "--json", "--quiet"]));
    assert!(json.contains(&format!("\"sky\": {}, \"sky_snr\": {}}}", cell("sky"), cell("sky_snr"))), "{json}");
}

#[test]
fn a_frame_with_a_verdict_prints_dashes_and_sorts_last() {
    let dir = scratch("analyze-verdict");
    write_noise_frame(&dir.join("flat.fits"));
    write_star_field(&dir.join("sharp.fits"), 1.2, &[]);
    let opts = FrameOptions::default();
    let (_, _, s) = lib_measure(&dir.join("flat.fits"), &opts);
    assert!(!s.measured, "the noise frame has no star ({s:?})");

    let (_, rows) = analyze_csv(&dir, &["flat.fits", "sharp.fits"]);
    assert_row_eq(&rows[0], &lib_row("flat.fits", &dir.join("flat.fits"), &opts), "flat");
    let col = |name: &str| CSV_COLUMNS.iter().position(|c| *c == name).unwrap();
    assert_eq!(rows[0][col("frame_verdict")], "no_stars");
    assert_eq!(rows[0][col("median_fwhm")], "", "a figure the frame does not have is an empty cell, never 0");
    assert_eq!(rows[1][col("frame_verdict")], "");

    // Table: dashes for the medians of a frame without a statistic, the verdict in words.
    let o = run(&dir, &["analyze", "flat.fits", "sharp.fits", "--quiet"]);
    assert!(o.status.success(), "{}", stderr(&o));
    let table = stdout(&o);
    let lines: Vec<Vec<&str>> = table.lines().map(|l| l.split_whitespace().collect()).collect();
    assert_eq!(lines[0], ["FILE", "STARS", "FWHM", "HFR", "ECC", "SNR", "WEIGHT", "BG", "NOISE", "VERDICT"]);
    let flat = &lines[1];
    assert_eq!(flat[0], "flat.fits");
    assert_eq!(flat[2..=6], ["-", "-", "-", "-", "-"], "FWHM HFR ECC SNR WEIGHT: {table}");
    assert_eq!(flat[9..].join(" "), "no stars", "{table}");
    let sharp = &lines[2];
    assert_eq!(sharp[0], "sharp.fits");
    assert!(sharp[2..=6].iter().all(|c| *c != "-"), "{table}");
    assert_eq!(sharp[9..], ["-"], "no verdict: {table}");

    // With optics the arcsec columns dash out too.
    let o = run(&dir, &["analyze", "flat.fits", "sharp.fits", "--quiet", "--focal-length", "448", "--pixel-size", "3.76"]);
    let table = stdout(&o);
    let flat: Vec<&str> = table.lines().nth(1).unwrap().split_whitespace().collect();
    assert_eq!(flat[2..=8], ["-"; 7], "FWHM HFR FWHM\" HFR\" ECC SNR WEIGHT: {table}");

    // --sort fwhm: a frame with a verdict is never ranked best, with either input order.
    for order in [["flat.fits", "sharp.fits"], ["sharp.fits", "flat.fits"]] {
        let (_, rows) = analyze_csv(&dir, &[order[0], order[1], "--sort", "fwhm"]);
        assert_eq!((rows[0][0].as_str(), rows[1][0].as_str()), ("sharp.fits", "flat.fits"), "{order:?}");
    }
}

#[test]
fn old_flags_still_run_with_a_warning() {
    let dir = scratch("analyze-old-flags");
    write_star_field_with_faint_stars(&dir.join("sharp.fits"), 1.2, &[]);

    // The field must find a different number of stars at 8 than at 6, or the comparison below could not see the
    // threshold reach the measurement.
    let path = dir.join("sharp.fits");
    let (at_6, at_8) = (detected_at(&path, 6.0), detected_at(&path, 8.0));
    eprintln!("stars_detected on sharp.fits: {at_6} at 6.0, {at_8} at 8.0");
    assert_ne!(at_6, at_8, "the fixture does not tell 6 sigma from 8");

    let o = run(&dir, &["analyze", "sharp.fits", "--sigma", "8", "--measure-cap", "0", "--no-debayer", "--csv", "--quiet"]);
    assert_eq!(o.status.code(), Some(0), "{}", stderr(&o));
    let new = run(&dir, &["analyze", "sharp.fits", "--detection-threshold", "8", "--csv", "--quiet"]);
    assert!(new.status.success(), "{}", stderr(&new));
    assert_eq!(stdout(&o), stdout(&new), "--sigma 8 is --detection-threshold 8");
    assert!(new.stderr.is_empty(), "the new spelling is silent: {}", stderr(&new));

    let err = stderr(&o);
    let lines: Vec<&str> = err.lines().collect();
    assert_eq!(
        lines,
        [
            "warning: --sigma is --detection-threshold since 1.8.0: another detector, default 6.0",
            "warning: --measure-cap has no effect since 1.8.0: the star budget is --max-stars",
            "warning: --no-debayer has no effect since 1.8.0: a mosaic is measured on its green sites",
        ],
        "{err}"
    );

    // The old and the new spelling of the same knob are one knob.
    let both = run(&dir, &["analyze", "sharp.fits", "--sigma", "8", "--detection-threshold", "8", "--quiet"]);
    assert_eq!(both.status.code(), Some(2), "clap usage error: {}", stderr(&both));

    // The hidden flags stay out of --help.
    let help = stdout(&run(&dir, &["analyze", "--help"]));
    assert!(help.contains("--detection-threshold") && help.contains("--max-stars"), "{help}");
    assert!(!help.contains("--psf-model") && !help.contains("--sigma") && !help.contains("--measure-cap") && !help.contains("--no-debayer"), "{help}");
}

#[test]
fn out_of_range_options_are_refused() {
    let dir = scratch("analyze-ranges");
    write_star_field(&dir.join("sharp.fits"), 1.2, &[]);
    for (args, message) in [
        (["--max-stars", "5"], "must be between 10 and 1000000"),
        (["--max-stars", "1000001"], "must be between 10 and 1000000"),
        (["--detection-threshold", "1.5"], "must be between 2 and 20"),
        (["--detection-threshold", "25"], "must be between 2 and 20"),
        (["--sigma", "25"], "must be between 2 and 20"),
    ] {
        let o = run(&dir, &["analyze", "sharp.fits", "--csv", "--quiet", args[0], args[1]]);
        assert_eq!(o.status.code(), Some(2), "{args:?}: {}", stderr(&o));
        assert!(stderr(&o).contains(message), "{args:?}: {}", stderr(&o));
        assert!(o.stdout.is_empty(), "{args:?}: nothing on stdout");
    }
}

/// G5-f, the claim of port phase 5: on the real frames the CLI prints `analysis_mode`'s numbers, every column at
/// full precision. Real 26 MP frames are slow in a test run: `cargo test --release --test cli -- --ignored`.
#[test]
#[ignore = "26 MP frames: run on request, in release mode"]
fn analyze_matches_the_library_on_the_test_frames() {
    let tests = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests");
    let opts = FrameOptions::default();
    let mut checked = 0;
    for name in ["mono.fits", "osc.fits", "cocoon.fits", "test.xisf"] {
        let path = tests.join(name);
        if !path.exists() {
            // cocoon.fits is not tracked (the other three are); say so rather than pass silently.
            eprintln!("Skipping: tests/{name} not found");
            continue;
        }
        let (_, rows) = analyze_csv(&tests, &[name]);
        assert_row_eq(&rows[0], &lib_row(name, &path, &opts), name);
        checked += 1;
    }
    assert!(checked >= 3, "mono.fits, osc.fits and test.xisf are tracked: {checked} frames checked");
}

#[test]
fn analyze_reports_a_broken_file_and_keeps_the_rest() {
    let dir = scratch("analyze-broken");
    write_star_field(&dir.join("good.fits"), 1.5, &[]);
    std::fs::write(dir.join("broken.fits"), b"SIMPLE  =                    T").unwrap();
    let o = run(&dir, &["analyze", "good.fits", "broken.fits", "--csv", "--quiet"]);
    assert_eq!(o.status.code(), Some(1));
    assert_error_line_names_once(&stderr(&o), "broken.fits");
    assert_eq!(stdout(&o).lines().count(), 2, "header + the good frame");
}

/// The one `error:` line about `file` names it exactly once (the reader's own message already carries the path).
fn assert_error_line_names_once(err: &str, file: &str) {
    let lines: Vec<&str> = err.lines().filter(|l| l.starts_with("error:") && l.contains(file)).collect();
    assert_eq!(lines.len(), 1, "one error line for {file}: {err}");
    assert_eq!(lines[0].matches(file).count(), 1, "{file} appears once in: {}", lines[0]);
}

// ---------------------------------------------------------------- convert --annotate

/// `write_star_field`'s stars, but only in the file's first three grid rows (file y = 12, 36, 60): the picture is
/// bottom-up, so they render in its bottom rows, and an overlay that forgot the flip would draw in the top ones.
fn write_top_star_field(path: &Path, sigma: f64, extra: &[String]) {
    write_fits_with(path, 320, 240, extra, |x, y| {
        let noise = (((x * 7919 + y * 104_729) % 61) as f64 - 30.0) * 1.5;
        let (cx, cy) = (((x / 24) * 24 + 12) as f64, ((y / 24) * 24 + 12) as f64);
        let amp = if cy <= 60.0 { 4000.0 + ((x / 24 * 7 + y / 24 * 13) % 9) as f64 * 1500.0 } else { 0.0 };
        let r2 = (x as f64 - cx).powi(2) + (y as f64 - cy).powi(2);
        1000.0 + noise + amp * (-r2 / (2.0 * sigma * sigma)).exp()
    });
}

const GREEN: [u8; 3] = [0, 255, 0];

fn read_png(path: &Path) -> image::RgbImage {
    image::open(path).unwrap_or_else(|e| panic!("{}: {e}", path.display())).to_rgb8()
}

fn green_pixels(img: &image::RgbImage, x: std::ops::Range<u32>, y: std::ops::Range<u32>) -> usize {
    y.flat_map(|y| x.clone().map(move |x| (x, y))).filter(|&(x, y)| img.get_pixel(x, y).0 == GREEN).count()
}

/// Exactly `[0, 255, 0]` anywhere within `r` px of (x, y).
fn green_near(img: &image::RgbImage, x: u32, y: u32, r: u32) -> bool {
    green_pixels(img, x.saturating_sub(r)..(x + r + 1).min(img.width()), y.saturating_sub(r)..(y + r + 1).min(img.height())) > 0
}

/// What `rustafits in.fits out.png -a` must write: the library's render, the library's measurement of the file
/// (`analysis_mode` defaults, the star limit 1000) drawn through `StarOverlay`, PNG at the CLI's default compression.
fn lib_annotated_png(path: &Path) -> Vec<u8> {
    let (frame, pm, summary) = lib_measure(path, &FrameOptions::default());
    let overlay = StarOverlay::from_measurement(frame.w, frame.h, &pm, &summary);
    let mut image = ImageConverter::new().process(path).unwrap();
    annotate_image_with(&mut image, &overlay, &AnnotationConfig::default());
    encode_png(&image.data, image.width, image.height, image.channels as usize, PngCompression::Fast).unwrap()
}

#[test]
fn annotate_draws_on_the_stars() {
    let dir = scratch("annotate-stars");
    let path = dir.join("sharp.fits");
    write_top_star_field(&path, 1.2, &[]);
    // The library sees a star at file (12, 12): its ring must be where the render put that star.
    let (_, pm, s) = lib_measure(&path, &FrameOptions::default());
    assert!(s.measured && pm.accepted().count() >= 20, "the fixture must be measurable ({s:?})");
    assert!(pm.accepted().any(|st| (st.fit.x - 12.0).abs() < 1.0 && (st.fit.y - 12.0).abs() < 1.0), "no fit at (12, 12)");

    for out in ["a.png", "plain.png"] {
        let args: Vec<&str> = if out == "a.png" { vec!["sharp.fits", out, "-a"] } else { vec!["sharp.fits", out] };
        let o = run(&dir, &args);
        assert!(o.status.success(), "{args:?}: {}", stderr(&o));
    }
    let (annotated, plain) = (read_png(&dir.join("a.png")), read_png(&dir.join("plain.png")));
    assert_eq!((annotated.width(), annotated.height()), (320, 240));
    let (w, h) = (320, 240);
    assert_eq!(green_pixels(&plain, 0..w, 0..h), 0, "a plain render has no green");
    assert!(green_pixels(&annotated, 0..w, 0..h) >= 20, "the rings are drawn in exact [0, 255, 0]");

    // The file is bottom-up: file row 12 renders at row 227. Round stars: a ring of 6 px (the minimum radius).
    assert!(green_near(&annotated, 18, 227, 1), "the ring of the star at file (12, 12) lands at (12, 227)");
    assert!(!green_near(&annotated, 12, 227, 1), "a ring, not a disc");
    assert_eq!(green_pixels(&annotated, 0..w, 0..120), 0, "nothing is drawn on the empty top half");

    // And it is exactly what the library draws.
    assert!(
        std::fs::read(dir.join("a.png")).unwrap() == lib_annotated_png(&path),
        "the CLI draws the library's overlay"
    );
}

#[test]
fn annotate_scales_a_mosaic() {
    let dir = scratch("annotate-mosaic");
    let path = dir.join("mosaic.fits");
    write_top_star_field(&path, 1.2, &["BAYERPAT= 'RGGB'".to_string()]);
    let (frame, pm, s) = lib_measure(&path, &FrameOptions::default());
    assert!(matches!(frame.planes, RawPlanes::Cfa { .. }), "the file reads as a mosaic");
    assert!(s.measured && pm.accepted().count() >= 20, "the mosaic must be measurable ({s:?})");

    let o = run(&dir, &["mosaic.fits", "a.png", "-a"]);
    assert!(o.status.success(), "{}", stderr(&o));
    let annotated = read_png(&dir.join("a.png"));
    // The render is the half-size super-pixel image; the stars were measured on the native grid.
    assert_eq!((annotated.width(), annotated.height()), (160, 120));
    // Native (12, 12) -> (6, 6) -> flipped (6, 113); the ring has radius 6: right (12, 113), top (6, 107).
    assert!(green_near(&annotated, 12, 113, 1), "right of the ring at (6, 113)");
    assert!(green_near(&annotated, 6, 107, 1), "top of the ring at (6, 113)");
    assert!(!green_near(&annotated, 6, 113, 1), "a ring, not a disc");
    assert_eq!(green_pixels(&annotated, 0..160, 0..60), 0, "nothing is drawn on the empty top half");

    assert!(
        std::fs::read(dir.join("a.png")).unwrap() == lib_annotated_png(&path),
        "the CLI draws the library's overlay"
    );
}

#[test]
fn annotate_verbose_line_reports_the_measurement() {
    let dir = scratch("annotate-verbose");
    let path = dir.join("sharp.fits");
    write_star_field(&path, 1.2, &[]);
    let (_, _, s) = lib_measure(&path, &FrameOptions::default());
    let o = run(&dir, &["sharp.fits", "out.jpg", "-a", "-v"]);
    assert!(o.status.success(), "{}", stderr(&o));
    let err = stderr(&o);
    let want = format!("({} stars, FWHM {:.2})", s.stars_detected, s.median_fwhm.unwrap());
    assert!(err.contains("| analysis ") && err.contains(&want), "want {want} in: {err}");
    assert!(err.contains("read ") && err.contains("| process "), "the line keeps its shape: {err}");
}

#[test]
fn annotate_old_flags_still_run() {
    let dir = scratch("annotate-old-flags");
    write_star_field(&dir.join("sharp.fits"), 1.2, &[]);

    let o = run(&dir, &["sharp.fits", "a.jpg", "-a", "--measure-cap", "0"]);
    assert_eq!(o.status.code(), Some(0), "{}", stderr(&o));
    assert_eq!(
        stderr(&o).lines().collect::<Vec<_>>(),
        ["warning: --measure-cap has no effect since 1.8.0: the star budget is --max-stars"],
        "{}",
        stderr(&o)
    );
    assert!(dir.join("a.jpg").is_file());
    // The hidden flag stays out of --help.
    let help = stdout(&run(&dir, &["convert", "--help"]));
    assert!(help.contains("--max-stars") && !help.contains("--measure-cap"), "{help}");

    // The limit is checked with or without -a: 10 to 1 000 000.
    for args in [["-a", "--max-stars", "5"], ["-a", "--max-stars", "1000001"], ["-n", "--max-stars", "5"]] {
        let mut full = vec!["sharp.fits", "b.jpg"];
        full.extend_from_slice(&args);
        let o = run(&dir, &full);
        assert_eq!(o.status.code(), Some(2), "{args:?}: {}", stderr(&o));
        assert!(stderr(&o).contains("must be between 10 and 1000000"), "{args:?}: {}", stderr(&o));
    }
    assert!(!dir.join("b.jpg").exists());
}

#[test]
fn annotate_reports_a_broken_file_and_keeps_the_rest() {
    let dir = scratch("annotate-broken");
    write_star_field(&dir.join("good.fits"), 1.5, &[]);
    std::fs::write(dir.join("broken.fits"), b"SIMPLE  =                    T").unwrap();
    let o = run(&dir, &["good.fits", "broken.fits", "-a", "-o", "out", "-j", "1"]);
    assert_eq!(o.status.code(), Some(1), "{}", stderr(&o));
    assert!(dir.join("out/good.jpg").is_file(), "the good file is written");
    assert!(!dir.join("out/broken.jpg").exists());
    let err = stderr(&o);
    assert_error_line_names_once(&err, "broken.fits");
    assert!(err.contains("1 converted, 1 failed"), "{err}");
}

#[test]
fn convert_subcommand_and_completions() {
    let dir = scratch("subcommands");
    write_fits(&dir.join("m.fits"), 64, 48, None);
    assert!(run(&dir, &["convert", "m.fits", "a.jpg"]).status.success());
    assert!(run(&dir, &["m.fits", "b.jpg"]).status.success());
    assert_eq!(std::fs::read(dir.join("a.jpg")).unwrap(), std::fs::read(dir.join("b.jpg")).unwrap());

    for shell in ["bash", "zsh", "fish"] {
        let o = run(&dir, &["completions", shell]);
        assert!(o.status.success(), "{shell}");
        let script = stdout(&o);
        assert!(script.contains("rustafits") && script.contains("analyze") && script.contains("png-compression"), "{shell}");
    }
}

/// A FITS file under a picture's name must not be replaced by its own picture, however the output reaches it.
#[test]
fn the_output_is_never_an_input() {
    let dir = scratch("output-is-input");
    std::fs::create_dir_all(dir.join("sub")).unwrap();
    let frame = dir.join("frame.jpg");
    write_fits(&frame, 64, 48, None);
    write_fits(&dir.join("x.png"), 64, 48, None);
    write_fits(&dir.join("frame.fits"), 64, 48, None);
    write_fits(&dir.join("other.fits"), 64, 48, None);
    let before = std::fs::read(&frame).unwrap();

    let mut cases: Vec<Vec<&str>> = vec![
        vec!["frame.jpg"],
        vec!["x.png", "-f", "png"],
        vec!["frame.jpg", "-o", "frame.jpg"],
        vec!["frame.jpg", "sub/../frame.jpg"],
        vec!["frame.jpg", "-o", "."],
        // the output of one input is another input
        vec!["frame.fits", "frame.jpg", "other.fits"],
    ];
    // letter case, on a volume that folds it
    if dir.join("FRAME.JPG").exists() {
        cases.push(vec!["frame.jpg", "FRAME.JPG"]);
    }
    #[cfg(unix)]
    {
        std::os::unix::fs::symlink(&frame, dir.join("link.jpg")).unwrap();
        std::fs::hard_link(&frame, dir.join("hard.jpg")).unwrap();
        cases.push(vec!["frame.jpg", "link.jpg"]);
        cases.push(vec!["link.jpg", "frame.jpg"]);
        cases.push(vec!["frame.jpg", "hard.jpg"]);
    }
    for args in &cases {
        let o = run(&dir, args);
        assert_eq!(o.status.code(), Some(1), "{args:?}");
        assert!(stderr(&o).contains("would replace the input"), "{args:?}: {}", stderr(&o));
        assert!(std::fs::read(&frame).unwrap() == before, "{args:?} replaced the frame");
    }
    assert!(!dir.join("other.jpg").exists(), "nothing may be written");

    // the library refuses it too
    let e = ImageConverter::new().convert(&frame, dir.join("sub/../frame.jpg")).unwrap_err();
    assert!(format!("{e:#}").contains("would replace the input"), "{e:#}");
    assert!(std::fs::read(&frame).unwrap() == before);

    // an old picture is still replaced
    std::fs::write(dir.join("other.jpg"), "old").unwrap();
    assert!(run(&dir, &["other.fits"]).status.success());
    assert_eq!(jpeg_size(&dir.join("other.jpg")), (64, 48));
}

/// Two names that are one file on a volume that ignores letter case, and two spellings of one path.
#[test]
fn outputs_that_are_one_file_are_refused() {
    let dir = scratch("one-output");
    std::fs::create_dir_all(dir.join("a")).unwrap();
    write_fits(&dir.join("a/x.fits"), 64, 48, None);
    write_fits(&dir.join("a/x.fit"), 64, 48, None);
    let o = run(&dir, &["a/x.fits", "a/../a/x.fit"]);
    assert!(!o.status.success() && stderr(&o).contains("would both be written"), "{}", stderr(&o));

    write_fits(&dir.join("M31.fits"), 64, 48, None);
    write_fits(&dir.join("m31.fit"), 64, 48, None);
    let o = run(&dir, &["M31.fits", "m31.fit"]);
    if cfg!(any(windows, target_os = "macos")) {
        assert!(!o.status.success() && stderr(&o).contains("would both be written"), "{}", stderr(&o));
    } else {
        assert!(o.status.success(), "{}", stderr(&o));
        assert!(dir.join("M31.jpg").is_file() && dir.join("m31.jpg").is_file());
    }
}

#[cfg(unix)]
#[test]
fn a_folder_that_cannot_be_read_does_not_stop_the_run() {
    use std::os::unix::fs::PermissionsExt;
    let dir = scratch("unreadable");
    std::fs::create_dir_all(dir.join("in/closed")).unwrap();
    write_fits(&dir.join("in/a.fits"), 64, 48, None);
    let closed = dir.join("in/closed");
    std::fs::set_permissions(&closed, std::fs::Permissions::from_mode(0o000)).unwrap();
    if std::fs::read_dir(&closed).is_ok() {
        return; // root reads everything
    }
    let runs = [vec!["in", "-r", "-o", "out/"], vec!["info", "in", "-r"], vec!["info", "--facts", "in", "-r"], vec!["analyze", "in", "-r"]]
        .map(|args| (run(&dir, &args), args));
    let named = run(&dir, &["in/closed"]);
    std::fs::set_permissions(&closed, std::fs::Permissions::from_mode(0o755)).unwrap();
    for (o, args) in &runs {
        assert_eq!(o.status.code(), Some(1), "{args:?}: the run is not clean");
        assert!(stderr(o).contains("cannot read directory"), "{args:?}: {}", stderr(o));
        assert!(args[0] == "in" || stdout(o).contains("a.fits"), "{args:?}: {}", stdout(o));
    }
    assert!(dir.join("out/a.jpg").is_file());
    assert!(!named.status.success() && stderr(&named).contains("cannot read directory"));
}

/// A link back to a parent folder does not list the tree again, and a link to a folder elsewhere is followed.
#[cfg(unix)]
#[test]
fn a_link_to_a_parent_folder_is_not_walked_again() {
    use std::os::unix::fs::symlink;
    let dir = scratch("link-loop");
    std::fs::create_dir_all(dir.join("in/sub")).unwrap();
    std::fs::create_dir_all(dir.join("elsewhere")).unwrap();
    write_fits(&dir.join("in/a.fits"), 64, 48, None);
    write_fits(&dir.join("elsewhere/b.fits"), 64, 48, None);
    symlink("..", dir.join("in/sub/up1")).unwrap();
    symlink("..", dir.join("in/sub/up2")).unwrap();
    symlink(dir.join("elsewhere"), dir.join("in/sub/other")).unwrap();
    let o = run(&dir, &["info", "in", "-r", "--csv"]);
    assert!(o.status.success(), "{}", stderr(&o));
    let out = stdout(&o);
    assert_eq!(out.lines().count(), 3, "{out}");
    assert!(out.contains("a.fits") && out.contains("b.fits"), "{out}");
}

/// macOS writes `._name.fits` beside `name.fits` on a volume that is not its own; it is no image.
#[test]
fn a_folder_is_read_without_the_companions_of_macos() {
    let dir = scratch("appledouble");
    std::fs::create_dir_all(dir.join("in")).unwrap();
    write_fits(&dir.join("in/a.fits"), 64, 48, None);
    std::fs::write(dir.join("in/._a.fits"), [0u8, 5, 22, 7]).unwrap();
    let o = run(&dir, &["in", "-o", "out/", "-v"]);
    assert!(o.status.success() && stderr(&o).contains("1 converted"), "{}", stderr(&o));
}

#[test]
fn info_passes_over_a_blank_keyword_to_its_alternative() {
    let dir = scratch("info-blank");
    let extra = ["EXPTIME = '        '".to_string(), "EXPOSURE=                 12.5".to_string()];
    write_star_field(&dir.join("a.fits"), 1.5, &extra);
    let o = run(&dir, &["info", "a.fits", "--csv"]);
    assert_eq!(stdout(&o).lines().nth(1).unwrap(), "a.fits,320x240,u16,-,12.5,-,-,-,-,-");
}

/// An odd factor shrinks a debayered mosaic by that factor, as it does a mono frame.
#[test]
fn an_odd_downscale_factor_holds_for_a_mosaic() {
    let dir = scratch("odd-downscale");
    write_fits(&dir.join("osc.fits"), 48, 48, Some("RGGB"));
    for (d, side) in [("1", 24), ("2", 24), ("3", 16), ("4", 12), ("5", 9), ("6", 8), ("7", 6)] {
        let o = run(&dir, &["osc.fits", "out.jpg", "-d", d]);
        assert!(o.status.success(), "-d {d}: {}", stderr(&o));
        assert_eq!(jpeg_size(&dir.join("out.jpg")), (side, side), "-d {d}");
    }
}
