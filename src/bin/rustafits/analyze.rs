//! `rustafits analyze` — star metrics per frame, for culling subs.
//!
//! The numbers are Athenaeum's Analysis numbers: the frame is measured by `star_measure::analysis_mode` with its
//! defaults (6.0 σ matched-filter threshold, the Analysis star limit of 1000 voters), so a file reads the same here as in
//! the Analysis tab; only the flags given override. A frame with fewer than 10 voters is not measured and has no
//! medians to show: the table prints `-` for them and `--sort` ranks the frame after every other.

use std::path::PathBuf;

use anyhow::Result;
use astroimage::star_measure::analysis_mode::{FrameOptions, DEFAULT_STAR_LIMIT};
use astroimage::star_measure::{DEFAULT_THRESHOLD, MEASURE_VERSION};
use clap::{Args, ValueEnum};

use crate::batch::{self, file_name};
use crate::convert::DEFAULT_MAX_JOBS_ANALYSIS;
use crate::measure::{
    budget_parser, measure_file, report_file_error, threshold_parser, warn_ignored, Measured, MEASURE_CAP_WHY,
    NO_DEBAYER_WHY, PSF_MODEL_WHY,
};
use crate::report::{json_num, json_str, print_csv, print_table};

#[derive(Args, Debug)]
pub struct AnalyzeArgs {
    /// Input FITS/XISF files or directories
    #[arg(required = true, value_name = "INPUT")]
    paths: Vec<PathBuf>,

    /// Descend into subdirectories of directory inputs
    #[arg(short, long)]
    recursive: bool,

    /// Sort rows best-first by a metric (default: input order); a metric sort puts frames that are not measured last
    #[arg(short, long, value_enum, value_name = "METRIC")]
    sort: Option<SortKey>,

    /// Reverse the row order (worst-first with --sort)
    #[arg(long)]
    reverse: bool,

    /// JSON: one object per frame with every summary metric
    #[arg(long, conflicts_with = "csv")]
    json: bool,

    /// CSV at full precision
    #[arg(long)]
    csv: bool,

    /// Detection threshold in sigma above the noise, 2-20 [default: 6.0]
    #[arg(long, value_name = "SIGMA", value_parser = threshold_parser)]
    detection_threshold: Option<f64>,

    /// Star limit: how many good stars the figures are read from at most, 10-1000000
    #[arg(long, value_name = "N", value_parser = budget_parser, default_value_t = DEFAULT_STAR_LIMIT)]
    max_stars: usize,

    /// Focal length in mm: adds FWHM/HFR in arcsec (with --pixel-size)
    #[arg(long, value_name = "MM", requires = "pixel_size")]
    focal_length: Option<f64>,

    /// Pixel size in µm (binned): adds FWHM/HFR in arcsec (with --focal-length)
    #[arg(long, value_name = "UM", requires = "focal_length")]
    pixel_size: Option<f64>,

    /// Frames analyzed concurrently [default: min(2, cores, files)]
    #[arg(short, long, value_name = "N", value_parser = clap::value_parser!(u32).range(1..))]
    jobs: Option<u32>,

    /// Threads for pixel work, shared by all jobs [default: all cores]
    #[arg(long, value_name = "N", value_parser = clap::value_parser!(u32).range(1..))]
    threads: Option<u32>,

    /// Errors only: no progress bar
    #[arg(long)]
    quiet: bool,

    // Flags of the pre-1.8.0 analyzer, kept so old scripts still run (gone in 2.0). A clap `alias` cannot tell that
    // it was used, and the warning needs that, so `--sigma` is an argument of its own.
    /// Old name of --detection-threshold: another detector since 1.8.0
    #[arg(long, value_name = "SIGMA", value_parser = threshold_parser, conflicts_with = "detection_threshold", hide = true)]
    sigma: Option<f64>,

    /// Ignored since 1.8.0; kept for old scripts (hidden).
    #[arg(long, value_name = "N", hide = true)]
    measure_cap: Option<usize>,

    /// Ignored since 1.8.0; kept for old scripts (hidden).
    #[arg(long, hide = true)]
    no_debayer: bool,

    /// Ignored since 2.0.0: the star profile is always the fitted Moffat with its own beta; kept for old scripts (hidden).
    #[arg(long, value_name = "MODEL", hide = true)]
    psf_model: Option<String>,
}

#[derive(Clone, Copy, Debug, ValueEnum)]
enum SortKey {
    /// File name
    Name,
    /// Most stars first
    Stars,
    /// Smallest FWHM first
    Fwhm,
    /// Smallest HFR first
    Hfr,
    /// Roundest stars first
    Ecc,
    /// Highest median star SNR first
    Snr,
    /// Highest SNR weight first
    Weight,
}

/// What the printers need besides the rows: the options the numbers were measured with, and the optics.
#[derive(Clone, Copy)]
struct Context {
    detection_threshold: f64,
    /// (focal length mm, pixel size µm) when both were given.
    optics: Option<(f64, f64)>,
}

type Row = (String, Measured);

pub fn run(args: AnalyzeArgs) -> Result<bool> {
    // Old scripts keep running; each flag is said once, even with --quiet.
    if args.sigma.is_some() {
        eprintln!("warning: --sigma is --detection-threshold since 1.8.0: another detector, default 6.0");
    }
    if args.measure_cap.is_some() {
        warn_ignored("--measure-cap", "1.8.0", MEASURE_CAP_WHY);
    }
    if args.no_debayer {
        warn_ignored("--no-debayer", "1.8.0", NO_DEBAYER_WHY);
    }
    if args.psf_model.is_some() {
        warn_ignored("--psf-model", "2.0.0", PSF_MODEL_WHY);
    }

    let (inputs, all_read) = batch::collect_inputs(&args.paths, args.recursive)?;
    let pool = batch::thread_pool(args.threads)?;
    let workers = batch::workers(args.jobs, DEFAULT_MAX_JOBS_ANALYSIS, inputs.len());
    let bar = batch::progress_bar(inputs.len(), args.quiet);

    let ctx = Context {
        detection_threshold: args.detection_threshold.or(args.sigma).unwrap_or(DEFAULT_THRESHOLD),
        optics: args.focal_length.zip(args.pixel_size),
    };
    let opts = frame_options(&ctx, args.max_stars);

    let results = batch::run_parallel(
        &inputs,
        workers,
        &bar,
        |input| file_name(&input.path),
        |input| measure_file(&input.path, &opts, &pool),
        |input, result| {
            if let Err(e) = result {
                report_file_error(&input.path, e);
            }
        },
    );

    let ok = all_read && results.iter().all(Result::is_ok);
    let mut rows: Vec<Row> = inputs
        .iter()
        .zip(results)
        .filter_map(|(input, r)| r.ok().map(|r| (input.path.display().to_string(), r)))
        .collect();
    if let Some(key) = args.sort {
        sort_rows(&mut rows, key);
    }
    if args.reverse {
        rows.reverse();
    }

    if args.json {
        print_json(&rows, &ctx);
    } else if args.csv {
        let (cols, cells) = full_precision(&rows, &ctx);
        print_csv(&cols, &cells);
    } else {
        print_summary(&rows, &ctx);
    }
    Ok(ok)
}

/// `FrameOptions` is `#[non_exhaustive]`: the fields are assigned onto its default.
fn frame_options(ctx: &Context, max_stars: usize) -> FrameOptions {
    let mut opts = FrameOptions::default();
    opts.detection_threshold = ctx.detection_threshold;
    opts.max_stars = max_stars;
    opts
}

/// Best-first; a frame that is not measured (it has no medians), or lacks the metric, after every other, in input order.
fn sort_rows(rows: &mut [Row], key: SortKey) {
    let metric = |m: &Measured| -> Option<f64> {
        let s = &m.summary;
        if !s.measured {
            return None;
        }
        match key {
            SortKey::Name => Some(0.0),
            SortKey::Stars => Some(-(s.stars_detected as f64)),
            SortKey::Fwhm => s.median_fwhm,
            SortKey::Hfr => s.median_hfr,
            SortKey::Ecc => s.median_eccentricity,
            SortKey::Snr => s.median_snr.map(|v| -v),
            SortKey::Weight => s.snr_weight.map(|v| -v),
        }
    };
    match key {
        SortKey::Name => rows.sort_by(|a, b| a.0.cmp(&b.0)),
        // `sort_by` is stable: two frames without the metric compare equal and keep their input order.
        _ => rows.sort_by(|a, b| match (metric(&a.1), metric(&b.1)) {
            (Some(x), Some(y)) => x.total_cmp(&y),
            (None, None) => std::cmp::Ordering::Equal,
            (None, Some(_)) => std::cmp::Ordering::Greater,
            (Some(_), None) => std::cmp::Ordering::Less,
        }),
    }
}

/// px -> arcsec at the plate scale (the legacy formula); `None` without optics or for a figure that is absent.
fn arcsec(px: Option<f64>, optics: Option<(f64, f64)>) -> Option<f64> {
    let (focal_mm, pixel_um) = optics?;
    if !(focal_mm > 0.0 && pixel_um > 0.0) {
        return None;
    }
    Some(px? * (pixel_um / focal_mm * 206.265))
}

/// The table's VERDICT cell: the one frame state the figures leave out, fewer than 10 voters.
fn verdict_cell(measured: bool) -> &'static str {
    if measured {
        "-"
    } else {
        "no stars"
    }
}

/// The `frame_verdict` value (Athenaeum's `FrameVerdict`, snake_case); empty for a frame that is measured. The judge's
/// Trailed verdict reads chi and the brightest seeds' axis ratio, which the CLI does not print, and is not made here.
fn verdict_key(measured: bool) -> Option<&'static str> {
    (!measured).then_some("no_stars")
}

fn fixed(v: f64, decimals: usize) -> String {
    if v.is_finite() {
        format!("{v:.decimals$}")
    } else {
        "-".to_string()
    }
}

/// [`fixed`] of a figure that may be absent: `-`.
fn fixed_opt(v: Option<f64>, decimals: usize) -> String {
    v.map_or_else(|| "-".to_string(), |v| fixed(v, decimals))
}

fn print_summary(rows: &[Row], ctx: &Context) {
    let with_arcsec = ctx.optics.is_some();
    let mut cols = vec!["FILE", "STARS", "FWHM", "HFR"];
    if with_arcsec {
        cols.extend(["FWHM\"", "HFR\""]);
    }
    cols.extend(["ECC", "SNR", "WEIGHT", "BG", "NOISE", "VERDICT"]);
    let cells: Vec<Vec<String>> = rows
        .iter()
        .map(|(file, m)| {
            let s = &m.summary;
            let mut row = vec![
                file.clone(),
                s.stars_detected.to_string(),
                fixed_opt(s.median_fwhm, 2),
                fixed_opt(s.median_hfr, 2),
            ];
            if with_arcsec {
                row.push(arcsec(s.median_fwhm, ctx.optics).map_or("-".into(), |v| fixed(v, 2)));
                row.push(arcsec(s.median_hfr, ctx.optics).map_or("-".into(), |v| fixed(v, 2)));
            }
            row.extend([
                fixed_opt(s.median_eccentricity, 3),
                fixed_opt(s.median_snr, 1),
                s.snr_weight.map_or("-".into(), format_weight),
                fixed(s.sky, 0),
                fixed(s.noise, 1),
                verdict_cell(s.measured).into(),
            ]);
            row
        })
        .collect();
    let right: Vec<bool> = cols.iter().map(|c| *c != "FILE" && *c != "VERDICT").collect();
    print_table(&cols, &cells, &right);
}

/// SNR weight spans orders of magnitude between setups; 4 significant digits.
fn format_weight(v: f64) -> String {
    if !v.is_finite() {
        return "-".into();
    }
    let digits = if v == 0.0 { 0 } else { (3 - v.abs().log10().floor() as i32).max(0) as usize };
    format!("{v:.digits$}")
}

/// The columns of the CSV and the keys of the JSON, in the order this command always had them less the two the one
/// path has no meaning for any more (`possibly_trailed` and `psf_model`). A figure the frame does not have (fewer than
/// 10 voters) is an empty cell, `null` in JSON. `sky` and `sky_snr` are in the unit of `noise` on every file;
/// `background` and `frame_snr` stay on the scale the frame is read on: 0 to 1 for a float file.
const COLUMNS: [&str; 25] = [
    "file", "width", "height", "stars_detected", "stars_measured", "median_fwhm", "median_hfr",
    "median_eccentricity", "median_snr", "median_beta", "snr_weight", "psf_signal", "frame_snr",
    "background", "noise", "trail_r_squared", "median_fwhm_arcsec", "median_hfr_arcsec",
    "channels", "stars_refused", "frame_verdict", "measure_version", "detection_threshold",
    "sky", "sky_snr",
];

/// Every scalar metric, unrounded (`{}` of the f64), for CSV. A figure the frame does not have is an empty cell.
fn full_precision(rows: &[Row], ctx: &Context) -> (Vec<&'static str>, Vec<Vec<String>>) {
    let opt = |v: Option<f64>| v.map_or(String::new(), |v| v.to_string());
    let cells = rows
        .iter()
        .map(|(file, m)| {
            let s = &m.summary;
            vec![
                file.clone(),
                m.frame_w.to_string(),
                m.frame_h.to_string(),
                s.stars_detected.to_string(),
                m.accepted.to_string(),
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
                opt(arcsec(s.median_fwhm, ctx.optics)),
                opt(arcsec(s.median_hfr, ctx.optics)),
                m.channels.to_string(),
                s.stars_refused.to_string(),
                verdict_key(s.measured).unwrap_or_default().to_string(),
                MEASURE_VERSION.to_string(),
                ctx.detection_threshold.to_string(),
                s.sky.to_string(),
                s.sky_snr.to_string(),
            ]
        })
        .collect();
    (COLUMNS.to_vec(), cells)
}

fn print_json(rows: &[Row], ctx: &Context) {
    let opt = |v: Option<f64>| v.map_or("null".to_string(), json_num);
    println!("[");
    for (i, (file, m)) in rows.iter().enumerate() {
        let s = &m.summary;
        println!(
            "  {{\"file\": {}, \"width\": {}, \"height\": {}, \"stars_detected\": {}, \"stars_measured\": {}, \
             \"median_fwhm\": {}, \"median_hfr\": {}, \"median_eccentricity\": {}, \"median_snr\": {}, \
             \"median_beta\": {}, \"snr_weight\": {}, \"psf_signal\": {}, \"frame_snr\": {}, \
             \"background\": {}, \"noise\": {}, \"trail_r_squared\": {}, \
             \"median_fwhm_arcsec\": {}, \"median_hfr_arcsec\": {}, \"channels\": {}, \"stars_refused\": {}, \
             \"frame_verdict\": {}, \"measure_version\": {}, \"detection_threshold\": {}, \
             \"sky\": {}, \"sky_snr\": {}}}{}",
            json_str(file),
            m.frame_w,
            m.frame_h,
            s.stars_detected,
            m.accepted,
            opt(s.median_fwhm),
            opt(s.median_hfr),
            opt(s.median_eccentricity),
            opt(s.median_snr),
            opt(s.median_beta),
            opt(s.snr_weight),
            opt(s.psf_signal),
            json_num(s.frame_snr),
            json_num(s.background),
            json_num(s.noise),
            opt(s.trail_r_squared),
            opt(arcsec(s.median_fwhm, ctx.optics)),
            opt(arcsec(s.median_hfr, ctx.optics)),
            m.channels,
            s.stars_refused,
            verdict_key(s.measured).map_or("null".to_string(), json_str),
            MEASURE_VERSION,
            json_num(ctx.detection_threshold),
            json_num(s.sky),
            json_num(s.sky_snr),
            if i + 1 < rows.len() { "," } else { "" }
        );
    }
    println!("]");
}
