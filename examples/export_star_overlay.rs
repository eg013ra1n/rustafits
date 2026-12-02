use anyhow::{bail, Context, Result};
use astroimage::{ImageAnalyzer, StarMetrics};
use std::env;
use std::fmt::Write as FmtWrite;
use std::fs;
use std::path::{Path, PathBuf};

#[derive(Debug, Clone)]
struct Config {
    input: PathBuf,
    output: PathBuf,
    no_debayer: bool,
    max_stars: usize,
    measure_cap: usize,
    grid: usize,
    bright_count: usize,
    elongated_count: usize,
    min_snr: f32,
    edge_margin: f32,
    max_ref_ecc: f32,
}

impl Default for Config {
    fn default() -> Self {
        Self {
            input: PathBuf::new(),
            output: PathBuf::new(),
            no_debayer: false,
            max_stars: 2000,
            measure_cap: 4000,
            grid: 5,
            bright_count: 75,
            elongated_count: 50,
            min_snr: 10.0,
            edge_margin: 64.0,
            max_ref_ecc: 0.45,
        }
    }
}

fn main() -> Result<()> {
    let cfg = parse_args()?;

    let mut analyzer = ImageAnalyzer::new()
        .with_max_stars(cfg.max_stars)
        .with_measure_cap(cfg.measure_cap);

    if cfg.no_debayer {
        analyzer = analyzer.without_debayer();
    }

    eprintln!("Analyzing {}", cfg.input.display());
    let result = analyzer
        .analyze(&cfg.input)
        .with_context(|| format!("failed to analyze {}", cfg.input.display()))?;

    eprintln!(
        "{}x{}, detected={}, returned={}, median FWHM={:.3}, median ecc={:.3}, median SNR={:.1}",
        result.width,
        result.height,
        result.stars_detected,
        result.stars.len(),
        result.median_fwhm,
        result.median_eccentricity,
        result.median_snr
    );

    let bright = select_bright_reference(&result.stars, &cfg, result.width, result.height);
    let psf_grid = select_psf_grid(&result.stars, &cfg, result.width, result.height,
        result.median_fwhm, result.median_eccentricity);
    let elongated = select_elongated(&result.stars, &cfg, result.width, result.height);

    eprintln!(
        "selected: bright={}, psf-grid={}, elongated={}",
        bright.len(), psf_grid.len(), elongated.len()
    );

    let json = build_json(&cfg, &result, &bright, &psf_grid, &elongated)?;

    if let Some(parent) = cfg.output.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent)
                .with_context(|| format!("failed to create {}", parent.display()))?;
        }
    }

    fs::write(&cfg.output, json)
        .with_context(|| format!("failed to write {}", cfg.output.display()))?;

    eprintln!("Wrote {}", cfg.output.display());
    Ok(())
}

fn parse_args() -> Result<Config> {
    let mut args: Vec<String> = env::args().skip(1).collect();

    if args.len() < 2 || args.iter().any(|a| a == "-h" || a == "--help") {
        print_usage();
        std::process::exit(if args.len() < 2 { 2 } else { 0 });
    }

    let mut cfg = Config::default();
    cfg.input = PathBuf::from(args.remove(0));
    cfg.output = PathBuf::from(args.remove(0));

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--no-debayer" => {
                cfg.no_debayer = true;
                i += 1;
            }
            "--max-stars" => {
                cfg.max_stars = parse_next(&args, i, "--max-stars")?;
                i += 2;
            }
            "--measure-cap" => {
                cfg.measure_cap = parse_next(&args, i, "--measure-cap")?;
                i += 2;
            }
            "--grid" => {
                cfg.grid = parse_next(&args, i, "--grid")?;
                cfg.grid = cfg.grid.clamp(2, 12);
                i += 2;
            }
            "--bright" => {
                cfg.bright_count = parse_next(&args, i, "--bright")?;
                i += 2;
            }
            "--elongated" => {
                cfg.elongated_count = parse_next(&args, i, "--elongated")?;
                i += 2;
            }
            "--min-snr" => {
                cfg.min_snr = parse_next(&args, i, "--min-snr")?;
                i += 2;
            }
            "--edge-margin" => {
                cfg.edge_margin = parse_next(&args, i, "--edge-margin")?;
                i += 2;
            }
            "--max-ref-ecc" => {
                cfg.max_ref_ecc = parse_next(&args, i, "--max-ref-ecc")?;
                i += 2;
            }
            other => bail!("unknown argument: {}", other),
        }
    }

    Ok(cfg)
}

fn parse_next<T>(args: &[String], i: usize, flag: &str) -> Result<T>
where
    T: std::str::FromStr,
    T::Err: std::fmt::Display,
{
    let value = args
        .get(i + 1)
        .with_context(|| format!("{} requires a value", flag))?;
    value
        .parse::<T>()
        .map_err(|e| anyhow::anyhow!("invalid value for {}: {} ({})", flag, value, e))
}

fn print_usage() {
    eprintln!(
        "Usage:\n  cargo run --release --example export_star_overlay -- INPUT OUTPUT.json [options]\n\n\
Options:\n  --no-debayer            Disable Bayer debayering for mono masters\n  --max-stars N           Returned measured stars after analysis [default 2000]\n  --measure-cap N         Stars to PSF-fit, 0 = all [default 4000]\n  --grid N                Grid size for representative PSF layer [default 5]\n  --bright N              Bright reference count [default 75]\n  --elongated N           Elongation outlier count [default 50]\n  --min-snr X             Minimum SNR for selected stars [default 10]\n  --edge-margin PX        Reject stars this close to image edge [default 64]\n  --max-ref-ecc X         Max eccentricity for bright/grid reference stars [default 0.45]\n"
    );
}

fn select_bright_reference(
    stars: &[StarMetrics],
    cfg: &Config,
    width: usize,
    height: usize,
) -> Vec<usize> {
    let mut idx: Vec<usize> = stars
        .iter()
        .enumerate()
        .filter(|(_, s)| is_clean_reference(s, cfg, width, height))
        .map(|(i, _)| i)
        .collect();

    idx.sort_by(|&a, &b| stars[b].flux.total_cmp(&stars[a].flux));
    idx.truncate(cfg.bright_count);
    idx
}

fn select_elongated(
    stars: &[StarMetrics],
    cfg: &Config,
    width: usize,
    height: usize,
) -> Vec<usize> {
    let mut idx: Vec<usize> = stars
        .iter()
        .enumerate()
        .filter(|(_, s)| is_valid_measurement(s, cfg, width, height))
        .filter(|(_, s)| s.snr >= cfg.min_snr && s.eccentricity.is_finite())
        .map(|(i, _)| i)
        .collect();

    idx.sort_by(|&a, &b| {
        stars[b]
            .eccentricity
            .total_cmp(&stars[a].eccentricity)
            .then_with(|| stars[b].snr.total_cmp(&stars[a].snr))
    });
    idx.truncate(cfg.elongated_count);
    idx
}

fn select_psf_grid(
    stars: &[StarMetrics],
    cfg: &Config,
    width: usize,
    height: usize,
    median_fwhm: f32,
    median_ecc: f32,
) -> Vec<usize> {
    let grid = cfg.grid;
    let cell_w = width as f32 / grid as f32;
    let cell_h = height as f32 / grid as f32;
    let mut best: Vec<Option<(usize, f32)>> = vec![None; grid * grid];

    for (i, s) in stars.iter().enumerate() {
        if !is_clean_reference(s, cfg, width, height) {
            continue;
        }

        let gx = ((s.x / cell_w).floor() as usize).min(grid - 1);
        let gy = ((s.y / cell_h).floor() as usize).min(grid - 1);
        let cell = gy * grid + gx;
        let score = psf_grid_score(s, median_fwhm, median_ecc);

        match best[cell] {
            None => best[cell] = Some((i, score)),
            Some((_, old_score)) if score < old_score => best[cell] = Some((i, score)),
            _ => {}
        }
    }

    best.into_iter().filter_map(|x| x.map(|(i, _)| i)).collect()
}

fn psf_grid_score(s: &StarMetrics, median_fwhm: f32, median_ecc: f32) -> f32 {
    let fwhm_term = if median_fwhm > 0.0 {
        ((s.fwhm / median_fwhm).ln()).abs()
    } else {
        0.0
    };
    let ecc_term = (s.eccentricity - median_ecc).abs() * 2.0;
    let fit_term = s.fit_residual.max(0.0) * 0.5;
    let snr_bonus = (s.snr.max(1.0).ln() * 0.03).min(0.25);
    fwhm_term + ecc_term + fit_term - snr_bonus
}

fn is_clean_reference(s: &StarMetrics, cfg: &Config, width: usize, height: usize) -> bool {
    is_valid_measurement(s, cfg, width, height)
        && s.snr >= cfg.min_snr
        && s.eccentricity <= cfg.max_ref_ecc
        && s.fit_residual <= 1.0
}

fn is_valid_measurement(s: &StarMetrics, cfg: &Config, width: usize, height: usize) -> bool {
    s.x.is_finite()
        && s.y.is_finite()
        && s.flux.is_finite()
        && s.peak.is_finite()
        && s.fwhm.is_finite()
        && s.fwhm_x.is_finite()
        && s.fwhm_y.is_finite()
        && s.eccentricity.is_finite()
        && s.snr.is_finite()
        && s.theta.is_finite()
        && s.flux > 0.0
        && s.fwhm > 0.0
        && s.fwhm_x > 0.0
        && s.fwhm_y > 0.0
        && s.x >= cfg.edge_margin
        && s.y >= cfg.edge_margin
        && s.x <= width as f32 - cfg.edge_margin
        && s.y <= height as f32 - cfg.edge_margin
}

fn build_json(
    cfg: &Config,
    result: &astroimage::AnalysisResult,
    bright: &[usize],
    psf_grid: &[usize],
    elongated: &[usize],
) -> Result<String> {
    let mut out = String::new();

    writeln!(&mut out, "{{")?;
    write_json_kv_string(&mut out, "source", &cfg.input.to_string_lossy(), 1, true)?;
    write_json_kv_number(&mut out, "image_width", result.width, 1, true)?;
    write_json_kv_number(&mut out, "image_height", result.height, 1, true)?;

    writeln!(&mut out, "  \"summary\": {{")?;
    write_json_kv_number(&mut out, "stars_detected", result.stars_detected, 2, true)?;
    write_json_kv_number(&mut out, "stars_returned", result.stars.len(), 2, true)?;
    write_json_kv_float(&mut out, "median_fwhm", result.median_fwhm, 2, true)?;
    write_json_kv_float(&mut out, "median_eccentricity", result.median_eccentricity, 2, true)?;
    write_json_kv_float(&mut out, "median_snr", result.median_snr, 2, true)?;
    write_json_kv_float(&mut out, "background", result.background, 2, true)?;
    write_json_kv_float(&mut out, "noise", result.noise, 2, true)?;
    write_json_kv_bool(&mut out, "possibly_trailed", result.possibly_trailed, 2, false)?;
    writeln!(&mut out, "  }},")?;

    writeln!(&mut out, "  \"layers\": [")?;
    write_layer(&mut out, "bright-reference", "Bright reference stars", bright, &result.stars, true)?;
    write_layer(&mut out, "psf-grid", "Representative PSF grid", psf_grid, &result.stars, true)?;
    write_layer(&mut out, "elongated", "Elongation outliers", elongated, &result.stars, false)?;
    writeln!(&mut out, "  ]")?;
    writeln!(&mut out, "}}")?;

    Ok(out)
}

fn write_layer(
    out: &mut String,
    id: &str,
    label: &str,
    indices: &[usize],
    stars: &[StarMetrics],
    comma: bool,
) -> Result<()> {
    writeln!(out, "    {{")?;
    write_json_kv_string(out, "id", id, 3, true)?;
    write_json_kv_string(out, "label", label, 3, true)?;
    writeln!(out, "      \"items\": [")?;

    for (j, &idx) in indices.iter().enumerate() {
        let item_comma = j + 1 != indices.len();
        write_star_item(out, idx, &stars[idx], 4, item_comma)?;
    }

    writeln!(out, "      ]")?;
    if comma {
        writeln!(out, "    }},")?;
    } else {
        writeln!(out, "    }}")?;
    }
    Ok(())
}

fn write_star_item(
    out: &mut String,
    index: usize,
    s: &StarMetrics,
    indent: usize,
    comma: bool,
) -> Result<()> {
    let pad = "  ".repeat(indent);
    let end = if comma { "," } else { "" };
    let semi_major = (s.fwhm_x * 2.5).clamp(6.0, 60.0);
    let semi_minor = (s.fwhm_y * 2.5).clamp(6.0, 60.0);

    writeln!(out, "{}{{", pad)?;
    write_json_kv_number(out, "index", index, indent + 1, true)?;
    write_json_kv_string(out, "type", "ellipse", indent + 1, true)?;
    write_json_kv_float(out, "x", s.x, indent + 1, true)?;
    write_json_kv_float(out, "y", s.y, indent + 1, true)?;
    write_json_kv_float(out, "semi_major", semi_major, indent + 1, true)?;
    write_json_kv_float(out, "semi_minor", semi_minor, indent + 1, true)?;
    write_json_kv_float(out, "theta", s.theta, indent + 1, true)?;
    write_json_kv_float(out, "fwhm", s.fwhm, indent + 1, true)?;
    write_json_kv_float(out, "fwhm_x", s.fwhm_x, indent + 1, true)?;
    write_json_kv_float(out, "fwhm_y", s.fwhm_y, indent + 1, true)?;
    write_json_kv_float(out, "eccentricity", s.eccentricity, indent + 1, true)?;
    write_json_kv_float(out, "snr", s.snr, indent + 1, true)?;
    write_json_kv_float(out, "flux", s.flux, indent + 1, true)?;
    write_json_kv_float(out, "peak", s.peak, indent + 1, true)?;
    write_json_kv_float(out, "hfr", s.hfr, indent + 1, true)?;
    write_json_kv_float(out, "fit_residual", s.fit_residual, indent + 1, true)?;
    write_json_kv_string(out, "fit_method", &format!("{:?}", s.fit_method), indent + 1, false)?;
    writeln!(out, "{}}}{}", pad, end)?;

    Ok(())
}

fn write_json_kv_string(out: &mut String, key: &str, value: &str, indent: usize, comma: bool) -> Result<()> {
    let pad = "  ".repeat(indent);
    let end = if comma { "," } else { "" };
    write!(out, "{}\"{}\": ", pad, key)?;
    write_json_string(out, value)?;
    writeln!(out, "{}", end)?;
    Ok(())
}

fn write_json_kv_number<T: std::fmt::Display>(out: &mut String, key: &str, value: T, indent: usize, comma: bool) -> Result<()> {
    let pad = "  ".repeat(indent);
    let end = if comma { "," } else { "" };
    writeln!(out, "{}\"{}\": {}{}", pad, key, value, end)?;
    Ok(())
}

fn write_json_kv_float(out: &mut String, key: &str, value: f32, indent: usize, comma: bool) -> Result<()> {
    let pad = "  ".repeat(indent);
    let end = if comma { "," } else { "" };
    if value.is_finite() {
        writeln!(out, "{}\"{}\": {:.6}{}", pad, key, value, end)?;
    } else {
        writeln!(out, "{}\"{}\": null{}", pad, key, end)?;
    }
    Ok(())
}

fn write_json_kv_bool(out: &mut String, key: &str, value: bool, indent: usize, comma: bool) -> Result<()> {
    let pad = "  ".repeat(indent);
    let end = if comma { "," } else { "" };
    writeln!(out, "{}\"{}\": {}{}", pad, key, value, end)?;
    Ok(())
}

fn write_json_string(out: &mut String, value: &str) -> Result<()> {
    out.push('"');
    for c in value.chars() {
        match c {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if c.is_control() => write!(out, "\\u{:04x}", c as u32)?,
            c => out.push(c),
        }
    }
    out.push('"');
    Ok(())
}

#[allow(dead_code)]
fn file_stem(path: &Path) -> String {
    path.file_stem()
        .and_then(|s| s.to_str())
        .unwrap_or("image")
        .to_string()
}
