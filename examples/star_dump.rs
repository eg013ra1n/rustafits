//! Every detected star with its fit, as a table per frame, brightest first. For comparing two versions of the measurement.
//!
//!     cargo run --example star_dump --release -- LIST OUTDIR --max-stars N [--config NAME] [--cfa-only] [--figures FILE] [--runs N]
//!     cargo run --example star_dump --release -- --judge IN.tsv > OUT.tsv
//!
//! `LIST` is a text file with one frame per line: `label<TAB>path`, or a path alone, which is then also the label. An
//! optional third column is the level at which the camera clipped, for a calibrated frame, in the frame's own units. An
//! integer file is read as a raw frame, a float file as a calibrated one; a colour file is skipped with a line on stderr.
//!
//! A frame's table is `OUTDIR/<config>__<label>__<plane>.tsv`: `config` is `cli` unless `--config` names it, `plane` is
//! `mono` or `cfa-green`, and every character of the label that is not a letter, a digit, `-` or `_` becomes `_`.
//! `--max-stars` is the star limit. `theta` is the angle as the solver left it, not folded. The bits of `flags` are 1 for a
//! saturated star, 16 for a voter and 512 for a star fitted as a Gaussian.
//!
//! `--figures FILE` also writes a table with the figures of every frame, one row each. With `--runs N` each frame is measured
//! N times and the column `oy_ms` holds the median time in ms.
//!
//! `--judge IN.tsv` measures nothing. It reads the columns `label`, `measured`, `chi`, `ecc` and `top_axis` of a table and
//! prints the verdict on each row (`star_measure::verdict::judge`). `none`, `nan`, `-` or an empty cell is a missing value.

use std::path::{Path, PathBuf};

use anyhow::{bail, Context, Result};
use astroimage::star_measure::green::measure_green_sites;
use astroimage::star_measure::raw::{read_measurement_frame, RawPlanes};
use astroimage::star_measure::gain::GainSource;
use astroimage::star_measure::{measure_plane, Domain, MeasureOptions, PixelNoise, PlaneMeasurement};

/// The refusal reasons the probe's table counts, in its column order (`r_<name>`).
/// The probe's reasons, then `MostlySaturated` (Athenaeum #35: a clipped core the per-star test refused; the record has no
/// column for it; it is no fit attempt, the verdict refuses the core before the fit: `oy_fitted` leaves it out, as the
/// star's `fitted` field and `apart_deltas` in `tests/one_path_fixtures.rs` do).
const REASONS: [&str; 19] = [
    "Border", "NoFlux", "TooFewPixels", "NoConverge", "Amp", "NarrowerThanPixel", "Line", "CentreAtRim", "CentreMoved", "RegionTooSmall",
    "Quality", "Clipped", "SkyNotFlat", "Blend", "BetaBound", "Runaway", "WideFaint", "Unfitted", "MostlySaturated",
];

/// The probe's reason name: `ok` for an accepted fit, else the reason's name with its first letter in capitals.
fn reason_name(r: Option<astroimage::star_measure::RefusalReason>) -> String {
    match r {
        None => "ok".to_string(),
        Some(r) => {
            let n = r.name();
            let mut c = n.chars();
            c.next().map(|f| f.to_uppercase().collect::<String>() + c.as_str()).unwrap_or_default()
        }
    }
}

/// The dump of one measurement, in the probe's format.
fn dump(pm: &PlaneMeasurement) -> String {
    let mut s = String::from(
        "x\ty\tseed_x\tseed_y\tfwhm_maj\tfwhm_min\ttheta\tbeta\tamp\tbg\tsnr\ts_half\thalf\tn_pix\tn_clipped\titers\tchi2\tflags\treason\tfeff\tchi2n\tdchi\tpre_snr\tweight\tcand\tfmaj_x\tfmin_x\tbeta_x\tfeff_x\tsig_cov\tblock\tsat_clip\tsat_floor\n",
    );
    for q in &pm.stars {
        let f = &q.fit;
        let mut flags = 0u32;
        if f.flags.saturated() {
            flags |= 1;
        }
        if q.voter() {
            flags |= 16;
        }
        if f.flags.gaussian() {
            flags |= 512;
        }
        let feff = f.fwhm_eff.unwrap_or(f64::NAN);
        let pre = f.pre_snr.unwrap_or(f64::NAN);
        let weight = f.weight;
        s.push_str(&format!(
            "{:.3}\t{:.3}\t{:.2}\t{:.2}\t{:.4}\t{:.4}\t{:.4}\t{:.3}\t{:.5e}\t{:.5e}\t{:.2}\t{:.3}\t{}\t{}\t{}\t{}\t{:.3}\t{}\t{}\t{:.4}\t{:.3}\t{:.3}\t{:.3}\t{:.4}\t{}\t{:e}\t{:e}\t{:e}\t{:e}\t{:e}\t{}\t{:.1}\t{:.1}\n",
            f.x, f.y, q.seed.x, q.seed.y, f.fwhm_x, f.fwhm_y, q.theta_solved, f.beta, f.amplitude, f.background, f.snr,
            q.s_half, q.half, q.n_pix, q.n_clipped, q.lm_iters, q.chi2, flags, reason_name(q.reason), feff,
            q.chi2_pearson, q.dchi2, pre, weight, u8::from(q.visited), f.fwhm_x, f.fwhm_y, f.beta, feff, f.sigma_d.unwrap_or(f64::NAN), u8::from(f.flags.block()),
            q.sat_clip, q.sat_floor
        ));
    }
    s
}

/// A frame's time and site from its header, as the probe's `v1_*` columns read them: `DATE-OBS` as written, `EXPTIME` (else
/// `EXPOSURE`) in seconds, `SITELAT` / `SITELONG` (else `OBSGEO-B` / `OBSGEO-L`, east positive) in degrees as a number or
/// sexagesimal, `SITEELEV` (else `OBSGEO-H`) in metres.
struct Facts {
    dateobs: Option<String>,
    exptime: Option<f64>,
    lat: Option<f64>,
    lon: Option<f64>,
    elev: Option<f64>,
}

/// An angle in degrees written as a number or sexagesimally (`+34 55 59.9`, `34:55:59.9`, `-032d55m`): degrees, minutes and
/// seconds with one sign. The record's own reader, kept here because the library has none (the sky reasons of the verdict
/// module, and its ephemeris, are gone, #34); the time and site columns stay for the lab's tables.
fn parse_angle(text: &str) -> Option<f64> {
    let s = text.trim().trim_matches('\'').trim();
    if s.is_empty() {
        return None;
    }
    if let Ok(v) = s.parse::<f64>() {
        return v.is_finite().then_some(v);
    }
    let neg = s.starts_with('-');
    let body = s.trim_start_matches(['+', '-']);
    let parts: Vec<f64> = body
        .split(|c: char| matches!(c, ' ' | ':' | 'd' | 'm' | 's' | '\'' | '"'))
        .filter(|p| !p.is_empty())
        .map(|p| p.parse::<f64>())
        .collect::<Result<_, _>>()
        .ok()?;
    if parts.is_empty() || parts.len() > 3 {
        return None;
    }
    let v = parts.iter().zip([1.0, 60.0, 3_600.0]).map(|(p, d)| p / d).sum::<f64>();
    let v = if neg { -v } else { v };
    v.is_finite().then_some(v)
}

impl Facts {
    fn read(path: &Path) -> Facts {
        let map = match astroimage::header::read_header_key_map(path) {
            Ok(m) => m,
            Err(e) => {
                eprintln!("facts\t{}\tno header ({e:#}); time and site unknown", path.display());
                return Facts { dateobs: None, exptime: None, lat: None, lon: None, elev: None };
            }
        };
        let text = |k: &str| map.get(k).map(|v| v.trim().trim_matches('\'').trim().to_string()).filter(|v| !v.is_empty());
        let angle = |a: &str, b: &str| text(a).and_then(|v| parse_angle(&v)).or_else(|| text(b).and_then(|v| parse_angle(&v)));
        let number = |a: &str, b: &str| map.number(a).or_else(|| map.number(b)).filter(|v| v.is_finite());
        Facts {
            // a tab or a newline in the value would break the row
            dateobs: text("DATE-OBS").map(|v| v.replace(['\t', '\n', '\r'], " ")),
            exptime: number("EXPTIME", "EXPOSURE"),
            lat: angle("SITELAT", "OBSGEO-B"),
            lon: angle("SITELONG", "OBSGEO-L"),
            elev: number("SITEELEV", "OBSGEO-H"),
        }
    }
}

/// The probe's summary-table header (`timed`: with the `oy_ms` column of `--runs N`).
pub fn table_header(timed: bool) -> String {
    let mut head: Vec<String> = ["config", "label", "plane", "w", "h"].map(String::from).to_vec();
    head.extend("oy_frame oy_voting oy_accepted oy_fitted oy_seeds oy_found oy_beta oy_ecc".split(' ').map(String::from));
    // the probe's order: the wall time follows `oy_ecc`
    if timed {
        head.push("oy_ms".to_string());
    }
    head.extend("lm_iters lm_evals gain gain_src oy_frame_eff".split(' ').map(String::from));
    head.extend(REASONS.iter().map(|r| format!("r_{r}")));
    head.extend(
        ("oy_shape_n oy_shape_cov oy_hfr oy_snr oy_snr_weight oy_psf_signal oy_stars_detected oy_trail_r2 oy_whole oy_s6_voters oy_s6_ext_voters oy_s6_c \
          v1_measured v1_voters v1_chi v1_chi_n v1_top_axis v1_top_n v1_ext_seeds v1_ext_share v1_ext_withdrawn v1_stars v1_bg v1_fwhm v1_ecc v1_domain v1_gain \
          v1_dateobs v1_exptime v1_lat v1_lon v1_elev")
            .split(' ')
            .filter(|c| !c.is_empty())
            .map(String::from),
    );
    head.join("\t") + "\n"
}

/// One frame's measurement, as the example writes it.
pub struct FrameRun {
    /// `mono` or `cfa-green`.
    pub plane: &'static str,
    /// The per-star dump, in the probe's format.
    pub dump: String,
    /// The summary-table row (tab separated, no newline).
    pub row: String,
    pub pm: PlaneMeasurement,
}

/// What `measure_file` made of a frame.
pub enum Measured {
    Run(Box<FrameRun>),
    /// Left out on purpose (`--cfa-only` on a mono frame).
    Left,
    /// Skipped, with a line on stderr: a file that cannot be read, or a debayered one.
    Skipped,
}

/// Read and measure the file at `path` as the example does. `gain` stands for a raw file's own, e- per ADU; `None` = as the
/// measurement finds it. `runs` is `--runs N`; `Err` is a table with no column for a
/// refusal, never a file that cannot be read.
#[allow(clippy::too_many_arguments)]
pub fn measure_file(label: &str, path: &str, ceiling: Option<f64>, gain: Option<f64>, config: &str, max_stars: usize, cfa_only: bool, runs: Option<usize>) -> Result<Measured> {
    let frame = match read_measurement_frame(Path::new(path)) {
        Ok(r) => r,
        Err(e) => {
            eprintln!("skip\t{label}\t{e:#}");
            return Ok(Measured::Skipped);
        }
    };
    let (w, h) = (frame.w, frame.h);
    if cfa_only && matches!(frame.planes, RawPlanes::Mono(_)) {
        return Ok(Measured::Left);
    }
    let mut domain = frame.domain;
    if let (Some(c), Domain::Calibrated { ceiling: stated, .. }) = (ceiling, &mut domain) {
        *stated = Some(c);
    }
    if let (Some(g), Domain::RawAdu { gain_e_per_adu, .. }) = (gain, &mut domain) {
        *gain_e_per_adu = Some(g);
    }
    let opts = MeasureOptions { domain, pixel_noise: PixelNoise::White, ring_census: true, ..MeasureOptions::with_limit(max_stars) };
    let plane = match &frame.planes {
        RawPlanes::Mono(_) => "mono",
        RawPlanes::Cfa { .. } => "cfa-green",
        RawPlanes::Rgb(_) => {
            eprintln!("skip\t{label}\ta debayered file");
            return Ok(Measured::Skipped);
        }
    };
    let measure = || match &frame.planes {
        RawPlanes::Mono(p) => measure_plane(p, w, h, &opts, None),
        RawPlanes::Cfa { mosaic, pattern } => measure_green_sites(mosaic, w, h, *pattern, &opts, None),
        RawPlanes::Rgb(_) => unreachable!("a debayered file was skipped above"),
    };
    let mut times = Vec::new();
    let mut pm = None;
    for _ in 0..runs.unwrap_or(1) {
        let t = std::time::Instant::now();
        pm = Some(measure());
        times.push(t.elapsed().as_secs_f64() * 1e3);
    }
    let pm = pm.context("--runs 0")?;
    let facts = Facts::read(Path::new(path));
    let full = |v: Option<f64>| v.map_or("none".to_string(), |x| format!("{x:e}"));
    let three = |v: Option<f64>| v.map_or("none".to_string(), |x| format!("{x:.3}"));
    let five = |v: Option<f64>| v.map_or("none".to_string(), |x| format!("{x:.5}"));
    let fr = &pm.frame;
    let reason_count = |name: &str| pm.stars.iter().filter(|q| q.reason.is_some() && reason_name(q.reason) == name).count();
    let known: usize = REASONS.iter().map(|r| reason_count(r)).sum();
    let refused = pm.stars.iter().filter(|q| q.reason.is_some()).count();
    if known != refused {
        bail!("{label}: {} seeds refused for a reason the probe's table has no column for", refused - known);
    }
    // the probe's count: every seed a fit was attempted on (not Border, NoFlux, Unfitted or MostlySaturated: the last is
    // refused by the clipped-star verdict before any fit, Athenaeum #35 Codex r9 P3)
    let fitted = pm
        .stars
        .iter()
        .filter(|q| !matches!(reason_name(q.reason).as_str(), "Border" | "NoFlux" | "Unfitted" | "MostlySaturated"))
        .count();
    // the probe's figures of a frame that is not measured are absent, and its voter counts with them (0)
    let (voters, ext_voters) = if fr.measured() {
        pm.stars.iter().enumerate().filter(|(_, q)| q.voter()).fold((0usize, 0usize), |(v, e), (i, _)| {
            (v + 1, e + usize::from(pm.seed_extended.get(i).copied().unwrap_or(false)))
        })
    } else {
        (0, 0)
    };
    let gain_src = match pm.gain_source {
        GainSource::Stated => "header",
        GainSource::Cells => "cells",
        GainSource::SkyRatio => "sky-ratio",
        GainSource::None => "none",
    };
    let point_like = pm.seeds.saturating_sub(pm.extended_seeds).to_string();
    // the voters' trail R^2 (the probe's `oy_trail_r2`, S6): `trail_r_squared` of the voters' angles as the solver left them (the production fit's, unfolded) at the frame's fitted (pre-pixel) width, 0 when it
    // is not a number (the probe's `finite_or_zero`); a frame that is not measured has none (`none`, as in the probe's table)
    let trail_r2 = {
        let thetas: Vec<f64> = pm.stars.iter().filter(|q| q.voter()).map(|q| q.theta_solved).collect();
        let r = astroimage::star_measure::trail::trail_r_squared(&thetas, fr.fwhm_prepixel_px.unwrap_or(0.0));
        fr.measured().then(|| if r.is_finite() { r } else { 0.0 })
    };
    let mut cells: Vec<String> = vec![config.to_string(), label.to_string(), plane.to_string(), w.to_string(), h.to_string()];
    cells.extend([
        five(fr.fwhm_prepixel_px),
        fr.voters.to_string(),
        pm.accepted().count().to_string(),
        fitted.to_string(),
        pm.seeds.to_string(),
        pm.found.to_string(),
        three(fr.beta),
        three(fr.eccentricity),
    ]);
    // the probe's order: the wall time follows `oy_ecc`
    if runs.is_some() {
        times.sort_by(f64::total_cmp);
        cells.push(format!("{:.0}", times[times.len() / 2]));
    }
    cells.extend([
        pm.lm_iters.to_string(),
        pm.lm_evals.to_string(),
        pm.gain.map_or_else(|| "none".to_string(), |g| format!("{g:.4}")),
        gain_src.to_string(),
        five(fr.fwhm_px),
    ]);
    cells.extend(REASONS.iter().map(|r| reason_count(r).to_string()));
    cells.extend([
        fr.shape_n.to_string(),
        fr.shape_cov.to_string(),
        full(fr.hfr_median),
        full(fr.snr_median),
        full(fr.snr_weight),
        full(fr.psf_signal),
        point_like.clone(),
        full(trail_r2),
        u8::from(pm.whole).to_string(),
        voters.to_string(),
        ext_voters.to_string(),
        full(pm.aperture_correction),
        u8::from(fr.measured()).to_string(),
        fr.voters.to_string(),
        full(fr.chi),
        fr.chi_n.to_string(),
        full(fr.top_axis),
        fr.top_n.to_string(),
        fr.extended_seeds.to_string(),
        format!("{:e}", fr.extended_share),
        "0".to_string(),
        point_like,
        format!("{:e}", pm.sky.median),
        full(fr.fwhm_prepixel_px),
        full(fr.eccentricity),
        match frame.domain {
            Domain::Calibrated { .. } => "cal",
            Domain::RawAdu { .. } => "raw",
        }
        .to_string(),
        full(frame.domain.gain_e_per_working_adu()),
        facts.dateobs.as_deref().unwrap_or("none").to_string(),
        full(facts.exptime),
        full(facts.lat),
        full(facts.lon),
        full(facts.elev),
    ]);
    Ok(Measured::Run(Box::new(FrameRun { plane, dump: dump(&pm), row: cells.join("\t"), pm })))
}

/// The file name of a frame's dump: `<config>__<safe label>__<plane>.tsv`, the label with every character that is not a
/// letter, a digit, `-` or `_` replaced by `_`.
pub fn dump_file_name(config: &str, label: &str, plane: &str) -> String {
    let safe: String = label.chars().map(|c| if c.is_ascii_alphanumeric() || c == '-' || c == '_' { c } else { '_' }).collect();
    format!("{config}__{safe}__{plane}.tsv")
}

/// `--judge`: the table of signals, each row judged alone. Prints the table to stdout.
fn judge_mode(input: &Path) -> Result<()> {
    use astroimage::star_measure::verdict::{self, FrameSignals};
    let text = std::fs::read_to_string(input).with_context(|| input.display().to_string())?;
    let mut lines = text.lines().filter(|l| !l.trim().is_empty());
    let head: Vec<&str> = lines.next().with_context(|| format!("{}: empty", input.display()))?.split('\t').collect();
    let need = |name: &str| head.iter().position(|h| *h == name).with_context(|| format!("{}: no column {name}", input.display()));
    let (c_label, c_meas) = (need("label")?, need("measured")?);
    let (c_chi, c_ecc, c_axis) = (need("chi")?, need("ecc")?, need("top_axis")?);
    // the ring census (`ring_tested` and `rings`): a table without the columns has no count
    let col = |a: &str| head.iter().position(|h| *h == a);
    let (c_tested, c_ring) = (col("ring_tested"), col("rings"));
    let num = |s: Option<&&str>| -> Option<f64> {
        let s = s?.trim();
        if s.is_empty() || s == "none" || s == "-" {
            return None;
        }
        s.parse::<f64>().ok().filter(|v| v.is_finite())
    };
    let o = |x: Option<f64>| x.map_or("none".to_string(), |v| format!("{v:e}"));
    let count_of = |c: &[&str], at: Option<usize>| -> Option<u32> { c.get(at?)?.trim().parse::<u32>().ok() };
    let mut s = String::from("label\tverdict\treason\tchi\tecc\ttop_axis\tring_tested\trings\tverdicts\n");
    let mut count: std::collections::BTreeMap<&str, usize> = Default::default();
    let mut frames = 0usize;
    for l in lines {
        let c: Vec<&str> = l.split('\t').collect();
        let f = FrameSignals {
            measured: c.get(c_meas).is_some_and(|v| v.trim() == "1"),
            chi: num(c.get(c_chi)),
            ecc: num(c.get(c_ecc)),
            top_axis: num(c.get(c_axis)),
            ring_tested: count_of(&c, c_tested),
            rings: count_of(&c, c_ring),
            // the table has no columns for them
            streak_cover: None,
            second_image_light: None,
        };
        let j = verdict::judge(&f);
        let (first, first_reasons) = match j.verdicts.first() {
            Some((v, rs)) => (v.as_str(), rs.iter().map(|x| x.as_str()).collect::<Vec<_>>().join("+")),
            None => ("-", "-".to_string()),
        };
        *count.entry(first).or_default() += 1;
        frames += 1;
        let all = if j.verdicts.is_empty() {
            "-".to_string()
        } else {
            j.verdicts
                .iter()
                .map(|(v, rs)| format!("{}[{}]", v.as_str(), rs.iter().map(|x| x.as_str()).collect::<Vec<_>>().join("+")))
                .collect::<Vec<_>>()
                .join(";")
        };
        s.push_str(&format!(
            "{}\t{first}\t{first_reasons}\t{}\t{}\t{}\t{}\t{}\t{all}\n",
            c.get(c_label).unwrap_or(&""),
            o(f.chi),
            o(f.ecc),
            o(f.top_axis),
            f.ring_tested.map_or("none".to_string(), |n| n.to_string()),
            f.rings.map_or("none".to_string(), |n| n.to_string()),
        ));
    }
    print!("{s}");
    eprintln!("judged {frames} frames: {count:?}");
    Ok(())
}

#[allow(dead_code)]
fn main() -> Result<()> {
    let mut args = std::env::args().skip(1);
    let mut first = std::env::args().skip(1);
    if first.next().as_deref() == Some("--judge") {
        let input = first.next().context("--judge needs a table (IN.tsv)")?;
        return judge_mode(Path::new(&input));
    }
    let (Some(list), Some(out)) = (args.next(), args.next()) else {
        bail!("usage: star_dump LIST OUTDIR --max-stars N [--config NAME] [--cfa-only] [--figures FILE] [--runs N]");
    };
    let (mut max_stars, mut config, mut cfa_only, mut figures, mut runs) = (None, "cli".to_string(), false, None::<PathBuf>, None::<usize>);
    while let Some(a) = args.next() {
        match a.as_str() {
            "--max-stars" => {
                let v = args.next().context("--max-stars needs a number")?;
                max_stars = Some(v.parse::<usize>().with_context(|| format!("--max-stars {v}"))?);
            }
            "--config" => config = args.next().context("--config needs a name")?,
            "--cfa-only" => cfa_only = true,
            "--figures" => figures = Some(PathBuf::from(args.next().context("--figures needs a file")?)),
            "--runs" => {
                let v = args.next().context("--runs needs a number")?;
                runs = Some(v.parse::<usize>().ok().filter(|n| *n >= 1).with_context(|| format!("--runs {v}: a whole number of at least 1"))?);
            }
            other => bail!("unknown argument {other}"),
        }
    }
    let Some(max_stars) = max_stars else {
        bail!("--max-stars N is required (no default)");
    };
    let out = PathBuf::from(out);
    std::fs::create_dir_all(&out).with_context(|| out.display().to_string())?;
    let text = std::fs::read_to_string(&list).with_context(|| list.clone())?;
    let (mut written, mut skipped) = (0usize, 0usize);
    // the ring census (the Defocused verdict's evidence, Athenaeum #34) follows the probe's columns in the table this binary writes; the
    // probe's own table, which `measure_file` and `table_header` match, has none
    let mut table = table_header(runs.is_some());
    table.pop();
    table.push_str("\tring_tested\trings\n");
    for line in text.lines().filter(|l| !l.trim().is_empty()) {
        let (label, rest) = line.split_once('\t').unwrap_or((line, line));
        let (path, ceiling) = match rest.split_once('\t') {
            Some((path, c)) => (path, Some(c.trim().parse::<f64>().with_context(|| format!("{label}: the ceiling {c}"))?)),
            None => (rest, None),
        };
        let run = match measure_file(label, path, ceiling, None, &config, max_stars, cfa_only, runs)? {
            Measured::Run(r) => r,
            Measured::Left => continue,
            Measured::Skipped => {
                skipped += 1;
                continue;
            }
        };
        let file = out.join(dump_file_name(&config, label, run.plane));
        std::fs::write(&file, run.dump.as_bytes()).with_context(|| file.display().to_string())?;
        let count = |n: Option<u32>| n.map_or("none".to_string(), |n| n.to_string());
        table.push_str(&format!("{}\t{}\t{}\n", run.row, count(run.pm.ring_tested), count(run.pm.rings)));
        let pm = &run.pm;
        eprintln!(
            "ok\t{label}\t{}\tvoters {}\tvisited {}\twhole {}\tfwhm_px {}\tsat_level {}\tsat_evidence {}\tflagged {}\tflagged_listed {}",
            pm.seeds,
            pm.frame.voters,
            pm.visited,
            pm.whole,
            pm.frame.fwhm_px.map_or("NaN".to_string(), |f| format!("{f:.5}")),
            pm.sat_level,
            pm.sat_evidence,
            pm.stars.iter().filter(|q| q.fit.flags.saturated()).count(),
            pm.stars.iter().filter(|q| q.fit.flags.saturated() && q.accepted()).count()
        );
        written += 1;
    }
    if let Some(f) = figures {
        std::fs::write(&f, table).with_context(|| f.display().to_string())?;
    }
    eprintln!("written {written}, skipped {skipped}");
    Ok(())
}
