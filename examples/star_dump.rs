//! The one path's per-star dump: one table per mono or Bayer frame, one row per seed of the detection list in the list's
//! order (flux rank, brightest first), in the format, precision and row order of the pinned probe's `--dump-stars`
//! files with `--dump-exact` (`oy_probe-3aaab3a`; `port/seed-dump-format-3aaab3a.txt`). The port's identity proof reads
//! them against the probe's (`port/tools/cmp_port.py --contract`, plan one-yardstick Task 7a, ruling 7a-IDENTITY).
//!
//!     cargo run -p rustafits --example star_dump --release -- LIST OUTDIR --max-stars N [--config NAME] [--cfa-only] [--figures FILE] [--runs N]
//!     cargo run -p rustafits --example star_dump --release -- --judge IN.tsv > OUT.tsv
//!
//! `--judge IN.tsv` measures nothing: it judges a table of per-frame signals (`star_measure::verdict`, plan Task 8v) and prints
//! 3aaab3a's judge columns plus `verdicts`, `ecc_peers_median` and the relative rule's smear figures `smear`, `smear_peers_median`,
//! `major_peers_median` and `smear_excess` (issue #28; sensor pixels). The table's columns are read by name: `label`, `group` (the own night's
//! peers), `measured`, `chi`, `ecc`, `top_axis`, `fwhm`, `stars`, `bg` (or `v1_bg`), `dateobs`, `exptime`, `lat`, `lon`, and optional `elev`,
//! `shape_group` (the all-nights shape peers; default = `group`), `ra` and `dec` (the target, J2000 degrees; absent = the target is unknown),
//! `binning` (the frame's binning factor, which scales `smear` and `major` to sensor pixels for the relative rule; absent or empty = 1),
//! `smear` and `major` (the shape voters' median smear s = a e and major axis a, image pixels, each star's own paired axes before the pixel's box:
//! the `oy_smear` and `oy_major` columns of `--figures`; absent or empty in either = no smear, the rule does not fire) and `exptime_hdr` (read in place of `exptime` where it is not empty). `none`, `nan`, `-` or an empty cell is a missing value. Mid-exposure is
//! DATE-OBS plus half the exposure (UTC). The `verdict` column is the first verdict (`-` for none) and `reason` its reasons joined by `+`;
//! `verdicts` lists all of them as `verdict[reason+reason];verdict[reason]`.
//!
//! `LIST`: one frame per line, `label<TAB>path` or a bare path (the label is then the path); a file's domain is decided by
//! the library (`astroimage::star_measure::raw::read_measurement_frame`, DOMAIN RULING r2) on the file's sample format: an
//! integer format (FITS BITPIX 8, 16 and 32, XISF UInt8, UInt16 and UInt32) is a raw frame in its ADU, a float format (FITS
//! -32 and -64, XISF Float32 and Float64, divided back by 65535) a calibrated light; a colour file is skipped with a line on stderr. `--max-stars N` is required (no default): the host's star limit, counted in voters.
//! `OUTDIR/<config>__<safe label>__<plane>.tsv`, `config` defaulting to `cli`, the label with every character that is
//! not a letter, a digit, `-` or `_` replaced by `_`, the plane `mono` or `cfa-green`.
//!
//! `theta` is the angle as the solver left it (`SeedOutcome::theta_solved`, not folded), as the probe writes it.
//! `sig_cov` (the probe's last column under `--shape 1`) is the star's σ_d from the fit's covariance
//! (`StarFit::sigma_d`) in `{:e}`, full precision, `NaN` where the fit gave none; the contract compares it on the accepted
//! voter rows. The extra last column `block` is the port's BLOCK flag (the probe has no such bit; the contract compares it
//! with the reference's visited-at-weight-1 rows).
//!
//! `--figures FILE` also writes the frame table, one row per frame, in the probe's summary TSV's columns, in its order and its
//! spelling (`cmp_port.py --cols` reads it against the reference's): the key `config label plane` (the label as the list gives
//! it), `w h`, the frame figures `oy_frame` (the pre-pixel FWHM, `5` decimals, `none` when absent) and `oy_frame_eff` (the
//! effective one), the voting / accepted / fitted / seeds / found counts, `oy_beta oy_ecc` (`3` decimals, `none` for an
//! absent figure), `lm_iters lm_evals`, `gain gain_src` (`header`, `cells`, `sky-ratio` or `fallback`), every refusal count
//! `r_<Reason>` in the probe's order, `oy_shape_n oy_shape_cov`, the voter figures `oy_hfr oy_snr oy_snr_weight
//! oy_psf_signal`, `oy_stars_detected oy_trail_r2 oy_whole oy_s6_voters oy_s6_ext_voters oy_s6_c`, and every `v1_*` column
//! (`v1_measured v1_voters`, the verdict signals `v1_chi v1_chi_n v1_top_axis v1_top_n v1_ext_seeds v1_ext_share
//! v1_ext_withdrawn v1_stars v1_bg v1_fwhm v1_ecc`, `v1_domain v1_gain` and the header's time and site `v1_dateobs v1_exptime
//! v1_lat v1_lon v1_elev`, then the port's own `oy_smear oy_major` (the shape voters' median smear and major axis, image pixels, appended last; the
//! `--judge` table's `smear` and `major`); the probe's `{:e}` spelling, `none` for an absent value). No timing column and no `prod_*` column is
//! written unless `--runs N` is given: the measurement is then run N times (N >= 1; the table and dumps are the last run's)
//! and the column `oy_ms` (after `oy_ecc`, where the probe writes it) carries the median wall time of one run in ms. The probe's `oy_trail_r2w` and `oy_s6_hfr_n` are
//! not written (`oy_trail_r2` is: the voters' trail R^2, Task 8; the weighted one is the probe's own variant), the port keeps no count of the voters with a finite HFR, and the probe's
//! per-stage times and its production-path columns (`prod_*`) have no counterpart on the one path. `v1_ext_withdrawn` is `0`
//! on every frame: the port withdraws no extended seed's vote (the record's `--v1-ext-vote 1`).
//!
//! The `flags` column carries the probe's bits for what the port knows: 1 saturated start window, 16 voter, 512 Gaussian limit; the probe's
//! diagnostic bits (grown, β fixed, the two sky tests, the Gaussian-limit refusals) are not reproduced, and neither
//! is the probe's `s_half` / `half` on a refused row's later windows (they are not part of the contract).

use std::path::{Path, PathBuf};

use anyhow::{bail, Context, Result};
use astroimage::star_measure::green::measure_green_sites;
use astroimage::star_measure::raw::{read_measurement_frame, RawPlanes};
use astroimage::star_measure::gain::GainSource;
use astroimage::star_measure::{measure_plane, Domain, MeasureOptions, PixelNoise, PlaneMeasurement};

/// The refusal reasons the probe's table counts, in its column order (`r_<name>`).
const REASONS: [&str; 18] = [
    "Border", "NoFlux", "TooFewPixels", "NoConverge", "Amp", "NarrowerThanPixel", "Line", "CentreAtRim", "CentreMoved", "RegionTooSmall",
    "Quality", "Clipped", "SkyNotFlat", "Blend", "BetaBound", "Runaway", "WideFaint", "Unfitted",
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
        "x\ty\tseed_x\tseed_y\tfwhm_maj\tfwhm_min\ttheta\tbeta\tamp\tbg\tsnr\ts_half\thalf\tn_pix\tn_clipped\titers\tchi2\tflags\treason\tfeff\tchi2n\tdchi\tpre_snr\tweight\tcand\tfmaj_x\tfmin_x\tbeta_x\tfeff_x\tsig_cov\tblock\n",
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
            "{:.3}\t{:.3}\t{:.2}\t{:.2}\t{:.4}\t{:.4}\t{:.4}\t{:.3}\t{:.5e}\t{:.5e}\t{:.2}\t{:.3}\t{}\t{}\t{}\t{}\t{:.3}\t{}\t{}\t{:.4}\t{:.3}\t{:.3}\t{:.3}\t{:.4}\t{}\t{:e}\t{:e}\t{:e}\t{:e}\t{:e}\t{}\n",
            f.x, f.y, q.seed.x, q.seed.y, f.fwhm_x, f.fwhm_y, q.theta_solved, f.beta, f.amplitude, f.background, f.snr,
            q.s_half, q.half, q.n_pix, q.n_clipped, q.lm_iters, q.chi2, flags, reason_name(q.reason), feff,
            q.chi2_pearson, q.dchi2, pre, weight, u8::from(q.visited), f.fwhm_x, f.fwhm_y, f.beta, feff, f.sigma_d.unwrap_or(f64::NAN), u8::from(f.flags.block())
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
/// seconds with one sign. The record's own reader, kept here because the library has none yet; the verdict module's
/// `ephemeris::parse_angle` (Task V) replaces this copy.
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
          v1_dateobs v1_exptime v1_lat v1_lon v1_elev oy_smear oy_major")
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

/// Read and measure the file at `path` as the example does. `runs` is `--runs N`; `Err` is a table with no column for a
/// refusal, never a file that cannot be read.
pub fn measure_file(label: &str, path: &str, config: &str, max_stars: usize, cfa_only: bool, runs: Option<usize>) -> Result<Measured> {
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
    let opts = MeasureOptions { domain: frame.domain, pixel_noise: PixelNoise::White, ..MeasureOptions::with_limit(max_stars) };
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
    // the probe's count: every seed a fit was attempted on (not Border, NoFlux or Unfitted)
    let fitted = pm.stars.iter().filter(|q| !matches!(reason_name(q.reason).as_str(), "Border" | "NoFlux" | "Unfitted")).count();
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
        GainSource::Fallback => "fallback",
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
        format!("{:.4}", pm.gain),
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
        // appended last (the lab reads the columns by name): the shape voters' median smear and major axis, image pixels
        full(fr.smear_px),
        full(fr.major_px),
    ]);
    Ok(Measured::Run(Box::new(FrameRun { plane, dump: dump(&pm), row: cells.join("\t"), pm })))
}

/// The file name of a frame's dump: `<config>__<safe label>__<plane>.tsv`, the label with every character that is not a
/// letter, a digit, `-` or `_` replaced by `_`.
pub fn dump_file_name(config: &str, label: &str, plane: &str) -> String {
    let safe: String = label.chars().map(|c| if c.is_ascii_alphanumeric() || c == '-' || c == '_' { c } else { '_' }).collect();
    format!("{config}__{safe}__{plane}.tsv")
}

/// `--judge`: the table of signals judged night by night (the groups in their first appearance, the frames in input order; the shape peers of a
/// night are the frames sharing its first frame's `shape_group`). Prints the table to stdout.
fn judge_mode(input: &Path) -> Result<()> {
    use astroimage::star_measure::verdict::{self, ephemeris, FrameSignals, RaDec, Site};
    let text = std::fs::read_to_string(input).with_context(|| input.display().to_string())?;
    let mut lines = text.lines().filter(|l| !l.trim().is_empty());
    let head: Vec<&str> = lines.next().with_context(|| format!("{}: empty", input.display()))?.split('\t').collect();
    let col = |name: &str| head.iter().position(|h| *h == name);
    let need = |name: &str| col(name).with_context(|| format!("{}: no column {name}", input.display()));
    let (c_label, c_group, c_meas) = (need("label")?, need("group")?, need("measured")?);
    let c_bg = col("bg").or_else(|| col("v1_bg")).with_context(|| format!("{}: no column bg (or v1_bg)", input.display()))?;
    let (c_chi, c_ecc, c_axis, c_fwhm, c_stars) = (need("chi")?, need("ecc")?, need("top_axis")?, need("fwhm")?, need("stars")?);
    let (c_date, c_exp, c_lat, c_lon) = (need("dateobs")?, need("exptime")?, need("lat")?, need("lon")?);
    let (c_elev, c_shape, c_ra, c_dec, c_exp_hdr) = (col("elev"), col("shape_group"), col("ra"), col("dec"), col("exptime_hdr"));
    let c_bin = col("binning");
    let (c_smear, c_major) = (col("smear"), col("major"));
    let num = |s: Option<&&str>| -> Option<f64> {
        let s = s?.trim();
        if s.is_empty() || s == "none" || s == "-" {
            return None;
        }
        s.parse::<f64>().ok().filter(|v| v.is_finite())
    };
    struct Row {
        label: String,
        group: String,
        shape: String,
        f: FrameSignals,
    }
    let mut rows: Vec<Row> = Vec::new();
    for l in lines {
        let c: Vec<&str> = l.split('\t').collect();
        let start = ephemeris::julian_date_iso(c.get(c_date).copied().unwrap_or(""));
        let exp_hdr = c_exp_hdr.and_then(|k| c.get(k)).filter(|v| !v.trim().is_empty());
        let exp = num(exp_hdr.or_else(|| c.get(c_exp)));
        let mid = match (start, exp) {
            (Some(j), Some(e)) if e >= 0.0 => Some(j + 0.5 * e / 86_400.0),
            _ => None,
        };
        let site = match (num(c.get(c_lat)), num(c.get(c_lon))) {
            (Some(lat), Some(lon)) => Some(Site { lat_deg: lat, lon_deg: lon, height_m: c_elev.and_then(|k| num(c.get(k))).unwrap_or(0.0) }),
            _ => None,
        };
        let target = match (c_ra.and_then(|k| num(c.get(k))), c_dec.and_then(|k| num(c.get(k)))) {
            (Some(ra_deg), Some(dec_deg)) => Some(RaDec { ra_deg, dec_deg }),
            _ => None,
        };
        let group = c.get(c_group).unwrap_or(&"").to_string();
        let shape = c_shape.and_then(|k| c.get(k)).filter(|v| !v.is_empty()).map_or_else(|| group.clone(), |v| v.to_string());
        rows.push(Row {
            label: c.get(c_label).unwrap_or(&"").to_string(),
            group,
            shape,
            f: FrameSignals {
                measured: c.get(c_meas).is_some_and(|v| v.trim() == "1"),
                chi: num(c.get(c_chi)),
                ecc: num(c.get(c_ecc)),
                top_axis: num(c.get(c_axis)),
                fwhm: num(c.get(c_fwhm)),
                smear: c_smear.and_then(|k| num(c.get(k))),
                major: c_major.and_then(|k| num(c.get(k))),
                binning: c_bin.and_then(|k| num(c.get(k))),
                stars: num(c.get(c_stars)),
                background: num(c.get(c_bg)),
                mid_exposure_jd: mid,
                site,
                target,
            },
        });
    }
    let mut order: Vec<String> = Vec::new();
    let mut members: std::collections::HashMap<String, Vec<usize>> = std::collections::HashMap::new();
    let mut shape_members: std::collections::HashMap<String, Vec<FrameSignals>> = std::collections::HashMap::new();
    for (k, r) in rows.iter().enumerate() {
        if !members.contains_key(&r.group) {
            order.push(r.group.clone());
        }
        members.entry(r.group.clone()).or_default().push(k);
        shape_members.entry(r.shape.clone()).or_default().push(r.f);
    }
    let mut judged: Vec<Option<verdict::Judgement>> = vec![None; rows.len()];
    for g in &order {
        let idx = &members[g];
        let own: Vec<FrameSignals> = idx.iter().map(|&k| rows[k].f).collect();
        let shape = &shape_members[&rows[idx[0]].shape];
        for (k, j) in idx.iter().zip(verdict::judge_night(&own, shape)) {
            judged[*k] = Some(j);
        }
    }
    let o = |x: Option<f64>| x.map_or("none".to_string(), |v| format!("{v:e}"));
    let mut s = String::from("label\tgroup\tgroup_frames\tlone\tverdict\treason\tchi\tchi_median\tchi_scale\tchi_z\tecc\ttop_axis\tfwhm\tfwhm_median\tfwhm_ratio\tstars\tstars_median\tstars_ratio\tbg\tbg_median\tbg_ratio\tjd_mid\tsun_alt\tmoon_alt\tmoon_illum\tsky_reason\tverdicts\tecc_peers_median\tsmear\tsmear_peers_median\tmajor_peers_median\tsmear_excess\n");
    let mut count: std::collections::BTreeMap<&str, usize> = Default::default();
    for (r, j) in rows.iter().zip(&judged) {
        let j = j.as_ref().expect("every frame is in a group");
        let e = &j.evidence;
        let (first, first_reasons) = match j.verdicts.first() {
            Some((v, rs)) => (v.as_str(), rs.iter().map(|x| x.as_str()).collect::<Vec<_>>().join("+")),
            None => ("-", "-".to_string()),
        };
        *count.entry(first).or_default() += 1;
        let all = if j.verdicts.is_empty() {
            "-".to_string()
        } else {
            j.verdicts
                .iter()
                .map(|(v, rs)| format!("{}[{}]", v.as_str(), rs.iter().map(|x| x.as_str()).collect::<Vec<_>>().join("+")))
                .collect::<Vec<_>>()
                .join(";")
        };
        let sky = e.sky;
        s.push_str(&format!(
            "{}\t{}\t{}\t{}\t{first}\t{first_reasons}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{all}\t{}\t{}\t{}\t{}\t{}\n",
            r.label,
            r.group,
            e.group_frames,
            e.lone as u8,
            o(e.signals.chi),
            o(e.chi_median),
            o(e.chi_scale),
            o(e.chi_z),
            o(e.signals.ecc),
            o(e.signals.top_axis),
            o(e.signals.fwhm),
            o(e.fwhm_median),
            o(e.fwhm_ratio),
            o(e.signals.stars),
            o(e.stars_median),
            o(e.stars_ratio),
            o(e.signals.background),
            o(e.background_median),
            o(e.background_ratio),
            o(e.signals.mid_exposure_jd),
            o(sky.map(|k| k.sun_alt_deg)),
            o(sky.map(|k| k.moon_alt_deg)),
            o(sky.map(|k| k.moon_illuminated)),
            verdict::sky_reason(sky.as_ref(), e.target_alt_deg).as_str(),
            o(e.ecc_peers_median),
            o(e.smear),
            o(e.smear_peers_median),
            o(e.major_peers_median),
            o(e.smear_excess),
        ));
    }
    print!("{s}");
    eprintln!("judged {} frames in {} nights: {count:?}", rows.len(), order.len());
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
    let mut table = table_header(runs.is_some());
    for line in text.lines().filter(|l| !l.trim().is_empty()) {
        let (label, path) = line.split_once('\t').unwrap_or((line, line));
        let run = match measure_file(label, path, &config, max_stars, cfa_only, runs)? {
            Measured::Run(r) => r,
            Measured::Left => continue,
            Measured::Skipped => {
                skipped += 1;
                continue;
            }
        };
        let file = out.join(dump_file_name(&config, label, run.plane));
        std::fs::write(&file, run.dump.as_bytes()).with_context(|| file.display().to_string())?;
        table.push_str(&run.row);
        table.push('\n');
        let pm = &run.pm;
        eprintln!(
            "ok\t{label}\t{}\tvoters {}\tvisited {}\twhole {}\tfwhm_px {}",
            pm.seeds,
            pm.frame.voters,
            pm.visited,
            pm.whole,
            pm.frame.fwhm_px.map_or("NaN".to_string(), |f| format!("{f:.5}"))
        );
        written += 1;
    }
    if let Some(f) = figures {
        std::fs::write(&f, table).with_context(|| f.display().to_string())?;
    }
    eprintln!("written {written}, skipped {skipped}");
    Ok(())
}
