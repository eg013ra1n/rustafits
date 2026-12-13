//! The one path's per-star dump: one table per mono or Bayer frame, one row per seed of the detection list in the list's
//! order (flux rank, brightest first), in the format, precision and row order of the pinned probe's `--dump-stars`
//! files with `--dump-exact` (`oy_probe-3aaab3a`; `port/seed-dump-format-3aaab3a.txt`). The port's identity proof reads
//! them against the probe's (`port/tools/cmp_port.py --contract`, plan one-yardstick Task 7a, ruling 7a-IDENTITY).
//!
//!     cargo run -p rustafits --example star_dump --release -- LIST OUTDIR --max-stars N [--config NAME] [--cfa-only] [--figures FILE]
//!
//! `LIST`: one frame per line, `label<TAB>path` or a bare path (the label is then the path); a float file is a
//! calibrated light (an XISF float is divided back by 65535), an integer file a raw frame in its ADU; a colour file is
//! skipped with a line on stderr. `--max-stars N` is required (no default): the host's star limit, counted in voters.
//! `OUTDIR/<config>__<safe label>__<plane>.tsv`, `config` defaulting to `cli`, the label with every character that is
//! not a letter, a digit, `-` or `_` replaced by `_`, the plane `mono` or `cfa-green`.
//!
//! `theta` is the angle as the solver left it (`SeedOutcome::theta_solved`, not folded), as the probe writes it. The extra
//! last column `block` is the port's BLOCK flag (the probe has no such bit; the contract compares it with the
//! reference's visited-at-weight-1 rows).
//!
//! `--figures FILE` also writes the frame table, one row per frame in the probe's summary TSV's key columns
//! (`config label plane`, the label as the list gives it) and the shape figures `oy_beta oy_ecc oy_shape_n oy_shape_cov`
//! (Task 7s; `3` decimals and `none` for an absent figure, as the probe prints them), the voter figures `oy_hfr oy_snr
//! oy_snr_weight oy_psf_signal`, the verdict signals `v1_chi v1_chi_n v1_top_axis v1_top_n v1_ext_seeds v1_ext_share` and the
//! header's time and site `v1_dateobs v1_exptime v1_lat v1_lon v1_elev` (Task 7v; the probe's `{:e}` spelling, `none` for an
//! absent value), the table `cmp_port.py --cols` reads against the reference's.
//!
//! Columns the port does not compute (the shape figure's `sig_cov`) are not written. The `flags` column
//! carries the probe's bits for what the port knows: 1 saturated start window, 16 voter, 512 Gaussian limit; the probe's
//! diagnostic bits (grown, β fixed, the two sky tests, the Gaussian-limit refusals) are not reproduced, and neither
//! is the probe's `s_half` / `half` on a refused row's later windows (they are not part of the contract).

use std::io::Write as _;
use std::path::{Path, PathBuf};

use anyhow::{bail, Context, Result};
use astroimage::star_measure::green::measure_green_sites;
use astroimage::star_measure::raw::{read_raw_frame, RawPlanes};
use astroimage::star_measure::{measure_plane, Domain, MeasureOptions, PixelNoise, PlaneMeasurement};
use astroimage::{BayerPattern, ImageConverter, PixelData};

/// A frame's pixels and domain, read as the lab's probe reads it (`--egain-cal 1`).
enum Frame {
    Mono(Vec<f32>),
    Cfa(Vec<f32>, BayerPattern),
}

fn read_frame(path: &Path) -> Result<(Frame, usize, usize, Domain)> {
    let (meta, pixels) =
        ImageConverter::read_raw(path).map_err(|e| anyhow::anyhow!("{}: {e:#}", path.display()))?;
    let (w, h) = (meta.width, meta.height);
    let xisf = path
        .extension()
        .and_then(|e| e.to_str())
        .is_some_and(|e| e.eq_ignore_ascii_case("xisf"));
    if meta.channels != 1 {
        bail!("{} channels", meta.channels);
    }
    match pixels {
        PixelData::Float32(v) => {
            let v: Vec<f32> = if xisf {
                v.iter().map(|x| x / 65535.0).collect()
            } else {
                v
            };
            // a calibrated [0, 1] file's EGAIN (e- per ADU of the 16-bit camera) in the data's units
            let gain_e_per_unit = astroimage::header::read_header_key_map(path)
                .ok()
                .and_then(|m| m.number("EGAIN"))
                .filter(|g| g.is_finite() && *g > 0.0)
                .map(|g| g * 65535.0);
            // a Bayer float file is a calibrated mosaic in the same domain, as the probe reads it
            if meta.bayer_pattern != BayerPattern::None {
                Ok((Frame::Cfa(v, meta.bayer_pattern), w, h, Domain::Calibrated { gain_e_per_unit }))
            } else {
                Ok((Frame::Mono(v), w, h, Domain::Calibrated { gain_e_per_unit }))
            }
        }
        PixelData::Uint16(_) => {
            let f = read_raw_frame(path)?;
            match f.planes {
                RawPlanes::Mono(v) => Ok((Frame::Mono(v), w, h, f.domain)),
                RawPlanes::Cfa { mosaic, pattern } => Ok((Frame::Cfa(mosaic, pattern), w, h, f.domain)),
                RawPlanes::Rgb(_) => bail!("a debayered file"),
            }
        }
    }
}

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
        "x\ty\tseed_x\tseed_y\tfwhm_maj\tfwhm_min\ttheta\tbeta\tamp\tbg\tsnr\ts_half\thalf\tn_pix\tn_clipped\titers\tchi2\tflags\treason\tfeff\tchi2n\tdchi\tpre_snr\tweight\tcand\tfmaj_x\tfmin_x\tbeta_x\tfeff_x\tblock\n",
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
        let weight = if q.visited { f.weight } else { 0.0 };
        s.push_str(&format!(
            "{:.3}\t{:.3}\t{:.2}\t{:.2}\t{:.4}\t{:.4}\t{:.4}\t{:.3}\t{:.5e}\t{:.5e}\t{:.2}\t{:.3}\t{}\t{}\t{}\t{}\t{:.3}\t{}\t{}\t{:.4}\t{:.3}\t{:.3}\t{:.3}\t{:.4}\t{}\t{:e}\t{:e}\t{:e}\t{:e}\t{}\n",
            f.x, f.y, q.seed.x, q.seed.y, f.fwhm_x, f.fwhm_y, q.theta_solved, f.beta, f.amplitude, f.background, f.snr,
            q.s_half, q.half, q.n_pix, q.n_clipped, q.lm_iters, q.chi2, flags, reason_name(q.reason), feff,
            q.chi2_pearson, q.dchi2, pre, weight, u8::from(q.visited), f.fwhm_x, f.fwhm_y, f.beta, feff, u8::from(f.flags.block())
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
/// seconds with one sign.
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

fn main() -> Result<()> {
    let mut args = std::env::args().skip(1);
    let (Some(list), Some(out)) = (args.next(), args.next()) else {
        bail!("usage: star_dump LIST OUTDIR --max-stars N [--config NAME] [--cfa-only] [--figures FILE]");
    };
    let (mut max_stars, mut config, mut cfa_only, mut figures) = (None, "cli".to_string(), false, None::<PathBuf>);
    while let Some(a) = args.next() {
        match a.as_str() {
            "--max-stars" => {
                let v = args.next().context("--max-stars needs a number")?;
                max_stars = Some(v.parse::<usize>().with_context(|| format!("--max-stars {v}"))?);
            }
            "--config" => config = args.next().context("--config needs a name")?,
            "--cfa-only" => cfa_only = true,
            "--figures" => figures = Some(PathBuf::from(args.next().context("--figures needs a file")?)),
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
    let mut table = String::from(
        "config\tlabel\tplane\toy_beta\toy_ecc\toy_shape_n\toy_shape_cov\toy_hfr\toy_snr\toy_snr_weight\toy_psf_signal\tv1_chi\tv1_chi_n\tv1_top_axis\tv1_top_n\tv1_ext_seeds\tv1_ext_share\tv1_dateobs\tv1_exptime\tv1_lat\tv1_lon\tv1_elev\n",
    );
    let full = |v: Option<f64>| v.map_or("none".to_string(), |x| format!("{x:e}"));
    let three = |v: Option<f64>| v.map_or("none".to_string(), |x| format!("{x:.3}"));
    for line in text.lines().filter(|l| !l.trim().is_empty()) {
        let (label, path) = line.split_once('\t').unwrap_or((line, line));
        let (frame, w, h, domain) = match read_frame(Path::new(path)) {
            Ok(r) => r,
            Err(e) => {
                eprintln!("skip\t{label}\t{e:#}");
                skipped += 1;
                continue;
            }
        };
        if cfa_only && matches!(frame, Frame::Mono(_)) {
            continue;
        }
        let opts = MeasureOptions { domain, pixel_noise: PixelNoise::White, ..MeasureOptions::with_limit(max_stars) };
        let (pm, plane) = match &frame {
            Frame::Mono(p) => (measure_plane(p, w, h, &opts, None), "mono"),
            Frame::Cfa(m, pattern) => (measure_green_sites(m, w, h, *pattern, &opts, None), "cfa-green"),
        };
        let safe: String = label
            .chars()
            .map(|c| if c.is_ascii_alphanumeric() || c == '-' || c == '_' { c } else { '_' })
            .collect();
        let file = out.join(format!("{config}__{safe}__{plane}.tsv"));
        std::fs::File::create(&file)
            .and_then(|mut f| f.write_all(dump(&pm).as_bytes()))
            .with_context(|| file.display().to_string())?;
        let facts = Facts::read(Path::new(path));
        let fr = &pm.frame;
        table.push_str(&format!(
            "{config}\t{label}\t{plane}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:e}\t{}\t{}\t{}\t{}\t{}\n",
            three(fr.beta),
            three(fr.eccentricity),
            fr.shape_n,
            fr.shape_cov,
            full(fr.hfr_median),
            full(fr.snr_median),
            full(fr.snr_weight),
            full(fr.psf_signal),
            full(fr.chi),
            fr.chi_n,
            full(fr.top_axis),
            fr.top_n,
            fr.extended_seeds,
            fr.extended_share,
            facts.dateobs.as_deref().unwrap_or("none"),
            full(facts.exptime),
            full(facts.lat),
            full(facts.lon),
            full(facts.elev),
        ));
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
