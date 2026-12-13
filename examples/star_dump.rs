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
//! (Task 7s; `3` decimals and `none` for an absent figure, as the probe prints them), the table `cmp_port.py --cols` reads
//! against the reference's.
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
            if meta.bayer_pattern != BayerPattern::None {
                let f = read_raw_frame(path)?;
                return match f.planes {
                    RawPlanes::Cfa { mosaic, pattern } => Ok((Frame::Cfa(mosaic, pattern), w, h, f.domain)),
                    _ => bail!("a Bayer float file read as a plane"),
                };
            }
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
            Ok((Frame::Mono(v), w, h, Domain::Calibrated { gain_e_per_unit }))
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
    let mut table = String::from("config\tlabel\tplane\toy_beta\toy_ecc\toy_shape_n\toy_shape_cov\n");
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
        table.push_str(&format!(
            "{config}\t{label}\t{plane}\t{}\t{}\t{}\t{}\n",
            three(pm.frame.beta),
            three(pm.frame.eccentricity),
            pm.frame.shape_n,
            pm.frame.shape_cov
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
