//! The detector's seed lists as files: one `seed_x<TAB>seed_y<TAB>extended` table per mono or Bayer frame, in the
//! detection list's order (flux rank, brightest first), at the precision the lab's per-star dumps use (two decimals);
//! `extended` is the detection report's knot flag of the seed, 1 or 0. The port's identity proof reads them against the
//! pinned probe's dumps (`port/tools/cmp_port.py` for the positions, plan one-yardstick Tasks 2-4; the flag by its
//! count: per frame, the number of extended seeds against the probe's `v1_ext_seeds`, Task 4; the dump's `flags & 4` is
//! `F_BETA_HI`, not this flag).
//!
//!     cargo run -p rustafits --example seed_dump --release -- LIST OUTDIR [--cfa-only]
//!
//! `LIST`: one frame per line, `label<TAB>path` or a bare path (the label is then the path). A float file is a
//! calibrated light (an XISF float is divided back by 65535), an integer file a raw frame in its ADU; a colour file is
//! skipped with a line on stderr. `OUTDIR/<safe label>.tsv`, the label with every character that is not a letter, a
//! digit, `-` or `_` replaced by `_`. `--cfa-only` writes the Bayer frames and skips the mono ones.
//!
//! A mono frame is measured by `measure_plane_released` as a mono plane is measured everywhere: a plane stated White, the matched
//! filter at 6 sigma, every seed kept, and `Mode::Brightest { k: 1 }` so the fit stays out of the way of the list. A
//! Bayer mosaic goes through `measure_green_released` with the same options and the seeds are read from its per-seed
//! diagnostics (the native seeds handed to the fit, in the list's order).

use std::io::Write as _;
use std::path::{Path, PathBuf};

use anyhow::{bail, Context, Result};
use astroimage::star_measure::green::measure_green_released;
use astroimage::star_measure::raw::{read_raw_frame, RawPlanes};
use astroimage::star_measure::{
    measure_plane_released, Domain, ReleasedOptions, Mode, PixelNoise, SeedSpec, DEFAULT_THRESHOLD,
};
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

fn main() -> Result<()> {
    let mut args = std::env::args().skip(1);
    let (Some(list), Some(out)) = (args.next(), args.next()) else {
        bail!("usage: seed_dump LIST OUTDIR [--cfa-only]");
    };
    let cfa_only = args.next().as_deref() == Some("--cfa-only");
    let out = PathBuf::from(out);
    std::fs::create_dir_all(&out).with_context(|| out.display().to_string())?;
    let text = std::fs::read_to_string(&list).with_context(|| list.clone())?;
    let (mut written, mut skipped) = (0usize, 0usize);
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
        let opts = ReleasedOptions {
            domain,
            max_stars: 1_000_000,
            seeds: SeedSpec::MatchedFilter {
                threshold: DEFAULT_THRESHOLD,
            },
            mode: Mode::Brightest { k: 1 },
            pixel_noise: PixelNoise::White,
            diagnostics: matches!(frame, Frame::Cfa(..)),
            ..Default::default()
        };
        // (x, y, extended) per seed; an empty flag list is all false
        let seeds: Vec<(f64, f64, bool)> = match &frame {
            Frame::Mono(plane) => {
                let pm = measure_plane_released(plane, w, h, &opts, None);
                pm.detected
                    .iter()
                    .enumerate()
                    .map(|(i, d)| (d.x, d.y, pm.seed_extended.get(i).copied().unwrap_or(false)))
                    .collect()
            }
            Frame::Cfa(mosaic, pattern) => {
                let pm = measure_green_released(mosaic, w, h, *pattern, &opts, None);
                pm.diagnostics
                    .iter()
                    .enumerate()
                    .map(|(i, d)| (d.x, d.y, pm.seed_extended.get(i).copied().unwrap_or(false)))
                    .collect()
            }
        };
        let safe: String = label
            .chars()
            .map(|c| {
                if c.is_ascii_alphanumeric() || c == '-' || c == '_' {
                    c
                } else {
                    '_'
                }
            })
            .collect();
        let mut s = String::from("seed_x\tseed_y\textended\n");
        for (x, y, e) in &seeds {
            s.push_str(&format!("{x:.2}\t{y:.2}\t{}\n", u8::from(*e)));
        }
        let file = out.join(format!("{safe}.tsv"));
        std::fs::File::create(&file)
            .and_then(|mut f| f.write_all(s.as_bytes()))
            .with_context(|| file.display().to_string())?;
        eprintln!("ok\t{label}\t{}", seeds.len());
        written += 1;
    }
    eprintln!("written {written}, skipped {skipped}");
    Ok(())
}
