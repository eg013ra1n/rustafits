//! The detector's seed lists as files: one `seed_x<TAB>seed_y` table per mono frame, in the detection list's order
//! (flux rank, brightest first), at the precision the lab's per-star dumps use (two decimals). The port's identity
//! proof reads them against the pinned probe's dumps (`port/tools/cmp_port.py`, plan one-yardstick Tasks 2-4).
//!
//!     cargo run -p rustafits --example seed_dump --release -- LIST OUTDIR
//!
//! `LIST`: one frame per line, `label<TAB>path` or a bare path (the label is then the path). A float file is a
//! calibrated light (an XISF float is divided back by 65535), an integer mono file a raw frame in its ADU; a Bayer
//! mosaic or a colour file is skipped with a line on stderr. `OUTDIR/<safe label>.tsv`, the label with every
//! character that is not a letter, a digit, `-` or `_` replaced by `_`.
//!
//! The measurement is `measure_plane` as a mono plane is measured everywhere: a plane stated White, the matched filter
//! at 6 sigma, every seed kept, and `Mode::Brightest { k: 1 }` so the fit stays out of the way of the list.

use std::io::Write as _;
use std::path::{Path, PathBuf};

use anyhow::{bail, Context, Result};
use astroimage::star_measure::raw::{read_raw_frame, RawPlanes};
use astroimage::star_measure::{
    measure_plane, Domain, MeasureOptions, Mode, PixelNoise, SeedSpec, DEFAULT_THRESHOLD,
};
use astroimage::{BayerPattern, ImageConverter, PixelData};

/// A mono frame's pixels and domain, read as the lab's probe reads it (`--egain-cal 1`).
fn read_mono(path: &Path) -> Result<(Vec<f32>, usize, usize, Domain)> {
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
                bail!("a Bayer mosaic");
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
            Ok((v, w, h, Domain::Calibrated { gain_e_per_unit }))
        }
        PixelData::Uint16(_) => {
            let f = read_raw_frame(path)?;
            match f.planes {
                RawPlanes::Mono(v) => Ok((v, w, h, f.domain)),
                RawPlanes::Cfa { .. } => bail!("a Bayer mosaic"),
                RawPlanes::Rgb(_) => bail!("a debayered file"),
            }
        }
    }
}

fn main() -> Result<()> {
    let mut args = std::env::args().skip(1);
    let (Some(list), Some(out)) = (args.next(), args.next()) else {
        bail!("usage: seed_dump LIST OUTDIR");
    };
    let out = PathBuf::from(out);
    std::fs::create_dir_all(&out).with_context(|| out.display().to_string())?;
    let text = std::fs::read_to_string(&list).with_context(|| list.clone())?;
    let (mut written, mut skipped) = (0usize, 0usize);
    for line in text.lines().filter(|l| !l.trim().is_empty()) {
        let (label, path) = line.split_once('\t').unwrap_or((line, line));
        let (plane, w, h, domain) = match read_mono(Path::new(path)) {
            Ok(r) => r,
            Err(e) => {
                eprintln!("skip\t{label}\t{e:#}");
                skipped += 1;
                continue;
            }
        };
        let opts = MeasureOptions {
            domain,
            max_stars: 1_000_000,
            seeds: SeedSpec::MatchedFilter {
                threshold: DEFAULT_THRESHOLD,
            },
            mode: Mode::Brightest { k: 1 },
            pixel_noise: PixelNoise::White,
            ..Default::default()
        };
        let m = measure_plane(&plane, w, h, &opts, None);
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
        let mut s = String::from("seed_x\tseed_y\n");
        for d in &m.detected {
            s.push_str(&format!("{:.2}\t{:.2}\n", d.x, d.y));
        }
        let file = out.join(format!("{safe}.tsv"));
        std::fs::File::create(&file)
            .and_then(|mut f| f.write_all(s.as_bytes()))
            .with_context(|| file.display().to_string())?;
        eprintln!("ok\t{label}\t{}", m.detected.len());
        written += 1;
    }
    eprintln!("written {written}, skipped {skipped}");
    Ok(())
}
