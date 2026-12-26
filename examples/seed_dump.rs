//! The stars the detector found, as a table per frame: `seed_x<TAB>seed_y<TAB>extended`, brightest first, in native
//! pixels with two decimals. `extended` is 1 for an extended object, else 0. For comparing two versions of the detector.
//!
//!     cargo run --example seed_dump --release -- LIST OUTDIR [--cfa-only]
//!
//! `LIST` is a text file with one frame per line: `label<TAB>path`, or a path alone, which is then also the label. A colour
//! file is skipped with a line on stderr. A frame's table is `OUTDIR/<label>.tsv`; every character of the label that is not
//! a letter, a digit, `-` or `_` becomes `_`. `--cfa-only` writes the Bayer frames only.
//!
//! The star limit is 0, so nothing is fitted: the table is the detector's list alone.

use std::io::Write as _;
use std::path::{Path, PathBuf};

use anyhow::{bail, Context, Result};
use astroimage::star_measure::green::measure_green_sites;
use astroimage::star_measure::raw::{read_measurement_frame, RawPlanes};
use astroimage::star_measure::{measure_plane, Domain, MeasureOptions, PixelNoise};
use astroimage::BayerPattern;

/// A frame's pixels and domain, read as a host measures a file (`read_measurement_frame`: an integer file is raw ADU, a
/// float file is calibrated).
enum Frame {
    Mono(Vec<f32>),
    Cfa(Vec<f32>, BayerPattern),
}

fn read_frame(path: &Path) -> Result<(Frame, usize, usize, Domain)> {
    let f = read_measurement_frame(path)?;
    match f.planes {
        RawPlanes::Mono(v) => Ok((Frame::Mono(v), f.w, f.h, f.domain)),
        RawPlanes::Cfa { mosaic, pattern } => Ok((Frame::Cfa(mosaic, pattern), f.w, f.h, f.domain)),
        RawPlanes::Rgb(_) => bail!("a debayered file"),
    }
}

fn to_rows(pm: &astroimage::star_measure::PlaneMeasurement) -> Vec<(f64, f64, bool)> {
    pm.stars
        .iter()
        .enumerate()
        .map(|(i, s)| (s.seed.x, s.seed.y, pm.seed_extended.get(i).copied().unwrap_or(false)))
        .collect()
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
        let opts = MeasureOptions { domain, pixel_noise: PixelNoise::White, ..MeasureOptions::with_limit(0) };
        // (x, y, extended) per seed
        let seeds: Vec<(f64, f64, bool)> = match &frame {
            Frame::Mono(plane) => to_rows(&measure_plane(plane, w, h, &opts, None)),
            Frame::Cfa(mosaic, pattern) => to_rows(&measure_green_sites(mosaic, w, h, *pattern, &opts, None)),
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
