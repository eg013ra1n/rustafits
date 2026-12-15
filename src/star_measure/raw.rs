//! Raw frame input for the one star path (Plan C, Task C2).
//!
//! Reads a FITS / XISF file through `ImageConverter::read_raw` and states what the pixels ARE: the
//! planes as `f32` in the file's own ADU, and the [`super::Domain::RawAdu`] the module's saturation test and
//! SNR shot term read (`clip`, `full_scale`, `gain_e_per_adu`). Rulings PC-2 / PC-3 (amended by R-PC-1).
//!
//! BITPIX 16 / BZERO 0 (R-PC-1): the rule lives in the rustafits 1.6 reader. More than 1 % negative samples means an
//! offset-written unsigned file and the reader returns `stored + 32768`; otherwise negatives clamp to 0. This module
//! only picks the full scale of the plane it is handed.
//!
//! **In rustafits** (port plan phase 4, `docs/superpowers/plans/2026-11-04-star-measure-port-phase-4.md`): copied from
//! Athenaeum's `analysis/input.rs` at e6344ddd. The header facts are read by the catalog's reader, as `header` ports
//! it (R-P4-C1 read them from a copy of the Analysis rules at e6344ddd; since starloom phase 2, P2-R1 / P2-R23, a FITS
//! value through `FitsHeader` on the key as written, an XISF value through the catalog's key map);
//! `ImageConverter::read_header` only says which format the file is. The Bayer offsets are not
//! folded here: both rustafits readers fold `XBAYROFF` / `YBAYROFF` into the pattern they report. The rulings the docs
//! cite (`PC-…`, `R-PC-…`) are Athenaeum's.

use std::path::Path;

use anyhow::{bail, Context, Result};

use crate::header::{fits_header, read_header_key_map};
use crate::star_measure::Domain;
use crate::{BayerPattern, FileFormat, ImageConverter, PixelData};

/// ADU scale of a unit-range float file and of the XISF reader's float contract.
const UNIT_SCALE: f32 = 65535.0;

/// The pixel planes of a raw frame, in the file's ADU, in FILE row order: `flip_vertical` is NOT applied. The reader
/// never adjusts `bayer_pattern` for ROWORDER or a flip, so a CFA `pattern` addresses the file's row order, with the
/// file's XBAYROFF / YBAYROFF folded in (R-PC-4): both rustafits readers fold them. A consumer that flips an
/// even-height mosaic must swap the pattern itself (RGGB becomes GBRG).
#[derive(Debug, Clone)]
pub enum RawPlanes {
    Mono(Vec<f32>),
    /// A Bayer mosaic on the native grid.
    Cfa {
        mosaic: Vec<f32>,
        pattern: BayerPattern,
    },
    /// A debayered file, planar R, G, B.
    Rgb([Vec<f32>; 3]),
}

/// One raw frame: planes, size, the domain they are in, and the file's channel count.
#[derive(Debug, Clone)]
pub struct RawFrame {
    pub planes: RawPlanes,
    pub w: usize,
    pub h: usize,
    pub domain: Domain,
    /// The file is bottom-up (no `ROWORDER = TOP-DOWN`); the planes are still in file row order.
    pub flip_vertical: bool,
    pub channels: usize,
}

impl RawFrame {
    /// A debayered file is measured on its G plane alone: free R and B (about two thirds of the frame's memory) once the
    /// read is done. A no-op for mono and mosaic frames; the measurement never reads the emptied planes.
    pub fn drop_unmeasured_planes(&mut self) {
        if let RawPlanes::Rgb(planes) = &mut self.planes {
            planes[0] = Vec::new();
            planes[2] = Vec::new();
        }
    }
}

/// The header facts the domain needs.
#[derive(Debug, Default)]
struct HeaderFacts {
    bitpix: Option<i32>,
    bzero: f64,
    bscale: f64,
    datamax: Option<f64>,
    egain: Option<f64>,
}

/// The header facts of `path`, each read by the catalog's reader (`header`, R-P4-C1 and starloom phase 2, P2-R1): a
/// FITS file reads `BITPIX` / `BZERO` / `BSCALE` / `DATAMAX` / `EGAIN` through `FitsHeader::get_i32` / `get_f64` on
/// the key as written, the first card of a keyword winning (as the old rules did, and as Athenaeum's stacker reads
/// `EGAIN`); an XISF file reads `DATAMAX` / `EGAIN` only (its `BITPIX` / `BZERO` / `BSCALE` keywords, which some
/// writers copy from a FITS layout, say nothing about the XISF samples), through the catalog's key map: the last
/// `<FITSKeyword>` of a name wins, its value verbatim, read by the catalog's number rule. A gzipped, tile-compressed
/// or extension-HDU FITS image reads the header of the image the pixel reader decodes.
///
/// An XISF header that cannot be read for its keywords (no `<?xml` or no `</xisf>`) has no `DATAMAX` and no `EGAIN`,
/// with a warning naming the file: the measurement goes ahead.
fn header_facts(path: &Path, xisf: bool) -> Result<HeaderFacts> {
    if xisf {
        let map = match read_header_key_map(path) {
            Ok(map) => Some(map),
            Err(e) => {
                tracing::warn!(
                    path = %path.display(),
                    error = %format!("{e:#}"),
                    "XISF header keywords unreadable; no DATAMAX and no EGAIN"
                );
                None
            }
        };
        Ok(HeaderFacts {
            bitpix: None,
            bzero: 0.0,
            bscale: 1.0,
            datamax: map.as_ref().and_then(|m| m.number("DATAMAX")),
            egain: map.as_ref().and_then(|m| m.number("EGAIN")),
        })
    } else {
        let h = fits_header(path).with_context(|| format!("header: {}", path.display()))?;
        Ok(HeaderFacts {
            bitpix: h.get_i32("BITPIX"),
            bzero: h.get_f64("BZERO").unwrap_or(0.0),
            bscale: h.get_f64("BSCALE").unwrap_or(1.0),
            datamax: h.get_f64("DATAMAX"),
            egain: h.get_f64("EGAIN"),
        })
    }
}

/// Read `path` as a raw frame (PC-2, PC-3 as amended by R-PC-1).
pub fn read_raw_frame(path: &Path) -> Result<RawFrame> {
    read_inner(path).map_err(|e| {
        tracing::error!(path = %path.display(), error = %format!("{e:#}"), "raw frame read failed");
        e
    })
}

fn read_inner(path: &Path) -> Result<RawFrame> {
    let header = ImageConverter::read_header(path)
        .map_err(|e| anyhow::anyhow!("{}: {e:#}", path.display()))?;
    let xisf = header.format == FileFormat::Xisf;
    let facts = header_facts(path, xisf)?;
    let (meta, pixels) = read_measurement_pixels(path, xisf)?;
    raw_frame_from(path, xisf, header.sample_type, &facts, meta, pixels)
}

/// The pixels of `path` as a measurement reads them. An XISF integer sample is in the file's own ADU, as a FITS integer
/// sample is, so that the header's `EGAIN` and `DATAMAX` and the pixels share a unit (`UInt8` is not x 257 and `UInt32` is
/// not >> 16, as the display reader brings them); the display reader itself is not touched.
fn read_measurement_pixels(path: &Path, xisf: bool) -> Result<(crate::ImageMetadata, PixelData)> {
    if xisf {
        crate::formats::xisf::read_xisf_file_adu(path)
            .map_err(|e| anyhow::anyhow!("{}: {e:#}", path.display()))
    } else {
        ImageConverter::read_raw(path).map_err(|e| anyhow::anyhow!("{}: {e:#}", path.display()))
    }
}

/// The raw frame of pixels already read from `path` ([`read_inner`]'s second half). `sample_type` is the header's
/// (`u8`, `u16`, `u32`, `f32`, `f64`): an XISF file arrives as float whatever it holds.
fn raw_frame_from(
    path: &Path,
    xisf: bool,
    sample_type: &str,
    facts: &HeaderFacts,
    meta: crate::ImageMetadata,
    pixels: PixelData,
) -> Result<RawFrame> {
    let (w, h, channels) = (meta.width, meta.height, meta.channels);
    let n = w * h * channels;

    // (samples, full scale, whether the plane was scaled by 65535 from a unit range)
    let (mut samples, full_scale, scaled): (Vec<f32>, f64, bool) = match pixels {
        PixelData::Uint16(v) => {
            if v.len() != n {
                bail!(
                    "{}: {} samples for a {w}x{h}x{channels} image",
                    path.display(),
                    v.len()
                );
            }
            match (facts.bitpix, facts.bzero == 0.0 && facts.bscale == 1.0) {
                (Some(16), true) => {
                    let (s, full) = read_bitpix16_bzero0(path, &v);
                    (s, full, false)
                }
                // The reader scales 8-bit samples by 256 into the u16 plane: undo it, the plane is in file ADU (R-PC-2).
                (Some(8), _) => (
                    v.iter().map(|&x| f32::from(x) / 256.0).collect(),
                    255.0,
                    false,
                ),
                // BITPIX 16 with BSCALE != 1 or BZERO not in {0, 32768} arrives clamped to [0, 65535] by the reader:
                // negatives are lost and the 1 % rule cannot run.
                _ => (v.iter().map(|&x| f32::from(x)).collect(), 65535.0, false),
            }
        }
        PixelData::Float32(mut v) => {
            if v.len() != n {
                bail!(
                    "{}: {} samples for a {w}x{h}x{channels} image",
                    path.display(),
                    v.len()
                );
            }
            let max = v
                .iter()
                .copied()
                .filter(|x| x.is_finite())
                .fold(f32::NEG_INFINITY, f32::max);
            if xisf && sample_type == "u8" {
                // An XISF integer sample is in the file's ADU ([`read_measurement_pixels`]): UInt8 is a 255 full scale,
                // as a BITPIX 8 FITS file is, and DATAMAX is in the same unit.
                (v, 255.0, false)
            } else if xisf && sample_type == "u32" {
                // UInt32 takes the integer-FITS rule wider than 16 bits (BITPIX 32): the file's values, 65535 or the
                // finite maximum when that is larger.
                (v, finite_max_full_scale(path, max), false)
            } else if xisf {
                // The reader's contract: a Float32 XISF (and UInt16, as is) is already x65535.
                (v, finite_max_full_scale(path, max), true)
            } else if facts.bitpix == Some(32) {
                // Integer FITS wider than 16 bits takes the float rule without the unit range (R-PC-2).
                (v, finite_max_full_scale(path, max), false)
            } else if max <= 1.0 {
                for x in v.iter_mut() {
                    *x *= UNIT_SCALE;
                }
                (v, 65535.0, true)
            } else {
                (v, finite_max_full_scale(path, max), false)
            }
        }
    };

    // DATAMAX is in the unit of the file: x65535 only when the plane was scaled from a unit range and DATAMAX is one.
    let factor = match facts.datamax {
        Some(d) if scaled && d > 0.0 && d <= 1.0 => f64::from(UNIT_SCALE),
        _ => 1.0,
    };
    let clip = match facts.datamax {
        Some(d) if d.is_finite() && d > 0.0 => (d * factor).min(full_scale),
        _ => full_scale,
    };
    let gain_e_per_adu = facts.egain.filter(|g| g.is_finite() && *g > 0.0);
    let domain = Domain::RawAdu {
        clip,
        full_scale,
        gain_e_per_adu,
    };

    let planes = match channels {
        1 => match meta.bayer_pattern {
            BayerPattern::None => RawPlanes::Mono(std::mem::take(&mut samples)),
            pattern => RawPlanes::Cfa {
                mosaic: std::mem::take(&mut samples),
                pattern,
            },
        },
        3 => {
            let plane = w * h;
            let b = samples.split_off(2 * plane);
            let g = samples.split_off(plane);
            RawPlanes::Rgb([samples, g, b])
        }
        c => bail!("{}: {c} channels, expected 1 or 3", path.display()),
    };
    Ok(RawFrame {
        planes,
        w,
        h,
        domain,
        flip_vertical: meta.flip_vertical,
        channels,
    })
}

/// Read `path` as a light frame and state its [`Domain`]: the one place a file's domain is decided for a measurement
/// (controller rulings 2026-12-13, task 7y, refined by DOMAIN RULING r2 in task 7c).
///
/// The rule is the file's SAMPLE FORMAT, read from its header before any conversion (`ImageHeader::sample_type`):
///
/// - **An integer format is [`Domain::RawAdu`]**: FITS `BITPIX` 8, 16 and 32, XISF `UInt8`, `UInt16` and `UInt32`. The
///   planes, the clip, the full scale and the header's `EGAIN` (e- per ADU, as the file says it) are
///   [`read_raw_frame`]'s. The XISF reader returns every format as float in the 16-bit ADU range, so the XISF integer
///   formats are told apart by the header, not by the pixels.
/// - **A float format is [`Domain::Calibrated`]**: FITS `BITPIX` -32 and -64, XISF `Float32` and `Float64`. An XISF
///   float is divided back by 65535 into the unit range. The stated gain is the header's `EGAIN` in the data's units:
///   e- per ADU of the 16-bit camera times 65535 e- per unit, `None` when the header has none or it is not a positive
///   number.
///
/// This departs from the lab probe (`oy_probe-3aaab3a`), which decided by its pixel reader's output kind and so read
/// BITPIX 32 and every XISF as `Calibrated`: an integer-sample file is the camera's own counts, and the sky ratio on
/// them counts the bias pedestal as signal (a N.I.N.A. `UInt16` raw light came out at 2.1 e-/ADU instead of about 0.25).
///
/// A file of three planes (an RGB master, an externally debayered file) takes the same rule by its sample format and
/// comes back as [`RawPlanes::Rgb`]; whatever measures it measures the G plane (spec 4.7). Any other channel count is an
/// error, as is a Bayer pattern on a debayered file; a Bayer mosaic of either kind comes back as [`RawPlanes::Cfa`].
///
/// A host that calibrated the plane itself (a stack's calibrated light) states `Calibrated` with its own gain and does
/// not call this; a host that did not calibrate it calls this, whatever the file's name.
///
/// # Errors
/// The file cannot be read or decoded, or it has other than one or three channels.
pub fn read_measurement_frame(path: &Path) -> Result<RawFrame> {
    read_measurement_inner(path).map_err(|e| {
        tracing::error!(path = %path.display(), error = %format!("{e:#}"), "measurement frame read failed");
        e
    })
}

fn read_measurement_inner(path: &Path) -> Result<RawFrame> {
    let header = ImageConverter::read_header(path)
        .map_err(|e| anyhow::anyhow!("{}: {e:#}", path.display()))?;
    let xisf = header.format == FileFormat::Xisf;
    let (meta, pixels) = read_measurement_pixels(path, xisf)?;
    let (w, h) = (meta.width, meta.height);
    if meta.channels != 1 && meta.channels != 3 {
        bail!("{}: {} channels, expected 1 or 3", path.display(), meta.channels);
    }
    match pixels {
        PixelData::Float32(v) if matches!(header.sample_type, "f32" | "f64") => {
            if v.len() != w * h * meta.channels {
                bail!(
                    "{}: {} samples for a {w}x{h}x{} image",
                    path.display(),
                    v.len(),
                    meta.channels
                );
            }
            // an XISF float arrives in the u16-like ADU range: back to the unit range the calibrated domain states
            let v: Vec<f32> = if xisf { v.iter().map(|x| x / UNIT_SCALE).collect() } else { v };
            let gain_e_per_unit = read_header_key_map(path)
                .map_err(|e| {
                    tracing::warn!(
                        path = %path.display(),
                        error = %format!("{e:#}"),
                        "calibrated frame header keywords unreadable; no stated gain"
                    );
                })
                .ok()
                .and_then(|m| m.number("EGAIN"))
                .filter(|g| g.is_finite() && *g > 0.0)
                .map(|g| g * f64::from(UNIT_SCALE));
            let planes = if meta.channels == 3 {
                // a debayered file: planar R, G, B, measured on G (spec 4.7)
                let mut v = v;
                let b = v.split_off(2 * w * h);
                let g = v.split_off(w * h);
                RawPlanes::Rgb([v, g, b])
            } else {
                match meta.bayer_pattern {
                    BayerPattern::None => RawPlanes::Mono(v),
                    pattern => RawPlanes::Cfa { mosaic: v, pattern },
                }
            };
            Ok(RawFrame {
                planes,
                w,
                h,
                domain: Domain::Calibrated { gain_e_per_unit },
                flip_vertical: meta.flip_vertical,
                channels: meta.channels,
            })
        }
        pixels => {
            let facts = header_facts(path, xisf)?;
            raw_frame_from(path, xisf, header.sample_type, &facts, meta, pixels)
        }
    }
}

/// Full scale of a float-valued plane: 65535 when its finite maximum fits, else that maximum with one `warn!`.
fn finite_max_full_scale(path: &Path, max: f32) -> f64 {
    if f64::from(max) > 65535.0 {
        tracing::warn!(path = %path.display(), finite_max = f64::from(max), "float file above 65535 ADU, full scale follows its maximum");
        f64::from(max)
    } else {
        65535.0
    }
}

/// BITPIX 16 / BZERO 0: the rustafits 1.6 reader already applied the R-PC-1 rule (offset or clamp). Full scale is
/// 65535 when the plane's maximum exceeds 32767, else 32767.
fn read_bitpix16_bzero0(path: &Path, plane: &[u16]) -> (Vec<f32>, f64) {
    let max = plane.iter().copied().max().unwrap_or(0);
    let full = if max > 32767 { 65535.0 } else { 32767.0 };
    if max > 32767 {
        // Only the 32768 offset can produce a value above 32767 from a BZERO 0 file (R-PC-1a).
        tracing::warn!(path = %path.display(), plane_max = max, "BITPIX 16 / BZERO 0 file read with the 32768 offset");
    } else {
        tracing::debug!(path = %path.display(), plane_max = max, full_scale = full, "BITPIX 16 / BZERO 0 full scale chosen");
    }
    (plane.iter().map(|&x| f32::from(x)).collect(), full)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::{Arc, Mutex};
    use tracing_subscriber::layer::SubscriberExt;

    /// Run `f`, returning its result and every WARN event as its `name=value` fields.
    fn warn_log<T>(f: impl FnOnce() -> T) -> (T, Vec<Vec<(String, String)>>) {
        struct Fields(Vec<(String, String)>);
        impl tracing::field::Visit for Fields {
            fn record_debug(&mut self, field: &tracing::field::Field, value: &dyn std::fmt::Debug) {
                self.0
                    .push((field.name().to_string(), format!("{value:?}")));
            }
        }
        struct Count(Arc<Mutex<Vec<Vec<(String, String)>>>>);
        impl<S: tracing::Subscriber> tracing_subscriber::Layer<S> for Count {
            fn on_event(
                &self,
                e: &tracing::Event<'_>,
                _: tracing_subscriber::layer::Context<'_, S>,
            ) {
                if *e.metadata().level() == tracing::Level::WARN {
                    let mut v = Fields(Vec::new());
                    e.record(&mut v);
                    self.0.lock().unwrap().push(v.0);
                }
            }
        }
        let n = Arc::new(Mutex::new(Vec::new()));
        let sub = tracing_subscriber::registry().with(Count(n.clone()));
        let out = tracing::subscriber::with_default(sub, || {
            tracing::callsite::rebuild_interest_cache();
            f()
        });
        let log = n.lock().unwrap().clone();
        (out, log)
    }

    fn warns<T>(f: impl FnOnce() -> T) -> (T, usize) {
        let (out, log) = warn_log(f);
        (out, log.len())
    }

    fn card(key: &str, val: &str) -> String {
        format!("{key:<8}= {val:>20}")
            .chars()
            .chain(std::iter::repeat(' '))
            .take(80)
            .collect()
    }

    /// A minimal FITS file: `dims` are NAXIS1.., `extra` are (keyword, value text) cards, `data` big-endian bytes.
    fn write_fits(path: &Path, bitpix: i32, dims: &[usize], extra: &[(&str, String)], data: &[u8]) {
        let mut cards = vec![
            format!("{:<80}", format!("SIMPLE  = {:>20}", "T")),
            card("BITPIX", &bitpix.to_string()),
            card("NAXIS", &dims.len().to_string()),
        ];
        for (i, d) in dims.iter().enumerate() {
            cards.push(card(&format!("NAXIS{}", i + 1), &d.to_string()));
        }
        for (k, v) in extra {
            cards.push(card(k, v));
        }
        cards.push(format!("{:<80}", "END"));
        let mut bytes: Vec<u8> = cards.concat().into_bytes();
        bytes.resize(bytes.len().div_ceil(2880) * 2880, b' ');
        bytes.extend_from_slice(data);
        bytes.resize(bytes.len().div_ceil(2880) * 2880, 0);
        std::fs::write(path, bytes).unwrap();
    }

    fn be16(v: &[i16]) -> Vec<u8> {
        v.iter().flat_map(|x| x.to_be_bytes()).collect()
    }
    fn bef32(v: &[f32]) -> Vec<u8> {
        v.iter().flat_map(|x| x.to_be_bytes()).collect()
    }
    fn mono(f: &RawFrame) -> &[f32] {
        match &f.planes {
            RawPlanes::Mono(v) => v,
            other => panic!("expected Mono, got {other:?}"),
        }
    }
    fn raw(f: &RawFrame) -> (f64, f64, Option<f64>) {
        match f.domain {
            Domain::RawAdu {
                clip,
                full_scale,
                gain_e_per_adu,
            } => (clip, full_scale, gain_e_per_adu),
            d => panic!("expected RawAdu, got {d:?}"),
        }
    }

    #[test]
    fn bitpix16_bzero0_reads_signed() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("a.fits");
        let mut v = vec![100i16; 1000];
        for x in v.iter_mut().take(5) {
            *x = -5;
        }
        write_fits(&p, 16, &[40, 25], &[], &be16(&v));
        let f = read_raw_frame(&p).unwrap();
        // The 1.6 reader clamps the few negatives to 0.
        assert_eq!(mono(&f)[0], 0.0);
        assert_eq!(mono(&f)[10], 100.0);
        let (clip, full, gain) = raw(&f);
        assert_eq!((clip, full, gain), (32767.0, 32767.0, None));
    }

    #[test]
    fn bitpix16_bzero32768_reads_unsigned() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("a.fits");
        let stored = (40000i32 - 32768) as i16;
        write_fits(
            &p,
            16,
            &[2, 2],
            &[("BZERO", "32768".into())],
            &be16(&[stored; 4]),
        );
        let f = read_raw_frame(&p).unwrap();
        assert!(mono(&f).iter().all(|&x| x == 40000.0));
        assert_eq!(raw(&f).1, 65535.0);
    }

    #[test]
    fn bitpix16_bzero0_holding_offset_data_reads_with_the_32768_offset() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("a.fits");
        write_fits(&p, 16, &[3, 1], &[], &be16(&[-30000, 0, 32767]));
        let (f, log) = warn_log(|| read_raw_frame(&p).unwrap());
        assert_eq!(mono(&f), &[2768.0, 32768.0, 65535.0]);
        assert_eq!(raw(&f).1, 65535.0);
        assert_eq!(log.len(), 1, "one warn per offset-read file: {log:?}");
        assert!(
            log[0].iter().any(|(k, v)| k == "path" && v.contains("a.fits")),
            "the warn names the path: {:?}",
            log[0]
        );
        assert!(log[0].iter().any(|(k, v)| k == "plane_max" && v == "65535"));
    }

    #[test]
    fn a_unit_float_fits_is_scaled_to_adu() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("a.fits");
        write_fits(
            &p,
            -32,
            &[2, 2],
            &[("DATAMAX", "0.5".into())],
            &bef32(&[0.0, 0.2, 0.5, 0.8]),
        );
        let f = read_raw_frame(&p).unwrap();
        assert_eq!(mono(&f)[3], 0.8f32 * 65535.0);
        let (clip, full, _) = raw(&f);
        assert_eq!(full, 65535.0);
        assert_eq!(clip, 0.5 * 65535.0);
    }

    #[test]
    fn an_adu_float_fits_keeps_its_values() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("a.fits");
        write_fits(&p, -32, &[2, 2], &[], &bef32(&[0.0, 10.0, 500.0, 42000.0]));
        let (f, n) = warns(|| read_raw_frame(&p).unwrap());
        assert_eq!((mono(&f)[3], raw(&f).1, n), (42000.0, 65535.0, 0));
        write_fits(&p, -32, &[2, 2], &[], &bef32(&[0.0, 10.0, 500.0, 70000.0]));
        let (f, n) = warns(|| read_raw_frame(&p).unwrap());
        assert_eq!((mono(&f)[3], raw(&f).1, n), (70000.0, 70000.0, 1));
    }

    #[test]
    fn datamax_sets_clip_and_egain_sets_gain() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("a.fits");
        let v = be16(&[10, 20, 30, 40]);
        write_fits(
            &p,
            16,
            &[2, 2],
            &[
                ("BZERO", "32768".into()),
                ("DATAMAX", "60000".into()),
                ("EGAIN", "0.8".into()),
            ],
            &v,
        );
        let (clip, full, gain) = raw(&read_raw_frame(&p).unwrap());
        assert_eq!((clip, full, gain), (60000.0, 65535.0, Some(0.8)));
        // A DATAMAX above full scale is capped at it.
        write_fits(&p, 16, &[2, 2], &[("DATAMAX", "60000".into())], &v);
        let (clip, full, _) = raw(&read_raw_frame(&p).unwrap());
        assert_eq!((clip, full), (32767.0, 32767.0));
        write_fits(&p, 16, &[2, 2], &[], &v);
        let (clip, full, gain) = raw(&read_raw_frame(&p).unwrap());
        assert_eq!((clip, full, gain), (32767.0, 32767.0, None));
    }

    #[test]
    fn an_8bit_fits_reads_in_its_own_adu() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("a.fits");
        write_fits(
            &p,
            8,
            &[2, 2],
            &[("DATAMAX", "250".into())],
            &[0, 10, 200, 255],
        );
        let f = read_raw_frame(&p).unwrap();
        assert_eq!(mono(&f), &[0.0, 10.0, 200.0, 255.0]);
        let (clip, full, _) = raw(&f);
        assert_eq!((clip, full), (250.0, 255.0));
    }

    #[test]
    fn bitpix32_holding_16bit_data_takes_full_scale_65535() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("a.fits");
        let be32 = |v: &[i32]| -> Vec<u8> { v.iter().flat_map(|x| x.to_be_bytes()).collect() };
        write_fits(&p, 32, &[2, 2], &[], &be32(&[-100, 1000, 30000, 64535]));
        let (f, n) = warns(|| read_raw_frame(&p).unwrap());
        assert_eq!(mono(&f), &[-100.0, 1000.0, 30000.0, 64535.0]);
        let (clip, full, _) = raw(&f);
        assert_eq!((clip, full, n), (65535.0, 65535.0, 0));
        write_fits(&p, 32, &[2, 2], &[], &be32(&[-100, 1000, 30000, 70000]));
        let (f, n) = warns(|| read_raw_frame(&p).unwrap());
        let (clip, full, _) = raw(&f);
        assert_eq!((clip, full, n), (70000.0, 70000.0, 1));
    }

    #[test]
    fn datamax_scales_only_a_unit_range_plane() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("a.fits");
        // An ADU-written float file with DATAMAX 65535 is not scaled again.
        write_fits(
            &p,
            -32,
            &[2, 2],
            &[("DATAMAX", "65535".into())],
            &bef32(&[0.0, 10.0, 500.0, 42000.0]),
        );
        let (clip, full, _) = raw(&read_raw_frame(&p).unwrap());
        assert_eq!((clip, full), (65535.0, 65535.0));
        // A unit-range plane with an ADU DATAMAX is capped at full scale.
        write_fits(
            &p,
            -32,
            &[2, 2],
            &[("DATAMAX", "65535".into())],
            &bef32(&[0.0, 0.2, 0.5, 0.8]),
        );
        let (clip, full, _) = raw(&read_raw_frame(&p).unwrap());
        assert_eq!((clip, full), (65535.0, 65535.0));
    }

    #[test]
    fn a_bayer_frame_reads_as_cfa_with_its_layout() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("a.fits");
        write_fits(
            &p,
            16,
            &[4, 2],
            &[("BAYERPAT", "'RGGB    '".into())],
            &be16(&[1, 2, 3, 4, 5, 6, 7, 8]),
        );
        let f = read_raw_frame(&p).unwrap();
        assert_eq!(f.channels, 1);
        assert!(f.flip_vertical, "no ROWORDER means bottom-up");
        match &f.planes {
            RawPlanes::Cfa { mosaic, pattern } => {
                assert_eq!(*pattern, BayerPattern::Rggb);
                assert_eq!(mosaic, &[1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0]);
            }
            other => panic!("expected Cfa, got {other:?}"),
        }
    }

    #[test]
    fn a_fits_mosaic_with_an_odd_xbayroff_reads_folded() {
        use BayerPattern::Grbg;
        // From a file: RGGB shifted one column puts green at (0, 0), so the folded pattern's green mask (x + y even)
        // picks the true green sites, which the unfolded RGGB mask (x + y odd) would miss.
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("a.fits");
        write_fits(
            &p,
            16,
            &[4, 2],
            &[("BAYERPAT", "'RGGB    '".into()), ("XBAYROFF", "1".into())],
            &be16(&[1, 2, 3, 4, 5, 6, 7, 8]),
        );
        match read_raw_frame(&p).unwrap().planes {
            RawPlanes::Cfa { pattern, .. } => {
                assert_eq!(pattern, Grbg);
                let m = crate::processing::cfa::green_mask(4, 2, pattern);
                assert_eq!(m, [true, false, true, false, false, true, false, true]);
            }
            other => panic!("expected Cfa, got {other:?}"),
        }
    }

    #[test]
    fn a_three_plane_frame_reads_as_rgb() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("a.fits");
        write_fits(&p, 16, &[2, 1, 3], &[], &be16(&[1, 2, 10, 20, 100, 200]));
        let f = read_raw_frame(&p).unwrap();
        assert_eq!((f.channels, f.w, f.h), (3, 2, 1));
        match &f.planes {
            RawPlanes::Rgb([r, g, b]) => {
                assert_eq!(
                    (r.as_slice(), g.as_slice(), b.as_slice()),
                    (&[1.0, 2.0][..], &[10.0, 20.0][..], &[100.0, 200.0][..])
                );
            }
            other => panic!("expected Rgb, got {other:?}"),
        }
    }

    /// A hand-written monolithic XISF (signature block, XML header, one attachment). `children` go inside `<Image>`
    /// (`<FITSKeyword>`s, a `<ColorFilterArray>`); `data` is the image's little-endian samples.
    fn write_xisf(path: &Path, geometry: &str, sample_format: &str, children: &str, data: &[u8]) {
        let size = data.len();
        let xml = |pos: usize| {
            format!(
                "<?xml version=\"1.0\" encoding=\"UTF-8\"?><xisf version=\"1.0\">\
<Image geometry=\"{geometry}\" sampleFormat=\"{sample_format}\" colorSpace=\"Gray\" byteOrder=\"little\" location=\"attachment:{pos:08}:{size}\">{children}</Image></xisf>"
            )
        };
        let len = xml(0).len();
        let mut bytes = b"XISF0100".to_vec();
        bytes.extend_from_slice(&(len as u32).to_le_bytes());
        bytes.extend_from_slice(&[0u8; 4]);
        bytes.extend_from_slice(xml(16 + len).as_bytes());
        bytes.extend_from_slice(data);
        std::fs::write(path, bytes).unwrap();
    }

    fn le16(v: &[u16]) -> Vec<u8> {
        v.iter().flat_map(|x| x.to_le_bytes()).collect()
    }
    fn lef32(v: &[f32]) -> Vec<u8> {
        v.iter().flat_map(|x| x.to_le_bytes()).collect()
    }
    fn keyword(name: &str, value: &str) -> String {
        format!(r#"<FITSKeyword name="{name}" value="{value}" comment=""/>"#)
    }

    /// The XISF reader folds `XBAYROFF` / `YBAYROFF` into the pattern (port plan 4.1) and `read_raw_frame` passes the
    /// pattern through: no fold, or a second one, reads another pattern than the one asserted here.
    #[test]
    fn an_xisf_mosaic_reads_its_bayer_offsets_folded_once() {
        use BayerPattern::{Bggr, Gbrg, Grbg, Rggb};
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("a.xisf");
        let samples = [1u16, 2, 3, 4, 5, 6, 7, 8];
        let pat = keyword("BAYERPAT", "'RGGB'");
        // The pattern from the `<ColorFilterArray>` element and the offsets from the keywords, no `BAYERPAT`: the fold
        // is unconditional (P4-8, R-PC-4's rule: the offsets shift whatever pattern the file states).
        let cfa = r#"<ColorFilterArray pattern="RGGB" width="2" height="2"/>"#.to_string();
        let cases = [
            ("BAYERPAT, no offset", pat.clone(), Rggb),
            ("BAYERPAT, XBAYROFF 1", format!("{pat}{}", keyword("XBAYROFF", "1")), Grbg),
            ("BAYERPAT, YBAYROFF 1", format!("{pat}{}", keyword("YBAYROFF", "1")), Gbrg),
            (
                "BAYERPAT, XBAYROFF 1 and YBAYROFF 1",
                format!("{pat}{}{}", keyword("XBAYROFF", "1"), keyword("YBAYROFF", "1")),
                Bggr,
            ),
            (
                "ColorFilterArray only, XBAYROFF 1",
                format!("{cfa}{}", keyword("XBAYROFF", "1")),
                Grbg,
            ),
        ];
        for (label, children, expected) in cases {
            write_xisf(&p, "4:2:1", "UInt16", &children, &le16(&samples));
            match read_raw_frame(&p).unwrap().planes {
                RawPlanes::Cfa { mosaic, pattern } => {
                    assert_eq!(pattern, expected, "{label}");
                    assert_eq!(
                        mosaic,
                        samples.iter().map(|&x| f32::from(x)).collect::<Vec<_>>(),
                        "{label}"
                    );
                }
                other => panic!("{label}: expected Cfa, got {other:?}"),
            }
        }
    }

    #[test]
    fn xisf_planes_read_at_full_scale_65535() {
        let dir = tempfile::tempdir().unwrap();
        // UInt16 attachment.
        let pu = dir.path().join("u.xisf");
        write_xisf(&pu, "2:2:1", "UInt16", "", &le16(&[0, 1000, 40000, 65535]));
        let f = read_raw_frame(&pu).unwrap();
        assert_eq!(mono(&f), &[0.0, 1000.0, 40000.0, 65535.0]);
        assert_eq!(raw(&f), (65535.0, 65535.0, None));
        // Float32: unit samples, x65535 by the reader's contract.
        let pf = dir.path().join("f.xisf");
        let children = format!("{}{}", keyword("EGAIN", "1.5"), keyword("DATAMAX", "0.9"));
        write_xisf(&pf, "2:2:1", "Float32", &children, &lef32(&[0.0, 0.25, 0.5, 1.0]));
        let f = read_raw_frame(&pf).unwrap();
        assert_eq!(mono(&f)[3], 65535.0);
        let (clip, full, gain) = raw(&f);
        assert_eq!((full, gain), (65535.0, Some(1.5)));
        assert!((clip - 0.9 * 65535.0).abs() < 1e-6);
    }

    /// An XISF's `BITPIX` / `BZERO` / `BSCALE` keywords (the corpus' `Light_Pane` files carry a FITS layout) say
    /// nothing about its samples: the file reads exactly like the one without them.
    ///
    /// What this pins, and what it cannot: the XISF reader returns Float32 samples only, and `read_inner` tests `xisf`
    /// before it looks at `bitpix`, so a regression in the XISF arm of `header_facts` alone (reading `BITPIX` 16 /
    /// `BZERO` 32768 there) would not change this file's result. The test pins that the whole read ignores the layout
    /// keywords; the arm itself is pinned by reading, not by this test.
    #[test]
    fn an_xisfs_fits_layout_keywords_are_ignored() {
        let dir = tempfile::tempdir().unwrap();
        let layout = format!(
            "{}{}{}",
            keyword("BITPIX", "16"),
            keyword("BZERO", "32768"),
            keyword("BSCALE", "1")
        );
        let plain = dir.path().join("plain.xisf");
        let with = dir.path().join("with.xisf");
        let floats = lef32(&[0.0, 0.25, 0.5, 1.0]);
        let gain = format!("{}{}", keyword("EGAIN", "1.5"), keyword("DATAMAX", "0.9"));
        write_xisf(&plain, "2:2:1", "Float32", &gain, &floats);
        write_xisf(&with, "2:2:1", "Float32", &format!("{gain}{layout}"), &floats);
        let (a, b) = (read_raw_frame(&plain).unwrap(), read_raw_frame(&with).unwrap());
        assert_eq!(mono(&a), mono(&b));
        assert_eq!(raw(&a), raw(&b));
        assert_eq!(raw(&b).1, 65535.0);
    }

    /// A FITS file with `cards` (80-column card images, as written) after `NAXIS2`: a 16-bit 2x2 image. For cards
    /// whose shape `write_fits`' `KEY = value` layout cannot express.
    fn write_fits_cards(path: &Path, cards: &[String]) {
        let mut all = vec![
            format!("{:<80}", format!("SIMPLE  = {:>20}", "T")),
            card("BITPIX", "16"),
            card("NAXIS", "2"),
            card("NAXIS1", "2"),
            card("NAXIS2", "2"),
        ];
        all.extend(cards.iter().map(|c| format!("{c:<80}")));
        all.push(format!("{:<80}", "END"));
        let mut bytes: Vec<u8> = all.concat().into_bytes();
        bytes.resize(bytes.len().div_ceil(2880) * 2880, b' ');
        bytes.extend_from_slice(&be16(&[10, 20, 30, 40]));
        bytes.resize(bytes.len().div_ceil(2880) * 2880, 0);
        std::fs::write(path, bytes).unwrap();
    }

    /// R-P4-C1: the FITS facts are read by Athenaeum's `FitsHeader`, not by the card parser behind
    /// `ImageHeader::get`. Each case is a card shape the two read differently; the result is Athenaeum's (the
    /// commented one is what `ImageHeader::get` + a number parse would give).
    #[test]
    fn fits_facts_read_as_athenaeum_reads_them_on_unusual_cards() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("a.fits");
        let facts = |cards: &[&str]| {
            write_fits_cards(&p, &cards.iter().map(|c| c.to_string()).collect::<Vec<_>>());
            raw(&read_raw_frame(&p).unwrap())
        };
        // (clip, full scale, gain). No gain, no DATAMAX: the plain 16-bit domain.
        assert_eq!(facts(&[]), (32767.0, 32767.0, None));
        // No `= ` in columns 9-10: the card is skipped (gain 1.5, clip 30000).
        assert_eq!(facts(&["EGAIN    1.5"]).2, None);
        assert_eq!(facts(&["DATAMAX   30000"]).0, 32767.0);
        // A value-less card before the real one is skipped (no gain).
        assert_eq!(facts(&["EGAIN", "EGAIN   = 1.5"]).2, Some(1.5));
        // HIERARCH cards are read under their long key (no gain).
        assert_eq!(facts(&["HIERARCH EGAIN = 1.5"]).2, Some(1.5));
        assert_eq!(facts(&["HIERARCH DATAMAX = 30000"]).0, 30000.0);
        // Blanks in front of the key are trimmed (no gain).
        assert_eq!(facts(&[" EGAIN  = 1.5"]).2, Some(1.5));
        // A string ending in `&` continues; the marker is dropped (no gain), and CONTINUE cards join on (gain 1.).
        assert_eq!(facts(&["EGAIN   = '1.5&'"]).2, Some(1.5));
        assert_eq!(facts(&["EGAIN   = '1.&'", "CONTINUE  '5'"]).2, Some(1.5));
        // The first card of a keyword wins.
        assert_eq!(facts(&["EGAIN   = 1.5", "EGAIN   = 2.5"]).2, Some(1.5));
        // The key is the one written: a lower-case HIERARCH card is no `EGAIN`, and it does not hide a later plain card.
        assert_eq!(facts(&["HIERARCH egain = 1.5"]).2, None);
        assert_eq!(facts(&["HIERARCH egain = 3.0", "EGAIN   = 1.5"]).2, Some(1.5));
        assert_eq!(facts(&["HIERARCH datamax = 30000"]).0, 32767.0);
    }

    /// An XISF header that cannot be read for its keywords (no `<?xml` declaration here) has no `DATAMAX` and no
    /// `EGAIN`: the measurement goes ahead on the full scale, as before the header module.
    #[test]
    fn an_xisf_header_without_the_xml_declaration_reads_no_facts() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("a.xisf");
        let children = format!("{}{}", keyword("DATAMAX", "0.9"), keyword("EGAIN", "1.5"));
        write_xisf(&p, "2:2:1", "Float32", &children, &lef32(&[0.0, 0.25, 0.5, 1.0]));
        let (clip, _, gain) = raw(&read_raw_frame(&p).unwrap());
        assert!((clip - 0.9 * 65535.0).abs() < 1e-6 && gain == Some(1.5), "the header as written reads");
        let decl = br#"<?xml version="1.0" encoding="UTF-8"?>"#;
        let mut bytes = std::fs::read(&p).unwrap();
        let at = bytes.windows(decl.len()).position(|w| w == decl).unwrap();
        bytes[at..at + decl.len()].fill(b' ');
        std::fs::write(&p, bytes).unwrap();
        let (clip, _, gain) = raw(&read_raw_frame(&p).unwrap());
        assert_eq!((clip, gain), (65535.0, None), "no declaration: no DATAMAX, no EGAIN");
    }

    /// The XISF facts are read by the catalog's key map (`header`): the last `<FITSKeyword>` of a name wins, its value
    /// verbatim, read by the catalog's number rule; not by `ImageHeader::get`. Each case is a `<FITSKeyword>` /
    /// element shape the two read differently; the result is the catalog's. Two cases read otherwise before starloom
    /// phase 2 (P2-R23): a value with a ` / ` comment after it was cut to its number, and is now no number (pinned
    /// inputs rx-03, rx-04, rx-11).
    #[test]
    fn xisf_facts_read_as_athenaeum_reads_them_on_unusual_values() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("a.xisf");
        let floats = lef32(&[0.0, 0.25, 0.5, 1.0]);
        let gain = |children: String| {
            write_xisf(&p, "2:2:1", "Float32", &children, &floats);
            raw(&read_raw_frame(&p).unwrap()).2
        };
        let clip = |children: String| {
            write_xisf(&p, "2:2:1", "Float32", &children, &floats);
            raw(&read_raw_frame(&p).unwrap()).0
        };
        // An empty value is skipped and a later keyword of the name wins (no gain).
        assert_eq!(gain(format!("{}{}", keyword("EGAIN", ""), keyword("EGAIN", "1.5"))), Some(1.5));
        assert_eq!(gain(format!("{}{}", keyword("EGAIN", "''"), keyword("EGAIN", "1.5"))), Some(1.5));
        // The value is the raw attribute: a comment after the number makes it no number (was Some(1.5) twice: rx-03,
        // rx-04).
        assert_eq!(gain(keyword("EGAIN", "1.5 / e-/ADU")), None);
        assert_eq!(gain(keyword("EGAIN", "'1.5' / e-/ADU")), None);
        // An unclosed quote drops the line (gain 1.5).
        assert_eq!(gain(keyword("EGAIN", "'1.5")), None);
        // The name is trimmed and upper-cased; a character reference stays text (gain 1.5).
        assert_eq!(gain(keyword(" egain", "1.5")), Some(1.5));
        assert_eq!(gain(keyword("EGAIN", "1&#46;5")), None);
        // A `<Property>` is not a keyword (gain 1.5), and neither is a start / end pair (gain 1.5).
        assert_eq!(gain(r#"<Property id="EGAIN" type="Float32" value="1.5"/>"#.to_string()), None);
        assert_eq!(gain(r#"<FITSKeyword name="EGAIN" value="1.5"></FITSKeyword>"#.to_string()), None);
        // DATAMAX goes the same way (the clip is 0.9 x 65535 when read, else the full scale).
        let read_clip = 0.9 * 65535.0;
        assert!((clip(format!("{}{}", keyword("DATAMAX", ""), keyword("DATAMAX", "0.9"))) - read_clip).abs() < 1e-6);
        // A comment after the number: no number, the full scale (was the 0.9 clip: rx-11).
        assert_eq!(clip(keyword("DATAMAX", "0.9 / saturation")), 65535.0);
        assert_eq!(clip(keyword("DATAMAX", "'0.9")), 65535.0);
    }

    /// Through `read_raw_frame`: the reader's fold reads the offsets by the catalog's rule (the reader's own test
    /// lists more shapes).
    #[test]
    fn an_xisf_mosaic_reads_unusual_offset_values_as_athenaeum_reads_them() {
        use BayerPattern::{Grbg, Rggb};
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("a.xisf");
        let pat = keyword("BAYERPAT", "'RGGB'");
        let cases = [
            ("empty, then 1", format!("{}{}", keyword("XBAYROFF", ""), keyword("XBAYROFF", "1")), Grbg),
            // No number (was Grbg: the old rule cut the value at " / "; pinned input rm-02).
            ("1 / off", keyword("XBAYROFF", "1 / off"), Rggb),
            ("unclosed quote", keyword("XBAYROFF", "'1"), Rggb),
        ];
        for (label, offsets, expected) in cases {
            write_xisf(&p, "4:2:1", "UInt16", &format!("{pat}{offsets}"), &le16(&[1, 2, 3, 4, 5, 6, 7, 8]));
            match read_raw_frame(&p).unwrap().planes {
                RawPlanes::Cfa { pattern, .. } => assert_eq!(pattern, expected, "{label}"),
                other => panic!("{label}: expected Cfa, got {other:?}"),
            }
        }
    }

    /// `DATAMAX` and `EGAIN` are read by the catalog's rules (`header`, starloom phase 2): in a FITS file the first
    /// card of a keyword wins and a quoted number is unquoted; in an XISF file the last `<FITSKeyword>` of a name wins
    /// and its value is read verbatim (the outer quotes of the attribute are the element's).
    #[test]
    fn star_measure_reads_datamax_and_egain_by_the_catalog_rules() {
        let dir = tempfile::tempdir().unwrap();
        let fits = dir.path().join("a.fits");
        write_fits_cards(
            &fits,
            &["DATAMAX = '30000'", "EGAIN   = 1.5", "EGAIN   = 2.5", "DATAMAX = 40000"].map(String::from),
        );
        assert_eq!(raw(&read_raw_frame(&fits).unwrap()).0, 30000.0, "FITS: the first DATAMAX card, unquoted");
        assert_eq!(raw(&read_raw_frame(&fits).unwrap()).2, Some(1.5), "FITS: the first EGAIN card wins");

        let xisf = dir.path().join("a.xisf");
        let children = format!(
            "{}{}{}{}",
            keyword("DATAMAX", "'0.5'"),
            keyword("EGAIN", "1.5"),
            keyword("EGAIN", "2.5"),
            keyword("DATAMAX", "'0.9'"),
        );
        write_xisf(&xisf, "2:2:1", "Float32", &children, &lef32(&[0.0, 0.25, 0.5, 1.0]));
        let (clip, _, gain) = raw(&read_raw_frame(&xisf).unwrap());
        assert!((clip - 0.9 * 65535.0).abs() < 1e-6, "XISF: the last DATAMAX element wins, got {clip}");
        assert_eq!(gain, Some(2.5), "XISF: the last EGAIN element wins");
    }

    /// A gzipped or tile-compressed frame reads as its plain form does: the header facts come from the image's own
    /// header, not from the gzip bytes or the empty primary in front of the compressed image.
    #[test]
    fn gzipped_and_tile_compressed_fits_read_as_the_plain_file() {
        use std::io::Write;
        let dir = tempfile::tempdir().unwrap();
        let stored: Vec<i16> = (0..64).map(|i| (i * 900 - 20000) as i16).collect();
        let extra = [
            ("BZERO", "32768".to_string()),
            ("DATAMAX", "60000".to_string()),
            ("EGAIN", "0.8".to_string()),
        ];
        let plain = dir.path().join("a.fits");
        write_fits(&plain, 16, &[8, 8], &extra, &be16(&stored));

        let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
        gz.write_all(&std::fs::read(&plain).unwrap()).unwrap();
        let gz_path = dir.path().join("a.fits.gz");
        std::fs::write(&gz_path, gz.finish().unwrap()).unwrap();

        let mut fz = format!(
            "{}{}{}{}{:<80}",
            format_args!("{:<80}", format!("SIMPLE  = {:>20}", "T")),
            card("BITPIX", "8"),
            card("NAXIS", "0"),
            card("EXTEND", "T"),
            "END"
        )
        .into_bytes();
        fz.resize(2880, b' ');
        let cards: Vec<_> = extra
            .iter()
            .map(|(k, v)| {
                fitsio_pure::header::parse_card(card(k, v).as_bytes().try_into().unwrap()).unwrap()
            })
            .collect();
        let tile = fitsio_pure::compress::TileCompression::rice();
        fz.extend(
            fitsio_pure::compress::compress_image_hdu(&[8, 8], &stored, &tile, &cards).unwrap(),
        );
        let fz_path = dir.path().join("a.fz");
        std::fs::write(&fz_path, fz).unwrap();

        let want = read_raw_frame(&plain).unwrap();
        assert_eq!(
            raw(&want),
            (60000.0, 65535.0, Some(0.8)),
            "the premise: the plain file's facts"
        );
        for p in [gz_path, fz_path] {
            let got = read_raw_frame(&p).unwrap_or_else(|e| panic!("{}: {e:#}", p.display()));
            assert_eq!(mono(&got), mono(&want), "{}", p.display());
            assert_eq!(raw(&got), raw(&want), "{}", p.display());
            assert_eq!(
                (got.w, got.h, got.flip_vertical),
                (want.w, want.h, want.flip_vertical),
                "{}",
                p.display()
            );
        }
    }

    /// The domain `read_measurement_frame` states, as `(is_raw, gain)`: `RawAdu`'s `gain_e_per_adu` or `Calibrated`'s
    /// `gain_e_per_unit`.
    fn domain_of(f: &RawFrame) -> (bool, Option<f64>) {
        match f.domain {
            Domain::RawAdu { gain_e_per_adu, .. } => (true, gain_e_per_adu),
            Domain::Calibrated { gain_e_per_unit } => (false, gain_e_per_unit),
        }
    }

    fn be32(v: &[i32]) -> Vec<u8> {
        v.iter().flat_map(|x| x.to_be_bytes()).collect()
    }
    fn bef64(v: &[f64]) -> Vec<u8> {
        v.iter().flat_map(|x| x.to_be_bytes()).collect()
    }
    fn le32(v: &[u32]) -> Vec<u8> {
        v.iter().flat_map(|x| x.to_le_bytes()).collect()
    }
    fn lef64(v: &[f64]) -> Vec<u8> {
        v.iter().flat_map(|x| x.to_le_bytes()).collect()
    }

    /// A FITS file of every sample type the reader knows, with `EGAIN` 0.8 (when `egain` is set): its measurement frame.
    fn fits_frame(bitpix: i32, data: &[u8], egain: Option<&str>) -> RawFrame {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("a.fits");
        let extra: Vec<(&str, String)> = egain.map(|g| ("EGAIN", g.to_string())).into_iter().collect();
        write_fits(&p, bitpix, &[2, 2], &extra, data);
        read_measurement_frame(&p).unwrap()
    }

    /// The rule on a FITS file, the integer half: BITPIX 8 and 16 are a raw frame in their ADU with the header's gain as it
    /// is; the file's own full scale and clip are `read_raw_frame`'s.
    #[test]
    fn the_domain_of_an_8_or_16_bit_fits_is_raw_adu() {
        let f16 = fits_frame(16, &be16(&[10, 20, 30, 40]), Some("0.8"));
        assert_eq!(domain_of(&f16), (true, Some(0.8)));
        assert_eq!(mono(&f16), &[10.0, 20.0, 30.0, 40.0], "the file's ADU, not scaled");
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("a.fits");
        write_fits(&p, 16, &[2, 2], &[("EGAIN", "0.8".into())], &be16(&[10, 20, 30, 40]));
        let want = read_raw_frame(&p).unwrap();
        assert_eq!(f16.domain, want.domain, "the clip and the full scale are read_raw_frame's");
        assert_eq!((f16.flip_vertical, f16.channels), (want.flip_vertical, want.channels));
        // BITPIX 8: the reader puts it in the u16 plane x256, and the frame is back in its own ADU
        let f8 = fits_frame(8, &[10, 20, 30, 40], None);
        assert_eq!(domain_of(&f8), (true, None));
        assert_eq!(mono(&f8), &[10.0, 20.0, 30.0, 40.0]);
        assert_eq!(raw(&f8).1, 255.0);
    }

    /// The rule on a FITS file, the float half: BITPIX -32 and -64 are a calibrated frame in the values the file holds, with
    /// the header's gain in e- per unit (EGAIN x 65535).
    #[test]
    fn the_domain_of_a_float_fits_is_calibrated() {
        let want_gain = Some(0.8 * 65535.0);
        let f = fits_frame(-32, &bef32(&[0.0, 0.25, 0.5, 1.0]), Some("0.8"));
        assert_eq!(domain_of(&f), (false, want_gain));
        assert_eq!(mono(&f), &[0.0, 0.25, 0.5, 1.0], "a FITS float is not rescaled");
        let f = fits_frame(-64, &bef64(&[0.0, 0.25, 0.5, 1.0]), Some("0.8"));
        assert_eq!(domain_of(&f), (false, want_gain));
        assert_eq!(mono(&f), &[0.0, 0.25, 0.5, 1.0]);
        // read_raw_frame calls the same file a raw frame (the Analysis way): the two rules are not the same function
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("a.fits");
        write_fits(&p, -32, &[2, 2], &[("EGAIN", "0.8".into())], &bef32(&[0.0, 0.25, 0.5, 1.0]));
        assert!(matches!(read_raw_frame(&p).unwrap().domain, Domain::RawAdu { .. }));
    }

    /// The gain of the calibrated domain is the header's EGAIN in the data's units; one that is absent, zero, negative or
    /// no number states none (the frame's own estimate answers then).
    #[test]
    fn the_stated_gain_of_a_calibrated_frame_is_egain_in_the_data_units() {
        let data = bef32(&[0.1, 0.2, 0.3, 0.4]);
        assert_eq!(domain_of(&fits_frame(-32, &data, Some("1.5"))).1, Some(1.5 * 65535.0));
        for bad in [None, Some("0.0"), Some("-1.0"), Some("NaN")] {
            assert_eq!(domain_of(&fits_frame(-32, &data, bad)), (false, None), "{bad:?}");
        }
        // a raw frame's is the header's number as the file says it, in e- per ADU
        assert_eq!(domain_of(&fits_frame(16, &be16(&[1, 2, 3, 4]), Some("1.5"))), (true, Some(1.5)));
    }

    /// DOMAIN RULING r2 on a 32-bit integer FITS (changed from 7y, which pinned `Calibrated`): BITPIX 32 is an integer
    /// format, so a raw frame in the values the file holds, with the header's gain as it is (e- per ADU).
    #[test]
    fn the_domain_of_a_32_bit_integer_fits_is_raw_adu() {
        let f = fits_frame(32, &be32(&[0, 1, 2, 3]), Some("0.8"));
        assert_eq!(domain_of(&f), (true, Some(0.8)), "BITPIX 32 is an integer format: raw");
        assert_eq!(mono(&f), &[0.0, 1.0, 2.0, 3.0]);
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("a.fits");
        write_fits(&p, 32, &[2, 2], &[("EGAIN", "0.8".into())], &be32(&[0, 1, 2, 3]));
        assert_eq!(f.domain, read_raw_frame(&p).unwrap().domain, "the clip and the full scale are read_raw_frame's");
        let f = fits_frame(32, &be32(&[0, 1, 2, 3]), None);
        assert_eq!(domain_of(&f), (true, None));
    }

    /// The rule on an XISF file reads the header's sample format, since the reader returns every format as float: a float
    /// format is a calibrated frame back in the unit range (divided by 65535); an integer one is a raw frame in the
    /// file's own ADU (a measurement reads the values the file holds, as a FITS integer file does), with `EGAIN` as the
    /// file says it.
    #[test]
    fn an_xisf_is_decided_by_its_sample_format() {
        let dir = tempfile::tempdir().unwrap();
        let egain = keyword("EGAIN", "0.8");
        let cases: [(&str, Vec<u8>); 2] = [
            ("Float32", lef32(&[0.0, 0.25, 0.5, 1.0])),
            ("Float64", lef64(&[0.0, 0.25, 0.5, 1.0])),
        ];
        let integer: [(&str, Vec<u8>, [f32; 4]); 3] = [
            ("UInt8", vec![0, 10, 100, 255], [0.0, 10.0, 100.0, 255.0]),
            ("UInt16", le16(&[0, 1000, 40000, 65535]), [0.0, 1000.0, 40000.0, 65535.0]),
            ("UInt32", le32(&[0, 1000, 40000, 65535]), [0.0, 1000.0, 40000.0, 65535.0]),
        ];
        // DOMAIN RULING r2 (changed from 7y, which pinned these three `Calibrated`): the integer formats are raw, in the
        // file's ADU (task 7z: f025d37 pinned UInt8 as [0, 2570, 25700, 65535] and UInt32 as zeros, the display
        // reader's x 257 and >> 16, under a gain stated in the file's units)
        for (format, data, want) in integer {
            let p = dir.path().join(format!("{format}.xisf"));
            write_xisf(&p, "2:2:1", format, &egain, &data);
            let f = read_measurement_frame(&p).unwrap();
            assert_eq!(domain_of(&f), (true, Some(0.8)), "{format}");
            assert_eq!(mono(&f), &want[..], "{format}: the file's ADU, not rescaled");
            assert_eq!(f.domain, read_raw_frame(&p).unwrap().domain, "{format}");
            assert_eq!(mono(&read_raw_frame(&p).unwrap()), &want[..], "{format}: read_raw_frame reads the same values");
        }
        for (format, data) in cases {
            let p = dir.path().join(format!("{format}.xisf"));
            write_xisf(&p, "2:2:1", format, &egain, &data);
            let (_, pixels) = ImageConverter::read_raw(&p).unwrap();
            let PixelData::Float32(read) = pixels else { panic!("{format}: the XISF reader returns float") };
            let f = read_measurement_frame(&p).unwrap();
            assert_eq!(domain_of(&f), (false, Some(0.8 * 65535.0)), "{format}");
            let want: Vec<f32> = read.iter().map(|x| x / 65535.0).collect();
            assert_eq!(mono(&f), &want[..], "{format}");
        }
        // the same files without a stated gain: none
        let p = dir.path().join("none.xisf");
        write_xisf(&p, "2:2:1", "UInt16", "", &le16(&[1, 2, 3, 4]));
        assert_eq!(domain_of(&read_measurement_frame(&p).unwrap()), (true, None));
        write_xisf(&p, "2:2:1", "Float32", "", &lef32(&[0.1, 0.2, 0.3, 0.4]));
        assert_eq!(domain_of(&read_measurement_frame(&p).unwrap()), (false, None));
    }

    /// The header's `EGAIN` and `DATAMAX` are in the file's units, and so are the pixels of an integer XISF: UInt8 has a
    /// full scale of 255 (a `DATAMAX` of 255 clips at 255, not at the display reader's 65535), UInt32 reads its values
    /// (small ones are not zero, large ones are kept) with the integer-FITS full-scale rule, UInt16 as ever. The display
    /// reader still returns the x 257 and >> 16 ranges.
    #[test]
    fn an_integer_xisf_reads_in_file_adu_with_its_egain_and_datamax() {
        let dir = tempfile::tempdir().unwrap();
        let keys = |datamax: &str| format!("{}{}", keyword("EGAIN", "0.8"), keyword("DATAMAX", datamax));
        // UInt8: the file's values, a full scale of 255, the gain as the file says it, DATAMAX 255 = the full scale
        let p = dir.path().join("u8.xisf");
        write_xisf(&p, "2:2:1", "UInt8", &keys("255"), &[0, 10, 100, 255]);
        let f = read_measurement_frame(&p).unwrap();
        assert_eq!(mono(&f), &[0.0, 10.0, 100.0, 255.0]);
        assert_eq!(raw(&f), (255.0, 255.0, Some(0.8)));
        assert_eq!(raw(&read_raw_frame(&p).unwrap()), (255.0, 255.0, Some(0.8)));
        // a DATAMAX under the full scale is the clip
        write_xisf(&p, "2:2:1", "UInt8", &keys("200"), &[0, 10, 100, 255]);
        assert_eq!(raw(&read_measurement_frame(&p).unwrap()), (200.0, 255.0, Some(0.8)));
        // UInt16 as ever
        let p16 = dir.path().join("u16.xisf");
        write_xisf(&p16, "2:2:1", "UInt16", &keys("60000"), &le16(&[0, 1000, 40000, 65535]));
        assert_eq!(raw(&read_measurement_frame(&p16).unwrap()), (60000.0, 65535.0, Some(0.8)));
        // UInt32 with small values is not zero (>> 16 made it so), and DATAMAX is read in the file's units
        let p32 = dir.path().join("u32.xisf");
        write_xisf(&p32, "2:2:1", "UInt32", &keys("50000"), &le32(&[0, 1000, 40000, 65535]));
        let f = read_measurement_frame(&p32).unwrap();
        assert_eq!(mono(&f), &[0.0, 1000.0, 40000.0, 65535.0]);
        assert_eq!(raw(&f), (50000.0, 65535.0, Some(0.8)));
        // UInt32 values above 16 bits are kept, the full scale follows the maximum as an integer FITS file's does
        write_xisf(&p32, "2:2:1", "UInt32", &keys("4000000"), &le32(&[0, 70000, 1_000_000, 4_000_000]));
        let f = read_measurement_frame(&p32).unwrap();
        assert_eq!(mono(&f), &[0.0, 70000.0, 1_000_000.0, 4_000_000.0]);
        assert_eq!(raw(&f), (4_000_000.0, 4_000_000.0, Some(0.8)));
        // the display reader is not touched
        let (_, pixels) = ImageConverter::read_raw(&p).unwrap();
        let PixelData::Float32(display) = pixels else { panic!("the XISF reader returns float") };
        assert_eq!(display, vec![0.0, 2570.0, 25700.0, 65535.0]);
        write_xisf(&p32, "2:2:1", "UInt32", &keys("50000"), &le32(&[0, 1000, 70000, 4_294_967_295]));
        let (_, pixels) = ImageConverter::read_raw(&p32).unwrap();
        let PixelData::Float32(display) = pixels else { panic!("the XISF reader returns float") };
        assert_eq!(display, vec![0.0, 0.0, 1.0, 65535.0]);
    }

    /// A Bayer float file is a calibrated mosaic in the same domain; an integer one is a raw mosaic; the pattern rides along.
    #[test]
    fn a_bayer_file_keeps_its_domain_and_comes_back_as_a_mosaic() {
        let dir = tempfile::tempdir().unwrap();
        let bayer = [("BAYERPAT", "'RGGB    '".to_string())];
        let pf = dir.path().join("f.fits");
        write_fits(&pf, -32, &[4, 2], &bayer, &bef32(&[0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8]));
        let f = read_measurement_frame(&pf).unwrap();
        assert_eq!(domain_of(&f), (false, None));
        match &f.planes {
            RawPlanes::Cfa { mosaic, pattern } => {
                assert_eq!(*pattern, BayerPattern::Rggb);
                assert_eq!(mosaic.len(), 8);
            }
            other => panic!("expected Cfa, got {other:?}"),
        }
        let pi = dir.path().join("i.fits");
        write_fits(&pi, 16, &[4, 2], &bayer, &be16(&[1, 2, 3, 4, 5, 6, 7, 8]));
        let f = read_measurement_frame(&pi).unwrap();
        assert_eq!(domain_of(&f), (true, None));
        assert!(matches!(f.planes, RawPlanes::Cfa { pattern: BayerPattern::Rggb, .. }));
        // an integer XISF mosaic is raw (DOMAIN RULING r2), a float one calibrated
        let px = dir.path().join("m.xisf");
        let cfa = r#"<ColorFilterArray pattern="RGGB" width="2" height="2"/>"#;
        write_xisf(&px, "4:2:1", "UInt16", cfa, &le16(&[1, 2, 3, 4, 5, 6, 7, 8]));
        let f = read_measurement_frame(&px).unwrap();
        assert_eq!(domain_of(&f), (true, None));
        assert!(matches!(f.planes, RawPlanes::Cfa { pattern: BayerPattern::Rggb, .. }));
        write_xisf(&px, "4:2:1", "Float32", cfa, &lef32(&[0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8]));
        let f = read_measurement_frame(&px).unwrap();
        assert_eq!(domain_of(&f), (false, None));
        assert!(matches!(f.planes, RawPlanes::Cfa { pattern: BayerPattern::Rggb, .. }));
    }

    /// A colour file takes the same domain rule as a single-plane one (spec 4.3) and is measured on its G plane (4.7):
    /// an integer file is raw ADU with the header's gain, a float file calibrated with the stated gain; four planes is
    /// still an error (the header reader refuses it).
    #[test]
    fn a_colour_file_takes_its_domain_by_its_sample_format() {
        let dir = tempfile::tempdir().unwrap();
        let g_of = |f: &RawFrame| match &f.planes {
            RawPlanes::Rgb([_, g, _]) => g.clone(),
            other => panic!("expected Rgb, got {other:?}"),
        };
        // integer FITS: raw, the header's gain as it is, the clip and full scale read_raw_frame's
        let pi = dir.path().join("i.fits");
        write_fits(&pi, 16, &[2, 1, 3], &[("EGAIN", "0.8".into())], &be16(&[1, 2, 10, 20, 100, 200]));
        let f = read_measurement_frame(&pi).unwrap();
        assert_eq!((f.channels, f.w, f.h), (3, 2, 1));
        assert_eq!(domain_of(&f), (true, Some(0.8)));
        assert_eq!(g_of(&f), vec![10.0, 20.0]);
        assert_eq!(f.domain, read_raw_frame(&pi).unwrap().domain);
        // float FITS: calibrated, the stated gain in e- per unit
        let pf = dir.path().join("f.fits");
        write_fits(&pf, -32, &[2, 1, 3], &[("EGAIN", "0.8".into())], &bef32(&[0.1, 0.2, 0.3, 0.4, 0.5, 0.6]));
        let mut f = read_measurement_frame(&pf).unwrap();
        assert_eq!((f.channels, f.w, f.h), (3, 2, 1));
        assert_eq!(domain_of(&f), (false, Some(0.8 * 65535.0)));
        assert_eq!(g_of(&f), vec![0.3, 0.4]);
        // the G plane is what the measurement reads; the other two can be dropped
        f.drop_unmeasured_planes();
        assert_eq!(g_of(&f), vec![0.3, 0.4]);
        // an integer and a float XISF of three planes follow the same rule
        let px = dir.path().join("c.xisf");
        write_xisf(&px, "2:1:3", "UInt16", &keyword("EGAIN", "0.8"), &le16(&[1, 2, 10, 20, 100, 200]));
        let f = read_measurement_frame(&px).unwrap();
        assert_eq!(domain_of(&f), (true, Some(0.8)));
        assert_eq!(g_of(&f), vec![10.0, 20.0]);
        write_xisf(&px, "2:1:3", "Float32", &keyword("EGAIN", "0.8"), &lef32(&[0.1, 0.2, 0.3, 0.4, 0.5, 0.6]));
        let f = read_measurement_frame(&px).unwrap();
        assert_eq!(domain_of(&f), (false, Some(0.8 * 65535.0)));
        assert_eq!(g_of(&f).len(), 2);
        // four planes is not a frame
        let p4 = dir.path().join("four.fits");
        write_fits(&p4, -32, &[2, 1, 4], &[], &bef32(&[0.5; 8]));
        let e = read_measurement_frame(&p4).unwrap_err();
        assert!(format!("{e:#}").contains("NAXIS3=4"), "{e:#}");
    }

    /// The corpus's N.I.N.A. raw light (`UInt16` XISF, ATR2600C, GAIN 101, OFFSET 200, no EGAIN) is a raw frame: the sky
    /// ratio on it would count the bias pedestal as signal.
    #[test]
    #[ignore = "needs STAR_TEST_DIR (the star test corpus)"]
    fn the_corpus_nina_xisf_is_raw_adu() {
        let dir = std::env::var("STAR_TEST_DIR").expect("STAR_TEST_DIR");
        let f = read_measurement_frame(&Path::new(&dir).join("singles/test.xisf")).unwrap();
        assert_eq!(domain_of(&f), (true, None));
    }

    #[test]
    #[ignore = "needs STAR_TEST_DIR (the star test corpus)"]
    fn dsc5767_reads_with_the_32768_offset() {
        let dir = std::env::var("STAR_TEST_DIR").expect("STAR_TEST_DIR");
        let f = read_raw_frame(&Path::new(&dir).join("singles/_DSC5767.fit")).unwrap();
        let RawPlanes::Rgb([_, g, _]) = &f.planes else {
            panic!("expected Rgb")
        };
        let mut s = g.clone();
        s.sort_by(f32::total_cmp);
        let median = s[s.len() / 2];
        assert!((median - 3855.0).abs() <= 1.0, "G median {median}");
        assert_eq!(s[s.len() - 1], 65535.0);
        assert_eq!(raw(&f).1, 65535.0);
    }
}
