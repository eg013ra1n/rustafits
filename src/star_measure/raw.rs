//! Raw frame input for the one star path (Plan C, Task C2).
//!
//! Reads a FITS / XISF file through `ImageConverter::read_raw` and states what the pixels ARE: the
//! planes as `f32` in the file's own ADU, and the [`super::Domain::RawAdu`] the module's saturation test and
//! SNR shot term read (`clip`, `full_scale`, `gain_e_per_adu`). Rulings PC-2 / PC-3 (amended by R-PC-1).
//!
//! A float file states its full scale by the plane's own pixels ([`float_scale`], Athenaeum #48): a unit-range file or
//! one in ADU, on its ladder of rungs. The integer rule is the file's type; an integer wider than 16 bits takes the width
//! its maximum needs (`finite_max_full_scale`), counts being bounded by the ADC.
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
use crate::processing::cfa::green_parity;
use crate::star_measure::Domain;
use crate::{BayerPattern, FileFormat, ImageConverter, PixelData};

/// ADU scale of a unit-range float file and of the XISF reader's float contract.
const UNIT_SCALE: f32 = 65535.0;

/// A float plane is in ADU when more than this share of its present (finite) values stands above [`BEYOND_FACTOR`] units,
/// and a full-scale candidate `S` is beyond the plane when more than this share stands above `BEYOND_FACTOR × S`: a lone
/// pixel, or a few clipped cores a flat lifted above full scale, move neither (#35 A6, moved to the reader by #48).
const BEYOND_SHARE: f64 = 1e-3;
/// See [`BEYOND_SHARE`].
const BEYOND_FACTOR: f64 = 2.0;
/// A full-scale candidate `S` is also not the plane's when this share or more of its present values stands above `S`
/// itself (#35 A7): the sky cannot stand above full scale, so a plane on a pedestal is not at the scale it sits above.
const ABOVE_SHARE: f64 = 0.5;

/// What a float plane's stored values are in (Athenaeum #48).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum FloatFamily {
    /// The values are in units, the plane's full scale `S` units (1, 2, 4, ...): one unit is 65535 ADU of the camera.
    Unit,
    /// The values are in the camera's own ADU, the plane's full scale `S` ADU (65535, 131071, 262143, ...).
    Adu,
}

impl FloatFamily {
    fn name(self) -> &'static str {
        match self {
            FloatFamily::Unit => "unit",
            FloatFamily::Adu => "adu",
        }
    }
}

/// The family and full scale a float plane's stored values state ([`float_scale`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct FloatScale {
    pub family: FloatFamily,
    /// In the family's own units: `Unit` 1, 2, 4, ...; `Adu` 65535, 131071, ...
    pub full_scale: f64,
}

impl FloatScale {
    /// The plane as the reader's usual float: one unit, or 65535 ADU.
    fn is_usual(self) -> bool {
        match self.family {
            FloatFamily::Unit => self.full_scale == 1.0,
            FloatFamily::Adu => self.full_scale == f64::from(UNIT_SCALE),
        }
    }
}

/// The present (finite) values of a float plane, those above `s` and those above `BEYOND_FACTOR × s`.
fn level_counts<I: Iterator<Item = f32>>(values: I, s: f64) -> (usize, usize, usize) {
    let twice = BEYOND_FACTOR * s;
    let (mut present, mut above, mut beyond) = (0usize, 0usize, 0usize);
    for v in values.filter(|v| v.is_finite()) {
        let v = f64::from(v);
        present += 1;
        above += usize::from(v > s);
        beyond += usize::from(v > twice);
    }
    (present, above, beyond)
}

/// Whether a full-scale candidate is not the plane's: more than [`BEYOND_SHARE`] of the present values stand above
/// `BEYOND_FACTOR ×` it (the plane is beyond it), or [`ABOVE_SHARE`] or more stand above it (a pedestal).
fn candidate_rejected(present: usize, above: usize, beyond: usize) -> bool {
    let p = present as f64;
    beyond as f64 > BEYOND_SHARE * p || (present > 0 && above as f64 >= ABOVE_SHARE * p)
}

/// The full scale a float plane's STORED values state, and the family they are in (Athenaeum #48; #35 A6-A7, moved from
/// the saturation test to the reader). A FITS float is read as written; an XISF float as the display reader gives it
/// divided by 65535 (after its `bounds` normalization). Counts are exact, over the finite values.
///
/// - **Family.** `Adu` when more than [`BEYOND_SHARE`] of the present values stand above [`BEYOND_FACTOR`] units; else
///   `Unit`. No lone pixel moves it.
/// - **Scale.** The first rung `S` of the family's ladder at which the plane is neither beyond `2 S` (more than
///   [`BEYOND_SHARE`] of the present values above it) nor under its sky ([`ABOVE_SHARE`] or more above `S`). `Unit`
///   ladder: 1, 2, 4, ... `Adu` ladder: 65535, 131071, 262143, ... (`2^k - 1` as `f32` values, as
///   `raw_full_scale_norm` reads them). No present value: `Unit`, 1.
///
/// Rung 0 of both families is counted in one pass; a further rung (a pedestal, rare) takes its own.
///
/// The values counted are the samples the measurement reads, not the whole frame (Codex r1): a mono plane all of it, a
/// mosaic its green sites, a three-plane file its G plane ([`measured_float_scale`]); a red or blue site on a pedestal
/// of its own does not move the scale of the green sites that are measured. The rung found divides the whole frame.
///
/// What the rule cannot tell, kept as limits: a unit-range plane with more than 1 in 1000 pixels above two units reads
/// as ADU; a plane in ADU with no more than 1 in 1000 pixels above 2 ADU (a sky at 0, under 1 ADU of noise) reads as unit
/// range.
#[cfg_attr(not(test), allow(dead_code))]
pub(crate) fn float_scale(stored: &[f32]) -> FloatScale {
    float_scale_of(stored.iter().copied())
}

/// [`float_scale`] over any restartable sequence of values (an XISF plane's, divided by 65535 on the fly).
fn float_scale_of<I: Iterator<Item = f32> + Clone>(values: I) -> FloatScale {
    let adu0 = f64::from(UNIT_SCALE);
    // rung 0 of both families in one pass
    let (mut present, mut u_above, mut u_beyond, mut a_above, mut a_beyond) = (0usize, 0usize, 0usize, 0usize, 0usize);
    let (u_twice, a_twice) = (BEYOND_FACTOR, BEYOND_FACTOR * adu0);
    for v in values.clone().filter(|v| v.is_finite()) {
        let v = f64::from(v);
        present += 1;
        u_above += usize::from(v > 1.0);
        u_beyond += usize::from(v > u_twice);
        a_above += usize::from(v > adu0);
        a_beyond += usize::from(v > a_twice);
    }
    if present == 0 {
        return FloatScale { family: FloatFamily::Unit, full_scale: 1.0 };
    }
    if u_beyond as f64 > BEYOND_SHARE * present as f64 {
        if !candidate_rejected(present, a_above, a_beyond) {
            return FloatScale { family: FloatFamily::Adu, full_scale: adu0 };
        }
        for k in 17..=127i32 {
            let s = f64::from((2f64.powi(k) - 1.0) as f32);
            let (p, above, beyond) = level_counts(values.clone(), s);
            if !candidate_rejected(p, above, beyond) || k == 127 {
                return FloatScale { family: FloatFamily::Adu, full_scale: s };
            }
        }
        unreachable!("the ladder returns at its last rung")
    }
    if !candidate_rejected(present, u_above, u_beyond) {
        return FloatScale { family: FloatFamily::Unit, full_scale: 1.0 };
    }
    for m in 1..=126i32 {
        let s = 2f64.powi(m);
        let (p, above, beyond) = level_counts(values.clone(), s);
        if !candidate_rejected(p, above, beyond) || m == 126 {
            return FloatScale { family: FloatFamily::Unit, full_scale: s };
        }
    }
    unreachable!("the ladder returns at its last rung")
}

/// The float scale of the samples a measurement reads, counted without copying the plane (Athenaeum #48, Codex r1): a
/// mono plane all of it, a mosaic its green sites (the sites `green` measures, by the pattern as the reader folded it,
/// in file row order), a three-plane file its G plane. `stored` is the plane as the reader holds it and `unit` what
/// divides a sample back to its stored value (1 for a FITS float, 65535 for an XISF float). The scale found is the
/// frame's: the caller divides the WHOLE frame by it, whatever sites it was counted on.
fn measured_float_scale(
    stored: &[f32],
    unit: f32,
    w: usize,
    h: usize,
    channels: usize,
    pattern: BayerPattern,
) -> FloatScale {
    let plane = w * h;
    if channels == 3 {
        return float_scale_of(stored[plane..2 * plane].iter().map(move |x| x / unit));
    }
    match green_parity(pattern) {
        Some(g1x) => float_scale_of(
            stored
                .chunks(w.max(1))
                .enumerate()
                // the green sites of row `y` stand at the columns `x` with `(x + y) & 1 == g1x`
                .flat_map(move |(y, row)| row.iter().skip((g1x + y) & 1).step_by(2))
                .map(move |x| x / unit),
        ),
        None => float_scale_of(stored.iter().map(move |x| x / unit)),
    }
}

/// One log line for the scale a float plane was read at: a debug line for the usual 65535 ADU (the plane is divided by
/// it), a warning for a rung that is neither one unit nor 65535 ADU (a pedestal, or a plane beyond twice 65535 ADU).
fn report_float_scale(path: &Path, scale: FloatScale) {
    if scale.is_usual() {
        if scale.family == FloatFamily::Adu {
            tracing::debug!(path = %path.display(), full_scale = scale.full_scale, "float plane in ADU read at 65535");
        }
    } else {
        tracing::warn!(
            path = %path.display(),
            family = scale.family.name(),
            full_scale = scale.full_scale,
            "float plane read at a full scale other than one unit or 65535 ADU"
        );
    }
}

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

    // (samples, full scale, when the plane was scaled by 65535 from a unit range: its unit rung `S` and its maximum in
    // units)
    let (mut samples, full_scale, unit_range): (Vec<f32>, f64, Option<(f64, f64)>) = match pixels {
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
                    (s, full, None)
                }
                // The reader scales 8-bit samples by 256 into the u16 plane: undo it, the plane is in file ADU (R-PC-2).
                (Some(8), _) => (
                    v.iter().map(|&x| f32::from(x) / 256.0).collect(),
                    255.0,
                    None,
                ),
                // BITPIX 16 with BSCALE != 1 or BZERO not in {0, 32768} arrives clamped to [0, 65535] by the reader:
                // negatives are lost and the 1 % rule cannot run.
                _ => (v.iter().map(|&x| f32::from(x)).collect(), 65535.0, None),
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
            if xisf && sample_type == "u8" {
                // An XISF integer sample is in the file's ADU ([`read_measurement_pixels`]): UInt8 is a 255 full scale,
                // as a BITPIX 8 FITS file is, and DATAMAX is in the same unit.
                (v, 255.0, None)
            } else if xisf && sample_type == "u16" {
                // UInt16 is in the file's ADU too, a 65535 full scale and DATAMAX as written: an integer plane, not a
                // float one (Codex r3 P3: the float rule read a DATAMAX of 2 on it as two units).
                (v, 65535.0, None)
            } else if xisf && sample_type == "u32" {
                // UInt32 takes the integer-FITS rule wider than 16 bits (BITPIX 32): the file's values, 65535 or the
                // width its finite maximum needs.
                let max = finite_max(&v);
                (v, finite_max_full_scale(path, max), None)
            } else if facts.bitpix == Some(32) && !xisf {
                // Integer FITS wider than 16 bits takes the float rule without the unit range (R-PC-2).
                let max = finite_max(&v);
                (v, finite_max_full_scale(path, max), None)
            } else {
                // A float plane states its own full scale (`float_scale`, #48), counted on the samples the measurement
                // reads and applied to the whole frame. The reader's XISF float is x65535 (its stored values are the
                // plane divided by 65535); a FITS float is read as written.
                let scale = measured_float_scale(
                    &v,
                    if xisf { UNIT_SCALE } else { 1.0 },
                    w,
                    h,
                    channels,
                    meta.bayer_pattern,
                );
                report_float_scale(path, scale);
                match scale.family {
                    FloatFamily::Unit => {
                        if !xisf {
                            for x in v.iter_mut() {
                                *x *= UNIT_SCALE;
                            }
                        }
                        let max_units = f64::from(finite_max(&v)) / f64::from(UNIT_SCALE);
                        (
                            v,
                            super::raw_full_scale_norm(f64::from(UNIT_SCALE) * scale.full_scale),
                            Some((scale.full_scale, max_units)),
                        )
                    }
                    FloatFamily::Adu => {
                        if xisf {
                            for x in v.iter_mut() {
                                *x /= UNIT_SCALE;
                            }
                        }
                        (v, scale.full_scale, None)
                    }
                }
            }
        }
    };

    // DATAMAX is in the unit of the file. A plane scaled from a unit range read at `S` units holds samples up to
    // `BEYOND_FACTOR x S` and 1 in 1000 beyond it, so its DATAMAX is in units, x65535, when it is at most twice `S` or is
    // the plane's own maximum (a hot pixel beyond, reported as the maximum; within 1e-6 of it, for the maximum read
    // back through the x65535 in f32 and a header printing it to fewer digits). A value under the maximum is not: one
    // outlier must not turn an ADU header into units (Codex r3 P2). The clip is capped at full scale below; any other
    // DATAMAX is a header already in ADU (Athenaeum #48, Codex r1 P2, r2 P2).
    let factor = match (facts.datamax, unit_range) {
        (Some(d), Some((rung, max))) if d > 0.0 && (d <= BEYOND_FACTOR * rung || (d - max).abs() <= 1e-6 * max) => {
            f64::from(UNIT_SCALE)
        }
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
/// - **A float format is [`Domain::Calibrated`]**: FITS `BITPIX` -32 and -64, XISF `Float32` and `Float64`. The plane
///   states its own full scale (Athenaeum #48; [`float_scale`], #35 A6-A7 moved to the reader) and is read in units of
///   it. A float plane is in the unit range unless more than 1 in 1000 of its finite pixels stand above two units; then
///   it is in ADU. The scale is the first rung of the family's ladder (unit 1, 2; ADU 65535, 131071, 262143, ...) the
///   plane is neither beyond (more than 1 in 1000 above twice the rung) nor under (half or more of it above the rung,
///   which the sky cannot be). A unit-range file at one unit is left bit for bit; any other is divided by the rung in
///   `f32` (a file in 16-bit ADU by 65535, `x / 65535`). An XISF float is first divided back by 65535 (the display
///   reader's contract). The stated gain is the header's `EGAIN` in the plane's units: `EGAIN` (e- per ADU of the file)
///   x 65535 x S for a unit-range file (its ADU is 1/65535 of its unit) and `EGAIN` x S for a file in ADU; `None` when
///   the header has none or it is not a positive number. A `debug!` records a division at 65535 ADU; any other rung
///   (a pedestal, or a plane beyond twice 65535 ADU) is a `warn!`. Limits: a unit-range plane with more than 1 in 1000
///   pixels above two units reads as ADU, and a plane in ADU with no more than 1 in 1000 pixels above 2 ADU (a sky at 0
///   and under 1 ADU of noise) reads as unit range. A plane a HOST states as calibrated is taken as the unit range, not
///   read by this rule.
///
/// This departs from the lab probe (`oy_probe-3aaab3a`), which decided by its pixel reader's output kind and so read
/// BITPIX 32 and every XISF as `Calibrated`: an integer-sample file is the camera's own counts, and the sky ratio on
/// them counts the bias pedestal as signal (a N.I.N.A. `UInt16` raw light came out at 2.1 e-/ADU instead of about 0.25).
///
/// The scale is counted on the samples the measurement reads: a mono plane all of it, a mosaic its green sites (by the
/// pattern as the reader folded it), a three-plane file its G plane; the whole frame is divided by the rung found
/// (Athenaeum #48, Codex r1). `read_raw_frame` counts the same samples, and its `DATAMAX` is read in the file's own
/// units: x65535 when the plane is a unit-range one read at `S` units and `DATAMAX` is at most twice `S` or is the
/// plane's maximum (capped at full scale), as written otherwise.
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
            // an XISF float arrives in the u16-like ADU range: back to its stored values
            let mut v: Vec<f32> = if xisf { v.iter().map(|x| x / UNIT_SCALE).collect() } else { v };
            // The plane states its own full scale (#48, `float_scale`) and is read in units of it: a file in 16-bit ADU
            // is divided by 65535, a unit-range file is left as it is (no division, the same bits).
            // The scale is counted on the samples the measurement reads (a mosaic's green sites, a three-plane file's G
            // plane) and divides the whole frame.
            let scale = measured_float_scale(&v, 1.0, w, h, meta.channels, meta.bayer_pattern);
            report_float_scale(path, scale);
            if !(scale.family == FloatFamily::Unit && scale.full_scale == 1.0) {
                let divisor = scale.full_scale as f32;
                for x in v.iter_mut() {
                    *x /= divisor;
                }
            }
            // EGAIN is e- per ADU of the file; one unit of the plane read is 65535 ADU x S for a unit-range file (its
            // ADU is 1/65535 of its unit) and S ADU for a file in ADU.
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
                .map(|g| match scale.family {
                    FloatFamily::Unit => g * f64::from(UNIT_SCALE) * scale.full_scale,
                    FloatFamily::Adu => g * scale.full_scale,
                });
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

/// The finite maximum of a plane (`-inf` when it has none).
fn finite_max(v: &[f32]) -> f32 {
    v.iter().copied().filter(|x| x.is_finite()).fold(f32::NEG_INFINITY, f32::max)
}

/// Full scale of an integer plane wider than 16 bits (BITPIX 32, XISF UInt32): 65535 when its finite maximum fits, else
/// the smallest `2^k - 1` at or above the maximum ([`super::raw_full_scale_norm`]), with one `warn!` naming both. Integer
/// samples are counts bounded by the ADC, so the maximum stays their evidence; a float plane's is not (a cold flat pixel
/// reads 1e6), hence [`float_scale`]'s share rule.
fn finite_max_full_scale(path: &Path, max: f32) -> f64 {
    if f64::from(max) > 65535.0 {
        let full_scale = super::raw_full_scale_norm(f64::from(max));
        tracing::warn!(
            path = %path.display(),
            finite_max = f64::from(max),
            full_scale,
            "integer file above 65535 ADU, full scale is the width its maximum needs"
        );
        full_scale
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
        // Athenaeum #48: the full scale is the first rung the plane is neither beyond nor under (`float_scale`), not its
        // maximum. This test's premise was the maximum of a four-pixel plane (one pixel at 70000, 1 in 4 above 65535,
        // which is no lone pixel and no half): two pixels at 70000 are half of it, so the plane is under 65535 and
        // reads at the next rung, 131071, with a warning.
        write_fits(&p, -32, &[2, 2], &[], &bef32(&[0.0, 10.0, 70000.0, 70000.0]));
        let (f, n) = warns(|| read_raw_frame(&p).unwrap());
        assert_eq!((mono(&f)[3], raw(&f).1, n), (70000.0, 131071.0, 1));
    }

    /// A float plane of `n` samples: `base` everywhere, then `tail` samples at `top` from the start.
    fn plane_of(n: usize, base: f32, tail: usize, top: f32) -> Vec<f32> {
        let mut v = vec![base; n];
        for x in v.iter_mut().take(tail) {
            *x = top;
        }
        v
    }

    /// Athenaeum #48: the share rule and the two ladders of `float_scale`, counted exactly.
    #[test]
    fn float_scale_reads_the_family_and_the_rung_from_exact_counts() {
        let unit = |s: f64| FloatScale { family: FloatFamily::Unit, full_scale: s };
        let adu = |s: f64| FloatScale { family: FloatFamily::Adu, full_scale: s };
        // exactly 1 in 1000 above two units: unit range; one more: ADU
        assert_eq!(float_scale(&plane_of(1000, 0.1, 1, 3.0)), unit(1.0));
        assert_eq!(float_scale(&plane_of(1000, 0.1, 2, 3.0)), adu(65535.0));
        // a lone pixel, whatever its height
        assert_eq!(float_scale(&plane_of(100_000, 0.1, 1, 1.0e6)), unit(1.0));
        // a plane at one unit and a little, none above two: the Unit ladder's second rung. A plane at three is above two
        // units everywhere: ADU. (The ladder's next rung, 4, is unreachable by the rule: the family needs 1 in 1000 or
        // fewer above two units, and a plane with half of it above two is not in that family.)
        assert_eq!(float_scale(&plane_of(5000, 1.5, 0, 0.0)), unit(2.0));
        assert_eq!(float_scale(&plane_of(5000, 2.0, 0, 0.0)), unit(2.0));
        assert_eq!(float_scale(&plane_of(5000, 3.0, 0, 0.0)), adu(65535.0));
        // a bright sky under one unit and a third of the plane above it keep one unit; half of it above does not
        assert_eq!(float_scale(&plane_of(3000, 0.6, 1000, 1.5)), unit(1.0));
        assert_eq!(float_scale(&plane_of(3000, 0.6, 1501, 1.5)), unit(2.0));
        // the Adu ladder: a pedestal of 65535 ADU, and a plane beyond twice 65535 on more than 1 in 1000
        assert_eq!(float_scale(&plane_of(5000, 40_000.0, 0, 0.0)), adu(65535.0));
        assert_eq!(float_scale(&plane_of(5000, 65_600.0, 0, 0.0)), adu(131_071.0));
        assert_eq!(float_scale(&plane_of(1000, 500.0, 2, 140_000.0)), adu(131_071.0));
        assert_eq!(float_scale(&plane_of(1000, 500.0, 1, 140_000.0)), adu(65535.0), "one pixel beyond twice 65535 is no share");
        assert_eq!(float_scale(&plane_of(5000, 140_000.0, 0, 0.0)), adu(262_143.0));
        // above 2^24 the rung is the f32 of 2^k - 1
        assert_eq!(float_scale(&plane_of(5000, 2.0e7, 0, 0.0)), adu(f64::from((2f64.powi(25) - 1.0) as f32)));
        // not-a-number and infinities are no pixels
        let mut v = plane_of(2000, 0.3, 0, 0.0);
        v[0] = f32::NAN;
        v[1] = f32::INFINITY;
        v[2] = f32::NEG_INFINITY;
        assert_eq!(float_scale(&v), unit(1.0));
        let mut v = plane_of(2000, 40_000.0, 0, 0.0);
        v[0] = f32::NAN;
        v[1] = f32::INFINITY;
        assert_eq!(float_scale(&v), adu(65535.0));
        // no present value
        assert_eq!(float_scale(&[]), unit(1.0));
        assert_eq!(float_scale(&[f32::NAN, f32::INFINITY]), unit(1.0));
    }

    /// The calibrated frame `read_measurement_frame` reads from a written float FITS: (plane, stated gain).
    fn measured_float_fits(path: &Path, values: &[f32], extra: &[(&str, String)]) -> (Vec<f32>, Option<f64>) {
        let n = values.len();
        write_fits(path, -32, &[n, 1], extra, &bef32(values));
        let f = read_measurement_frame(path).unwrap();
        let Domain::Calibrated { gain_e_per_unit } = f.domain else { panic!("a float file is calibrated") };
        (mono(&f).to_vec(), gain_e_per_unit)
    }

    /// Athenaeum #48: a float FITS in ADU reads divided by 65535 with `EGAIN x 65535` per unit; a unit-range one is
    /// left bit for bit; a pedestal reads at two units and states `EGAIN x 65535 x 2`; an XISF Float32 in the unit
    /// range reads as it did.
    #[test]
    fn a_float_file_is_read_in_units_of_its_stated_full_scale() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("a.fits");
        let egain = [("EGAIN", "0.8".to_string())];
        // in ADU: exactly np.float32(x) / np.float32(65535)
        let mut adu: Vec<f32> = (0..4000).map(|i| (i % 977) as f32 * 3.0).collect();
        adu[7] = 65535.0;
        adu[8] = 70000.0;
        let (plane, gain) = measured_float_fits(&p, &adu, &egain);
        assert!(plane.iter().zip(&adu).all(|(a, x)| a.to_bits() == (x / 65535.0f32).to_bits()), "every sample / 65535");
        assert_eq!(gain, Some(0.8 * 65535.0));
        // in the unit range: bit for bit, the gain as before
        let unit: Vec<f32> = (0..4000).map(|i| (i % 977) as f32 / 1000.0).collect();
        let (plane, gain) = measured_float_fits(&p, &unit, &egain);
        assert!(plane.iter().zip(&unit).all(|(a, x)| a.to_bits() == x.to_bits()), "the plane as written");
        assert_eq!(gain, Some(0.8 * f64::from(UNIT_SCALE)));
        // a lone pixel at 1e6 does not make it ADU
        let mut poked = unit.clone();
        poked[5] = 1.0e6;
        let (plane, gain) = measured_float_fits(&p, &poked, &egain);
        assert!(plane.iter().zip(&poked).all(|(a, x)| a.to_bits() == x.to_bits()), "the plane as written");
        assert_eq!(gain, Some(0.8 * f64::from(UNIT_SCALE)));
        // a pedestal of one unit: read at two units
        let pedestal: Vec<f32> = unit.iter().map(|x| x + 1.0).collect();
        let (plane, gain) = measured_float_fits(&p, &pedestal, &egain);
        assert!(plane.iter().zip(&pedestal).all(|(a, x)| a.to_bits() == (x / 2.0f32).to_bits()), "every sample / 2");
        assert_eq!(gain, Some(0.8 * f64::from(UNIT_SCALE) * 2.0));
        // an ADU file on a pedestal of 65535: read at 131071
        let high: Vec<f32> = adu.iter().map(|x| x + 65535.0).collect();
        let (plane, gain) = measured_float_fits(&p, &high, &egain);
        assert!(plane.iter().zip(&high).all(|(a, x)| a.to_bits() == (x / 131071.0f32).to_bits()), "every sample / 131071");
        assert_eq!(gain, Some(0.8 * 131071.0));
        // an XISF Float32 in the unit range: the reader's x65535 undone, the gain as before
        let px = dir.path().join("a.xisf");
        let children = keyword("EGAIN", "1.5");
        write_xisf(&px, "2:2:1", "Float32", &children, &lef32(&[0.0, 0.25, 0.5, 1.0]));
        let f = read_measurement_frame(&px).unwrap();
        for (a, b) in mono(&f).iter().zip([0.0f32, 0.25, 0.5, 1.0]) {
            assert!((a - b).abs() < 1e-6, "{a} against {b}");
        }
        assert_eq!(f.domain, Domain::Calibrated { gain_e_per_unit: Some(1.5 * f64::from(UNIT_SCALE)) });
    }

    /// Athenaeum #48: the raw reader takes a float FITS by the same rule, not by its maximum: a unit-range plane with
    /// one pixel at 1.5 reads as unit range (x 65535, full scale 65535), where its maximum made it ADU.
    #[test]
    fn a_unit_float_fits_with_one_pixel_above_one_still_reads_as_unit_range() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("a.fits");
        let mut v: Vec<f32> = (0..2000).map(|i| (i % 500) as f32 / 1000.0).collect();
        v[3] = 1.5;
        write_fits(&p, -32, &[v.len(), 1], &[("DATAMAX", "0.9".into())], &bef32(&v));
        let (f, n) = warns(|| read_raw_frame(&p).unwrap());
        assert!(mono(&f).iter().zip(&v).all(|(a, x)| a.to_bits() == (x * 65535.0f32).to_bits()), "x 65535");
        let (clip, full, _) = raw(&f);
        assert_eq!((full, n), (65535.0, 0));
        assert_eq!(clip, 0.9 * 65535.0);
        // a plane on a pedestal of one unit reads at two units: x 65535, full scale 131071 (the width of 131070)
        let ped: Vec<f32> = v.iter().map(|x| x + 1.0).collect();
        write_fits(&p, -32, &[ped.len(), 1], &[], &bef32(&ped));
        let (f, n) = warns(|| read_raw_frame(&p).unwrap());
        assert!(mono(&f).iter().zip(&ped).all(|(a, x)| a.to_bits() == (x * 65535.0f32).to_bits()), "x 65535");
        assert_eq!((raw(&f).1, n), (131071.0, 1));
    }

    /// A 64 x 64 plane in the unit range, NaN-free: a sky near 0.05 with noise, a few stars up to 0.9 (a fixed
    /// pseudo-random sequence, no clock, so the same on every machine).
    fn unit_plane_64() -> Vec<f32> {
        let mut state = 0x2545_F491_4F6C_DD1Du64;
        let mut next = move || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            ((state >> 40) as f32) / ((1u64 << 24) as f32)
        };
        let mut v: Vec<f32> = (0..64 * 64).map(|_| 0.05 + 0.01 * (next() - 0.5)).collect();
        for (i, peak) in [(5 * 64 + 7, 0.9f32), (20 * 64 + 40, 0.6), (50 * 64 + 12, 0.35), (33 * 64 + 33, 0.8)] {
            v[i] = peak;
            v[i + 1] = peak * 0.4;
            v[i + 64] = peak * 0.4;
        }
        v
    }

    fn write_f32_fits(path: &Path, v: &[f32]) {
        write_fits(path, -32, &[64, 64], &[("EGAIN", "0.8".to_string())], &bef32(v));
    }
    fn write_f64_fits(path: &Path, v: &[f64]) {
        write_fits(path, -64, &[64, 64], &[("EGAIN", "0.8".to_string())], &bef64(v));
    }
    fn bits(v: &[f32]) -> Vec<u32> {
        v.iter().map(|x| x.to_bits()).collect()
    }

    /// Athenaeum #48 (I2): a BITPIX -64 file whose values are a float32 file's, widened, reads through
    /// `read_measurement_frame` bit for bit as the BITPIX -32 file does, unit range: the plane as written (no division),
    /// the same domain and gain (`EGAIN x 65535`).
    #[test]
    fn a_float64_fits_in_the_unit_range_reads_bit_for_bit_as_its_float32_twin() {
        let dir = tempfile::tempdir().unwrap();
        let (p32, p64) = (dir.path().join("f32.fits"), dir.path().join("f64.fits"));
        let u = unit_plane_64();
        write_f32_fits(&p32, &u);
        write_f64_fits(&p64, &u.iter().map(|&x| f64::from(x)).collect::<Vec<_>>());
        let (a, b) = (read_measurement_frame(&p32).unwrap(), read_measurement_frame(&p64).unwrap());
        assert_eq!(bits(mono(&b)), bits(mono(&a)), "the -64 plane is the -32 plane, bit for bit");
        assert_eq!(bits(mono(&b)), bits(&u), "and both are the plane as written");
        assert_eq!(b.domain, a.domain);
        assert_eq!(b.domain, Domain::Calibrated { gain_e_per_unit: Some(0.8 * 65535.0) });
        assert_eq!((b.w, b.h, b.channels), (64, 64, 1));
    }

    /// Athenaeum #48 (I2): a BITPIX -64 file in 16-bit ADU (`f64::from(u) x 65535`, exact in f64) and its -32 twin
    /// (`u x 65535` in f32, the same rounded value) read bit for bit alike, each as `(u x 65535) / 65535` in f32, with
    /// `EGAIN x 65535` per unit.
    #[test]
    fn a_float64_fits_in_adu_reads_bit_for_bit_as_its_float32_twin() {
        let dir = tempfile::tempdir().unwrap();
        let (p32, p64) = (dir.path().join("f32.fits"), dir.path().join("f64.fits"));
        let u = unit_plane_64();
        let adu32: Vec<f32> = u.iter().map(|&x| x * 65535.0f32).collect();
        write_f32_fits(&p32, &adu32);
        write_f64_fits(&p64, &u.iter().map(|&x| f64::from(x) * 65535.0).collect::<Vec<_>>());
        let (a, b) = (read_measurement_frame(&p32).unwrap(), read_measurement_frame(&p64).unwrap());
        let want: Vec<f32> = adu32.iter().map(|&x| x / 65535.0f32).collect();
        assert_eq!(bits(mono(&a)), bits(&want), "the -32 file: every sample / 65535");
        assert_eq!(bits(mono(&b)), bits(&want), "the -64 file: the same bits");
        assert_eq!(b.domain, a.domain);
        assert_eq!(b.domain, Domain::Calibrated { gain_e_per_unit: Some(0.8 * 65535.0) });
    }

    /// An XISF `<Image>` geometry with the default `bounds="0:1"` written out (the helper's geometry is an attribute value).
    const XISF_GEOMETRY_64: &str = "64:64:1\" bounds=\"0:1";

    fn lef64_of(v: &[f32], scale: f64) -> Vec<u8> {
        lef64(&v.iter().map(|&x| f64::from(x) * scale).collect::<Vec<_>>())
    }

    /// Athenaeum #48 (I2): an XISF `Float64` in the unit range (`bounds="0:1"`) reads as it did before #48 (the display
    /// reader's values divided by 65535, no further division: full scale 1). A Float64 XISF is bit for bit its Float32
    /// twin when the values are the f32 ones widened: the display reader forms `f64(x) x 65535` (a 24 x 16 bit product,
    /// exact in f64) and casts it to f32 once, which is the single rounding of the f32 product `x x 65535`.
    #[test]
    fn an_xisf_float64_in_the_unit_range_reads_as_its_float32_twin_and_as_before() {
        let dir = tempfile::tempdir().unwrap();
        let (p32, p64) = (dir.path().join("f32.xisf"), dir.path().join("f64.xisf"));
        let u = unit_plane_64();
        let egain = keyword("EGAIN", "1.5");
        write_xisf(&p32, XISF_GEOMETRY_64, "Float32", &egain, &lef32(&u));
        write_xisf(&p64, XISF_GEOMETRY_64, "Float64", &egain, &lef64_of(&u, 1.0));
        let (a, b) = (read_measurement_frame(&p32).unwrap(), read_measurement_frame(&p64).unwrap());
        // before #48: the display reader's values / 65535
        for (p, f) in [(&p32, &a), (&p64, &b)] {
            let (_, pixels) = ImageConverter::read_raw(p).unwrap();
            let PixelData::Float32(display) = pixels else { panic!("the XISF reader returns float") };
            let before: Vec<f32> = display.iter().map(|x| x / 65535.0).collect();
            assert_eq!(bits(mono(f)), bits(&before), "{}: the display values / 65535, full scale 1", p.display());
            assert_eq!(f.domain, Domain::Calibrated { gain_e_per_unit: Some(1.5 * 65535.0) });
        }
        assert_eq!(bits(mono(&b)), bits(mono(&a)), "a Float64 XISF is bit for bit its Float32 twin");
    }

    /// Athenaeum #48 (I2): a non-conformant writer stores ADU in a `bounds="0:1"` Float32 or Float64 XISF (values x 65535):
    /// the plane is in the family ADU (the rule divides the display values back by 65535 and then by the rung 65535), within
    /// 1 ulp per sample of the unit plane, with `EGAIN x 65535` per unit. A Float64 file holding the Float32 file's values
    /// widened is bit for bit the Float32 one; a Float64 file holding the unrounded `f64(u) x 65535` has one rounding fewer
    /// and is within 1 ulp of the unit plane too (not bit for bit the Float32 plane: its stored value is not rounded to f32).
    #[test]
    fn an_xisf_float_in_adu_under_unit_bounds_reads_within_one_ulp_of_the_unit_plane() {
        let dir = tempfile::tempdir().unwrap();
        let (p32, p64, p64x) = (dir.path().join("f32.xisf"), dir.path().join("f64.xisf"), dir.path().join("f64x.xisf"));
        let u = unit_plane_64();
        let adu32: Vec<f32> = u.iter().map(|&x| x * 65535.0f32).collect();
        let egain = keyword("EGAIN", "1.5");
        write_xisf(&p32, XISF_GEOMETRY_64, "Float32", &egain, &lef32(&adu32));
        write_xisf(&p64, XISF_GEOMETRY_64, "Float64", &egain, &lef64_of(&adu32, 1.0));
        write_xisf(&p64x, XISF_GEOMETRY_64, "Float64", &egain, &lef64_of(&u, 65535.0));
        let (a, b, x) = (
            read_measurement_frame(&p32).unwrap(),
            read_measurement_frame(&p64).unwrap(),
            read_measurement_frame(&p64x).unwrap(),
        );
        assert_eq!(bits(mono(&b)), bits(mono(&a)), "a Float64 XISF of the same stored values is bit for bit its Float32 twin");
        for f in [&a, &b, &x] {
            assert_eq!(f.domain, Domain::Calibrated { gain_e_per_unit: Some(1.5 * 65535.0) }, "family ADU, EGAIN x 65535");
            let worst = mono(f).iter().zip(&u).map(|(x, y)| x.to_bits().abs_diff(y.to_bits())).max().unwrap();
            assert!(worst <= 1, "{worst} ulp from the unit plane");
        }
    }

    /// Athenaeum #48 (I2): `read_raw_frame` on a -64 unit-range file reads as on the -32 file: planes bit for bit
    /// (`x x 65535`), the same domain, full scale 65535.
    #[test]
    fn read_raw_frame_reads_a_float64_fits_as_its_float32_twin() {
        let dir = tempfile::tempdir().unwrap();
        let (p32, p64) = (dir.path().join("f32.fits"), dir.path().join("f64.fits"));
        let u = unit_plane_64();
        write_f32_fits(&p32, &u);
        write_f64_fits(&p64, &u.iter().map(|&x| f64::from(x)).collect::<Vec<_>>());
        let (a, n32) = warns(|| read_raw_frame(&p32).unwrap());
        let (b, n64) = warns(|| read_raw_frame(&p64).unwrap());
        let want: Vec<f32> = u.iter().map(|&x| x * 65535.0f32).collect();
        assert_eq!(bits(mono(&a)), bits(&want), "the -32 file: x 65535");
        assert_eq!(bits(mono(&b)), bits(mono(&a)), "the -64 file: the same bits");
        assert_eq!(b.domain, a.domain);
        assert_eq!((raw(&b).1, n64), (65535.0, n32), "full scale 65535, the same warnings");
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
        // above 65535 the full scale is the width its maximum needs (the smallest 2^k - 1 at or above it), the clip the
        // same without a DATAMAX (Athenaeum #48)
        write_fits(&p, 32, &[2, 2], &[], &be32(&[-100, 1000, 30000, 70000]));
        let (f, n) = warns(|| read_raw_frame(&p).unwrap());
        let (clip, full, _) = raw(&f);
        assert_eq!((clip, full, n), (131071.0, 131071.0, 1));
        // a DATAMAX above the maximum but within the width is kept
        write_fits(&p, 32, &[2, 2], &[("DATAMAX", "100000".into())], &be32(&[-100, 1000, 30000, 70000]));
        let (clip, full, _) = raw(&read_raw_frame(&p).unwrap());
        assert_eq!((clip, full), (100000.0, 131071.0));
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

    /// Codex r1 P2 (Athenaeum #48): `DATAMAX` is read in the unit of the file, and the unit-range plane read at `S` units
    /// is 65535 x `S` ADU. A plane of 1.1 to 1.5 is read at two units: `DATAMAX` 1.5 is within them and is x65535 (a
    /// clip at 98 302.5 ADU, in the plane's range), where it was left as 1.5 ADU and every sample stood above the clip. A
    /// `DATAMAX` above twice the rung and the plane's maximum is a header already in ADU and stays as written; at one
    /// unit nothing moves.
    #[test]
    fn datamax_is_scaled_in_the_inferred_unit_rung() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("a.fits");
        let plane: Vec<f32> = (0..16).map(|k| 1.1 + 0.4 * k as f32 / 15.0).collect();
        let datamax = |d: &str| {
            write_fits(&p, -32, &[4, 4], &[("DATAMAX", d.into())], &bef32(&plane));
            raw(&read_raw_frame(&p).unwrap())
        };
        assert_eq!(datamax("1.5"), (98_302.5, 131_071.0, None), "DATAMAX within the two units");
        assert_eq!(datamax("2.0"), (131_070.0, 131_071.0, None), "DATAMAX at the two units");
        assert_eq!(datamax("100000"), (100_000.0, 131_071.0, None), "a header already in ADU stays");
        // one unit: as before
        let unit: Vec<f32> = (0..16).map(|k| 0.9 * k as f32 / 15.0).collect();
        write_fits(&p, -32, &[4, 4], &[("DATAMAX", "0.9".into())], &bef32(&unit));
        assert_eq!(raw(&read_raw_frame(&p).unwrap()), (0.9 * 65535.0, 65535.0, None), "one unit");
    }

    /// Codex r2 P2 (Athenaeum #48): a rung holds samples up to twice itself, and 1 in 1000 beyond, so a `DATAMAX` in the
    /// file's units may stand above the rung. The committed crop (maximum 1.00763023) is read at one unit: its maximum
    /// as `DATAMAX` is in units and caps the clip at full scale, where it was read as 1.008 ADU and the sky statistic
    /// (`[1, clip - 1]`) kept no sample. The crop plus one unit is read at two, with its maximum likewise. A pixel beyond
    /// twice the rung that is the plane's maximum and its `DATAMAX` is in units too. Any other `DATAMAX` above twice the
    /// rung is a header already in ADU, as written, also one under a lone outlier (Codex r3 P2: a pixel at 1e6 and
    /// `DATAMAX` 4095 read 65535).
    #[test]
    fn a_datamax_in_the_files_units_above_the_rung_is_read_in_them() {
        let bytes = std::fs::read(
            Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/one_path/osc_clipped_s174_352.fits"),
        )
        .expect("the committed crop");
        let end = (0..bytes.len() / 80).find(|&c| bytes[c * 80..c * 80 + 8] == *b"END     ").expect("an END card");
        let at = ((end + 1) * 80).div_ceil(2880) * 2880;
        let crop: Vec<f32> =
            (0..352 * 352).map(|k| f32::from_be_bytes(bytes[at + 4 * k..at + 4 * k + 4].try_into().unwrap())).collect();
        let max = finite_max(&crop);
        assert_eq!(format!("{max:.8}"), "1.00763023", "the premise: the crop's maximum");
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("crop.fits");
        let read = |plane: &[f32], datamax: String| {
            write_fits(&p, -32, &[352, 352], &[("DATAMAX", datamax)], &bef32(plane));
            let f = read_raw_frame(&p).unwrap();
            let (clip, full, _) = raw(&f);
            let under = mono(&f).iter().filter(|&&x| f64::from(x) < clip - 1.0).count();
            (clip, full, under as f64 / plane.len() as f64)
        };
        let (clip, full, kept) = read(&crop, format!("{max:.8}"));
        assert_eq!((clip, full), (65535.0, 65535.0), "the crop's maximum as DATAMAX, at one unit");
        assert!(kept > 0.99, "{kept} of the samples under the sky statistic's bound");
        let lifted: Vec<f32> = crop.iter().map(|x| x + 1.0).collect();
        let (clip, full, kept) = read(&lifted, format!("{:.8}", finite_max(&lifted)));
        assert_eq!((clip, full), (131_071.0, 131_071.0), "the crop plus one unit, at two units");
        assert!(kept > 0.99, "{kept} of the lifted samples under the sky statistic's bound");
        let mut hot = crop.clone();
        hot[1000] = 3.5;
        assert_eq!(read(&hot, "3.5".into()).0, 65535.0, "a hot pixel beyond twice the rung, its DATAMAX in units");
        assert_eq!(read(&crop, "4095".into()).0, 4095.0, "a header in ADU above twice the rung and the maximum");
        assert_eq!(read(&hot, "4095".into()).0, 4095.0, "the same with the hot pixel");
        let mut outlier = crop.clone();
        outlier[1000] = 1e6;
        assert_eq!(read(&outlier, "4095".into()).0, 4095.0, "an ADU header under a lone outlier");
        assert_eq!(read(&outlier, "1000000".into()).0, 65535.0, "the outlier reported as the maximum");
    }

    /// Codex r1 P1 (Athenaeum #48): the scale is counted on the samples the measurement reads. A mosaic's green sites
    /// are those of `green_mask` for every pattern, on even and odd sizes, and a mask-free iterator of them is the same
    /// sites; a plane whose green sites stand above one unit and whose red and blue do not is at two units, one whose
    /// red and blue stand above one unit and whose green sites do not is at one; a three-plane file's G plane decides.
    #[test]
    fn the_float_scale_is_counted_on_the_samples_the_measurement_reads() {
        use crate::processing::cfa::green_mask;
        let unit = |s: f64| FloatScale { family: FloatFamily::Unit, full_scale: s };
        for pattern in [BayerPattern::Rggb, BayerPattern::Bggr, BayerPattern::Grbg, BayerPattern::Gbrg] {
            for (w, h) in [(6, 4), (5, 3), (7, 6)] {
                let mask = green_mask(w, h, pattern);
                let plane = |on_green: f32, off_green: f32| -> Vec<f32> {
                    mask.iter().map(|&g| if g { on_green } else { off_green }).collect()
                };
                let what = format!("{pattern:?} {w}x{h}");
                let high_green = plane(1.5, 0.2);
                let high_off = plane(0.2, 1.5);
                if (w * h) % 2 == 0 {
                    assert_eq!(float_scale(&high_off), unit(2.0), "{what}: the whole plane has half above one unit");
                }
                let at = |v: &[f32]| measured_float_scale(v, 1.0, w, h, 1, pattern);
                assert_eq!(at(&high_green), unit(2.0), "{what}: the green sites are all above one unit");
                assert_eq!(at(&high_off), unit(1.0), "{what}: the red and blue sites on a pedestal");
                // the same through an XISF-style plane (x65535, divided back on the fly)
                let xisf: Vec<f32> = high_green.iter().map(|x| x * UNIT_SCALE).collect();
                assert_eq!(measured_float_scale(&xisf, UNIT_SCALE, w, h, 1, pattern), unit(2.0), "{what}: XISF");
                // no pattern: the whole plane
                assert_eq!(
                    measured_float_scale(&high_green, 1.0, w, h, 1, BayerPattern::None),
                    float_scale(&high_green),
                    "{what}: no pattern"
                );
            }
        }
        // three planes: the G plane (the second) decides
        let (w, h) = (4, 4);
        let mut rgb = vec![0.2f32; 3 * w * h];
        rgb[w * h..2 * w * h].fill(1.5);
        assert_eq!(measured_float_scale(&rgb, 1.0, w, h, 3, BayerPattern::None), unit(2.0), "G on a pedestal");
        let mut rgb = vec![1.5f32; 3 * w * h];
        rgb[w * h..2 * w * h].fill(0.2);
        assert_eq!(measured_float_scale(&rgb, 1.0, w, h, 3, BayerPattern::None), unit(1.0), "R and B on a pedestal");
    }

    /// The same through the reader: a three-plane float FITS whose G plane sits on a pedestal (1.1 to 1.5) and whose R
    /// and B do not is read at two units by its G plane, every sample of the three planes divided by two; the gain is
    /// `EGAIN x 65535 x 2`.
    #[test]
    fn a_three_plane_float_file_reads_by_its_g_plane() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("rgb.fits");
        let n = 16;
        let mut v: Vec<f32> = (0..n).map(|k| 0.1 + 0.5 * k as f32 / 15.0).collect();
        v.extend((0..n).map(|k| 1.1 + 0.4 * k as f32 / 15.0));
        v.extend((0..n).map(|k| 0.2 + 0.5 * k as f32 / 15.0));
        write_fits(&p, -32, &[4, 4, 3], &[("EGAIN", "0.5".into())], &bef32(&v));
        let f = read_measurement_frame(&p).unwrap();
        let RawPlanes::Rgb(planes) = &f.planes else { panic!("expected Rgb, got {:?}", f.planes) };
        for (c, plane) in planes.iter().enumerate() {
            for (k, &got) in plane.iter().enumerate() {
                assert_eq!(got.to_bits(), (v[c * n + k] / 2.0).to_bits(), "plane {c} sample {k}");
            }
        }
        match f.domain {
            Domain::Calibrated { gain_e_per_unit } => assert_eq!(gain_e_per_unit, Some(0.5 * 65535.0 * 2.0)),
            d => panic!("expected Calibrated, got {d:?}"),
        }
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
        // UInt16 is no float plane: a DATAMAX of 2 or 1 is 2 or 1 ADU, through both readers (Codex r3 P3)
        for (datamax, clip) in [("2", 2.0), ("1", 1.0)] {
            write_xisf(&p16, "2:2:1", "UInt16", &keys(datamax), &le16(&[0, 1, 2, 2]));
            assert_eq!(mono(&read_raw_frame(&p16).unwrap()), &[0.0, 1.0, 2.0, 2.0]);
            assert_eq!(raw(&read_raw_frame(&p16).unwrap()), (clip, 65535.0, Some(0.8)), "DATAMAX {datamax}");
            assert_eq!(raw(&read_measurement_frame(&p16).unwrap()), (clip, 65535.0, Some(0.8)), "DATAMAX {datamax}");
        }
        // UInt32 with small values is not zero (>> 16 made it so), and DATAMAX is read in the file's units
        let p32 = dir.path().join("u32.xisf");
        write_xisf(&p32, "2:2:1", "UInt32", &keys("50000"), &le32(&[0, 1000, 40000, 65535]));
        let f = read_measurement_frame(&p32).unwrap();
        assert_eq!(mono(&f), &[0.0, 1000.0, 40000.0, 65535.0]);
        assert_eq!(raw(&f), (50000.0, 65535.0, Some(0.8)));
        // UInt32 values above 16 bits are kept, the full scale is the width the maximum needs (2^22 - 1 holds 4000000, the
        // DATAMAX, kept as the clip), as an integer FITS file's is (Athenaeum #48)
        write_xisf(&p32, "2:2:1", "UInt32", &keys("4000000"), &le32(&[0, 70000, 1_000_000, 4_000_000]));
        let f = read_measurement_frame(&p32).unwrap();
        assert_eq!(mono(&f), &[0.0, 70000.0, 1_000_000.0, 4_000_000.0]);
        assert_eq!(raw(&f), (4_000_000.0, 4_194_303.0, Some(0.8)));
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
