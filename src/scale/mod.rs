//! What a frame's stored numbers mean: the **scale record** (Athenaeum issue #70), so that no other code guesses.
//!
//! [`Scale`] holds three things about one frame:
//!
//! - [`Scale::unit`]: what one physical sample is worth on the 0-1 scale, `value = (sample - zero) * per_sample`, and the
//!   [`Rule`] that decided it, or the reason it [cannot be told](Untold). A *sample* is the file's own physical value:
//!   after `BZERO` / `BSCALE` for FITS, the stored number for XISF (the reader [`crate::ImageConverter::read_raw`]
//!   rescales some of them: [`FileScale::read_raw_unit`]).
//! - [`Scale::shift`]: how far a 16-bit container's values sit above the camera's, in bits.
//! - [`Scale::ceiling`]: the raw level where the frame clips, or `None`.
//!
//! **Unit.** An integer is read by its container: `1 / (2^bits - 1)` for 8, 16 and 32 bits. It is not the camera's depth:
//! 14-bit counts written into a 16-bit container are worth `1 / 65535` each. One exception: a 32-bit container whose
//! samples stay within 65535 (no more than 1 in 1000 of them above it, so no lone hot pixel decides) holds
//! counts, `1 / 65535` ([`Rule::Counts32`]). A FITS float, and an XISF float with no
//! `bounds`, is in the unit range or in counts by the frame's own values ([`float`], Athenaeum #48): `1 / S` for the rung
//! `S` found, so 1 for a 0-1 plane, `1 / 65535` for a plane in counts. An XISF float with `bounds="lo:hi"` is read by
//! them.
//!
//! **Shift and ceiling** come from the histogram of a raw integer frame of at most 16 bits. A frame that was combined from
//! others ([`Facts::combined`]), a float, a 32-bit container, a frame with fractional values (`BSCALE`) and a frame with
//! fewer than three distinct levels state neither.
//!
//! - Shift: the zero low bits all samples of a 16-bit container share, negative samples included, up to 8 (a camera that
//!   writes 12 bits shifted into 16 gives multiples of 16, so 4). [`file_gain`] reads `EGAIN` by it.
//! - Ceiling: the frame's maximum, when at least 3 pixels tie there and they outnumber all the pixels of the 16 steps
//!   below it. A clip is a pile-up: the levels just under it are nearly empty. A natural maximum is the end of a tail,
//!   where the levels below hold more pixels than the top one (a bias frame's maximum is often tied by several pixels).
//!   The smallest real tie seen over 146 raw lights of 23 cameras was 3.
//!
//! What the rules cannot tell: a frame whose clipped pixels are only one or two (no ceiling); a soft full well that
//! smears the clip over many levels (no ceiling); three equal peaks with nothing near them in a frame that never clipped
//! (read as its ceiling); a frame combined by a program that writes no such card (read as a raw frame).
//!
//! **Gain** (Athenaeum #54). One ADU of a shifted file is `1 / 2^shift` of one ADU of the sensor, and a header's `EGAIN`
//! (e- per ADU) counts the sensor's: the ZWO ASI SDK states `ElecPerADU` so, and N.I.N.A. writes it as it is while its ASI
//! camera states that the values are stretched to 16 bits. So the file's gain is `EGAIN / 2^shift` ([`file_gain`]).
//! Measured with photon transfer from flat pairs (Janesick) on an ASI294MM (12 and 14 bits) and an ASI183MM (12 bits):
//! within 14 %. The frame's own background is not asked: its single-frame estimate is off by up to 8x on short, flat
//! exposures, which would flip the reading from frame to frame. Limits: a writer that states the file's ADU on a shifted
//! file would be read `2^shift` too low; a file with no shift reads `EGAIN` as written, also where the writer states it
//! for a depth the file does not have (seen: one ASIAIR version on 16-bit cameras, 4x too high).
//!
//! Reference: Janesick, J. R. (2007). *Photon Transfer: DN → λ*. SPIE Press.
//!
//! A caller that decodes the file itself feeds an [`Accumulator`] block by block, in any order, from any number of
//! threads ([`Accumulator::merge`]); [`Scale::of_u16`] / [`Scale::of_f32`] take a whole frame; [`of_path`] takes a file.

pub mod float;

use std::path::Path;

use anyhow::{bail, Result};
use rayon::prelude::*;

use crate::{BayerPattern, FileFormat, ImageConverter, ImageHeader, PixelData};
use float::{FloatCounts, FloatFamily};

/// Pixels that must tie at the maximum for it to be a ceiling (the smallest tie of a clipped frame in the data).
const MIN_TIE: u64 = 3;
/// Steps below the maximum that the tied pixels must outnumber.
const PILE_UP_STEPS: usize = 16;
/// Samples each parallel piece of a slice form takes at least (a histogram per piece is 256 KB).
const PIECE: usize = 1 << 20;

/// How the samples are stored.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Encoding {
    /// Integer samples in a container of `bits` (8, 16 or 32), signed or unsigned.
    Integer { bits: u8 },
    /// Float samples; `bounds` as an XISF `<Image>` states them, `None` for FITS and for an XISF that states none.
    Float { bounds: Option<(f64, f64)> },
}

/// The header facts the record needs.
#[derive(Clone, Copy, Debug)]
pub struct Facts {
    pub encoding: Encoding,
    pub width: usize,
    pub height: usize,
    /// 1, or 3 for planar R, G, B.
    pub channels: usize,
    /// The mosaic of a one-channel frame in file row order, `XBAYROFF` / `YBAYROFF` folded in, as the readers report it.
    pub pattern: BayerPattern,
    /// The frame was combined from others (a master): it states no shift and no ceiling ([`Facts::header_says_combined`]).
    pub combined: bool,
}

impl Facts {
    /// The facts of a header read by [`ImageConverter::read_header`]; `bounds` is an XISF float's stated `bounds`
    /// (`ImageHeader` does not carry it).
    pub fn from_header(header: &ImageHeader, bounds: Option<(f64, f64)>) -> Result<Facts> {
        let encoding = match header.sample_type {
            "u8" => Encoding::Integer { bits: 8 },
            "u16" | "i16" => Encoding::Integer { bits: 16 },
            "u32" | "i32" => Encoding::Integer { bits: 32 },
            "f32" | "f64" => Encoding::Float { bounds },
            other => bail!("unknown sample type {other}"),
        };
        Ok(Facts {
            encoding,
            width: header.width,
            height: header.height,
            channels: header.channels,
            pattern: header.bayer_pattern,
            combined: Facts::header_says_combined(|key| header.get(key)),
        })
    }

    /// Whether the header cards name a combined frame: `NCOMBINE` or `STACKCNT` above 1, or "master" in `IMAGETYP` /
    /// `FRAME`. `card` gives a keyword's value.
    pub fn header_says_combined<'a>(card: impl Fn(&str) -> Option<&'a str>) -> bool {
        let many = |key| card(key).and_then(|v| v.trim().parse::<f64>().ok()).is_some_and(|n| n > 1.0);
        let master = |key| card(key).is_some_and(|v| v.to_ascii_lowercase().contains("master"));
        many("NCOMBINE") || many("STACKCNT") || master("IMAGETYP") || master("FRAME")
    }
}

/// Which rule decided a unit.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Rule {
    /// The integer container.
    Integer { bits: u8 },
    /// A 32-bit integer container that holds 16-bit counts.
    Counts32,
    /// A float plane in the unit range, at the rung `full_scale` (1, or 2, ... on a pedestal).
    FloatUnitRange { full_scale: f64 },
    /// A float plane in counts, at the rung `full_scale` (65535, or 131071, ... beyond it).
    FloatCounts { full_scale: f64 },
    /// An XISF float's stated `bounds`.
    Bounds { lo: f64, hi: f64 },
}

/// The value of one sample: `value = (sample - zero) * per_sample`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Unit {
    pub per_sample: f64,
    /// The sample that stands for 0: an XISF's lower bound, else 0.
    pub zero: f64,
    pub rule: Rule,
}

/// Why a unit cannot be told.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Untold {
    /// A float frame with no finite sample to read its scale from.
    NoFiniteSample,
    /// XISF `bounds` that are not two finite numbers with `lo < hi`.
    BadBounds { lo: f64, hi: f64 },
    /// An integer container that is not 8, 16 or 32 bits.
    UnsupportedBits(u8),
}

impl std::fmt::Display for Untold {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Untold::NoFiniteSample => write!(f, "the frame has no finite pixel to read its scale from"),
            Untold::BadBounds { lo, hi } => write!(f, "the XISF bounds {lo}:{hi} are not a range"),
            Untold::UnsupportedBits(bits) => write!(f, "{bits}-bit integers are not supported"),
        }
    }
}

impl std::error::Error for Untold {}

/// The scale record of a frame.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Scale {
    pub unit: Result<Unit, Untold>,
    /// The bits a 16-bit container's values sit above the camera's (multiples of `2^shift`); 0 when not shifted or not told.
    pub shift: u8,
    /// The raw level (a sample value) where the frame clips.
    pub ceiling: Option<u16>,
}

impl Scale {
    /// The record of a whole frame of `u16` samples.
    pub fn of_u16(facts: Facts, samples: &[u16]) -> Scale {
        whole(facts, samples, Accumulator::push_u16)
    }

    /// The record of a whole frame of `f32` samples (physical values; integers decoded to `f32` count as integers).
    pub fn of_f32(facts: Facts, samples: &[f32]) -> Scale {
        whole(facts, samples, Accumulator::push_f32)
    }
}

fn whole<T: Sync>(facts: Facts, samples: &[T], push: impl Fn(&mut Accumulator, usize, &[T]) + Sync) -> Scale {
    let piece = (samples.len() / rayon::current_num_threads().max(1)).max(PIECE);
    samples
        .par_chunks(piece)
        .enumerate()
        .map(|(k, block)| {
            let mut acc = Accumulator::new(facts);
            push(&mut acc, k * piece, block);
            acc
        })
        .reduce_with(|mut a, b| {
            a.merge(&b);
            a
        })
        .unwrap_or_else(|| Accumulator::new(facts))
        .finish()
}

/// The record built block by block. Each block names the index of its first sample in the frame (row-major, plane after
/// plane), so blocks may come in any order and from several accumulators.
#[derive(Clone)]
pub struct Accumulator {
    facts: Facts,
    /// One count per level of an 8- or 16-bit integer frame; empty otherwise.
    levels: Vec<u32>,
    /// An integer frame holds a value that is no level (a `BSCALE` that makes fractions).
    fractional: bool,
    /// The bits set in any negative integer sample, for the shift.
    negative_bits: u16,
    float: FloatCounts,
    /// The samples of a 32-bit integer frame, and those above 65535.
    samples32: u64,
    above_u16: u64,
}

impl Accumulator {
    pub fn new(facts: Facts) -> Accumulator {
        let levels = match facts.encoding {
            Encoding::Integer { bits: 8 | 16 } => vec![0; 1 << 16],
            _ => Vec::new(),
        };
        Accumulator { facts, levels, fractional: false, negative_bits: 0, float: FloatCounts::default(), samples32: 0, above_u16: 0 }
    }

    /// Whether [`Accumulator::finish`] needs the samples: a float with `bounds` is told by the header alone.
    pub fn needs_samples(facts: &Facts) -> bool {
        matches!(facts.encoding, Encoding::Integer { bits: 8 | 16 | 32 } | Encoding::Float { bounds: None })
    }

    pub fn push_u16(&mut self, first: usize, block: &[u16]) {
        match self.facts.encoding {
            Encoding::Integer { .. } => {
                if !self.levels.is_empty() {
                    for &v in block {
                        self.levels[usize::from(v)] += 1;
                    }
                }
            }
            Encoding::Float { .. } => {
                let f = &self.facts;
                float::measured_samples(f.width, f.height, f.channels, f.pattern, first, block, |v| {
                    self.float.add(f32::from(v))
                });
            }
        }
    }

    pub fn push_f32(&mut self, first: usize, block: &[f32]) {
        match self.facts.encoding {
            Encoding::Integer { bits } => {
                if bits == 32 {
                    self.samples32 += block.len() as u64;
                    self.above_u16 += block.iter().filter(|&&v| v > 65535.0).count() as u64;
                }
                if self.levels.is_empty() {
                    return;
                }
                for &v in block {
                    // a negative value (signed data) is no level: it is read for the shift alone
                    if v >= 0.0 && v <= 65535.0 && v.fract() == 0.0 {
                        self.levels[v as usize] += 1;
                    } else if v < 0.0 && v.fract() == 0.0 {
                        self.negative_bits |= v as i32 as u16;
                    } else if v > 0.0 {
                        self.fractional = true;
                    }
                }
            }
            Encoding::Float { .. } => {
                let f = &self.facts;
                float::measured_samples(f.width, f.height, f.channels, f.pattern, first, block, |v| self.float.add(v));
            }
        }
    }

    /// Take in what `other`, made from the same facts, has counted.
    pub fn merge(&mut self, other: &Accumulator) {
        for (a, b) in self.levels.iter_mut().zip(&other.levels) {
            *a += b;
        }
        self.fractional |= other.fractional;
        self.negative_bits |= other.negative_bits;
        self.float.merge(&other.float);
        self.samples32 += other.samples32;
        self.above_u16 += other.above_u16;
    }

    pub fn finish(&self) -> Scale {
        let unit = |per_sample: f64, rule: Rule| Ok(Unit { per_sample, zero: 0.0, rule });
        match self.facts.encoding {
            Encoding::Integer { bits } => {
                let counts = bits == 32
                    && self.samples32 > 0
                    && self.above_u16 as f64 <= float::BEYOND_SHARE * self.samples32 as f64;
                let unit = match bits {
                    32 if counts => unit(1.0 / 65535.0, Rule::Counts32),
                    8 | 16 | 32 => unit(1.0 / ((1u64 << bits) - 1) as f64, Rule::Integer { bits }),
                    _ => Err(Untold::UnsupportedBits(bits)),
                };
                let (shift, ceiling) = if self.facts.combined || self.fractional || self.levels.is_empty() {
                    (0, None)
                } else {
                    shift_and_ceiling(&self.levels, self.negative_bits, bits)
                };
                Scale { unit, shift, ceiling }
            }
            Encoding::Float { bounds: Some((lo, hi)) } => {
                let unit = if lo.is_finite() && hi.is_finite() && lo < hi {
                    Ok(Unit { per_sample: 1.0 / (hi - lo), zero: lo, rule: Rule::Bounds { lo, hi } })
                } else {
                    Err(Untold::BadBounds { lo, hi })
                };
                Scale { unit, shift: 0, ceiling: None }
            }
            Encoding::Float { bounds: None } => {
                let unit = if self.float.present() == 0 {
                    Err(Untold::NoFiniteSample)
                } else {
                    let found = self.float.scale();
                    let full_scale = found.full_scale;
                    let rule = match found.family {
                        FloatFamily::Unit => Rule::FloatUnitRange { full_scale },
                        FloatFamily::Adu => Rule::FloatCounts { full_scale },
                    };
                    unit(1.0 / full_scale, rule)
                };
                Scale { unit, shift: 0, ceiling: None }
            }
        }
    }
}

/// The offset a FITS file's samples are read with: its `BZERO` card (`stated`; `None` when there is none, read as 0),
/// except that BITPIX 16 data under a card that states 0 (with `BSCALE` 1) is stored less 32768, so 32768 (some writers
/// state 0 over offset data; Athenaeum issue #70). Without a card the signed samples are as written, by the FITS
/// standard. The one place that decides it: every reader of FITS pixels asks here, and no pixel is counted.
pub fn fits_bzero(bitpix: i32, stated: Option<f64>, bscale: f64) -> f64 {
    match stated {
        Some(zero) if bitpix == 16 && zero == 0.0 && bscale == 1.0 => 32768.0,
        _ => stated.unwrap_or(0.0),
    }
}

/// A header's `EGAIN` (e- per sensor ADU) as e- per ADU of the file, whose values sit `shift` bits above the sensor's
/// ([`Scale::shift`]; see the module doc). No camera is 15 bits deep, so values that are merely all even (`shift` 1) say
/// nothing about one and the gain is read as written.
pub fn file_gain(egain: f64, shift: u8) -> f64 {
    if shift < 2 {
        egain
    } else {
        egain / f64::from(shift).exp2()
    }
}

/// The shift and the ceiling of the level counts of an integer frame in a container of `bits` (see the module doc);
/// `negative_bits` are the bits set in any negative sample.
fn shift_and_ceiling(levels: &[u32], negative_bits: u16, bits: u8) -> (u8, Option<u16>) {
    let mut present = (0..levels.len()).rev().filter(|&v| levels[v] > 0);
    // two levels under the maximum: a constant or two-valued frame says nothing
    let (Some(max), Some(_), Some(_)) = (present.next(), present.next(), present.next()) else {
        return (0, None);
    };
    let set_bits = levels.iter().enumerate().filter(|(_, &n)| n > 0).fold(0, |all, (v, _)| all | v);
    let zeros = (set_bits | usize::from(negative_bits)).trailing_zeros() as u8;
    let ties = u64::from(levels[max]);
    let below: u64 = levels[max.saturating_sub(PILE_UP_STEPS << zeros)..max].iter().map(|&n| u64::from(n)).sum();
    let ceiling = (ties >= MIN_TIE && ties > below).then_some(max as u16);
    let shift = if bits == 16 && zeros <= 8 { zeros } else { 0 };
    (shift, ceiling)
}

/// About so many samples are read for a plane's scatter.
const SCATTER_SAMPLES: usize = 65536;

/// The 95th percentile of the distance of a plane's samples from their median, over every `stride`-th finite sample, the
/// stride odd so that a mosaic's four colors are all read; 0 for a plane with none.
fn scatter(data: &[f32]) -> f64 {
    let stride = (data.len() / SCATTER_SAMPLES) | 1;
    let mut v: Vec<f32> = data.iter().copied().step_by(stride).filter(|x| x.is_finite()).collect();
    if v.is_empty() {
        return 0.0;
    }
    let mid = v.len() / 2;
    let median = *v.select_nth_unstable_by(mid, f32::total_cmp).1;
    v.iter_mut().for_each(|x| *x = (*x - median).abs());
    let k = (v.len() - 1) * 95 / 100;
    f64::from(*v.select_nth_unstable_by(k, f32::total_cmp).1)
}

/// Whether a float dark or bias that states no scale, and that the pixel rule reads as the unit range
/// ([`Rule::FloatUnitRange`]), is in fact in 16-bit counts. A master whose bias was subtracted stands near zero, where
/// its values cannot tell the two. It is read as the unit range unless it would then scatter more than the frame it is
/// subtracted from (for a flat's dark or bias, the flat), which carries the master's own noise and more. `None` when that
/// frame has no scatter (its noise is under one step) and the master has some: nothing tells the two apart. `master_full`
/// and `light_full` are the samples that stand for 1.0 in each plane.
pub fn near_zero_master_is_counts(master: &[f32], master_full: f64, light: &[f32], light_full: f64) -> Option<bool> {
    let (master, light) = (scatter(master) / master_full, scatter(light) / light_full);
    (light > 0.0 || master == 0.0).then_some(master > light)
}

/// [`of_path`]'s result.
#[derive(Clone, Copy, Debug)]
pub struct FileScale {
    pub scale: Scale,
    pub facts: Facts,
    /// What one sample **as [`ImageConverter::read_raw`] returns it** is worth (that reader brings every XISF into the
    /// 16-bit range, `bounds` applied, and an 8-bit FITS x 256): `value = sample * read_raw_unit`. `None` when the unit
    /// cannot be told.
    pub read_raw_unit: Option<f64>,
}

/// The record of the file at `path`. The pixels are decoded only when the header does not settle it.
pub fn of_path(path: &Path) -> Result<FileScale> {
    of_path_inner(path).map_err(|e| {
        tracing::error!(path = %path.display(), error = %format!("{e:#}"), "frame scale read failed");
        e
    })
}

fn of_path_inner(path: &Path) -> Result<FileScale> {
    let at = |e: anyhow::Error| anyhow::anyhow!("{}: {e:#}", path.display());
    let header = ImageConverter::read_header(path).map_err(at)?;
    let xisf = header.format == FileFormat::Xisf;
    let float = matches!(header.sample_type, "f32" | "f64");
    let bounds = if xisf && float { crate::formats::xisf::read_xisf_bounds(path).map_err(at)? } else { None };
    let facts = Facts::from_header(&header, bounds)?;
    let mut acc = Accumulator::new(facts);
    if Accumulator::needs_samples(&facts) {
        let (_, pixels) = if xisf {
            crate::formats::xisf::read_xisf_file_adu(path).map_err(at)?
        } else {
            ImageConverter::read_raw(path).map_err(at)?
        };
        match pixels {
            // an 8-bit FITS arrives x 256
            PixelData::Uint16(v) if header.sample_type == "u8" => {
                acc.push_u16(0, &v.iter().map(|&x| x >> 8).collect::<Vec<_>>())
            }
            PixelData::Uint16(v) => acc.push_u16(0, &v),
            // an XISF float arrives x 65535
            PixelData::Float32(mut v) => {
                if xisf && float {
                    v.iter_mut().for_each(|x| *x /= 65535.0);
                }
                acc.push_f32(0, &v)
            }
        }
    }
    let scale = acc.finish();
    // that reader shifts a UInt32 XISF down by 16 bits: counts in it are gone, so it has no unit
    let lost = xisf && scale.unit.is_ok_and(|u| u.rule == Rule::Counts32);
    let read_raw_unit = scale.unit.ok().filter(|_| !lost).map(|u| match (xisf, facts.encoding) {
        (true, Encoding::Float { bounds: None }) => u.per_sample / 65535.0,
        (true, _) => 1.0 / 65535.0,
        (false, Encoding::Integer { bits: 8 }) => u.per_sample / 256.0,
        (false, _) => u.per_sample,
    });
    tracing::debug!(path = %path.display(), unit = ?scale.unit, shift = scale.shift, ceiling = ?scale.ceiling, "frame scale");
    Ok(FileScale { scale, facts, read_raw_unit })
}

#[cfg(test)]
mod tests;
