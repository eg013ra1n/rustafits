use std::fs::File;
use std::io::{BufReader, Read, Seek, SeekFrom};
use std::path::Path;

use anyhow::{bail, Context, Result};
use base64::Engine;
use quick_xml::events::Event;
use quick_xml::reader::Reader;
use rayon::prelude::*;

use crate::types::{BayerPattern, DataType, FileFormat, HeaderKeyword, ImageHeader, ImageMetadata, PixelData};

const XISF_SIGNATURE: &[u8; 8] = b"XISF0100";

#[derive(Debug, Clone, Copy, PartialEq)]
enum XisfCompression {
    None,
    Zlib,
    Lz4,
    Lz4hc,
    Zstd,
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum XisfSampleFormat {
    Uint8,
    Uint16,
    Uint32,
    Float32,
    Float64,
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum XisfLocation {
    Attachment,
    /// In the image's `<Data>` element.
    Embedded,
    /// In the image's own text.
    Inline(XisfEncoding),
}

/// How a data block inside the XML header is written as text.
#[derive(Debug, Clone, Copy, PartialEq)]
enum XisfEncoding {
    Base64,
    Hex,
}

/// XISF 1.0 §7.2.2 allows a sample's stored byte order to be declared per
/// `<Image>` via `byteOrder="big"|"little"`; absent, it defaults to little.
#[derive(Debug, Clone, Copy, PartialEq)]
enum XisfByteOrder {
    Little,
    Big,
}

#[derive(Debug, Clone)]
struct XisfImageInfo {
    width: usize,
    height: usize,
    channels: usize,
    sample_format: XisfSampleFormat,
    is_planar: bool,
    location: XisfLocation,
    attachment_pos: u64,
    block_size: u64,
    compression: XisfCompression,
    uncompressed_size: usize,
    /// `subblocks`: the compressed and the uncompressed size of each stream of the block; empty for a block of one.
    subblocks: Vec<(usize, usize)>,
    byte_shuffled: bool,
    shuffle_item_size: usize,
    bayer_pattern: BayerPattern,
    flip_vertical: bool,
    byte_order: XisfByteOrder,
    /// XISF 1.0 §7.2.2's `bounds` attribute on `<Image>` (float sample
    /// formats only): `None` when the file states none, `Some(None)` when it
    /// does not parse. The pixel reader takes `0:1` for both.
    bounds: Option<Option<(f64, f64)>>,
    /// The data block's text, for an image that holds it in the header.
    text: Option<(XisfEncoding, String)>,
}

impl XisfEncoding {
    fn parse(s: &str) -> Result<Self> {
        match s.trim().to_ascii_lowercase().as_str() {
            "base64" => Ok(XisfEncoding::Base64),
            "hex" => Ok(XisfEncoding::Hex),
            _ => bail!("Unknown XISF data encoding: {s}"),
        }
    }

    fn decode(self, text: &str) -> Result<Vec<u8>> {
        let text: Vec<u8> = text.bytes().filter(|b| !b.is_ascii_whitespace()).collect();
        match self {
            XisfEncoding::Base64 => {
                base64::engine::general_purpose::STANDARD.decode(text).context("Base64 decode failed")
            }
            XisfEncoding::Hex => {
                let digit = |b: u8| char::from(b).to_digit(16).map(|d| d as u8);
                let pairs = text.chunks(2).map(|pair| match *pair {
                    [high, low] => Some(digit(high)? << 4 | digit(low)?),
                    _ => None,
                });
                pairs.collect::<Option<_>>().context("Hexadecimal decode failed")
            }
        }
    }
}

impl XisfSampleFormat {
    fn bytes(self) -> usize {
        match self {
            XisfSampleFormat::Uint8 => 1,
            XisfSampleFormat::Uint16 => 2,
            XisfSampleFormat::Uint32 | XisfSampleFormat::Float32 => 4,
            XisfSampleFormat::Float64 => 8,
        }
    }
}

fn parse_sample_format(s: &str) -> Result<XisfSampleFormat> {
    Ok(match s {
        "UInt8" => XisfSampleFormat::Uint8,
        "UInt16" => XisfSampleFormat::Uint16,
        "UInt32" => XisfSampleFormat::Uint32,
        "Float32" => XisfSampleFormat::Float32,
        "Float64" => XisfSampleFormat::Float64,
        _ => bail!("{s} XISF samples are not supported: expected UInt8, UInt16, UInt32, Float32 or Float64"),
    })
}

fn parse_geometry(s: &str) -> Result<(usize, usize, usize)> {
    let parts: Vec<&str> = s.split(':').collect();
    if parts.len() < 2 {
        bail!("Invalid geometry format: {}", s);
    }
    let width: usize = parts[0].parse().context("Invalid width")?;
    let height: usize = parts[1].parse().context("Invalid height")?;
    let channels: usize = if parts.len() >= 3 {
        parts[2].parse().context("Invalid channels")?
    } else {
        1
    };
    Ok((width, height, channels))
}

/// `bounds="lo:hi"` (XISF 1.0 §7.2.2) — the value range the stored float
/// samples represent: two numbers, spaces around them allowed; `None` for
/// anything else. The pixel reader and the scale record both read it here.
fn parse_bounds(s: &str) -> Option<(f64, f64)> {
    let (lo, hi) = s.split_once(':')?;
    Some((lo.trim().parse().ok()?, hi.trim().parse().ok()?))
}

/// The `bounds` of the image [`read_xisf_image`] would read, as the file states them: `None` when it states none, NaN
/// when they do not parse (the pixel reader falls back to `0:1`; the scale record refuses).
pub(crate) fn read_xisf_bounds(path: &Path) -> Result<Option<(f64, f64)>> {
    let file = File::open(path).context("Failed to open XISF file")?;
    let xml = read_xml_header(&mut BufReader::new(file))?;
    let info = parse_xisf_xml(&xml, Some(path))?;
    Ok(info.bounds.map(|bounds| bounds.unwrap_or((f64::NAN, f64::NAN))))
}

fn parse_location(s: &str) -> Result<(XisfLocation, u64, u64)> {
    if s.starts_with("attachment:") {
        let rest = &s[11..];
        let parts: Vec<&str> = rest.split(':').collect();
        if parts.len() < 2 {
            bail!("Invalid attachment location: {}", s);
        }
        let pos: u64 = parts[0].parse().context("Invalid attachment position")?;
        let size: u64 = parts[1].parse().context("Invalid attachment size")?;
        Ok((XisfLocation::Attachment, pos, size))
    } else if s == "embedded" {
        Ok((XisfLocation::Embedded, 0, 0))
    } else if let Some(encoding) = s.strip_prefix("inline:") {
        Ok((XisfLocation::Inline(XisfEncoding::parse(encoding)?), 0, 0))
    } else {
        bail!("Unsupported XISF location: {}", s);
    }
}

fn parse_compression(s: &str) -> Result<(XisfCompression, usize, bool, usize)> {
    let parts: Vec<&str> = s.split(':').collect();
    if parts.len() < 2 {
        bail!("Invalid compression format: {}", s);
    }

    let codec_str = parts[0];
    let (codec_name, byte_shuffled) = if let Some(stripped) = codec_str.strip_suffix("+sh") {
        (stripped, true)
    } else {
        (codec_str, false)
    };

    let compression = match codec_name.to_ascii_lowercase().as_str() {
        "zlib" => XisfCompression::Zlib,
        "lz4" => XisfCompression::Lz4,
        "lz4hc" | "lz4+hc" => XisfCompression::Lz4hc,
        "zstd" => XisfCompression::Zstd,
        _ => bail!("Unknown compression codec: {}", codec_name),
    };

    let uncompressed_size: usize = parts[1].parse().context("Invalid uncompressed size")?;
    let shuffle_item_size: usize = if parts.len() >= 3 {
        parts[2].parse().unwrap_or(1)
    } else {
        1
    };

    Ok((compression, uncompressed_size, byte_shuffled, shuffle_item_size))
}

/// `subblocks="compressed,uncompressed:..."` (XISF 1.0, compression subblocks).
fn parse_subblocks(s: &str) -> Result<Vec<(usize, usize)>> {
    s.split(':')
        .map(|sizes| {
            let (compressed, uncompressed) = sizes.split_once(',')?;
            Some((compressed.trim().parse().ok()?, uncompressed.trim().parse().ok()?))
        })
        .collect::<Option<_>>()
        .with_context(|| format!("Invalid compression subblocks: {s}"))
}

fn default_image_info() -> XisfImageInfo {
    XisfImageInfo {
        width: 0,
        height: 0,
        channels: 1,
        sample_format: XisfSampleFormat::Float32,
        is_planar: true,
        location: XisfLocation::Attachment,
        attachment_pos: 0,
        block_size: 0,
        compression: XisfCompression::None,
        uncompressed_size: 0,
        subblocks: Vec::new(),
        byte_shuffled: false,
        shuffle_item_size: 1,
        bayer_pattern: BayerPattern::None,
        flip_vertical: false,
        byte_order: XisfByteOrder::Little,
        bounds: None,
        text: None,
    }
}

/// Parse one `<Image>` element's attributes into a fresh `XisfImageInfo`.
fn parse_image_attrs(e: &quick_xml::events::BytesStart) -> Result<XisfImageInfo> {
    let mut info = default_image_info();
    let mut sample_format = None;
    for attr in e.attributes().flatten() {
        let key = std::str::from_utf8(attr.key.as_ref()).unwrap_or("");
        // XISF headers are XML 1.0; 1.0 and 1.1 normalization differ
        // only for \x85/\x2028, which cannot appear in these values.
        let val = attr
            .normalized_value(quick_xml::XmlVersion::Implicit1_0)
            .unwrap_or_default();

        match key {
            "geometry" => {
                let (w, h, c) = parse_geometry(&val)?;
                info.width = w;
                info.height = h;
                info.channels = c;
            }
            "sampleFormat" => {
                // another format's bytes must not be read as floats
                sample_format = Some(parse_sample_format(&val)?);
            }
            "pixelStorage" => {
                info.is_planar = val.eq_ignore_ascii_case("planar");
            }
            "location" => {
                let (loc, pos, size) = parse_location(&val)?;
                info.location = loc;
                info.attachment_pos = pos;
                info.block_size = size;
            }
            "compression" => {
                let (comp, uncomp_size, shuffled, item_size) = parse_compression(&val)?;
                info.compression = comp;
                info.uncompressed_size = uncomp_size;
                info.byte_shuffled = shuffled;
                info.shuffle_item_size = item_size;
            }
            "subblocks" => {
                info.subblocks = parse_subblocks(&val)?;
            }
            "byteOrder" => {
                info.byte_order = if val.eq_ignore_ascii_case("big") {
                    XisfByteOrder::Big
                } else {
                    XisfByteOrder::Little
                };
            }
            "bounds" => {
                info.bounds = Some(parse_bounds(&val));
            }
            _ => {}
        }
    }
    info.sample_format = sample_format.context("The XISF image states no sampleFormat")?;
    // the block and the decoded planes (4 bytes a sample) must both have a size
    let sample = info.sample_format.bytes().max(4);
    let size = [info.height, info.channels, sample].iter().try_fold(info.width, |n, &m| n.checked_mul(m));
    if size.is_none_or(|n| n > isize::MAX as usize) {
        bail!("XISF image dimensions {}x{}x{} are too large", info.width, info.height, info.channels);
    }
    Ok(info)
}

/// Read only the selected Image's own text and direct children: its Bayer
/// pattern, and the data block a header can hold. A pattern in an object
/// name, a comment, a thumbnail or another Image does not describe its pixels.
///
/// PixInsight's property of the mosaic an image came from is the last resort, and only for one channel that PixInsight
/// did not interpolate: a debayered image keeps it, and so does a channel split off one.
fn read_image_content(reader: &mut Reader<&[u8]>, image: &mut XisfImageInfo) -> Result<()> {
    let channels = image.channels;
    let mut inline = String::new();
    let mut bayerpat = None;
    let mut cfa = None;
    let mut source = None;
    let mut interpolated = false;
    loop {
        let event = reader.read_event()?;
        match &event {
            Event::Start(e) | Event::Empty(e) => {
                match e.local_name().as_ref() {
                    b"FITSKeyword" if xisf_attr(e, b"name").as_deref() == Some("BAYERPAT") => {
                        bayerpat = xisf_attr(e, b"value");
                    }
                    b"ColorFilterArray" => cfa = xisf_attr(e, b"pattern"),
                    b"Data" if image.location == XisfLocation::Embedded && matches!(event, Event::Start(_)) => {
                        let encoding = xisf_attr(e, b"encoding").map_or(Ok(XisfEncoding::Base64), |s| XisfEncoding::parse(&s))?;
                        image.text = Some((encoding, reader.read_text(e.name())?.xml10_content()?.into_owned()));
                        continue;
                    }
                    b"Property" if xisf_attr(e, b"id").as_deref() == Some("PCL:CFASourceInterpolation") => interpolated = true,
                    b"Property" if channels == 1 && xisf_attr(e, b"id").as_deref() == Some("PCL:CFASourcePattern") => {
                        source = xisf_attr(e, b"value");
                        if source.is_none() && matches!(event, Event::Start(_)) {
                            source = Some(reader.read_text(e.name())?.xml10_content()?.into_owned());
                            continue;
                        }
                    }
                    _ => {}
                }
                if matches!(event, Event::Start(_)) {
                    reader.read_to_end(e.name())?;
                }
            }
            Event::Text(text) if matches!(image.location, XisfLocation::Inline(_)) => inline.push_str(&text.xml10_content()?),
            Event::End(_) | Event::Eof => break,
            _ => {}
        }
    }
    if let XisfLocation::Inline(encoding) = image.location {
        image.text = Some((encoding, inline));
    }

    // As in header::FrameFacts, the last BAYERPAT wins unless it is blank.
    let value = bayerpat.as_deref().unwrap_or_default().trim();
    let value = value.strip_prefix('\'').and_then(|s| s.strip_suffix('\'')).unwrap_or(value).trim();
    let pattern = [Some(value), cfa.as_deref(), source.as_deref().filter(|_| !interpolated)]
        .into_iter()
        .flatten()
        .map(str::trim)
        .find(|pattern| !pattern.is_empty())
        .unwrap_or_default();
    image.bayer_pattern = match pattern.to_ascii_uppercase().as_str() {
        "RGGB" => BayerPattern::Rggb,
        "BGGR" => BayerPattern::Bggr,
        "GBRG" => BayerPattern::Gbrg,
        "GRBG" => BayerPattern::Grbg,
        _ => BayerPattern::None,
    };
    Ok(())
}

fn parse_xisf_xml(xml: &str, path: Option<&Path>) -> Result<XisfImageInfo> {
    let mut info: Option<XisfImageInfo> = None;

    let mut reader = Reader::from_str(xml);
    // Permissive dangling-`&` retained deliberately (0.36-era behavior; XISF
    // headers are machine-written but a malformed one should still render —
    // cycle decision 2026-07-29).
    reader.config_mut().allow_dangling_amp = true;

    // A header can carry more than one `<Image>` element — a thumbnail
    // before the real image, or (real-world master files written by the
    // external tool) a full-size weight map AFTER the actual pixel data,
    // same geometry. Scan every `<Image>` and keep the one with the
    // largest `width * height * channels`; a tie keeps whichever was seen
    // FIRST (not last) — a same-size weight map always follows the real
    // data in the files this reader has to handle, so "last wins" would
    // silently swap the light data for its own weight map on every
    // drizzled/integration master.
    // A candidate `<Image>` element can itself fail to parse (an
    // unsupported `location` scheme, an unknown compression codec, …) —
    // that must not fail the WHOLE header read when another `<Image>`
    // element is fine; skip it and remember the first error only in case
    // nothing usable turns up at all.
    let mut first_err: Option<anyhow::Error> = None;
    loop {
        let event = reader.read_event().map_err(|e| anyhow::anyhow!("XML parse error: {e}"))?;
        match &event {
            Event::Empty(e) | Event::Start(e) if e.local_name().as_ref() == b"Image" => {
                let mut candidate = match parse_image_attrs(e) {
                    Ok(c) => c,
                    Err(err) => {
                        first_err.get_or_insert(err);
                        continue;
                    }
                };
                let candidate_size = candidate.width * candidate.height * candidate.channels;
                let keep = match &info {
                    None => true,
                    Some(current) => {
                        candidate_size > current.width * current.height * current.channels
                    }
                };
                if keep {
                    if matches!(event, Event::Start(_)) {
                        read_image_content(&mut reader, &mut candidate)?;
                    }
                    info = Some(candidate);
                }
            }
            Event::Eof => break,
            _ => {}
        }
    }

    let mut info = match info {
        Some(info) => info,
        None => match first_err {
            Some(err) => return Err(err),
            None => bail!("No <Image> element found in XISF header"),
        },
    };

    if info.width == 0 || info.height == 0 || info.channels == 0 {
        bail!("Invalid XISF image dimensions");
    }

    // If no compression, compute expected size
    if info.compression == XisfCompression::None {
        info.uncompressed_size = info.width * info.height * info.channels * info.sample_format.bytes();
    }

    // Fold the offsets in so the pattern
    // addresses pixel (0, 0) of the stored frame — as `formats::fits` does. A
    // file without a pattern has nothing to shift and skips the keyword pass.
    if info.bayer_pattern != BayerPattern::None {
        let (odd_x, odd_y) = odd_bayer_offsets(xml, path);
        info.bayer_pattern = super::shift_bayer_pattern(info.bayer_pattern, odd_x, odd_y);
    }

    Ok(info)
}

/// Whether the XISF header `xml` has an odd `XBAYROFF` and an odd `YBAYROFF`.
///
/// The offsets are read as the catalog's `frames.xbayroff` / `ybayroff` columns are (`header`, the scanner's
/// `parse_offset`): the `<FITSKeyword>` element whose name is the key as written, the last element of a name winning,
/// its value verbatim read as an integer (an `i64`, else a number with its fraction cut; `0.6` is 0). Absent or
/// unreadable is 0. A header that cannot be read as XML for its keywords reads as no offsets, with a warning that
/// names the file (`path`, when the header came from one).
///
/// The FITS reader reads its offsets by the same module (`FitsHeader::get_i32` on the key as written, the first card
/// winning), so the render, the Analysis and the catalog agree on what a file's offsets are.
fn odd_bayer_offsets(xml: &str, path: Option<&Path>) -> (bool, bool) {
    let (x, y) = crate::header::xisf_bayer_offsets(xml, path);
    let odd = |v: Option<i64>| v.unwrap_or(0).rem_euclid(2) == 1;
    (odd(x), odd(y))
}

fn unshuffle_bytes(data: &mut [u8], item_size: usize) {
    if item_size <= 1 || data.is_empty() {
        return;
    }

    let num_items = data.len() / item_size;
    if num_items == 0 {
        return;
    }

    let temp = data.to_vec();

    for i in 0..num_items {
        for b in 0..item_size {
            data[i * item_size + b] = temp[b * num_items + i];
        }
    }
}

/// One stream, which must give `uncompressed_size` bytes. No stream gives more than its codec's largest expansion, so a
/// larger size is refused before memory is taken for it: 1032 times for deflate (258 bytes from 2 bits, RFC 1951), 255 for
/// LZ4 (a length byte), 32768 for Zstandard (a 128 KiB block from 4 bytes, RFC 8878).
fn decompress_block(compressed: &[u8], uncompressed_size: usize, codec: XisfCompression) -> Result<Vec<u8>> {
    let expansion = match codec {
        XisfCompression::None => 1,
        XisfCompression::Zlib => 1032,
        XisfCompression::Lz4 | XisfCompression::Lz4hc => 255,
        XisfCompression::Zstd => 32768,
    };
    if uncompressed_size > compressed.len().saturating_mul(expansion) {
        bail!("{} compressed bytes cannot hold the {uncompressed_size} bytes the header declares", compressed.len());
    }
    match codec {
        XisfCompression::None => Ok(compressed.to_vec()),
        XisfCompression::Zlib => {
            let mut decompressor = flate2::Decompress::new(true);
            let mut output = vec![0u8; uncompressed_size];
            let status = decompressor
                .decompress(compressed, &mut output, flate2::FlushDecompress::Finish)
                .context("zlib decompression failed")?;
            let mut written = decompressor.total_out();
            if status != flate2::Status::StreamEnd {
                // Try raw deflate (no zlib header)
                let mut decompressor = flate2::Decompress::new(false);
                decompressor
                    .decompress(compressed, &mut output, flate2::FlushDecompress::Finish)
                    .context("zlib decompression failed (raw)")?;
                written = decompressor.total_out();
            }
            if written != uncompressed_size as u64 {
                bail!("zlib decompression size mismatch: got {written} bytes, header declares {uncompressed_size}");
            }
            Ok(output)
        }
        XisfCompression::Lz4 | XisfCompression::Lz4hc => {
            // `lz4_flex::decompress` (the crate-root re-export) is deprecated and
            // gated behind `alloc`, which this crate does not enable. Decompress
            // into a buffer of the size the header declares instead — that size is
            // authoritative for XISF, so a short read means a corrupt block.
            let mut output = vec![0u8; uncompressed_size];
            let written = lz4_flex::block::decompress_into(compressed, &mut output)
                .map_err(|e| anyhow::anyhow!("LZ4 decompression failed: {}", e))?;
            if written != uncompressed_size {
                bail!(
                    "LZ4 decompression size mismatch: got {} bytes, header declares {}",
                    written,
                    uncompressed_size
                );
            }
            Ok(output)
        }
        XisfCompression::Zstd => {
            // Must be `StreamingDecoder`, not a bare `FrameDecoder`: the latter's
            // `Read` impl only drains an already-decoded internal buffer and never
            // pulls from the source, so reading it yields 0 bytes and leaves the
            // output zero-filled — a silently black image. `StreamingDecoder` owns
            // the source and drives block decoding on each read.
            let mut output = vec![0u8; uncompressed_size];
            let mut decoder = ruzstd::decoding::StreamingDecoder::new(compressed)
                .map_err(|e| anyhow::anyhow!("zstd decoder init failed: {}", e))?;
            let mut cursor = std::io::Cursor::new(&mut output[..]);
            let written = std::io::copy(&mut decoder, &mut cursor)
                .context("zstd decompression failed")? as usize;
            if written != uncompressed_size {
                bail!(
                    "zstd decompression size mismatch: got {} bytes, header declares {}",
                    written,
                    uncompressed_size
                );
            }
            Ok(output)
        }
    }
}

/// The streams of a block in subblocks, one after the other.
fn decompress_subblocks(mut compressed: &[u8], info: &XisfImageInfo) -> Result<Vec<u8>> {
    let mut output = Vec::new();
    for &(size, uncompressed_size) in &info.subblocks {
        let (subblock, rest) = compressed.split_at_checked(size).context("XISF subblocks are longer than their block")?;
        output.extend(decompress_block(subblock, uncompressed_size, info.compression)?);
        compressed = rest;
    }
    if output.len() != info.uncompressed_size {
        bail!("XISF subblocks give {} bytes, header declares {}", output.len(), info.uncompressed_size);
    }
    Ok(output)
}

/// Normalizes a stored float sample against `bounds="lo:hi"` (XISF 1.0
/// §7.2.2) into `[0, 1]` — identity for the default `0:1`, which is what
/// every real file this reader has been checked against uses — THEN
/// applies the u16-like ADU-domain scale every sample format in this
/// reader has always produced (see the "Convention" note on
/// `read_xisf_image` below for why that second step is load-bearing and
/// must not be removed). Degenerate bounds (`hi == lo`) skip
/// normalization rather than dividing by zero.
fn bounds_scale(raw: f32, lo: f32, hi: f32) -> f32 {
    let normalized = if hi != lo && (lo, hi) != (0.0, 1.0) {
        (raw - lo) / (hi - lo)
    } else {
        raw
    };
    normalized * 65535.0
}

/// As `bounds_scale`, but for `Float64` samples: normalize and scale in
/// f64 throughout, casting to f32 only once at the very end. Casting the
/// raw f64 sample down to f32 BEFORE normalizing/scaling (two roundings)
/// is not bit-identical to the pre-M4a reader, which always did this
/// arithmetic in f64 — a subnormal value in particular can round to
/// exactly `0.0` after an extra intermediate f32 cast where a single
/// final cast would not.
fn bounds_scale_f64(raw: f64, lo: f64, hi: f64) -> f32 {
    let normalized = if hi != lo && (lo, hi) != (0.0, 1.0) {
        (raw - lo) / (hi - lo)
    } else {
        raw
    };
    (normalized * 65535.0) as f32
}

/// How the samples are put into the float plane. The display reader ([`read_xisf_image`]) brings every format into the
/// u16-like range (`UInt8` x 257, `UInt32` >> 16, a float by its `bounds` and x 65535); the measurement reader
/// ([`read_xisf_file_adu`]) does the same to a float but keeps an integer sample at the value the file holds, the unit a
/// FITS integer file and the header's `EGAIN` / `DATAMAX` are in; the stored reader ([`read_xisf_stored`]) keeps every
/// sample at the value the file holds, a float less its lower bound.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Units {
    /// The u16-like display range.
    Display,
    /// An integer in the file's own ADU, a float as the display reader has it.
    File,
    /// Every sample as the file holds it, a float less the lower bound its `bounds` state.
    Stored,
}

fn convert_chunk(src: &[u8], dst: &mut [f32], format: XisfSampleFormat, byte_order: XisfByteOrder, bounds: (f64, f64), units: Units) {
    let big = byte_order == XisfByteOrder::Big;
    let (bounds_lo, bounds_hi) = (bounds.0 as f32, bounds.1 as f32);
    // a stored float stands on its range's lower bound, taken off before the sample is narrowed
    let lower = if bounds.0.is_finite() && bounds.1.is_finite() && bounds.0 < bounds.1 { bounds.0 } else { 0.0 };
    match format {
        XisfSampleFormat::Uint8 => {
            // ×257 (not ×256) so 255 maps to 65535, matching the u16 domain
            // exactly — ×256 tops out at 65280 and renders 8-bit data ~0.4%
            // darker than the same image stored as u16.
            let factor = if units == Units::Display { 257.0 } else { 1.0 };
            for i in 0..dst.len() {
                dst[i] = src[i] as f32 * factor;
            }
        }
        XisfSampleFormat::Uint16 => {
            for i in 0..dst.len() {
                let b = [src[i * 2], src[i * 2 + 1]];
                let val = if big { u16::from_be_bytes(b) } else { u16::from_le_bytes(b) };
                dst[i] = val as f32;
            }
        }
        XisfSampleFormat::Uint32 => {
            for i in 0..dst.len() {
                let off = i * 4;
                let b = [src[off], src[off + 1], src[off + 2], src[off + 3]];
                let val = if big { u32::from_be_bytes(b) } else { u32::from_le_bytes(b) };
                dst[i] = if units == Units::Display { (val >> 16) as f32 } else { val as f32 };
            }
        }
        XisfSampleFormat::Float32 => {
            for i in 0..dst.len() {
                let off = i * 4;
                let b = [src[off], src[off + 1], src[off + 2], src[off + 3]];
                let val = if big { f32::from_be_bytes(b) } else { f32::from_le_bytes(b) };
                dst[i] = if units == Units::Stored {
                    (f64::from(val) - lower) as f32
                } else {
                    bounds_scale(val, bounds_lo, bounds_hi)
                };
            }
        }
        XisfSampleFormat::Float64 => {
            for i in 0..dst.len() {
                let off = i * 8;
                let b = [
                    src[off], src[off + 1], src[off + 2], src[off + 3],
                    src[off + 4], src[off + 5], src[off + 6], src[off + 7],
                ];
                let val = if big { f64::from_be_bytes(b) } else { f64::from_le_bytes(b) };
                dst[i] = if units == Units::Stored {
                    (val - lower) as f32
                } else {
                    bounds_scale_f64(val, bounds_lo as f64, bounds_hi as f64)
                };
            }
        }
    }
}

fn convert_to_float32(raw_data: &[u8], info: &XisfImageInfo, units: Units) -> Vec<f32> {
    let num_samples = info.width * info.height * info.channels;
    let mut float_data = vec![0f32; num_samples];
    let bytes_per_sample = info.sample_format.bytes();
    let format = info.sample_format;
    let byte_order = info.byte_order;
    let bounds = info.bounds.flatten().unwrap_or((0.0, 1.0));
    const CHUNK: usize = 65536;
    const PAR_THRESHOLD: usize = CHUNK * 2;

    if num_samples >= PAR_THRESHOLD {
        raw_data.par_chunks(CHUNK * bytes_per_sample)
            .zip(float_data.par_chunks_mut(CHUNK))
            .for_each(|(src, dst)| {
                convert_chunk(src, dst, format, byte_order, bounds, units);
            });
    } else {
        convert_chunk(raw_data, &mut float_data, format, byte_order, bounds, units);
    }

    float_data
}

/// Samples stored pixel by pixel (`pixelStorage="Normal"`), plane by plane.
fn convert_normal_to_planar(data: &[f32], channels: usize) -> Vec<f32> {
    const CHUNK: usize = 65536;
    let mut planes = vec![0f32; data.len()];
    planes.par_chunks_mut(data.len() / channels).enumerate().for_each(|(channel, plane)| {
        plane.par_chunks_mut(CHUNK).zip(data.par_chunks(CHUNK * channels)).for_each(|(plane, pixels)| {
            for (sample, pixel) in plane.iter_mut().zip(pixels.chunks_exact(channels)) {
                *sample = pixel[channel];
            }
        });
    });
    planes
}

/// Validate the signature and return the XML header (reader left after it).
fn read_xml_header(reader: &mut BufReader<File>) -> Result<String> {
    // Read and validate signature
    let mut header = [0u8; 16];
    reader
        .read_exact(&mut header)
        .context("Failed to read XISF header")?;

    if &header[..8] != XISF_SIGNATURE {
        bail!("Invalid XISF signature");
    }

    // Bytes 8-11: XML length (little-endian u32)
    let xml_length =
        u32::from_le_bytes([header[8], header[9], header[10], header[11]]) as usize;

    if xml_length == 0 || xml_length > 100 * 1024 * 1024 {
        bail!("Invalid XISF header length");
    }

    // Read XML header
    let mut xml_bytes = vec![0u8; xml_length];
    reader
        .read_exact(&mut xml_bytes)
        .context("Failed to read XISF XML header")?;
    Ok(String::from_utf8_lossy(&xml_bytes).into_owned())
}

/// Header-only read: layout of the image `read_xisf_image` would pick, and
/// every `<FITSKeyword>` and `<Property>` in document order. No pixel data.
pub fn read_xisf_header_info(path: &Path) -> Result<ImageHeader> {
    let file = File::open(path).context("Failed to open XISF file")?;
    let mut reader = BufReader::new(file);
    let xml = read_xml_header(&mut reader)?;
    let info = parse_xisf_xml(&xml, Some(path))?;
    let sample_type = match info.sample_format {
        XisfSampleFormat::Uint8 => "u8",
        XisfSampleFormat::Uint16 => "u16",
        XisfSampleFormat::Uint32 => "u32",
        XisfSampleFormat::Float32 => "f32",
        XisfSampleFormat::Float64 => "f64",
    };
    Ok(ImageHeader {
        format: FileFormat::Xisf,
        width: info.width,
        height: info.height,
        channels: info.channels,
        sample_type,
        bayer_pattern: info.bayer_pattern,
        flip_vertical: info.flip_vertical,
        keywords: parse_xisf_keywords(&xml)?,
    })
}

fn xisf_attr(e: &quick_xml::events::BytesStart<'_>, name: &[u8]) -> Option<String> {
    e.attributes()
        .flatten()
        .find(|a| a.key.as_ref() == name)
        .and_then(|a| a.normalized_value(quick_xml::XmlVersion::Implicit1_0).ok())
        .map(|v| v.into_owned())
}

/// `<FITSKeyword name value comment/>` (value unquoted) and `<Property id
/// value/>` / `<Property id>text</Property>` → keywords, in document order.
fn parse_xisf_keywords(xml: &str) -> Result<Vec<HeaderKeyword>> {
    let mut reader = Reader::from_str(xml);
    reader.config_mut().allow_dangling_amp = true;
    let mut out = Vec::new();
    // A `<Property>` whose value is its text content, awaiting that text.
    let mut open_property: Option<HeaderKeyword> = None;
    loop {
        let event = reader.read_event().map_err(|e| anyhow::anyhow!("XML parse error: {e}"))?;
        match &event {
            Event::Start(e) | Event::Empty(e) => {
                let attr = |name: &[u8]| xisf_attr(e, name);
                match e.local_name().as_ref() {
                    b"FITSKeyword" => {
                        let value = attr(b"value").unwrap_or_default();
                        let value = value.trim();
                        let value = value
                            .strip_prefix('\'')
                            .and_then(|v| v.strip_suffix('\''))
                            .map_or(value.to_string(), |v| v.replace("''", "'").trim_end().to_string());
                        out.push(HeaderKeyword {
                            key: attr(b"name").unwrap_or_default(),
                            value,
                            comment: attr(b"comment").unwrap_or_default(),
                        });
                    }
                    b"Property" => {
                        let kw = HeaderKeyword {
                            key: attr(b"id").unwrap_or_default(),
                            value: attr(b"value").unwrap_or_default(),
                            comment: attr(b"comment").unwrap_or_default(),
                        };
                        if matches!(event, Event::Start(_)) && kw.value.is_empty() {
                            open_property = Some(kw);
                        } else {
                            out.push(kw);
                        }
                    }
                    _ => {}
                }
            }
            Event::Text(t) => {
                if let Some(kw) = open_property.as_mut() {
                    kw.value.push_str(&t.xml10_content().unwrap_or_default());
                }
            }
            Event::End(e) if e.local_name().as_ref() == b"Property" => {
                if let Some(mut kw) = open_property.take() {
                    kw.value = kw.value.trim().to_string();
                    out.push(kw);
                }
            }
            Event::Eof => break,
            _ => {}
        }
    }
    Ok(out)
}

/// Convention (M4a Task 1, controller ruling R-M4a-11): every Float32 or
/// Float64 sample this reader returns is in the u16-like ADU domain —
/// `bounds`-normalized to `[0, 1]` THEN multiplied by `65535.0` — the same
/// domain the FITS u16 reader's raw counts are naturally in. This is a
/// PRODUCTION CONTRACT, not just a rendering convenience: `athenaeum-core`'s
/// `integration::banded::spill_via_read_raw` (master builds, light
/// calibration) spills `PixelData::Float32` straight into its ADU-domain
/// band scratch, and `star_measure::raw::read_raw_frame` (this crate's
/// Analysis-mode input) hands it straight to a measurement whose domain
/// (`Domain::RawAdu`: `clip`, `full_scale`, the saturation test and the
/// shot-noise term) is the file's ADU by construction — either consumer fed a
/// native-`[0, 1]` XISF float would be silently wrong (a 65535×-too-small
/// master; a detector that finds nothing). A one-time attempt to remove this
/// scale (M4a Task 1, commit `b7d1d306`) broke nothing in THIS crate's own
/// tests — its `pipeline.rs`'s auto-stretch is provably invariant to a
/// uniform rescale of its float input (see `processing/stretch.rs`'s
/// `unit_range_floats_stretch_like_u16` test) — but was wrong at the
/// `athenaeum-core` call sites above, so it was reverted; DO NOT remove it
/// again without auditing every `ImageConverter::read_raw`/`read_xisf_image`
/// caller across both crates.
///
/// What WAS the actual bug behind the external tool's own masters measuring
/// at `fwhmPx: 4.3464` (`docs/superpowers/research/2026-09-10-m3-acceptance-run.md`
/// finding 1, "not trustworthy"): `athenaeum_core::stacking::measure`'s
/// estimators assume calibrated frames are float32 in `[0, 1]`
/// (`measure::ADU_SCALE`) and apply their OWN ×65535 internally — a caller
/// (`measure_probe.rs`'s XISF branch, and the ORIGINAL `weight_audit.rs`
/// skeleton) that passes this reader's ADU-domain Float32 straight into
/// `measure_plane` without dividing by 65535
/// first double-scales every sample. The fix belongs at THOSE call sites
/// (divide by 65535 before measuring, mirroring how they already divide a
/// `Uint16` result), not in this reader.
pub fn read_xisf_image(path: &Path) -> Result<(ImageMetadata, PixelData)> {
    let (meta, data) = read_xisf_units(path, Units::Display)?;
    Ok((meta, PixelData::Float32(data)))
}

/// [`read_xisf_image`] for a measurement: the same file, the same layout, but an integer sample (`UInt8`, `UInt32`) stays
/// at the value the file holds (not x 257, not >> 16), so the header's `EGAIN` and `DATAMAX` and the pixels agree, as they
/// do in a FITS integer file. `UInt16` and the float formats are as [`read_xisf_image`] returns them. A `UInt32` sample
/// above 2^24 loses its low bits in the `f32` plane (as a BITPIX 32 FITS file does).
pub fn read_xisf_file_adu(path: &Path) -> Result<(ImageMetadata, PixelData)> {
    let (meta, data) = read_xisf_units(path, Units::File)?;
    Ok((meta, PixelData::Float32(data)))
}

/// [`crate::stored::read_stored`] for an XISF file.
pub(crate) fn read_xisf_stored(path: &Path) -> Result<crate::stored::Image> {
    let (meta, data) = read_xisf_units(path, Units::Stored)?;
    Ok(crate::stored::Image {
        width: meta.width,
        height: meta.height,
        channels: meta.channels,
        data,
    })
}

/// The image's metadata and its samples in `units`.
fn read_xisf_units(path: &Path, units: Units) -> Result<(ImageMetadata, Vec<f32>)> {
    let file = File::open(path).context("Failed to open XISF file")?;
    let mut reader = BufReader::new(file);
    let xml = read_xml_header(&mut reader)?;

    // Parse XML
    let info = parse_xisf_xml(&xml, Some(path))?;

    // Read pixel data
    let compressed_data = match info.location {
        XisfLocation::Attachment => {
            let len = reader.get_ref().metadata().context("Failed to read XISF file")?.len();
            if info.attachment_pos.checked_add(info.block_size).is_none_or(|end| end > len) {
                bail!(
                    "XISF data block of {} bytes at {} ends after the file ({len} bytes)",
                    info.block_size,
                    info.attachment_pos
                );
            }
            reader
                .seek(SeekFrom::Start(info.attachment_pos))
                .context("Failed to seek to attachment")?;
            let mut data = vec![0u8; info.block_size as usize];
            reader
                .read_exact(&mut data)
                .context("Failed to read attachment data")?;
            data
        }
        XisfLocation::Embedded | XisfLocation::Inline(_) => {
            let (encoding, text) = info.text.as_ref().context("The XISF image holds no data")?;
            encoding.decode(text)?
        }
    };

    // Decompress if needed
    let raw_data = if info.compression != XisfCompression::None {
        let mut decompressed = if info.subblocks.is_empty() {
            decompress_block(&compressed_data, info.uncompressed_size, info.compression)?
        } else {
            decompress_subblocks(&compressed_data, &info)?
        };

        // over the whole block, also when it is in subblocks
        if info.byte_shuffled && info.shuffle_item_size > 1 {
            unshuffle_bytes(&mut decompressed, info.shuffle_item_size);
        }

        decompressed
    } else {
        compressed_data
    };

    let needed = info.width * info.height * info.channels * info.sample_format.bytes();
    if raw_data.len() < needed {
        bail!(
            "XISF data block holds {} bytes, the {}x{}x{} image needs {needed}",
            raw_data.len(),
            info.width,
            info.height,
            info.channels
        );
    }

    // Convert to float32
    let mut float_data = convert_to_float32(&raw_data, &info, units);

    // Convert interleaved to planar if needed
    if !info.is_planar && info.channels > 1 {
        float_data = convert_normal_to_planar(&float_data, info.channels);
    }

    let meta = ImageMetadata {
        width: info.width,
        height: info.height,
        channels: info.channels,
        dtype: DataType::Float32,
        bayer_pattern: info.bayer_pattern,
        flip_vertical: info.flip_vertical,
    };

    Ok((meta, float_data))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A 128-byte payload compressed by the `zstd` CLI (an encoder independent
    /// of ruzstd, so a symmetric round-trip bug cannot hide here).
    const ZSTD_FRAME: &[u8] = &[
        0x28, 0xb5, 0x2f, 0xfd, 0x24, 0x80, 0x01, 0x04, 0x00, 0x00, 0x00, 0xf3, 0x6e, 0xe6, 0xdd,
        0xda, 0x4c, 0xcd, 0xbb, 0xc0, 0x2a, 0xb4, 0x99, 0xa7, 0x08, 0x9b, 0x77, 0x8e, 0xe6, 0x81,
        0x55, 0x75, 0xc4, 0x68, 0x33, 0x5b, 0xa2, 0x4f, 0x11, 0x42, 0x80, 0x36, 0xef, 0x29, 0x5e,
        0x1c, 0xcd, 0x10, 0x3c, 0x03, 0xab, 0xf7, 0x19, 0xea, 0x88, 0xdd, 0xf7, 0xd1, 0x66, 0xc4,
        0xd5, 0xb7, 0x44, 0xab, 0xb3, 0x9e, 0x22, 0x92, 0x91, 0x85, 0x00, 0x78, 0x6f, 0x6c, 0xde,
        0x5f, 0x4d, 0x53, 0xbc, 0x46, 0x2b, 0x39, 0x9a, 0x2d, 0x09, 0x20, 0x78, 0x13, 0xe7, 0x07,
        0x56, 0xfa, 0xc4, 0xee, 0x33, 0xe1, 0xa2, 0xd4, 0x11, 0xc8, 0x80, 0xbb, 0xef, 0xae, 0x5e,
        0xa2, 0xcd, 0x95, 0x3c, 0x89, 0xab, 0x7c, 0x1a, 0x6f, 0x89, 0x63, 0xf8, 0x56, 0x67, 0x4a,
        0xd6, 0x3d, 0x45, 0x30, 0xb4, 0x24, 0x23, 0x17, 0x92, 0x0a, 0x01, 0xfe, 0x6f, 0xf1, 0xde,
        0xe5, 0x4d, 0x96, 0x04, 0x31, 0x7d,
    ];

    /// The bytes ZSTD_FRAME encodes: 64 u16 values, little-endian.
    fn expected_payload() -> Vec<u8> {
        (0..64u64)
            .flat_map(|i| (((i * 2_654_435_761) >> 7) as u16).to_le_bytes())
            .collect()
    }

    /// Regression: a bare `FrameDecoder` never pulls from its source, so the
    /// Zstd arm used to return a zero-filled buffer and report success — every
    /// Zstd-compressed XISF silently decoded to a black frame.
    #[test]
    fn zstd_block_decompresses_to_the_real_bytes() {
        let expected = expected_payload();
        let got = decompress_block(ZSTD_FRAME, expected.len(), XisfCompression::Zstd)
            .expect("zstd decompression should succeed");

        assert_eq!(got.len(), expected.len(), "decompressed length");
        assert!(
            got.iter().any(|&b| b != 0),
            "decompressed to all zeros — the decoder is not being driven"
        );
        assert_eq!(got, expected, "decompressed payload");
    }

    /// quick-xml 0.41 rejects a lone `&` in text content by default, where 0.37
    /// read through. We opt back into the permissive behavior, so a header
    /// carrying one must still parse — and still yield correct geometry.
    #[test]
    fn dangling_ampersand_in_header_text_still_parses() {
        let xml = concat!(
            r#"<?xml version="1.0" encoding="UTF-8"?><xisf version="1.0">"#,
            r#"<Property id="note">Dark & Flat calibration</Property>"#,
            r#"<Image geometry="32:16:1" sampleFormat="UInt16" colorSpace="Gray""#,
            r#" pixelStorage="Planar" location="attachment:4096:1024"/>"#,
            r#"</xisf>"#,
        );

        let info = parse_xisf_xml(xml, None)
            .expect("a lone `&` in text content must not fail the header parse");

        // Not just "no error": the element *after* the dangling `&` must still
        // have been reached and read correctly.
        assert_eq!(info.width, 32, "width");
        assert_eq!(info.height, 16, "height");
        assert_eq!(info.channels, 1, "channels");
        assert_eq!(info.sample_format, XisfSampleFormat::Uint16, "sampleFormat");
        assert_eq!(info.attachment_pos, 4096, "attachment position");
        assert_eq!(info.block_size, 1024, "block size");
    }

    /// A block that does not yield exactly the declared size must be an error,
    /// never a partially-filled (silently zero-padded) buffer.
    #[test]
    fn zstd_block_size_mismatch_is_reported() {
        let declared = expected_payload().len() + 64;
        let err = decompress_block(ZSTD_FRAME, declared, XisfCompression::Zstd)
            .expect_err("a short block must not be reported as success");
        assert!(
            err.to_string().contains("size mismatch"),
            "unexpected error: {err}"
        );
    }

    /// A unique scratch path per test process (mirrors `formats/fits.rs`'s
    /// existing test pattern: these tests keep their own scratch paths;
    /// `tempfile` is a dev-dependency for `star_measure::raw`'s tests only).
    fn scratch_path(name: &str) -> std::path::PathBuf {
        std::env::temp_dir().join(format!(
            "rustafits_test_{name}_{}_{}.xisf",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .map(|d| d.as_nanos())
                .unwrap_or(0)
        ))
    }

    fn write_xisf_header_and_attachments(
        path: &std::path::Path,
        image_tags: &[String],
        attachments: &[(u64, &[u8])],
    ) {
        let xml = format!(
            r#"<?xml version="1.0" encoding="UTF-8"?><xisf version="1.0">{}</xisf>"#,
            image_tags.join(""),
        );
        let mut bytes = Vec::new();
        bytes.extend_from_slice(XISF_SIGNATURE);
        bytes.extend_from_slice(&(xml.len() as u32).to_le_bytes());
        bytes.extend_from_slice(&[0u8; 4]);
        bytes.extend_from_slice(xml.as_bytes());
        for &(pos, data) in attachments {
            let pos = pos as usize;
            assert!(
                bytes.len() <= pos,
                "fixture attachment offset {pos} overlaps the header/XML (currently {} bytes) — bump the offset",
                bytes.len()
            );
            bytes.resize(pos, 0);
            bytes.extend_from_slice(data);
        }
        std::fs::write(path, bytes).expect("failed to write XISF fixture");
    }

    fn f32_le_bytes(values: &[f32]) -> Vec<u8> {
        values.iter().flat_map(|v| v.to_le_bytes()).collect()
    }

    /// The reader's u16-like ADU-domain convention (R-M4a-11): a stored
    /// float sample with the default `bounds="0:1"` comes back multiplied
    /// by 65535 — computed here, not written as literals, so the fixture
    /// assertions below stay correct if the scale constant ever changes.
    fn adu_scaled(values: &[f32]) -> Vec<f32> {
        values.iter().map(|v| v * 65535.0).collect()
    }

    /// header: `<Image geometry="4:2:1" .../>` (a 4x2 Gray thumbnail) then
    /// `<Image geometry="8:4:3" sampleFormat="Float32" colorSpace="RGB"
    /// pixelStorage="Planar" .../>` (the real data). Real multi-`<Image>`
    /// masters from the external tool put the weight map (same geometry as
    /// the data) AFTER the real image, not a smaller thumbnail before it —
    /// this fixture is the harder case (`read_xisf_image` choosing on size
    /// alone would need the true winner to be second, matching neither
    /// "always take the first" nor "always take the last").
    fn write_two_image_fixture(path: &std::path::Path, main: &[f32]) {
        assert_eq!(main.len(), 96, "fixture expects 96 main samples (8x4x3)");
        let thumb_pos: u64 = 4096;
        let thumb_size: u64 = 32; // 8 samples * 4 bytes
        let main_pos: u64 = 8192;
        let main_size: u64 = 384; // 96 samples * 4 bytes
        let tags = vec![
            format!(
                r#"<Image geometry="4:2:1" sampleFormat="Float32" colorSpace="Gray" location="attachment:{thumb_pos}:{thumb_size}"/>"#
            ),
            format!(
                r#"<Image geometry="8:4:3" sampleFormat="Float32" colorSpace="RGB" pixelStorage="Planar" location="attachment:{main_pos}:{main_size}"/>"#
            ),
        ];
        let thumb_data = f32_le_bytes(&[0.0f32; 8]);
        let main_data = f32_le_bytes(main);
        write_xisf_header_and_attachments(
            path,
            &tags,
            &[(thumb_pos, &thumb_data), (main_pos, &main_data)],
        );
    }

    #[test]
    fn reads_the_main_image_attachment_bit_exact_when_a_smaller_image_precedes_it() {
        let path = scratch_path("two_images");
        let main: Vec<f32> = (0..96).map(|i| i as f32 * 0.001).collect();
        write_two_image_fixture(&path, &main);
        let result = read_xisf_image(&path);
        let _ = std::fs::remove_file(&path);
        let (meta, pixels) = result.unwrap();
        assert_eq!((meta.width, meta.height, meta.channels), (8, 4, 3));
        match pixels {
            PixelData::Float32(v) => assert_eq!(
                v,
                adu_scaled(&main),
                "the main image's samples must come back bit-exact"
            ),
            _ => panic!("Float32 expected"),
        }
    }

    /// The real shape found in the external tool's own drizzled masters:
    /// the light data first, a WEIGHT MAP of the IDENTICAL geometry second
    /// (`masterLight_..._mono_drizzle_2x.xisf` carries `drizzle_integration`
    /// then `drizzle_weights`, both `12448:8336:1`). "Largest, ties → last"
    /// would silently swap the light data for its own weight map on every
    /// such file — this pins "ties → first" instead.
    #[test]
    fn a_same_size_image_following_the_real_data_does_not_win_the_tie() {
        let path = scratch_path("tied_images");
        let data_pos: u64 = 4096;
        let data_size: u64 = 32; // 4x2x1 samples * 4 bytes
        let weights_pos: u64 = 8192;
        let weights_size: u64 = 32;
        let tags = vec![
            format!(
                r#"<Image id="drizzle_integration" geometry="4:2:1" sampleFormat="Float32" colorSpace="Gray" location="attachment:{data_pos}:{data_size}"/>"#
            ),
            format!(
                r#"<Image id="drizzle_weights" geometry="4:2:1" sampleFormat="Float32" colorSpace="Gray" location="attachment:{weights_pos}:{weights_size}"/>"#
            ),
        ];
        let data: Vec<f32> = (0..8).map(|i| i as f32 * 0.01).collect();
        let weights = f32_le_bytes(&[1.0f32; 8]);
        let data_bytes = f32_le_bytes(&data);
        write_xisf_header_and_attachments(
            &path,
            &tags,
            &[(data_pos, &data_bytes), (weights_pos, &weights)],
        );
        let result = read_xisf_image(&path);
        let _ = std::fs::remove_file(&path);
        let (_, pixels) = result.unwrap();
        match pixels {
            PixelData::Float32(v) => assert_eq!(
                v,
                adu_scaled(&data),
                "a same-size image following the real data must not replace it"
            ),
            _ => panic!("Float32 expected"),
        }
    }

    /// XISF 1.0 §7.2.2: `byteOrder="big"` may override the little-endian
    /// default per `<Image>`.
    #[test]
    fn byte_order_big_is_honoured_for_float32_samples() {
        let path = scratch_path("byte_order_big");
        let pos: u64 = 4096;
        let size: u64 = 16; // 4 samples * 4 bytes
        let tags = vec![format!(
            r#"<Image geometry="4:1:1" sampleFormat="Float32" colorSpace="Gray" byteOrder="big" location="attachment:{pos}:{size}"/>"#
        )];
        let values = [0.1f32, 0.25, 0.5, 0.75];
        let be_bytes: Vec<u8> = values.iter().flat_map(|v| v.to_be_bytes()).collect();
        write_xisf_header_and_attachments(&path, &tags, &[(pos, &be_bytes)]);
        let result = read_xisf_image(&path);
        let _ = std::fs::remove_file(&path);
        let (_, pixels) = result.unwrap();
        match pixels {
            PixelData::Float32(v) => assert_eq!(v, adu_scaled(&values), "big-endian samples must be honoured"),
            _ => panic!("Float32 expected"),
        }
    }

    /// XISF 1.0 §7.2.2: `bounds="lo:hi"` is the value range the stored
    /// samples represent; a reader must map into `[0, 1]` before any
    /// further domain scale, not treat the raw stored value as already
    /// normalized.
    #[test]
    fn non_default_bounds_are_rescaled_into_unit_range() {
        let path = scratch_path("bounds");
        let pos: u64 = 4096;
        let size: u64 = 16; // 4 samples * 4 bytes
        let tags = vec![format!(
            r#"<Image geometry="4:1:1" sampleFormat="Float32" colorSpace="Gray" bounds="-1:1" location="attachment:{pos}:{size}"/>"#
        )];
        // Stored in [-1, 1]; expected normalized values are (stored+1)/2.
        let stored = [-1.0f32, -0.5, 0.0, 1.0];
        let stored_bytes = f32_le_bytes(&stored);
        write_xisf_header_and_attachments(&path, &tags, &[(pos, &stored_bytes)]);
        let result = read_xisf_image(&path);
        let _ = std::fs::remove_file(&path);
        let (_, pixels) = result.unwrap();
        let expected = adu_scaled(&[0.0f32, 0.25, 0.5, 1.0]);
        match pixels {
            PixelData::Float32(v) => {
                for (got, want) in v.iter().zip(expected.iter()) {
                    assert!(
                        (got - want).abs() < 1e-2,
                        "bounds-normalized value mismatch: got {got}, want {want}"
                    );
                }
            }
            _ => panic!("Float32 expected"),
        }
    }

    /// A candidate `<Image>` that fails to parse (an unsupported
    /// `location` scheme here) must not fail the whole header when
    /// another `<Image>` element parses fine.
    #[test]
    fn an_unparsable_image_element_is_skipped_not_fatal() {
        let xml = concat!(
            r#"<?xml version="1.0" encoding="UTF-8"?><xisf version="1.0">"#,
            r#"<Image geometry="4:2:1" sampleFormat="Float32" colorSpace="Gray" location="attachment:4096:32"/>"#,
            r#"<Image geometry="4:2:1" sampleFormat="Float32" location="path:foo.dat"/>"#,
            r#"</xisf>"#,
        );
        let info = parse_xisf_xml(xml, None)
            .expect("a later un-parsable <Image> must not fail the whole header parse");
        assert_eq!((info.width, info.height, info.channels), (4, 2, 1));
        assert_eq!(info.attachment_pos, 4096, "must have picked the parsable image");
    }

    /// When the ONLY `<Image>` element fails to parse, the header read
    /// must still error (not silently succeed with no image).
    #[test]
    fn a_header_whose_only_image_is_unparsable_errors() {
        let xml = concat!(
            r#"<?xml version="1.0" encoding="UTF-8"?><xisf version="1.0">"#,
            r#"<Image geometry="4:2:1" sampleFormat="Float32" location="path:foo.dat"/>"#,
            r#"</xisf>"#,
        );
        let err = parse_xisf_xml(xml, None)
            .expect_err("a header whose only <Image> can't be parsed must error");
        assert!(
            err.to_string().contains("Unsupported XISF location"),
            "unexpected error: {err}"
        );
    }

    /// `Float64` samples must be normalized/scaled in f64 throughout and
    /// cast to f32 only once at the end — casting to f32 before the
    /// arithmetic (two roundings) is not bit-identical to the
    /// pre-existing reader.
    #[test]
    fn float64_samples_keep_f64_arithmetic_until_the_final_cast() {
        let path = scratch_path("float64_precision");
        let pos: u64 = 4096;
        let size: u64 = 8; // 1 sample * 8 bytes
        let tags = vec![format!(
            r#"<Image geometry="1:1:1" sampleFormat="Float64" colorSpace="Gray" location="attachment:{pos}:{size}"/>"#
        )];
        let stored: f64 = 0.123456789012345;
        let bytes = stored.to_le_bytes().to_vec();
        write_xisf_header_and_attachments(&path, &tags, &[(pos, &bytes)]);
        let result = read_xisf_image(&path);
        let _ = std::fs::remove_file(&path);
        let (_, pixels) = result.unwrap();
        let expected = (stored * 65535.0) as f32;
        match pixels {
            PixelData::Float32(v) => assert_eq!(
                v[0], expected,
                "Float64 sample must scale in f64 arithmetic, one final cast"
            ),
            _ => panic!("Float32 expected"),
        }
    }

    /// A header with zero `<Image>` elements must error (the pin the
    /// M4a Task 1 review flagged as untested).
    #[test]
    fn a_header_with_no_image_elements_errors() {
        let xml = concat!(
            r#"<?xml version="1.0" encoding="UTF-8"?><xisf version="1.0">"#,
            r#"</xisf>"#,
        );
        let err = parse_xisf_xml(xml, None).expect_err("a header with zero <Image> elements must error");
        assert!(
            err.to_string().contains("No <Image> element found"),
            "unexpected error: {err}"
        );
    }

    #[test]
    fn xisf_keywords_cover_fits_keywords_and_both_property_forms() {
        let xml = r#"<xisf><Image geometry="4:3:1" sampleFormat="UInt16">
            <FITSKeyword name="FILTER" value="'Ha      '" comment="Filter name"/>
            <FITSKeyword name="EXPTIME" value="300." comment="[s]"/>
            <Property id="Instrument:Camera:Gain" type="Float32" value="100"/>
            <Property id="Observation:Object:Name" type="String">M 31</Property>
        </Image></xisf>"#;
        let kws = parse_xisf_keywords(xml).unwrap();
        let get = |k: &str| kws.iter().find(|kw| kw.key == k).map(|kw| kw.value.as_str());
        assert_eq!(get("FILTER"), Some("Ha"));
        assert_eq!(get("EXPTIME"), Some("300."));
        assert_eq!(get("Instrument:Camera:Gain"), Some("100"));
        assert_eq!(get("Observation:Object:Name"), Some("M 31"));
        assert_eq!(kws[0].comment, "Filter name");
    }

    #[test]
    fn xisf_header_info_agrees_with_the_pixel_reader_on_the_fixture() {
        let path = std::path::Path::new(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/test.xisf"));
        if !path.exists() {
            return;
        }
        let info = read_xisf_header_info(path).unwrap();
        let (meta, _) = read_xisf_image(path).unwrap();
        assert_eq!((info.width, info.height, info.channels), (meta.width, meta.height, meta.channels));
        assert_eq!((info.bayer_pattern, info.flip_vertical), (meta.bayer_pattern, meta.flip_vertical));
        assert_eq!(info.sample_type, "u16");
        assert!(!info.keywords.is_empty());
    }

    /// Writes a UInt16 mosaic (one plane, `width` x `height`) whose `<Image>`
    /// element carries a `BAYERPAT` keyword and then `keywords`, each as a
    /// `(name, value attribute text)` `<FITSKeyword>`.
    fn write_cfa_xisf(
        path: &std::path::Path,
        width: usize,
        height: usize,
        bayerpat: &str,
        keywords: &[(&str, &str)],
        data: &[u16],
    ) {
        let mut keyword_tags = format!(r#"<FITSKeyword name="BAYERPAT" value="'{bayerpat}'" comment=""/>"#);
        for (name, value) in keywords {
            keyword_tags.push_str(&format!(r#"<FITSKeyword name="{name}" value="{value}" comment=""/>"#));
        }
        write_cfa_xisf_children(path, width, height, &keyword_tags, data);
    }

    /// Writes a UInt16 mosaic whose `<Image>` element holds `children` as written (any element shape).
    fn write_cfa_xisf_children(
        path: &std::path::Path,
        width: usize,
        height: usize,
        children: &str,
        data: &[u16],
    ) {
        assert_eq!(data.len(), width * height);
        let pos: u64 = 4096;
        let size = (data.len() * 2) as u64;
        let tags = vec![format!(
            r#"<Image geometry="{width}:{height}:1" sampleFormat="UInt16" colorSpace="Gray" location="attachment:{pos}:{size}">{children}</Image>"#
        )];
        let bytes: Vec<u8> = data.iter().flat_map(|v| v.to_le_bytes()).collect();
        write_xisf_header_and_attachments(path, &tags, &[(pos, &bytes)]);
    }

    #[test]
    fn xisf_bayer_words_in_unrelated_metadata_leave_a_mono_frame_alone() {
        let path = scratch_path("mono_object");
        let pixels: Vec<u16> = (0..64).map(|i| i * 1000).collect();
        let render = |children| {
            write_cfa_xisf_children(&path, 8, 8, children, &pixels);
            assert_eq!(read_xisf_header_info(&path).unwrap().bayer_pattern, BayerPattern::None);
            let img = crate::ImageConverter::new().process(&path).unwrap();
            assert_eq!((img.width, img.height, img.is_color), (8, 8, false));
            img.data
        };
        let reference = render(r#"<FITSKeyword name="OBJECT" value="'mono reference'"/>"#);
        assert_eq!(render(r#"<FITSKeyword name="OBJECT" value="'RGGB reference'"/>"#), reference);
        assert_eq!(render(r#"<Property id="note">BGGR</Property><!-- GBRG --><FITSKeyword name="X" comment="GRBG"/>"#), reference);
        std::fs::remove_file(&path).ok();
    }

    #[test]
    fn xisf_bayer_pattern_uses_the_declaration_of_the_selected_image() {
        use BayerPattern as P;
        let pattern = |children: &str| {
            let xml = format!(r#"<xisf><Image geometry="8:8:1" sampleFormat="UInt16">{children}</Image></xisf>"#);
            parse_xisf_xml(&xml, None).unwrap().bayer_pattern
        };
        let cfa = r#"<ColorFilterArray width="2" height="2" pattern="GBRG"/>"#;
        assert_eq!(pattern(cfa), P::Gbrg);
        assert_eq!(pattern(&format!(r#"<FITSKeyword name="BAYERPAT" value="'   '"/>{cfa}"#)), P::Gbrg);
        let keyword = r#"<FITSKeyword value="'GRBG    '" name="BAYERPAT" comment="RGGB"/>"#;
        assert_eq!(pattern(&format!("{keyword}{cfa}")), P::Grbg);
        assert_eq!(pattern(&format!("{cfa}{keyword}")), P::Grbg);
        assert_eq!(pattern(r#"<FITSKeyword name="BAYERPAT" value="'RGGB reference'"/>"#), P::None);
        assert_eq!(pattern(r#"<ColorFilterArray name="RGGB" pattern="RGGBGBRG"/>"#), P::None);

        let xml = format!(r#"<xisf>
            <Image geometry="2:2:1" sampleFormat="UInt16">{keyword}</Image>
            <Image geometry="8:8:1" sampleFormat="UInt16"/>
            <Image geometry="8:8:1" sampleFormat="UInt16">{cfa}</Image>
        </xisf>"#);
        assert_eq!(parse_xisf_xml(&xml, None).unwrap().bayer_pattern, P::None);
    }

    #[test]
    fn xisf_bayer_offsets_fold_into_the_pattern() {
        use BayerPattern as P;
        // (BAYERPAT, [pattern at (0,0), (1,0), (0,1), (1,1) offsets]): an odd
        // XBAYROFF swaps the cell's columns, an odd YBAYROFF its rows.
        let table = [
            ("RGGB", [P::Rggb, P::Grbg, P::Gbrg, P::Bggr]),
            ("GRBG", [P::Grbg, P::Rggb, P::Bggr, P::Gbrg]),
            ("GBRG", [P::Gbrg, P::Bggr, P::Rggb, P::Grbg]),
            ("BGGR", [P::Bggr, P::Gbrg, P::Grbg, P::Rggb]),
        ];
        let path = scratch_path("bayroff_table");
        for (bayerpat, expected) in table {
            let base = expected[0];
            // Only the parity counts: even and negative offsets behave like 0 / 1.
            let cases = [
                (None, base),
                (Some((0, 0)), expected[0]),
                (Some((1, 0)), expected[1]),
                (Some((0, 1)), expected[2]),
                (Some((1, 1)), expected[3]),
                (Some((2, 4)), expected[0]),
                (Some((3, -1)), expected[3]),
            ];
            for (offsets, want) in cases {
                let (x, y);
                let keywords: Vec<(&str, &str)> = match offsets {
                    Some((ox, oy)) => {
                        x = ox.to_string();
                        y = oy.to_string();
                        vec![("XBAYROFF", x.as_str()), ("YBAYROFF", y.as_str())]
                    }
                    None => Vec::new(),
                };
                write_cfa_xisf(&path, 4, 2, bayerpat, &keywords, &[0; 8]);
                let info = read_xisf_header_info(&path).unwrap();
                let (meta, _) = read_xisf_image(&path).unwrap();
                assert_eq!(meta.bayer_pattern, want, "BAYERPAT {bayerpat}, offsets {offsets:?}");
                assert_eq!(info.bayer_pattern, want, "header-only read, BAYERPAT {bayerpat}, offsets {offsets:?}");
            }
        }
        std::fs::remove_file(&path).ok();
    }

    /// The offset rule is the catalog's (`header`, the scanner's `parse_offset`): the value of the element named as
    /// written, an integer or a number with its fraction cut; the last element of a name wins, in the case written.
    #[test]
    fn xisf_bayer_offset_values_read_as_athenaeum_reads_them() {
        let path = scratch_path("bayroff_values");
        let read = |keywords: &[(&str, &str)]| {
            write_cfa_xisf(&path, 4, 2, "RGGB", keywords, &[0; 8]);
            let info = read_xisf_header_info(&path).unwrap();
            let (meta, _) = read_xisf_image(&path).unwrap();
            assert_eq!(info.bayer_pattern, meta.bayer_pattern, "keywords {keywords:?}");
            meta.bayer_pattern
        };
        // Odd: RGGB with its columns swapped.
        for value in ["1", "1.0", "'1'", "-1", "3"] {
            assert_eq!(read(&[("XBAYROFF", value)]), BayerPattern::Grbg, "XBAYROFF {value}");
        }
        // Even, unreadable, absent: unchanged.
        // (A fraction is cut, not rounded: `0.6` is 0. Pinned input: xv-06 / sk-x16.)
        for value in ["2", "x", "", "nan", "0.6"] {
            assert_eq!(read(&[("XBAYROFF", value)]), BayerPattern::Rggb, "XBAYROFF {value}");
        }
        assert_eq!(read(&[]), BayerPattern::Rggb, "no offset keywords");
        // YBAYROFF swaps the rows, by the same rule (`0.6` is 0: xv-12).
        assert_eq!(read(&[("YBAYROFF", "1")]), BayerPattern::Gbrg);
        assert_eq!(read(&[("YBAYROFF", "0.6")]), BayerPattern::Rggb);
        // The name is read as written (the catalog's column does: `xbayroff` is not `XBAYROFF`; xv-13 / sk-x08), and
        // the last element of a name wins (xv-14, xv-15).
        assert_eq!(read(&[("xbayroff", "1")]), BayerPattern::Rggb);
        assert_eq!(read(&[("XBAYROFF", "1"), ("XBAYROFF", "0")]), BayerPattern::Rggb);
        assert_eq!(read(&[("XBAYROFF", "0"), ("XBAYROFF", "1")]), BayerPattern::Grbg);
        std::fs::remove_file(&path).ok();
    }

    /// On unusual or malformed values the reader folds exactly as the catalog's offset columns read them (`header`:
    /// the last `<FITSKeyword>` named as written, its raw value as an integer). RGGB base: an odd XBAYROFF reads GRBG,
    /// an odd YBAYROFF GBRG. Before starloom phase 2 (P2-R23) the rule was the Analysis tab's text rule, which cut a
    /// value at ` / ` and trimmed a name; the cases that read otherwise since say so.
    #[test]
    fn xisf_bayer_offsets_follow_athenaeums_rule_on_unusual_values() {
        use BayerPattern::{Grbg, Rggb};
        let path = scratch_path("bayroff_parity");
        let kw = |name: &str, value: &str| format!(r#"<FITSKeyword name="{name}" value="{value}" comment=""/>"#);
        let read = |children: String| {
            write_cfa_xisf_children(&path, 4, 2, &format!("{}{children}", kw("BAYERPAT", "'RGGB'")), &[0; 8]);
            let info = read_xisf_header_info(&path).unwrap();
            let (meta, _) = read_xisf_image(&path).unwrap();
            assert_eq!(info.bayer_pattern, meta.bayer_pattern, "header-only read");
            meta.bayer_pattern
        };
        let cases: Vec<(&str, String, BayerPattern)> = vec![
            // A later keyword of the name wins, so an empty one in front is no value.
            ("empty, then 1", format!("{}{}", kw("XBAYROFF", ""), kw("XBAYROFF", "1")), Grbg),
            ("quote pair only, then 1", format!("{}{}", kw("XBAYROFF", "''"), kw("XBAYROFF", "1")), Grbg),
            (
                "no value attribute, then 1",
                format!(r#"<FITSKeyword name="XBAYROFF"/>{}"#, kw("XBAYROFF", "1")),
                Grbg,
            ),
            // The value is the raw attribute, a comment after it is no part of a number (was Grbg, Grbg, Gbrg: the
            // old rule cut at " / "; pinned inputs sk-x04 / rm-02 / xu-04, sk-x05 / xu-05, xu-06).
            ("1 / off", kw("XBAYROFF", "1 / off"), Rggb),
            ("'1' / off", kw("XBAYROFF", "'1' / off"), Rggb),
            ("YBAYROFF 1 / off", kw("YBAYROFF", "1 / off"), Rggb),
            // An unclosed quote is no number.
            ("unclosed quote", kw("XBAYROFF", "'1"), Rggb),
            // A lone quote is no pair of quotes, and no number.
            ("lone quote", kw("XBAYROFF", "'"), Rggb),
            // The name is the one written: the catalog's column does not find ` XBAYROFF` (was Grbg: the old rule
            // trimmed the name; pinned inputs sk-x07, xu-09).
            ("leading blank in the name", kw(" XBAYROFF", "1"), Rggb),
            // A character reference is the character (was Rggb: the raw attribute was read).
            ("character reference", kw("XBAYROFF", "&#49;"), Grbg),
            // The same element, spelled in two tags.
            (
                "start and end tag",
                r#"<FITSKeyword name="XBAYROFF" value="1"></FITSKeyword>"#.to_string(),
                Grbg,
            ),
        ];
        for (label, children, want) in cases {
            assert_eq!(read(children), want, "{label}");
        }
        std::fs::remove_file(&path).ok();
    }

    /// A star lit only on the red sites of the sensor renders red, whichever
    /// (BAYERPAT, XBAYROFF, YBAYROFF) spelling describes that sensor — with
    /// the super-pixel and the VNG debayer.
    #[test]
    fn xisf_red_star_stays_red_for_every_bayer_offset() {
        let (w, h) = (32usize, 32usize);
        let path = scratch_path("red_star");
        for bayerpat in ["RGGB", "GRBG", "GBRG", "BGGR"] {
            // Colour (0 = R, 1 = G, 2 = B) of each site of BAYERPAT's cell, by (y & 1) * 2 + (x & 1).
            let cell: Vec<usize> = bayerpat.chars().map(|c| "RGB".find(c).unwrap()).collect();
            for (xoff, yoff) in [(0, 0), (1, 0), (0, 1), (1, 1)] {
                // The sensor: pixel (x, y) sits at site (x + XBAYROFF, y + YBAYROFF) of the cell.
                let color_at = |x: usize, y: usize| cell[((y + yoff) & 1) * 2 + ((x + xoff) & 1)];
                let data: Vec<u16> = (0..w * h)
                    .map(|i| {
                        let (x, y) = (i % w, i / w);
                        let star = x.abs_diff(16) <= 3 && y.abs_diff(16) <= 3 && color_at(x, y) == 0;
                        if star { 50000 } else { 1000 + ((x / 2 * 7 + y / 2 * 13) % 50) as u16 }
                    })
                    .collect();
                let (x_text, y_text) = (xoff.to_string(), yoff.to_string());
                write_cfa_xisf(
                    &path,
                    w,
                    h,
                    bayerpat,
                    &[("XBAYROFF", x_text.as_str()), ("YBAYROFF", y_text.as_str())],
                    &data,
                );

                for (name, converter, centre) in [
                    ("super-pixel", crate::ImageConverter::new(), (8, 8)),
                    ("VNG", crate::ImageConverter::new().with_vng_debayer(), (16, 16)),
                ] {
                    let img = converter.process(&path).unwrap();
                    assert!(img.is_color);
                    let at = (centre.1 * img.width + centre.0) * img.channels as usize;
                    let (r, g, b) = (img.data[at], img.data[at + 1], img.data[at + 2]);
                    assert!(
                        r > g.saturating_add(100) && r > b.saturating_add(100),
                        "{name}, BAYERPAT {bayerpat}, offsets ({xoff}, {yoff}): star renders as RGB ({r}, {g}, {b})"
                    );
                }
            }
        }
        std::fs::remove_file(&path).ok();
    }

    /// One `<Image>` with `attrs` over `block`, read; the error's text when it cannot be.
    fn read_block(name: &str, attrs: &str, block: &[u8]) -> std::result::Result<Vec<f32>, String> {
        let path = scratch_path(name);
        let tag = format!(r#"<Image {attrs} location="attachment:4096:{}"/>"#, block.len());
        write_xisf_header_and_attachments(&path, &[tag], &[(4096, block)]);
        let read = read_xisf_file_adu(&path);
        std::fs::remove_file(&path).ok();
        match read {
            Ok((_, PixelData::Float32(v))) => Ok(v),
            Ok(_) => panic!("an XISF reads as floats"),
            Err(e) => Err(format!("{e:#}")),
        }
    }

    fn u16_le_bytes(values: &[u16]) -> Vec<u8> {
        values.iter().flat_map(|v| v.to_le_bytes()).collect()
    }

    fn zlib(data: &[u8]) -> Vec<u8> {
        use std::io::Write;
        let mut e = flate2::write::ZlibEncoder::new(Vec::new(), flate2::Compression::default());
        e.write_all(data).unwrap();
        e.finish().unwrap()
    }

    /// An LZ4 block of one run of literals (15 to 269 bytes), since `lz4_flex` is built without its encoder.
    fn lz4_of_literals(data: &[u8]) -> Vec<u8> {
        [&[0xf0, u8::try_from(data.len() - 15).unwrap()], data].concat()
    }

    #[test]
    fn the_source_pattern_property_counts_for_one_channel_without_another_declaration() {
        use BayerPattern as P;
        let pattern = |geometry: &str, children: &str| {
            let xml = format!(r#"<?xml version="1.0"?><xisf><Image geometry="{geometry}" sampleFormat="UInt16">{children}</Image></xisf>"#);
            parse_xisf_xml(&xml, None).unwrap().bayer_pattern
        };
        let text = r#"<Property id="PCL:CFASourcePattern" type="String">GBRG</Property>"#;
        let attribute = r#"<Property id="PCL:CFASourcePattern" type="String" value="GBRG"/>"#;
        for property in [text, attribute] {
            assert_eq!(pattern("8:8:1", property), P::Gbrg);
            assert_eq!(pattern("8:8", property), P::Gbrg);
            assert_eq!(pattern("8:8:3", property), P::None, "a debayered image keeps the property");
            let split = r#"<Property id="PCL:CFASourceInterpolation" type="String">VNG</Property>"#;
            assert_eq!(pattern("8:8:1", &format!("{split}{property}")), P::None, "a channel split off by Debayer");
            assert_eq!(pattern("8:8:1", &format!("{property}{split}")), P::None, "in either order");
            assert_eq!(pattern("8:8:1", &format!(r#"{property}<FITSKeyword name="BAYERPAT" value="'RGGB'"/>"#)), P::Rggb);
            assert_eq!(pattern("8:8:1", &format!(r#"{property}<ColorFilterArray pattern="BGGR" width="2" height="2"/>"#)), P::Bggr);
            assert_eq!(pattern("8:8:1", &format!(r#"{property}<FITSKeyword name="XBAYROFF" value="1"/>"#)), P::Bggr);
        }
        assert_eq!(pattern("8:8:1", r#"<Property id="PCL:CFASourcePatternName" type="String">RGGB</Property>"#), P::None);
        let outside = format!(r#"<xisf><Image geometry="8:8:1" sampleFormat="UInt16"/><Metadata>{text}</Metadata></xisf>"#);
        assert_eq!(parse_xisf_xml(&outside, None).unwrap().bayer_pattern, P::None);
    }

    #[test]
    fn an_unknown_sample_format_is_an_error_that_names_it() {
        for format in ["UInt64", "Complex32", "Complex64", "uint16", "Float"] {
            let err = read_block("format", &format!(r#"geometry="2:2:1" sampleFormat="{format}""#), &[0; 64]).unwrap_err();
            assert!(err.contains(format), "{err}");
        }
        let err = read_block("format", r#"geometry="2:2:1""#, &[0; 64]).unwrap_err();
        assert!(err.contains("sampleFormat"), "{err}");
    }

    #[test]
    fn a_block_shorter_than_the_geometry_is_an_error() {
        let short = |attrs: &str, block: &[u8]| {
            let err = read_block("short", attrs, block).unwrap_err();
            assert!(err.contains("bytes"), "{attrs}: {err}");
        };
        short(r#"geometry="4:4:1" sampleFormat="UInt16""#, &[1; 8]);
        // over the parallel threshold a short block left the rest of the image at zero
        short(r#"geometry="512:512:1" sampleFormat="UInt16""#, &vec![1; 512 * 512]);
        for (codec, block) in [("zlib", zlib(&[1; 16])), ("lz4", lz4_of_literals(&[1; 16]))] {
            // the block states less than the image needs, or gives less than it states
            short(&format!(r#"geometry="4:4:1" sampleFormat="UInt16" compression="{codec}:16""#), &block);
            short(&format!(r#"geometry="4:4:1" sampleFormat="UInt16" compression="{codec}:32""#), &block);
        }
    }

    /// As the FITS reader: nothing is allocated by a number of the header that the file cannot back.
    #[test]
    fn a_size_the_file_cannot_hold_is_an_error() {
        let path = scratch_path("huge");
        let huge = 1_000_000_000_000_000u64;
        for attrs in [
            format!(r#"geometry="4:4:1" sampleFormat="UInt16" location="attachment:4096:{huge}""#),
            format!(r#"geometry="4:4:1" sampleFormat="UInt16" location="attachment:{}:64""#, u64::MAX),
            r#"geometry="65536:65536:65536" sampleFormat="Float32" location="attachment:4096:64""#.to_string(),
            r#"geometry="4294967296:4294967296:1" sampleFormat="Float32" location="attachment:4096:64""#.to_string(),
            r#"geometry="3:3:6148914691236517206" sampleFormat="Float32" location="attachment:4096:64""#.to_string(),
            r#"geometry="4:4:0" sampleFormat="Float32" location="attachment:4096:64""#.to_string(),
        ]
        .into_iter()
        .chain(["zlib", "lz4", "zstd"].map(|codec| {
            format!(r#"geometry="65536:65536:16384" sampleFormat="UInt16" location="attachment:4096:64" compression="{codec}:140737488355328""#)
        }))
        .chain(["zlib", "lz4", "zstd"].map(|codec| {
            format!(r#"geometry="4:4:1" sampleFormat="UInt16" location="attachment:4096:64" compression="{codec}:{huge}""#)
        })) {
            write_xisf_header_and_attachments(&path, &[format!("<Image {attrs}/>")], &[(4096, &[0; 64])]);
            assert!(read_xisf_image(&path).is_err(), "{attrs}");
            assert!(read_xisf_stored(&path).is_err(), "{attrs}");
        }
        std::fs::remove_file(&path).ok();
    }

    /// `subblocks="compressed,uncompressed:..."`: each is a stream of its own, and byte shuffling is over the whole block.
    #[test]
    fn a_block_in_subblocks_reads_whole() {
        let values: Vec<u16> = (0..64).map(|i| i * 1009).collect();
        let want: Vec<f32> = values.iter().map(|&v| f32::from(v)).collect();
        let plain = u16_le_bytes(&values);
        let shuffled: Vec<u8> = (0..2).flat_map(|b| plain.iter().copied().skip(b).step_by(2)).collect();
        for (codec, data, item) in [("zlib", &plain, ""), ("zlib+sh", &shuffled, ":2"), ("lz4+sh", &shuffled, ":2")] {
            let pack = |d: &[u8]| if codec.starts_with("zlib") { zlib(d) } else { lz4_of_literals(d) };
            let parts = [pack(&data[..50]), pack(&data[50..])];
            let read = |subblocks: &str| {
                let attrs = format!(r#"geometry="8:8:1" sampleFormat="UInt16" compression="{codec}:128{item}"{subblocks}"#);
                read_block("subblocks", &attrs, &parts.concat())
            };
            let (a, b) = (parts[0].len(), parts[1].len());
            assert_eq!(read(&format!(r#" subblocks="{a},50:{b},78""#)).unwrap(), want, "{codec}");
            for wrong in ["", " subblocks=\"1,50\"", " subblocks=\"x\"", &format!(r#" subblocks="{a},50:{b},79""#), &format!(r#" subblocks="{a},50:{},78""#, u64::MAX)] {
                assert!(read(wrong).is_err(), "{codec}{wrong}");
            }
        }
    }

    #[test]
    fn normal_storage_is_read_plane_by_plane_for_any_channel_count() {
        for channels in [2, 3, 4] {
            // sample = 1000 x channel + pixel
            let stored: Vec<u16> = (0..6 * channels).map(|i| (1000 * (i % channels) + i / channels) as u16).collect();
            let want: Vec<f32> = (0..6 * channels).map(|i| (1000 * (i / 6) + i % 6) as f32).collect();
            let attrs = format!(r#"geometry="3:2:{channels}" sampleFormat="UInt16" pixelStorage="Normal""#);
            assert_eq!(read_block("normal", &attrs, &u16_le_bytes(&stored)).unwrap(), want, "{channels} channels");
        }
    }

    /// A block in the header: the image's own `<Data>` or its text, in either encoding, wherever else data stands.
    #[test]
    fn a_block_in_the_header_is_the_images_own() {
        use base64::Engine;
        let path = scratch_path("in_header");
        let values = [100u16, 1097, 2094, 3091];
        let bytes = u16_le_bytes(&values);
        let base64 = base64::engine::general_purpose::STANDARD.encode(&bytes);
        let hex: String = bytes.iter().map(|b| format!("{b:02x}")).collect();
        let other = r#"<Metadata><Property id="p" type="ByteArray" location="embedded"><Data encoding="base64">qqqqqqqqqqo=</Data></Property></Metadata>"#;
        let image = |location: &str, content: &str| {
            format!(r#"{other}<Image geometry="2:2:1" sampleFormat="UInt16" location="{location}">{content}</Image>"#)
        };
        for (what, tag) in [
            ("base64", image("embedded", &format!(r#"<Data encoding="base64">{base64}</Data>"#))),
            ("no encoding", image("embedded", &format!("<Data>{base64}</Data>"))),
            ("hex", image("embedded", &format!("\n<Data encoding=\"hex\">\n{} {}\n</Data>\n", &hex[..6], &hex[6..]))),
            ("inline base64", image("inline:base64", &base64)),
            ("inline hex", image("inline:hex", &format!("{hex}<Resolution horizontal=\"72\"/>"))),
        ] {
            write_xisf_header_and_attachments(&path, &[tag], &[]);
            let PixelData::Float32(got) = read_xisf_image(&path).unwrap_or_else(|e| panic!("{what}: {e:#}")).1 else { panic!() };
            assert_eq!(got, values.map(f32::from), "{what}");
        }
        for tag in [
            image("embedded", ""),
            image("embedded", r#"<Data encoding="ascii85">abc</Data>"#),
            image("embedded", r#"<Data encoding="hex">6x</Data>"#),
            image("inline:hex", &hex[..15]),
            image("inline:rot13", &hex),
        ] {
            write_xisf_header_and_attachments(&path, std::slice::from_ref(&tag), &[]);
            assert!(read_xisf_image(&path).is_err(), "{tag}");
        }
        std::fs::remove_file(&path).ok();
    }

    /// Elements of the XISF namespace under a prefix are the same elements.
    #[test]
    fn a_namespace_prefix_is_read() {
        let path = scratch_path("prefix");
        let xml = concat!(
            r#"<?xml version="1.0"?><x:xisf version="1.0" xmlns:x="http://www.pixinsight.com/xisf">"#,
            r#"<x:Image geometry="2:1:1" sampleFormat="UInt16" location="attachment:4096:4">"#,
            r#"<x:FITSKeyword name="BAYERPAT" value="'RGGB'" comment=""/><x:FITSKeyword name="GAIN" value="100" comment=""/>"#,
            r#"</x:Image></x:xisf>"#,
        );
        let mut bytes = [&XISF_SIGNATURE[..], &(xml.len() as u32).to_le_bytes(), &[0; 4], xml.as_bytes()].concat();
        bytes.resize(4096, 0);
        bytes.extend([1, 0, 2, 0]);
        std::fs::write(&path, bytes).unwrap();
        let (meta, pixels) = read_xisf_image(&path).unwrap();
        let facts = crate::header::read_frame_facts(&path).unwrap();
        std::fs::remove_file(&path).ok();
        let PixelData::Float32(v) = pixels else { panic!() };
        assert_eq!((v, meta.bayer_pattern), (vec![1.0, 2.0], BayerPattern::Rggb));
        assert_eq!((facts.width, facts.gain, facts.bayerpat.as_deref()), (Some(2), Some(100.0), Some("RGGB")));
    }

    /// The facts describe the image the pixels come from, as the listing does.
    #[test]
    fn the_facts_are_of_the_image_that_is_read() {
        let path = scratch_path("facts_of_the_largest");
        let tags = [
            r#"<Image geometry="4:2:1" sampleFormat="UInt16" location="attachment:4096:16"><FITSKeyword name="EXPTIME" value="300"/></Image>"#,
            r#"<Image geometry="2:1:3" sampleFormat="Float32" location="attachment:8192:24"><ColorFilterArray pattern="RGGB" width="2" height="2"/></Image>"#,
            r#"<Image geometry="4:2:1" sampleFormat="Float32" location="attachment:8192:32"/>"#,
        ]
        .map(String::from);
        write_xisf_header_and_attachments(&path, &tags, &[(8192, &[0; 32])]);
        let facts = crate::header::read_frame_facts(&path).unwrap();
        let info = read_xisf_header_info(&path).unwrap();
        std::fs::remove_file(&path).ok();
        assert_eq!((info.width, info.sample_type, info.bayer_pattern), (4, "u16", BayerPattern::None));
        assert_eq!((facts.width, facts.height, facts.planes, facts.bitpix), (Some(4), Some(2), Some(1), Some(16)));
        assert_eq!((facts.bayerpat, facts.exptime_s), (None, Some(300.0)));
    }
}
