use std::borrow::Cow;
use std::fs::File;
use std::io::{BufRead, BufReader, Read, Seek, SeekFrom};
use std::path::Path;

use anyhow::{bail, Context, Result};
use fitsio_pure::hdu::{FitsData, Hdu, HduInfo};
use rayon::prelude::*;

use crate::stored::{Image, Layout, SampleKind};
use crate::types::{BayerPattern, DataType, FileFormat, HeaderKeyword, ImageHeader, ImageMetadata, PixelData};

const FITS_BLOCK_SIZE: usize = 2880;
const FITS_CARD_SIZE: usize = 80;

struct FitsHeader {
    bitpix: i32,
    naxis: i32,
    naxis1: usize,
    naxis2: usize,
    naxis3: usize,
    bzero: f64,
    bscale: f64,
    bayerpat: String,
    xbayroff: i32,
    ybayroff: i32,
    roworder: String,
    /// Every structural number (`BITPIX`, `NAXIS*`, `BZERO`, `BSCALE`) is a number as a whole.
    whole: bool,
}

/// The value of `card` when its keyword is `keyword` itself, not one that only begins like it (`BZERO1`).
fn get_keyword_value<'a>(card: &'a str, keyword: &str) -> Option<&'a str> {
    let (gap, value) = card.strip_prefix(keyword)?.split_once('=')?;
    gap.trim().is_empty().then(|| value.trim_start())
}

/// The number `card` states for `keyword`, a Fortran `D` exponent included. A value that is no number as a whole is read
/// by the number it begins with, if any, and clears `whole`.
fn parse_number(card: &str, keyword: &str, whole: &mut bool) -> Option<f64> {
    let text = get_keyword_value(card, keyword)?.split('/').next()?.trim();
    let parse = |s: &str| s.replace(['D', 'd'], "E").parse::<f64>().ok().filter(|v| v.is_finite());
    parse(text).or_else(|| {
        *whole = false;
        let end = text.find(|c: char| !(c.is_ascii_digit() || "+-.Ee".contains(c))).unwrap_or(text.len());
        parse(&text[..end])
    })
}

fn parse_string_keyword(card: &str, keyword: &str) -> Option<String> {
    let val = get_keyword_value(card, keyword)?;
    let val = val.trim_start_matches('\'');
    let end = val.find('\'')?;
    let s = val[..end].trim_end().to_string();
    Some(s)
}

/// Read a header up to END. With `cards_out`, every card before END is also
/// collected (as the parser saw it) for [`read_fits_header_info`].
///
/// `XBAYROFF` / `YBAYROFF` are the exception to the reader's own card parse:
/// they come from the catalog's rule (`header`, over the same header blocks:
/// `get_i32` on the key as written, the first card winning), so a quoted,
/// lower-case or repeated card means to the render, the Analysis numbers and
/// the catalog what it means to the catalog. `path` only names the file in
/// the warning.
fn read_fits_header<R: Read>(
    reader: &mut R,
    path: &Path,
    cards_out: Option<&mut Vec<String>>,
) -> Result<FitsHeader> {
    let (mut hdr, header_bytes) = scan_fits_header(reader, cards_out, usize::MAX)?;

    // The offsets by the catalog's rule; the integer-prefix values the card loop
    // read stay only if the catalog reader cannot parse this header at all. The
    // warning reaches a caller that installs a tracing subscriber (Athenaeum's
    // log); the `rustafits` binary installs none yet, so it shows nothing there.
    match crate::header::fits_bayer_offsets_of_blocks(&header_bytes) {
        Ok((x, y)) => {
            hdr.xbayroff = x.unwrap_or(0);
            hdr.ybayroff = y.unwrap_or(0);
        }
        Err(e) => tracing::warn!(
            path = %path.display(),
            error = %format!("{e:#}"),
            "catalog header parse failed; Bayer offsets from the reader"
        ),
    }

    Ok(hdr)
}

/// The one card scan of a FITS header: the values the readers decode by and the header blocks they came from, at most
/// `max_blocks` of them.
fn scan_fits_header<R: Read>(
    reader: &mut R,
    mut cards_out: Option<&mut Vec<String>>,
    max_blocks: usize,
) -> Result<(FitsHeader, Vec<u8>)> {
    let mut hdr = FitsHeader {
        bitpix: 0,
        naxis: 0,
        naxis1: 0,
        naxis2: 0,
        naxis3: 1,
        bzero: 0.0,
        bscale: 1.0,
        bayerpat: String::new(),
        xbayroff: 0,
        ybayroff: 0,
        roworder: String::new(),
        whole: true,
    };

    let mut bzero_stated = None;
    let mut whole = true;
    let mut block = [0u8; FITS_BLOCK_SIZE];
    let mut header_bytes: Vec<u8> = Vec::with_capacity(FITS_BLOCK_SIZE);
    let mut found_end = false;

    while !found_end {
        if header_bytes.len() / FITS_BLOCK_SIZE >= max_blocks {
            bail!("FITS header over {max_blocks} blocks");
        }
        reader
            .read_exact(&mut block)
            .context("Failed to read FITS header block")?;
        header_bytes.extend_from_slice(&block);

        for i in 0..(FITS_BLOCK_SIZE / FITS_CARD_SIZE) {
            let card_bytes = &block[i * FITS_CARD_SIZE..(i + 1) * FITS_CARD_SIZE];
            let card = std::str::from_utf8(card_bytes).unwrap_or("");

            if card.starts_with("END") && card.as_bytes().get(3).map_or(true, |&b| b == b' ') {
                found_end = true;
                break;
            }
            if let Some(cards) = cards_out.as_deref_mut() {
                cards.push(card.to_string());
            }

            if let Some(v) = parse_number(card, "BITPIX", &mut whole) {
                hdr.bitpix = v as i32;
            } else if let Some(v) = parse_number(card, "NAXIS", &mut whole) {
                hdr.naxis = v as i32;
            } else if let Some(v) = parse_number(card, "NAXIS1", &mut whole) {
                hdr.naxis1 = v as usize;
            } else if let Some(v) = parse_number(card, "NAXIS2", &mut whole) {
                hdr.naxis2 = v as usize;
            } else if let Some(v) = parse_number(card, "NAXIS3", &mut whole) {
                hdr.naxis3 = v as usize;
            } else if let Some(v) = parse_number(card, "BZERO", &mut whole) {
                bzero_stated = Some(v);
            } else if let Some(v) = parse_number(card, "BSCALE", &mut whole) {
                hdr.bscale = v;
            } else if let Some(v) = parse_string_keyword(card, "BAYERPAT") {
                hdr.bayerpat = v;
            } else if let Some(v) = parse_number(card, "XBAYROFF", &mut true) {
                hdr.xbayroff = v as i32;
            } else if let Some(v) = parse_number(card, "YBAYROFF", &mut true) {
                hdr.ybayroff = v as i32;
            } else if let Some(v) = parse_string_keyword(card, "ROWORDER") {
                hdr.roworder = v;
            }
        }
    }

    if hdr.bitpix == 0 {
        bail!("Missing BITPIX keyword in FITS header");
    }
    hdr.bzero = crate::scale::fits_bzero(hdr.bitpix, bzero_stated, hdr.bscale);
    hdr.whole = whole;

    Ok((hdr, header_bytes))
}

/// The most header blocks of a file that is read in rows; a longer header takes the whole-frame reader.
const LAYOUT_MAX_BLOCKS: usize = 65;

/// [`Layout::read`]: the layout of a primary image from the one header scan, or `None`.
pub(crate) fn plain_layout(reader: &mut impl Read) -> Option<Layout> {
    let (hdr, header_bytes) = scan_fits_header(reader, None, LAYOUT_MAX_BLOCKS).ok()?;
    // decoded with no second look, so every number that places or scales the pixels must be one as a whole
    if !hdr.whole {
        return None;
    }
    // A plain 2-D image, or a 3-D one with one or three planes (a debayered calibrated light).
    let ok_shape = (hdr.naxis == 2 && hdr.naxis3 == 1) || (hdr.naxis == 3 && matches!(hdr.naxis3, 1 | 3));
    if !ok_shape || check_dims(&hdr).is_err() {
        return None;
    }
    Some(Layout {
        data_offset: header_bytes.len() as u64,
        kind: SampleKind::for_bitpix(hdr.bitpix, hdr.bzero, hdr.bscale)?,
        axes: hdr.naxis as usize,
        width: hdr.naxis1,
        height: hdr.naxis2,
        planes: hdr.naxis3,
    })
}

/// The image dimensions a header must carry for the pixel and header readers.
fn check_dims(hdr: &FitsHeader) -> Result<()> {
    if hdr.naxis < 2 {
        bail!("FITS image must have at least 2 dimensions");
    }
    if hdr.naxis1 == 0 || hdr.naxis2 == 0 {
        bail!("Invalid FITS image dimensions");
    }
    // the bytes on disk and the decoded planes (4 bytes a sample) must both have a size
    let sample = (hdr.bitpix.unsigned_abs() as usize / 8).max(4);
    let size = [hdr.naxis2, hdr.naxis3.max(1), sample].iter().try_fold(hdr.naxis1, |n, &m| n.checked_mul(m));
    if size.is_none_or(|n| n > isize::MAX as usize) {
        bail!("FITS image dimensions {}x{}x{} are too large", hdr.naxis1, hdr.naxis2, hdr.naxis3);
    }
    Ok(())
}

/// The `available` bytes of data hold the image ([`check_dims`] passed). Asked before any memory is taken for it: an
/// allocation the system refuses aborts the process.
fn check_available(hdr: &FitsHeader, channels: usize, available: u64) -> Result<()> {
    let needed = hdr.naxis1 * hdr.naxis2 * channels * (hdr.bitpix.unsigned_abs() as usize / 8);
    if needed as u64 > available {
        bail!(
            "FITS image {}x{}x{channels} (BITPIX {}) needs {needed} bytes of data, the file has {available}",
            hdr.naxis1,
            hdr.naxis2,
            hdr.bitpix
        );
    }
    Ok(())
}

/// The bytes of the file from the reader's position to its end.
fn bytes_left(reader: &mut BufReader<File>) -> Result<u64> {
    let len = reader.get_ref().metadata().context("Failed to read FITS file")?.len();
    Ok(len.saturating_sub(reader.stream_position().context("Failed to read FITS file")?))
}

/// The primary header, when the file is plain FITS (not gzip) with its image
/// in the primary HDU: the in-place reader's case. `None` for everything left
/// to fitsio-pure ([`image_hdu`]): gzip, and an empty primary (`NAXIS = 0`)
/// with the image, plain or tile-compressed, in an extension.
fn plain_primary_header(
    reader: &mut BufReader<File>,
    path: &Path,
    cards_out: Option<&mut Vec<String>>,
) -> Result<Option<FitsHeader>> {
    if fitsio_pure::gzip::is_gzip(reader.fill_buf().context("Failed to read FITS file")?) {
        return Ok(None);
    }
    let hdr = read_fits_header(reader, path, cards_out)?;
    Ok((hdr.naxis != 0).then_some(hdr))
}

/// The header blocks of the image [`read_fits_image`] decodes when it is not
/// the primary of a plain file (gzip, or an image behind an empty primary;
/// a tile-compressed image's logical header); `None` for a plain primary-HDU
/// image, whose header is the file's first.
pub(crate) fn routed_image_header(path: &Path) -> Result<Option<Vec<u8>>> {
    let file = File::open(path).context("Failed to open FITS file")?;
    if plain_primary_header(&mut BufReader::new(file), path, None)?.is_some() {
        return Ok(None);
    }
    image_hdu_header(path).map(Some)
}

/// Channels, Bayer pattern and display flip implied by a header — shared by
/// the pixel reader and the header-only reader so they cannot disagree.
fn layout(hdr: &FitsHeader) -> Result<(usize, BayerPattern, bool)> {
    let channels = if hdr.naxis >= 3 && hdr.naxis3 > 0 {
        if hdr.naxis3 != 1 && hdr.naxis3 != 3 {
            bail!(
                "unsupported NAXIS3={}: expected 1 (mono) or 3 (RGB)",
                hdr.naxis3
            );
        }
        hdr.naxis3
    } else {
        1
    };

    let bayer_pattern = match hdr.bayerpat.as_str() {
        "RGGB" => BayerPattern::Rggb,
        "BGGR" => BayerPattern::Bggr,
        "GBRG" => BayerPattern::Gbrg,
        "GRBG" => BayerPattern::Grbg,
        _ => BayerPattern::None,
    };
    // BAYERPAT names the cell that starts XBAYROFF / YBAYROFF sites into the
    // stored frame; fold the offsets in so the pattern addresses pixel (0, 0).
    let bayer_pattern = super::shift_bayer_pattern(bayer_pattern, hdr.xbayroff % 2 != 0, hdr.ybayroff % 2 != 0);

    // Astronomical convention (PixInsight, ds9, Siril, AstroImageJ):
    //   ROWORDER = 'TOP-DOWN'  → row 0 is the top of the displayed image,
    //                            screen-row-0 = file-row-0, no flip needed.
    //   ROWORDER = 'BOTTOM-UP' → row 0 is the bottom; flip for display.
    //   missing                → astronomical default = bottom-up = flip.
    //
    // (Earlier versions of this code had the comparison inverted, which
    // displayed N.I.N.A. files — explicit TOP-DOWN — flipped relative to
    // PixInsight's display of the same file.)
    let flip_vertical = !hdr.roworder.eq_ignore_ascii_case("TOP-DOWN");

    Ok((channels, bayer_pattern, flip_vertical))
}

/// Header-only read: layout and every keyword, no pixel data.
pub fn read_fits_header_info(path: &Path) -> Result<ImageHeader> {
    let file = File::open(path).context("Failed to open FITS file")?;
    let mut reader = BufReader::new(file);
    let mut cards = Vec::new();
    let hdr = match plain_primary_header(&mut reader, path, Some(&mut cards))? {
        Some(hdr) => hdr,
        None => {
            cards.clear();
            read_fits_header(
                &mut image_hdu_header(path)?.as_slice(),
                path,
                Some(&mut cards),
            )?
        }
    };
    check_dims(&hdr)?;
    let (channels, bayer_pattern, flip_vertical) = layout(&hdr)?;
    let sample_type = match hdr.bitpix {
        8 => "u8",
        16 if hdr.bzero == 32768.0 && hdr.bscale == 1.0 => "u16",
        16 => "i16",
        32 if hdr.bzero == 2147483648.0 && hdr.bscale == 1.0 => "u32",
        32 => "i32",
        -32 => "f32",
        -64 => "f64",
        other => bail!("Unsupported BITPIX value: {}", other),
    };
    Ok(ImageHeader {
        format: FileFormat::Fits,
        width: hdr.naxis1,
        height: hdr.naxis2,
        channels,
        sample_type,
        bayer_pattern,
        flip_vertical,
        keywords: cards.iter().filter_map(|c| parse_card(c)).collect(),
    })
}

/// One 80-column card → keyword. `KEY     = value / comment`; string values
/// are unquoted (`''` → `'`); cards without a value indicator (COMMENT,
/// HISTORY, …) keep their text as the value; blank cards are dropped.
fn parse_card(card: &str) -> Option<HeaderKeyword> {
    let key = card.get(..8).unwrap_or(card).trim_end();
    if key.is_empty() {
        return None;
    }
    let rest = card.get(8..).unwrap_or("");
    let (value, comment) = match rest.strip_prefix('=') {
        Some(v) => {
            let v = v.trim_start();
            if let Some(quoted) = v.strip_prefix('\'') {
                let mut value = String::new();
                let mut chars = quoted.chars();
                while let Some(c) = chars.next() {
                    if c != '\'' {
                        value.push(c);
                        continue;
                    }
                    let tail = chars.as_str();
                    if let Some(after) = tail.strip_prefix('\'') {
                        value.push('\'');
                        chars = after.chars();
                    } else {
                        break;
                    }
                }
                let comment = chars.as_str().split_once('/').map_or("", |(_, c)| c.trim());
                (value.trim_end().to_string(), comment.to_string())
            } else {
                let (val, com) = v.split_once('/').unwrap_or((v, ""));
                (val.trim().to_string(), com.trim().to_string())
            }
        }
        None => (rest.trim().to_string(), String::new()),
    };
    Some(HeaderKeyword { key: key.to_string(), value, comment })
}

/// Read a FITS image. Plain FITS with the image in the primary HDU is read in
/// place; gzip (`.fits.gz`), tile-compressed (`.fz`) and extension-HDU images
/// go through fitsio-pure, then the same decoding.
pub fn read_fits_image(path: &Path) -> Result<(ImageMetadata, PixelData)> {
    let file = File::open(path).context("Failed to open FITS file")?;
    let mut reader = BufReader::new(file);

    match plain_primary_header(&mut reader, path, None)? {
        Some(hdr) => {
            let available = bytes_left(&mut reader)?;
            read_pixels(&hdr, &mut reader, available)
        }
        None => {
            let bytes = read_fits_bytes(path)?;
            let (header, data) = image_hdu(&bytes)?;
            let hdr = read_fits_header(&mut header.as_slice(), path, None)?;
            read_pixels(&hdr, &mut &*data, data.len() as u64)
        }
    }
}

/// [`crate::stored::read_stored`] for a FITS file: the image [`read_fits_image`] reads, in stored values.
pub(crate) fn read_fits_stored(path: &Path) -> Result<Image> {
    let file = File::open(path).context("Failed to open FITS file")?;
    let mut reader = BufReader::new(file);

    match plain_primary_header(&mut reader, path, None)? {
        Some(hdr) => {
            let available = bytes_left(&mut reader)?;
            stored_pixels(&hdr, &mut reader, available)
        }
        None => {
            let bytes = read_fits_bytes(path)?;
            let (header, data) = image_hdu(&bytes)?;
            let hdr = read_fits_header(&mut header.as_slice(), path, None)?;
            stored_pixels(&hdr, &mut &*data, data.len() as u64)
        }
    }
}

/// The data unit `reader` is positioned at, in stored values. It is read and decoded a piece at a time, so the raw bytes
/// of a whole frame are never held beside its samples.
fn stored_pixels<R: Read>(hdr: &FitsHeader, reader: &mut R, available: u64) -> Result<Image> {
    check_dims(hdr)?;
    let (channels, _, _) = layout(hdr)?;
    let Some(kind) = SampleKind::for_bitpix(hdr.bitpix, hdr.bzero, hdr.bscale) else {
        bail!("Unsupported BITPIX value: {}", hdr.bitpix);
    };
    check_available(hdr, channels, available)?;
    const PIECE: usize = 65536;
    let mut data = vec![0f32; hdr.naxis1 * hdr.naxis2 * channels];
    let mut raw = vec![0u8; PIECE.min(data.len()) * kind.bytes_per_sample()];
    for piece in data.chunks_mut(PIECE) {
        let bytes = &mut raw[..piece.len() * kind.bytes_per_sample()];
        reader.read_exact(bytes).context("Failed to read FITS data")?;
        kind.decode_run(bytes, 0, piece);
    }
    Ok(Image { width: hdr.naxis1, height: hdr.naxis2, channels, data })
}

/// Decode the data unit `reader` is positioned at (big-endian, as stored in
/// a plain FITS file) per `hdr`.
fn read_pixels<R: Read>(
    hdr: &FitsHeader,
    reader: &mut R,
    available: u64,
) -> Result<(ImageMetadata, PixelData)> {
    check_dims(hdr)?;
    let (channels, bayer_pattern, flip_vertical) = layout(hdr)?;
    check_available(hdr, channels, available)?;

    let num_pixels = hdr.naxis1 * hdr.naxis2 * channels;
    let bytes_per_pixel = (hdr.bitpix.unsigned_abs() as usize) / 8;
    let data_size = num_pixels * bytes_per_pixel;

    const CHUNK: usize = 65536;
    const PAR_THRESHOLD: usize = CHUNK * 2;
    let use_par = num_pixels >= PAR_THRESHOLD;

    // Same-width samples (BITPIX 16 → u16, ±32 → f32) are read straight into
    // the destination buffer and converted in place, so the raw bytes and the
    // decoded pixels never coexist (52 MB instead of 104 MB transient for a
    // 26 MP 16-bit frame). BITPIX 8 and -64 change width and keep a raw buffer.
    let (dtype, pixels) = match hdr.bitpix {
        16 => {
            let mut u16_data = vec![0u16; num_pixels];
            reader
                .read_exact(as_bytes_mut(&mut u16_data))
                .context("Failed to read FITS data")?;

            // `u16::from_be` on the in-memory sample is the file's big-endian
            // value on any host; the loops below auto-vectorize.
            let bzero = hdr.bzero;
            let bscale = hdr.bscale;
            if bzero == 32768.0 && bscale == 1.0 {
                // signed→unsigned via byte-swap + XOR 0x8000
                let convert = |d: &mut [u16]| d.iter_mut().for_each(|v| *v = u16::from_be(*v) ^ 0x8000);
                if use_par {
                    u16_data.par_chunks_mut(CHUNK).for_each(convert);
                } else {
                    convert(&mut u16_data);
                }
                (DataType::Uint16, PixelData::Uint16(u16_data))
            } else {
                // Any other zero and scale: the values they give, negatives and fractions kept. Without a BZERO card
                // (`scale::fits_bzero` lifts a stated 0) they are the signed values as written.
                let mut f32_data = vec![0f32; num_pixels];
                let convert = |s: &[u16], d: &mut [f32]| {
                    for (v, out) in s.iter().zip(d) {
                        *out = (bzero + bscale * f64::from(u16::from_be(*v) as i16)) as f32;
                    }
                };
                if use_par {
                    u16_data.par_chunks(CHUNK).zip(f32_data.par_chunks_mut(CHUNK)).for_each(|(s, d)| convert(s, d));
                } else {
                    convert(&u16_data, &mut f32_data);
                }
                (DataType::Float32, PixelData::Float32(f32_data))
            }
        }
        -32 | 32 => {
            let mut f32_data = vec![0f32; num_pixels];
            reader
                .read_exact(as_bytes_mut(&mut f32_data))
                .context("Failed to read FITS data")?;

            let bzero = hdr.bzero;
            let bscale = hdr.bscale;
            let is_float = hdr.bitpix == -32;
            let convert = |d: &mut [f32]| {
                for v in d.iter_mut() {
                    let bits = u32::from_be(v.to_bits());
                    let val = if is_float { f32::from_bits(bits) as f64 } else { bits as i32 as f64 };
                    *v = (bzero + bscale * val) as f32;
                }
            };
            if use_par {
                f32_data.par_chunks_mut(CHUNK).for_each(convert);
            } else {
                convert(&mut f32_data);
            }

            (DataType::Float32, PixelData::Float32(f32_data))
        }
        8 => {
            let raw_data = read_raw_bytes(reader, data_size)?;
            let mut u16_data = vec![0u16; num_pixels];
            let bzero = hdr.bzero;
            let bscale = hdr.bscale;

            let convert = |s: &[u8], d: &mut [u16]| {
                for i in 0..d.len() {
                    let scaled = bzero + bscale * s[i] as f64;
                    d[i] = (scaled * 256.0) as u16;
                }
            };
            if use_par {
                raw_data.par_chunks(CHUNK).zip(u16_data.par_chunks_mut(CHUNK)).for_each(|(s, d)| convert(s, d));
            } else {
                convert(&raw_data, &mut u16_data);
            }

            (DataType::Uint16, PixelData::Uint16(u16_data))
        }
        -64 => {
            let raw_data = read_raw_bytes(reader, data_size)?;
            let mut f32_data = vec![0f32; num_pixels];
            let src = &raw_data;
            let bzero = hdr.bzero;
            let bscale = hdr.bscale;

            let convert = |s: &[u8], d: &mut [f32]| {
                for i in 0..d.len() {
                    let off = i * 8;
                    let val = f64::from_be_bytes([
                        s[off], s[off + 1], s[off + 2], s[off + 3],
                        s[off + 4], s[off + 5], s[off + 6], s[off + 7],
                    ]);
                    d[i] = (bzero + bscale * val) as f32;
                }
            };
            if use_par {
                src.par_chunks(CHUNK * 8).zip(f32_data.par_chunks_mut(CHUNK)).for_each(|(s, d)| convert(s, d));
            } else {
                convert(src, &mut f32_data);
            }

            (DataType::Float32, PixelData::Float32(f32_data))
        }
        other => bail!("Unsupported BITPIX value: {}", other),
    };

    let meta = ImageMetadata {
        width: hdr.naxis1,
        height: hdr.naxis2,
        channels,
        dtype,
        bayer_pattern,
        flip_vertical,
    };

    Ok((meta, pixels))
}

fn read_raw_bytes<R: Read>(reader: &mut R, len: usize) -> Result<Vec<u8>> {
    let mut raw = vec![0u8; len];
    reader.read_exact(&mut raw).context("Failed to read FITS data")?;
    Ok(raw)
}

// Files the in-place reader does not take go through fitsio-pure, which finds
// the image HDU and, for a tile-compressed image, decompresses it. Its header
// and its data unit (big-endian, as in a plain file) are then decoded by
// `read_fits_header` and `read_pixels` — the same code, so the same keyword
// parsing, BZERO / BSCALE rules and BITPIX → u16 / f32 conversions.

/// The file's bytes, inflated if it is gzip-compressed (`.fits.gz`).
fn read_fits_bytes(path: &Path) -> Result<Vec<u8>> {
    let bytes = std::fs::read(path).context("Failed to read FITS file")?;
    if fitsio_pure::gzip::is_gzip(&bytes) {
        return fitsio_pure::gzip::decompress(&bytes)
            .context("Failed to decompress gzipped FITS file");
    }
    Ok(bytes)
}

/// The HDU holding the image: the primary if it has data axes, else the first
/// image or tile-compressed image extension.
fn find_image_hdu(fits: &FitsData) -> Result<&Hdu> {
    fits.iter()
        .find(|hdu| match &hdu.info {
            HduInfo::Primary { naxes, .. } | HduInfo::Image { naxes, .. } => !naxes.is_empty(),
            HduInfo::CompressedImage { .. } => true,
            _ => false,
        })
        .context("No image HDU in FITS file")
}

/// The header blocks [`read_fits_header`] reads for `hdu`, given its raw
/// header bytes: those bytes, or a tile-compressed image's logical header.
fn image_header(hdu: &Hdu, raw: &[u8]) -> Vec<u8> {
    if matches!(hdu.info, HduInfo::CompressedImage { .. }) {
        logical_header(raw)
    } else {
        raw.to_vec()
    }
}

/// The image HDU of a (gunzipped) FITS file: its header blocks and its data
/// unit, uncompressed and big-endian.
fn image_hdu(bytes: &[u8]) -> Result<(Vec<u8>, Cow<'_, [u8]>)> {
    let fits = fitsio_pure::hdu::parse_fits(bytes).context("Failed to parse FITS file")?;
    let hdu = find_image_hdu(&fits)?;
    let header = image_header(hdu, &bytes[hdu.header_start..hdu.data_start]);
    let data = if matches!(hdu.info, HduInfo::CompressedImage { .. }) {
        let pixels = fitsio_pure::image::read_image_data(bytes, hdu)
            .context("Failed to decompress FITS image")?;
        Cow::Owned(fitsio_pure::image::serialize_image(&pixels))
    } else {
        Cow::Borrowed(&bytes[hdu.data_start..hdu.data_start + hdu.data_len])
    };
    Ok((header, data))
}

/// [`image_hdu`]'s header alone. Only a gzipped file is read whole; otherwise
/// just the header blocks are.
fn image_hdu_header(path: &Path) -> Result<Vec<u8>> {
    let mut file = File::open(path).context("Failed to open FITS file")?;
    let mut magic = [0u8; 2];
    let gzip = file.read_exact(&mut magic).is_ok() && fitsio_pure::gzip::is_gzip(&magic);
    if gzip {
        let bytes = read_fits_bytes(path)?;
        let fits = fitsio_pure::hdu::parse_fits(&bytes).context("Failed to parse FITS file")?;
        let hdu = find_image_hdu(&fits)?;
        return Ok(image_header(hdu, &bytes[hdu.header_start..hdu.data_start]));
    }
    let len = file.metadata().context("Failed to read FITS file")?.len() as usize;
    let mut read_at = |offset: usize, buf: &mut [u8]| -> std::io::Result<()> {
        file.seek(SeekFrom::Start(offset as u64))?;
        file.read_exact(buf)
    };
    let fits = fitsio_pure::hdu::parse_fits_headers(len, |offset, buf| Ok(read_at(offset, buf)?))
        .context("Failed to parse FITS file")?;
    let hdu = find_image_hdu(&fits)?;
    let mut raw = vec![0u8; hdu.data_start - hdu.header_start];
    read_at(hdu.header_start, &mut raw).context("Failed to read FITS header block")?;
    Ok(image_header(hdu, &raw))
}

/// A tile-compressed image's header as the header of the image it stores:
/// the `Z` keywords that keep the image's structural keywords (`ZBITPIX`,
/// `ZNAXISn`, `ZSIMPLE`, …) renamed back and put first in standard order, the
/// binary table's structure and the compression parameters dropped, and every
/// other card kept in place.
fn logical_header(raw: &[u8]) -> Vec<u8> {
    let mut lead: Vec<(u8, Vec<u8>)> = Vec::new();
    let mut rest: Vec<u8> = Vec::new();
    for card in raw.chunks_exact(FITS_CARD_SIZE) {
        let key = std::str::from_utf8(&card[..8]).unwrap_or("").trim_end();
        if key == "END" {
            break;
        }
        let renamed = |name: &str| {
            let mut c = card.to_vec();
            c[..8].copy_from_slice(format!("{name:<8}").as_bytes());
            c
        };
        match key {
            "ZSIMPLE" => lead.push((0, renamed("SIMPLE"))),
            "ZTENSION" => lead.push((0, renamed("XTENSION"))),
            "ZBITPIX" => lead.push((1, renamed("BITPIX"))),
            "ZNAXIS" => lead.push((2, renamed("NAXIS"))),
            "ZPCOUNT" => lead.push((4, renamed("PCOUNT"))),
            "ZGCOUNT" => lead.push((5, renamed("GCOUNT"))),
            "ZEXTEND" => lead.push((6, renamed("EXTEND"))),
            "ZHECKSUM" => rest.extend(renamed("CHECKSUM")),
            "ZDATASUM" => rest.extend(renamed("DATASUM")),
            _ if indexed(key, "ZNAXIS") => lead.push((3, renamed(&key[1..]))),
            _ if is_table_or_compression_keyword(key) => {}
            _ => rest.extend_from_slice(card),
        }
    }
    // Stable: NAXIS1, NAXIS2, … keep their order.
    lead.sort_by_key(|(rank, _)| *rank);
    let mut out: Vec<u8> = lead.into_iter().flat_map(|(_, card)| card).collect();
    out.extend(rest);
    out.extend(format!("{:<width$}", "END", width = FITS_CARD_SIZE).bytes());
    out.resize(out.len().div_ceil(FITS_BLOCK_SIZE) * FITS_BLOCK_SIZE, b' ');
    out
}

/// `key` is `prefix` followed by an axis / column number.
fn indexed(key: &str, prefix: &str) -> bool {
    key.strip_prefix(prefix)
        .is_some_and(|n| !n.is_empty() && n.bytes().all(|b| b.is_ascii_digit()))
}

/// Keywords of a compressed image's binary table, or of its compression, that
/// describe nothing in the image itself.
fn is_table_or_compression_keyword(key: &str) -> bool {
    matches!(
        key,
        "XTENSION"
            | "BITPIX"
            | "NAXIS"
            | "PCOUNT"
            | "GCOUNT"
            | "TFIELDS"
            | "THEAP"
            | "CHECKSUM"
            | "DATASUM"
            | "ZIMAGE"
            | "ZCMPTYPE"
            | "ZQUANTIZ"
            | "ZDITHER0"
            | "ZMASKCMP"
            | "ZBLANK"
            | "ZSCALE"
            | "ZZERO"
    ) || [
        "NAXIS", "TTYPE", "TFORM", "TUNIT", "TNULL", "TSCAL", "TZERO", "TDIM", "ZTILE", "ZNAME",
        "ZVAL",
    ]
    .iter()
    .any(|prefix| indexed(key, prefix))
}

/// Marker for plain sample types that may be filled byte-wise from a file.
trait PlainSample: Copy {}
impl PlainSample for u16 {}
impl PlainSample for f32 {}

/// View a sample buffer as its raw bytes, to `read_exact` into it directly.
fn as_bytes_mut<T: PlainSample>(data: &mut [T]) -> &mut [u8] {
    // SAFETY: u16 and f32 have no padding and every bit pattern is a valid
    // value, u8 has alignment 1, and the length covers exactly the same bytes.
    unsafe { std::slice::from_raw_parts_mut(data.as_mut_ptr().cast::<u8>(), std::mem::size_of_val(data)) }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Formats a single 80-byte FITS header card: an 8-char keyword field,
    /// `= `, then the value, right-padded with spaces to `FITS_CARD_SIZE`.
    fn make_card(keyword: &str, value: impl std::fmt::Display) -> String {
        let mut card = format!("{:<8}= {}", keyword, value);
        card.truncate(FITS_CARD_SIZE);
        format!("{:<width$}", card, width = FITS_CARD_SIZE)
    }

    /// Concatenates cards, appends an END card, then pads with spaces to a
    /// multiple of `FITS_BLOCK_SIZE` (the reader always reads full blocks).
    fn build_header_block(cards: &[String]) -> Vec<u8> {
        let mut bytes: Vec<u8> = cards.iter().flat_map(|c| c.bytes()).collect();
        bytes.extend(format!("{:<width$}", "END", width = FITS_CARD_SIZE).bytes());
        let rem = bytes.len() % FITS_BLOCK_SIZE;
        if rem != 0 {
            bytes.extend(std::iter::repeat(b' ').take(FITS_BLOCK_SIZE - rem));
        }
        bytes
    }

    /// Writes a minimal synthetic 16-bit FITS file (2x2xNAXIS3, zero-filled
    /// pixel data) with the given NAXIS/NAXIS3 to a temp path for testing.
    fn write_synthetic_fits(path: &Path, naxis: i32, naxis3: i32) {
        let cards = vec![
            make_card("SIMPLE", "T"),
            make_card("BITPIX", 16),
            make_card("NAXIS", naxis),
            make_card("NAXIS1", 2),
            make_card("NAXIS2", 2),
            make_card("NAXIS3", naxis3),
        ];
        let mut bytes = build_header_block(&cards);
        let channels = if naxis >= 3 { naxis3.max(1) as usize } else { 1 };
        let pixel_bytes = 2 * 2 * channels * 2; // BITPIX=16 -> 2 bytes/pixel
        bytes.extend(std::iter::repeat(0u8).take(pixel_bytes));
        std::fs::write(path, bytes).expect("failed to write synthetic FITS test file");
    }

    #[test]
    fn read_fits_image_rejects_invalid_naxis3() {
        let path = std::env::temp_dir()
            .join(format!("rustafits_test_naxis3_invalid_{}.fits", std::process::id()));
        write_synthetic_fits(&path, 3, 5);

        let result = read_fits_image(&path);
        let _ = std::fs::remove_file(&path);

        match result {
            Ok(_) => panic!("NAXIS3=5 must be rejected, not silently accepted"),
            Err(err) => assert!(
                err.to_string().contains("NAXIS3=5"),
                "unexpected error message: {err}"
            ),
        }
    }

    #[test]
    fn read_fits_image_accepts_naxis3_rgb() {
        let path = std::env::temp_dir()
            .join(format!("rustafits_test_naxis3_rgb_{}.fits", std::process::id()));
        write_synthetic_fits(&path, 3, 3);

        let result = read_fits_image(&path);
        let _ = std::fs::remove_file(&path);

        assert!(result.is_ok(), "NAXIS3=3 must still parse: {:?}", result.err());
    }

    #[test]
    fn parse_card_reads_values_strings_and_commentary() {
        let card = |s: &str| format!("{s:<80}");
        let kw = parse_card(&card("EXPTIME =                300.0 / [s] Exposure time")).unwrap();
        assert_eq!((kw.key.as_str(), kw.value.as_str(), kw.comment.as_str()), ("EXPTIME", "300.0", "[s] Exposure time"));
        let kw = parse_card(&card("FILTER  = 'Ha      '           / Filter name")).unwrap();
        assert_eq!((kw.value.as_str(), kw.comment.as_str()), ("Ha", "Filter name"));
        let kw = parse_card(&card("OBJECT  = 'O''Neil / A'")).unwrap();
        assert_eq!((kw.value.as_str(), kw.comment.as_str()), ("O'Neil / A", ""), "'' escape and a slash inside the string");
        let kw = parse_card(&card("HISTORY Calibrated with darks")).unwrap();
        assert_eq!((kw.key.as_str(), kw.value.as_str()), ("HISTORY", "Calibrated with darks"));
        assert!(parse_card(&card("")).is_none(), "blank card");
    }

    #[test]
    fn header_info_agrees_with_the_pixel_reader() {
        let mut bytes = build_header_block(&[
            make_card("SIMPLE", "T"),
            make_card("BITPIX", 16),
            make_card("NAXIS", 2),
            make_card("NAXIS1", 4),
            make_card("NAXIS2", 3),
            make_card("BZERO", 32768),
            make_card("BAYERPAT", "'GRBG'"),
            make_card("EXPTIME", "120.0 / seconds"),
        ]);
        bytes.extend(std::iter::repeat(0u8).take(2880));
        let path = std::env::temp_dir().join(format!("rustafits-hdr-{}.fits", std::process::id()));
        std::fs::write(&path, &bytes).unwrap();

        let info = read_fits_header_info(&path).unwrap();
        let (meta, _) = read_fits_image(&path).unwrap();
        std::fs::remove_file(&path).ok();
        assert_eq!((info.width, info.height, info.channels), (meta.width, meta.height, meta.channels));
        assert_eq!((info.bayer_pattern, info.flip_vertical), (meta.bayer_pattern, meta.flip_vertical));
        assert_eq!(info.sample_type, "u16");
        assert_eq!(info.get("exptime"), Some("120.0"));
        assert_eq!(info.get("BAYERPAT"), Some("GRBG"));
        assert_eq!(info.keywords.len(), 8);
    }

    /// Writes an unsigned 16-bit (BZERO 32768) top-down CFA FITS with the given
    /// BAYERPAT and, when `offsets` is set, XBAYROFF / YBAYROFF.
    fn write_cfa_fits(path: &Path, width: usize, height: usize, bayerpat: &str, offsets: Option<(i32, i32)>, data: &[u16]) {
        assert_eq!(data.len(), width * height);
        let mut cards = vec![
            make_card("SIMPLE", "T"),
            make_card("BITPIX", 16),
            make_card("NAXIS", 2),
            make_card("NAXIS1", width),
            make_card("NAXIS2", height),
            make_card("BZERO", 32768),
            make_card("BAYERPAT", format!("'{bayerpat}'")),
            make_card("ROWORDER", "'TOP-DOWN'"),
        ];
        if let Some((x, y)) = offsets {
            cards.push(make_card("XBAYROFF", format!("{x} / Bayer pattern X axis offset")));
            cards.push(make_card("YBAYROFF", format!("{y} / Bayer pattern Y axis offset")));
        }
        let mut bytes = build_header_block(&cards);
        for v in data {
            bytes.extend(((*v as i32 - 32768) as i16).to_be_bytes());
        }
        bytes.resize(bytes.len().div_ceil(FITS_BLOCK_SIZE) * FITS_BLOCK_SIZE, 0);
        std::fs::write(path, bytes).expect("failed to write synthetic FITS test file");
    }

    #[test]
    fn bayer_offsets_fold_into_the_pattern() {
        use BayerPattern as P;
        // (BAYERPAT, [pattern at (0,0), (1,0), (0,1), (1,1) offsets]): an odd
        // XBAYROFF swaps the cell's columns, an odd YBAYROFF its rows.
        let table = [
            ("RGGB", [P::Rggb, P::Grbg, P::Gbrg, P::Bggr]),
            ("GRBG", [P::Grbg, P::Rggb, P::Bggr, P::Gbrg]),
            ("GBRG", [P::Gbrg, P::Bggr, P::Rggb, P::Grbg]),
            ("BGGR", [P::Bggr, P::Gbrg, P::Grbg, P::Rggb]),
        ];
        let path = std::env::temp_dir().join(format!("rustafits_test_bayroff_{}.fits", std::process::id()));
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
                write_cfa_fits(&path, 4, 2, bayerpat, offsets, &[0; 8]);
                let info = read_fits_header_info(&path).unwrap();
                let (meta, _) = read_fits_image(&path).unwrap();
                assert_eq!(meta.bayer_pattern, want, "BAYERPAT {bayerpat}, offsets {offsets:?}");
                assert_eq!(info.bayer_pattern, want, "header-only read, BAYERPAT {bayerpat}, offsets {offsets:?}");
            }
        }
        std::fs::remove_file(&path).ok();
    }

    /// A 4 x 2 unsigned 16-bit top-down CFA FITS with BAYERPAT 'RGGB' whose
    /// `extra` cards are written verbatim (padded to 80 columns), so a card
    /// can be quoted, repeated or lower-case. Returns the header bytes, the
    /// very bytes Athenaeum's catalog reads.
    fn write_cfa_fits_raw(path: &Path, extra: &[&str]) -> Vec<u8> {
        let mut cards = vec![
            make_card("SIMPLE", "T"),
            make_card("BITPIX", 16),
            make_card("NAXIS", 2),
            make_card("NAXIS1", 4),
            make_card("NAXIS2", 2),
            make_card("BZERO", 32768),
            make_card("BAYERPAT", "'RGGB'"),
            make_card("ROWORDER", "'TOP-DOWN'"),
        ];
        cards.extend(extra.iter().map(|c| format!("{c:<width$}", width = FITS_CARD_SIZE)));
        let header = build_header_block(&cards);
        let mut bytes = header.clone();
        bytes.extend([0u8; 4 * 2 * 2]);
        bytes.resize(bytes.len().div_ceil(FITS_BLOCK_SIZE) * FITS_BLOCK_SIZE, 0);
        std::fs::write(path, bytes).expect("failed to write synthetic FITS test file");
        header
    }

    /// The pattern both readers (pixel and header-only) report for `path`.
    fn both_readers_pattern(path: &Path, what: &str) -> BayerPattern {
        let (meta, _) = read_fits_image(path).unwrap();
        let info = read_fits_header_info(path).unwrap();
        assert_eq!(meta.bayer_pattern, info.bayer_pattern, "pixel and header-only reads disagree, {what}");
        meta.bayer_pattern
    }

    #[test]
    fn quoted_bayer_offsets_fold_like_the_catalog() {
        use BayerPattern as P;
        let path = std::env::temp_dir().join(format!("rustafits_test_quoted_bayroff_{}.fits", std::process::id()));
        let cases: [(&[&str], BayerPattern); 5] = [
            (&["XBAYROFF= '1'"], P::Grbg),
            (&["YBAYROFF= '1'"], P::Gbrg),
            (&["XBAYROFF= '1'", "YBAYROFF= '1'"], P::Bggr),
            (&["XBAYROFF= '1       ' / padded and commented", "YBAYROFF= '0'"], P::Grbg),
            (&["XBAYROFF= '2'", "YBAYROFF= '3'"], P::Gbrg),
        ];
        for (cards, want) in cases {
            write_cfa_fits_raw(&path, cards);
            assert_eq!(both_readers_pattern(&path, &format!("{cards:?}")), want, "{cards:?}");
        }
        std::fs::remove_file(&path).ok();
    }

    /// The offsets are what Athenaeum's catalog reads from the same header
    /// bytes (`FitsHeader::get_i32`, the first of a repeated card, any case,
    /// a fraction truncated), folded into the pattern; the expected values
    /// are computed by that reader, never written by hand, so the test pins
    /// the parity.
    #[test]
    fn bayer_offsets_follow_the_catalog_rule_on_unusual_cards() {
        use BayerPattern as P;
        let path = std::env::temp_dir().join(format!("rustafits_test_catalog_bayroff_{}.fits", std::process::id()));
        let cases: &[&[&str]] = &[
            &["XBAYROFF= 1 / Bayer pattern X axis offset", "YBAYROFF= 0 / Bayer pattern Y axis offset"],
            &["XBAYROFF= 0", "XBAYROFF= 1"],
            &["XBAYROFF= 1", "XBAYROFF= 0"],
            &["YBAYROFF= 0", "YBAYROFF= 1", "XBAYROFF= '1'"],
            &["xbayroff= 1"],
            &["xbayroff = 1"],
            &["Ybayroff= 1"],
            &["XBAYROFF= 1.0"],
            &["XBAYROFF= 0.6", "YBAYROFF= 1.9"],
            &["XBAYROFF= 0.1E1"],
            &["XBAYROFF= 1D0"],
            &["XBAYROFF= -1", "YBAYROFF= +1"],
            &["XBAYROFF= 1 / comment", "YBAYROFF= -1"],
        ];
        let mut seen = Vec::new();
        for cards in cases {
            let header = write_cfa_fits_raw(&path, cards);
            let (x, y) = crate::header::fits_bayer_offsets_of_blocks(&header).unwrap();
            let (x, y) = (x.unwrap_or(0), y.unwrap_or(0));
            let want = super::super::shift_bayer_pattern(P::Rggb, x % 2 != 0, y % 2 != 0);
            assert_eq!(
                both_readers_pattern(&path, &format!("{cards:?}")),
                want,
                "{cards:?}: the catalog reads XBAYROFF {x}, YBAYROFF {y}"
            );
            if !seen.contains(&want) {
                seen.push(want);
            }
        }
        assert!(seen.len() >= 3, "the cases must exercise several patterns, saw {seen:?}");

        // The plain card keeps today's result.
        write_cfa_fits_raw(&path, &["XBAYROFF= 1 / Bayer pattern X axis offset", "YBAYROFF= 0"]);
        assert_eq!(both_readers_pattern(&path, "plain card"), P::Grbg);
        std::fs::remove_file(&path).ok();
    }

    /// A header of two blocks with the offset card in the second one: the
    /// catalog parse must see every block the reader read, not only the first.
    /// The expected value is the catalog reader's on the same bytes.
    #[test]
    fn bayer_offsets_in_the_second_header_block_follow_the_catalog() {
        use BayerPattern as P;
        let path = std::env::temp_dir().join(format!("rustafits_test_block2_bayroff_{}.fits", std::process::id()));
        // 8 base cards + 40 filler cards fill block 1 (36 cards) and spill into block 2.
        let mut cards: Vec<String> = (0..40).map(|i| format!("FILLER{i:02}= {i}")).collect();
        cards.push("XBAYROFF= '1'".to_string());
        let cards: Vec<&str> = cards.iter().map(String::as_str).collect();
        let header = write_cfa_fits_raw(&path, &cards);

        assert_eq!(header.len(), 2 * FITS_BLOCK_SIZE, "the premise: the header has two blocks");
        assert!(
            !String::from_utf8_lossy(&header[..FITS_BLOCK_SIZE]).contains("XBAYROFF"),
            "the premise: the offset card is not in the first block"
        );
        let (x, y) = crate::header::fits_bayer_offsets_of_blocks(&header).unwrap();
        let (x, y) = (x.unwrap_or(0), y.unwrap_or(0));
        assert_eq!((x, y), (1, 0), "the premise: the catalog reads the card in block 2");
        let want = super::super::shift_bayer_pattern(P::Rggb, x % 2 != 0, y % 2 != 0);
        assert_eq!(want, P::Grbg);
        assert_eq!(both_readers_pattern(&path, "offset card in the second header block"), want);
        std::fs::remove_file(&path).ok();
    }

    /// A header the reader parses to its END but the catalog reader does not
    /// (an END card with text in columns 5-8 is not END to the catalog)
    /// keeps the reader's own integer-prefix offsets and logs the failure.
    #[test]
    fn bayer_offsets_fall_back_to_the_reader_when_the_catalog_parse_fails() {
        use BayerPattern as P;
        let path = std::env::temp_dir().join(format!("rustafits_test_fallback_bayroff_{}.fits", std::process::id()));
        // build_header_block appends the well-formed END after these cards;
        // the file is cut at the malformed one instead.
        let mut cards = vec![
            make_card("SIMPLE", "T"),
            make_card("BITPIX", 16),
            make_card("NAXIS", 2),
            make_card("NAXIS1", 4),
            make_card("NAXIS2", 2),
            make_card("BZERO", 32768),
            make_card("BAYERPAT", "'RGGB'"),
            make_card("XBAYROFF", 1),
            make_card("YBAYROFF", 1),
        ];
        cards.push(format!("{:<width$}", "END  x", width = FITS_CARD_SIZE));
        let mut bytes: Vec<u8> = cards.iter().flat_map(|c| c.bytes()).collect();
        bytes.resize(FITS_BLOCK_SIZE, b' ');
        bytes.extend([0u8; 4 * 2 * 2]);
        bytes.resize(2 * FITS_BLOCK_SIZE, 0);
        std::fs::write(&path, bytes).unwrap();
        assert!(
            crate::header::fits_bayer_offsets_of_blocks(&std::fs::read(&path).unwrap()[..FITS_BLOCK_SIZE]).is_err(),
            "the premise: the catalog reader does not find an END in this header"
        );

        let mut got = None;
        let logs = crate::test_support::captured_logs(|| got = Some(both_readers_pattern(&path, "fallback")));
        std::fs::remove_file(&path).ok();
        assert_eq!(got, Some(P::Bggr), "the reader's own offsets (1, 1) fold RGGB into BGGR");
        assert!(logs.contains("catalog header parse failed; Bayer offsets from the reader"), "{logs}");
        assert!(logs.contains("WARN") && logs.contains("rustafits_test_fallback_bayroff_"), "the warning names the path: {logs}");
    }

    /// A star lit only on the red sites of the sensor renders red, whichever
    /// (BAYERPAT, XBAYROFF, YBAYROFF) spelling describes that sensor — with
    /// the super-pixel and the VNG debayer.
    #[test]
    fn red_star_stays_red_for_every_bayer_offset() {
        let (w, h) = (32usize, 32usize);
        let path = std::env::temp_dir().join(format!("rustafits_test_red_star_{}.fits", std::process::id()));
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
                write_cfa_fits(&path, w, h, bayerpat, Some((xoff as i32, yoff as i32)), &data);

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

    /// Writes a BITPIX 16 FITS (width x height, mono) with the given stored samples (big-endian signed) and the
    /// `BZERO` card `bzero`, or none.
    fn write_bitpix16(path: &Path, width: usize, height: usize, stored: &[i16], bzero: Option<i32>) {
        assert_eq!(stored.len(), width * height);
        let mut cards = vec![
            make_card("SIMPLE", "T"),
            make_card("BITPIX", 16),
            make_card("NAXIS", 2),
            make_card("NAXIS1", width),
            make_card("NAXIS2", height),
            make_card("BSCALE", 1),
            make_card("ROWORDER", "'TOP-DOWN'"),
        ];
        cards.extend(bzero.map(|z| make_card("BZERO", z)));
        let mut bytes = build_header_block(&cards);
        for v in stored {
            bytes.extend(v.to_be_bytes());
        }
        let rem = bytes.len() % FITS_BLOCK_SIZE;
        if rem != 0 {
            bytes.extend(std::iter::repeat(0u8).take(FITS_BLOCK_SIZE - rem));
        }
        std::fs::write(path, bytes).expect("failed to write synthetic FITS test file");
    }

    /// BITPIX 16 with no BZERO: the stored signed values as written, however many are negative.
    #[test]
    fn bitpix16_without_bzero_reads_the_signed_values_as_written() {
        for (name, stored) in [
            ("mostly_negative", (0..1000).map(|i| -30000 + i as i16).collect::<Vec<i16>>()),
            ("few_negative", (0..1000).map(|i| if i % 250 == 3 { -5 } else { 100 + (i % 901) as i16 }).collect()),
            ("ends", (0..1000).map(|i| [i16::MIN, -1, 0, i16::MAX][i % 4]).collect()),
        ] {
            let path =
                std::env::temp_dir().join(format!("rustafits_test_b16z0_{name}_{}.fits", std::process::id()));
            write_bitpix16(&path, 100, 10, &stored, None);
            let result = read_fits_image(&path);
            let _ = std::fs::remove_file(&path);
            let PixelData::Float32(out) = result.expect("read failed").1 else { panic!("{name}: expected Float32") };
            assert!(out.iter().zip(&stored).all(|(&got, &v)| got == f32::from(v)), "{name}: {:?}", &out[..5]);
        }
    }

    /// A stated BZERO 0 is data stored less 32768: the same u16 samples as its BZERO 32768 twin.
    #[test]
    fn bitpix16_stated_bzero0_reads_as_bzero32768() {
        let stored: Vec<i16> = (0..1000).map(|i| [i16::MIN, -1, 0, i16::MAX, -28913][i % 5]).collect();
        let read = |zero: i32| {
            let path = std::env::temp_dir().join(format!("rustafits_test_b16_{zero}_{}.fits", std::process::id()));
            write_bitpix16(&path, 100, 10, &stored, Some(zero));
            let pixels = read_fits_image(&path).expect("read failed").1;
            let header = read_fits_header_info(&path).expect("header failed");
            let _ = std::fs::remove_file(&path);
            let PixelData::Uint16(out) = pixels else { panic!("BZERO {zero}: expected Uint16") };
            (out, header.sample_type)
        };
        let (zero, twin) = (read(0), read(32768));
        assert_eq!(zero, twin);
        assert_eq!((zero.1, &zero.0[..5]), ("u16", &[0, 32767, 32768, 65535, 3855][..]));
    }

    #[test]
    fn bitpix16_with_another_zero_or_scale_keeps_its_values() {
        let stored: Vec<i16> = (0..1000).map(|i| [i16::MIN, -1, 0, 1, i16::MAX, -31568][i % 6]).collect();
        for (zero, scale) in [(100.0, 1.0), (40.0, 0.001), (32768.0, 2.0), (-7.5, 1.0)] {
            let path = scratch(&format!("b16_{zero}_{scale}"));
            let mut cards = image_cards(16, &[100, 10]);
            cards.extend([make_card("BZERO", zero), make_card("BSCALE", scale)]);
            let mut bytes = build_header_block(&cards);
            bytes.extend(stored.iter().flat_map(|v| v.to_be_bytes()));
            std::fs::write(&path, bytes).unwrap();
            let (meta, pixels) = read_fits_image(&path).unwrap();
            std::fs::remove_file(&path).ok();
            let PixelData::Float32(out) = pixels else { panic!("BZERO {zero} BSCALE {scale}: expected Float32") };
            assert!(meta.dtype == DataType::Float32);
            assert!(out.iter().zip(&stored).all(|(&got, &v)| got == (zero + scale * f64::from(v)) as f32), "{:?}", &out[..6]);
        }
    }

    fn scratch(name: &str) -> std::path::PathBuf {
        std::env::temp_dir().join(format!("rustafits_test_{name}_{}.fits", std::process::id()))
    }

    fn image_cards(bitpix: i32, axes: &[usize]) -> Vec<String> {
        let mut cards = vec![make_card("SIMPLE", "T"), make_card("BITPIX", bitpix), make_card("NAXIS", axes.len())];
        cards.extend(axes.iter().enumerate().map(|(i, n)| make_card(&format!("NAXIS{}", i + 1), n)));
        cards
    }

    /// The padding after the last sample says nothing about the image: a file cut inside it is whole.
    #[test]
    fn a_file_cut_inside_its_last_padding_is_read() {
        let path = scratch("cut_padding");
        let mut bytes = build_header_block(&image_cards(16, &[10, 10]));
        bytes.extend((0..100i16).flat_map(i16::to_be_bytes));
        for padding in [0, 1, FITS_BLOCK_SIZE - 201, FITS_BLOCK_SIZE - 200] {
            let mut file = bytes.clone();
            file.resize(bytes.len() + padding, 0);
            std::fs::write(&path, &file).unwrap();
            let PixelData::Float32(out) = read_fits_image(&path).unwrap().1 else { panic!("signed samples read as floats") };
            assert!(out.iter().enumerate().all(|(i, &v)| v == i as f32), "{padding} bytes of padding");
            assert_eq!(read_fits_stored(&path).unwrap().data, out);
        }
        std::fs::write(&path, &bytes[..bytes.len() - 1]).unwrap();
        let err = format!("{:#}", read_fits_image(&path).err().unwrap());
        assert!(err.contains("needs 200 bytes of data, the file has 199"), "{err}");
        std::fs::remove_file(&path).ok();
    }

    /// A header may state any size: what the file cannot hold is an error before any memory is taken for it (an
    /// allocation the system refuses aborts the process).
    #[test]
    fn a_size_the_file_cannot_hold_is_an_error() {
        let path = scratch("huge");
        for bitpix in [8, 16, 32, -32, -64] {
            let mut bytes = build_header_block(&image_cards(bitpix, &[1_500_000_000, 1_500_000_000]));
            bytes.extend([0u8; FITS_BLOCK_SIZE]);
            std::fs::write(&path, &bytes).unwrap();
            for err in [read_fits_image(&path).err().unwrap(), read_fits_stored(&path).err().unwrap()] {
                let text = format!("{err:#}");
                assert!(text.contains("1500000000x1500000000"), "BITPIX {bitpix}: {text}");
                // eight bytes a sample are more than an address holds
                assert!(text.contains(if bitpix == -64 { "too large" } else { "the file has 2880" }), "BITPIX {bitpix}: {text}");
            }
        }
        std::fs::remove_file(&path).ok();
    }

    /// Stored samples of a synthetic image, as a plain FITS data unit holds them.
    enum Stored {
        I16(Vec<i16>),
        F32(Vec<f32>),
    }

    impl Stored {
        fn bitpix(&self) -> i32 {
            match self {
                Stored::I16(_) => 16,
                Stored::F32(_) => -32,
            }
        }

        fn be_bytes(&self) -> Vec<u8> {
            match self {
                Stored::I16(v) => v.iter().flat_map(|s| s.to_be_bytes()).collect(),
                Stored::F32(v) => v.iter().flat_map(|s| s.to_be_bytes()).collect(),
            }
        }

        /// One tile-compressed image extension: RICE_1 for integers, lossless
        /// GZIP_2 for floats.
        fn compress(&self, naxes: &[usize], extra: &[fitsio_pure::header::Card]) -> Vec<u8> {
            use fitsio_pure::compress::{compress_image_hdu, TileCompression};
            match self {
                Stored::I16(v) => compress_image_hdu(naxes, v, &TileCompression::rice(), extra),
                Stored::F32(v) => {
                    compress_image_hdu(naxes, v, &TileCompression::gzip2().lossless(), extra)
                }
            }
            .expect("tile compression failed")
        }
    }

    /// A synthetic image: axes (NAXIS1 first), the cards after the structural
    /// ones, and the stored samples.
    struct Synthetic {
        naxes: Vec<usize>,
        cards: Vec<String>,
        stored: Stored,
    }

    impl Synthetic {
        /// `first` (SIMPLE or XTENSION), BITPIX, NAXIS, NAXISn.
        fn structural(&self, first: String) -> Vec<String> {
            let mut cards = vec![
                first,
                make_card("BITPIX", self.stored.bitpix()),
                make_card("NAXIS", self.naxes.len()),
            ];
            cards.extend(
                self.naxes
                    .iter()
                    .enumerate()
                    .map(|(i, n)| make_card(&format!("NAXIS{}", i + 1), n)),
            );
            cards
        }

        fn data_unit(&self) -> Vec<u8> {
            let mut data = self.stored.be_bytes();
            data.resize(data.len().div_ceil(FITS_BLOCK_SIZE) * FITS_BLOCK_SIZE, 0);
            data
        }

        /// The image in the primary HDU: the in-place reader's file.
        fn plain(&self) -> Vec<u8> {
            let mut cards = self.structural(make_card("SIMPLE", "T"));
            cards.extend(self.cards.iter().cloned());
            let mut bytes = build_header_block(&cards);
            bytes.extend(self.data_unit());
            bytes
        }

        /// The image in an IMAGE extension behind an empty primary.
        fn in_extension(&self) -> Vec<u8> {
            let mut cards = self.structural(make_card("XTENSION", "'IMAGE   '"));
            cards.extend([make_card("PCOUNT", 0), make_card("GCOUNT", 1)]);
            cards.extend(self.cards.iter().cloned());
            let mut bytes = empty_primary();
            bytes.extend(build_header_block(&cards));
            bytes.extend(self.data_unit());
            bytes
        }

        /// The same stored samples and keywords, tile-compressed (`.fz`).
        fn tile_compressed(&self) -> Vec<u8> {
            let extra: Vec<_> = self
                .cards
                .iter()
                .map(|c| fitsio_pure::header::parse_card(c.as_bytes().try_into().unwrap()).unwrap())
                .collect();
            let mut bytes = empty_primary();
            bytes.extend(self.stored.compress(&self.naxes, &extra));
            bytes
        }
    }

    fn empty_primary() -> Vec<u8> {
        build_header_block(&[
            make_card("SIMPLE", "T"),
            make_card("BITPIX", 8),
            make_card("NAXIS", 0),
            make_card("EXTEND", "T"),
        ])
    }

    fn gzip(bytes: &[u8]) -> Vec<u8> {
        use std::io::Write;
        let mut enc = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
        enc.write_all(bytes).unwrap();
        enc.finish().unwrap()
    }

    /// Metadata as a comparable tuple (`ImageMetadata` has no `PartialEq`).
    fn meta_tuple(m: &ImageMetadata) -> (usize, usize, usize, DataType, BayerPattern, bool) {
        (
            m.width,
            m.height,
            m.channels,
            m.dtype,
            m.bayer_pattern,
            m.flip_vertical,
        )
    }

    /// Pixels as bit patterns, so NaN compares equal to itself.
    fn pixel_bits(p: &PixelData) -> (DataType, Vec<u32>) {
        match p {
            PixelData::Uint16(v) => (DataType::Uint16, v.iter().map(|&s| s as u32).collect()),
            PixelData::Float32(v) => (DataType::Float32, v.iter().map(|s| s.to_bits()).collect()),
        }
    }

    /// Keywords minus the ones that differ by HDU kind, not by image. Numbers
    /// compare by value: fitsio-pure's writer spells `120.0` `1.2…E2`.
    fn image_keywords(h: &ImageHeader) -> Vec<(String, String)> {
        h.keywords
            .iter()
            .filter(|k| !matches!(k.key.as_str(), "SIMPLE" | "XTENSION" | "PCOUNT" | "GCOUNT"))
            .map(|k| {
                (
                    k.key.clone(),
                    k.value
                        .parse::<f64>()
                        .map_or_else(|_| k.value.clone(), |v| v.to_string()),
                )
            })
            .collect()
    }

    /// The gzipped, extension-HDU and tile-compressed (plain and gzipped)
    /// forms of `img` read exactly as its plain form does through the
    /// in-place reader: metadata, PixelData variant, every pixel's bits, and
    /// the header-only read with its keywords.
    fn assert_other_forms_match_plain(name: &str, img: &Synthetic) -> (ImageMetadata, PixelData) {
        let dir = std::env::temp_dir();
        let id = std::process::id();
        let plain_path = dir.join(format!("rustafits_test_{name}_{id}.fits"));
        std::fs::write(&plain_path, img.plain()).unwrap();
        let (want_meta, want_pixels) = read_fits_image(&plain_path).unwrap();
        let want_info = read_fits_header_info(&plain_path).unwrap();
        std::fs::remove_file(&plain_path).ok();

        let fz = img.tile_compressed();
        let forms = [
            ("fits.gz", gzip(&img.plain())),
            ("ext.fits", img.in_extension()),
            ("fz", fz.clone()),
            ("fz.gz", gzip(&fz)),
        ];
        for (suffix, bytes) in forms {
            let path = dir.join(format!("rustafits_test_{name}_{id}.{suffix}"));
            std::fs::write(&path, bytes).unwrap();
            let read = read_fits_image(&path);
            let info = read_fits_header_info(&path);
            std::fs::remove_file(&path).ok();
            let (meta, pixels) = read.unwrap_or_else(|e| panic!("{name}.{suffix}: {e:#}"));
            let info = info.unwrap_or_else(|e| panic!("{name}.{suffix} header: {e:#}"));
            assert_eq!(
                meta_tuple(&meta),
                meta_tuple(&want_meta),
                "{name}.{suffix} metadata"
            );
            assert!(
                pixel_bits(&pixels) == pixel_bits(&want_pixels),
                "{name}.{suffix} pixels"
            );
            assert_eq!(
                (
                    info.width,
                    info.height,
                    info.channels,
                    info.sample_type,
                    info.bayer_pattern,
                    info.flip_vertical
                ),
                (
                    want_info.width,
                    want_info.height,
                    want_info.channels,
                    want_info.sample_type,
                    want_info.bayer_pattern,
                    want_info.flip_vertical
                ),
                "{name}.{suffix} header layout"
            );
            assert_eq!(
                image_keywords(&info),
                image_keywords(&want_info),
                "{name}.{suffix} keywords"
            );
        }
        (want_meta, want_pixels)
    }

    #[test]
    fn compressed_and_extension_u16_match_plain() {
        let (w, h) = (37, 23);
        // Unsigned 16-bit over the whole range, stored with BZERO 32768.
        let values: Vec<u16> = (0..w * h).map(|i| (i * 7919 % 65536) as u16).collect();
        let img = Synthetic {
            naxes: vec![w, h],
            cards: vec![
                make_card("BZERO", 32768),
                make_card("BSCALE", 1),
                make_card("EXPTIME", "120.0 / seconds"),
            ],
            stored: Stored::I16(values.iter().map(|&v| (v as i32 - 32768) as i16).collect()),
        };
        let (meta, pixels) = assert_other_forms_match_plain("u16", &img);
        assert!(meta.flip_vertical, "no ROWORDER is bottom-up");
        assert!(matches!(pixels, PixelData::Uint16(ref v) if *v == values));
    }

    #[test]
    fn compressed_and_extension_f32_match_plain() {
        let (w, h) = (19, 11);
        let mut values: Vec<f32> = (0..w * h).map(|i| (i as f32 - 50.0) * 13.25).collect();
        values[3] = f32::NAN;
        values[40] = f32::INFINITY;
        values[41] = -0.0;
        values[42] = 1.0e30;
        let img = Synthetic {
            naxes: vec![w, h],
            cards: vec![
                make_card("BZERO", "100.0"),
                make_card("BSCALE", "2.0"),
                make_card("ROWORDER", "'TOP-DOWN'"),
            ],
            stored: Stored::F32(values.clone()),
        };
        let (meta, pixels) = assert_other_forms_match_plain("f32", &img);
        assert!(!meta.flip_vertical);
        let PixelData::Float32(out) = pixels else {
            panic!("expected Float32 pixels")
        };
        assert!(out[3].is_nan());
        assert_eq!(out[0], 100.0 + 2.0 * values[0]);
    }

    #[test]
    fn compressed_and_extension_osc_match_plain() {
        let (w, h) = (32, 16);
        let img = Synthetic {
            naxes: vec![w, h],
            cards: vec![
                make_card("BZERO", 32768),
                make_card("BAYERPAT", "'RGGB'"),
                make_card("XBAYROFF", 1),
                make_card("YBAYROFF", 0),
                make_card("ROWORDER", "'TOP-DOWN'"),
            ],
            stored: Stored::I16(
                (0..w * h)
                    .map(|i| (i as i32 * 97 % 60000 - 30000) as i16)
                    .collect(),
            ),
        };
        let (meta, _) = assert_other_forms_match_plain("osc", &img);
        assert_eq!(
            meta.bayer_pattern,
            BayerPattern::Grbg,
            "odd XBAYROFF folds RGGB to GRBG"
        );
    }

    #[test]
    fn compressed_and_extension_rgb_match_plain() {
        let naxes = vec![8, 6, 3];
        let img = Synthetic {
            naxes: naxes.clone(),
            cards: vec![make_card("BZERO", 32768)],
            stored: Stored::I16((0..8 * 6 * 3).map(|i| (i * 1201 - 32768) as i16).collect()),
        };
        let (meta, _) = assert_other_forms_match_plain("rgb", &img);
        assert_eq!(meta.channels, 3);
    }

    #[test]
    fn compressed_and_extension_bitpix16_without_bzero_match_plain() {
        // No BZERO: the signed values as written, alike in every form.
        let img = Synthetic {
            naxes: vec![100, 10],
            cards: vec![],
            stored: Stored::I16((0..1000).map(|i| -30000 + i as i16).collect()),
        };
        let (_, pixels) = assert_other_forms_match_plain("b16z0", &img);
        assert!(matches!(pixels, PixelData::Float32(ref v) if v[0] == -30000.0));
    }

    #[test]
    fn tile_compressed_header_is_the_images() {
        let img = Synthetic {
            naxes: vec![16, 4],
            cards: vec![make_card("BZERO", 32768), make_card("FILTER", "'Ha'")],
            stored: Stored::I16(vec![0; 64]),
        };
        let path = std::env::temp_dir().join(format!(
            "rustafits_test_fz_header_{}.fz",
            std::process::id()
        ));
        std::fs::write(&path, img.tile_compressed()).unwrap();
        let info = read_fits_header_info(&path);
        std::fs::remove_file(&path).ok();
        let keys: Vec<String> = info.unwrap().keywords.into_iter().map(|k| k.key).collect();
        assert_eq!(
            keys,
            ["BITPIX", "NAXIS", "NAXIS1", "NAXIS2", "BZERO", "FILTER"]
        );
    }

    #[test]
    fn empty_primary_without_an_image_is_an_error() {
        let path = std::env::temp_dir().join(format!(
            "rustafits_test_no_image_{}.fits",
            std::process::id()
        ));
        std::fs::write(&path, empty_primary()).unwrap();
        let read = read_fits_image(&path);
        let info = read_fits_header_info(&path);
        std::fs::remove_file(&path).ok();
        assert!(read.is_err() && info.is_err());
    }
}
