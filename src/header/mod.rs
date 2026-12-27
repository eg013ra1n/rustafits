//! Read a FITS or XISF header: its text, its keywords, and the facts of a frame.
//!
//! - [`read_frame_facts`]: the [`FrameFacts`] of a file (size, frame type, exposure, gain, filter, Bayer pattern and
//!   offsets, ...). Start here.
//! - [`read_header_key_map`]: the keywords of a file as a [`HeaderKeyMap`]; [`HeaderKeyMap::number`] and
//!   [`HeaderKeyMap::integer`] read one as a number.
//! - [`resolve_default`]: one of the twelve properties of [`HeaderField`], through the keywords that programs write it
//!   under.
//! - [`header_text`]: the header as text; [`header_key_map`] reads the keywords back from such a text.
//!
//! ```no_run
//! use std::path::Path;
//!
//! # fn main() -> anyhow::Result<()> {
//! let facts = astroimage::header::read_frame_facts(Path::new("light.fits"))?;
//! println!("{:?} s, filter {:?}", facts.exptime_s, facts.filter);
//! # Ok(())
//! # }
//! ```
//!
//! # Rules
//!
//! - **A repeated keyword**: the first FITS card wins; in an XISF file the last `<FITSKeyword>` wins.
//! - **An XISF file with several images**: the keywords are those of the whole file, `BAYERPAT` among them; the size, the
//!   sample format and `<ColorFilterArray>` are of the image that is read (the largest). The pixel reader takes `BAYERPAT`
//!   from that image alone.
//! - **Bayer offsets** (`XBAYROFF`, `YBAYROFF`) are read by these rules everywhere in the crate, so the picture and the
//!   measurement agree on the pattern. In an XISF file they count wherever their `<FITSKeyword>` stands, and shift every
//!   pattern, one of a `<ColorFilterArray>` too.
//! - **A gzipped or tile-compressed FITS file, or one whose image is in an extension**, is read by the header of the image
//!   itself. For a tile-compressed image that is the header the image had before compression (`ZBITPIX` as `BITPIX` and so
//!   on; the cards of the table that holds the tiles are left out).
//!
//! - **Text outside ASCII**: a FITS card is UTF-8 when its bytes are, else Latin-1. The XML entities of an XISF value are
//!   decoded; [`header_text`] keeps them as written.
//! - **Smart telescopes**: a DWARF light, whose header has no type, is a `Light` by the name the telescope gave the file (its
//!   darks, flats, biases and stacks have no type). A Seestar without `INSTRUME` is named by its `CREATOR`.
//!
//! [`crate::ImageConverter::read_header`] is another reader: it lists every keyword in file order, as the pixel decoder
//! sees them.
//!
//! These are the rules by which Athenaeum, a desktop catalog of astronomical images, fills its database.

#![deny(missing_docs)]

use std::path::Path;

use anyhow::Result;

mod chains;
mod facts;
mod fits_header_reader;
mod keys;
mod smart_scopes;
#[cfg(test)]
mod tests;
mod text;

pub use chains::{resolve_default, HeaderField, HeaderValue};
pub(crate) use facts::{fits_bayer_offsets_of_blocks, xisf_bayer_offsets};
pub(crate) use fits_header_reader::card_text;
pub(crate) use text::fits_header;
pub use facts::{read_frame_facts, FrameFacts};
pub use keys::{header_key_map, normalize_keyword, HeaderKeyMap};

/// The container format a header was read from.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize), serde(rename_all = "camelCase"))]
#[non_exhaustive]
pub enum HeaderFormat {
    /// FITS: 80-column cards (plain, gzipped, tile-compressed or in an extension HDU).
    #[default]
    Fits,
    /// XISF: `<FITSKeyword>` elements of the XML header.
    Xisf,
}

/// The header of the file at `path` as text, and its format.
///
/// - FITS: every card through `END`, one per line. For a compressed file or one whose image is in an extension, the cards of
///   the image's own header (see the module docs).
/// - XISF: the line `XISF FITS Keywords:` and one `NAME = value` line per `<FITSKeyword/>` element, or, when the header has
///   none, a line that names the file.
///
/// The format is XISF for a `.xisf` file or one with the `XISF0100` signature, FITS otherwise.
pub fn header_text(path: &Path) -> Result<(HeaderFormat, String)> {
    let format = text::detect_format(path);
    let text = match format {
        HeaderFormat::Fits => text::extract_fits_header(path)?,
        HeaderFormat::Xisf => text::extract_xisf_header(path)?,
    };
    Ok((format, text))
}

/// The keywords of the file at `path` (FITS: the first of a repeated keyword wins; XISF: the last).
///
/// It answers as [`header_key_map`] over [`header_text`] does, except where the text cannot carry what the file says: an XISF
/// value with a line break, an XISF name with `" = "` in it, or a header with no keyword.
pub fn read_header_key_map(path: &Path) -> Result<HeaderKeyMap> {
    match text::detect_format(path) {
        HeaderFormat::Fits => Ok(HeaderKeyMap::from_fits_header(&text::fits_header(path)?).with_format(HeaderFormat::Fits)),
        HeaderFormat::Xisf => {
            let content = text::read_xisf_header(path)?;
            let pairs = text::xisf_keyword_pairs(&content, Some(path))?;
            Ok(HeaderKeyMap::from_last_wins(pairs).with_format(HeaderFormat::Xisf))
        }
    }
}
