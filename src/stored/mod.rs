//! What a file holds, before any scaling: the one reader of **stored values** (Athenaeum issue #73).
//!
//! A *stored value* is the file's own physical number: after `BZERO` / `BSCALE` for FITS, the sample as written for
//! XISF (integers not widened or shifted, floats not multiplied by 65535; a float that states `bounds` is less its lower
//! bound, so that 0 is black and [`crate::scale::Scale`] alone says what stands for 1.0). The display reader
//! ([`crate::ImageConverter::read_raw`]) is a step on top of the same header parse.
//!
//! Two ways in:
//!
//! - [`Reader`]: an uncompressed FITS image in the primary HDU, read in bands of rows by positional reads, so that
//!   several threads may share one open file. Its [`Layout`] also comes from header bytes alone ([`Layout::read`]).
//! - [`read_stored`]: the whole image of any file this crate reads, in `f32`.

use std::fs::File;
use std::io::Read;
#[cfg(unix)]
use std::os::unix::fs::FileExt;
#[cfg(windows)]
use std::os::windows::fs::FileExt;
use std::path::Path;

use anyhow::Result;

/// How one stored sample becomes its value, one variant per sample type and byte order. `Copy`, so a caller keeps it
/// beside its buffers and decodes sample by sample.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum SampleKind {
    /// Unsigned 8-bit integers; the physical value is `stored * bscale + bzero`.
    U8 {
        /// The FITS `BZERO` offset, in the sample's own unit (DN for raw data).
        bzero: f32,
        /// The FITS `BSCALE` factor; 1 when the header has none.
        bscale: f32,
    },
    /// Signed 16-bit big-endian integers; the physical value is `stored * bscale + bzero`.
    I16Be {
        /// The FITS `BZERO` offset, in the sample's own unit (DN for raw data).
        bzero: f32,
        /// The FITS `BSCALE` factor; 1 when the header has none.
        bscale: f32,
    },
    /// Signed 32-bit big-endian integers; the physical value is `stored * bscale + bzero`, computed in f64 and narrowed
    /// last, so that unsigned counts under 2^24 are exact.
    I32Be {
        /// The FITS `BZERO` offset, in the sample's own unit (DN for raw data).
        bzero: f64,
        /// The FITS `BSCALE` factor; 1 when the header has none.
        bscale: f64,
    },
    /// 32-bit big-endian floats; the physical value is `stored * bscale + bzero`.
    F32Be {
        /// The FITS `BZERO` offset, in the sample's own unit (DN for raw data).
        bzero: f32,
        /// The FITS `BSCALE` factor; 1 when the header has none.
        bscale: f32,
    },
    /// 64-bit big-endian floats; the physical value is `stored * bscale + bzero`, computed in f64 and returned as f32.
    F64Be {
        /// The FITS `BZERO` offset, in the sample's own unit (DN for raw data).
        bzero: f64,
        /// The FITS `BSCALE` factor; 1 when the header has none.
        bscale: f64,
    },
    /// Little-endian f32, already physical: a scratch plane a caller wrote itself.
    F32Le,
}

impl SampleKind {
    /// The kind of a FITS data unit of `bitpix`, or `None` for a `BITPIX` this reader does not decode.
    pub fn for_bitpix(bitpix: i32, bzero: f64, bscale: f64) -> Option<SampleKind> {
        let (zero, scale) = (bzero as f32, bscale as f32);
        match bitpix {
            8 => Some(SampleKind::U8 { bzero: zero, bscale: scale }),
            16 => Some(SampleKind::I16Be { bzero: zero, bscale: scale }),
            32 => Some(SampleKind::I32Be { bzero, bscale }),
            -32 => Some(SampleKind::F32Be { bzero: zero, bscale: scale }),
            -64 => Some(SampleKind::F64Be { bzero, bscale }),
            _ => None,
        }
    }

    /// The FITS `BITPIX` of the kind (-32 for [`SampleKind::F32Le`]).
    pub fn bitpix(self) -> i32 {
        match self {
            SampleKind::U8 { .. } => 8,
            SampleKind::I16Be { .. } => 16,
            SampleKind::I32Be { .. } => 32,
            SampleKind::F32Be { .. } | SampleKind::F32Le => -32,
            SampleKind::F64Be { .. } => -64,
        }
    }

    /// Bytes one stored sample takes.
    #[inline]
    pub fn bytes_per_sample(self) -> usize {
        match self {
            SampleKind::U8 { .. } => 1,
            SampleKind::I16Be { .. } => 2,
            SampleKind::I32Be { .. } | SampleKind::F32Be { .. } | SampleKind::F32Le => 4,
            SampleKind::F64Be { .. } => 8,
        }
    }

    /// The value of sample `idx` of the stored bytes `b`.
    #[inline]
    pub fn decode(self, b: &[u8], idx: usize) -> f32 {
        match self {
            SampleKind::U8 { bzero, bscale } => b[idx] as f32 * bscale + bzero,
            SampleKind::I16Be { bzero, bscale } => {
                let o = idx * 2;
                i16::from_be_bytes([b[o], b[o + 1]]) as f32 * bscale + bzero
            }
            SampleKind::I32Be { bzero, bscale } => {
                let o = idx * 4;
                (f64::from(i32::from_be_bytes([b[o], b[o + 1], b[o + 2], b[o + 3]])) * bscale + bzero) as f32
            }
            SampleKind::F32Be { bzero, bscale } => {
                let o = idx * 4;
                f32::from_be_bytes([b[o], b[o + 1], b[o + 2], b[o + 3]]) * bscale + bzero
            }
            SampleKind::F64Be { bzero, bscale } => {
                let o = idx * 8;
                let v = f64::from_be_bytes([
                    b[o], b[o + 1], b[o + 2], b[o + 3], b[o + 4], b[o + 5], b[o + 6], b[o + 7],
                ]);
                (v * bscale + bzero) as f32
            }
            SampleKind::F32Le => {
                let o = idx * 4;
                f32::from_le_bytes([b[o], b[o + 1], b[o + 2], b[o + 3]])
            }
        }
    }

    /// The values of the `dst.len()` consecutive samples from `start`: a tight typed loop per kind, so the optimizer can
    /// vectorize it.
    #[inline]
    pub fn decode_run(self, b: &[u8], start: usize, dst: &mut [f32]) {
        let bpp = self.bytes_per_sample();
        let src = &b[start * bpp..(start + dst.len()) * bpp];
        match self {
            SampleKind::U8 { bzero, bscale } => {
                for (s, d) in src.iter().zip(dst.iter_mut()) {
                    *d = *s as f32 * bscale + bzero;
                }
            }
            SampleKind::I16Be { bzero, bscale } => {
                for (c, d) in src.chunks_exact(2).zip(dst.iter_mut()) {
                    *d = i16::from_be_bytes([c[0], c[1]]) as f32 * bscale + bzero;
                }
            }
            SampleKind::I32Be { bzero, bscale } => {
                for (c, d) in src.chunks_exact(4).zip(dst.iter_mut()) {
                    *d = (f64::from(i32::from_be_bytes([c[0], c[1], c[2], c[3]])) * bscale + bzero) as f32;
                }
            }
            SampleKind::F32Be { bzero, bscale } => {
                for (c, d) in src.chunks_exact(4).zip(dst.iter_mut()) {
                    *d = f32::from_be_bytes([c[0], c[1], c[2], c[3]]) * bscale + bzero;
                }
            }
            SampleKind::F64Be { bzero, bscale } => {
                for (c, d) in src.chunks_exact(8).zip(dst.iter_mut()) {
                    let v = f64::from_be_bytes([c[0], c[1], c[2], c[3], c[4], c[5], c[6], c[7]]);
                    *d = (v * bscale + bzero) as f32;
                }
            }
            SampleKind::F32Le => {
                for (c, d) in src.chunks_exact(4).zip(dst.iter_mut()) {
                    *d = f32::from_le_bytes([c[0], c[1], c[2], c[3]]);
                }
            }
        }
    }
}

/// Where the pixels of an uncompressed FITS primary image are and how they decode.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Layout {
    /// Bytes from the start of the file to the first data byte (a whole number of 2880-byte header blocks).
    pub data_offset: u64,
    /// How a stored sample decodes.
    pub kind: SampleKind,
    /// `NAXIS`: 2 for a plane, 3 for one or three planes.
    pub axes: usize,
    /// Image width, in pixels.
    pub width: usize,
    /// Image height, in pixels.
    pub height: usize,
    /// Number of planes, 1 or 3.
    pub planes: usize,
}

impl Layout {
    /// The layout a FITS primary header states, read from a reader at its first byte (a file, or header bytes read out
    /// of an archive). `None` for anything that cannot be read in rows: not a 2-D image or a 3-D one of one or three
    /// planes, a `BITPIX` other than 8, 16, 32, -32 or -64, a header over 65 blocks, a gzipped file, another format.
    pub fn read(reader: &mut impl Read) -> Option<Layout> {
        crate::formats::fits::plain_layout(reader)
    }

    /// Bytes one plane takes on disk.
    pub fn plane_bytes(&self) -> u64 {
        (self.width * self.height * self.kind.bytes_per_sample()) as u64
    }
}

/// An open file and its layout, read by position: no call moves a cursor another call depends on, so several threads
/// may read one `Reader` at once.
pub struct Reader {
    file: File,
    layout: Layout,
}

impl Reader {
    /// Opens `path` and reads its header; `None` when [`Layout::read`] gives none or the file cannot be opened.
    pub fn open(path: &Path) -> Option<Reader> {
        let mut file = File::open(path).ok()?;
        let layout = Layout::read(&mut file)?;
        Some(Reader { file, layout })
    }

    /// A reader over a file whose layout the caller knows, such as a scratch plane it wrote.
    pub fn new(file: File, layout: Layout) -> Reader {
        Reader { file, layout }
    }

    /// Where the pixels are and how they decode.
    pub fn layout(&self) -> &Layout {
        &self.layout
    }

    /// Fills `buf` with the stored bytes of the whole rows from row `y0` of `plane`. A `buf` that is not whole rows, or
    /// rows the plane does not have, are an `InvalidInput` error; a file that ends early is an `UnexpectedEof` one.
    pub fn read_rows(&self, plane: usize, y0: usize, buf: &mut [u8]) -> std::io::Result<()> {
        let Layout { width, height, planes, kind, .. } = self.layout;
        let row = width * kind.bytes_per_sample();
        let whole = row > 0 && buf.len() % row == 0;
        if !whole || plane >= planes || y0 > height || buf.len() / row > height - y0 {
            return Err(std::io::Error::new(
                std::io::ErrorKind::InvalidInput,
                format!("{} bytes from row {y0} of plane {plane} are not rows of a {width}x{height}x{planes} image", buf.len()),
            ));
        }
        self.read_exact_at(buf, plane as u64 * self.layout.plane_bytes() + y0 as u64 * row as u64)
    }

    /// Fills `buf` with the bytes from `offset` past the start of the data.
    pub fn read_exact_at(&self, buf: &mut [u8], offset: u64) -> std::io::Result<()> {
        pread_exact(&self.file, buf, self.layout.data_offset + offset)
    }
}

/// Positional exact read — `pread`-style on unix, a `seek_read` loop on Windows. No cursor is involved on unix; on
/// Windows every call carries its own offset, so concurrent calls on one handle stay safe as long as no cursor-based
/// read is ever mixed in.
fn pread_exact(file: &File, buf: &mut [u8], offset: u64) -> std::io::Result<()> {
    #[cfg(unix)]
    {
        // `read_exact_at` retries internally on `ErrorKind::Interrupted` (same policy as `Read::read_exact`) — a
        // signal-interrupted syscall resumes rather than surfacing a spurious error. The Windows arm below has no
        // equivalent retry loop for that kind; see its comment for why that's not a gap.
        file.read_exact_at(buf, offset)
    }
    #[cfg(windows)]
    {
        // `seek_read` may return a short read; loop until the buffer is full or the file ends. There is no
        // `read_exact_at` on Windows.
        //
        // No `ErrorKind::Interrupted` retry here, unlike the unix arm above — deliberately: `Interrupted` models a
        // POSIX signal arriving mid-syscall, and `ReadFile` (what `seek_read` wraps) has no equivalent concept to
        // interrupt it with, so this arm can never actually observe that error kind.
        //
        // `seek_read` also moves the file's cursor, unlike a true `pread` — safe here ONLY because nothing that reads
        // through a `Reader`'s handle goes through a cursor once it is a `Reader`: every such read is positional. The
        // one cursor-based read the handle ever sees is `Reader::open`'s header read, BEFORE the handle becomes a
        // `Reader` (it is reused rather than reopening the path), so where the cursor came to rest is irrelevant. Do
        // NOT introduce a seek-based (`Seek` / `SeekFrom`) read on a `Reader`'s file — it would silently race this
        // cursor against concurrent reads on the same `File`, on Windows only, invisibly to every CI job that does not
        // run there.
        let mut done = 0usize;
        while done < buf.len() {
            let n = file.seek_read(&mut buf[done..], offset + done as u64)?;
            if n == 0 {
                // the text of `read_exact_at` on unix
                return Err(std::io::Error::new(std::io::ErrorKind::UnexpectedEof, "failed to fill whole buffer"));
            }
            done += n;
        }
        Ok(())
    }
}

/// A whole image in stored values.
#[derive(Clone, Debug)]
pub struct Image {
    /// Image width, in pixels.
    pub width: usize,
    /// Image height, in pixels.
    pub height: usize,
    /// 1, or 3 for planar R, G, B.
    pub channels: usize,
    /// The samples in file row order, plane after plane.
    pub data: Vec<f32>,
}

/// The whole image of the file at `path` in stored values, for every format this crate reads: plain, gzipped,
/// tile-compressed and extension-HDU FITS, and XISF. A 64-bit float and a 32-bit integer are narrowed to `f32`.
pub fn read_stored(path: &Path) -> Result<Image> {
    crate::formats::read_stored(path)
}

#[cfg(test)]
mod tests;
