use std::fs::File;
use std::io::Write;
use std::path::Path;

use anyhow::{Context, Result};
use image::codecs::png::{CompressionType, FilterType, PngEncoder};
use image::{ColorType, ImageEncoder};

use crate::types::ProcessedImage;

/// Encode an RGB or RGBA buffer as a baseline JPEG (4:2:0 chroma subsampling), in memory.
///
/// `channels` is 3 (RGB) or 4 (RGBA; the alpha byte is ignored). `quality` is clamped to 1..=100.
pub fn encode_jpeg(
    data: &[u8],
    width: usize,
    height: usize,
    channels: usize,
    quality: u8,
) -> Result<Vec<u8>> {
    let quality = quality.clamp(1, 100);
    let format = match channels {
        3 => libjpeg_turbo_rs::PixelFormat::Rgb,
        4 => libjpeg_turbo_rs::PixelFormat::Rgba,
        n => anyhow::bail!("unsupported channel count for JPEG encoding: {n}"),
    };

    let expected = width
        .checked_mul(height)
        .and_then(|n| n.checked_mul(channels))
        .context("image dimensions overflow")?;
    if data.len() < expected {
        anyhow::bail!(
            "pixel buffer too small: {} bytes, need {expected} for {width}x{height}x{channels}",
            data.len()
        );
    }

    // Output byte-matches the old turbojpeg build not because of the arguments
    // below but because of the four defaults this shim fixes internally
    // (`CompressParams::new` + `high_level::compress`): IsLow DCT, Annex-K
    // quantization tables scaled by quality, standard Annex-K Huffman tables
    // (no two-pass optimization), and no restart interval — the same choices C
    // libjpeg-turbo makes by default. None of them is part of this function's
    // signature, so the `=0.8.0` pin in Cargo.toml is what protects the parity;
    // a version bump can change any of them silently.
    libjpeg_turbo_rs::compress(
        data,
        width,
        height,
        format,
        quality,
        libjpeg_turbo_rs::Subsampling::S420,
    )
    .map_err(|e| anyhow::anyhow!("JPEG encoding failed: {e}"))
}

/// Whether two paths name one existing file: by another spelling, a link, or another letter case on a volume that ignores
/// it. Windows does not tell two hard links of one file from two files; [`write_file`] keeps the other name's file whole.
/// Shared with the `rustafits` program; not covered by semantic versioning.
#[doc(hidden)]
pub fn same_file(a: &Path, b: &Path) -> bool {
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        matches!((std::fs::metadata(a), std::fs::metadata(b)), (Ok(a), Ok(b)) if (a.dev(), a.ino()) == (b.dev(), b.ino()))
    }
    #[cfg(not(unix))]
    {
        matches!((a.canonicalize(), b.canonicalize()), (Ok(a), Ok(b)) if a == b)
    }
}

/// Output file format, chosen from the output path's extension.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OutputFormat {
    Jpeg,
    Png,
}

impl OutputFormat {
    /// `.png` is PNG; `.jpg`, `.jpeg` or no extension is JPEG (in any case). Any other extension is an error.
    pub fn from_path(path: &Path) -> Result<Self> {
        let Some(ext) = path.extension() else {
            return Ok(OutputFormat::Jpeg);
        };
        match ext.to_str().map(str::to_ascii_lowercase).as_deref() {
            Some("png") => Ok(OutputFormat::Png),
            Some("jpg") | Some("jpeg") => Ok(OutputFormat::Jpeg),
            _ => anyhow::bail!(
                "unsupported output format '.{}' (expected .jpg, .jpeg or .png)",
                ext.to_string_lossy()
            ),
        }
    }
}

/// PNG DEFLATE effort. Stretched astro frames are mostly noise, so the levels
/// differ a lot. Measured on a 6252x4176 RGB render (78 MB raw, 4 cores):
/// `None` ~0.1 s / 78 MB, `Fast` ~0.27 s / 77 MB, `Balanced` ~8 s / 30 MB,
/// `High` ~12 s / 28.5 MB.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum PngCompression {
    /// Stored, unfiltered: fastest, largest.
    None,
    /// The default: fast DEFLATE with an adaptive filter.
    #[default]
    Fast,
    /// zlib-default DEFLATE with adaptive filtering.
    Balanced,
    /// Maximum DEFLATE effort with adaptive filtering.
    High,
}

impl PngCompression {
    fn encoder_settings(self) -> (CompressionType, FilterType) {
        match self {
            // Filtering only helps DEFLATE; without it, it is wasted work.
            PngCompression::None => (CompressionType::Uncompressed, FilterType::NoFilter),
            PngCompression::Fast => (CompressionType::Fast, FilterType::Adaptive),
            PngCompression::Balanced => (CompressionType::Default, FilterType::Adaptive),
            PngCompression::High => (CompressionType::Best, FilterType::Adaptive),
        }
    }
}

impl std::str::FromStr for PngCompression {
    type Err = anyhow::Error;

    fn from_str(s: &str) -> Result<Self> {
        match s.to_ascii_lowercase().as_str() {
            "none" => Ok(PngCompression::None),
            "fast" => Ok(PngCompression::Fast),
            "balanced" => Ok(PngCompression::Balanced),
            "high" => Ok(PngCompression::High),
            _ => anyhow::bail!("unknown PNG compression '{s}' (expected none, fast, balanced or high)"),
        }
    }
}

/// Encode an RGB (3 channels) or RGBA (4 channels) buffer as PNG, in memory. The same bytes as a file saved at the same
/// level.
pub fn encode_png(
    data: &[u8],
    width: usize,
    height: usize,
    channels: usize,
    compression: PngCompression,
) -> Result<Vec<u8>> {
    let color_type = match channels {
        3 => ColorType::Rgb8,
        4 => ColorType::Rgba8,
        n => anyhow::bail!("unsupported channel count for PNG encoding: {n}"),
    };
    let expected = width
        .checked_mul(height)
        .and_then(|n| n.checked_mul(channels))
        .context("image dimensions overflow")?;
    if data.len() < expected {
        anyhow::bail!(
            "pixel buffer too small: {} bytes, need {expected} for {width}x{height}x{channels}",
            data.len()
        );
    }
    let mut buf = Vec::new();
    let (c, f) = compression.encoder_settings();
    PngEncoder::new_with_quality(&mut buf, c, f)
        .write_image(&data[..expected], width as u32, height as u32, color_type.into())
        .context("PNG encoding failed")?;
    Ok(buf)
}

pub fn save_image(image: &ProcessedImage, path: &Path, quality: u8) -> Result<()> {
    save_image_with(image, path, quality, PngCompression::default())
}

/// [`save_image`] with an explicit PNG compression level (ignored for JPEG).
pub fn save_image_with(
    image: &ProcessedImage,
    path: &Path,
    quality: u8,
    png_compression: PngCompression,
) -> Result<()> {
    let (width, height, channels) = (image.width, image.height, image.channels as usize);
    // Encoded in memory first: an image the encoder refuses leaves no file.
    let bytes = match OutputFormat::from_path(path)? {
        OutputFormat::Png => encode_png(&image.data, width, height, channels, png_compression)?,
        // RGBA is handed to the encoder as-is: it reads 4 bytes per pixel and discards alpha itself. Byte-equality with
        // the RGB buffer is pinned by `tests/jpeg_encoder.rs::rgba_input_encodes_identically_to_hand_stripped_rgb`.
        OutputFormat::Jpeg => encode_jpeg(&image.data, width, height, channels, quality)?,
    };
    write_file(path, &bytes).context("Failed to write the output file")
}

/// Write `bytes` as the file `path`: into a new file beside it that then takes its name, so an interrupted or failed write
/// leaves no part of a picture, and a file that has `path` as one of its names (a hard link, a symbolic link) stays whole
/// under the others. A device or a pipe is written directly. Shared with the `rustafits` program; not covered by semantic
/// versioning.
#[doc(hidden)]
pub fn write_file(path: &Path, bytes: &[u8]) -> std::io::Result<()> {
    if std::fs::metadata(path).is_ok_and(|m| !m.is_file()) {
        return File::create(path)?.write_all(bytes);
    }
    let mut n = 0u32;
    let (temporary, mut file) = loop {
        let name = path.with_file_name(format!(".rustafits-{}-{n}.tmp", std::process::id()));
        // `create_new`: never a file that is there already, nor through a link of that name
        match File::options().write(true).create_new(true).open(&name) {
            Ok(file) => break (name, file),
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => n += 1,
            Err(e) => return Err(e),
        }
    };
    let written = file.write_all(bytes);
    drop(file);
    let result = written.and_then(|()| std::fs::rename(&temporary, path));
    if result.is_err() {
        if let Err(e) = std::fs::remove_file(&temporary) {
            tracing::warn!(path = %temporary.display(), error = %e, "unfinished output file not removed");
        }
    }
    result
}

#[cfg(test)]
mod tests {
    use super::*;

    fn synth_rgb(w: usize, h: usize) -> Vec<u8> {
        (0..w * h * 3).map(|i| (i % 251) as u8).collect()
    }

    #[test]
    fn encode_jpeg_rgb_produces_a_jpeg_stream() {
        let jpeg = encode_jpeg(&synth_rgb(32, 24), 32, 24, 3, 90).unwrap();
        assert!(jpeg.len() > 2);
        assert_eq!(&jpeg[..2], &[0xFF, 0xD8], "SOI marker");
        assert_eq!(&jpeg[jpeg.len() - 2..], &[0xFF, 0xD9], "EOI marker");
    }

    /// The RGBA contract: alpha is read but ignored, so an RGBA buffer with the
    /// same colors as an RGB one must produce byte-identical output.
    #[test]
    fn encode_jpeg_rgba_ignores_alpha() {
        let rgb = synth_rgb(32, 24);
        let rgba: Vec<u8> = rgb
            .chunks_exact(3)
            .flat_map(|px| [px[0], px[1], px[2], 0xAB])
            .collect();
        let from_rgb = encode_jpeg(&rgb, 32, 24, 3, 90).unwrap();
        let from_rgba = encode_jpeg(&rgba, 32, 24, 4, 90).unwrap();
        assert_eq!(from_rgb, from_rgba);
    }

    /// Out-of-range quality clamps to 1..=100 instead of erroring (the old
    /// `turbojpeg` binding rejected it) or reaching the encoder unbounded.
    #[test]
    fn encode_jpeg_clamps_out_of_range_quality() {
        let rgb = synth_rgb(32, 24);
        assert_eq!(
            encode_jpeg(&rgb, 32, 24, 3, 0).unwrap(),
            encode_jpeg(&rgb, 32, 24, 3, 1).unwrap(),
            "quality 0 should behave as 1"
        );
        assert_eq!(
            encode_jpeg(&rgb, 32, 24, 3, 200).unwrap(),
            encode_jpeg(&rgb, 32, 24, 3, 100).unwrap(),
            "quality above 100 should behave as 100"
        );
    }

    fn encode_png_direct(image: &ProcessedImage, level: Option<PngCompression>) -> Vec<u8> {
        let mut buf = Vec::new();
        let color = if image.channels == 4 { ColorType::Rgba8 } else { ColorType::Rgb8 };
        let encoder = match level {
            None => PngEncoder::new(&mut buf),
            Some(l) => {
                let (c, f) = l.encoder_settings();
                PngEncoder::new_with_quality(&mut buf, c, f)
            }
        };
        encoder
            .write_image(&image.data, image.width as u32, image.height as u32, color.into())
            .unwrap();
        buf
    }

    fn synth_image(w: usize, h: usize) -> ProcessedImage {
        ProcessedImage { data: synth_rgb(w, h), width: w, height: h, is_color: true, channels: 3, flip_vertical: false }
    }

    /// The default level must keep writing exactly what `PngEncoder::new`
    /// (the pre-option behaviour) writes.
    #[test]
    fn default_png_compression_is_the_old_encoder_output() {
        let img = synth_image(37, 23);
        assert_eq!(encode_png_direct(&img, Some(PngCompression::default())), encode_png_direct(&img, None));
    }

    #[test]
    fn every_png_level_round_trips_the_pixels() {
        let img = synth_image(37, 23);
        for level in [PngCompression::None, PngCompression::Fast, PngCompression::Balanced, PngCompression::High] {
            let png = encode_png_direct(&img, Some(level));
            let decoded = image::load_from_memory_with_format(&png, image::ImageFormat::Png).unwrap();
            assert_eq!(decoded.into_rgb8().into_raw(), img.data, "{level:?}");
        }
    }

    #[test]
    fn encode_png_matches_the_file_writer() {
        let img = synth_image(37, 23);
        let dir = std::env::temp_dir().join(format!("rustafits-png-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("out.png");
        for level in [PngCompression::None, PngCompression::Fast, PngCompression::High] {
            save_image_with(&img, &path, 95, level).unwrap();
            let mem = encode_png(&img.data, img.width, img.height, 3, level).unwrap();
            assert_eq!(mem, std::fs::read(&path).unwrap(), "{level:?}");
        }
        std::fs::remove_dir_all(&dir).ok();
        assert!(encode_png(&img.data, img.width, img.height, 2, PngCompression::Fast).is_err());
        assert!(encode_png(&img.data[..10], img.width, img.height, 3, PngCompression::Fast).is_err());
    }

    #[test]
    fn png_compression_parses_its_names() {
        assert_eq!("none".parse::<PngCompression>().unwrap(), PngCompression::None);
        assert_eq!("FAST".parse::<PngCompression>().unwrap(), PngCompression::Fast);
        assert_eq!("balanced".parse::<PngCompression>().unwrap(), PngCompression::Balanced);
        assert_eq!("high".parse::<PngCompression>().unwrap(), PngCompression::High);
        assert!("best".parse::<PngCompression>().is_err());
    }

    #[test]
    fn output_format_follows_the_extension() {
        let f = |p: &str| OutputFormat::from_path(Path::new(p));
        assert_eq!(f("a.png").unwrap(), OutputFormat::Png);
        assert_eq!(f("a.PNG").unwrap(), OutputFormat::Png);
        assert_eq!(f("a.jpg").unwrap(), OutputFormat::Jpeg);
        assert_eq!(f("a.JPEG").unwrap(), OutputFormat::Jpeg);
        assert_eq!(f("dir/a").unwrap(), OutputFormat::Jpeg, "no extension stays JPEG");
        assert!(f("a.tif").is_err());
        assert!(f("a.jpg.bak").is_err());
    }

    #[test]
    fn save_image_refuses_an_unknown_extension_without_writing() {
        let dir = std::env::temp_dir().join(format!("rustafits-ext-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("out.tif");
        let image = ProcessedImage {
            data: synth_rgb(8, 8),
            width: 8,
            height: 8,
            is_color: true,
            channels: 3,
            flip_vertical: false,
        };
        assert!(save_image(&image, &path, 90).is_err());
        assert!(!path.exists(), "nothing may be written under the wrong name");
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn encode_jpeg_rejects_bad_channel_count_and_short_buffer() {
        let rgb = synth_rgb(8, 8);
        assert!(encode_jpeg(&rgb, 8, 8, 2, 90).is_err());
        assert!(encode_jpeg(&rgb[..10], 8, 8, 3, 90).is_err());
    }

    /// A picture that cannot be encoded, or written to the end, leaves no file and is an error in both formats.
    #[test]
    fn a_failed_save_leaves_no_file() {
        let dir = tempfile::tempdir().unwrap();
        let image = |width, height| ProcessedImage {
            data: synth_rgb(width, height),
            width,
            height,
            is_color: true,
            channels: 3,
            flip_vertical: false,
        };
        for name in ["empty.png", "empty.jpg"] {
            let path = dir.path().join(name);
            assert!(save_image(&image(4, 0), &path, 90).is_err(), "{name}");
            assert!(!path.exists(), "{name}");
        }
        #[cfg(target_os = "linux")]
        for name in ["full.png", "full.jpg"] {
            let path = dir.path().join(name);
            std::os::unix::fs::symlink("/dev/full", &path).unwrap();
            assert!(save_image(&image(8, 8), &path, 90).is_err(), "{name}: no room on the disk");
            assert!(std::fs::symlink_metadata(&path).is_ok(), "{name}: only a plain file is taken away");
        }
    }

    /// Another name of the frame (a hard link: no system tells the two apart by path) is replaced, not written into.
    #[test]
    fn a_save_does_not_write_into_another_name_of_the_frame() {
        let dir = tempfile::tempdir().unwrap();
        let frame = dir.path().join("frame.fits");
        std::fs::write(&frame, "the frame").unwrap();
        for name in ["hard.jpg", "hard.png"] {
            let path = dir.path().join(name);
            std::fs::hard_link(&frame, &path).unwrap();
            save_image(&synth_image(8, 8), &path, 90).unwrap();
            assert_eq!(std::fs::read(&frame).unwrap(), b"the frame", "{name}");
            assert!(std::fs::read(&path).unwrap().len() > 100, "{name}: the picture");
        }
        assert_eq!(std::fs::read_dir(dir.path()).unwrap().count(), 3, "nothing is left beside them");
    }

    /// A file or a link that has the name of the temporary file is left alone.
    #[test]
    fn the_temporary_file_is_a_new_one() {
        let dir = tempfile::tempdir().unwrap();
        let frame = dir.path().join("frame.fits");
        std::fs::write(&frame, "the frame").unwrap();
        let name = |n: u32| dir.path().join(format!(".rustafits-{}-{n}.tmp", std::process::id()));
        std::fs::hard_link(&frame, name(0)).unwrap();
        std::fs::write(name(1), "not ours").unwrap();
        #[cfg(unix)]
        {
            std::os::unix::fs::symlink(&frame, name(2)).unwrap();
            std::os::unix::fs::symlink(dir.path().join("nowhere"), name(3)).unwrap();
        }
        let path = dir.path().join("out.jpg");
        write_file(&path, b"picture").unwrap();
        assert_eq!(std::fs::read(&path).unwrap(), b"picture");
        assert_eq!(std::fs::read(&frame).unwrap(), b"the frame");
        assert_eq!(std::fs::read(name(1)).unwrap(), b"not ours");
        assert!(!dir.path().join("nowhere").exists());
    }
}
