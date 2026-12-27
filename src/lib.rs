//! Read, render and measure astronomical images: FITS and XISF files, in pure Rust.
//!
//! The package is `rustafits`; the library is imported as `astroimage`.
//!
//! # Where to start
//!
//! | You want | Use |
//! | ---- | ---- |
//! | A stretched JPEG or PNG of a file, or its RGB pixels in memory | [`ImageConverter`] |
//! | The pixels as numbers, before any stretch | [`ImageConverter::read_raw`], or [`stored`] for the values exactly as the file states them |
//! | The header: keywords, or the facts of a frame (exposure, gain, filter, Bayer pattern) | [`ImageConverter::read_header`], [`header`] |
//! | FWHM, HFR, eccentricity, SNR of a frame and its stars | [`star_measure::analysis_mode`] |
//! | A quick list of star positions, for plate solving | [`ImageAnalyzer`] |
//! | Ellipses drawn on the stars | [`StarOverlay`], [`annotate_image_with`] |
//! | The building blocks of a plate solver | [`platesolving`] |
//! | What one stored number means (unit, shift, clip level) | [`scale`] |
//!
//! # Convert a file
//!
//! ```no_run
//! use astroimage::ImageConverter;
//!
//! # fn main() -> anyhow::Result<()> {
//! ImageConverter::new().with_quality(90).convert("light.fits", "light.jpg")?;
//!
//! // or keep the pixels in memory
//! let image = ImageConverter::new().with_downscale(2).process("light.fits")?;
//! println!("{} x {}, {} channels", image.width, image.height, image.channels);
//! # Ok(())
//! # }
//! ```
//!
//! # Measure the stars
//!
//! ```no_run
//! use std::path::Path;
//! use astroimage::star_measure::analysis_mode::{measure_raw_frame, FrameOptions, FrameSummary};
//! use astroimage::star_measure::raw::read_measurement_frame;
//!
//! # fn main() -> anyhow::Result<()> {
//! let frame = read_measurement_frame(Path::new("light.fits"))?;
//! let opts = FrameOptions::default();
//! let measurement = measure_raw_frame(&frame, &opts, None);
//! let summary = FrameSummary::from_measurement(&measurement, &opts);
//! if let Some(fwhm) = summary.median_fwhm {
//!     println!("{} stars, FWHM {fwhm:.2} px", summary.stars_detected);
//! }
//! # Ok(())
//! # }
//! ```
//!
//! # Features
//!
//! - `cli` (default): the `rustafits` program and what it needs. A library user can turn it off with
//!   `default-features = false`.
//! - `serde`: `Serialize` / `Deserialize` on the types of [`header`], [`star_measure`] and [`stats`]. `cli` turns it on.
//! - `lm-counters`: counters of the star fit's solver, for debugging. They change no number.
//! - `test-support`: helpers for the tests of crates that use this one; not covered by semantic versioning.

mod analysis;
mod annotate;
mod converter;
mod geometry;
pub mod header;
mod formats;
mod output;
mod pipeline;
pub mod platesolving;
pub mod processing;
pub mod scale;
pub mod star_measure;
pub mod stats;
pub mod stored;
#[cfg(test)]
mod test_support;
mod types;

pub use analysis::{
    DetectionLevels, FastAnalysisResult, FastDetectTiming, FastStar, ImageAnalyzer,
};
pub use annotate::{
    annotate_image_with, compute_overlay, create_overlay_layer, AnnotationConfig, ColorScheme,
    OverlayStar, StarAnnotation, StarOverlay,
};
pub use converter::ImageConverter;
/// In-memory JPEG encoding (baseline, 4:2:0). Accepts RGB (3 ch) or RGBA (4 ch)
/// — alpha is discarded by the encoder, so callers must not pre-strip it.
pub use output::encode_jpeg;
pub use output::{encode_png, OutputFormat, PngCompression};
#[doc(hidden)]
pub use output::{same_file, write_file};
pub use rayon::{ThreadPool, ThreadPoolBuilder};
/// The Moffat LM solve counters (feature `lm-counters`; zero numeric effect).
#[cfg(feature = "lm-counters")]
pub use analysis::fitting::lm_counters;
pub use types::{
    BayerPattern, DataType, FileFormat, HeaderKeyword, ImageHeader, ImageMetadata, PixelData,
    ProcessedImage,
};
