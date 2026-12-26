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
pub use rayon::{ThreadPool, ThreadPoolBuilder};
/// The Moffat LM solve counters (feature `lm-counters`; zero numeric effect).
#[cfg(feature = "lm-counters")]
pub use analysis::fitting::lm_counters;
pub use types::{
    BayerPattern, DataType, FileFormat, HeaderKeyword, ImageHeader, ImageMetadata, PixelData,
    ProcessedImage,
};
