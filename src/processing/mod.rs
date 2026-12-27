//! Pixel operations the converter is made of: debayering, binning, downscaling, stretching, colour layout.

pub mod binning;
pub mod cfa;
pub mod color;
pub mod debayer;
pub mod downscale;
pub mod stretch;
pub mod vng;

/// The SIMD rows are read through raw pointers: a slice shorter than its image panics here, as an index out of bounds would.
fn check_len(len: usize, width: usize, height: usize, channels: usize) {
    let need = width.checked_mul(height).and_then(|n| n.checked_mul(channels));
    assert!(need.is_some_and(|need| len >= need), "{len} samples are too few for an image of {width}x{height}x{channels}");
}
