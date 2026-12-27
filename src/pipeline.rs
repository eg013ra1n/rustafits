use std::path::Path;

use anyhow::{bail, Result};
use rayon::prelude::*;

use crate::formats;
use crate::processing::{binning, color, debayer, downscale, stretch, vng};
use crate::types::{BayerPattern, ImageMetadata, PixelData, ProcessConfig, ProcessedImage};

pub fn process_image(path: &Path, config: &ProcessConfig) -> Result<ProcessedImage> {
    let (meta, pixels) = formats::read_image(path)?;
    process_image_data(meta, pixels, config)
}

pub fn process_image_data(
    meta: ImageMetadata,
    pixels: PixelData,
    config: &ProcessConfig,
) -> Result<ProcessedImage> {
    check_drawn_size(&meta, config)?;
    let (have, need) = (pixels.len(), [meta.height, meta.channels].iter().try_fold(meta.width, |n, &m| n.checked_mul(m)));
    if need.is_none_or(|need| have < need) {
        bail!("{have} samples are too few for an image of {}x{}x{}", meta.width, meta.height, meta.channels);
    }
    match pixels {
        PixelData::Uint16(data) if meta.channels >= 3 => process_u16_rgb(data, meta, config),
        PixelData::Uint16(data) => process_u16(data, meta, config),
        PixelData::Float32(data) => process_f32(data, meta, config),
    }
}

/// The picture keeps at least one pixel at the asked size.
fn check_drawn_size(meta: &ImageMetadata, config: &ProcessConfig) -> Result<()> {
    let mosaic = meta.channels < 3 && meta.bayer_pattern != BayerPattern::None;
    let shrink = if mosaic && config.apply_debayer && !config.vng_debayer {
        // the super-pixel is a factor of 2 itself
        config.downscale_factor.max(2)
    } else if config.preview_mode && meta.channels < 3 && !mosaic {
        config.downscale_factor.saturating_mul(2)
    } else {
        config.downscale_factor
    };
    if meta.width.min(meta.height) < shrink {
        bail!("image {}x{} is too small to be drawn {shrink} times smaller", meta.width, meta.height);
    }
    Ok(())
}

/// Three integer colour planes (a plane after them is alpha and is not drawn), as [`process_f32`] draws them but without a
/// float copy of the frame.
fn process_u16_rgb(mut data: Vec<u16>, meta: ImageMetadata, config: &ProcessConfig) -> Result<ProcessedImage> {
    let (mut width, mut height) = (meta.width, meta.height);
    let mut plane = width * height;
    data.truncate(3 * plane);
    if config.downscale_factor > 1 {
        let mut small = Vec::with_capacity(data.len() / (config.downscale_factor * config.downscale_factor));
        for channel in data.chunks_exact(plane) {
            let (d, nw, nh) = downscale::downscale_u16(channel, meta.width, meta.height, config.downscale_factor);
            small.extend(d);
            (width, height) = (nw, nh);
        }
        data = small;
        plane = width * height;
    }

    let bpp: usize = if config.rgba_output { 4 } else { 3 };
    let mut out_data = vec![0u8; plane * bpp];
    if config.auto_stretch {
        let coeffs: Vec<_> = data.par_chunks_exact(plane).map(compute_stretch_coefficients_u16).collect();
        stretch::stretch_planar_u16_interleaved(&data, plane, &mut out_data, bpp, &coeffs);
    }
    if meta.flip_vertical {
        color::vertical_flip(&mut out_data, width, height, bpp);
    }
    Ok(ProcessedImage {
        data: out_data,
        width,
        height,
        is_color: true,
        channels: bpp as u8,
        flip_vertical: meta.flip_vertical,
    })
}

/// One integer plane, grey or a Bayer mosaic.
fn process_u16(
    mut data: Vec<u16>,
    meta: ImageMetadata,
    config: &ProcessConfig,
) -> Result<ProcessedImage> {
    let mut width = meta.width;
    let mut height = meta.height;

    let (float_data, is_color, num_channels);

    if config.apply_debayer && meta.bayer_pattern != BayerPattern::None {
        // Debayer first: u16 mono → f32 planar RGB.
        //
        // The two debayers reduce differently: super-pixel folds each 2x2 Bayer
        // tile into one pixel, so it *is* a 2x downscale and only the rest of
        // `downscale_factor` is left to apply. VNG keeps the native grid, so
        // the whole factor still has to be applied.
        let (rgb, ow, oh) = if config.vng_debayer {
            let cfa = color::u16_to_f32(&data);
            // The u16 plane is dead from here on; release it before VNG
            // allocates its 12-bytes-per-pixel planar RGB output.
            drop(std::mem::take(&mut data));
            let rgb = vng::vng_debayer_f32(&cfa, width, height, meta.bayer_pattern);
            shrink_native(rgb, width, height, config.downscale_factor)
        } else {
            let (rgb, _, _) = debayer::super_pixel_debayer_u16(&data, width, height, meta.bayer_pattern);
            downscale::downscale_super_pixel(rgb, width, height, config.downscale_factor)
        };
        width = ow;
        height = oh;
        float_data = rgb;
        is_color = true;
        num_channels = 3;
    } else {
        // Non-Bayer: downscale raw data directly
        if config.downscale_factor > 1 {
            let (d, nw, nh) =
                downscale::downscale_u16(&data, width, height, config.downscale_factor);
            data = d;
            width = nw;
            height = nh;
        }

        // Preview binning for mono (needs f32 for binning)
        if config.preview_mode && meta.bayer_pattern == BayerPattern::None {
            let mut fdata = color::u16_to_f32(&data);
            let (binned, nw, nh) = binning::bin_2x2_float(&fdata, width, height);
            fdata = binned;
            width = nw;
            height = nh;
            float_data = fdata;
            is_color = false;
            num_channels = 1;
            return apply_stretch_and_finalize(float_data, width, height, is_color, num_channels, &meta, config);
        }

        // Fast path: stretch directly from u16, skip f32 intermediate
        return apply_stretch_u16_and_finalize(&data, width, height, &meta, config);
    }

    apply_stretch_and_finalize(float_data, width, height, is_color, num_channels, &meta, config)
}

fn process_f32(
    mut data: Vec<f32>,
    meta: ImageMetadata,
    config: &ProcessConfig,
) -> Result<ProcessedImage> {
    let mut width = meta.width;
    let mut height = meta.height;

    // Three planes are the colours and one is the grey; a plane after them is alpha and is not drawn.
    let channels = if meta.channels >= 3 { 3 } else { 1 };
    data.truncate(width * height * channels);

    let (float_data, is_color, num_channels);

    if channels == 1 && config.apply_debayer && meta.bayer_pattern != BayerPattern::None {
        // Debayer first: f32 mono → f32 planar RGB. See `process_u16` for why
        // the downscale differs between the two debayers.
        let (rgb, ow, oh) = if config.vng_debayer {
            let rgb = vng::vng_debayer_f32(&data, width, height, meta.bayer_pattern);
            // The CFA plane is dead from here on — see `process_u16`.
            drop(std::mem::take(&mut data));
            shrink_native(rgb, width, height, config.downscale_factor)
        } else {
            let (rgb, _, _) = debayer::super_pixel_debayer_f32(&data, width, height, meta.bayer_pattern);
            downscale::downscale_super_pixel(rgb, width, height, config.downscale_factor)
        };
        width = ow;
        height = oh;
        float_data = rgb;
        is_color = true;
        num_channels = 3;
    } else if channels == 3 {
        // Already RGB: downscale planar data directly
        if config.downscale_factor > 1 {
            let (d, nw, nh) =
                downscale::downscale_f32_planar(&data, width, height, 3, config.downscale_factor);
            data = d;
            width = nw;
            height = nh;
        }
        float_data = data;
        is_color = true;
        num_channels = 3;
    } else {
        // Mono f32 (no Bayer): downscale then optional binning
        if config.downscale_factor > 1 {
            let (d, nw, nh) =
                downscale::downscale_f32_planar(&data, width, height, 1, config.downscale_factor);
            data = d;
            width = nw;
            height = nh;
        }
        if config.preview_mode && meta.bayer_pattern == BayerPattern::None {
            let (binned, nw, nh) = binning::bin_2x2_float(&data, width, height);
            data = binned;
            width = nw;
            height = nh;
        }
        float_data = data;
        is_color = false;
        num_channels = 1;
    }

    apply_stretch_and_finalize(float_data, width, height, is_color, num_channels, &meta, config)
}

/// The whole `factor` on three planes of full size.
fn shrink_native(rgb: Vec<f32>, width: usize, height: usize, factor: usize) -> (Vec<f32>, usize, usize) {
    if factor > 1 {
        downscale::downscale_f32_planar(&rgb, width, height, 3, factor)
    } else {
        (rgb, width, height)
    }
}

fn compute_stretch_coefficients_u16(channel_data: &[u16]) -> stretch::StretchCoeffs {
    let max_input = 65536.0f32;
    let params = stretch::compute_stretch_params_u16(channel_data, max_input);
    let hs_range_factor = if params.highlights == params.shadows {
        1.0
    } else {
        1.0 / (params.highlights - params.shadows)
    };
    let native_shadows = params.shadows * max_input;
    let native_highlights = params.highlights * max_input;
    let k1 = (params.midtones - 1.0) * hs_range_factor * 255.0 / max_input;
    let k2 = (2.0 * params.midtones - 1.0) * hs_range_factor / max_input;
    (native_shadows, native_highlights, k1, k2, params.midtones)
}

/// Fast u16→u8 stretch for mono images, skipping the f32 intermediate.
fn apply_stretch_u16_and_finalize(
    data: &[u16],
    width: usize,
    height: usize,
    meta: &ImageMetadata,
    config: &ProcessConfig,
) -> Result<ProcessedImage> {
    let channel_size = width * height;
    let bpp: usize = if config.rgba_output { 4 } else { 3 };

    let mut out_data = vec![0u8; channel_size * bpp];
    if config.auto_stretch {
        let coeffs = compute_stretch_coefficients_u16(&data[..channel_size]);
        // Stretch and gray→RGB(A) in one parallel pass, no full-frame gray buffer.
        stretch::stretch_gray_u16_interleaved(&data[..channel_size], &mut out_data, bpp, coeffs);
    }

    let mut result = ProcessedImage {
        data: out_data,
        width,
        height,
        is_color: false,
        channels: bpp as u8,
        flip_vertical: meta.flip_vertical,
    };

    if meta.flip_vertical {
        color::vertical_flip(&mut result.data, width, height, bpp);
    }

    Ok(result)
}

fn compute_stretch_coefficients(channel_data: &[f32]) -> stretch::StretchCoeffs {
    let max_input = 65536.0f32;
    let params = stretch::compute_stretch_params(channel_data, max_input);
    let hs_range_factor = if params.highlights == params.shadows {
        1.0
    } else {
        1.0 / (params.highlights - params.shadows)
    };
    let native_shadows = params.shadows * max_input;
    let native_highlights = params.highlights * max_input;
    let k1 = (params.midtones - 1.0) * hs_range_factor * 255.0 / max_input;
    let k2 = (2.0 * params.midtones - 1.0) * hs_range_factor / max_input;
    (native_shadows, native_highlights, k1, k2, params.midtones)
}

fn apply_stretch_and_finalize(
    float_data: Vec<f32>,
    width: usize,
    height: usize,
    is_color: bool,
    num_channels: usize,
    meta: &ImageMetadata,
    config: &ProcessConfig,
) -> Result<ProcessedImage> {
    let channel_size = width * height;
    let bpp: usize = if config.rgba_output { 4 } else { 3 };
    let mut out_data = vec![0u8; channel_size * bpp];

    if config.auto_stretch {
        if is_color {
            // Compute stretch params for each channel in parallel (includes quickselect)
            let coeffs: Vec<_> = (0..num_channels)
                .into_par_iter()
                .map(|c| {
                    let ch = &float_data[c * channel_size..(c + 1) * channel_size];
                    compute_stretch_coefficients(ch)
                })
                .collect();

            // All channels (and alpha) interleaved in one parallel pass.
            stretch::stretch_planar_interleaved(&float_data, channel_size, &mut out_data, bpp, &coeffs);
        } else {
            let channel_data = &float_data[0..channel_size];
            let coeffs = compute_stretch_coefficients(channel_data);
            stretch::stretch_gray_f32_interleaved(channel_data, &mut out_data, bpp, coeffs);
        }
    }

    // Vertical flip
    if meta.flip_vertical {
        color::vertical_flip(&mut out_data, width, height, bpp);
    }

    Ok(ProcessedImage {
        data: out_data,
        width,
        height,
        is_color,
        channels: bpp as u8,
        flip_vertical: meta.flip_vertical,
    })
}

#[cfg(test)]
mod tests {
    use crate::types::{DataType, ImageMetadata, PixelData};
    use crate::{BayerPattern, ImageConverter};

    fn cfa_meta(w: usize, h: usize, dtype: DataType) -> ImageMetadata {
        ImageMetadata {
            width: w,
            height: h,
            channels: 1,
            dtype,
            bayer_pattern: BayerPattern::Rggb,
            flip_vertical: false,
        }
    }

    /// A CFA ramp: enough structure that the gradient method has something to
    /// follow, and never uniform (a flat frame stretches to nothing).
    fn ramp_u16(w: usize, h: usize) -> Vec<u16> {
        (0..w * h).map(|i| ((i * 37) % 4096) as u16).collect()
    }

    #[test]
    fn vng_keeps_native_dimensions() {
        let (w, h) = (16, 16);
        let out = ImageConverter::new()
            .with_vng_debayer()
            .process_data(
                cfa_meta(w, h, DataType::Uint16),
                PixelData::Uint16(ramp_u16(w, h)),
            )
            .unwrap();

        assert_eq!((out.width, out.height), (w, h));
        assert!(out.is_color);
        assert_eq!(out.channels, 3);
        assert_eq!(out.data.len(), w * h * 3);
    }

    #[test]
    fn superpixel_still_halves_without_the_flag() {
        let (w, h) = (16, 16);
        let out = ImageConverter::new()
            .process_data(
                cfa_meta(w, h, DataType::Uint16),
                PixelData::Uint16(ramp_u16(w, h)),
            )
            .unwrap();

        assert_eq!((out.width, out.height), (w / 2, h / 2));
        assert!(out.is_color);
    }

    /// Super-pixel debayer *is* a 2x reduction, so it consumes half of
    /// `downscale_factor`. VNG is not, so the whole factor must still apply —
    /// inheriting the `/2` compensation would silently halve the request.
    #[test]
    fn vng_applies_the_full_downscale_factor() {
        let (w, h) = (16, 16);
        let vng = ImageConverter::new()
            .with_vng_debayer()
            .with_downscale(2)
            .process_data(
                cfa_meta(w, h, DataType::Uint16),
                PixelData::Uint16(ramp_u16(w, h)),
            )
            .unwrap();
        assert_eq!((vng.width, vng.height), (w / 2, h / 2));

        let superpixel = ImageConverter::new()
            .with_downscale(2)
            .process_data(
                cfa_meta(w, h, DataType::Uint16),
                PixelData::Uint16(ramp_u16(w, h)),
            )
            .unwrap();
        assert_eq!((superpixel.width, superpixel.height), (w / 2, h / 2));
    }

    #[test]
    fn vng_covers_the_f32_input_path() {
        let (w, h) = (16, 16);
        let data: Vec<f32> = ramp_u16(w, h).into_iter().map(|v| v as f32).collect();
        let out = ImageConverter::new()
            .with_vng_debayer()
            .process_data(
                cfa_meta(w, h, DataType::Float32),
                PixelData::Float32(data),
            )
            .unwrap();

        assert_eq!((out.width, out.height), (w, h));
        assert!(out.is_color);
        assert_eq!(out.channels, 3);
    }

    /// The gradient method needs a full 5x5 window; a frame smaller than that
    /// has no interior at all and must fall through to the border pass rather
    /// than panic.
    #[test]
    fn vng_survives_a_frame_smaller_than_its_window() {
        let (w, h) = (4, 4);
        let out = ImageConverter::new()
            .with_vng_debayer()
            .process_data(
                cfa_meta(w, h, DataType::Uint16),
                PixelData::Uint16(ramp_u16(w, h)),
            )
            .unwrap();

        assert_eq!((out.width, out.height), (w, h));
    }

    /// A sky of `level` with a scatter of about `sigma` and a star of 40 `sigma` at every 500th pixel.
    fn sky(n: usize, level: f32, sigma: f32) -> Vec<f32> {
        let mut state = 1u32;
        let mut uniform = || {
            state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            (state >> 8) as f32 / (1u32 << 24) as f32
        };
        (0..n)
            .map(|i| {
                let noise = (0..12).map(|_| uniform()).sum::<f32>() - 6.0;
                level + sigma * if i % 500 == 250 { 40.0 } else { noise }
            })
            .collect()
    }

    fn render(channels: usize, bayer_pattern: BayerPattern, pixels: PixelData, converter: ImageConverter) -> crate::ProcessedImage {
        let meta = ImageMetadata { width: 100, height: 100, channels, dtype: DataType::Float32, bayer_pattern, flip_vertical: false };
        converter.process_data(meta, pixels).unwrap()
    }

    /// The grey levels of the picture of a 100x100 frame.
    fn grey(data: Vec<f32>) -> Vec<u8> {
        render(1, BayerPattern::None, PixelData::Float32(data), ImageConverter::new()).data.chunks(3).map(|p| p[0]).collect()
    }

    fn assert_close(got: &[u8], want: &[u8], by: u8, what: &str) {
        let worst = got.iter().zip(want).map(|(a, b)| a.abs_diff(*b)).max().unwrap();
        assert!(got.len() == want.len() && worst <= by, "{what}: {worst} levels apart");
    }

    #[test]
    fn three_integer_planes_are_drawn_in_colour_as_their_float_twin() {
        let planes: Vec<f32> = [(1000.0, 20.0), (3000.0, 90.0), (500.0, 10.0)]
            .iter()
            .flat_map(|&(level, sigma)| sky(10_000, level, sigma))
            .map(f32::trunc)
            .collect();
        let integers: Vec<u16> = planes.iter().map(|&v| v as u16).collect();
        for converter in [ImageConverter::new, || ImageConverter::new().with_downscale(2), || ImageConverter::new().with_preview_mode()] {
            // three planes are no mosaic, whatever BAYERPAT the header kept
            let got = render(3, BayerPattern::Rggb, PixelData::Uint16(integers.clone()), converter());
            let want = render(3, BayerPattern::None, PixelData::Float32(planes.clone()), converter());
            assert!(got.is_color);
            assert_eq!((got.width, got.height), (want.width, want.height));
            assert!(got.data == want.data);
        }
    }

    #[test]
    fn an_alpha_plane_is_left_out_of_the_picture() {
        let colour: Vec<f32> = [1000.0, 3000.0, 500.0].iter().flat_map(|&level| sky(10_000, level, 20.0)).collect();
        for (channels, own) in [(4, 3), (5, 3), (2, 1)] {
            let mut data = colour[..own * 10_000].to_vec();
            data.resize(channels * 10_000, 65535.0);
            for converter in [ImageConverter::new, || ImageConverter::new().with_preview_mode()] {
                let got = render(channels, BayerPattern::None, PixelData::Float32(data.clone()), converter());
                let want = render(own, BayerPattern::None, PixelData::Float32(colour[..own * 10_000].to_vec()), converter());
                assert_eq!((got.width, got.is_color), (want.width, own == 3));
                assert!(got.data == want.data, "{channels} channels");
            }
        }
    }

    #[test]
    fn a_sky_at_or_below_zero_is_drawn_as_the_same_sky_above_it() {
        let want = grey(sky(10_000, 1000.0, 10.0));
        for level in [5.0, 0.0, -5.0, -20.0, -3000.0] {
            assert_close(&grey(sky(10_000, level, 10.0)), &want, 2, &format!("sky {level}"));
        }
    }

    #[test]
    fn a_sky_above_65536_is_drawn_with_its_tones() {
        let want = grey(sky(10_000, 2000.0, 500.0));
        for level in [70_000.0, 200_000.0, 3.0e9] {
            let got = grey(sky(10_000, level, level / 400.0));
            let mut sorted = got.clone();
            sorted.sort_unstable();
            assert!((60..=68).contains(&sorted[5000]), "sky {level}: median {}", sorted[5000]);
            // the sky, not the stars: a white point nearer to them draws them brighter
            let of_sky = |v: &[u8]| -> Vec<u8> { v.iter().enumerate().filter(|(i, _)| i % 500 != 250).map(|(_, v)| *v).collect() };
            assert_close(&of_sky(&got), &of_sky(&want), 12, &format!("sky {level}"));
        }
        // one wild pixel, high or low, does not take the sky with it
        for wild in [1.0e12, -1.0e12] {
            let mut data = sky(10_000, 200_000.0, 500.0);
            data[7] = wild;
            let mut got = grey(data);
            got.sort_unstable();
            assert!((60..=68).contains(&got[5000]), "with a pixel of {wild}: median {}", got[5000]);
        }
    }

    #[test]
    fn a_mostly_empty_frame_is_stretched_by_its_other_pixels() {
        let full = sky(10_000, 1000.0, 20.0);
        let want = grey(full.clone());
        let mut data = full;
        data[..6000].fill(0.0);
        let got = grey(data.clone());
        assert!(got[..6000].iter().all(|&v| v == 0));
        assert_close(&got[6000..], &want[6000..], 3, "median 0");
        // the same frame with a few pixels below zero, as an interpolation leaves at an edge
        data[6000..6010].fill(-3.0);
        assert_close(&grey(data)[6010..], &got[6010..], 1, "median 0, some pixels below");
        assert!(grey(vec![0.0; 10_000]).iter().all(|&v| v == 0), "an empty frame stays black");
    }

    /// The integer planes of a colour frame are drawn without a float copy of the whole frame.
    #[test]
    fn a_colour_integer_frame_is_drawn_by_planes_at_every_size() {
        let planes: Vec<f32> = (0..3).flat_map(|c| sky(10_000, 900.0 + 700.0 * c as f32, 25.0)).map(f32::trunc).collect();
        let integers: Vec<u16> = planes.iter().map(|&v| v as u16).collect();
        for factor in [1, 2, 3, 7] {
            for rgba in [false, true] {
                let converter = || {
                    let c = ImageConverter::new().with_downscale(factor);
                    if rgba { c.with_rgba_output() } else { c }
                };
                let got = render(3, BayerPattern::None, PixelData::Uint16(integers.clone()), converter());
                let want = render(3, BayerPattern::None, PixelData::Float32(planes.clone()), converter());
                assert_eq!((got.width, got.height, got.channels), (want.width, want.height, want.channels));
                assert!(got.data == want.data, "factor {factor}, rgba {rgba}");
            }
        }
    }

    /// A picture that has no pixel left at the asked size is an error on every path; one that keeps a pixel is drawn.
    #[test]
    fn a_frame_smaller_than_the_downscale_factor_is_an_error() {
        let bayer = BayerPattern::Rggb;
        for (channels, pattern, vng, preview, least) in [
            (1, BayerPattern::None, false, false, 7),
            (1, BayerPattern::None, false, true, 14),
            (3, BayerPattern::None, false, true, 7),
            (3, bayer, false, false, 7),
            (1, bayer, false, false, 7),
            (1, bayer, true, false, 7),
        ] {
            for (width, height) in [(5, 5), (least - 1, 20), (20, least - 1), (least, least), (20, least)] {
                for float in [false, true] {
                    let n = width * height * channels;
                    let pixels = if float { PixelData::Float32(vec![9.0; n]) } else { PixelData::Uint16(vec![9; n]) };
                    let meta =
                        ImageMetadata { width, height, channels, dtype: DataType::Float32, bayer_pattern: pattern, flip_vertical: true };
                    let mut converter = ImageConverter::new().with_downscale(7);
                    if vng {
                        converter = converter.with_vng_debayer();
                    }
                    if preview {
                        converter = converter.with_preview_mode();
                    }
                    let what = format!("{width}x{height}x{channels} {pattern:?} vng {vng} preview {preview} float {float}");
                    match converter.process_data(meta, pixels) {
                        Ok(image) => {
                            assert!(width.min(height) >= least, "{what}: drawn");
                            assert_eq!(image.data.len(), image.width * image.height * 3, "{what}");
                            assert!(!image.data.is_empty(), "{what}");
                        }
                        Err(e) => {
                            assert!(width.min(height) < least, "{what}: {e:#}");
                            assert!(format!("{e:#}").contains(&format!("{width}x{height}")), "{e:#}");
                        }
                    }
                }
            }
        }
    }

    /// Pixels fewer than the size in the metadata are an error on every path.
    #[test]
    fn a_short_pixel_buffer_is_an_error() {
        for (channels, bayer_pattern) in [(1, BayerPattern::Rggb), (1, BayerPattern::None), (3, BayerPattern::None)] {
            let n = 16 * 16 * channels - 1;
            for converter in [ImageConverter::new(), ImageConverter::new().with_downscale(2), ImageConverter::new().with_preview_mode()] {
                for pixels in [PixelData::Uint16(vec![9; n]), PixelData::Float32(vec![9.0; n])] {
                    let meta = ImageMetadata { channels, bayer_pattern, ..cfa_meta(16, 16, DataType::Uint16) };
                    let e = converter.process_data(meta, pixels).err().expect("an error");
                    assert!(format!("{e:#}").contains("samples"), "{e:#}");
                }
            }
        }
        let huge = ImageMetadata { bayer_pattern: BayerPattern::None, ..cfa_meta(usize::MAX / 2, 4, DataType::Uint16) };
        assert!(ImageConverter::new().process_data(huge, PixelData::Uint16(vec![0; 8])).is_err());
    }
}
