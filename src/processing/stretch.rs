//! The automatic stretch: a midtones transfer whose parameters come from the image's median and MAD.

use rayon::prelude::*;

use crate::processing::color;

/// Quickselect: find k-th smallest element (in-place, modifies slice).
pub(crate) fn quickselect(arr: &mut [f32], k: usize) -> f32 {
    if arr.is_empty() {
        return 0.0;
    }
    if arr.len() == 1 {
        return arr[0];
    }
    let mut left = 0usize;
    let mut right = arr.len() - 1;

    while left < right {
        // For tiny partitions, insertion sort and return
        if right - left < 3 {
            for i in (left + 1)..=right {
                let mut j = i;
                while j > left && arr[j - 1] > arr[j] {
                    arr.swap(j - 1, j);
                    j -= 1;
                }
            }
            return arr[k];
        }

        let mid = left + (right - left) / 2;

        // Median-of-three pivot
        if arr[mid] < arr[left] {
            arr.swap(left, mid);
        }
        if arr[right] < arr[left] {
            arr.swap(left, right);
        }
        if arr[right] < arr[mid] {
            arr.swap(mid, right);
        }

        let pivot = arr[mid];

        // Move pivot to right-1
        arr.swap(mid, right - 1);

        // Partition
        let mut i = left;
        let mut j = right - 1;

        loop {
            i += 1;
            while arr[i] < pivot {
                i += 1;
            }
            j -= 1;
            while arr[j] > pivot {
                j -= 1;
            }
            if i >= j {
                break;
            }
            arr.swap(i, j);
        }

        // Restore pivot
        arr.swap(i, right - 1);

        if i == k {
            return arr[k];
        } else if i > k {
            right = i - 1;
        } else {
            left = i + 1;
        }
    }

    arr[k]
}

pub(crate) fn find_median(data: &mut [f32]) -> f32 {
    let k = data.len() / 2;
    quickselect(data, k)
}

/// The parameters of a midtones transfer. The shadows and the highlights are on the scale where the range's top is 1; they
/// pass 0 and 1 only for data outside the range.
pub struct StretchParams {
    pub shadows: f32,
    pub highlights: f32,
    pub midtones: f32,
}

/// The most samples the statistics are taken over.
const MAX_SAMPLES: usize = 500_000;

/// Every sample of `data`, or [`MAX_SAMPLES`] of them spread evenly from its start to its end.
fn sampled<T: Copy>(data: &[T]) -> impl Iterator<Item = T> + '_ {
    let n = data.len().min(MAX_SAMPLES);
    (0..n).map(move |i| data[(i as u64 * data.len() as u64 / n as u64) as usize])
}

/// The stretch parameters of an image from its median and MAD, over at most 500 000 samples. `max_input` is the value that
/// stands for 1.0. Non-finite samples are left out; when there are no others the parameters change nothing.
///
/// The range is 0 to `max_input`, widened where the data lies outside it: the shadows go below 0 for a sky at or below 0,
/// and the highlights are the highest sample when one is above `max_input`. When more than half of the samples are one
/// value with nothing darker to set it against (the empty part of a stack), the others give the parameters.
pub fn compute_stretch_params(data: &[f32], max_input: f32) -> StretchParams {
    // Skip non-finite samples: float FITS/XISF data commonly carries NaN
    // (registration borders, rejected pixels). Quickselect is purely
    // comparison-based and NaN compares false against everything, so NaN
    // in the sample set yields a NaN median/MADN → NaN shadows/midtones →
    // every pixel stretches to NaN → saturating cast renders the whole
    // frame black with no error.
    params_of(sampled(data).filter(|v| v.is_finite()).collect(), max_input)
}

/// [`compute_stretch_params`] of the finite `samples`.
fn params_of(mut samples: Vec<f32>, max_input: f32) -> StretchParams {
    if samples.is_empty() {
        // Every sample was NaN/Inf (fully blank float frame): neutral
        // params instead of NaN-poisoned ones. midtones = 0.5 is the
        // identity midtones transfer.
        return StretchParams {
            shadows: 0.0,
            highlights: 1.0,
            midtones: 0.5,
        };
    }

    let median = find_median(&mut samples);

    // Compute MADN
    let mut deviations: Vec<f32> = samples.iter().map(|&v| (v - median).abs()).collect();
    let madn = 1.4826 * find_median(&mut deviations);

    // Normalize
    let norm_median = median / max_input;
    let norm_madn = madn / max_input;
    let lowest = samples.iter().copied().fold(0.0, f32::min) / max_input;
    let highest = samples.iter().copied().fold(max_input, f32::max) / max_input;

    // A bright median is an inverted image only on a range with a top: values above it are counts with a high sky.
    let beyond = highest > 1.0;
    let upper_half = !beyond && norm_median > 0.5;

    // Shadows
    let shadows = if upper_half {
        0.0
    } else if norm_madn == 0.0 {
        norm_median.min(0.0)
    } else {
        (norm_median + (-2.8 * norm_madn)).max(lowest)
    };

    // Highlights
    let highlights = if !upper_half || norm_madn == 0.0 {
        highest
    } else {
        (norm_median - (-2.8 * norm_madn)).clamp(0.0, 1.0)
    };

    if norm_median == shadows && samples.iter().any(|&v| v != median) {
        samples.retain(|&v| v != median);
        return params_of(samples, max_input);
    }

    // Midtones Transfer Function (PixInsight STF)
    let b = 0.25f32;
    let (x, m) = if upper_half {
        (b, highlights - norm_median)
    } else if beyond || shadows < 0.0 {
        ((norm_median - shadows) / (highlights - shadows), b)
    } else {
        (norm_median - shadows, b)
    };

    let midtones = if x == 0.0 {
        0.0
    } else if x == m {
        0.5
    } else if x == 1.0 {
        1.0
    } else {
        ((m - 1.0) * x) / ((2.0 * m - 1.0) * x - m)
    };

    StretchParams {
        shadows,
        highlights,
        midtones,
    }
}

/// Compute stretch params directly from u16 data (avoids u16→f32 conversion).
pub fn compute_stretch_params_u16(data: &[u16], max_input: f32) -> StretchParams {
    params_of(sampled(data).map(f32::from).collect(), max_input)
}

/// Fused u16→stretch→u8: converts u16 to f32 and applies STF stretch in one pass.
/// Avoids allocating a separate f32 intermediate buffer.
pub fn apply_stretch_from_u16(
    channel_data: &[u16],
    output: &mut [u8],
    output_offset: usize,
    stride: usize,
    native_shadows: f32,
    native_highlights: f32,
    k1: f32,
    k2: f32,
    midtones: f32,
) {
    for (i, &val) in channel_data.iter().enumerate() {
        output[output_offset + i * stride] =
            stretch_pixel(val as f32, native_shadows, native_highlights, k1, k2, midtones);
    }
}

/// Apply stretch to a channel, writing into `output` at positions `output_offset + i * stride`.
pub fn apply_stretch(
    channel_data: &[f32],
    output: &mut [u8],
    output_offset: usize,
    stride: usize,
    native_shadows: f32,
    native_highlights: f32,
    k1: f32,
    k2: f32,
    midtones: f32,
) {
    #[cfg(target_arch = "x86_64")]
    {
        if is_x86_feature_detected!("avx2") {
            unsafe {
                apply_stretch_avx2(
                    channel_data,
                    output,
                    output_offset,
                    stride,
                    native_shadows,
                    native_highlights,
                    k1,
                    k2,
                    midtones,
                );
            }
        } else {
            apply_stretch_sse2(
                channel_data,
                output,
                output_offset,
                stride,
                native_shadows,
                native_highlights,
                k1,
                k2,
                midtones,
            );
        }
        return;
    }

    #[cfg(target_arch = "aarch64")]
    {
        apply_stretch_neon(
            channel_data,
            output,
            output_offset,
            stride,
            native_shadows,
            native_highlights,
            k1,
            k2,
            midtones,
        );
        return;
    }

    #[cfg(not(any(target_arch = "x86_64", target_arch = "aarch64")))]
    {
        apply_stretch_scalar(
            channel_data,
            output,
            output_offset,
            stride,
            native_shadows,
            native_highlights,
            k1,
            k2,
            midtones,
        );
    }
}

fn stretch_pixel(input: f32, native_shadows: f32, native_highlights: f32, k1: f32, k2: f32, midtones: f32) -> u8 {
    let out = if input < native_shadows {
        0.0f32
    } else if input >= native_highlights {
        255.0f32
    } else {
        let input_floored = input - native_shadows;
        (input_floored * k1) / (input_floored * k2 - midtones)
    };
    out.clamp(0.0, 255.0) as u8
}

#[cfg(not(any(target_arch = "x86_64", target_arch = "aarch64")))]
fn apply_stretch_scalar(
    channel_data: &[f32],
    output: &mut [u8],
    output_offset: usize,
    stride: usize,
    native_shadows: f32,
    native_highlights: f32,
    k1: f32,
    k2: f32,
    midtones: f32,
) {
    for (i, &input) in channel_data.iter().enumerate() {
        output[output_offset + i * stride] =
            stretch_pixel(input, native_shadows, native_highlights, k1, k2, midtones);
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn apply_stretch_avx2(
    channel_data: &[f32],
    output: &mut [u8],
    output_offset: usize,
    stride: usize,
    native_shadows: f32,
    native_highlights: f32,
    k1: f32,
    k2: f32,
    midtones: f32,
) {
    use std::arch::x86_64::*;

    let count = channel_data.len();
    let mut i = 0;

    let v_shadows = _mm256_set1_ps(native_shadows);
    let v_highlights = _mm256_set1_ps(native_highlights);
    let v_k1 = _mm256_set1_ps(k1);
    let v_k2 = _mm256_set1_ps(k2);
    let v_midtones = _mm256_set1_ps(midtones);
    let v_zero = _mm256_setzero_ps();
    let v_255 = _mm256_set1_ps(255.0);

    while i + 8 <= count {
        let input = _mm256_loadu_ps(channel_data.as_ptr().add(i));

        // Masks: CMP returns all-ones or all-zeros per lane
        let mask_low = _mm256_cmp_ps(input, v_shadows, _CMP_LT_OS);
        let mask_high = _mm256_cmp_ps(input, v_highlights, _CMP_GE_OS);

        // Midtones transfer
        let input_floored = _mm256_sub_ps(input, v_shadows);
        let numerator = _mm256_mul_ps(input_floored, v_k1);
        let denominator = _mm256_sub_ps(_mm256_mul_ps(input_floored, v_k2), v_midtones);
        let output_val = _mm256_div_ps(numerator, denominator);

        // Blend: 0 if < shadows, 255 if >= highlights, computed otherwise
        let result = _mm256_blendv_ps(output_val, v_zero, mask_low);
        let result = _mm256_blendv_ps(result, v_255, mask_high);

        // Clamp to [0, 255]
        let clamped = _mm256_min_ps(_mm256_max_ps(result, v_zero), v_255);

        // Convert f32 → i32 → pack to u8
        let output_int = _mm256_cvtps_epi32(clamped);
        // Pack 8x i32 → 8x i16 (with saturation)
        // _mm256_packs_epi32 packs within 128-bit lanes: [0..3,4..7] → [0..3 as i16, 4..7 as i16] per lane
        let packed16 = _mm256_packs_epi32(output_int, output_int);
        // Pack 8x i16 → 8x u8 (with saturation)
        let packed8 = _mm256_packus_epi16(packed16, packed16);

        // Extract the 8 bytes: they're at bytes [0..3] and [16..19] due to lane interleaving
        // Use permute to bring lane1 data adjacent to lane0
        let shuffled = _mm256_permute4x64_epi64(packed8, 0b11_01_10_00);
        let lo128 = _mm256_castsi256_si128(shuffled);

        // Extract low 64 bits (pixels 0-3) and high 64 bits (pixels 4-7)
        let lo = _mm_cvtsi128_si64(lo128) as u64;
        let hi = _mm_cvtsi128_si64(_mm_srli_si128(lo128, 8)) as u64;

        for j in 0..4 {
            output[output_offset + (i + j) * stride] = ((lo >> (j * 8)) & 0xFF) as u8;
        }
        for j in 0..4 {
            output[output_offset + (i + 4 + j) * stride] = ((hi >> (j * 8)) & 0xFF) as u8;
        }

        i += 8;
    }

    // Scalar remainder
    for idx in i..count {
        output[output_offset + idx * stride] =
            stretch_pixel(channel_data[idx], native_shadows, native_highlights, k1, k2, midtones);
    }
}

#[cfg(target_arch = "x86_64")]
fn apply_stretch_sse2(
    channel_data: &[f32],
    output: &mut [u8],
    output_offset: usize,
    stride: usize,
    native_shadows: f32,
    native_highlights: f32,
    k1: f32,
    k2: f32,
    midtones: f32,
) {
    use std::arch::x86_64::*;

    let count = channel_data.len();
    let mut i = 0;

    unsafe {
        let v_shadows = _mm_set1_ps(native_shadows);
        let v_highlights = _mm_set1_ps(native_highlights);
        let v_k1 = _mm_set1_ps(k1);
        let v_k2 = _mm_set1_ps(k2);
        let v_midtones = _mm_set1_ps(midtones);
        let v_zero = _mm_setzero_ps();
        let v_255 = _mm_set1_ps(255.0);

        while i + 4 <= count {
            let input = _mm_loadu_ps(channel_data.as_ptr().add(i));

            let mask_low = _mm_cmplt_ps(input, v_shadows);
            let mask_high = _mm_cmpge_ps(input, v_highlights);

            let input_floored = _mm_sub_ps(input, v_shadows);
            let numerator = _mm_mul_ps(input_floored, v_k1);
            let denominator = _mm_sub_ps(_mm_mul_ps(input_floored, v_k2), v_midtones);
            let output_val = _mm_div_ps(numerator, denominator);

            // Blend: 0 if < shadows, 255 if >= highlights, computed otherwise
            let all_ones = _mm_castsi128_ps(_mm_set1_epi32(-1));
            let mid_mask = _mm_andnot_ps(mask_low, _mm_andnot_ps(mask_high, all_ones));
            let result = _mm_or_ps(
                _mm_and_ps(output_val, mid_mask),
                _mm_and_ps(v_255, mask_high),
            );

            let clamped = _mm_min_ps(_mm_max_ps(result, v_zero), v_255);
            let output_int = _mm_cvtps_epi32(clamped);
            let packed16 = _mm_packs_epi32(output_int, output_int);
            let packed8 = _mm_packus_epi16(packed16, packed16);
            let packed = _mm_cvtsi128_si32(packed8) as u32;

            for j in 0..4 {
                output[output_offset + (i + j) * stride] = ((packed >> (j * 8)) & 0xFF) as u8;
            }

            i += 4;
        }
    }

    // Scalar remainder
    for idx in i..count {
        output[output_offset + idx * stride] =
            stretch_pixel(channel_data[idx], native_shadows, native_highlights, k1, k2, midtones);
    }
}

#[cfg(target_arch = "aarch64")]
fn apply_stretch_neon(
    channel_data: &[f32],
    output: &mut [u8],
    output_offset: usize,
    stride: usize,
    native_shadows: f32,
    native_highlights: f32,
    k1: f32,
    k2: f32,
    midtones: f32,
) {
    use std::arch::aarch64::*;

    let count = channel_data.len();
    let mut i = 0;

    unsafe {
        let v_shadows = vdupq_n_f32(native_shadows);
        let v_highlights = vdupq_n_f32(native_highlights);
        let v_k1 = vdupq_n_f32(k1);
        let v_k2 = vdupq_n_f32(k2);
        let v_midtones = vdupq_n_f32(midtones);
        let v_zero = vdupq_n_f32(0.0);
        let v_255 = vdupq_n_f32(255.0);

        while i + 4 <= count {
            let input = vld1q_f32(channel_data.as_ptr().add(i));

            let mask_low = vcltq_f32(input, v_shadows);
            let mask_high = vcgeq_f32(input, v_highlights);

            let input_floored = vsubq_f32(input, v_shadows);
            let numerator = vmulq_f32(input_floored, v_k1);
            let denominator = vsubq_f32(vmulq_f32(input_floored, v_k2), v_midtones);

            // A true division: a reciprocal estimate lands just under a whole level, and white came out as 254.
            let output_val = vdivq_f32(numerator, denominator);

            let result = vbslq_f32(mask_low, v_zero, output_val);
            let result = vbslq_f32(mask_high, v_255, result);

            let clamped = vminq_f32(vmaxq_f32(result, v_zero), v_255);
            let output_int = vcvtq_u32_f32(clamped);
            let output_16 = vmovn_u32(output_int);
            let output_8 = vmovn_u16(vcombine_u16(output_16, output_16));

            let mut packed = [0u8; 8];
            vst1_u8(packed.as_mut_ptr(), output_8);

            for j in 0..4 {
                output[output_offset + (i + j) * stride] = packed[j];
            }

            i += 4;
        }
    }

    // Scalar remainder
    for idx in i..count {
        output[output_offset + idx * stride] =
            stretch_pixel(channel_data[idx], native_shadows, native_highlights, k1, k2, midtones);
    }
}

/// Pixels per parallel work unit for the whole-frame stretch passes below.
///
/// Must be a multiple of 8, the widest SIMD body. The SIMD bodies and their
/// scalar tails do not round alike on x86 (the vector path rounds to nearest,
/// the scalar tail truncates), so *which* pixels land in a tail is part of the output. With
/// chunk starts on the same 8-pixel grid as one pass over the whole channel,
/// every chunk but the last is pure SIMD body and the last one carries exactly
/// the original tail: byte-identical to the single pass for any width.
/// (Splitting per image row would put `width % 8` tail pixels on every row.)
pub(crate) const PAR_CHUNK: usize = 32 * 1024;
#[allow(clippy::manual_is_multiple_of)] // `is_multiple_of` needs Rust 1.87
const _: () = assert!(PAR_CHUNK % 8 == 0);

/// `(native_shadows, native_highlights, k1, k2, midtones)`, as `apply_stretch` takes them.
pub(crate) type StretchCoeffs = (f32, f32, f32, f32, f32);

/// The signature shared by `apply_stretch` and its per-ISA bodies.
type StretchKernel = fn(&[f32], &mut [u8], usize, usize, f32, f32, f32, f32, f32);

/// Stretch a mono u16 plane straight into interleaved RGB (`bpp` 3) or RGBA
/// (`bpp` 4, alpha 255), in parallel, without a full-frame gray intermediate.
pub(crate) fn stretch_gray_u16_interleaved(data: &[u16], out: &mut [u8], bpp: usize, c: StretchCoeffs) {
    assert_eq!(out.len(), data.len() * bpp, "output must hold bpp bytes per pixel");
    let (ns, nh, k1, k2, m) = c;
    out.par_chunks_mut(PAR_CHUNK * bpp)
        .zip(data.par_chunks(PAR_CHUNK))
        .for_each_init(
            || vec![0u8; PAR_CHUNK],
            |gray, (o, src)| {
                let gray = &mut gray[..src.len()];
                apply_stretch_from_u16(src, gray, 0, 1, ns, nh, k1, k2, m);
                replicate_gray(gray, o, bpp);
            },
        );
}

/// [`stretch_gray_u16_interleaved`] for a mono f32 plane.
pub(crate) fn stretch_gray_f32_interleaved(data: &[f32], out: &mut [u8], bpp: usize, c: StretchCoeffs) {
    stretch_gray_f32_interleaved_with(apply_stretch, data, out, bpp, c);
}

fn stretch_gray_f32_interleaved_with(
    kernel: StretchKernel,
    data: &[f32],
    out: &mut [u8],
    bpp: usize,
    c: StretchCoeffs,
) {
    assert_eq!(out.len(), data.len() * bpp, "output must hold bpp bytes per pixel");
    let (ns, nh, k1, k2, m) = c;
    out.par_chunks_mut(PAR_CHUNK * bpp)
        .zip(data.par_chunks(PAR_CHUNK))
        .for_each_init(
            || vec![0u8; PAR_CHUNK],
            |gray, (o, src)| {
                let gray = &mut gray[..src.len()];
                kernel(src, gray, 0, 1, ns, nh, k1, k2, m);
                replicate_gray(gray, o, bpp);
            },
        );
}

fn replicate_gray(gray: &[u8], out: &mut [u8], bpp: usize) {
    if bpp == 4 {
        color::replicate_gray_to_rgba_into(gray, out);
    } else {
        color::replicate_gray_to_rgb_into(gray, out);
    }
}

/// Stretch planar channels (RRR…GGG…BBB…, `channel_size` pixels each, one
/// coefficient set per channel) into interleaved RGB (`bpp` 3) or RGBA (`bpp`
/// 4, alpha 255), in parallel over pixel chunks.
pub(crate) fn stretch_planar_interleaved(
    planes: &[f32],
    channel_size: usize,
    out: &mut [u8],
    bpp: usize,
    coeffs: &[StretchCoeffs],
) {
    stretch_planar_interleaved_with(apply_stretch, planes, channel_size, out, bpp, coeffs);
}

/// [`stretch_planar_interleaved`] for u16 planes: the same bytes as for their float copy, which is made a chunk at a time.
pub(crate) fn stretch_planar_u16_interleaved(
    planes: &[u16],
    channel_size: usize,
    out: &mut [u8],
    bpp: usize,
    coeffs: &[StretchCoeffs],
) {
    out.par_chunks_mut(PAR_CHUNK * bpp).enumerate().for_each_init(Vec::new, |floats: &mut Vec<f32>, (k, o)| {
        let (start, len) = (k * PAR_CHUNK, o.len() / bpp);
        floats.clear();
        for plane in planes.chunks_exact(channel_size) {
            floats.extend(plane[start..start + len].iter().map(|&v| f32::from(v)));
        }
        stretch_planar_interleaved_with(apply_stretch, floats, len, o, bpp, coeffs);
    });
}

fn stretch_planar_interleaved_with(
    kernel: StretchKernel,
    planes: &[f32],
    channel_size: usize,
    out: &mut [u8],
    bpp: usize,
    coeffs: &[StretchCoeffs],
) {
    assert!(coeffs.len() <= bpp, "more channels than output bytes per pixel");
    assert!(planes.len() >= coeffs.len() * channel_size, "planes shorter than channels x channel_size");
    assert_eq!(out.len(), channel_size * bpp, "output must hold bpp bytes per pixel");
    out.par_chunks_mut(PAR_CHUNK * bpp).enumerate().for_each(|(k, o)| {
        let start = k * PAR_CHUNK;
        let end = start + o.len() / bpp;
        for (c, &(ns, nh, k1, k2, m)) in coeffs.iter().enumerate() {
            let plane = &planes[c * channel_size..(c + 1) * channel_size];
            kernel(&plane[start..end], o, c, bpp, ns, nh, k1, k2, m);
        }
        if bpp == 4 {
            for px in o.chunks_exact_mut(4) {
                px[3] = 255;
            }
        }
    });
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Deterministic pseudo-noise so tests don't need a rand dependency.
    fn synth_background(n: usize, level: f32, spread: f32) -> Vec<f32> {
        (0..n)
            .map(|i| {
                let t = (i as f32 * 0.731).sin() * (i as f32 * 0.0137).cos();
                level + t * spread
            })
            .collect()
    }

    #[test]
    fn nan_heavy_samples_produce_finite_params() {
        // ~30% NaN (registration-border case). Pre-fix this poisoned the
        // MADN median and every parameter came back NaN → all-black frame.
        let mut data = synth_background(10_000, 500.0, 30.0);
        for i in 0..data.len() {
            if i % 3 == 0 {
                data[i] = f32::NAN;
            }
        }
        let p = compute_stretch_params(&data, 65536.0);
        assert!(p.shadows.is_finite(), "shadows must be finite, got {}", p.shadows);
        assert!(p.highlights.is_finite(), "highlights must be finite");
        assert!(p.midtones.is_finite(), "midtones must be finite");
        assert!(p.highlights > p.shadows, "stretch range must be non-empty");

        // And real pixel values must still render non-black through the
        // stretch (the background level should land mid-gray, not 0).
        let hs = 1.0 / (p.highlights - p.shadows);
        let ns = p.shadows * 65536.0;
        let nh = p.highlights * 65536.0;
        let k1 = (p.midtones - 1.0) * hs * 255.0 / 65536.0;
        let k2 = (2.0 * p.midtones - 1.0) * hs / 65536.0;
        let bg = stretch_pixel(500.0, ns, nh, k1, k2, p.midtones);
        assert!(bg > 10, "background must render visibly, got {}", bg);
    }

    #[test]
    fn all_nan_falls_back_to_neutral_params() {
        let data = vec![f32::NAN; 4096];
        let p = compute_stretch_params(&data, 65536.0);
        assert_eq!(p.shadows, 0.0);
        assert_eq!(p.highlights, 1.0);
        assert_eq!(p.midtones, 0.5);
    }

    #[test]
    fn inf_samples_are_ignored() {
        let mut data = synth_background(10_000, 500.0, 30.0);
        data[100] = f32::INFINITY;
        data[200] = f32::NEG_INFINITY;
        let clean = synth_background(10_000, 500.0, 30.0);
        let p_dirty = compute_stretch_params(&data, 65536.0);
        let p_clean = compute_stretch_params(&clean, 65536.0);
        // Two Inf samples out of 10k must not move the params measurably.
        assert!((p_dirty.shadows - p_clean.shadows).abs() < 1e-4);
        assert!((p_dirty.midtones - p_clean.midtones).abs() < 1e-4);
    }

    /// The STF is scale-adaptive: the same image in the u16 ADU domain and
    /// as PixInsight-style [0,1] floats must stretch to (nearly) the same
    /// 8-bit output. Locks in behavior verified during the 2026-06-10 audit
    /// so future max_input changes can't silently break float rendering.
    #[test]
    fn unit_range_floats_stretch_like_u16() {
        let adu = synth_background(50_000, 500.0, 30.0);
        let unit: Vec<f32> = adu.iter().map(|v| v / 65535.0).collect();

        let pa = compute_stretch_params(&adu, 65536.0);
        let pu = compute_stretch_params(&unit, 65536.0);

        let render = |p: &StretchParams, v: f32| -> u8 {
            let hs = 1.0 / (p.highlights - p.shadows);
            let ns = p.shadows * 65536.0;
            let nh = p.highlights * 65536.0;
            let k1 = (p.midtones - 1.0) * hs * 255.0 / 65536.0;
            let k2 = (2.0 * p.midtones - 1.0) * hs / 65536.0;
            stretch_pixel(v, ns, nh, k1, k2, p.midtones)
        };

        for &probe in &[440.0f32, 500.0, 560.0, 800.0, 5000.0, 65000.0] {
            let a = render(&pa, probe) as i32;
            let u = render(&pu, probe / 65535.0) as i32;
            assert!(
                (a - u).abs() <= 3,
                "u16-domain ({probe} ADU) → {a}, [0,1]-domain → {u}: must agree within 3"
            );
        }
    }

    // ---- Chunked whole-frame passes vs the single-pass bodies they replaced ----
    //
    // The oracles below are the pre-1.6 pipeline bodies: one kernel call over
    // the whole channel (stride `bpp` for colour), then gray→RGB(A) by copy.
    // Each is run with the same kernel as the chunked pass, for every kernel
    // the host can execute, so the SSE2 path is checked even on AVX2 hardware.

    const SIZES: &[usize] = &[
        0, 1, 2, 3, 5, 7, 8, 9, 15, 16, 17, 1003 * 7, 1006 * 5,
        PAR_CHUNK - 1, PAR_CHUNK, PAR_CHUNK + 1, PAR_CHUNK + 7, 2 * PAR_CHUNK + 5, 100_003,
    ];

    fn scalar_kernel(d: &[f32], o: &mut [u8], off: usize, stride: usize, ns: f32, nh: f32, k1: f32, k2: f32, m: f32) {
        for (i, &v) in d.iter().enumerate() {
            o[off + i * stride] = stretch_pixel(v, ns, nh, k1, k2, m);
        }
    }

    #[cfg(target_arch = "x86_64")]
    fn sse2_kernel(d: &[f32], o: &mut [u8], off: usize, stride: usize, ns: f32, nh: f32, k1: f32, k2: f32, m: f32) {
        apply_stretch_sse2(d, o, off, stride, ns, nh, k1, k2, m);
    }

    #[cfg(target_arch = "x86_64")]
    fn avx2_kernel(d: &[f32], o: &mut [u8], off: usize, stride: usize, ns: f32, nh: f32, k1: f32, k2: f32, m: f32) {
        assert!(is_x86_feature_detected!("avx2"));
        unsafe { apply_stretch_avx2(d, o, off, stride, ns, nh, k1, k2, m) };
    }

    fn kernels() -> Vec<(&'static str, StretchKernel)> {
        let mut k: Vec<(&'static str, StretchKernel)> = vec![("dispatch", apply_stretch), ("scalar", scalar_kernel)];
        #[cfg(target_arch = "x86_64")]
        {
            k.push(("sse2", sse2_kernel));
            if is_x86_feature_detected!("avx2") {
                k.push(("avx2", avx2_kernel));
            }
        }
        k
    }

    /// Frame-like data spanning below-shadows, the curve and above-highlights,
    /// with NaN sprinkled in (float frames carry it).
    fn frame_f32(n: usize, seed: usize) -> Vec<f32> {
        (0..n)
            .map(|i| {
                let j = i.wrapping_mul(2654435761).wrapping_add(seed);
                if j % 997 == 0 {
                    f32::NAN
                } else {
                    let t = ((j % 10007) as f32 / 10007.0).powi(3);
                    400.0 + t * 64000.0
                }
            })
            .collect()
    }

    fn coeffs_for(data: &[f32]) -> StretchCoeffs {
        let p = compute_stretch_params(data, 65536.0);
        let hs = if p.highlights == p.shadows { 1.0 } else { 1.0 / (p.highlights - p.shadows) };
        (
            p.shadows * 65536.0,
            p.highlights * 65536.0,
            (p.midtones - 1.0) * hs * 255.0 / 65536.0,
            (2.0 * p.midtones - 1.0) * hs / 65536.0,
            p.midtones,
        )
    }

    fn replicate_oracle(gray: &[u8], bpp: usize) -> Vec<u8> {
        gray.iter()
            .flat_map(|&g| if bpp == 4 { vec![g, g, g, 255] } else { vec![g, g, g] })
            .collect()
    }

    #[test]
    fn chunked_gray_f32_is_byte_identical_to_one_pass() {
        for (name, kernel) in kernels() {
            for &n in SIZES {
                let data = frame_f32(n, n);
                let c = if n > 0 { coeffs_for(&data) } else { (0.0, 65536.0, 0.001, 0.0001, 0.5) };
                let mut gray = vec![0u8; n];
                kernel(&data, &mut gray, 0, 1, c.0, c.1, c.2, c.3, c.4);
                for bpp in [3, 4] {
                    let mut out = vec![0u8; n * bpp];
                    stretch_gray_f32_interleaved_with(kernel, &data, &mut out, bpp, c);
                    assert!(out == replicate_oracle(&gray, bpp), "{name}: n={n} bpp={bpp}");
                }
            }
        }
    }

    #[test]
    fn chunked_gray_u16_is_byte_identical_to_one_pass() {
        for &n in SIZES {
            let data: Vec<u16> = frame_f32(n, 3 * n)
                .into_iter()
                .map(|v| if v.is_nan() { 0 } else { v as u16 })
                .collect();
            let as_f32: Vec<f32> = data.iter().map(|&v| v as f32).collect();
            let c = if n > 0 { coeffs_for(&as_f32) } else { (0.0, 65536.0, 0.001, 0.0001, 0.5) };
            let mut gray = vec![0u8; n];
            apply_stretch_from_u16(&data, &mut gray, 0, 1, c.0, c.1, c.2, c.3, c.4);
            for bpp in [3, 4] {
                let mut out = vec![0u8; n * bpp];
                stretch_gray_u16_interleaved(&data, &mut out, bpp, c);
                assert!(out == replicate_oracle(&gray, bpp), "n={n} bpp={bpp}");
            }
        }
    }

    #[test]
    fn chunked_planar_is_byte_identical_to_one_pass() {
        for (name, kernel) in kernels() {
            for &n in SIZES {
                let planes: Vec<f32> = (0..3).flat_map(|c| frame_f32(n, 7 * n + c)).collect();
                let coeffs: Vec<StretchCoeffs> = (0..3)
                    .map(|c| if n > 0 { coeffs_for(&planes[c * n..(c + 1) * n]) } else { (0.0, 65536.0, 0.001, 0.0001, 0.5) })
                    .collect();
                for bpp in [3, 4] {
                    let mut oracle = vec![0u8; n * bpp];
                    for (c, &(ns, nh, k1, k2, m)) in coeffs.iter().enumerate() {
                        kernel(&planes[c * n..(c + 1) * n], &mut oracle, c, bpp, ns, nh, k1, k2, m);
                    }
                    if bpp == 4 {
                        for i in 0..n {
                            oracle[i * 4 + 3] = 255;
                        }
                    }
                    let mut out = vec![0u8; n * bpp];
                    stretch_planar_interleaved_with(kernel, &planes, n, &mut out, bpp, &coeffs);
                    assert!(out == oracle, "{name}: n={n} bpp={bpp}");
                }
            }
        }
    }

    /// Guards the guard: on x86 the SIMD bodies round to nearest while the
    /// scalar tail truncates, so a split that moves pixels into a tail (one
    /// call per 1003-pixel row) must change bytes. If this ever stops holding,
    /// the identity tests above no longer prove anything about chunk alignment.
    #[cfg(target_arch = "x86_64")]
    #[test]
    fn a_misaligned_split_would_change_bytes() {
        let (w, h) = (1003, 7);
        let data = frame_f32(w * h, 11);
        let c = coeffs_for(&data);
        for (name, kernel) in kernels().into_iter().filter(|(n, _)| *n == "sse2" || *n == "avx2") {
            let mut whole = vec![0u8; w * h];
            kernel(&data, &mut whole, 0, 1, c.0, c.1, c.2, c.3, c.4);
            let mut per_row = vec![0u8; w * h];
            for (src, dst) in data.chunks(w).zip(per_row.chunks_mut(w)) {
                kernel(src, dst, 0, 1, c.0, c.1, c.2, c.3, c.4);
            }
            assert!(whole != per_row, "{name}: per-row split unexpectedly identical");
        }
    }

    #[test]
    fn a_frame_inside_the_range_keeps_its_parameters() {
        let mut data: Vec<f32> = (0..10_000u32).map(|i| 470.0 + (i.wrapping_mul(2_654_435_761) >> 16) as f32 % 61.0).collect();
        let bits = |p: StretchParams| [p.shadows.to_bits(), p.highlights.to_bits(), p.midtones.to_bits()];
        let before = bits(compute_stretch_params(&data, 65536.0));
        // recorded with the code of 2.1.1
        assert_eq!(before, [1004199307, 1065353216, 993686537]);
        // a few pixels below zero do not move a black point that lies above it
        let (low, high) = (data.iter().position(|&v| v < 480.0).unwrap(), data.iter().position(|&v| v > 520.0).unwrap());
        data[low] = -5.0;
        data[high] = 65535.0;
        assert_eq!(bits(compute_stretch_params(&data, 65536.0)), before);
    }

    #[test]
    fn the_statistics_cover_the_frame_to_its_end() {
        // 999 000 samples: a sample of the first 500 000 sees the upper half only
        let mut data = synth_background(999_000, 1000.0, 30.0);
        for v in &mut data[499_500..] {
            *v += 5000.0;
        }
        let integers: Vec<u16> = data.iter().map(|&v| v as u16).collect();
        let forward = [compute_stretch_params(&data, 65536.0).shadows, compute_stretch_params_u16(&integers, 65536.0).shadows];
        data.reverse();
        let integers: Vec<u16> = data.iter().map(|&v| v as u16).collect();
        let backward = [compute_stretch_params(&data, 65536.0).shadows, compute_stretch_params_u16(&integers, 65536.0).shadows];
        for (f, b) in forward.iter().zip(backward) {
            assert!((f - b).abs() * 65536.0 < 100.0, "shadows {} and {}", f * 65536.0, b * 65536.0);
        }
    }

    /// A black point below 0 and a white point above 65536 are plain numbers to every kernel: each draws what the formula
    /// gives, to the level its rounding leaves.
    #[test]
    fn the_kernels_agree_on_a_range_outside_0_to_65536() {
        let (n, levels) = (4003, 0.05f32);
        for (low, high) in [(-60.0f32, 90.0f32), (-3.0e5, -2.9e5), (1.9e5, 2.6e5), (2.9e9, 3.4e9)] {
            // the lowest twentieth is the sky, the rest rises to the stars
            let data: Vec<f32> = (0..n)
                .map(|i| {
                    let t = i as f32 / (n - 1) as f32;
                    low + (high - low) * if t < 0.8 { levels * t } else { levels + (1.0 - levels) * (t - 0.8) / 0.2 }
                })
                .collect();
            let c = coeffs_for(&data);
            assert!(c.0 < 0.0 || c.1 > 65536.0, "the range is outside: {c:?}");
            let (ns, nh, m) = (f64::from(c.0), f64::from(c.1), f64::from(c.4));
            let exact = |v: f32| {
                let x = (f64::from(v) - ns) / (nh - ns);
                if x <= 0.0 { 0.0 } else if x >= 1.0 { 255.0 } else { 255.0 * (m - 1.0) * x / ((2.0 * m - 1.0) * x - m) }
            };
            for (name, kernel) in kernels() {
                let mut out = vec![0u8; n];
                kernel(&data, &mut out, 0, 1, c.0, c.1, c.2, c.3, c.4);
                for (&v, &got) in data.iter().zip(&out) {
                    assert!((f64::from(got) - exact(v)).abs() <= 1.5, "{name}, {low}..{high}: {v} gives {got}, not {}", exact(v));
                }
                assert!(out[0] < 64 && (c.1 <= 65536.0 || out[n - 1] >= 254), "{name}: {} to {}", out[0], out[n - 1]);
            }
        }
    }

    /// Each step leaves out more than half of the samples, so the statistics end, whatever values repeat.
    #[test]
    fn repeated_values_end_the_statistics() {
        // 0 on 2^19 samples, -1 on 2^18, -2 on 2^17, ... : every rest is again mostly one value
        let mut data = Vec::new();
        for k in (0..19).rev() {
            data.extend(std::iter::repeat_n(k as f32 - 18.0, 1 << k));
        }
        data.push(7.0);
        let p = compute_stretch_params(&data, 65536.0);
        assert!(p.shadows.is_finite() && p.midtones.is_finite() && p.highlights > p.shadows);
    }

    /// Where the exact level is a whole number the vector body and the scalar code give the same one: white is 255.
    #[cfg(target_arch = "aarch64")]
    #[test]
    fn the_neon_body_divides_like_the_scalar_code() {
        let data: Vec<f32> = (0..65536).map(|v| v as f32).collect();
        for m in [0.0f32, 0.01, 0.2, 0.5] {
            let (k1, k2) = ((m - 1.0) * 255.0 / 65536.0, (2.0 * m - 1.0) / 65536.0);
            let mut neon = vec![0u8; data.len()];
            apply_stretch_neon(&data, &mut neon, 0, 1, 0.0, 65536.0, k1, k2, m);
            let scalar: Vec<u8> = data.iter().map(|&v| stretch_pixel(v, 0.0, 65536.0, k1, k2, m)).collect();
            assert_eq!(neon, scalar, "midtones {m}");
        }
    }
}
