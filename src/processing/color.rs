//! Channel layout and sample conversions (gray to RGB, `u16` to `f32`), SIMD where the CPU has it.

/// Replicate grayscale u8 to interleaved RGB u8.
pub fn replicate_gray_to_rgb(gray: &[u8]) -> Vec<u8> {
    let mut rgb = vec![0u8; gray.len() * 3];
    replicate_gray_to_rgb_into(gray, &mut rgb);
    rgb
}

/// Replicate grayscale u8 into a caller-provided interleaved RGB buffer
/// (`rgb.len() == gray.len() * 3`).
pub fn replicate_gray_to_rgb_into(gray: &[u8], rgb: &mut [u8]) {
    assert_eq!(rgb.len(), gray.len() * 3, "RGB buffer must be 3x the gray length");

    #[cfg(target_arch = "x86_64")]
    {
        if is_x86_feature_detected!("avx2") {
            unsafe { gray_to_rgb_avx2(gray, rgb) };
        } else {
            gray_to_rgb_sse2(gray, rgb);
        }
    }

    #[cfg(target_arch = "aarch64")]
    {
        gray_to_rgb_neon(gray, rgb);
    }

    #[cfg(not(any(target_arch = "x86_64", target_arch = "aarch64")))]
    {
        gray_to_rgb_scalar(gray, rgb);
    }
}

#[allow(dead_code)]
fn gray_to_rgb_scalar(gray: &[u8], rgb: &mut [u8]) {
    for (i, &val) in gray.iter().enumerate() {
        rgb[i * 3] = val;
        rgb[i * 3 + 1] = val;
        rgb[i * 3 + 2] = val;
    }
}

#[cfg(target_arch = "aarch64")]
fn gray_to_rgb_neon(gray: &[u8], rgb: &mut [u8]) {
    use std::arch::aarch64::*;

    let count = gray.len();
    let mut i = 0;

    unsafe {
        // Process 16 pixels at a time (reads 16 bytes, writes 48 bytes)
        while i + 16 <= count {
            let g = vld1q_u8(gray.as_ptr().add(i));
            let triplet = uint8x16x3_t(g, g, g);
            vst3q_u8(rgb.as_mut_ptr().add(i * 3), triplet);
            i += 16;
        }
    }

    // Scalar remainder
    for idx in i..count {
        rgb[idx * 3] = gray[idx];
        rgb[idx * 3 + 1] = gray[idx];
        rgb[idx * 3 + 2] = gray[idx];
    }
}

// SSSE3 path using _mm_shuffle_epi8 (pshufb). Virtually all x86_64 CPUs
// since 2006 (Core 2) support SSSE3, so this is the effective baseline.
// Falls back to scalar only on very old AMD CPUs without SSSE3.
#[cfg(target_arch = "x86_64")]
fn gray_to_rgb_sse2(gray: &[u8], rgb: &mut [u8]) {
    if is_x86_feature_detected!("ssse3") {
        unsafe { gray_to_rgb_ssse3(gray, rgb) };
    } else {
        gray_to_rgb_scalar(gray, rgb);
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "ssse3")]
unsafe fn gray_to_rgb_ssse3(gray: &[u8], rgb: &mut [u8]) {
    use std::arch::x86_64::*;

    let count = gray.len();
    let mut i = 0;

    // Same shuffle masks as the AVX2 path but using 128-bit pshufb
    let shuf0 = _mm_setr_epi8(0,0,0, 1,1,1, 2,2,2, 3,3,3, 4,4,4, 5);
    let shuf1 = _mm_setr_epi8(5,5, 6,6,6, 7,7,7, 8,8,8, 9,9,9, 10,10);
    let shuf2 = _mm_setr_epi8(10, 11,11,11, 12,12,12, 13,13,13, 14,14,14, 15,15,15);

    // Process 16 input pixels → 48 output bytes per iteration
    while i + 16 <= count {
        let g = _mm_loadu_si128(gray.as_ptr().add(i) as *const __m128i);

        let out0 = _mm_shuffle_epi8(g, shuf0);
        let out1 = _mm_shuffle_epi8(g, shuf1);
        let out2 = _mm_shuffle_epi8(g, shuf2);

        let base = i * 3;
        _mm_storeu_si128(rgb.as_mut_ptr().add(base) as *mut __m128i, out0);
        _mm_storeu_si128(rgb.as_mut_ptr().add(base + 16) as *mut __m128i, out1);
        _mm_storeu_si128(rgb.as_mut_ptr().add(base + 32) as *mut __m128i, out2);

        i += 16;
    }

    // Scalar remainder
    for idx in i..count {
        let val = *gray.get_unchecked(idx);
        let out = idx * 3;
        *rgb.get_unchecked_mut(out) = val;
        *rgb.get_unchecked_mut(out + 1) = val;
        *rgb.get_unchecked_mut(out + 2) = val;
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn gray_to_rgb_avx2(gray: &[u8], rgb: &mut [u8]) {
    use std::arch::x86_64::*;

    let count = gray.len();
    let mut i = 0;

    // With AVX2 we have _mm256_shuffle_epi8 (SSSE3 + AVX2)
    // Process 32 input pixels → 96 output bytes at a time
    // Strategy: load 32 bytes, use shuffle to create 3x32 byte blocks

    // Shuffle masks to triplicate bytes within 128-bit lanes
    // For first 16 output bytes from first 5-6 input bytes:
    // We process 10 pixels at a time from a 128-bit lane (30 output bytes fits in ~2 stores)

    // Simpler approach: process 16 pixels per iteration using __m128i + pshufb
    let shuf0 = _mm_setr_epi8(0,0,0, 1,1,1, 2,2,2, 3,3,3, 4,4,4, 5);
    let shuf1 = _mm_setr_epi8(5,5, 6,6,6, 7,7,7, 8,8,8, 9,9,9, 10,10);
    let shuf2 = _mm_setr_epi8(10, 11,11,11, 12,12,12, 13,13,13, 14,14,14, 15,15,15);

    while i + 16 <= count {
        let g = _mm_loadu_si128(gray.as_ptr().add(i) as *const __m128i);

        // pshufb to create triplets
        let out0 = _mm_shuffle_epi8(g, shuf0); // bytes 0-15 of output (pixels 0-5)
        let out1 = _mm_shuffle_epi8(g, shuf1); // bytes 16-31 of output (pixels 5-10)
        let out2 = _mm_shuffle_epi8(g, shuf2); // bytes 32-47 of output (pixels 10-15)

        let base = i * 3;
        _mm_storeu_si128(rgb.as_mut_ptr().add(base) as *mut __m128i, out0);
        _mm_storeu_si128(rgb.as_mut_ptr().add(base + 16) as *mut __m128i, out1);
        _mm_storeu_si128(rgb.as_mut_ptr().add(base + 32) as *mut __m128i, out2);

        i += 16;
    }

    // Scalar remainder
    for idx in i..count {
        let val = gray[idx];
        let out = idx * 3;
        *rgb.get_unchecked_mut(out) = val;
        *rgb.get_unchecked_mut(out + 1) = val;
        *rgb.get_unchecked_mut(out + 2) = val;
    }
}

/// Replicate grayscale u8 to interleaved RGBA u8 (alpha = 255).
pub fn replicate_gray_to_rgba(gray: &[u8]) -> Vec<u8> {
    let mut rgba = vec![0u8; gray.len() * 4];
    replicate_gray_to_rgba_into(gray, &mut rgba);
    rgba
}

/// Replicate grayscale u8 into a caller-provided interleaved RGBA buffer
/// (`rgba.len() == gray.len() * 4`, alpha = 255).
pub fn replicate_gray_to_rgba_into(gray: &[u8], rgba: &mut [u8]) {
    assert_eq!(rgba.len(), gray.len() * 4, "RGBA buffer must be 4x the gray length");

    #[cfg(target_arch = "aarch64")]
    {
        gray_to_rgba_neon(gray, rgba);
    }

    #[cfg(not(target_arch = "aarch64"))]
    {
        gray_to_rgba_scalar(gray, rgba);
    }
}

#[allow(dead_code)]
fn gray_to_rgba_scalar(gray: &[u8], rgba: &mut [u8]) {
    for (i, &val) in gray.iter().enumerate() {
        let base = i * 4;
        rgba[base] = val;
        rgba[base + 1] = val;
        rgba[base + 2] = val;
        rgba[base + 3] = 255;
    }
}

#[cfg(target_arch = "aarch64")]
fn gray_to_rgba_neon(gray: &[u8], rgba: &mut [u8]) {
    use std::arch::aarch64::*;

    let count = gray.len();
    let mut i = 0;

    unsafe {
        let alpha = vdupq_n_u8(255);
        while i + 16 <= count {
            let g = vld1q_u8(gray.as_ptr().add(i));
            let quad = uint8x16x4_t(g, g, g, alpha);
            vst4q_u8(rgba.as_mut_ptr().add(i * 4), quad);
            i += 16;
        }
    }

    for idx in i..count {
        let base = idx * 4;
        rgba[base] = gray[idx];
        rgba[base + 1] = gray[idx];
        rgba[base + 2] = gray[idx];
        rgba[base + 3] = 255;
    }
}

/// Vertical flip of an image with `bytes_per_pixel` bytes per pixel.
///
/// Row pairs (y, height-1-y) are swapped in parallel; an odd middle row stays.
pub fn vertical_flip(data: &mut [u8], width: usize, height: usize, bytes_per_pixel: usize) {
    use rayon::prelude::*;

    let row_bytes = width * bytes_per_pixel;
    if row_bytes == 0 || height < 2 {
        return;
    }
    let half = height / 2;
    let data = &mut data[..height * row_bytes];
    let (top, rest) = data.split_at_mut(half * row_bytes);
    // Skip the middle row of an odd height: `bottom` holds the last `half` rows.
    let bottom = &mut rest[(height - 2 * half) * row_bytes..];
    top.par_chunks_mut(row_bytes)
        .zip(bottom.par_chunks_mut(row_bytes).rev())
        .for_each(|(a, b)| a.swap_with_slice(b));
}

/// Convert u16 slice to f32 (parallel with SIMD dispatch per chunk).
pub fn u16_to_f32(data: &[u16]) -> Vec<f32> {
    use rayon::prelude::*;

    let mut output = vec![0f32; data.len()];

    const CHUNK: usize = 65536;
    data.par_chunks(CHUNK)
        .zip(output.par_chunks_mut(CHUNK))
        .for_each(|(src, dst)| {
            u16_to_f32_chunk(src, dst);
        });

    output
}

/// SIMD-dispatched u16→f32 conversion for a chunk.
fn u16_to_f32_chunk(data: &[u16], output: &mut [f32]) {
    #[cfg(target_arch = "x86_64")]
    {
        if is_x86_feature_detected!("avx2") {
            unsafe { u16_to_f32_avx2(data, output) };
        } else {
            u16_to_f32_sse2(data, output);
        }
        return;
    }

    #[cfg(target_arch = "aarch64")]
    {
        u16_to_f32_neon(data, output);
        return;
    }

    #[cfg(not(any(target_arch = "x86_64", target_arch = "aarch64")))]
    {
        for (i, &v) in data.iter().enumerate() {
            output[i] = v as f32;
        }
    }
}

#[cfg(target_arch = "aarch64")]
fn u16_to_f32_neon(data: &[u16], output: &mut [f32]) {
    use std::arch::aarch64::*;

    let count = data.len();
    let mut i = 0;

    unsafe {
        // Process 4 u16 at a time
        while i + 4 <= count {
            let u16x4 = vld1_u16(data.as_ptr().add(i));
            let u32x4 = vmovl_u16(u16x4);
            let f32x4 = vcvtq_f32_u32(u32x4);
            vst1q_f32(output.as_mut_ptr().add(i), f32x4);
            i += 4;
        }
    }

    // Scalar remainder
    for idx in i..count {
        output[idx] = data[idx] as f32;
    }
}

#[cfg(target_arch = "x86_64")]
fn u16_to_f32_sse2(data: &[u16], output: &mut [f32]) {
    use std::arch::x86_64::*;

    let count = data.len();
    let mut i = 0;

    unsafe {
        // Process 4 u16 at a time
        while i + 4 <= count {
            // Load 4 u16 (64 bits)
            let u16x4 = _mm_loadl_epi64(data.as_ptr().add(i) as *const __m128i);
            // Zero-extend u16 → u32
            let u32x4 = _mm_unpacklo_epi16(u16x4, _mm_setzero_si128());
            // Convert i32 → f32 (values are non-negative, so this is correct)
            let f32x4 = _mm_cvtepi32_ps(u32x4);
            _mm_storeu_ps(output.as_mut_ptr().add(i), f32x4);
            i += 4;
        }
    }

    // Scalar remainder
    for idx in i..count {
        output[idx] = data[idx] as f32;
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn u16_to_f32_avx2(data: &[u16], output: &mut [f32]) {
    use std::arch::x86_64::*;

    let count = data.len();
    let mut i = 0;

    // Process 8 u16 at a time
    while i + 8 <= count {
        // Load 8 u16 (128 bits)
        let u16x8 = _mm_loadu_si128(data.as_ptr().add(i) as *const __m128i);
        // Zero-extend u16 → u32 using AVX2 (8 values at once)
        let u32x8 = _mm256_cvtepu16_epi32(u16x8);
        // Convert i32 → f32
        let f32x8 = _mm256_cvtepi32_ps(u32x8);
        _mm256_storeu_ps(output.as_mut_ptr().add(i), f32x8);
        i += 8;
    }

    // Scalar remainder
    for idx in i..count {
        *output.get_unchecked_mut(idx) = *data.get_unchecked(idx) as f32;
    }
}

#[cfg(test)]
mod flip_tests {
    use super::vertical_flip;

    /// The pre-1.6 serial body, kept as the oracle.
    fn flip_oracle(data: &mut [u8], width: usize, height: usize, bytes_per_pixel: usize) {
        let row_bytes = width * bytes_per_pixel;
        let mut temp = vec![0u8; row_bytes];
        for y in 0..height / 2 {
            let top = y * row_bytes;
            let bot = (height - 1 - y) * row_bytes;
            temp.copy_from_slice(&data[top..top + row_bytes]);
            data.copy_within(bot..bot + row_bytes, top);
            data[bot..bot + row_bytes].copy_from_slice(&temp);
        }
    }

    #[test]
    fn parallel_flip_matches_the_serial_body() {
        for bpp in [1, 3, 4] {
            for width in [0, 1, 2, 5, 1003] {
                for height in [0, 1, 2, 3, 4, 7, 777] {
                    // One trailing row's worth of slack: rows past `height` are untouched.
                    let len = width * (height + 1) * bpp;
                    let data: Vec<u8> = (0..len).map(|i| (i * 31 % 251) as u8).collect();
                    let (mut a, mut b) = (data.clone(), data);
                    vertical_flip(&mut a, width, height, bpp);
                    flip_oracle(&mut b, width, height, bpp);
                    assert!(a == b, "w={width} h={height} bpp={bpp}");
                }
            }
        }
    }
}
