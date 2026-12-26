//! The B3-spline smoothing of `analysis::background`'s reference MRS noise, and its own per-tap reference. Tests only.

/// Separable B3-spline smoothing (DC-preserving).
///
/// Kernel: [1/16, 1/4, 3/8, 1/4, 1/16], radius=2.
/// Uses reflected boundary for border pixels.
/// This is the first layer of the à trous wavelet transform used for
/// MRS (Multiscale Residual Spectrum) noise estimation.
pub fn b3_spline_smooth(
    data: &[f32],
    width: usize,
    height: usize,
    output: &mut [f32],
) {
    b3_smooth_impl(data, width, height, output, 1, false);
}

/// Dilated B3-spline smoothing for à trous wavelet layers 2+.
///
/// Same kernel [1/16, 1/4, 3/8, 1/4, 1/16] but with spacing `2^(layer-1)`
/// between taps. Layer 1 has spacing 1 (use `b3_spline_smooth`).
/// Layer 2 has spacing 2, layer 3 has spacing 4, etc.
///
/// # Panics
///
/// Panics if `layer` is 0.
pub fn b3_spline_smooth_dilated(
    data: &[f32],
    width: usize,
    height: usize,
    output: &mut [f32],
    layer: usize,
) {
    b3_smooth_impl(data, width, height, output, 1_i32 << (layer - 1), true);
}

const B3_K: [f32; 5] = [1.0 / 16.0, 1.0 / 4.0, 3.0 / 8.0, 1.0 / 4.0, 1.0 / 16.0];

/// Reflected tap index, exactly the arithmetic of the original per-tap code (a still-out-of-range
/// reflection wraps through `as usize` and is caught by the caller's bounds check or `min`).
#[inline(always)]
fn b3_reflect(s: i32, n: usize) -> usize {
    (if s < 0 {
        -s
    } else if s >= n as i32 {
        2 * n as i32 - 2 - s
    } else {
        s
    }) as usize
}

/// Shared body of the two public smoothers: the five taps are accumulated in the original order
/// (`0.0 + t0*k0 + t1*k1 + ...`, one f32 add per tap), so every output is bit-identical to the
/// per-tap reflected loop. Pixels at least `2*spacing` away from both edges (where no tap is
/// reflected and the dilated variant's `min` is a no-op) run as contiguous slice passes the
/// compiler vectorizes lane by lane (same operations per lane, no re-association); the border
/// keeps the original per-tap code.
fn b3_smooth_impl(
    data: &[f32],
    width: usize,
    height: usize,
    output: &mut [f32],
    spacing: i32,
    clamp: bool,
) {
    use rayon::prelude::*;
    let sp = spacing as usize;
    let margin = 2 * sp;

    let mut hpass = vec![0.0_f32; width * height];

    // Horizontal pass
    hpass
        .par_chunks_mut(width)
        .enumerate()
        .for_each(|(y, row)| {
            let src = &data[y * width..(y + 1) * width];
            let edge = |x: usize| -> f32 {
                let mut sum = 0.0_f32;
                for (ki, &kv) in B3_K.iter().enumerate() {
                    let sx = b3_reflect(x as i32 + (ki as i32 - 2) * spacing, width);
                    let sx = if clamp { sx.min(width - 1) } else { sx };
                    sum += src[sx] * kv;
                }
                sum
            };
            let (lo, hi) = if width > 2 * margin {
                (margin, width - margin)
            } else {
                (width, width)
            };
            for x in 0..lo {
                row[x] = edge(x);
            }
            if lo < hi {
                let n = hi - lo;
                let t0 = &src[lo - 2 * sp..][..n];
                let t1 = &src[lo - sp..][..n];
                let t2 = &src[lo..][..n];
                let t3 = &src[lo + sp..][..n];
                let t4 = &src[lo + 2 * sp..][..n];
                let dst = &mut row[lo..hi];
                for i in 0..n {
                    let mut sum = 0.0_f32;
                    sum += t0[i] * B3_K[0];
                    sum += t1[i] * B3_K[1];
                    sum += t2[i] * B3_K[2];
                    sum += t3[i] * B3_K[3];
                    sum += t4[i] * B3_K[4];
                    dst[i] = sum;
                }
            }
            for x in hi..width {
                row[x] = edge(x);
            }
        });

    // Vertical pass
    let hp = &hpass;
    output
        .par_chunks_mut(width)
        .enumerate()
        .for_each(|(y, row)| {
            if y >= margin && y + margin < height {
                let r0 = &hp[(y - 2 * sp) * width..][..width];
                let r1 = &hp[(y - sp) * width..][..width];
                let r2 = &hp[y * width..][..width];
                let r3 = &hp[(y + sp) * width..][..width];
                let r4 = &hp[(y + 2 * sp) * width..][..width];
                for x in 0..width {
                    let mut sum = 0.0_f32;
                    sum += r0[x] * B3_K[0];
                    sum += r1[x] * B3_K[1];
                    sum += r2[x] * B3_K[2];
                    sum += r3[x] * B3_K[3];
                    sum += r4[x] * B3_K[4];
                    row[x] = sum;
                }
            } else {
                for x in 0..width {
                    let mut sum = 0.0_f32;
                    for (ki, &kv) in B3_K.iter().enumerate() {
                        let sy = b3_reflect(y as i32 + (ki as i32 - 2) * spacing, height);
                        let sy = if clamp { sy.min(height - 1) } else { sy };
                        sum += hp[sy * width + x] * kv;
                    }
                    row[x] = sum;
                }
            }
        });
}

#[cfg(test)]
pub(crate) fn b3_spline_smooth_ref(data: &[f32], width: usize, height: usize, output: &mut [f32]) {
    b3_smooth_reference(data, width, height, output, 1, false);
}

#[cfg(test)]
pub(crate) fn b3_spline_smooth_dilated_ref(data: &[f32], width: usize, height: usize, output: &mut [f32], layer: usize) {
    b3_smooth_reference(data, width, height, output, 1_i32 << (layer - 1), true);
}

#[cfg(test)]
pub(crate) fn b3_smooth_reference(
    data: &[f32],
    width: usize,
    height: usize,
    output: &mut [f32],
    spacing: i32,
    clamp: bool,
) {
    let mut hpass = vec![0.0_f32; width * height];
    for y in 0..height {
        for x in 0..width {
            let mut sum = 0.0_f32;
            for (ki, &kv) in B3_K.iter().enumerate() {
                let sx = b3_reflect(x as i32 + (ki as i32 - 2) * spacing, width);
                let sx = if clamp { sx.min(width - 1) } else { sx };
                sum += data[y * width + sx] * kv;
            }
            hpass[y * width + x] = sum;
        }
    }
    for y in 0..height {
        for x in 0..width {
            let mut sum = 0.0_f32;
            for (ki, &kv) in B3_K.iter().enumerate() {
                let sy = b3_reflect(y as i32 + (ki as i32 - 2) * spacing, height);
                let sy = if clamp { sy.min(height - 1) } else { sy };
                sum += hpass[sy * width + x] * kv;
            }
            output[y * width + x] = sum;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_b3_spline_flat_image_preserved() {
        // A flat image should be unchanged after B3 spline smoothing (DC-preserving)
        let width = 50;
        let height = 50;
        let val = 1000.0_f32;
        let data = vec![val; width * height];
        let mut output = vec![0.0_f32; width * height];
        b3_spline_smooth(&data, width, height, &mut output);

        for y in 0..height {
            for x in 0..width {
                assert!(
                    (output[y * width + x] - val).abs() < 0.01,
                    "Flat image at ({},{}) = {} should be ~{}",
                    x, y, output[y * width + x], val
                );
            }
        }
    }

    #[test]
    fn test_b3_spline_smooths_noise() {
        // B3 spline should reduce high-frequency noise while preserving large-scale structure
        let width = 100;
        let height = 100;
        let mut data = vec![1000.0_f32; width * height];

        // Add a point source
        data[50 * width + 50] += 5000.0;

        let mut output = vec![0.0_f32; width * height];
        b3_spline_smooth(&data, width, height, &mut output);

        // The point source should be spread out (peak lower than original)
        assert!(
            output[50 * width + 50] < data[50 * width + 50],
            "Peak should be smoothed: {} < {}",
            output[50 * width + 50], data[50 * width + 50]
        );
        // But still present
        assert!(
            output[50 * width + 50] > 1000.0,
            "Peak should still be above background"
        );
    }

    #[test]
    fn test_b3_spline_dilated_layer2() {
        // Both layers produce the same center-peak for a point source (the center
        // tap always captures the spike), but layer 2 places its outer taps at
        // spacing 2, so the pixel immediately adjacent to the spike receives more
        // energy under layer 1 (tap at distance 1) than under layer 2 (nearest
        // non-center tap is at distance 2, skipping the adjacent pixel entirely).
        let w = 64;
        let h = 64;
        let mut data = vec![0.0_f32; w * h];
        data[32 * w + 32] = 1000.0;

        let mut out1 = vec![0.0_f32; w * h];
        b3_spline_smooth(&data, w, h, &mut out1);
        // Layer 1: pixel at distance 1 from the spike gets weight 1/4 * 3/8 from
        // the separable horizontal+vertical passes.
        let near1_h = out1[32 * w + 33]; // one pixel right of center (horizontal neighbour)

        let mut out2 = vec![0.0_f32; w * h];
        b3_spline_smooth_dilated(&data, w, h, &mut out2, 2);
        // Layer 2 spacing=2: the nearest non-center taps land at distance 2, so
        // the pixel at distance 1 from the spike receives zero from the horizontal
        // pass and thus zero overall.
        let near2_h = out2[32 * w + 33];

        assert!(
            near1_h > near2_h,
            "Layer 1 adjacent response {} should exceed layer 2 adjacent response {} \
             (layer 2 skips distance-1 pixels)",
            near1_h,
            near2_h
        );

        // Conversely, layer 2 places energy at distance 2 that layer 1 also reaches,
        // but layer 2 carries more weight there because spacing=2 means the distance-2
        // pixel is the *nearest* neighbour tap (weight 1/4), not the second one.
        let far1 = out1[32 * w + 34]; // distance 2 from centre
        let far2 = out2[32 * w + 34];
        assert!(
            far2 > far1,
            "Layer 2 response at distance 2 ({}) should exceed layer 1 ({})",
            far2,
            far1
        );
    }

    #[test]
    fn test_b3_spline_dilated_flat_preserved() {
        let w = 32;
        let h = 32;
        let data = vec![500.0_f32; w * h];
        let mut out = vec![0.0_f32; w * h];
        b3_spline_smooth_dilated(&data, w, h, &mut out, 2);
        for &v in &out {
            assert!(
                (v - 500.0).abs() < 0.01,
                "Flat image should be preserved, got {}",
                v
            );
        }
    }

    #[test]
    fn b3_smooth_is_bit_equal_to_the_per_tap_reference() {
        // Deterministic xorshift data with non-finite values, several shapes (including ones
        // narrower than the dilated margin) and every layer the noise estimator uses.
        let mut st = 0x9E3779B97F4A7C15u64;
        let mut rnd = move || {
            st ^= st << 13;
            st ^= st >> 7;
            st ^= st << 17;
            (st >> 40) as f32 / 16_777_216.0
        };
        for &(w, h) in &[(2usize, 2usize), (5, 7), (33, 20), (64, 65), (131, 97), (257, 140)] {
            let mut data: Vec<f32> = (0..w * h).map(|_| rnd() * 60000.0 - 100.0).collect();
            if w * h > 40 {
                data[w * h / 3] = f32::NAN;
                data[w * h / 2] = f32::INFINITY;
                data[7] = -0.0;
            }
            for layer in 1..=6usize {
                let spacing = 1_i32 << (layer - 1);
                // the reflection of the largest dilations needs a plane wider than the tap reach
                if layer > 1 && (spacing as usize * 2 >= w.min(h)) {
                    continue;
                }
                let mut fast = vec![0.0_f32; w * h];
                let mut slow = vec![0.0_f32; w * h];
                if layer == 1 {
                    if w < 3 || h < 3 {
                        continue;
                    }
                    b3_spline_smooth(&data, w, h, &mut fast);
                    b3_smooth_reference(&data, w, h, &mut slow, 1, false);
                } else {
                    b3_spline_smooth_dilated(&data, w, h, &mut fast, layer);
                    b3_smooth_reference(&data, w, h, &mut slow, spacing, true);
                }
                for i in 0..w * h {
                    assert_eq!(fast[i].to_bits(), slow[i].to_bits(), "{w}x{h} layer {layer} px {i}");
                }
            }
        }
    }
}
