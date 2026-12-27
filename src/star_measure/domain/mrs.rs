//! The plane's noise from its multiresolution support, and the order statistics the preparation reads.
//!
//! Each of these reproduces a released function's bits (`crate::analysis::background::estimate_noise_mrs`, kept as
//! the tests' reference) with less work:
//!
//! - [`b3_smooth`]: the B3-spline smoothing of a layer, a band of output rows at a time from a band-sized buffer of
//!   horizontally smoothed rows, so the plane-sized intermediate is never written to memory. Each output is the five
//!   taps added in the original order; the rows and columns within `2 * spacing` of an edge keep the per-tap reflected
//!   sum.
//! - [`estimate_noise_mrs`]: every layer's smoothed plane is kept; the significance mask is never built. The released
//!   mask is read only at the stride grid's points, so a point is judged where it is read: the finest layer's
//!   `|data - s1| > t1`, then `|L(j-1) - L(j)| > tj` for each coarser layer whose threshold was applied, OR-ed (the same
//!   cuts on the same values). The finest layer's coefficient is `data - s1` where it is read, and the iterations'
//!   unmasked grid points are gathered once.
//! - [`kth`], [`median_exact`]: an exact order statistic by a histogram on the top 16 bits of the ordered key, then a
//!   selection inside the one bin that holds it: the element the released selection returns (`total_cmp` order, so a
//!   `-0.0` sorts before a `+0.0` as in [`crate::stats::median_in_place`]).
//! - A plane with absent pixels (a stack on a canvas larger than its frames) is read through a mask: see
//!   [`estimate_noise_mrs`]. Without a mask no copy is made and every bit is the released one.
//! - [`residual`]: the large-scale background residual `R = {L - v}` with its median and MAD, gathered row by row in
//!   parallel and read by the exact medians.
//!
//! # References
//!
//! - Starck, J.-L. & Murtagh, F. (1998). "Automatic Noise Estimation from the Multiresolution Support." Publications of
//!   the Astronomical Society of the Pacific 110, 193-199 (the iterated estimate from the finest layer outside the
//!   significance mask).
//! - Holschneider, M., Kronland-Martinet, R., Morlet, J. & Tchamitchian, P. (1989). "A real-time algorithm for signal
//!   analysis with the help of the wavelet transform." In Wavelets: Time-Frequency Methods and Phase Space, Springer,
//!   286-297 (the a trous transform, the B3-spline kernel with its taps `2^(j-1)` apart at layer `j`).
//! - Rousseeuw, P. J. & Croux, C. (1993). "Alternatives to the Median Absolute Deviation." Journal of the American
//!   Statistical Association 88(424), 1273-1283 (the MAD and its 1.4826 factor).
//! - Hoare, C. A. R. (1961). "Algorithm 65: Find." Communications of the ACM 4(7), 321 (selection of an order
//!   statistic).

use rayon::prelude::*;

use crate::stats;

/// The bits of an f32 as a `u32` that orders like `f32::total_cmp`.
#[inline(always)]
fn okey(v: f32) -> u32 {
    let b = v.to_bits();
    b ^ ((((b as i32) >> 31) as u32) | 0x8000_0000)
}

#[inline(always)]
fn from_okey(k: u32) -> f32 {
    f32::from_bits(if k & 0x8000_0000 != 0 {
        k ^ 0x8000_0000
    } else {
        !k
    })
}

/// The `k`-th smallest (0-based) of `values` in `total_cmp` order, the element a selection returns at `k`. The values
/// are not NaN. A histogram on the top 16 bits of the ordered key finds the bin, a selection inside the bin the
/// element. Large inputs run their two passes in parallel.
pub(super) fn kth(values: &[f32], k: usize) -> f32 {
    debug_assert!(k < values.len());
    const BIG: usize = 1 << 18;
    let hist: Vec<u32> = if values.len() >= BIG {
        let chunk = values.len() / 16 + 1;
        values
            .par_chunks(chunk)
            .map(|c| {
                let mut h = vec![0u32; 1 << 16];
                for &v in c {
                    h[(okey(v) >> 16) as usize] += 1;
                }
                h
            })
            .reduce(
                || vec![0u32; 1 << 16],
                |mut a, b| {
                    for (x, y) in a.iter_mut().zip(&b) {
                        *x += *y;
                    }
                    a
                },
            )
    } else {
        let mut h = vec![0u32; 1 << 16];
        for &v in values {
            h[(okey(v) >> 16) as usize] += 1;
        }
        h
    };
    let mut acc = 0usize;
    let mut bin = 0usize;
    for (i, &c) in hist.iter().enumerate() {
        if acc + c as usize > k {
            bin = i;
            break;
        }
        acc += c as usize;
    }
    let mut b: Vec<u32> = if values.len() >= BIG {
        let chunk = values.len() / 16 + 1;
        let parts: Vec<Vec<u32>> = values
            .par_chunks(chunk)
            .map(|c| {
                c.iter()
                    .map(|&v| okey(v))
                    .filter(|key| (key >> 16) as usize == bin)
                    .collect()
            })
            .collect();
        parts.concat()
    } else {
        values
            .iter()
            .map(|&v| okey(v))
            .filter(|key| (key >> 16) as usize == bin)
            .collect()
    };
    let (_, m, _) = b.select_nth_unstable(k - acc);
    from_okey(*m)
}

/// [`stats::median_in_place`] of non-NaN values, without reordering them: the element at `len / 2`, the mean of the
/// central two for an even count. NaN for an empty slice.
pub(super) fn median_exact(values: &[f32]) -> f32 {
    let n = values.len();
    if n == 0 {
        return f32::NAN;
    }
    let mid = n / 2;
    let hi = kth(values, mid);
    if n % 2 == 1 {
        hi
    } else {
        let lo = kth(values, mid - 1);
        0.5 * (lo + hi)
    }
}

/// `M*` and `N*` of the large-scale background residual: `R = {L - v : v finite and not 0, L finite, v < L}` over the
/// stratified sample, `M* = median(R)`, `N* = N_STAR_FROM_MAD * MAD(R)`; `None` below 100 residuals. A pixel with
/// `mask[i] == false` is absent, like a non-finite one. `data`, `model` and a mask are `w * h` long (the caller checks).
pub(super) fn residual(
    data: &[f32],
    w: usize,
    h: usize,
    model: &[f32],
    mask: Option<&[bool]>,
) -> Option<(f64, f64)> {
    let ys: Vec<usize> = (0..h).step_by(stats::SAMPLE_STRIDE).collect();
    let parts: Vec<Vec<f32>> = ys
        .par_iter()
        .map(|&y| {
            let mut out = Vec::with_capacity(w / stats::SAMPLE_STRIDE + 1);
            let mut x = (y / stats::SAMPLE_STRIDE) % stats::SAMPLE_STRIDE;
            while x < w {
                let i = y * w + x;
                let (v, l) = (data[i], model[i]);
                if v.is_finite() && l.is_finite() && v != 0.0 && v < l && mask.map_or(true, |m| m[i]) {
                    out.push(l - v);
                }
                x += stats::SAMPLE_STRIDE;
            }
            out
        })
        .collect();
    let r: Vec<f32> = parts.concat();
    if r.len() < 100 {
        return None;
    }
    let m = median_exact(&r);
    let d: Vec<f32> = r.iter().map(|&x| (x - m).abs()).collect();
    let mad = median_exact(&d);
    Some((m as f64, super::N_STAR_FROM_MAD * mad as f64))
}

/// The values `f(idx)` yields over the grid `y = border.., x = border..` step `stride` (the rows in parallel,
/// each row's values in x order, the rows concatenated in y order: the order a serial double loop pushes in).
/// A NaN is gathered like any value; the caller's `|c| <= thresh` filter drops it (NaN compares false).
fn gather(
    width: usize,
    height: usize,
    stride: usize,
    border: usize,
    f: impl Fn(usize) -> Option<f32> + Sync,
) -> Vec<f32> {
    let y_end = height.saturating_sub(border);
    let x_end = width.saturating_sub(border);
    let ys: Vec<usize> = (border..y_end).step_by(stride).collect();
    let rows: Vec<Vec<f32>> = ys
        .par_iter()
        .map(|&y| {
            let mut out = Vec::with_capacity(x_end.saturating_sub(border) / stride + 1);
            let mut x = border;
            while x < x_end {
                if let Some(v) = f(y * width + x) {
                    out.push(v);
                }
                x += stride;
            }
            out
        })
        .collect();
    let mut all = Vec::with_capacity(rows.iter().map(Vec::len).sum());
    for r in rows {
        all.extend_from_slice(&r);
    }
    all
}

/// The MAD of `samples` about their median (no factor): the median of `|v - median|`. `samples` is non-empty and
/// finite. The sign of a zero median does not survive `|v - median|`, so the exact order statistic stands for the
/// released selection.
fn mad_of(samples: &[f32]) -> f32 {
    let med = kth(samples, samples.len() / 2);
    let abs_devs: Vec<f32> = samples.iter().map(|&v| (v - med).abs()).collect();
    kth(&abs_devs, abs_devs.len() / 2)
}

/// The plane's noise by the iterated multiresolution-support estimate (`noise_layers` 1..=6, clamped), over the present
/// pixels of `mask` (`None` = all).
///
/// A coefficient counts only where every pixel it is made of is present: an absent pixel enters as NaN, which the
/// smoothing carries to every output with a tap on it, layer after layer, so the absent region grows by exactly each
/// layer's support. A NaN finest coefficient is no sample. A NaN coarser one judges nothing: near the coverage's edge a
/// pixel is judged significant by the layers that are read there. The sample grid's stride follows the count of present
/// pixels, so a small covered area on a large canvas is sampled as densely as the same area alone. Under 100 samples the
/// estimate stays at its floor, as on a constant plane, and the caller says so. So it does on a plane under 3 px wide or
/// tall.
pub(super) fn estimate_noise_mrs(
    data: &[f32],
    width: usize,
    height: usize,
    noise_layers: usize,
    mask: Option<&[bool]>,
) -> f32 {
    // the first layer reaches 2 px from a pixel and folds back at the edge
    if data.is_empty() || width < 3 || height < 3 {
        return 0.001;
    }

    let total = width * height;
    let covered: Option<Vec<f32>> = mask.map(|m| {
        data.par_iter()
            .zip(m.par_iter())
            .map(|(&v, &k)| if k { v } else { f32::NAN })
            .collect()
    });
    let sampled = mask.map_or(total, |m| m.par_iter().filter(|&&k| k).count());
    let data: &[f32] = covered.as_deref().unwrap_or(data);
    let noise_layers = noise_layers.clamp(1, 6);

    let mut s1 = vec![0.0_f32; total];
    b3_smooth(data, width, height, &mut s1, 1, false);

    let target_samples = 500_000usize;
    let stride = ((sampled as f64 / target_samples as f64).sqrt() as usize).max(1);

    // The finest layer's coefficient is `data - s1`, read at the grid points.
    let sigma1 = {
        let samples = gather(width, height, stride, 2, |idx| {
            let c = data[idx] - s1[idx];
            c.is_finite().then_some(c)
        });
        if samples.len() < 100 {
            0.001
        } else {
            (1.4826 * mad_of(&samples)).max(0.001)
        }
    };
    if noise_layers == 1 {
        return sigma1;
    }
    let thresh1 = 3.0 * sigma1;

    // planes[j] is layer j+1's smoothed plane (planes[0] = s1); cuts[j] is layer j+2's threshold when it was applied.
    let mut planes: Vec<Vec<f32>> = vec![s1];
    let mut cuts: Vec<Option<f32>> = Vec::new();
    let masked = |planes: &[Vec<f32>], cuts: &[Option<f32>], idx: usize| -> bool {
        if (data[idx] - planes[0][idx]).abs() > thresh1 {
            return true;
        }
        for (j, cut) in cuts.iter().enumerate() {
            if let Some(t) = cut {
                if (planes[j][idx] - planes[j + 1][idx]).abs() > *t {
                    return true;
                }
            }
        }
        false
    };

    for layer in 2..=noise_layers {
        let mut next = vec![0.0_f32; total];
        b3_smooth(
            &planes[layer - 2],
            width,
            height,
            &mut next,
            1_i32 << (layer - 1),
            true,
        );
        planes.push(next);

        let border = (2_usize << (layer - 1)).min(width / 4);
        let (prev, next) = (&planes[layer - 2], &planes[layer - 1]);
        let wj_samples = gather(width, height, stride, border, |idx| {
            if !masked(&planes[..layer - 1], &cuts, idx) {
                let coeff = prev[idx] - next[idx];
                coeff.is_finite().then_some(coeff)
            } else {
                None
            }
        });

        if wj_samples.len() >= 100 {
            let sigma_j = 1.4826 * mad_of(&wj_samples);
            cuts.push(Some(3.0 * sigma_j));
        } else {
            cuts.push(None);
        }
    }

    // The unmasked grid points' finest coefficients are the same in every iteration; only the `|w1| <= thresh` cut
    // moves.
    let candidates = gather(width, height, stride, 2, |idx| {
        (!masked(&planes, &cuts, idx)).then(|| data[idx] - planes[0][idx])
    });
    let mut sigma = sigma1;
    for _iteration in 0..4 {
        let thresh = 3.0 * sigma;
        let samples: Vec<f32> = candidates
            .iter()
            .copied()
            .filter(|c| c.abs() <= thresh)
            .collect();
        if samples.len() < 100 {
            break;
        }
        let new_sigma = 1.4826 * mad_of(&samples);
        if new_sigma <= 0.0 || (new_sigma - sigma).abs() / sigma < 0.001 {
            sigma = new_sigma;
            break;
        }
        sigma = new_sigma;
    }

    sigma.max(0.001)
}

/// The B3-spline kernel `[1, 4, 6, 4, 1] / 16`.
pub(super) const B3_K: [f32; 5] = [1.0 / 16.0, 1.0 / 4.0, 3.0 / 8.0, 1.0 / 4.0, 1.0 / 16.0];

/// A reflected tap index (a still-out-of-range reflection wraps through `as usize` and is caught by the caller's
/// bounds check or `min`).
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

/// The horizontal pass of one row, the five taps accumulated in kernel order. The columns within `2 * spacing` of an
/// edge take the per-tap reflected sum (clamped to the row when `clamp`); the interior runs as contiguous slice passes.
fn b3_hrow(src: &[f32], row: &mut [f32], width: usize, spacing: i32, clamp: bool) {
    let sp = spacing as usize;
    let margin = 2 * sp;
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
}

/// The separable B3-spline smoothing of `data` with its taps `spacing` apart (`clamp` for the dilated layers), a band
/// of output rows at a time. The whole-plane form smooths every row horizontally into a plane-sized buffer and then
/// runs the vertical pass over it; here each horizontal row of a band is computed once into a band-sized buffer with
/// the same arithmetic, so the intermediate plane is never written to memory. The rows within `2 * spacing` of an
/// edge keep the per-tap reflected vertical sum.
pub(super) fn b3_smooth(
    data: &[f32],
    width: usize,
    height: usize,
    output: &mut [f32],
    spacing: i32,
    clamp: bool,
) {
    let sp = spacing as usize;
    let margin = 2 * sp;
    // The interior output rows: `y >= margin && y + margin < height`.
    let (y_lo, y_hi) = if height > 2 * margin {
        (margin, height - margin)
    } else {
        (height, height)
    };
    let band_rows = (16 * sp).max(32);

    output
        .par_chunks_mut(band_rows * width)
        .enumerate()
        .for_each_init(
            || (Vec::<f32>::new(), vec![0.0_f32; width]),
            |(buf, tmp), (ci, chunk)| {
                let r0 = ci * band_rows;
                let r1 = r0 + chunk.len() / width;
                // The border rows: the per-tap reflected vertical sum over horizontally smoothed rows.
                for y in r0..r1 {
                    if y >= y_lo && y < y_hi {
                        continue;
                    }
                    let row = &mut chunk[(y - r0) * width..(y - r0 + 1) * width];
                    row.fill(0.0);
                    for (ki, &kv) in B3_K.iter().enumerate() {
                        let sy = b3_reflect(y as i32 + (ki as i32 - 2) * spacing, height);
                        let sy = if clamp { sy.min(height - 1) } else { sy };
                        b3_hrow(
                            &data[sy * width..(sy + 1) * width],
                            tmp,
                            width,
                            spacing,
                            clamp,
                        );
                        for x in 0..width {
                            row[x] += tmp[x] * kv;
                        }
                    }
                }
                // The interior rows of this band.
                let (i0, i1) = (r0.max(y_lo), r1.min(y_hi));
                if i0 < i1 {
                    let h0 = i0 - 2 * sp;
                    let h1 = i1 + 2 * sp;
                    buf.resize((h1 - h0) * width, 0.0);
                    for (k, hr) in buf.chunks_mut(width).enumerate() {
                        let sy = h0 + k;
                        b3_hrow(
                            &data[sy * width..(sy + 1) * width],
                            hr,
                            width,
                            spacing,
                            clamp,
                        );
                    }
                    for y in i0..i1 {
                        let base = y - 2 * sp - h0;
                        let r = |t: usize| &buf[(base + t * sp) * width..][..width];
                        let (r0s, r1s, r2s, r3s, r4s) = (r(0), r(1), r(2), r(3), r(4));
                        let row = &mut chunk[(y - r0) * width..(y - r0 + 1) * width];
                        for x in 0..width {
                            let mut sum = 0.0_f32;
                            sum += r0s[x] * B3_K[0];
                            sum += r1s[x] * B3_K[1];
                            sum += r2s[x] * B3_K[2];
                            sum += r3s[x] * B3_K[3];
                            sum += r4s[x] * B3_K[4];
                            row[x] = sum;
                        }
                    }
                }
            },
        );
}

/// The whole-plane form of [`b3_smooth`]: a plane-sized horizontal pass, then the vertical pass, every output the five
/// taps reflected per tap. The oracle of the banded form.
#[cfg(test)]
pub(super) fn b3_smooth_whole_plane(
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
