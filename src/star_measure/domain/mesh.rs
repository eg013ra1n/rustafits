//! The background mesh of the plane's preparation: a mesh of cells, each cell's clipped background and scatter, a
//! 3x3 median over the grid and a bicubic interpolation of the grid to the pixel map, with an optional mask of absent
//! pixels.
//!
//! Its numbers are the released ones, bit for bit (`crate::analysis::background::estimate_background_mesh`, kept as
//! the tests' reference): the cell statistics keep the quickselect `find_median` (the final mean
//! of a cell sums its samples in the order the selection leaves them, so that order is part of the number), and
//! the two bicubic interpolations run per run of columns with the grid values hoisted and one weight array per tap,
//! which the compiler vectorizes lane by lane (the same sixteen products added in the same order for every pixel).
//! A masked plane is read through its mask where a cell gathers its samples, in the released order; no NaN-filled copy
//! of the plane is built.
//!
//! # References
//!
//! - Bertin, E. & Arnouts, S. (1996). "SExtractor: Software for source extraction." Astronomy & Astrophysics
//!   Supplement Series 117, 393-404 (a mesh of clipped cell statistics, a median filter over the grid and an
//!   interpolation of the grid to the map).
//! - Keys, R. G. (1981). "Cubic convolution interpolation for digital image processing." IEEE Transactions on
//!   Acoustics, Speech, and Signal Processing 29(6), 1153-1160 (the cubic kernel, Catmull-Rom for a = -1/2).
//! - Hoare, C. A. R. (1961). "Algorithm 65: Find." Communications of the ACM 4(7), 321 (the selection of a median).

use rayon::prelude::*;

use crate::processing::stretch::find_median;

/// The mesh's per-pixel maps: the background and, when asked for, the noise map.
pub(super) struct MeshMaps {
    pub background: Vec<f32>,
    pub noise: Option<Vec<f32>>,
}

/// The mesh model of `data` over its present pixels: a pixel is present when it is finite and, with a `mask`,
/// `mask[i]` is true. `data.len()` and a mask's length are `width * height` (the caller checks). `cell_size` is raised
/// to 16 px at least. `want_noise_map` adds the interpolation of the per-cell scatter; it changes no other field.
pub(super) fn estimate_background_mesh(
    data: &[f32],
    mask: Option<&[bool]>,
    width: usize,
    height: usize,
    cell_size: usize,
    want_noise_map: bool,
) -> MeshMaps {
    let cell_size = cell_size.max(16);
    let nx = width.div_ceil(cell_size);
    let ny = height.div_ceil(cell_size);

    let cells: Vec<(f32, f32, bool)> = (0..ny * nx)
        .into_par_iter()
        .map(|cell_idx| {
            let cy = cell_idx / nx;
            let cx = cell_idx % nx;
            let y0 = cy * cell_size;
            let y1 = (y0 + cell_size).min(height);
            let x0 = cx * cell_size;
            let x1 = (x0 + cell_size).min(width);

            let mut samples = Vec::with_capacity((y1 - y0) * (x1 - x0));
            for y in y0..y1 {
                let row = y * width;
                match mask {
                    None => {
                        for &val in &data[row + x0..row + x1] {
                            if val.is_finite() {
                                samples.push(val);
                            }
                        }
                    }
                    Some(m) => {
                        for x in x0..x1 {
                            let val = data[row + x];
                            if m[row + x] && val.is_finite() {
                                samples.push(val);
                            }
                        }
                    }
                }
            }

            if samples.len() < 10 {
                return (0.0, 0.0, false);
            }

            let original_len = samples.len();
            let (mode, sigma) = sigma_clipped_stats(&mut samples, 3, 3.0);

            // A cell that lost more than 30 % of its samples to the clip is star-contaminated.
            let valid = samples.len() >= (original_len * 7 / 10);
            (mode, sigma, valid)
        })
        .collect();

    let mut cell_bg = vec![0.0_f32; nx * ny];
    let mut cell_sigma = vec![0.0_f32; nx * ny];
    let mut cell_valid = vec![true; nx * ny];
    for (i, &(bg, sigma, valid)) in cells.iter().enumerate() {
        cell_bg[i] = bg;
        cell_sigma[i] = sigma;
        cell_valid[i] = valid;
    }

    // An invalid cell takes its nearest valid neighbour (expanding rings, Manhattan distance, the first found).
    for cy in 0..ny {
        for cx in 0..nx {
            let idx = cy * nx + cx;
            if cell_valid[idx] {
                continue;
            }
            let mut best_dist = usize::MAX;
            let mut best_val = 0.0_f32;
            let mut best_sig = 1.0_f32;
            let max_r = nx.max(ny);
            for r in 1..=max_r {
                let mut found = false;
                let y_lo = cy.saturating_sub(r);
                let y_hi = (cy + r + 1).min(ny);
                let x_lo = cx.saturating_sub(r);
                let x_hi = (cx + r + 1).min(nx);
                for sy in y_lo..y_hi {
                    for sx in x_lo..x_hi {
                        let sidx = sy * nx + sx;
                        if cell_valid[sidx] {
                            let d = cx.abs_diff(sx) + cy.abs_diff(sy);
                            if d < best_dist {
                                best_dist = d;
                                best_val = cell_bg[sidx];
                                best_sig = cell_sigma[sidx];
                                found = true;
                            }
                        }
                    }
                }
                if found {
                    break;
                }
            }
            cell_bg[idx] = best_val;
            cell_sigma[idx] = best_sig;
        }
    }

    // A 3x3 median over the grid suppresses what star contamination is left.
    let mut filtered_bg = cell_bg.clone();
    let mut neighbors = [0.0_f32; 9];
    for cy in 0..ny {
        for cx in 0..nx {
            let mut count = 0;
            for dy in -1i32..=1 {
                for dx in -1i32..=1 {
                    let sy = cy as i32 + dy;
                    let sx = cx as i32 + dx;
                    if sy >= 0 && sy < ny as i32 && sx >= 0 && sx < nx as i32 {
                        neighbors[count] = cell_bg[sy as usize * nx + sx as usize];
                        count += 1;
                    }
                }
            }
            filtered_bg[cy * nx + cx] = find_median(&mut neighbors[..count]);
        }
    }

    let background = interpolate_grid_to_map(&filtered_bg, nx, ny, width, height, cell_size);
    let noise = want_noise_map
        .then(|| interpolate_grid_to_map(&cell_sigma, nx, ny, width, height, cell_size));
    MeshMaps { background, noise }
}

/// The median of `|x - median|` over `samples`: the `len / 2`-th smallest deviation, by an integer selection on
/// reusable scratch (a deviation is a non-negative f32, whose bit pattern orders like its value). `samples` is only
/// read, so its permutation, which the caller's final mean depends on, is untouched.
fn median_abs_dev(samples: &[f32], median: f32, scratch: &mut Vec<u32>) -> f32 {
    if samples.is_empty() {
        return 0.0;
    }
    scratch.clear();
    scratch.extend(samples.iter().map(|&x| (x - median).abs().to_bits()));
    let k = scratch.len() / 2;
    let (_, v, _) = scratch.select_nth_unstable(k);
    f32::from_bits(*v)
}

/// A cell's clipped background (the mode estimate `2.5 median - 1.5 mean` when the mean sits within 0.3 sigma of the
/// median, else the median) and scatter (1.4826 MAD, at least 0.001), after up to `rounds` rounds of `kappa`-sigma
/// clipping about the median.
fn sigma_clipped_stats(samples: &mut Vec<f32>, rounds: usize, kappa: f32) -> (f32, f32) {
    let mut median = 0.0_f32;
    let mut sigma = 0.0_f32;
    let mut abs_devs: Vec<u32> = Vec::with_capacity(samples.len());

    for _ in 0..rounds {
        if samples.len() < 10 {
            break;
        }
        median = find_median(samples);
        let mad = median_abs_dev(samples, median, &mut abs_devs);
        sigma = 1.4826 * mad;
        if sigma < 1e-6 {
            break;
        }
        let lo = median - kappa * sigma;
        let hi = median + kappa * sigma;
        samples.retain(|&x| x >= lo && x <= hi);
    }

    if samples.len() < 10 {
        return (median, sigma.max(0.001));
    }

    median = find_median(samples);
    let mad = median_abs_dev(samples, median, &mut abs_devs);
    sigma = 1.4826 * mad;

    let mean: f32 = samples.iter().sum::<f32>() / samples.len() as f32;

    let mode = if (mean - median).abs() < 0.3 * sigma {
        2.5 * median - 1.5 * mean
    } else {
        median
    };

    (mode, sigma.max(0.001))
}

/// The four weights of the cubic kernel (Catmull-Rom) at fraction `t`.
#[inline]
pub(super) fn cubic_weights(t: f32) -> [f32; 4] {
    let t2 = t * t;
    let t3 = t2 * t;
    [
        -0.5 * t3 + t2 - 0.5 * t,
        1.5 * t3 - 2.5 * t2 + 1.0,
        -1.5 * t3 + 2.0 * t2 + 0.5 * t,
        0.5 * t3 - 0.5 * t2,
    ]
}

/// Bicubic (Catmull-Rom) interpolation of a cell grid to the full-resolution map (C1, through the grid values). The
/// grid columns of a pixel are constant along a run of columns (a mesh cell, or the clamped border), so the grid
/// values are hoisted per run and the weights stored one array per tap; a pixel's value is the same sixteen products
/// added in the same order as the per-pixel form ([`interpolate_grid_to_map_per_pixel`]).
pub(super) fn interpolate_grid_to_map(
    grid: &[f32],
    nx: usize,
    ny: usize,
    width: usize,
    height: usize,
    cell_size: usize,
) -> Vec<f32> {
    let mut map = vec![0.0_f32; width * height];

    // a grid one cell wide or tall still varies along its other axis: the kernel's columns are then all that cell
    if nx < 2 && ny < 2 {
        map.fill(grid.first().copied().unwrap_or(0.0));
        return map;
    }

    let half_cell = cell_size as f32 * 0.5;
    let inv_cell = 1.0 / cell_size as f32;
    let nx_i = nx as i32;
    let ny_i = ny as i32;

    let mut jxs: Vec<[usize; 4]> = Vec::with_capacity(width);
    let mut wxs: [Vec<f32>; 4] = std::array::from_fn(|_| Vec::with_capacity(width));
    for x in 0..width {
        let fx = (x as f32 - half_cell) * inv_cell;
        let ix = fx.floor() as i32;
        let tx = (fx - ix as f32).clamp(0.0, 1.0);
        let mut jx = [0usize; 4];
        for (i, slot) in jx.iter_mut().enumerate() {
            *slot = (ix + i as i32 - 1).clamp(0, nx_i - 1) as usize;
        }
        let wx = cubic_weights(tx);
        jxs.push(jx);
        for (col, &weight) in wxs.iter_mut().zip(&wx) {
            col.push(weight);
        }
    }
    let mut runs: Vec<(usize, usize)> = Vec::new();
    let mut start = 0usize;
    for x in 1..=width {
        if x == width || jxs[x] != jxs[start] {
            runs.push((start, x));
            start = x;
        }
    }

    map.par_chunks_mut(width).enumerate().for_each(|(y, row)| {
        let fy = (y as f32 - half_cell) * inv_cell;
        let iy = fy.floor() as i32;
        let ty = (fy - iy as f32).clamp(0.0, 1.0);
        let wy = cubic_weights(ty);
        let mut grows: [&[f32]; 4] = [&[]; 4];
        for (j, slot) in grows.iter_mut().enumerate() {
            let jy = (iy + j as i32 - 1).clamp(0, ny_i - 1) as usize;
            *slot = &grid[jy * nx..jy * nx + nx];
        }
        for &(a, b) in &runs {
            let jx = jxs[a];
            let mut g = [[0.0_f32; 4]; 4];
            for (grow, gj) in grows.iter().zip(g.iter_mut()) {
                for (gi, &col) in gj.iter_mut().zip(&jx) {
                    *gi = grow[col];
                }
            }
            let (w0, w1, w2, w3) = (&wxs[0][a..b], &wxs[1][a..b], &wxs[2][a..b], &wxs[3][a..b]);
            let dst = &mut row[a..b];
            for t in 0..b - a {
                let (x0, x1, x2, x3) = (w0[t], w1[t], w2[t], w3[t]);
                let mut val = 0.0_f32;
                val += wy[0] * x0 * g[0][0];
                val += wy[0] * x1 * g[0][1];
                val += wy[0] * x2 * g[0][2];
                val += wy[0] * x3 * g[0][3];
                val += wy[1] * x0 * g[1][0];
                val += wy[1] * x1 * g[1][1];
                val += wy[1] * x2 * g[1][2];
                val += wy[1] * x3 * g[1][3];
                val += wy[2] * x0 * g[2][0];
                val += wy[2] * x1 * g[2][1];
                val += wy[2] * x2 * g[2][2];
                val += wy[2] * x3 * g[2][3];
                val += wy[3] * x0 * g[3][0];
                val += wy[3] * x1 * g[3][1];
                val += wy[3] * x2 * g[3][2];
                val += wy[3] * x3 * g[3][3];
                dst[t] = val;
            }
        }
    });

    map
}

/// The per-pixel form of [`interpolate_grid_to_map`]: the floor, clamp, weights and grid columns computed for every
/// pixel, the sixteen products added in a double loop. The oracle of the run form.
#[cfg(test)]
pub(super) fn interpolate_grid_to_map_per_pixel(
    grid: &[f32],
    nx: usize,
    ny: usize,
    width: usize,
    height: usize,
    cell_size: usize,
) -> Vec<f32> {
    let mut map = vec![0.0_f32; width * height];
    if nx < 2 || ny < 2 {
        map.fill(grid[0]);
        return map;
    }
    let half_cell = cell_size as f32 * 0.5;
    let inv_cell = 1.0 / cell_size as f32;
    for y in 0..height {
        let fy = (y as f32 - half_cell) * inv_cell;
        let iy = fy.floor() as i32;
        let ty = (fy - iy as f32).clamp(0.0, 1.0);
        let wy = cubic_weights(ty);
        for x in 0..width {
            let fx = (x as f32 - half_cell) * inv_cell;
            let ix = fx.floor() as i32;
            let tx = (fx - ix as f32).clamp(0.0, 1.0);
            let wx = cubic_weights(tx);
            let mut val = 0.0_f32;
            for j in 0..4 {
                let jy = (iy + j as i32 - 1).clamp(0, ny as i32 - 1) as usize;
                for i in 0..4 {
                    let jx = (ix + i as i32 - 1).clamp(0, nx as i32 - 1) as usize;
                    val += wy[j] * wx[i] * grid[jy * nx + jx];
                }
            }
            map[y * width + x] = val;
        }
    }
    map
}
