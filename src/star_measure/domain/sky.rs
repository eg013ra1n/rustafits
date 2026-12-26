//! The stratified-sample sky statistic ([`super::sky_level`]) with less wall time and the same bits as the released
//! `stats` chain (`stratified_sample` → `clip_sample` → median / MAD / average deviation / `location_scale` /
//! `noise_scale_factors_within`).
//!
//! The one-yardstick record (rustafits 3aaab3a, `oy/e8c.rs` `sky_median`) read only the median and gathered the sample
//! row by row in parallel; the one path reports every field, so each is made here the way the record made its median:
//!
//! - the sample and every filter of it are gathered in parallel and concatenated in row order: the same values in the
//!   same order as the serial loops;
//! - every median (the sample's, the MAD's, each side's MAD, the noise sample's) is an exact order statistic found by
//!   the histogram select ([`super::mrs::median_exact`], the same element `stats::median_in_place` returns on
//!   non-NaN values);
//! - every sum stays the released serial sum over its values in their order (`stats::avg_dev_about`,
//!   `stats::bwmv_scale_about`, `stats::stddev_about_mean`): the sums that do not depend on each other run side by
//!   side, each on its own thread, so no rounding moves.
//!
//! # References
//!
//! - Rousseeuw, P. J. & Croux, C. (1993). "Alternatives to the Median Absolute Deviation." Journal of the American
//!   Statistical Association 88(424), 1273-1283 (the MAD and its 1.4826 factor).
//! - Wilcox, R. R. (2012). Introduction to Robust Estimation and Hypothesis Testing, 3rd ed. Academic Press, §3.12.1
//!   (the biweight midvariance).
//! - Hoare, C. A. R. (1961). "Algorithm 65: Find." Communications of the ACM 4(7), 321 (selection of an order
//!   statistic).

use rayon::prelude::*;

use super::mrs;
use crate::stats::{self, LocationScale, ScaleEstimator, AVGDEV_TO_SIGMA, MAD_TO_SIGMA, SAMPLE_STRIDE};

/// [`stats::stratified_sample`]: the finite values at the 1/16 stratified indices, gathered row by row in parallel and
/// concatenated in row order (the record's `sky_median` gather). A pixel with `mask[i] == false` is left out.
pub(super) fn stratified_sample(data: &[f32], w: usize, h: usize, mask: Option<&[bool]>) -> Vec<f32> {
    let ys: Vec<usize> = (0..h).step_by(SAMPLE_STRIDE).collect();
    ys.par_iter()
        .map(|&y| {
            let mut out = Vec::with_capacity(w / SAMPLE_STRIDE + 1);
            let mut x = (y / SAMPLE_STRIDE) % SAMPLE_STRIDE;
            while x < w {
                let i = y * w + x;
                let v = data[i];
                if v.is_finite() && mask.map_or(true, |m| m[i]) {
                    out.push(v);
                }
                x += SAMPLE_STRIDE;
            }
            out
        })
        .collect::<Vec<Vec<f32>>>()
        .concat()
}

/// [`stats::clip_sample`] in parallel: the finite values strictly inside `(lo, hi)`, in their order.
pub(super) fn clip(values: &[f32], lo: f32, hi: f32) -> Vec<f32> {
    values.par_iter().copied().filter(|v| v.is_finite() && *v > lo && *v < hi).collect()
}

/// [`stats::mad_about`]: the median of `|x - m|`, the deviations made in parallel, the median by the histogram select.
pub(super) fn mad_about(values: &[f32], m: f32) -> f32 {
    let d: Vec<f32> = values.par_iter().map(|&x| (x - m).abs()).collect();
    mrs::median_exact(&d)
}

/// `stats::side_scale`.
fn side_scale(side: &[f32], m: f32, est: ScaleEstimator) -> Option<f32> {
    if side.len() < 2 {
        return None;
    }
    Some(match est {
        ScaleEstimator::Mad => mad_about(side, m) * MAD_TO_SIGMA,
        ScaleEstimator::AvgDev => stats::avg_dev_about(side, m) * AVGDEV_TO_SIGMA,
        ScaleEstimator::Bwmv => stats::bwmv_scale_about(side, m, mad_about(side, m)),
    })
}

/// [`stats::location_scale`] of the clipped sample `values` whose exact median `m` the caller has read (the
/// `median_of(values)` the released function reads again): the two sides partitioned in order, their scales side by
/// side.
pub(super) fn location_scale(values: &[f32], m: f32, est: ScaleEstimator) -> Option<LocationScale> {
    if values.len() < 4 {
        return None;
    }
    let (low, high): (Vec<f32>, Vec<f32>) = rayon::join(
        || values.par_iter().copied().filter(|&x| x <= m).collect(),
        || values.par_iter().copied().filter(|&x| !(x <= m)).collect(),
    );
    let (a, b) = rayon::join(|| side_scale(&low, m, est), || side_scale(&high, m, est));
    let scale = match (a, b) {
        (Some(a), Some(b)) => 0.5 * (a + b),
        (Some(a), None) | (None, Some(a)) => a,
        (None, None) => return None,
    };
    Some(LocationScale { location: m, scale })
}

/// [`stats::noise_scale_factors_within`]: the two sides' restrictions are independent chains, each run on its own
/// thread with the released arithmetic in the released order.
pub(super) fn noise_scale_factors_within(values: &[f32], clip_lo: f32, clip_hi: f32) -> Option<(f32, f32)> {
    let v = clip(values, clip_lo, clip_hi);
    if v.len() < 8 {
        return None;
    }
    let c = mrs::median_exact(&v);
    let (low, high): (Vec<f32>, Vec<f32>) = rayon::join(
        || v.par_iter().copied().filter(|&x| x <= c).collect(),
        || v.par_iter().copied().filter(|&x| x >= c).collect(),
    );
    drop(v);
    let low_side = move || {
        let mut low = low;
        for _ in 0..2 {
            let lo = (c as f64 - 4.0 * stats::stddev_about_mean(&low)).max(clip_lo as f64) as f32;
            low.retain(|&x| x >= lo);
        }
        (low.len(), stats::stddev_about_mean(&low))
    };
    let high_side = move || {
        let mut high = high;
        for _ in 0..2 {
            let hi = (c as f64 + 4.0 * stats::stddev_about_mean(&high)).min(clip_hi as f64) as f32;
            high.retain(|&x| x <= hi);
        }
        (high.len(), stats::stddev_about_mean(&high))
    };
    let ((nl, sl), (nh, sh)) = rayon::join(low_side, high_side);
    if nl < 2 || nh < 2 {
        return None;
    }
    Some((sl as f32, sh as f32))
}
