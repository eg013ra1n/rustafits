//! The second image of every star: the sign of a mount that jumped (Athenaeum #134, #150).
//!
//! When the guiding is lost and found again, each star is a bright round head with a tail, or stands twice. The fits read
//! the head, so no star of the list is long and the frame passes for a sharp one. What shows the jump is the **median star**:
//! the brightest stars of the frame laid over one another (Stetson 1987; Anderson & King 2000). On a sound frame it is one
//! round spot. Its neighbours stand elsewhere beside each star, and the median leaves them out. After a jump a second spot
//! or a tail stands beside it.
//!
//! [`second_image`] makes that picture and reads the brightest place beside the star:
//!
//! 1. The [`HEADS`] brightest voters, each less its sky and over its fitted peak: their median image, out to [`REACH_PX`].
//! 2. The star's round wing comes off: each pixel less the median of the pixels at the very same distance.
//! 3. The light is summed in a disc of one star width at every place whose disc lies wholly beyond two star widths. The
//!    largest sum is the second image.
//! 4. It is one when it stands over the scatter of those sums (1.4826 MAD, Hampel 1974) by the threshold of the star
//!    detection, [`DEFAULT_THRESHOLD`]. The figure is its share of the light, the star's read in the same disc.
//!
//! [`super::verdict::judge`] calls the frame Trailed when that share is over 6 %.
//!
//! What it does not see: a tail so thin that no spot of it holds 6 % of the light; an image nearer than three star widths,
//! which is the star's own shape and is judged by its ellipticity; an image farther than [`REACH_PX`]; a faint one under a sky
//! that slopes the same way at every star (a slope of 5 % of a star's peak over 100 px hides an image of a tenth of the
//! light). What it can take for one: noise, on a small frame of ten to twelve faint stars, about one in a hundred.
//!
//! # References
//!
//! - Stetson, P. B. (1987). DAOPHOT: A Computer Program for Crowded-Field Stellar Photometry. *Publications of the
//!   Astronomical Society of the Pacific*, 99, 191-222. doi:10.1086/131977
//! - Anderson, J., & King, I. R. (2000). Toward High-Precision Astrometry with WFPC2. I. Deriving an Accurate Point-Spread
//!   Function. *Publications of the Astronomical Society of the Pacific*, 112, 1360-1382. doi:10.1086/316632
//! - Hampel, F. R. (1974). The Influence Curve and Its Role in Robust Estimation. *Journal of the American Statistical
//!   Association*, 69, 383-393. doi:10.1080/01621459.1974.10482962

use std::collections::HashMap;
use std::sync::Arc;

use rayon::prelude::*;

use super::frame::MIN_VOTERS;
use super::plane::Inputs;
use super::{install_in_span, SeedOutcome, StarFit, DEFAULT_THRESHOLD};

/// The brightest voters (by SNR) the median star is made of.
const HEADS: usize = 200;
/// The half side of its image, px.
const REACH_PX: i64 = 100;
/// The least star width, px: the narrowest star the pixels sample.
const WIDTH_MIN_PX: f64 = 2.0;
/// The nearest place a second image is looked for, star widths: a disc of one width there lies wholly beyond two.
const NEAR_FWHM: f64 = 3.0;
/// The ring a star's sky is read in, star widths.
const SKY_RING: (f64, f64) = (5.0, 6.25);

/// The share of the light, 0 to 1, that the brightest place beside the frame's median star holds; `None` when no place stands
/// out, and on a frame that is not measured. `fwhm` is the frame's star width, px.
pub(crate) fn second_image(
    inp: &Inputs,
    stars: &[SeedOutcome],
    fwhm: f64,
    pool: Option<&Arc<rayon::ThreadPool>>,
) -> Option<f64> {
    let mut heads: Vec<&StarFit> = stars.iter().filter(|s| s.voter() && s.fit.snr.is_finite()).map(|s| &s.fit).collect();
    if heads.len() < MIN_VOTERS || !(fwhm > 0.0) {
        return None;
    }
    heads.sort_by(|a, b| b.snr.total_cmp(&a.snr));
    heads.truncate(HEADS);
    let width = fwhm.max(WIDTH_MIN_PX);
    let image = install_in_span(pool, || median_star(inp, &heads, width));
    let beside = less_the_wing(&image);
    let disc: Vec<(i64, i64)> = square(width.ceil() as i64).filter(|&p| distance(p) <= width).collect();
    let light = |image: &[f64], (x, y): (i64, i64)| disc.iter().map(|&(dx, dy)| image[at((x + dx, y + dy))]).sum::<f64>();
    let mut sums: Vec<f64> = square(REACH_PX)
        .filter(|&p| (NEAR_FWHM * width..=REACH_PX as f64 - width).contains(&distance(p)))
        .map(|p| light(&beside, p))
        .collect();
    let second = sums.iter().copied().max_by(f64::total_cmp)?;
    let middle = median(&mut sums)?;
    sums.iter_mut().for_each(|s| *s = (*s - middle).abs());
    let sigma = 1.4826 * median(&mut sums)?;
    let star = light(&image, (0, 0));
    (star > 0.0 && second > 0.0 && second - middle >= DEFAULT_THRESHOLD * sigma).then(|| second / (star + second))
}

/// The median image of `heads`, [`REACH_PX`] to every side: each star less the median of its sky ring and over its fitted
/// peak, on whole pixels. A pixel is read off the stars that have one there (a mosaic's green sites, the frame's edge); where
/// none has, the image is empty.
fn median_star(inp: &Inputs, heads: &[&StarFit], width: f64) -> Vec<f64> {
    let pixel = |s: &StarFit, (dx, dy): (i64, i64)| -> Option<f64> {
        let (x, y) = (s.x.round() as i64 + dx, s.y.round() as i64 + dy);
        if x < 0 || y < 0 || x >= inp.w as i64 || y >= inp.h as i64 {
            return None;
        }
        let i = y as usize * inp.w + x as usize;
        (inp.mask.is_none_or(|m| m[i]) && inp.data[i].is_finite()).then(|| f64::from(inp.data[i]))
    };
    let (inner, outer) = (SKY_RING.0 * width, SKY_RING.1 * width);
    let ring: Vec<(i64, i64)> =
        square(outer.ceil() as i64).filter(|&p| distance(p) > inner && distance(p) <= outer).collect();
    let skies: Vec<(&StarFit, f64)> = heads
        .iter()
        .filter_map(|&s| Some((s, median(&mut ring.iter().filter_map(|&p| pixel(s, p)).collect::<Vec<_>>())?)))
        .collect();
    let row = |dy: i64| {
        let mut row = vec![Vec::with_capacity(skies.len()); (2 * REACH_PX + 1) as usize];
        for &(s, sky) in &skies {
            for (values, dx) in row.iter_mut().zip(-REACH_PX..) {
                values.extend(pixel(s, (dx, dy)).map(|v| (v - sky) / s.amplitude));
            }
        }
        row.into_iter().map(|mut values| median(&mut values).unwrap_or(0.0))
    };
    (-REACH_PX..=REACH_PX).into_par_iter().flat_map_iter(row).collect()
}

/// What stands over the round wing: each pixel less the median of those at the very same distance, its quarter turns and
/// their mirror images.
fn less_the_wing(image: &[f64]) -> Vec<f64> {
    let turned = |(dx, dy): (i64, i64)| (dx.abs().max(dy.abs()), dx.abs().min(dy.abs()));
    let mut wings: HashMap<(i64, i64), Vec<f64>> = HashMap::new();
    for p in square(REACH_PX) {
        wings.entry(turned(p)).or_default().push(image[at(p)]);
    }
    let wings: HashMap<(i64, i64), f64> = wings.into_iter().filter_map(|(k, mut v)| Some((k, median(&mut v)?))).collect();
    square(REACH_PX).map(|p| image[at(p)] - wings[&turned(p)]).collect()
}

/// The offsets up to `reach` to every side, row by row.
fn square(reach: i64) -> impl Iterator<Item = (i64, i64)> {
    (-reach..=reach).flat_map(move |dy| (-reach..=reach).map(move |dx| (dx, dy)))
}

/// The place of an offset in an image [`REACH_PX`] to every side.
fn at((dx, dy): (i64, i64)) -> usize {
    ((dy + REACH_PX) * (2 * REACH_PX + 1) + dx + REACH_PX) as usize
}

fn distance((dx, dy): (i64, i64)) -> f64 {
    (dx as f64).hypot(dy as f64)
}

/// The median of `v`, the mean of the middle two of an even count.
fn median(v: &mut [f64]) -> Option<f64> {
    if v.is_empty() {
        return None;
    }
    let half = v.len() / 2;
    let odd = v.len() % 2 == 1;
    let (below, middle, _) = v.select_nth_unstable_by(half, f64::total_cmp);
    let middle = *middle;
    Some(if odd { middle } else { 0.5 * (middle + below.iter().copied().fold(f64::NEG_INFINITY, f64::max)) })
}

#[cfg(test)]
mod tests {
    use crate::geometry::ransac::SplitMix64;
    use crate::star_measure::green::measure_green_sites;
    use crate::star_measure::verdict::TRAIL_SECOND_IMAGE;
    use crate::star_measure::{measure_plane, MeasureOptions};
    use crate::test_support::{add_noise, moffat_field, MoffatStar};
    use crate::BayerPattern;

    const W: usize = 800;

    /// 100 stars 50 to 90 px apart, each with a second image of `share` of its peak at the offset `at(i)`; read as a mosaic
    /// where `green`.
    fn read_as(share: f64, at: impl Fn(usize) -> (f64, f64), green: bool) -> Option<f64> {
        let mut r = SplitMix64(3);
        let mut stars = Vec::new();
        for i in 0..100 {
            let (x, y) = (60.0 + 70.0 * (i % 10) as f64 + 20.0 * r.next_f64(), 60.0 + 70.0 * (i / 10) as f64 + 20.0 * r.next_f64());
            // many faint stars and few bright ones, as on the sky
            let amp = 150.0 * 10f64.powf(2.2 * r.next_f64().powi(2));
            let (dx, dy) = at(i);
            stars.push(star(x, y, amp));
            if share > 0.0 {
                stars.push(star(x + dx, y + dy, share * amp));
            }
        }
        let mut d = moffat_field(W, W, &stars, 4.0, 1000.0);
        add_noise(&mut d, 8.0, 4);
        // the unit range of a calibrated frame
        d.iter_mut().for_each(|v| *v /= 65535.0);
        let opts = MeasureOptions::with_limit(1000);
        let pm = if green {
            measure_green_sites(&d, W, W, BayerPattern::Rggb, &opts, None)
        } else {
            measure_plane(&d, W, W, &opts, None)
        };
        pm.frame.second_image_light
    }

    fn read(share: f64, at: impl Fn(usize) -> (f64, f64)) -> Option<f64> {
        read_as(share, at, false)
    }

    /// A round star of FWHM 3 px at β 4.
    fn star(x: f64, y: f64, amp: f64) -> MoffatStar {
        let alpha = 1.5 / (2f64.powf(0.25) - 1.0).sqrt();
        MoffatStar { x, y, amp, alpha_x: alpha, alpha_y: alpha, theta: 0.0 }
    }

    /// The figure is the second image's share of the light, wherever it stands.
    #[test]
    fn a_second_image_is_read_at_every_distance() {
        for widths in [3.5, 5.0, 10.0, 20.0, 30.0] {
            let (sin, cos) = 0.35f64.sin_cos();
            let at = |_| (3.0 * widths * cos, 3.0 * widths * sin);
            for share in [0.03, 0.1, 0.3] {
                let (got, want) = (read(share, at).expect("it stands out"), share / (1.0 + share));
                assert!((0.8 * want..1.1 * want).contains(&got), "{share} at {widths} widths: {got} against {want}");
            }
        }
    }

    /// Two images as bright as each other: either may be the head, and half of the heads see the other on either side. The
    /// median star shows it on one side at least.
    #[test]
    fn an_equal_second_image_is_a_trail() {
        for widths in [3.5, 10.0, 25.0] {
            let told = read(0.95, |_| (3.0 * widths, 2.0));
            assert!(told.is_some_and(|s| s > TRAIL_SECOND_IMAGE), "{widths} widths: {told:?}");
        }
    }

    /// Single stars, and stars with a neighbour each on a side of its own.
    #[test]
    fn neighbours_elsewhere_beside_each_star_are_no_second_image() {
        let turned = |i: usize| {
            let (sin, cos) = (i as f64 * 2.4).sin_cos();
            (11.0 * cos, 11.0 * sin)
        };
        for told in [read(0.0, |_| (0.0, 0.0)), read(0.6, turned)] {
            assert!(told.is_none_or(|s| s < 0.02), "{told:?}");
        }
    }

    #[test]
    fn a_mosaic_reads_the_same_share_on_its_green_sites() {
        let (whole, half) = (read(0.3, |_| (14.0, 9.0)).unwrap(), read_as(0.3, |_| (14.0, 9.0), true).unwrap());
        assert!((whole - half).abs() < 0.02, "{whole} and {half}");
    }
}
