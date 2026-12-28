//! The second image of every star: the sign of a mount that jumped (Athenaeum #134).
//!
//! When the guiding is lost and found again, each star is a bright round head with a tail, or stands twice. The fits read
//! the head, so no star of the list is long. What gives the frame away is that the rest of the light lies at the same place
//! beside every star. Two questions are asked, and both must be answered yes:
//!
//! 1. **Does something stand at one offset beside most bright stars?** For the [`HEADS`] brightest voters, the offsets to
//!    every other seed are taken, from two star widths out to [`REACH_PX`]. The answer is yes when more than half of the
//!    voters have a seed in one and the same cell of offsets, two star widths wide. Two images are each other's neighbour, seen
//!    from opposite sides, so an offset and its opposite are one: of two equal images both are among the brightest. The Dragonfly survey finds its doubly
//!    imaged exposures from the list of detections in the same way, by the autocorrelation of the positions (Danieli et al.
//!    2020); IGAPS had such images from jumps of the telescope's tracking (Greimel et al. 2021). By chance, neighbours lie
//!    at offsets of their own: ordinary frames read a share of 0.07, and under 0.2 in 99 of 100.
//! 2. **How much of the light is there?** The median image of those stars is made, each less the sky around it and over its
//!    fitted peak. The median leaves the neighbours out, which stand elsewhere beside each star. The light beside the star
//!    is what stands over the star's round wing, from one star width out to [`LIGHT_FWHM`]. Up to [`FAINT`] of the whole
//!    it is a faint second image, and the frame is good (Athenaeum's decision, #134).
//!
//! Where both answers are yes, [`second_image`] gives the elongation of the median image's light, from its second moments
//! (Bernstein & Jarvis 2002), and [`super::verdict::judge`] holds it to the bar of the mean ellipticity. Everywhere else it
//! gives nothing.
//!
//! # References
//!
//! - Danieli, S., Lokhorst, D., Zhang, J., et al. (2020). The Dragonfly Wide Field Survey. I. Telescope, Survey Design, and
//!   Data Characterization. *The Astrophysical Journal*, 894(2), 119. doi:10.3847/1538-4357/ab88a8
//! - Greimel, R., Drew, J. E., Monguió, M., et al. (2021). High-resolution Hα imaging of the northern Galactic plane and the
//!   IGAPS image database. *Astronomy & Astrophysics*, 655, A49. doi:10.1051/0004-6361/202140950
//! - Bernstein, G. M., & Jarvis, M. (2002). Shapes and Shears, Stars and Smears: Optimal Measurements for Weak Lensing.
//!   *The Astronomical Journal*, 123, 583-618. doi:10.1086/338085

use std::collections::{BTreeMap, HashMap, HashSet};

use super::frame::MIN_VOTERS;
use super::plane::Inputs;
use super::{SeedOutcome, StarFit};

/// The brightest voters (by SNR) that are asked for a neighbour.
const HEADS: usize = 200;
/// The farthest neighbour, px.
const REACH_PX: f64 = 100.0;
/// The nearest neighbour, and the width of a cell of offsets, in star widths. A nearer one is the star itself.
const CELL_FWHM: f64 = 2.0;
/// A cell is never narrower than this, px: two widths of the narrowest star the pixels sample (FWHM 2 px).
const CELL_MIN_PX: f64 = 4.0;
/// The radius the light is read in, star widths; the sky is read in the ring from there to [`SKY_RING`] times as far.
const LIGHT_FWHM: f64 = 5.0;
const SKY_RING: f64 = 1.25;
/// A second image with at most this share of the light makes no frame bad.
const FAINT: f64 = 0.06;

/// The elongation of the median star's light, 0 (round) to 1 (a line), when more than half of the brightest voters have
/// another seed at one and the same offset and more than [`FAINT`] of the light lies beside the star; `None` otherwise, and
/// on a frame that is not measured. `fwhm` is the frame's star width, px.
pub(crate) fn second_image(inp: &Inputs, stars: &[SeedOutcome], fwhm: f64) -> Option<f64> {
    let mut heads: Vec<&StarFit> = stars.iter().filter(|s| s.voter() && s.fit.snr.is_finite()).map(|s| &s.fit).collect();
    if heads.len() < MIN_VOTERS || !(fwhm > 0.0) {
        return None;
    }
    heads.sort_by(|a, b| b.snr.total_cmp(&a.snr));
    heads.truncate(HEADS);
    let at_one_offset = most_at_one_offset(&heads, stars, fwhm);
    if 2 * at_one_offset <= heads.len() {
        return None;
    }
    let image = median_star(inp, &heads, LIGHT_FWHM * fwhm);
    (beside(&image, fwhm)? > FAINT).then(|| elongation(&image)).flatten()
}

/// How many `heads` have a seed in the one cell of offsets that most of them have one in, on either side.
fn most_at_one_offset(heads: &[&StarFit], stars: &[SeedOutcome], fwhm: f64) -> usize {
    let bin = |v: f64, size: f64| (v / size).floor() as i64;
    let mut near: HashMap<(i64, i64), Vec<(f64, f64)>> = HashMap::new();
    for s in stars {
        near.entry((bin(s.seed.x, REACH_PX), bin(s.seed.y, REACH_PX))).or_default().push((s.seed.x, s.seed.y));
    }
    let mut offsets: Vec<(usize, f64, f64)> = Vec::new();
    for (head, s) in heads.iter().enumerate() {
        let (cx, cy) = (bin(s.x, REACH_PX), bin(s.y, REACH_PX));
        for cell in (cy - 1..=cy + 1).flat_map(|y| (cx - 1..=cx + 1).map(move |x| (x, y))) {
            for &(x, y) in near.get(&cell).into_iter().flatten() {
                let (dx, dy) = (x - s.x, y - s.y);
                let d = dx.hypot(dy);
                if d > CELL_FWHM * fwhm && d <= REACH_PX {
                    offsets.push((head, dx, dy));
                }
            }
        }
    }
    // four grids, half a cell apart: an offset on the edge of a cell is inside one of another grid
    let size = (CELL_FWHM * fwhm).max(CELL_MIN_PX);
    let shifts = [(0.0, 0.0), (0.5, 0.0), (0.0, 0.5), (0.5, 0.5)];
    let most = shifts.iter().map(|&(sx, sy)| {
        let mut cells: HashMap<(i64, i64), HashSet<usize>> = HashMap::new();
        for &(head, dx, dy) in &offsets {
            for (dx, dy) in [(dx, dy), (-dx, -dy)] {
                cells.entry((bin(dx + sx * size, size), bin(dy + sy * size, size))).or_default().insert(head);
            }
        }
        cells.values().map(HashSet::len).max().unwrap_or(0)
    });
    most.max().unwrap_or(0)
}

/// The median image of `heads` within `radius` px of their centres, as (dx, dy, value): each star less the median of the
/// ring outside `radius` and over its fitted peak, on whole pixels. A pixel is read off the stars that have one there (a
/// mosaic's green sites, a star at the frame's edge).
fn median_star(inp: &Inputs, heads: &[&StarFit], radius: f64) -> Vec<(f64, f64, f64)> {
    let ring = SKY_RING * radius;
    let reach = ring.floor() as i64;
    let places: Vec<(i64, i64, f64)> = (-reach..=reach)
        .flat_map(|dy| (-reach..=reach).map(move |dx| (dx, dy, (dx as f64).hypot(dy as f64))))
        .filter(|p| p.2 <= ring)
        .collect();
    let pixel = |s: &StarFit, dx: i64, dy: i64| -> Option<f64> {
        let (x, y) = (s.x.round() as i64 + dx, s.y.round() as i64 + dy);
        if x < 0 || y < 0 || x >= inp.w as i64 || y >= inp.h as i64 {
            return None;
        }
        let i = y as usize * inp.w + x as usize;
        let v = f64::from(inp.data[i]);
        (inp.mask.is_none_or(|m| m[i]) && v.is_finite()).then_some(v)
    };
    let skies: Vec<Option<f64>> = heads
        .iter()
        .map(|s| {
            median(&mut places.iter().filter(|p| p.2 > radius).filter_map(|p| pixel(s, p.0, p.1)).collect::<Vec<_>>())
        })
        .collect();
    let mut values: Vec<f64> = Vec::with_capacity(heads.len());
    let mut image = Vec::new();
    for &(dx, dy, _) in places.iter().filter(|p| p.2 <= radius) {
        values.clear();
        values.extend(
            heads.iter().zip(&skies).filter_map(|(s, sky)| Some((pixel(s, dx, dy)? - (*sky)?) / s.amplitude)),
        );
        image.extend(median(&mut values).map(|v| (dx as f64, dy as f64, v)));
    }
    image
}

/// The upper median of `v`, reordering it; `None` when it is empty.
fn median(v: &mut [f64]) -> Option<f64> {
    let mid = v.len() / 2;
    (!v.is_empty()).then(|| *v.select_nth_unstable_by(mid, f64::total_cmp).1)
}

/// The share of an image's light that lies beside the star: farther than one star width out, and over the star's own round
/// wing there, the median of the (up to eight) pixels at the very same distance from the centre: a pixel's quarter turns and
/// their mirror images. The differences are added with their signs, so noise adds nothing. `None` when there is no light.
fn beside(image: &[(f64, f64, f64)], fwhm: f64) -> Option<f64> {
    let light: f64 = image.iter().map(|p| p.2).sum();
    let mut same_radius: BTreeMap<(i64, i64), Vec<f64>> = BTreeMap::new();
    for &(x, y, v) in image.iter().filter(|p| p.0.hypot(p.1) > fwhm) {
        let (a, b) = (x.abs() as i64, y.abs() as i64);
        same_radius.entry((a.max(b), a.min(b))).or_default().push(v);
    }
    let over: f64 = same_radius
        .into_values()
        .map(|mut v| {
            v.sort_by(f64::total_cmp);
            let wing = 0.5 * (v[(v.len() - 1) / 2] + v[v.len() / 2]);
            v.iter().map(|v| v - wing).sum::<f64>()
        })
        .sum();
    (light > 0.0).then(|| over / light)
}

/// The modulus of the ellipticity of an image's second moments about its own centre; `None` when it holds no light.
fn elongation(image: &[(f64, f64, f64)]) -> Option<f64> {
    let sum = |f: &dyn Fn(f64, f64) -> f64| image.iter().map(|&(x, y, v)| f(x, y) * v).sum::<f64>();
    let light = sum(&|_, _| 1.0);
    let (cx, cy) = (sum(&|x, _| x) / light, sum(&|_, y| y) / light);
    let xx = sum(&|x, _| (x - cx) * (x - cx)) / light;
    let yy = sum(&|_, y| (y - cy) * (y - cy)) / light;
    let xy = sum(&|x, y| (x - cx) * (y - cy)) / light;
    (light > 0.0 && xx + yy > 0.0).then(|| (xx - yy).hypot(2.0 * xy) / (xx + yy))
}

#[cfg(test)]
mod tests {
    use crate::geometry::ransac::SplitMix64;
    use super::{beside, FAINT};
    use crate::star_measure::verdict::TRAIL_CHI;
    use crate::star_measure::{measure_plane, MeasureOptions};
    use crate::test_support::{add_noise, moffat_field, MoffatStar};

    const W: usize = 800;

    /// 100 stars, each with a second image of `share` of its peak at the offset `at(i)`.
    fn read(share: f64, at: impl Fn(usize) -> (f64, f64)) -> Option<f64> {
        let mut r = SplitMix64(3);
        let mut stars = Vec::new();
        for i in 0..100 {
            let (x, y) = (60.0 + 70.0 * (i % 10) as f64 + 20.0 * r.next_f64(), 60.0 + 70.0 * (i / 10) as f64 + 20.0 * r.next_f64());
            let amp = 2000.0 + 20_000.0 * r.next_f64();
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
        measure_plane(&d, W, W, &MeasureOptions::with_limit(1000), None).frame.second_image
    }

    /// A round star of FWHM 3 px at β 4.
    fn star(x: f64, y: f64, amp: f64) -> MoffatStar {
        let alpha = 1.5 / (2f64.powf(0.25) - 1.0).sqrt();
        MoffatStar { x, y, amp, alpha_x: alpha, alpha_y: alpha, theta: 0.0 }
    }

    #[test]
    fn stars_that_stand_twice_are_told_by_the_light_of_the_second_image() {
        for share in [1.0, 0.6, 0.3] {
            let told = read(share, |_| (9.0, 5.0)).expect("each star stands twice");
            assert!(told > TRAIL_CHI, "{share}: {told}");
        }
        // a faint one leaves the frame good, however far out it lies
        assert_eq!(read(0.05, |_| (9.0, 5.0)), None);
    }

    #[test]
    fn the_light_beside_a_star_is_its_second_images_share() {
        let gauss = |x: f64, y: f64, fwhm: f64| (-4.0 * std::f64::consts::LN_2 * (x * x + y * y) / (fwhm * fwhm)).exp();
        for (share, dx, dy) in [(0.0, 9.0, 5.0), (0.04, 9.0, 5.0), (0.3, 9.0, 5.0), (0.3, 0.0, -10.0), (1.0, -7.0, 7.0)] {
            let image: Vec<(f64, f64, f64)> = (-15..=15)
                .flat_map(|y| (-15..=15).map(move |x| (f64::from(x), f64::from(y))))
                .filter(|p| p.0.hypot(p.1) <= 15.0)
                .map(|(x, y)| (x, y, gauss(x, y, 3.0) + share * gauss(x - dx, y - dy, 3.0)))
                .collect();
            let (got, want) = (beside(&image, 3.0).unwrap(), share / (1.0 + share));
            assert!((got - want).abs() < 0.01, "{share} at ({dx}, {dy}): {got} against {want}");
            assert_eq!(got > FAINT, share > 0.1);
        }
        assert_eq!(beside(&[(0.0, 0.0, 0.0)], 3.0), None);
    }

    #[test]
    fn neighbours_at_offsets_of_their_own_are_no_second_image() {
        assert_eq!(read(0.0, |_| (0.0, 0.0)), None);
        let turned = |i: usize| {
            let (sin, cos) = (i as f64 * 2.4).sin_cos();
            (11.0 * cos, 11.0 * sin)
        };
        assert_eq!(read(0.6, turned), None);
    }
}
