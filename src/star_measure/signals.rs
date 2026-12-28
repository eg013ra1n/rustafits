//! The frame's verdict signals of the one path (spec §5.9, §4.5): the trail evidence |⟨χ⟩| over the shape voters and the
//! lone axis ratio of the brightest seeds. They are read off the detection list and the voters and carry no verdict
//! themselves; the judge (Task V) reads them against the frame's own night.
//!
//! - **`chi`** = |⟨χ⟩|, the modulus of the mean complex ellipticity χ = e·exp(2iθ) with e = (a² − b²) / (a² + b²) from
//!   the fitted FWHMs, over the shape voters ([`super::shape::shape_voters`]); none under [`MIN_CHI`] (3) of them. A
//!   field of stars trailed along one direction has all its χ pointing the same way, so the mean keeps its length; a
//!   round or randomly oriented field averages toward zero. The shape voters are selected from the voters by the VOTER
//!   bit, extended seeds included (R6 is reverted), never by the released `in_statistic()`.
//! - **`top_axis`** = the median f_min / f_maj over the fits of the [`TOP_SEEDS`] (200) seeds of highest pre-fit SNR
//!   among the seeds the screen read, whatever their outcome: a trailed frame's brightest sources are lines even where
//!   the fit refuses them. A seed with no fitted widths drops out; a tie in the pre-fit SNR keeps the seed order. A trail
//!   that the detection cut into pieces is one seed and counts as often as it had pieces ([`super::SeedOutcome::maxima`]).
//!
//!   A satellite is one object, so it counts once (Athenaeum #33): it is brighter than the stars and the detection cuts it
//!   into 65 to 170 seeds, which fill the 200 places. Only when the median is at most [`TRAIL_TOP_AXIS`] is the one straight
//!   line that holds the most of the 200 seeds looked for, and the median is read again on the 200 brightest seeds of the
//!   whole list off that line. The second reading is the frame's when (A) more than half of the long seeds (at or under the
//!   bar) lie on the line, so the line is why the median was low, and (B) it is over the bar itself. Otherwise the first
//!   stands: a slipped frame's stars are long off any line. (A) and (B) are Athenaeum's own, published nowhere. Two equally
//!   bright satellites stay under the bar.
//!
//! Both are computed whether or not the frame is measured: a frame with few voters because its stars are lines is
//! exactly the one the signals are for (§5.9).
//!
//! # References
//!
//! - Bernstein, G. M., & Jarvis, M. (2002). Shapes and Shears, Stars and Smears: Optimal Measurements for Weak Lensing.
//!   *The Astronomical Journal*, 123, 583. (The complex ellipticity χ = e·exp(2iθ) of a second-moment shape and its mean
//!   over a field of stars.)
//! - Mardia, K. V., & Jupp, P. E. (2000). *Directional Statistics*. Wiley, section 6.3. (Axial data and the doubled
//!   angle: why the mean of exp(2iθ) is the right average of orientations.)
//! - Borncamp, D., & Lim, P. L. (2016). Satellite Detection in Advanced Camera for Surveys/Wide Field Channel Images.
//!   *Instrument Science Report ACS 2016-01*, STScI. (Find a satellite's one line and set it aside before the frame is
//!   measured; they find it by a Hough transform, as LSST's `meas_algorithms` `maskStreaks.py` does (GPL, read, not
//!   copied). With 200 seeds every pair can be tried, so no transform is needed here.)
//! - Paillassa, M., Bertin, E., & Bouy, H. (2020). MaxiMask and MaxiTrack: Two new tools for identifying contaminants in
//!   astronomical images using convolutional neural networks. *Astronomy & Astrophysics*, 634, A48. (A tracking error is a
//!   property of the whole image, a satellite of the pixels it crosses.)

use super::limit::weighted_median;
use super::verdict::TRAIL_TOP_AXIS;
use super::{SeedOutcome, StarFit};

/// The brightest seeds (by pre-fit SNR) `top_axis` reads.
pub(crate) const TOP_SEEDS: usize = 200;
/// `chi` needs this many shape voters.
pub(crate) const MIN_CHI: usize = 3;

/// |⟨χ⟩| over `shape` (the frame's shape voters, [`super::shape::shape_voters`], each with the major axis's angle as the
/// solver left it, [`super::SeedOutcome::theta_solved`]) and how many of them there are; `None` under [`MIN_CHI`].
/// χ = e·exp(2iθ), e = (a² − b²) / (a² + b²) from the fitted FWHMs. The unfolded angle is read, not [`StarFit::theta`]:
/// folding by π leaves exp(2iθ) the same number but not the same bits, and the record's sums are over the solver's angle.
pub(crate) fn mean_chi(shape: &[(&StarFit, f64)]) -> (Option<f64>, usize) {
    let n = shape.len();
    if n < MIN_CHI {
        return (None, n);
    }
    let (mut re, mut im) = (0.0f64, 0.0f64);
    for &(f, theta) in shape {
        let (a2, b2) = (f.fwhm_x * f.fwhm_x, f.fwhm_y * f.fwhm_y);
        let e = (a2 - b2) / (a2 + b2);
        re += e * (2.0 * theta).cos();
        im += e * (2.0 * theta).sin();
    }
    let n_f = n as f64;
    (Some((re / n_f).hypot(im / n_f)), n)
}

/// The median f_min / f_maj of the fits of the [`TOP_SEEDS`] seeds of highest pre-fit SNR, and how many entered the median.
/// `stars` is every seed's outcome in the detection's order; a seed whose screen read no finite SNR (`pre_snr` `None`, or
/// NaN where the screen had no sky or the window was saturated) is no candidate, and a candidate with no fitted widths drops
/// out of the median after the 200 are chosen. A median at the bar because of one line is read again off that line (the
/// module's header).
pub(crate) fn top_axis<'a>(stars: impl IntoIterator<Item = &'a SeedOutcome>) -> (Option<f64>, usize) {
    let stars: Vec<&SeedOutcome> = stars.into_iter().collect();
    let top = top_fitted(&stars);
    let read = median_axis(&top);
    let long = |a: f64| a <= TRAIL_TOP_AXIS;
    if !read.0.is_some_and(long) {
        return read;
    }
    let Some(line) = Line::holding_most(&top) else { return read };
    let long_seeds: Vec<&SeedOutcome> = top.into_iter().filter(|s| long(axis(s))).collect();
    let maxima = |s: &&SeedOutcome| s.maxima as usize;
    let on_line: usize = long_seeds.iter().filter(|s| line.holds(s)).map(maxima).sum();
    if 2 * on_line <= long_seeds.iter().map(maxima).sum() {
        return read;
    }
    let off: Vec<&SeedOutcome> = stars.into_iter().filter(|s| !line.holds(s)).collect();
    let again = median_axis(&top_fitted(&off));
    if again.0.is_some_and(|a| !long(a)) { again } else { read }
}

/// A straight line through a seed, its direction a unit vector.
pub(crate) struct Line {
    x: f64,
    y: f64,
    ux: f64,
    uy: f64,
}

impl Line {
    /// The line through two seeds; its direction is NaN when they are at one place.
    pub(crate) fn through(a: &SeedOutcome, b: &SeedOutcome) -> Line {
        let (dx, dy) = (b.seed.x - a.seed.x, b.seed.y - a.seed.y);
        let d = dx.hypot(dy);
        Line { x: a.seed.x, y: a.seed.y, ux: dx / d, uy: dy / d }
    }

    /// How far the seed's centre is from the line, px.
    pub(crate) fn distance(&self, s: &SeedOutcome) -> f64 {
        ((s.seed.y - self.y) * self.ux - (s.seed.x - self.x) * self.uy).abs()
    }

    /// The seed is a piece of the line: the line passes within the seed's own length (f_maj) of its centre, and the seed
    /// points along it to within its own thinness (|sin| of the angle between them at most f_min / f_maj). That leaves room
    /// for the bend a lens gives a straight line. A seed with no fitted widths is never on it.
    pub(crate) fn holds(&self, s: &SeedOutcome) -> bool {
        self.distance(s) <= s.fit.fwhm_x && {
            let (sin, cos) = s.theta_solved.sin_cos();
            (sin * self.ux - cos * self.uy).abs() <= axis(s)
        }
    }

    /// Of the lines through two of `top` that both seeds point along, the one that holds the most of them (the first pair on
    /// a tie). Two seeds at one place give no direction, and a NaN direction holds nothing.
    fn holding_most(top: &[&SeedOutcome]) -> Option<Line> {
        let mut best: (usize, Option<Line>) = (0, None);
        for (i, a) in top.iter().enumerate() {
            for b in &top[i + 1..] {
                let line = Line::through(a, b);
                if !(line.holds(a) && line.holds(b)) {
                    continue;
                }
                let n = top.iter().filter(|s| line.holds(s)).map(|s| s.maxima as usize).sum();
                if n > best.0 {
                    best = (n, Some(line));
                }
            }
        }
        best.1
    }
}

/// The seeds `top_axis` reads: those with fitted widths among the [`TOP_SEEDS`] of highest pre-fit SNR.
fn top_fitted<'a>(stars: &[&'a SeedOutcome]) -> Vec<&'a SeedOutcome> {
    let pre = |s: &SeedOutcome| s.fit.pre_snr.filter(|p| p.is_finite());
    let mut top: Vec<(f64, &SeedOutcome)> = stars.iter().filter_map(|&s| pre(s).map(|p| (p, s))).collect();
    // stable: a tie keeps the seed order
    top.sort_by(|a, b| b.0.total_cmp(&a.0));
    top.truncate(TOP_SEEDS);
    top.into_iter()
        .map(|(_, s)| s)
        .filter(|s| s.fit.fwhm_x.is_finite() && s.fit.fwhm_y.is_finite() && s.fit.fwhm_x > 0.0)
        .collect()
}

/// A fitted seed's axis ratio, f_min / f_maj.
fn axis(s: &SeedOutcome) -> f64 {
    s.fit.fwhm_y / s.fit.fwhm_x
}

fn median_axis(top: &[&SeedOutcome]) -> (Option<f64>, usize) {
    let mut ratios: Vec<(f64, f64)> = top.iter().map(|s| (axis(s), f64::from(s.maxima))).collect();
    (weighted_median(&mut ratios), top.len())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::star_measure::Seed;

    /// A shape voter of FWHM `a` × `b` at angle `theta`.
    fn voter(a: f64, b: f64, theta: f64) -> StarFit {
        let mut f = StarFit::test_at(0.0, 0.0, 1.0);
        f.fwhm_x = a;
        f.fwhm_y = b;
        f.theta = theta;
        f
    }

    /// Each voter with its own `theta` as the solver's angle.
    fn refs(v: &[StarFit]) -> Vec<(&StarFit, f64)> {
        v.iter().map(|f| (f, f.theta)).collect()
    }

    #[test]
    fn chi_of_a_trailed_field_is_large_and_of_a_round_field_small() {
        // streaks at one angle: |<chi>| is the single star's e = (36 - 9) / (36 + 9) = 0.6
        let streaks: Vec<StarFit> = (0..30).map(|_| voter(6.0, 3.0, 0.4)).collect();
        let (chi, n) = mean_chi(&refs(&streaks));
        assert_eq!(n, 30);
        assert!(chi.unwrap() > 0.3 && (chi.unwrap() - 0.6).abs() < 1e-12, "{chi:?}");
        // round stars, each a little elongated at an angle all round the circle: the mean cancels
        let round: Vec<StarFit> = (0..60)
            .map(|k| voter(3.0, 2.9, -std::f64::consts::FRAC_PI_2 + std::f64::consts::PI * k as f64 / 60.0))
            .collect();
        let (chi, n) = mean_chi(&refs(&round));
        assert_eq!(n, 60);
        assert!(chi.unwrap() < 0.05, "{chi:?}");
        // exactly round stars: zero
        let exact: Vec<StarFit> = (0..12).map(|_| voter(3.0, 3.0, 0.7)).collect();
        assert_eq!(mean_chi(&refs(&exact)).0, Some(0.0));
        // two angles at right angles cancel, whatever the sign of theta's fold
        let cross = [voter(6.0, 3.0, 0.0), voter(6.0, 3.0, std::f64::consts::FRAC_PI_2), voter(3.0, 3.0, 0.0)];
        assert!(mean_chi(&refs(&cross)).0.unwrap() < 1e-12);
        // the angle given is the one read: the same stars turned by pi (the unfolded angle) read the same chi
        let turned: Vec<(&StarFit, f64)> = streaks.iter().map(|f| (f, f.theta + std::f64::consts::PI)).collect();
        assert!((mean_chi(&turned).0.unwrap() - 0.6).abs() < 1e-12);
    }

    #[test]
    fn chi_needs_three_shape_voters() {
        let v: Vec<StarFit> = (0..3).map(|_| voter(6.0, 3.0, 0.4)).collect();
        assert_eq!(mean_chi(&[]), (None, 0));
        assert_eq!(mean_chi(&refs(&v[..1])), (None, 1));
        assert_eq!(mean_chi(&refs(&v[..2])), (None, 2));
        let (chi, n) = mean_chi(&refs(&v));
        assert_eq!(n, 3);
        assert!(chi.is_some());
    }

    /// A fitted seed at (`x`, `y`) with pre-fit SNR `pre`, `len` px long along `angle` and `len * ratio` px wide.
    fn piece(x: f64, y: f64, pre: Option<f64>, len: f64, ratio: f64, angle: f64) -> SeedOutcome {
        let mut s = SeedOutcome::unvisited(Seed { x, y, peak: 1.0, flux: 1.0 }, true);
        s.fit = StarFit { pre_snr: pre, ..voter(len, len * ratio, angle) };
        s.theta_solved = angle;
        s
    }

    #[test]
    fn a_trail_counts_in_top_axis_as_often_as_it_had_pieces() {
        // 30 round heads, and beside each a tail that the detection cut into `n` pieces
        let field = |n: u32| -> Vec<SeedOutcome> {
            let tail = |x: f64, y: f64| SeedOutcome { maxima: n, ..piece(x, y + 9.0, Some(20.0), 12.0, 0.2, 1.5) };
            (0..30)
                .map(|i| (100.0 * f64::from(i % 6), 100.0 * f64::from(i / 6)))
                .flat_map(|(x, y)| [piece(x, y, Some(50.0), 3.0, 0.9, 0.0), tail(x, y)])
                .collect()
        };
        for (pieces, want) in [(1, 0.55), (3, 0.2)] {
            let (axis, n) = top_axis(&field(pieces));
            assert!(axis.is_some_and(|a| (a - want).abs() < 1e-12) && n == 60, "{pieces} pieces: {axis:?} of {n}");
        }
    }

    /// A seed with pre-fit SNR `pre` and axis ratio `ratio`, all at one place.
    fn seed(pre: Option<f64>, ratio: f64) -> SeedOutcome {
        piece(0.0, 0.0, pre, 3.0, ratio, 0.0)
    }

    #[test]
    fn top_axis_reads_the_200_highest_pre_fit_snr_seeds() {
        // 300 seeds: the 200 of highest pre-fit SNR are round (0.9), the rest elongated (0.3)
        let mut v: Vec<SeedOutcome> = (0..300)
            .map(|i| seed(Some(1000.0 - i as f64), if i < 200 { 0.9 } else { 0.3 }))
            .collect();
        let (a, n) = top_axis(&v);
        assert_eq!(n, 200);
        assert!((a.unwrap() - 0.9).abs() < 1e-12);
        // ten of the brightest have no fitted widths: they drop out of the median, and the 200 are still the first 200
        for s in v.iter_mut().take(10) {
            s.fit.fwhm_x = f64::NAN;
        }
        let (a, n) = top_axis(&v);
        assert_eq!(n, 190);
        assert!((a.unwrap() - 0.9).abs() < 1e-12);
        // a seed the screen never read (None) or read to NaN is no candidate, however round
        v.push(seed(None, 1.0));
        v.push(seed(Some(f64::NAN), 1.0));
        let (a, n) = top_axis(&v);
        assert_eq!(n, 190);
        assert!((a.unwrap() - 0.9).abs() < 1e-12);
        // a tie keeps the seed order: 250 seeds at one pre-fit SNR, the first 200 round
        let tie: Vec<SeedOutcome> = (0..250).map(|i| seed(Some(40.0), if i < 200 { 0.8 } else { 0.2 })).collect();
        let (a, n) = top_axis(&tie);
        assert_eq!(n, 200);
        assert!((a.unwrap() - 0.8).abs() < 1e-12);
        // none read: none
        assert_eq!(top_axis(&[seed(None, 0.5)]), (None, 0));
        assert_eq!(top_axis(&[]), (None, 0));
    }

    #[test]
    fn top_axis_is_the_plain_median_with_an_even_count() {
        let v = [seed(Some(5.0), 0.2), seed(Some(4.0), 0.4), seed(Some(3.0), 0.6), seed(Some(2.0), 0.8)];
        let (a, n) = top_axis(&v);
        assert_eq!(n, 4);
        assert!((a.unwrap() - 0.5).abs() < 1e-12);
    }

    // The scenes of a satellite against a slip (Athenaeum #33), on a 4000 px frame: round stars read 0.9, long pieces 0.3.
    const SIDE: f64 = 4000.0;

    /// `n` pieces of one satellite's line across the frame at 0.35 rad, brightest first from pre-fit SNR `pre` down, each along the
    /// line; `bend` px is how far a lens bows the middle of the line off its chord (each piece follows the bow).
    fn satellite(n: usize, pre: f64, bend: f64) -> Vec<SeedOutcome> {
        let (sin, cos) = 0.35f64.sin_cos();
        (0..n)
            .map(|k| {
                let t = (k as f64 + 0.5) / n as f64;
                let (along, off) = (t * SIDE, bend * 4.0 * t * (1.0 - t));
                let slope = bend * 4.0 * (1.0 - 2.0 * t) / SIDE;
                piece(along * cos - off * sin, 300.0 + along * sin + off * cos, Some(pre - k as f64 * 0.01), 25.0, 0.3, 0.35 + slope.atan())
            })
            .collect()
    }

    /// `n` stars spread over the frame (the golden-ratio sequence), of one axis ratio, long along `angle` of their index.
    fn field(n: usize, pre: f64, len: f64, ratio: f64, angle: impl Fn(usize) -> f64) -> Vec<SeedOutcome> {
        (0..n)
            .map(|k| {
                let x = (k as f64 * 0.618_033_988_749_895).fract() * SIDE;
                let y = (k as f64 + 0.5) / n as f64 * SIDE;
                piece(x, y, Some(pre - k as f64 * 0.01), len, ratio, angle(k))
            })
            .collect()
    }

    #[test]
    fn a_satellite_across_round_stars_counts_once() {
        // 150 of the 210 brightest are the satellite's pieces, 60 are round stars: the frame's stars are round
        let mut v = satellite(150, 1000.0, 0.0);
        v.extend(field(60, 500.0, 3.0, 0.9, |k| k as f64));
        let (a, n) = top_axis(&v);
        assert!((a.unwrap() - 0.9).abs() < 1e-12, "{a:?}");
        assert_eq!(n, 60);
    }

    #[test]
    fn a_satellite_bent_by_the_lens_still_counts_once() {
        let mut v = satellite(150, 1000.0, 19.0);
        v.extend(field(60, 500.0, 3.0, 0.9, |k| k as f64));
        let (a, _) = top_axis(&v);
        assert!((a.unwrap() - 0.9).abs() < 1e-12, "{a:?}");
    }

    #[test]
    fn long_stars_across_the_field_stay_long() {
        // a slip: every star is one trail, all along one direction
        let v = field(300, 1000.0, 25.0, 0.3, |_| 0.35);
        let (a, n) = top_axis(&v);
        assert!((a.unwrap() - 0.3).abs() < 1e-12, "{a:?}");
        assert_eq!(n, 200);
        // and with a satellite laid over it: the line goes, the stars left are long
        let mut with = satellite(150, 2000.0, 0.0);
        with.extend(v);
        assert!(top_axis(&with).0.unwrap() <= TRAIL_TOP_AXIS);
    }

    #[test]
    fn one_bright_stars_own_trail_does_not_clear_a_slip() {
        // the 200 brightest are pieces of one star's trail, and the stars off it are as long (Sh2-82)
        let mut v = satellite(200, 1000.0, 0.0);
        v.extend(field(200, 500.0, 25.0, 0.3, |_| 0.35));
        assert!(top_axis(&v).0.unwrap() <= TRAIL_TOP_AXIS);
        // nothing off the line: the first reading stands
        assert_eq!(top_axis(&v[..200]).1, 200);
        assert!(top_axis(&v[..200]).0.unwrap() <= TRAIL_TOP_AXIS);
    }

    #[test]
    fn a_line_that_is_not_why_the_median_is_low_clears_nothing() {
        // 112 long of 200, 28 of them on one line: without the line the median is over the bar, but the line is not why it
        // was under it (f100062, a slipped frame)
        let mut v = satellite(28, 1000.0, 0.0);
        v.extend(field(84, 900.0, 12.0, 0.4, |k| k as f64 * 1.1));
        v.extend(field(88, 800.0, 6.0, 0.5, |k| k as f64));
        let (a, n) = top_axis(&v);
        assert!((a.unwrap() - 0.4).abs() < 1e-12, "{a:?}");
        assert_eq!(n, 200);
        let off: Vec<&SeedOutcome> = v[28..].iter().collect();
        assert!(median_axis(&off).0.unwrap() > TRAIL_TOP_AXIS, "the scene: off the line the median is over the bar");
    }
}
