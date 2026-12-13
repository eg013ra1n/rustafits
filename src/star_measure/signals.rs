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
//!   the fit refuses them. A seed with no fitted widths drops out; a tie in the pre-fit SNR keeps the seed order.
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

use super::limit::weighted_median;
use super::StarFit;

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
/// `stars` is every seed's fit in the detection's order; a seed whose screen read no finite SNR (`pre_snr` `None`, or NaN
/// where the screen had no sky or the window was saturated) is no candidate, and a candidate with no fitted widths drops
/// out of the median after the 200 are chosen.
pub(crate) fn top_axis<'a>(stars: impl IntoIterator<Item = &'a StarFit>) -> (Option<f64>, usize) {
    let fits: Vec<&StarFit> = stars.into_iter().collect();
    let mut cand: Vec<usize> =
        (0..fits.len()).filter(|&i| fits[i].pre_snr.is_some_and(|p| p.is_finite())).collect();
    let pre = |i: usize| fits[i].pre_snr.unwrap_or(f64::NAN);
    cand.sort_by(|&a, &b| pre(b).total_cmp(&pre(a)).then(a.cmp(&b)));
    cand.truncate(TOP_SEEDS);
    let mut ratios: Vec<(f64, f64)> = cand
        .iter()
        .map(|&i| fits[i])
        .filter(|f| f.fwhm_x.is_finite() && f.fwhm_y.is_finite() && f.fwhm_x > 0.0)
        .map(|f| (f.fwhm_y / f.fwhm_x, 1.0))
        .collect();
    let n = ratios.len();
    (weighted_median(&mut ratios), n)
}

#[cfg(test)]
mod tests {
    use super::*;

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

    /// A seed's fit with pre-fit SNR `pre` and axis ratio `ratio`.
    fn seed(pre: Option<f64>, ratio: f64) -> StarFit {
        let mut f = voter(3.0, 3.0 * ratio, 0.0);
        f.pre_snr = pre;
        f
    }

    #[test]
    fn top_axis_reads_the_200_highest_pre_fit_snr_seeds() {
        // 300 seeds: the 200 of highest pre-fit SNR are round (0.9), the rest elongated (0.3)
        let mut v: Vec<StarFit> = (0..300)
            .map(|i| seed(Some(1000.0 - i as f64), if i < 200 { 0.9 } else { 0.3 }))
            .collect();
        let (a, n) = top_axis(&v);
        assert_eq!(n, 200);
        assert!((a.unwrap() - 0.9).abs() < 1e-12);
        // ten of the brightest have no fitted widths: they drop out of the median, and the 200 are still the first 200
        for f in v.iter_mut().take(10) {
            f.fwhm_x = f64::NAN;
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
        let tie: Vec<StarFit> = (0..250).map(|i| seed(Some(40.0), if i < 200 { 0.8 } else { 0.2 })).collect();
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
}
