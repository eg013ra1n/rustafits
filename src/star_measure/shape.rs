//! The frame's β and eccentricity of the one path (spec §4.5): both are read from the stars that fix a shape, and every
//! star's eccentricity is debiased by the noise of its own fit.
//!
//! **Why not every voter.** A star's eccentricity is the modulus of a noisy two-component number, χ = d·e^{2iθ} with
//! d = 1 − f_min / f_maj. Each component is unbiased, the modulus is not: a round star reads about 1.7 / √snr (a Rice
//! distribution, Rayleigh at zero), so a round frame of faint stars reads worse than a round frame of bright ones. The
//! vote's own SNR threshold also censors β from above: below an SNR of about 50 the voters' β reads 2–8 % low.
//!
//! **The shape voters** are the kept voters whose vote SNR is at least [`NU_SHAPE`] (90); a frame with fewer than
//! [`MIN_SHAPE`] (10) of them takes its 10 kept voters of highest SNR (a tie goes to the earlier voter). They come from
//! the kept voters by the VOTER bit (extended seeds vote; R6 is reverted), never from the released `in_statistic()`.
//!
//! - The frame β is the plain median of the shape voters' finite β. A Gaussian-limit voter counts toward the 10 and
//!   carries no β; a frame whose shape voters all lack one has no β (`None`).
//! - Each shape voter's eccentricity is debiased: d²′ = max(0, d² − 2σ_d²) and e = √(1 − (1 − √d²′)²), where
//!   2σ_d² is the mean excess of a squared Rice modulus over the true square, E[d̂²] = d² + 2σ_d². σ_d is the noise of
//!   one component of χ from the fit's own covariance ([`StarFit::sigma_d`]); where the matrix gave none it is the
//!   Cramér–Rao constant [`C_D`] / snr. The frame eccentricity is the plain median of the debiased values.
//! - The frame elongation (`elongation_px`, «smear», px) is the plain median over the same shape voters of each star's
//!   long-axis FWHM less its short-axis FWHM before the pixel's box, the short axis debiased with the star's own
//!   debiased eccentricity (b = a·√(1 − e²)); it is `None` exactly where the eccentricity is.
//! - The eccentricity is a plain median, also under a binding star limit: the thinly sampled rest carries heavy weights, and a
//!   weighted median over the few of them that reach the shape voters is a noisy estimate. The shape wants the stars
//!   that fix one, which are the brightest; the frame FWHM keeps the weighted median.
//!
//! # References
//!
//! - Rice, S. O. (1944, 1945). Mathematical analysis of random noise. *Bell System Technical Journal*, 23, 282 and 24,
//!   46. (The modulus of a noisy two-component number and its bias.)
//! - Wardle, J. F. C., & Kronberg, P. P. (1974). The linear polarization of quasi-stellar radio sources at 3.71 and
//!   11.1 centimeters. *The Astrophysical Journal*, 194, 249. (The same bias in a polarization modulus, and its removal.)
//! - Simmons, J. F. L., & Stewart, B. G. (1985). Point and interval estimation of the true unbiased degree of linear
//!   polarization in the presence of low signal-to-noise ratios. *Astronomy & Astrophysics*, 142, 100.
//! - Refregier, A., Kacprzak, T., Amara, A., Bridle, S., & Rowe, B. (2012). Noise bias in weak lensing shape
//!   measurements. *Monthly Notices of the Royal Astronomical Society*, 425, 1951.
//! - Melchior, P., & Viola, M. (2012). Means of confusion: how pixel noise affects shear estimates for weak
//!   gravitational lensing. *Monthly Notices of the Royal Astronomical Society*, 424, 2757.
//! - Rao, C. R. (1945). Information and the accuracy attainable in the estimation of statistical parameters. *Bulletin of
//!   the Calcutta Mathematical Society*, 37, 81. (The bound behind [`C_D`].)
//! - Cramér, H. (1946). *Mathematical Methods of Statistics*. Princeton University Press. (The information bound, ch. 32;
//!   with Rao's, the Cramér–Rao bound [`C_D`] is the constant of.)
//! - Trujillo, I., Aguerri, J. A. L., Cepa, J., & Gutiérrez, C. M. (2001). The effects of seeing on Sérsic profiles
//!   II. The Moffat PSF. *Monthly Notices of the Royal Astronomical Society*, 328, 977. (The Moffat profile whose FWHM
//!   range sets [`C_D`].)

use super::limit::weighted_median;
use super::StarFit;

/// The vote SNR from which a voter fixes a shape.
pub(crate) const NU_SHAPE: f64 = 90.0;
/// A frame with fewer shape voters takes this many voters of highest SNR.
pub(crate) const MIN_SHAPE: usize = 10;
/// The Cramér–Rao constant of one ellipticity component, `σ_d = C_D / snr` (a Moffat of FWHM 2–6 px, β 2.5–4, at the
/// integrated aperture SNR).
pub(crate) const C_D: f64 = 1.5;

/// The frame's shape figures.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub(crate) struct ShapeFigure {
    /// The plain median of the shape voters' finite β; `None` when none is finite.
    pub beta: Option<f64>,
    /// The plain median of the shape voters' debiased eccentricities; `None` without a shape voter.
    pub eccentricity: Option<f64>,
    /// The plain median of the shape voters' debiased elongations, px (the long axis less the short, [`star_elongation_px`]);
    /// `None` exactly where `eccentricity` is.
    pub elongation_px: Option<f64>,
    /// The shape voters.
    pub n: usize,
    /// The shape voters whose σ_d came from the covariance.
    pub cov: usize,
}

/// Which of the kept `voters` (in list order) fix the shape: those with `snr >= NU_SHAPE` when there are
/// [`MIN_SHAPE`] of them, else the [`MIN_SHAPE`] of highest SNR (all, when there are no more than that), a tie going to
/// the earlier voter. Indices into `voters`, ascending.
pub(crate) fn shape_voters(voters: &[&StarFit]) -> Vec<usize> {
    let bright: Vec<usize> = (0..voters.len()).filter(|&i| voters[i].snr >= NU_SHAPE).collect();
    if bright.len() >= MIN_SHAPE {
        return bright;
    }
    if voters.len() <= MIN_SHAPE {
        return (0..voters.len()).collect();
    }
    let mut order: Vec<usize> = (0..voters.len()).collect();
    order.sort_by(|&a, &b| voters[b].snr.total_cmp(&voters[a].snr).then(a.cmp(&b)));
    order.truncate(MIN_SHAPE);
    order.sort_unstable();
    order
}

/// One voter's debiased flattening d' (the square root of d² − 2σ_d², floored at 0 and capped at 1), the long axis, and
/// whether σ_d came from the covariance (else from `C_D / snr`). Both the eccentricity and the elongation read it.
fn debiased_flattening(f: &StarFit) -> (f64, f64, bool) {
    let (major, minor) = if f.fwhm_x >= f.fwhm_y { (f.fwhm_x, f.fwhm_y) } else { (f.fwhm_y, f.fwhm_x) };
    let d = 1.0 - minor / major;
    let (sd, cov) = match f.sigma_d {
        Some(s) if s.is_finite() && s > 0.0 => (s, true),
        _ => (C_D / f.snr, false),
    };
    let d2 = (d * d - 2.0 * sd * sd).max(0.0);
    (d2.sqrt().min(1.0), major, cov)
}

/// One voter's debiased eccentricity, and whether σ_d came from the covariance (else from `C_D / snr`).
pub(crate) fn star_ecc(f: &StarFit) -> (f64, bool) {
    let (dd, _, cov) = debiased_flattening(f);
    ((1.0 - (1.0 - dd) * (1.0 - dd)).max(0.0).sqrt(), cov)
}

/// One voter's debiased elongation, px: the long axis a less the short axis b, both the fit's geometric FWHM before the
/// pixel's box, in image pixels. The short axis is the debiased one that gives the star's debiased eccentricity,
/// b = a·√(1 − e²) = a·(1 − d′), so the elongation is a·d′ and a round star reads 0 exactly where its eccentricity does.
pub(crate) fn star_elongation_px(f: &StarFit) -> f64 {
    let (dd, major, _) = debiased_flattening(f);
    major * dd
}

/// The frame's β and eccentricity from the shape voters of `voters` (the kept voters, list order).
pub(crate) fn figure(voters: &[&StarFit]) -> ShapeFigure {
    let sel = shape_voters(voters);
    let mut betas: Vec<(f64, f64)> =
        sel.iter().map(|&i| voters[i].beta).filter(|b| b.is_finite()).map(|b| (b, 1.0)).collect();
    let mut cov = 0usize;
    let mut eccs: Vec<(f64, f64)> = Vec::with_capacity(sel.len());
    let mut elongs: Vec<(f64, f64)> = Vec::with_capacity(sel.len());
    for &i in &sel {
        let (e, from_cov) = star_ecc(voters[i]);
        cov += from_cov as usize;
        eccs.push((e, 1.0));
        elongs.push((star_elongation_px(voters[i]), 1.0));
    }
    let eccentricity = weighted_median(&mut eccs);
    // the elongation exists exactly where the eccentricity does (both are the same plain median over the same voters)
    let elongation_px = if eccentricity.is_some() { weighted_median(&mut elongs) } else { None };
    ShapeFigure {
        beta: weighted_median(&mut betas),
        eccentricity,
        elongation_px,
        n: sel.len(),
        cov,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A voter of vote SNR `snr`, β 3, round, with no σ_d from the covariance.
    fn voter(snr: f64) -> StarFit {
        let mut f = StarFit::test_at(0.0, 0.0, 1.0);
        f.snr = snr;
        f.beta = 3.0;
        f.fwhm_x = 3.0;
        f.fwhm_y = 3.0;
        f.sigma_d = None;
        f
    }

    fn refs(v: &[StarFit]) -> Vec<&StarFit> {
        v.iter().collect()
    }

    #[test]
    fn shape_voters_are_the_voters_at_snr_90_or_more() {
        let v: Vec<StarFit> = (0..40).map(|i| voter(10.0 + 5.0 * i as f64)).collect(); // 10 .. 205
        let s = shape_voters(&refs(&v));
        assert!(s.iter().all(|&i| v[i].snr >= NU_SHAPE));
        assert_eq!(s.len(), v.iter().filter(|x| x.snr >= NU_SHAPE).count());
        assert_eq!(s.first(), Some(&16)); // snr 90 is the 17th voter
        // exactly ten at 90 take those ten
        let mut t: Vec<StarFit> = (0..10).map(|i| voter(90.0 + i as f64)).collect();
        t.extend((0..30).map(|i| voter(40.0 + i as f64)));
        assert_eq!(shape_voters(&refs(&t)), (0..10).collect::<Vec<_>>());
    }

    #[test]
    fn fewer_than_10_take_the_10_of_highest_snr_ties_to_the_earlier() {
        // 20 .. 49: none at 90, so the ten highest
        let w: Vec<StarFit> = (0..30).map(|i| voter(20.0 + i as f64)).collect();
        let s = shape_voters(&refs(&w));
        assert_eq!(s, (20..30).collect::<Vec<_>>());
        // nine at 90 and many below: the nine and the best of the rest
        let mut m: Vec<StarFit> = (0..9).map(|i| voter(100.0 + i as f64)).collect();
        m.extend((0..50).map(|i| voter(30.0 + 0.1 * i as f64)));
        let s = shape_voters(&refs(&m));
        assert_eq!(s.len(), MIN_SHAPE);
        assert!((0..9).all(|i| s.contains(&i)));
        assert!(s.contains(&58));
        // all ties: the earlier ten
        let t: Vec<StarFit> = (0..20).map(|_| voter(40.0)).collect();
        assert_eq!(shape_voters(&refs(&t)), (0..MIN_SHAPE).collect::<Vec<_>>());
        // no more than ten voters: all of them
        let few: Vec<StarFit> = (0..6).map(|i| voter(20.0 + i as f64)).collect();
        assert_eq!(shape_voters(&refs(&few)).len(), 6);
        assert!(shape_voters(&[]).is_empty());
    }

    #[test]
    fn a_frame_whose_shape_voters_are_all_gaussian_has_no_beta() {
        let mut v: Vec<StarFit> = (0..12).map(|i| voter(100.0 + i as f64)).collect();
        for f in &mut v {
            f.beta = f64::NAN; // a Gaussian-limit voter carries no beta
        }
        let fig = figure(&refs(&v));
        assert_eq!(fig.beta, None);
        assert_eq!(fig.n, 12);
        assert_eq!(fig.eccentricity, Some(0.0));
        // one finite beta among them is the median
        v[4].beta = 2.75;
        assert_eq!(figure(&refs(&v)).beta, Some(2.75));
        // a Gaussian voter counts toward the 10 of a faint frame
        let mut faint: Vec<StarFit> = (0..14).map(|i| voter(30.0 + i as f64)).collect();
        for f in faint.iter_mut().skip(4) {
            f.beta = f64::NAN; // the ten brightest are the last ten
        }
        let fig = figure(&refs(&faint));
        assert_eq!((fig.n, fig.beta), (10, None));
        assert_eq!(figure(&[]), ShapeFigure::default());
    }

    #[test]
    fn the_elongation_is_the_long_axis_less_the_debiased_short_axis() {
        // round stars read 0, exactly where their eccentricity does
        let round: Vec<StarFit> = (0..12).map(|i| voter(100.0 + i as f64)).collect();
        let fig = figure(&refs(&round));
        assert_eq!((fig.eccentricity, fig.elongation_px), (Some(0.0), Some(0.0)));
        // a faint, nearly round star debiases to 0 in both
        let mut faint = voter(40.0);
        faint.fwhm_y = 3.0 * 0.96;
        assert_eq!(star_elongation_px(&faint), 0.0);
        // stars of known axes 4.0 x 2.4, a clear covariance sigma_d of 0.01: a - b within the debias (d = 0.4)
        let mut v: Vec<StarFit> = (0..12).map(|i| voter(200.0 + i as f64)).collect();
        for f in &mut v {
            f.fwhm_x = 2.4;
            f.fwhm_y = 4.0; // the long axis may be either
            f.sigma_d = Some(0.01);
        }
        let fig = figure(&refs(&v));
        let el = fig.elongation_px.unwrap();
        assert!((el - 1.6).abs() < 4e-3, "a - b = 1.6, read {el}");
        assert!(el < 1.6, "the debias only lowers it");
        // b = a * sqrt(1 - e^2) with the star's own debiased e: the two figures agree
        let e = fig.eccentricity.unwrap();
        assert!((4.0 - 4.0 * (1.0 - e * e).sqrt() - el).abs() < 1e-12);
        // it is the plain median over the shape voters: one wild voter among twelve does not move it
        v[3].fwhm_x = 1.0;
        let moved = figure(&refs(&v)).elongation_px.unwrap();
        assert!((moved - el).abs() < 0.05, "{moved} {el}");
    }

    #[test]
    fn the_elongation_is_absent_exactly_where_the_eccentricity_is() {
        assert_eq!(figure(&[]).elongation_px, None);
        assert_eq!(figure(&[]).eccentricity, None);
        let one = [voter(150.0)];
        let fig = figure(&refs(&one));
        assert_eq!(fig.eccentricity.is_some(), fig.elongation_px.is_some());
    }

    #[test]
    fn a_round_star_at_snr_40_debiases_toward_zero() {
        // d = 0.04 at snr 40: sigma_d = 1.5 / 40 = 0.0375, 2 sigma^2 = 0.0028 > d^2 = 0.0016, so d' = 0 and e = 0
        let mut f = voter(40.0);
        f.fwhm_y = 3.0 * 0.96;
        let (e, cov) = star_ecc(&f);
        assert_eq!((e, cov), (0.0, false));
        // the plain eccentricity-like value without a debias is not zero
        let d = 1.0 - 0.96f64;
        assert!(1.0 - (1.0 - d) * (1.0 - d) > 0.0);
        // a clear star keeps almost all of its value: d = 0.4, sigma_d 0.01
        let mut c = voter(100.0);
        c.fwhm_y = 3.0 * 0.6;
        c.sigma_d = Some(0.01);
        let (e, cov) = star_ecc(&c);
        let plain = (1.0f64 - 0.36).sqrt();
        assert!(cov && e < plain && plain - e < 5e-4, "{e} {plain}");
        let dd = (0.16f64 - 2e-4).sqrt();
        assert!((e - (1.0 - (1.0 - dd) * (1.0 - dd)).sqrt()).abs() < 1e-15);
    }

    #[test]
    fn the_debias_reads_the_covariance_sigma_and_falls_back_to_c_d_over_snr() {
        let mut f = voter(60.0);
        f.fwhm_y = 3.0 * 0.7; // d = 0.3
        f.sigma_d = Some(0.05);
        let (e_cov, cov) = star_ecc(&f);
        assert!(cov);
        let want = |sd: f64| {
            let dd = (0.3f64 * 0.3 - 2.0 * sd * sd).max(0.0).sqrt().min(1.0);
            (1.0 - (1.0 - dd) * (1.0 - dd)).max(0.0).sqrt()
        };
        assert!((e_cov - want(0.05)).abs() < 1e-12);
        // no covariance: C_D / snr = 0.025, a different number
        f.sigma_d = None;
        let (e_crb, cov) = star_ecc(&f);
        assert!(!cov);
        assert!((e_crb - want(C_D / 60.0)).abs() < 1e-12);
        assert!(e_crb != e_cov);
        // a σ_d that is not finite or not positive is no covariance either
        for bad in [f64::NAN, 0.0, -1.0, f64::INFINITY] {
            f.sigma_d = Some(bad);
            let (e, cov) = star_ecc(&f);
            assert!(!cov && e == e_crb, "{bad}");
        }
        // the count of shape voters on the covariance
        let mut v: Vec<StarFit> = (0..12).map(|i| voter(100.0 + i as f64)).collect();
        for f in v.iter_mut().take(7) {
            f.sigma_d = Some(0.02);
        }
        let fig = figure(&refs(&v));
        assert_eq!((fig.n, fig.cov), (12, 7));
        // the axes are read major / minor whichever is stored first
        let mut g = voter(60.0);
        g.fwhm_x = 3.0 * 0.7;
        g.fwhm_y = 3.0;
        g.sigma_d = Some(0.05);
        assert_eq!(star_ecc(&g).0, e_cov);
    }

    #[test]
    fn shape_figures_are_plain_medians_under_a_binding_limit() {
        let mut v: Vec<StarFit> = (0..15)
            .map(|i| {
                let mut f = voter(100.0 + i as f64);
                f.beta = 2.0 + 0.1 * i as f64; // 2.0 .. 3.4, median 2.7 (index 7)
                f.fwhm_y = 3.0 * (1.0 - 0.01 * i as f64); // the eccentricity rises with the index too
                f.sigma_d = Some(0.001);
                f
            })
            .collect();
        let before = figure(&refs(&v));
        assert_eq!(before.beta, Some(v[7].beta));
        assert_eq!(before.eccentricity, Some(star_ecc(&v[7]).0));
        // the rest's weights, of any size, do not move either figure: the 7 highest beta (and eccentricity) carry weight 40,
        // so a weighted median would land at index 11 (cumulative 8 + 40 k reaches half of 288 there), the plain one stays
        for (i, f) in v.iter_mut().enumerate() {
            f.weight = if i >= 8 { 40.0 } else { 1.0 };
        }
        let after = figure(&refs(&v));
        assert_eq!(after, before);
        assert_eq!(after.beta.unwrap().to_bits(), v[7].beta.to_bits());
        assert_eq!(after.eccentricity.unwrap().to_bits(), star_ecc(&v[7]).0.to_bits());
        // the weighted median of the same figures is elsewhere: the test could tell
        let mut b: Vec<(f64, f64)> = v.iter().map(|f| (f.beta, f.weight)).collect();
        assert_eq!(weighted_median(&mut b), Some(v[11].beta));
    }
}
