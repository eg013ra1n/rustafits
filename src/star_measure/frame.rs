//! The figures of a frame from its accepted fits: [`FrameAggregates`] over the voters, and the flux totals
//! ([`signal_totals`]).

use super::fit::StarFit;

/// Chauvenet's criterion, the rejection limit for the mean-flux vector.
pub const RCR_LIMIT: f64 = 0.5;

/// The summed fluxes of a frame's stars.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SignalTotals {
    /// `Σ signal_i` over every accepted fit.
    pub tflux: f64,
    /// `Σ mean_i` after RCR and Winsorization of the mean fluxes.
    pub tmean_flux: f64,
    /// Mean fluxes RCR flagged (and Winsorization replaced).
    pub rejected: usize,
}

fn kahan_sum(it: impl Iterator<Item = f64>) -> f64 {
    let (mut s, mut c) = (0.0f64, 0.0f64);
    for x in it {
        let y = x - c;
        let t = s + y;
        c = (t - s) - y;
        s = t;
    }
    s
}

/// The summed flux of the fits and the summed mean flux. Outliers among the mean fluxes are found by [`super::robust::rcr`]
/// and replaced by the nearest value kept, so no star leaves the sum.
pub fn signal_totals(fits: &[StarFit]) -> SignalTotals {
    if fits.is_empty() {
        return SignalTotals {
            tflux: 0.0,
            tmean_flux: 0.0,
            rejected: 0,
        };
    }
    debug_assert!(fits.iter().all(|f| f.area > 0.0));
    let means: Vec<f64> = fits.iter().map(StarFit::mean_flux).collect();
    let non_finite = means.iter().filter(|m| !m.is_finite()).count();
    if non_finite > 0 {
        tracing::warn!(
            count = non_finite,
            "non-finite mean fluxes dropped from the PSF-signal totals"
        );
    }
    let finite_means: Vec<f64> = means.iter().copied().filter(|m| m.is_finite()).collect();
    let r = super::robust::rcr(&finite_means, RCR_LIMIT);
    let w = super::robust::winsorize(&finite_means, &r.kept);
    SignalTotals {
        tflux: kahan_sum(fits.iter().map(|f| f.signal).filter(|s| s.is_finite())),
        tmean_flux: kahan_sum(w.iter().copied()),
        rejected: r.rejected,
    }
}

/// The median of the finite values of `it` (the mean of the two middle values for an even count); `None` when there
/// is none.
#[doc(hidden)]
pub fn finite_median(it: impl Iterator<Item = f64>) -> Option<f64> {
    let mut v: Vec<f64> = it.filter(|x| x.is_finite()).collect();
    if v.is_empty() {
        return None;
    }
    v.sort_by(f64::total_cmp);
    let n = v.len();
    Some(if n % 2 == 1 {
        v[n / 2]
    } else {
        0.5 * (v[n / 2 - 1] + v[n / 2])
    })
}

/// The fewest voters a frame needs for any of its figures. Under this the frame is *not measured*, and each figure is
/// absent, never 0.
pub const MIN_VOTERS: usize = 10;

/// The figures of a frame, read from its voters: the fits that carry [`super::StarFlags::VOTER`]. The figures of the voters
/// are `None` under [`MIN_VOTERS`] of them ([`FrameAggregates::measured`]).
#[derive(Debug, Clone, PartialEq, Default)]
pub struct FrameAggregates {
    /// The fits that vote.
    pub voters: usize,
    /// The frame's FWHM, px: the median of the voters' effective widths, the fitted profile convolved with the 1 x 1 px pixel
    /// (Anderson & King 2000). A weighted median when the star limit left stars out.
    pub fwhm_px: Option<f64>,
    /// The median of the voters' fitted widths without the pixel's own width. For diagnosis; [`Self::fwhm_px`] is the frame's
    /// FWHM.
    pub fwhm_prepixel_px: Option<f64>,
    /// The median β of the shape voters.
    pub beta: Option<f64>,
    /// The median eccentricity of the shape voters, with the bias that noise adds taken off.
    pub eccentricity: Option<f64>,
    /// How much longer than wide the stars are, px: the median over the shape voters of the long FWHM less the short one, with
    /// the bias that noise adds taken off. A round star reads 0. `None` exactly where `eccentricity` is.
    pub elongation_px: Option<f64>,
    /// The number of shape voters (the voters bright enough for shapes), and how many of them had an error estimate from their
    /// own fit.
    pub shape_n: usize,
    pub shape_cov: usize,
    /// The medians over the voters of the half-flux radius, the aperture SNR, the flux and the peak. Each is `None` where no
    /// voter has a finite value.
    pub hfr_median: Option<f64>,
    pub snr_median: Option<f64>,
    pub flux_median: Option<f64>,
    pub peak_median: Option<f64>,
    /// `snr_weight` is (median flux)² / (noise² · background), `psf_signal` the median peak over the noise, both in working
    /// units. `None` where a term is absent or the noise or the background is not positive, as on a calibrated frame whose sky
    /// was subtracted. `None` means not measured: do not read it as a weight of 0.
    pub snr_weight: Option<f64>,
    pub psf_signal: Option<f64>,
    /// How many of the plane's seeds the detection flagged extended, and their share of all its seeds (a verdict
    /// signal, not a vote rule).
    pub extended_seeds: usize,
    pub extended_share: f64,
    /// Evidence of a trail: the modulus of the mean ellipticity over the shape voters, with their count (`None` under 3); and
    /// the median axis ratio of the 200 brightest seeds, a single satellite's line set aside, with theirs. Read whether or not
    /// the frame is measured.
    pub chi: Option<f64>,
    pub chi_n: usize,
    pub top_axis: Option<f64>,
    pub top_n: usize,
    /// The elongation of the median star's light, 0 (round) to 1 (a line), on a frame where more than half of the brightest
    /// voters have another seed at one and the same offset, with more than 6 % of the light beside the star: the guiding
    /// jumped and left a second image or a tail beside every star. `None` on every other frame.
    pub second_image: Option<f64>,
}

impl FrameAggregates {
    /// The frame has at least [`MIN_VOTERS`] voters: its figures exist.
    pub fn measured(&self) -> bool {
        self.voters >= MIN_VOTERS
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fit_with(mean: f64) -> StarFit {
        StarFit {
            x: 0.0,
            y: 0.0,
            background: 0.0,
            amplitude: 1.0,
            fwhm_x: 3.0,
            fwhm_y: 3.0,
            fwtm_x: 6.0,
            fwtm_y: 6.0,
            theta: 0.0,
            beta: 4.0,
            residual: 0.01,
            signal: mean * 10.0,
            area: 10.0,
            peak5: f64::NAN,
            sky_ring: f64::NAN,
            sky_ring_sigma: f64::NAN,
            sky_ring_n: 0,
            ap: [f64::NAN; crate::star_measure::photometry::DISC_STEPS],
            snr: f64::NAN,
            hfr: f64::NAN,
            flags: crate::star_measure::StarFlags::default(),
            fwhm_eff: None,
            pre_snr: None,
            sigma_d: None,
            weight: 1.0,
        }
    }

    #[test]
    fn totals_winsorize_the_rcr_rejects_but_sum_every_signal() {
        let mut fits: Vec<StarFit> = (0..40)
            .map(|j| fit_with(0.9 + 0.2 * j as f64 / 39.0))
            .collect();
        fits.push(fit_with(50.0)); // a saturated fit
        fits.push(fit_with(0.01)); // a blended / failed fit
        let t = signal_totals(&fits);
        assert_eq!(t.rejected, 2);
        assert!((t.tflux - 900.1).abs() < 1e-6, "{}", t.tflux);
        assert!((t.tmean_flux - 42.0).abs() < 1e-6, "{}", t.tmean_flux);
        let empty = signal_totals(&[]);
        assert_eq!(
            (empty.tflux, empty.tmean_flux, empty.rejected),
            (0.0, 0.0, 0)
        );
    }

    #[test]
    fn non_finite_means_are_dropped_before_the_totals() {
        let a = fit_with(1.0);
        let b = fit_with(2.0);
        let mut bad = fit_with(1.0);
        bad.signal = f64::NAN;
        let t = signal_totals(&[a, b, bad]);
        assert!(t.tmean_flux.is_finite());
        assert!((t.tmean_flux - 3.0).abs() < 1e-9, "{}", t.tmean_flux);
        assert!((t.tflux - 30.0).abs() < 1e-9, "{}", t.tflux);
    }
}
