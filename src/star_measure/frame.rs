//! Frame aggregates over the accepted fits (math reference §1.1; spec 2026-10-07 §2.1 `frame`): the PSF-signal totals
//! `TFlux` / `TMeanFlux` and the one path's frame figures ([`FrameAggregates`], spec §4.5), with the median helper they
//! share.

use super::fit::StarFit;

/// Chauvenet's criterion, the rejection limit for the mean-flux vector.
pub const RCR_LIMIT: f64 = 0.5;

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

/// `TFlux` and `TMeanFlux` (math reference §1.1): the mean-flux vector is
/// cleaned by RCR (limit 0.5) and Winsorized so nothing leaves the sum.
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

/// The fewest voters a frame needs for any of its figures (spec §4.5): under this the frame is *not measured*, and each
/// figure is absent, never 0.
pub const MIN_VOTERS: usize = 10;

/// The frame figures of the one path (spec §4.5), read off the voters of one plane's star list. Every `Option` is `None`
/// under [`MIN_VOTERS`] ([`FrameAggregates::measured`]). A voter is a fit carrying [`super::StarFlags::VOTER`]; extended
/// seeds vote (R6 is reverted), so the voters are selected by that bit and never by
/// [`super::StarFlags::in_statistic`], which drops [`super::StarFlags::EXTENDED`].
///
/// Task 7a fills `voters`, `fwhm_px`, `fwhm_prepixel_px`, `extended_seeds` and `extended_share`, Task 7s the shape
/// figures, Task 7v the voter figures and the verdict signals.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct FrameAggregates {
    /// The fits that vote.
    pub voters: usize,
    /// The frame's FWHM, px: the median over the voters of each one's effective FWHM (the fitted profile convolved with
    /// the 1 x 1 px box; Anderson & King 2000), the weighted median when the star limit binds (Task 7b).
    pub fwhm_px: Option<f64>,
    /// The median of the voters' fitted geometric FWHM before the pixel's box: a diagnostic, never a figure.
    pub fwhm_prepixel_px: Option<f64>,
    /// The median β of the shape voters (Task 7s).
    pub beta: Option<f64>,
    /// The median debiased eccentricity of the shape voters (Task 7s).
    pub eccentricity: Option<f64>,
    /// The elongation, px: the median over the shape voters of each star's long-axis FWHM less its short-axis FWHM, the
    /// geometric FWHM before the pixel's box, in image pixels. It is read from the same paired axes, the same shape
    /// voters and the same plain median (never weighted, as the eccentricity's) as [`Self::eccentricity`], and the short
    /// axis is debiased by the star's own debiased eccentricity (b = a·√(1 − e²)), so a round star reads 0 exactly where
    /// its eccentricity does. `None` exactly where `eccentricity` is `None`.
    pub elongation_px: Option<f64>,
    /// The shape voters, and how many of them took the covariance's σ_d (Task 7s).
    pub shape_n: usize,
    pub shape_cov: usize,
    /// The median half-flux radius, aperture SNR and flux, and the median peak, of the voters (Task 7v). Each is `None`
    /// where no voter has a finite value (and always on a frame that is not measured): a figure that cannot be computed
    /// is not measured, never `0` (controller ruling 2026-12-13, task 7y; the record writes `0` there, the port does not).
    pub hfr_median: Option<f64>,
    pub snr_median: Option<f64>,
    pub flux_median: Option<f64>,
    pub peak_median: Option<f64>,
    /// `snr_weight` = (median flux)² / (noise² · background) and `psf_signal` = median peak / noise, in the plane's
    /// working units throughout (Task 7v); `None` where the flux or peak is absent or the noise or background is not
    /// a positive number: a measured frame whose noise or sky median is 0 or negative (a calibrated light with its sky
    /// subtracted) carries `None`, where the record's `finite_or_zero` wrote `0`. A value that cannot be computed is "not
    /// measured", and a `0` would read as the worst frame and weigh it out silently (controller ruling 2026-12-13, task
    /// 7y; spec §5.2). A host must treat `None` here as not measured (Tasks 11a, 18, 19).
    pub snr_weight: Option<f64>,
    pub psf_signal: Option<f64>,
    /// How many of the plane's seeds the detection flagged extended, and their share of all its seeds (a verdict
    /// signal, not a vote rule).
    pub extended_seeds: usize,
    pub extended_share: f64,
    /// The trail evidence |⟨χ⟩| over the shape voters and the voters it read (`None` under 3); the lone axis ratio
    /// over the 200 seeds of highest pre-fit SNR, one satellite's line set aside, and the seeds it read (Task 7v). Both
    /// are read whether or not the frame is measured.
    pub chi: Option<f64>,
    pub chi_n: usize,
    pub top_axis: Option<f64>,
    pub top_n: usize,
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
