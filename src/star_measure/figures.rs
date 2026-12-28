//! The frame's figures read from the voters (spec §5.1, "the figures read from the voters"): the half-flux radius, the
//! aperture SNR, the flux and the peak, each the D-weighted median over the kept voters, and from the last two the
//! frame's `snr_weight` and `psf_signal`.
//!
//! **No second fit.** Each voter's quantity is the production step's own, run on the one path's fit: the fit is handed
//! to [`fit::correct_at_ring`] (the call LN's pair-common arm uses), which reads every kept fit's ring sky B_i and σ_i,
//! its aperture SNR ([`super::photometry::star_snr`]) at the frame's gain, the plane's aperture correction `c` and the
//! star's flux (`signal`: the model's flux inside the FWTM ellipse times `c`) and half-flux radius
//! ([`super::photometry::hfr`]). The ring sky masks the 3 F disc of every detected seed. The peak is the fitted
//! amplitude.
//!
//! **One gain.** The star SNR's shot term reads the gain the fits used ([`super::PlaneMeasurement::gain`]; on a mosaic
//! the green phase's), whether the header gave one or the cell estimate did.
//!
//! **One noise.** The star SNR reads the plane's noise correlation and shot spreading as the fits' own SNR does
//! ([`super::PlaneMeasurement::rho`], [`super::PlaneMeasurement::shot_spread`]).
//!
//! **One unit system.** `snr_weight` = (median flux)² / (noise² · background) reads flux, noise and background in the
//! plane's working units; the sky median is the native plane's, so it is scaled by the domain's working scale first.
//!
//! **The voters** are the accepted fits carrying the VOTER bit, extended seeds included (R6 is reverted), never those
//! the released `in_statistic()` selects. Every figure is the weighted median ([`super::limit::weighted_median`]) over
//! the voters' finite values; with every weight 1 it is the plain median bit for bit. A figure with no finite value is
//! absent.
//!
//! # References
//!
//! - Howell, S. B. (1989). Two-dimensional aperture photometry: signal-to-noise ratio of point-source observations and
//!   optimal data-extraction techniques. *Publications of the Astronomical Society of the Pacific*, 101, 616. (The
//!   star SNR.)
//! - Casertano, S., et al. (2000). WFPC2 Observations of the Hubble Deep Field South. *The Astronomical Journal*, 120,
//!   2747. (The noise of an aperture over correlated pixels.)
//! - Horvitz, D. G., & Thompson, D. J. (1952). A generalization of sampling without replacement from a finite
//!   universe. *Journal of the American Statistical Association*, 47, 663; Kuk, A. Y. C. (1988). Estimation of
//!   distribution functions and medians under sampling with unequal probabilities. *Biometrika*, 75, 97. (The weighted
//!   medians over the voters.)

use std::sync::Arc;

use super::diagnostics::RefusalCounts;
use super::domain::{Domain, ADU_SCALE};
use super::fit::{self, Correction, FitOutcome};
use super::frame::FrameAggregates;
use super::limit::weighted_median;
use super::photometry::{model_correction, model_flux_in_fwtm};
use super::plane::{Inputs, SeedOutcome};
use super::{fwtm_from_alpha, PixelNoise, SaturationPlane, StarFit, StarFlags};

/// The Moffat's limit a Gaussian-limit star carries as its β in the production steps (the record's `GAUSS_BETA`): its model
/// flux is then the Gaussian's.
const GAUSS_BETA: f64 = 1e4;

/// The medians of the voters' per-star quantities.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub(crate) struct VoterFigures {
    /// The half-flux radius, px.
    pub hfr: Option<f64>,
    /// The aperture SNR.
    pub snr: Option<f64>,
    /// The flux (`signal`), working units.
    pub flux: Option<f64>,
    /// The peak (the fitted amplitude), working units.
    pub peak: Option<f64>,
}

/// The plane's aperture correction `c` as the voter figures' pass measured it (the same call and the same `c` the flux
/// figure carries): the three numbers of the released measurement's `aperture_*` and,
/// for a mosaic's green sites, the reported one.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub(crate) struct Aperture {
    /// `c`, applied to every voter's flux; `None` at floor (fewer than 5 qualifying stars: the voters carry the profiles'
    /// own, [`model_correction`]), on a mosaic
    /// (its `c` is reported, never applied) and when the frame is not measured (no pass ran).
    pub correction: Option<f64>,
    /// The qualifying stars `c` is the median over (5 to 64); `Some` exactly when `correction` is.
    pub stars: Option<usize>,
    /// The standard error of `c`; `Some` exactly when `correction` is.
    pub se: Option<f64>,
    /// A mosaic's `c` measured on its green sites, reported and not applied; `None` off a mosaic and under 5 qualifiers.
    pub reported_correction: Option<f64>,
    /// The stars the reported `c` is over (the qualifier count, 1 to 4, when it is `None`); 0 off a mosaic.
    pub reported_stars: usize,
    /// The standard error of the reported `c`.
    pub reported_se: Option<f64>,
}

/// The voters after production's post-fit steps, and the aperture correction those steps measured.
pub(crate) struct Corrected {
    pub voters: Vec<StarFit>,
    pub aperture: Aperture,
    /// Every accepted fit after the same steps, with its index in the seed list (the voters are among them): what
    /// [`keep_ring_fields`] writes back onto the list.
    pub accepted: Vec<(usize, StarFit)>,
}

/// What the figures read besides the plane's inputs.
pub(crate) struct Context<'a> {
    /// The plane's saturation test (the aperture correction's qualifiers read it).
    pub sat: &'a SaturationPlane,
    /// The detection's field width, px: the fits' ring width when the frame has no statistic yet.
    pub field_fwhm: f64,
    /// A mosaic's green sites: `c` is measured on the masked growth and reported, never applied.
    pub report_aperture: bool,
    /// The factor from the native plane's units (the sky median's) to the working units.
    pub working_scale: f64,
    /// The plane's stated pixel noise (the aperture SNR reads the matched filter's noise correlation unless `White`).
    pub pixel_noise: PixelNoise,
    /// The share of the plane's pixels that are CFA sites of its own colour; `None` = every pixel is a site.
    pub cfa_site_share: Option<f64>,
    /// Run the plane's ring census ([`MeasureOptions::ring_census`]).
    pub ring_census: bool,
}

/// The factor from a domain's native units to its working units.
pub(crate) fn working_scale(d: &Domain) -> f64 {
    match d {
        Domain::Calibrated { .. } => ADU_SCALE as f64,
        Domain::RawAdu { .. } => 1.0,
    }
}

/// The weighted median of the finite `(value, weight)` pairs; `None` when none is finite.
fn wmed(v: Vec<(f64, f64)>) -> Option<f64> {
    let mut v: Vec<(f64, f64)> = v.into_iter().filter(|p| p.0.is_finite()).collect();
    weighted_median(&mut v)
}

/// The four medians over `kept` (the voters after their ring sky, SNR, `c` and HFR were read), each weighted by the
/// voter's weight under the star limit.
pub(crate) fn voter_figures(kept: &[&StarFit]) -> VoterFigures {
    let pick = |f: fn(&StarFit) -> f64| wmed(kept.iter().map(|s| (f(s), s.weight)).collect());
    VoterFigures { hfr: pick(|s| s.hfr), snr: pick(|s| s.snr), flux: pick(|s| s.signal), peak: pick(|s| s.amplitude) }
}

/// `snr_weight` = flux² / (noise² · background), all in working units; `None` when the noise or the background is not a
/// positive number or the flux is not finite.
pub(crate) fn snr_weight(flux: f64, noise: f64, background: f64) -> Option<f64> {
    let ok = flux.is_finite() && noise.is_finite() && noise > 0.0 && background.is_finite() && background > 0.0;
    ok.then(|| flux * flux / (noise * noise * background))
}

/// `psf_signal` = peak / noise; `None` when the noise is not a positive number or the peak is not finite.
pub(crate) fn psf_signal(peak: f64, noise: f64) -> Option<f64> {
    (peak.is_finite() && noise.is_finite() && noise > 0.0).then(|| peak / noise)
}

/// The one path's fit as a production fit before its ring, SNR, `c`, signal and HFR are read: centre, background,
/// amplitude, the two widths, angle, β and `peak5` are the fit's own; a Gaussian-limit star takes β [`GAUSS_BETA`], the Moffat's
/// limit, so its model flux is the Gaussian's; the FWTMs follow from the widths and β. `theta` is the angle as the solver
/// left it ([`SeedOutcome::theta_solved`]), not [`StarFit::theta`] folded: the record's `to_fit` takes the unfolded one.
pub(crate) fn production_fit(f: &StarFit, theta: f64) -> StarFit {
    let beta = if f.beta.is_finite() { f.beta } else { GAUSS_BETA };
    let per_alpha = 2.0 * (2f64.powf(1.0 / beta) - 1.0).sqrt();
    let (ax, ay) = (f.fwhm_x / per_alpha, f.fwhm_y / per_alpha);
    let (fwtm_x, fwtm_y) = (fwtm_from_alpha(ax, beta), fwtm_from_alpha(ay, beta));
    let mut flags = StarFlags::default();
    for bit in [StarFlags::SATURATED, StarFlags::BETA_AT_CAP, StarFlags::EXTENDED] {
        if f.flags.contains(bit) {
            flags |= bit;
        }
    }
    let mut g = StarFit {
        x: f.x,
        y: f.y,
        background: f.background,
        amplitude: f.amplitude,
        fwhm_x: f.fwhm_x,
        fwhm_y: f.fwhm_y,
        fwtm_x,
        fwtm_y,
        theta,
        beta,
        residual: f64::NAN,
        signal: 0.0,
        area: std::f64::consts::PI * 0.25 * fwtm_x * fwtm_y,
        peak5: f.peak5,
        sky_ring: f64::NAN,
        sky_ring_sigma: f64::NAN,
        sky_ring_n: 0,
        ap: [f64::NAN; crate::star_measure::photometry::DISC_STEPS],
        snr: f64::NAN,
        hfr: f64::NAN,
        flags,
        fwhm_eff: None,
        pre_snr: None,
        sigma_d: None,
        weight: f.weight,
    };
    g.signal = model_flux_in_fwtm(&g);
    g
}

/// A [`FitOutcome`] holding `fits` (the one path's fits as production fits, [`production_fit`]) of the seeds `fit_seeds`,
/// out of `seeds` handed in, with no ring, no correction and no verdict yet: what [`fit::correct_at_ring`] reads and
/// completes. `field_fwhm` is the width its aperture correction's radius scales with.
pub(crate) fn blank_outcome(fits: Vec<StarFit>, fit_seeds: Vec<usize>, seeds: usize, field_fwhm: f64) -> FitOutcome {
    FitOutcome {
        fits,
        seeds,
        refused: RefusalCounts::default(),
        field_fwhm,
        aperture_correction: None,
        aperture_stars: 0,
        aperture_se: None,
        aperture_screens: Default::default(),
        reported_aperture: Default::default(),
        ring_sky_missing: 0,
        fit_seeds,
        ring_fwhm: None,
    }
}

/// The plane's voters after production's post-fit steps ([`fit::correct_at_ring`]): each carries its ring sky, aperture
/// SNR at the frame's gain, `signal` and HFR, and its weight under the star limit; in list order. `None` when the ring
/// pass changed the fit count (logged).
pub(crate) fn corrected_voters(
    inp: &Inputs,
    ctx: &Context,
    stars: &[SeedOutcome],
    pool: Option<&Arc<rayon::ThreadPool>>,
) -> Option<Corrected> {
    // the kept fits: the accepted ones, in seed order
    let idx: Vec<usize> = (0..stars.len()).filter(|&si| stars[si].accepted()).collect();
    let mut outcome = blank_outcome(
        idx.iter().map(|&si| production_fit(&stars[si].fit, stars[si].theta_solved)).collect(),
        idx.clone(),
        inp.seeds.len(),
        ctx.field_fwhm,
    );
    // the gain the fits used, whether the header gave it or an estimate did; `None` = no photon term
    let gain = (inp.gain.is_finite() && inp.gain > 0.0).then_some(inp.gain);
    let correction = Correction {
        saturation: Some(ctx.sat),
        gain,
        noise: inp.snr_noise,
        report_aperture: ctx.report_aperture,
        ..Default::default()
    };
    fit::correct_at_ring(inp.data, inp.mask, inp.w, inp.h, inp.seeds, &mut outcome, &correction, pool);
    if outcome.fits.len() != idx.len() {
        tracing::error!(fits = outcome.fits.len(), expected = idx.len(), "voter figures: the ring pass changed the fit count");
        return None;
    }
    let c = outcome.aperture_correction;
    let aperture = Aperture {
        correction: c,
        stars: c.map(|_| outcome.aperture_stars),
        se: c.and(outcome.aperture_se),
        reported_correction: outcome.reported_aperture.correction,
        reported_stars: outcome.reported_aperture.stars,
        reported_se: outcome.reported_aperture.se,
    };
    // the voters' flux is the whole star's on every plane whose fits carry a correction, measured or not: where too few
    // stars qualified it is the profiles' own. The list keeps `signal` without one ([`StarFit::signal`])
    let stated = match (ctx.report_aperture, c) {
        (false, None) => model_correction(&outcome.fits, outcome.ring_fwhm),
        _ => None,
    };
    let accepted: Vec<(usize, StarFit)> = idx.into_iter().zip(outcome.fits).collect();
    let voters = accepted
        .iter()
        .filter(|(si, _)| stars[*si].voter())
        .map(|(_, f)| StarFit { signal: f.signal * stated.unwrap_or(1.0), ..*f })
        .collect();
    Some(Corrected { voters, aperture, accepted })
}

/// What [`fill`] hands back: the aperture correction the pass measured and, when the ring pass ran, every accepted fit it
/// corrected (with its seed index).
pub(crate) struct Filled {
    pub aperture: Aperture,
    pub accepted: Option<Vec<(usize, StarFit)>>,
}

/// Write onto each accepted fit of the list the fields the ring pass fills and the one path's fit leaves blank: `signal`
/// (the model's flux inside the FWTM ellipse times the applied `c`), `area`, the ring sky `sky_ring`, `sky_ring_sigma`,
/// `sky_ring_n`, the disc sums `ap` and the half-flux radius `hfr`. Nothing else of a fit moves (`snr`, `amplitude`,
/// `fwhm_eff`, `pre_snr`, `sigma_d`, `weight`, the flags and every contract column stay the fit's own), and no pixel is
/// read: the values are the ones [`corrected_voters`] computed for the voter figures.
///
/// `ring` is `None` where no ring pass ran (a plane under [`super::MIN_VOTERS`] voters, or a pass that changed the fit
/// count): each accepted fit then gets the uncorrected `signal` (the model flux in its FWTM, no `c`) and its `area`, and
/// the ring fields stay as the one path left them (NaN, 0: not measured). A refused or unfitted seed is never touched.
pub(crate) fn keep_ring_fields(stars: &mut [SeedOutcome], ring: Option<Vec<(usize, StarFit)>>) {
    match ring {
        Some(kept) => {
            for (si, g) in kept {
                let f = &mut stars[si].fit;
                f.signal = g.signal;
                f.area = g.area;
                f.sky_ring = g.sky_ring;
                f.sky_ring_sigma = g.sky_ring_sigma;
                f.sky_ring_n = g.sky_ring_n;
                f.ap = g.ap;
                f.hfr = g.hfr;
            }
        }
        None => {
            for s in stars.iter_mut().filter(|s| s.accepted()) {
                let g = production_fit(&s.fit, s.theta_solved);
                s.fit.signal = g.signal;
                s.fit.area = g.area;
            }
        }
    }
}

/// Fill `frame`'s voter figures from the plane's star list. Nothing is read of a frame that is not measured (under
/// [`super::MIN_VOTERS`] voters: its aperture is the default, `None`). `sky_median` is the plane's sky median in its native
/// units. Returns the aperture correction the pass measured and the corrected fits ([`Filled`]).
pub(crate) fn fill(
    frame: &mut FrameAggregates,
    inp: &Inputs,
    ctx: &Context,
    stars: &[SeedOutcome],
    sky_median: f64,
    pool: Option<&Arc<rayon::ThreadPool>>,
) -> Filled {
    if !frame.measured() {
        return Filled { aperture: Aperture::default(), accepted: None };
    }
    let Some(Corrected { voters, aperture, accepted }) = corrected_voters(inp, ctx, stars, pool) else {
        return Filled { aperture: Aperture::default(), accepted: None };
    };
    let v = voter_figures(&voters.iter().collect::<Vec<_>>());
    frame.hfr_median = v.hfr;
    frame.snr_median = v.snr;
    frame.flux_median = v.flux;
    frame.peak_median = v.peak;
    let noise = inp.noise.sigma;
    let background = sky_median * ctx.working_scale;
    frame.snr_weight = v.flux.and_then(|fl| snr_weight(fl, noise, background));
    frame.psf_signal = v.peak.and_then(|p| psf_signal(p, noise));
    Filled { aperture, accepted: Some(accepted) }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn voter_medians_are_d_weighted() {
        // twelve voters at HFR 1..12, two of the rest at weight 3: as three copies each
        let mut v: Vec<StarFit> = (1..=12)
            .map(|k| {
                let mut f = StarFit::test_at(0.0, 0.0, 1.0);
                f.hfr = k as f64;
                f.snr = 10.0 * k as f64;
                f.signal = 100.0 * k as f64;
                f.amplitude = 5.0 * k as f64;
                f
            })
            .collect();
        v[1].weight = 3.0; // hfr 2
        v[10].weight = 3.0; // hfr 11
        let w = voter_figures(&v.iter().collect::<Vec<_>>());
        let mut copies: Vec<StarFit> = Vec::new();
        for f in &v {
            for _ in 0..f.weight as usize {
                let mut c = *f;
                c.weight = 1.0;
                copies.push(c);
            }
        }
        let c = voter_figures(&copies.iter().collect::<Vec<_>>());
        assert_eq!(w, c);
        // 16 copies: 1,2,2,2,3,..,10,11,11,11,12; the median is the mean of the 8th and 9th, (6 + 7) / 2
        assert_eq!(w.hfr, Some(6.5));
        // a heavy weight moves the median to its own value
        let mut u = v.clone();
        for f in &mut u {
            f.weight = 1.0;
        }
        u[0].weight = 20.0; // hfr 1 carries the weight
        assert_eq!(voter_figures(&u.iter().collect::<Vec<_>>()).hfr, Some(1.0));
        // all weights 1: the plain median bit for bit
        for f in &mut u {
            f.weight = 1.0;
        }
        let p = voter_figures(&u.iter().collect::<Vec<_>>());
        assert_eq!((p.hfr, p.snr, p.flux, p.peak), (Some(6.5), Some(65.0), Some(650.0), Some(32.5)));
    }

    #[test]
    fn non_finite_values_are_skipped_and_an_empty_figure_is_absent() {
        let mut v: Vec<StarFit> = (1..=5)
            .map(|k| {
                let mut f = StarFit::test_at(0.0, 0.0, 1.0);
                f.hfr = k as f64;
                f.snr = f64::NAN;
                f
            })
            .collect();
        v[0].hfr = f64::NAN;
        let f = voter_figures(&v.iter().collect::<Vec<_>>());
        assert_eq!(f.hfr, Some(3.5)); // 2, 3, 4, 5
        assert_eq!(f.snr, None);
        assert_eq!(voter_figures(&[]), VoterFigures::default());
    }

    #[test]
    fn snr_weight_and_psf_signal_need_a_positive_noise_and_background() {
        assert_eq!(snr_weight(10.0, 2.0, 5.0), Some(5.0));
        assert_eq!(snr_weight(10.0, 0.0, 5.0), None);
        assert_eq!(snr_weight(10.0, -2.0, 5.0), None);
        assert_eq!(snr_weight(10.0, 2.0, -5.0), None);
        assert_eq!(snr_weight(10.0, 2.0, 0.0), None);
        assert_eq!(snr_weight(f64::NAN, 2.0, 5.0), None);
        assert_eq!(psf_signal(10.0, 4.0), Some(2.5));
        assert_eq!(psf_signal(10.0, 0.0), None);
        assert_eq!(psf_signal(10.0, -4.0), None);
    }
}
