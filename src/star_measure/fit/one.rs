//! One star's fit of record (starloom #5, OY1 / OY2 / E4; spec §4.4 and §4.5).
//!
//! [`fit_one`] fits one seed with one elliptical Moffat, β free in [1.5, 10], on a window that follows the star
//! ([`super::window`]): noise-weighted pixels, a clip at 6 σ on the start model, the loose solve, one clip round at
//! 3.5 σ, and a tight polish with every pixel integrated for a fit that can vote. A fit whose width needs more than
//! its window holds is refit once in a grown window, again while the width sits outside it, as long as its aperture
//! SNR is 5 or more. A fit at β = 10 that could vote is refit as a Gaussian, the Moffat's β → ∞ limit (Trujillo et al.
//! 2001), and votes only if its reduced Pearson χ² is within 3σ, its Δχ² against the Moffat at the bound is at least
//! 2.706 (the 50:50 mixture of a boundary test, Chernoff 1954; Self & Liang 1987) and its aperture SNR is at least 37.
//! When the Gaussian's width grows the window after the switch, the Moffat at the bound is refit in the grown window,
//! so its Δχ² is measured on the pixels and the noise the Gaussian was solved with.
//!
//! A fit is refused for exactly one reason, in the record's order (spec §4.5): NoConverge, Amp, NarrowerThanPixel,
//! Line, CentreAtRim, CentreMoved, Runaway, Quality, Clipped, SkyNotFlat, Blend. Two come earlier, from the window
//! (NoFlux, Border) and TooFewPixels from its pixels; WideFaint and Border / Runaway come from the growing. An
//! accepted fit votes when its aperture SNR over `r = max(1.5 × FWHM_geo, 3)` px (Howell 1989) is at least ν₀ = 20 and
//! none of [`NoVote`] holds. The SNR's shot term reads the gain the caller passes: the frame's gain of record, the one
//! the fit's own weights read. The same SNR (the vote, and the thresholds above) reads the plane's noise correlation
//! `κ` inside its aperture and the debayer's shot spreading ([`ApertureNoise`]; `κ` 1 and no spreading on a white
//! plane).
//!
//! The record's switches are constants here (spec Appendix A); there is no method choice at run time. Extended seeds
//! vote like any other (R6 is reverted, spec §4.5).
//!
//! # References
//!
//! - Moffat, A. F. J. (1969). A Theoretical Investigation of Focal Stellar Images in the Photographic Emulsion and
//!   Application to Photographic Photometry. *Astronomy and Astrophysics*, 3, 455. (No DOI.)
//! - Howell, S. B. (1989). Two-dimensional aperture photometry: signal-to-noise ratio of point-source observations and
//!   optimal data-extraction techniques. *Publications of the Astronomical Society of the Pacific*, 101, 616.
//!   doi:10.1086/132477
//! - Casertano, S., et al. (2000). WFPC2 Observations of the Hubble Deep Field South. *The Astronomical Journal*, 120,
//!   2747. (The noise of an aperture over correlated pixels.)
//! - Holland, P. W., & Welsch, R. E. (1977). Robust regression using iteratively reweighted least-squares.
//!   *Communications in Statistics - Theory and Methods*, 6, 813. doi:10.1080/03610927708827533
//! - Anderson, J., & King, I. R. (2000). Toward High-Precision Astrometry with WFPC2. I. Deriving an Accurate
//!   Point-Spread Function. *Publications of the Astronomical Society of the Pacific*, 112, 1360.
//!   doi:10.1086/316632 (the effective width of a voter).
//! - Trujillo, I., Aguerri, J. A. L., Cepa, J., & Gutiérrez, C. M. (2001). The effects of seeing on Sérsic profiles -
//!   II. The Moffat PSF. *Monthly Notices of the Royal Astronomical Society*, 328, 977.
//!   doi:10.1046/j.1365-8711.2001.04937.x
//! - Chernoff, H. (1954). On the Distribution of the Likelihood Ratio. *The Annals of Mathematical Statistics*, 25,
//!   573. doi:10.1214/aoms/1177728725
//! - Self, S. G., & Liang, K.-Y. (1987). Asymptotic Properties of Maximum Likelihood Estimators and Likelihood Ratio
//!   Tests Under Nonstandard Conditions. *Journal of the American Statistical Association*, 82, 605.
//!   doi:10.1080/01621459.1987.10478472
//! - Wilks, S. S. (1938). The Large-Sample Distribution of the Likelihood Ratio for Testing Composite Hypotheses.
//!   *The Annals of Mathematical Statistics*, 9, 60. doi:10.1214/aoms/1177732360
//! - Rice, S. O. (1944-45). Mathematical Analysis of Random Noise. *Bell System Technical Journal*, 23, 282 and 24, 46.
//!   (σ_d, the noise of the ellipticity a voter carries, is what the shape figures' Rice debiasing reads.)
//! - Refregier, A., Kacprzak, T., Amara, A., Bridle, S., & Rowe, B. (2012). Noise bias in weak lensing shape
//!   measurements. *Monthly Notices of the Royal Astronomical Society*, 425, 1951. (The noise bias of an ellipticity
//!   estimated from a fit, and so the use of σ_d.)
//! - Stetson, P. B. (1990). On the growth-curve method for calibrating stellar photometry with CCDs. *Publications of
//!   the Astronomical Society of the Pacific*, 102, 932. doi:10.1086/132719 (the window's half-flux radius).

use super::eff::eff_fwhm_at;
use super::lm::{cholesky_solve, lm, lm_with, normal_at, BoundExit, Conv, Kind};
use super::samples::Samples;
use super::window::{brighter_nb, median, nb_masked, RingScratch, SeedGrid, Window, WindowStatus, HALF_MAX};
use super::{canonical_theta, present, Seed, StarFit, StarFlags};
use crate::star_measure::diagnostics::RefusalReason;
use crate::star_measure::domain::NoiseModel;
use crate::star_measure::photometry::{aperture_kappa, ApertureNoise};

/// ν₀: an accepted fit votes from this aperture SNR.
pub(crate) const NU0: f64 = 20.0;
/// The bounds of β (spec Appendix A); the solve works in `ln β`.
const BETA_LO: f64 = 1.5;
const BETA_HI: f64 = 10.0;
fn ln_beta_lo() -> f64 {
    BETA_LO.ln()
}
fn ln_beta_hi() -> f64 {
    BETA_HI.ln()
}
/// The first clip, on the start model: `pre_clip`.
const PRE_CLIP: f64 = 6.0;
/// The clip round: `clip_t`, with the model-error floors of the record.
const CLIP_T: f64 = 3.5;
const CLIP_FLOOR: f64 = 0.03;
const Q_FLOOR: f64 = 0.03;
const SKY_FLOOR: f64 = 0.03;
const PEAK_FLOOR: f64 = 0.10;
/// The clip rounds after the first (clipped) stage.
const CLIP_ROUNDS: usize = 1;
/// A minor axis under this is narrower than a pixel.
const NARROW_MIN: f64 = 0.6;
/// The lower bound of a width in the solve (an exit there ends it; the acceptance bound is [`NARROW_MIN`]).
const WIDTH_LO: f64 = 0.5;
/// The upper bound of a width, as a share of the window's half-size.
const FIT_BOUND: f64 = 0.5;
/// A minor / major axis ratio under this is a line.
pub(crate) const LINE_RATIO: f64 = 0.3;
/// The seed's floor on the half-maximum ellipse's axes, px: `2 × centre_floor`.
const CENTRE_FLOOR: f64 = 1.0;
/// A window grown for a fit reaches `GROW` × its major FWHM (at least `GROW_BOUND` × the window, at most the half cap).
const GROW: f64 = 3.0;
const GROW_BOUND: f64 = 1.5;
/// A window grown a second time needs this aperture SNR (`grow_snr`; the first growth has no gate).
const GROW_SNR: f64 = 5.0;
/// The tight polish is for a fit with this aperture SNR (or one within `2 × NARROW_MIN` of the narrow test).
const POLISH_SNR: f64 = 20.0;
// Every voter is polished: a fit below `POLISH_SNR` has an aperture SNR under ν₀ and is `Faint`, so the matrix σ_d reads
// is the polish's, as the record's recomputation at the end (`voter_sigma`) is. Nothing reweights the samples after the
// polish, so the matrix is formed once, for a voter, from the final model at `par` (`lm::normal_at`), not after every
// solve.
const _: () = assert!(POLISH_SNR <= NU0);
/// The Gaussian limit: the reduced Pearson χ² must be within this many σ (`bhi_gauss`), Δχ² at least `GLIM_LRT`, the
/// fit's SNR at least `GLIM_SNR`.
const BHI_GAUSS: f64 = 3.0;
const GLIM_LRT: f64 = 2.706;
const GLIM_SNR: f64 = 37.0;
/// The outer ring's scatter limit, in expected σ; its slope limit.
const SKY_SCAT: f64 = 1.3;
const SKY_SLOPE: f64 = 1.5;
/// The reduced χ² (with the model-error floor) above which a fit is refused `Quality`.
const QUALITY_CHI2_MAX: f64 = 3.0;
/// Fewest pixels of a fit, and of its ring.
const MIN_PIXELS: usize = 24;
const MIN_RING: usize = 8;
/// FWHM over the half-flux radius of a circular Moffat at the start β 3 (Moffat 1969: `2 sqrt((2^(1/3) − 1) /
/// (2^(1/2) − 1))`).
const FWHM_PER_RHALF_B3: f64 = 1.584_3;
const LN2: f64 = std::f64::consts::LN_2;

/// The box of the solution `[b, A, x, y, Fx, Fy, θ, ln β]` in a window of half-size `hw`: the acceptance limits. The angle
/// has none: it is periodic, and a solve held at a bound of it keeps the widths of the wrong axis.
fn bounds(hw: f64) -> ([f64; 8], [f64; 8]) {
    let free = f64::INFINITY;
    (
        [-free, 1e-12, -(hw - 1.0), -(hw - 1.0), WIDTH_LO, WIDTH_LO, -free, ln_beta_lo()],
        [free, free, hw - 1.0, hw - 1.0, FIT_BOUND * hw, FIT_BOUND * hw, free, ln_beta_hi()],
    )
}

/// Why an accepted fit does not vote (the first that holds, in this order).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum NoVote {
    /// A pixel of its window is at or above the saturation level.
    Saturated,
    /// Its aperture SNR is under ν₀.
    Faint,
    /// Its β was held at 4 by a growth that began with β at the upper bound (a saturated window holds β at 4 too, but
    /// its vote is withheld as `Saturated`).
    BetaFixed,
    /// The Gaussian limit's reduced Pearson χ² is beyond 3σ.
    GaussianRefused,
    /// The Gaussian limit's Δχ² against the Moffat at the bound is under 2.706 (or has no Moffat to compare).
    GaussianWeak,
    /// β sits at its upper bound.
    BetaAtUpperBound,
}

/// What one seed's fit came to.
#[derive(Debug, Clone)]
pub(crate) struct StarOutcome {
    /// The refusal, `None` for an accepted fit.
    pub(crate) reason: Option<RefusalReason>,
    /// The fit as it ended: whole for an accepted fit (`flags` carry SATURATED, BETA_AT_CAP, GAUSSIAN, VOTER; `snr` is
    /// the aperture SNR; `fwhm_eff` and `sigma_d` are set for a voter, `None` elsewhere); for a refused one what is
    /// known, NaN elsewhere.
    pub(crate) fit: StarFit,
    /// Why an accepted fit does not vote.
    pub(crate) no_vote: Option<NoVote>,
    /// The solution `[b, A, x, y, Fx, Fy, θ, ln β]` (the widths unsorted, x and y offsets from the seed's pixel).
    pub(crate) par: [f64; 8],
    pub(crate) kind: Kind,
    /// The window's half-size at the end, px.
    pub(crate) half: usize,
    pub(crate) n_pix: usize,
    pub(crate) n_clipped: usize,
    pub(crate) iters: usize,
    pub(crate) evals: usize,
    /// The reduced χ² against the noise with the model-error floor (the quality test's).
    pub(crate) chi2: f64,
    /// The reduced Pearson χ² against the noise alone; set for the Gaussian limit.
    pub(crate) chi2_pearson: f64,
    /// χ² of the Moffat at the bound minus χ² of the Gaussian, on the same pixels; set for the Gaussian limit (NaN only
    /// when the Moffat refit in a window grown after the switch did not settle).
    pub(crate) dchi2: f64,
    /// The aperture sums of the vote's SNR: the model's flux above the sky, the pixels in the aperture, the ring's.
    pub(crate) ap_flux: f64,
    pub(crate) ap_pixels: usize,
    pub(crate) ring_pixels: usize,
}

impl StarOutcome {
    pub(crate) fn blank() -> StarOutcome {
        let fit = StarFit {
            x: f64::NAN,
            y: f64::NAN,
            background: f64::NAN,
            amplitude: f64::NAN,
            fwhm_x: f64::NAN,
            fwhm_y: f64::NAN,
            fwtm_x: f64::NAN,
            fwtm_y: f64::NAN,
            theta: f64::NAN,
            beta: f64::NAN,
            residual: f64::NAN,
            signal: 0.0,
            area: 0.0,
            peak5: f64::NAN,
            sky_ring: f64::NAN,
            sky_ring_sigma: f64::NAN,
            sky_ring_n: 0,
            snr: f64::NAN,
            ap: [f64::NAN; crate::star_measure::photometry::DISC_STEPS],
            hfr: f64::NAN,
            flags: StarFlags::default(),
            fwhm_eff: None,
            pre_snr: None,
            sigma_d: None,
            weight: 1.0,
        };
        StarOutcome {
            reason: None,
            fit,
            no_vote: None,
            par: [f64::NAN; 8],
            kind: Kind::MoffatFree,
            half: 0,
            n_pix: 0,
            n_clipped: 0,
            iters: 0,
            evals: 0,
            chi2: f64::NAN,
            chi2_pearson: f64::NAN,
            dchi2: f64::NAN,
            ap_flux: f64::NAN,
            ap_pixels: 0,
            ring_pixels: 0,
        }
    }

    /// The detection flagged the seed extended. No vote rule reads the flag (spec §4.5, R6 is reverted): the fit's vote
    /// is the ordinary rule's, whatever the flag says. Other readers do: `c`'s qualifiers and the ring width leave an
    /// extended fit out (photometry.rs, as the record does), and on the released path so do
    /// [`StarFlags::in_statistic`] and [`StarFlags::in_common_set`].
    pub(crate) fn mark_extended(&mut self) {
        self.fit.flags |= StarFlags::EXTENDED;
    }

    fn refuse(mut self, r: RefusalReason) -> StarOutcome {
        self.reason = Some(r);
        self
    }
}

/// Weights from the model, and the clip: a pixel more than `clip_t` of its σ (with the model-error floors) from the
/// model is left out. Every pixel is judged anew, one an earlier round left out included.
#[allow(clippy::too_many_arguments)]
fn reweight(s: &mut Samples, model: &[f64], bg: f64, sig2: f64, gain: f64, clip_t: f64, pf2: f64) -> Vec<bool> {
    let mut clip = vec![false; s.len()];
    for j in 0..s.len() {
        let m = model[j];
        let x = (m - bg).max(0.0);
        let sg = (sig2 + x / gain).sqrt();
        let sc = (sig2 + x / gain + (CLIP_FLOOR * x).powi(2) + pf2).sqrt();
        let c = (s.d[j] - m).abs() > clip_t * sc;
        clip[j] = c;
        s.w[j] = if c { 0.0 } else { 1.0 / sg };
    }
    clip
}

/// The model's flux above the sky inside the vote's aperture, `r = max(1.5 × FWHM_geo, 3)` px about the fitted centre,
/// the pixels in it, and their `kappa` on the plane's noise correlation (1 without one).
fn aperture(s: &Samples, model: &[f64], par: &[f64; 8], noise: &ApertureNoise) -> (f64, usize, f64) {
    let fg = (par[4] * par[5]).max(0.0).sqrt();
    let ra = (1.5 * fg).max(3.0);
    let (mut flux, mut n) = (0.0, 0usize);
    // filled only for a correlated plane: an empty `Vec` does not allocate
    let mut pix: Vec<(i64, i64)> = Vec::new();
    for j in 0..s.len() {
        let (dx, dy) = s.pos[j];
        let (ux, uy) = (dx as f64 - par[2], dy as f64 - par[3]);
        if ux * ux + uy * uy <= ra * ra {
            flux += model[j] - par[0];
            n += 1;
            if noise.rho.is_some() {
                pix.push((i64::from(dx), i64::from(dy)));
            }
        }
    }
    let kappa = noise.rho.as_ref().map_or(1.0, |rho| aperture_kappa(&pix, rho));
    (flux, n, kappa)
}

/// Howell's (1989) aperture SNR from the sums: `S / sqrt(s S / g + κ n σ² (1 + n / n_ring))`, with `κ` the noise
/// correlation inside the aperture (Casertano et al. 2000) and `s` the shot noise's spreading ([`ApertureNoise`]).
fn howell(flux: f64, n_ap: usize, n_ring: usize, sig2: f64, gain: f64, kappa: f64, shot_spread: f64) -> f64 {
    let n = n_ap as f64;
    let var = shot_spread * flux.max(0.0) / gain + kappa * n * sig2 * (1.0 + n / n_ring.max(1) as f64);
    if var > 0.0 {
        flux / var.sqrt()
    } else {
        f64::NAN
    }
}

/// The fit's own aperture SNR at `par` on the samples.
#[allow(clippy::too_many_arguments)]
fn ap_snr(s: &Samples, kind: Kind, par: &[f64; 8], gain: f64, sig2: f64, n_ring: usize, noise: &ApertureNoise) -> f64 {
    let model = s.model(kind, par);
    let (flux, n, kappa) = aperture(s, &model, par, noise);
    howell(flux, n, n_ring, sig2, gain, kappa, noise.shot_spread)
}

/// The profile's β for the effective width and the FWTM: `None` for the Gaussian.
fn beta_of(kind: Kind, par: &[f64; 8]) -> Option<f64> {
    match kind {
        Kind::MoffatFree => Some(par[7].exp()),
        Kind::MoffatFixed(b) => Some(b),
        Kind::Gauss => None,
    }
}

/// The full width at tenth maximum of a profile of FWHM `fwhm` (a Gaussian for `None`).
fn fwtm_of(fwhm: f64, beta: Option<f64>) -> f64 {
    match beta {
        Some(b) => fwhm * ((10f64.powf(1.0 / b) - 1.0) / (2f64.powf(1.0 / b) - 1.0)).sqrt(),
        None => fwhm * (10f64.ln() / LN2).sqrt(),
    }
}

/// A solve that did not settle (the first refusal of the record's order): it ran out of iterations, or a parameter is
/// not finite.
fn unsettled(par: &[f64; 8], converged: bool) -> bool {
    !par.iter().all(|v| v.is_finite()) || !converged
}

/// The five largest values pushed, kept ascending: the fit's `peak5` (spec 2026-10-04 L-12, which LN's peak-SNR cut
/// reads) is their mean. It rides the window's own gather: one comparison per present pixel, no pass of its own. Fewer
/// than five values give NaN (the released path's `top` kept `-inf` slots there, and so averaged to `-inf`); a fit holds
/// at least [`MIN_PIXELS`] pixels, so an accepted fit never sees it.
struct Top5 {
    v: [f64; 5],
    n: usize,
}

impl Top5 {
    fn new() -> Top5 {
        Top5 { v: [f64::NEG_INFINITY; 5], n: 0 }
    }

    fn push(&mut self, x: f64) {
        self.n += 1;
        if x > self.v[0] {
            self.v[0] = x;
            self.v.sort_by(f64::total_cmp);
        }
    }

    fn mean(&self) -> f64 {
        if self.n < 5 {
            return f64::NAN;
        }
        self.v.iter().sum::<f64>() / 5.0
    }
}

/// What the loop learned about the star, which the vote reads.
#[derive(Default)]
struct Notes {
    saturated: bool,
    beta_fixed: bool,
    glim: bool,
}

/// Fits seed `i` (spec §4.4, §4.5): the fit, the refusals and the vote, on the window `win` the caller built once for
/// the seed (`window::window_of`; the caller's screen reads it first). `plane` is the working-unit plane, `noise` its
/// noise, `gain` the frame's gain of record (e⁻ per working ADU; the weights' shot term and the SNR's), `sat_level` the
/// level from which a pixel is left out and flags the star saturated (infinite when the plane has no clipped level), `sc`
/// the caller's per-worker scratch, whose neighbour buffer the fit reuses.
#[allow(clippy::too_many_arguments)]
pub(crate) fn fit_one(
    plane: &[f32],
    mask: Option<&[bool]>,
    w: usize,
    h: usize,
    seeds: &[Seed],
    grid: &SeedGrid,
    i: usize,
    win: &Window,
    noise: &NoiseModel,
    gain: f64,
    sat_level: f64,
    snr_noise: &ApertureNoise,
    sc: &mut RingScratch,
) -> StarOutcome {
    let mut nb = std::mem::take(&mut sc.nb);
    let out = fit_in(plane, mask, w, h, seeds, grid, i, win, noise, gain, sat_level, false, snr_noise, &mut nb);
    sc.nb = nb;
    out
}

/// [`fit_one`] for a star the per-star saturation test flagged (Athenaeum #35, `super::super::sat`): its pixels at or
/// above `level` (its own level: the plateau's, else the local floor, else full scale) are left out, it is flagged
/// SATURATED from the start whether or not a pixel of its window reaches `level`, so β is held at 4 as for any censored
/// fit, and it never votes. Everything else is [`fit_one`]'s.
#[allow(clippy::too_many_arguments)]
pub(crate) fn fit_one_flagged(
    plane: &[f32],
    mask: Option<&[bool]>,
    w: usize,
    h: usize,
    seeds: &[Seed],
    grid: &SeedGrid,
    i: usize,
    win: &Window,
    noise: &NoiseModel,
    gain: f64,
    level: f64,
    snr_noise: &ApertureNoise,
    sc: &mut RingScratch,
) -> StarOutcome {
    let mut nb = std::mem::take(&mut sc.nb);
    let out = fit_in(plane, mask, w, h, seeds, grid, i, win, noise, gain, level, true, snr_noise, &mut nb);
    sc.nb = nb;
    out
}

#[allow(clippy::too_many_arguments)]
fn fit_in(
    plane: &[f32],
    mask: Option<&[bool]>,
    w: usize,
    h: usize,
    seeds: &[Seed],
    grid: &SeedGrid,
    i: usize,
    win: &Window,
    noise: &NoiseModel,
    gain: f64,
    sat_level: f64,
    flagged: bool,
    snr_noise: &ApertureNoise,
    nb: &mut Vec<(f64, f64, f64)>,
) -> StarOutcome {
    let sd = &seeds[i];
    let sigma = noise.sigma;
    let sig2 = sigma * sigma;
    let mut out = StarOutcome::blank();
    out.half = win.half;
    match win.status {
        WindowStatus::NoFlux => return out.refuse(RefusalReason::NoFlux),
        WindowStatus::Border => return out.refuse(RefusalReason::Border),
        WindowStatus::Ok => {}
    }
    let (cx, cy) = (sd.x.round() as i64, sd.y.round() as i64);
    let (off_x, off_y) = (sd.x - cx as f64, sd.y - cy as f64);
    // the sampling scale keeps twice the half-flux radius; the start width is the β 3 Moffat's
    let fwhm0 = (2.0 * win.s_half).clamp(1.5, 40.0);
    let fwhm_start = (FWHM_PER_RHALF_B3 * win.s_half).clamp(1.0, 40.0);
    let lo_ln = ln_beta_lo();
    let hi_ln = ln_beta_hi();

    let mut notes = Notes::default();
    let mut kind = Kind::MoffatFree;
    let mut half = win.half as i64;
    let mut warm: Option<[f64; 8]> = None;
    // the free fit at β's bound that the Gaussian limit replaced, and the window's half it was made in
    let mut glim_from: Option<([f64; 8], i64)> = None;
    let (mut iters, mut evals) = (0usize, 0usize);
    let mut s;
    let mut par;
    let mut n_ring;
    let mut conv;
    let mut exit: Option<BoundExit>;
    // the five brightest present pixels of the window the loop ended in (every pixel the gather visits, a clipped one
    // included; a pixel a brighter neighbour's mask covers is not this star's)
    let mut peak5;
    loop {
        let hw = half as f64;
        let r_in2 = (hw + 0.5).powi(2);
        let ring_r2 = (0.75 * hw).powi(2);
        brighter_nb(seeds, grid, i, 2.0 * (hw + 1.5), true, nb);
        let (mut pos, mut d) = (Vec::new(), Vec::new());
        let mut saturated = false;
        let mut top = Top5::new();
        // the 3 x 3 about the seed pixel over every present pixel, those left out included (a flagged star's start)
        let (mut c3_sum, mut c3_n) = (0.0f64, 0usize);
        n_ring = 0usize;
        for dy in -half..=half {
            let y = (cy + dy) as usize;
            for dx in -half..=half {
                let r2 = (dx * dx + dy * dy) as f64;
                if r2 > r_in2 {
                    continue;
                }
                let idx = y * w + (cx + dx) as usize;
                if !present(plane, mask, idx) || nb_masked(nb, dx as f64 - off_x, dy as f64 - off_y) {
                    continue;
                }
                let v = plane[idx] as f64;
                top.push(v);
                if dx.abs() <= 1 && dy.abs() <= 1 {
                    c3_sum += v;
                    c3_n += 1;
                }
                if v >= sat_level {
                    saturated = true;
                    continue;
                }
                if r2 >= ring_r2 {
                    n_ring += 1;
                }
                pos.push((dx as i32, dy as i32));
                d.push(v);
            }
        }
        if n_ring < MIN_RING {
            // a window grown after solves keeps the evaluations those solves spent (the record's count)
            out.evals = evals;
            return out.refuse(RefusalReason::TooFewPixels);
        }
        peak5 = top.mean();
        let n = d.len();
        out.n_pix = n;
        out.half = half as usize;
        if saturated || flagged {
            notes.saturated = true;
            out.fit.flags |= StarFlags::SATURATED;
            if kind == Kind::MoffatFree {
                kind = Kind::MoffatFixed(4.0);
            }
        }
        if n < MIN_PIXELS {
            out.evals = evals;
            return out.refuse(RefusalReason::TooFewPixels);
        }
        // the Gaussian-limit refit reads every pixel integrated, so both χ² of its test do
        let exact = notes.glim;
        s = if exact { Samples::exact(&pos, &d, fwhm0) } else { Samples::loose(&pos, &d, (off_x, off_y), fwhm0) };
        // the acceptance limits are the bounds: a width at most half the window, the centre inside its rim
        let (lo, hi) = bounds(hw);
        if let Some(wp) = warm {
            // the refit starts where the first fit ended (the bounds only widened)
            par = wp;
            for q in 0..8 {
                par[q] = par[q].clamp(lo[q], hi[q]);
            }
        } else {
            let b0 = win.bg;
            // amplitude: the mean of the 3 × 3 block about the seed pixel, over its share of the start profile's peak
            let (mut a_sum, mut a_n) = (0.0, 0);
            for (j, &(dx, dy)) in pos.iter().enumerate() {
                if dx.abs() <= 1 && dy.abs() <= 1 {
                    a_sum += d[j];
                    a_n += 1;
                }
            }
            if a_n == 0 && flagged && c3_n > 0 {
                // a flagged star whose whole 3 x 3 is left out starts from its clipped pixels (a lower bound)
                (a_sum, a_n) = (c3_sum, c3_n);
            }
            let mut a0 = if a_n > 0 { a_sum / a_n as f64 - b0 } else { 0.0 };
            if !(a0 > 0.0) {
                out.evals = evals;
                return out.refuse(RefusalReason::Amp);
            }
            let kap = 4.0 * ((LN2 / 3.0).exp() - 1.0);
            let mut share = 0.0;
            for dy in -1..=1 {
                for dx in -1..=1 {
                    let s2 = ((dx as f64 - off_x).powi(2) + (dy as f64 - off_y).powi(2)) / (fwhm_start * fwhm_start);
                    share += (1.0 + kap * s2).powi(-3);
                }
            }
            a0 /= (share / 9.0).max(0.05);
            // shape start: the second moments of the excess inside 1.5 half-flux radii
            let rm = (1.5 * win.s_half).max(2.0);
            let (mut sw, mut sxx, mut syy, mut sxy) = (0.0, 0.0, 0.0, 0.0);
            for (j, &(dx, dy)) in pos.iter().enumerate() {
                let (ux, uy) = (dx as f64 - off_x, dy as f64 - off_y);
                if ux * ux + uy * uy <= rm * rm {
                    let wv = (d[j] - b0).max(0.0);
                    sw += wv;
                    sxx += wv * ux * ux;
                    syy += wv * uy * uy;
                    sxy += wv * ux * uy;
                }
            }
            let (mut ratio, mut th0) = (1.0f64, 0.0f64);
            if sw > 0.0 {
                let (a, c, bxy) = (sxx / sw, syy / sw, sxy / sw);
                let tr = a + c;
                let disc = (((a - c) * 0.5).powi(2) + bxy * bxy).sqrt();
                let (l1, l2) = (tr * 0.5 + disc, tr * 0.5 - disc);
                if l1 > 0.0 && l2 > 0.0 {
                    ratio = (l2 / l1).sqrt().clamp(0.4, 1.0);
                }
                th0 = 0.5 * (2.0 * bxy).atan2(a - c);
            }
            let clampq = |v: f64, q: usize| v.clamp(lo[q], hi[q]);
            par = [
                b0,
                a0,
                clampq(off_x, 2),
                clampq(off_y, 3),
                clampq(fwhm_start / ratio.sqrt(), 4),
                clampq(fwhm_start * ratio.sqrt(), 5),
                th0,
                3.0f64.ln(),
            ];
        }
        // weights from the start model (clipped at 6 σ), the loose solve, the clip round, then one tight polish
        let model = s.model(kind, &par);
        reweight(&mut s, &model, par[0], sig2, gain, PRE_CLIP, (0.5 * par[1].max(0.0)).powi(2));
        let o = lm(&mut par, &lo, &hi, &s, kind);
        iters += o.iters;
        evals += o.evals;
        conv = o.converged;
        exit = o.exit;
        if exit.is_none() {
            // stage A clipped nothing of the next round's set: a round whose clip set is still empty needs no refit,
            // the polish below refits with its weights
            let mut prev = vec![false; n];
            for _round in 0..CLIP_ROUNDS {
                let model = s.model(kind, &par);
                let clip = reweight(&mut s, &model, par[0], sig2, gain, CLIP_T, (PEAK_FLOOR * par[1]).powi(2));
                if prev == clip {
                    break;
                }
                let kept = clip.iter().filter(|&&c| !c).count();
                prev = clip;
                if kept < MIN_PIXELS {
                    break;
                }
                let o = lm(&mut par, &lo, &hi, &s, kind);
                iters += o.iters;
                evals += o.evals;
                conv = o.converged;
                if o.exit.is_some() {
                    exit = o.exit;
                    break;
                }
            }
        }
        // no polish for a fit under the SNR, nor for one at its width bound that will grow (the grown window's own
        // polish serves it); a fit within twice the narrow test is always polished (that test reads its converged
        // minor width)
        let polish = exit.is_none()
            && !(2.0 * par[4].max(par[5]) > hw - 1e-6)
            && (par[4].min(par[5]) < 2.0 * NARROW_MIN || ap_snr(&s, kind, &par, gain, sig2, n_ring, snr_noise) >= POLISH_SNR);
        if polish {
            if !exact {
                s = s.to_exact(fwhm0);
            }
            let o = lm_with(&mut par, &lo, &hi, &s, kind, Conv::Tight);
            iters += o.iters;
            evals += o.evals;
            conv = o.converged;
            exit = o.exit;
        }
        // the window follows the star: a width that needs more than the window holds is refit once in a window grown
        // from it, and again while the width sits outside it
        let f1n = par[4].max(par[5]);
        let f2n = par[4].min(par[5]);
        let need = exit == Some(BoundExit::WidthHigh) || (exit.is_none() && 2.0 * f1n > hw - 1e-6);
        if need && f2n >= NARROW_MIN && f2n < LINE_RATIO * f1n {
            // the axis ratio is already a line's, and growing can only lower it
            out.iters = iters;
            out.evals = evals;
            fill_fit(&mut out, kind, &par, cx, cy);
            return out.refuse(RefusalReason::Line);
        }
        if need {
            let gate = if warm.is_some() { GROW_SNR } else { 0.0 };
            if gate > 0.0 {
                let snr = ap_snr(&s, kind, &par, gain, sig2, n_ring, snr_noise);
                if !(snr >= gate) {
                    out.iters = iters;
                    out.evals = evals;
                    out.fit.snr = snr;
                    return out.refuse(RefusalReason::WideFaint);
                }
            }
            let room = cx.min(cy).min(w as i64 - 1 - cx).min(h as i64 - 1 - cy);
            let by_bound = (GROW_BOUND * hw).ceil() as i64;
            let want = ((GROW * f1n).ceil() as i64).max(half + 2).max(by_bound).min(HALF_MAX as i64);
            let nh = want.min(room);
            if nh <= half {
                out.iters = iters;
                out.evals = evals;
                return out.refuse(if want > room { RefusalReason::Border } else { RefusalReason::Runaway });
            }
            half = nh;
            warm = Some(par);
            if kind == Kind::MoffatFree && par[7] >= hi_ln - 1e-6 {
                kind = Kind::MoffatFixed(4.0);
                notes.beta_fixed = true;
            }
            continue;
        }
        if !notes.glim
            && kind == Kind::MoffatFree
            && exit.is_none()
            && par[7] >= hi_ln - 1e-9
            && !notes.saturated
            && !notes.beta_fixed
            && ap_snr(&s, kind, &par, gain, sig2, n_ring, snr_noise) >= NU0.max(GLIM_SNR)
        {
            // the Gaussian limit, refit once in this window from where the free fit ended; only for a fit that can
            // vote (not saturated, not β-fixed, its own aperture SNR at the vote's bound): a fainter one keeps its fit
            notes.glim = true;
            glim_from = Some((par, half));
            kind = Kind::Gauss;
            warm = Some(par);
            out.fit.flags |= StarFlags::GAUSSIAN;
            continue;
        }
        break;
    }
    let hw = half as f64;
    let n = s.len();
    let n_side = (2 * half + 1) as usize;
    let ring_r2 = (0.75 * hw).powi(2);
    out.iters = iters;
    out.evals = evals;
    out.ring_pixels = n_ring;
    if let Some(r) = exit {
        fill_fit(&mut out, kind, &par, cx, cy);
        return out.refuse(match r {
            BoundExit::WidthHigh => RefusalReason::Runaway,
            BoundExit::WidthLow => RefusalReason::NarrowerThanPixel,
            BoundExit::CentreAtRim => RefusalReason::CentreAtRim,
        });
    }
    // the final model on every valid pixel, and the clip at the final fit's own σ
    let model_at = s.model_at(kind, &par);
    let model = model_at.model();
    let pf2 = (PEAK_FLOOR * par[1].max(0.0)).powi(2);
    let clip: Vec<bool> = (0..n)
        .map(|j| {
            let x = (model[j] - par[0]).max(0.0);
            let sg = (sig2 + x / gain + (CLIP_FLOOR * x).powi(2) + pf2).sqrt();
            (s.d[j] - model[j]).abs() > CLIP_T * sg
        })
        .collect();
    fill_fit(&mut out, kind, &par, cx, cy);
    let (f1, f2) = (par[4].max(par[5]), par[4].min(par[5]));
    if kind == Kind::MoffatFree && (par[7] >= hi_ln - 1e-9 || par[7] <= lo_ln + 1e-9) {
        out.fit.flags |= StarFlags::BETA_AT_CAP;
    }
    let beta_hi = kind == Kind::MoffatFree && par[7] >= hi_ln - 1e-9;

    // ---- acceptance (spec §4.5): the first reason that holds
    if unsettled(&par, conv) {
        return out.refuse(RefusalReason::NoConverge);
    }
    if par[1] <= 0.0 {
        return out.refuse(RefusalReason::Amp);
    }
    if f2 < NARROW_MIN {
        return out.refuse(RefusalReason::NarrowerThanPixel);
    }
    if f2 / f1 < LINE_RATIO {
        return out.refuse(RefusalReason::Line);
    }
    let edge = 1e-9;
    if par[2].abs() > hw - 1.0 - edge || par[3].abs() > hw - 1.0 - edge {
        return out.refuse(RefusalReason::CentreAtRim);
    }
    // the seed must stay inside the fit's half-maximum ellipse
    let q_of = |dx: f64, dy: f64| -> f64 {
        let (c, sn) = (par[6].cos(), par[6].sin());
        let (u, v) = (dx * c + dy * sn, -dx * sn + dy * c);
        let fl = 2.0 * CENTRE_FLOOR;
        (u / par[4].max(fl)).powi(2) + (v / par[5].max(fl)).powi(2)
    };
    if q_of(off_x - par[2], off_y - par[3]) > 0.25 {
        return out.refuse(RefusalReason::CentreMoved);
    }
    if hw < 2.0 * f1 + edge {
        return out.refuse(RefusalReason::Runaway);
    }
    // quality: reduced χ² with a 3 % model-error floor; the clipped share of the core
    let (mut chi, mut nfree, mut chin) = (0.0, 0usize, 0.0);
    let (mut core_n, mut core_clip) = (0usize, 0usize);
    for j in 0..n {
        let (dx, dy) = s.pos[j];
        let m = model[j];
        let q = q_of(dx as f64 - par[2], dy as f64 - par[3]);
        if q <= 1.0 {
            core_n += 1;
            if clip[j] {
                core_clip += 1;
            }
        }
        if !clip[j] {
            let x = (m - par[0]).max(0.0);
            let sg2 = sig2 + x / gain + (Q_FLOOR * x).powi(2) + pf2;
            chi += (s.d[j] - m).powi(2) / sg2;
            chin += (s.d[j] - m).powi(2) / (sig2 + x / gain);
            nfree += 1;
        }
    }
    out.n_clipped = clip.iter().filter(|&&c| c).count();
    out.fit.residual = residual_of(&s.d, &model, &clip, par[1]);
    let dof = nfree.saturating_sub(8).max(1);
    out.chi2 = chi / dof as f64;
    let (mut glim_bad, mut glim_weak) = (false, false);
    if notes.glim {
        let dofg = nfree.saturating_sub(7).max(1) as f64;
        out.chi2_pearson = chin / dofg;
        if out.chi2_pearson > 1.0 + BHI_GAUSS * (2.0 / dofg).sqrt() {
            glim_bad = true;
        }
        // the likelihood ratio of the Gaussian against the Moffat at β's bound, on the same pixels and noise; a window
        // that grew after the switch has the Moffat refit there from where the free fit ended, and a refit that does
        // not settle leaves no ratio and no vote
        let mut dchi = f64::NAN;
        if let Some((pm, hm)) = glim_from {
            let var: Vec<f64> = (0..n)
                .map(|j| if clip[j] { f64::NAN } else { sig2 + (model[j] - par[0]).max(0.0) / gain })
                .collect();
            let sum = |m: &[f64]| -> f64 {
                (0..n).filter(|&j| var[j].is_finite()).map(|j| (s.d[j] - m[j]).powi(2) / var[j]).sum()
            };
            if hm == half {
                let moffat = s.model(Kind::MoffatFree, &pm);
                dchi = sum(&moffat) - sum(&model);
            } else {
                // the bounds of the window the loop ended in, as it built them
                let (lo, hi) = bounds(hw);
                let mut pb = pm;
                for q in 0..8 {
                    pb[q] = pb[q].clamp(lo[q], hi[q]);
                }
                let o = lm_with(&mut pb, &lo, &hi, &s, Kind::MoffatFixed(BETA_HI), Conv::Tight);
                out.iters += o.iters;
                out.evals += o.evals;
                if o.converged && o.exit.is_none() && pb.iter().all(|v| v.is_finite()) {
                    let moffat = s.model(Kind::MoffatFixed(BETA_HI), &pb);
                    dchi = sum(&moffat) - sum(&model);
                }
            }
        }
        out.dchi2 = dchi;
        if !(dchi >= GLIM_LRT) {
            glim_weak = true;
        }
    }
    if out.chi2 > QUALITY_CHI2_MAX {
        return out.refuse(RefusalReason::Quality);
    }
    if core_clip > 2.max(core_n / 20) {
        return out.refuse(RefusalReason::Clipped);
    }
    if !sky_is_flat(&s, &model, &clip, &par, ring_r2, n_side, sig2, gain, pf2) {
        return out.refuse(RefusalReason::SkyNotFlat);
    }
    // blend: another seed inside the fit's own half-maximum ellipse
    {
        let (fx, fy) = (cx as f64 + par[2], cy as f64 + par[3]);
        let mut blend = false;
        grid.near(fx, fy, f1, |j| {
            if j != i && !blend && q_of(seeds[j].x - fx, seeds[j].y - fy) <= 0.25 {
                blend = true;
            }
        });
        if blend {
            return out.refuse(RefusalReason::Blend);
        }
    }
    // an accepted fit carries the window's peak5 (a refused one keeps NaN)
    out.fit.peak5 = peak5;
    // the vote: the aperture SNR over r = max(1.5 FWHM_geo, 3) px (Howell 1989)
    let (flux, n_ap, kappa) = aperture(&s, &model, &par, snr_noise);
    out.ap_flux = flux;
    out.ap_pixels = n_ap;
    let snr = howell(flux, n_ap, n_ring, sig2, gain, kappa, snr_noise.shot_spread);
    out.fit.snr = snr;
    out.no_vote = if notes.saturated {
        Some(NoVote::Saturated)
    } else if !(snr >= NU0) {
        Some(NoVote::Faint)
    } else if notes.beta_fixed {
        Some(NoVote::BetaFixed)
    } else if glim_bad {
        Some(NoVote::GaussianRefused)
    } else if glim_weak {
        Some(NoVote::GaussianWeak)
    } else if beta_hi {
        Some(NoVote::BetaAtUpperBound)
    } else {
        None
    };
    if out.no_vote.is_none() && snr.is_finite() {
        out.fit.flags |= StarFlags::VOTER;
        out.fit.fwhm_eff = Some(eff_fwhm_at(par[4], par[5], par[6], beta_of(kind, &par)));
        // `A = JᵀWJ` of the polish, the last solve (spec §4.5): the voter's covariance
        let normal = normal_at(&s, kind, &par, &model_at);
        out.fit.sigma_d = sigma_of_matrix(&normal, kind.np(), par[4], par[5]);
    } else if out.no_vote.is_none() {
        out.no_vote = Some(NoVote::Faint);
    }
    out
}

/// The fit's residual (spec §5.3): `sqrt(Σ (d - m)² / n) / A` over the `n` pixels the quality step keeps (the
/// complement of the post-fit clip, at the final fit's own σ, the pixels Quality reads; a pixel the clip round weighed 0
/// but the polished model brings back within 3.5 σ counts, one it newly leaves out does not), unweighted, with `d` the
/// data, `m` the model at the solution and `A` the fitted amplitude. Today's field name and formula, `sqrt(cost / n) /
/// amplitude`, on the new pixel set; the solver's own `cost` is weighted. NaN when no pixel is left.
fn residual_of(d: &[f64], model: &[f64], clip: &[bool], amp: f64) -> f64 {
    let (mut sum, mut n) = (0.0, 0usize);
    for j in 0..d.len() {
        if !clip[j] {
            sum += (d[j] - model[j]).powi(2);
            n += 1;
        }
    }
    if n == 0 {
        return f64::NAN;
    }
    (sum / n as f64).sqrt() / amp
}

/// σ_d (one component of the ellipticity χ = d·e^{2iθ}) from the normal matrix `a = JᵀWJ` of the final fit (`np`
/// parameters; the widths at indices 4 and 5, the angle at 6) at the widths `fx`, `fy`: `√(v / 2)` with `v` from
/// [`chi_variance`]. `None` when `v` is not finite or not positive (spec §4.5). σ_d is the noise the shape figures'
/// Rice debiasing reads (Rice 1944-45; the noise bias of a fitted ellipticity, Refregier et al. 2012).
pub(crate) fn sigma_of_matrix(a: &[[f64; 8]; 8], np: usize, fx: f64, fy: f64) -> Option<f64> {
    let v = chi_variance(a, np, fx, fy);
    if v.is_finite() && v > 0.0 {
        Some((0.5 * v).sqrt())
    } else {
        None
    }
}

/// The total variance of χ = d·e^{2iθ}, both components: `Var(d) + 4 d² Var(θ)`, from the covariance `a⁻¹` (NaN when
/// `a` is not positive definite or a diagonal entry is not finite and positive). The inverse is taken on the
/// unit-diagonal scaling of `a` (`s_q = √a_qq`, `U_ij = a_ij / (s_i s_j)`), so the very different scales of the
/// amplitude, the background and the angle do not matter; the columns of `U⁻¹` for f_x, f_y and θ come from a
/// Cholesky solve over all `np` parameters, and `C_ik = (U⁻¹)_ik / (s_i s_k)`. `Var(d)` is the delta method on the
/// (f_x, f_y) block of `C` with `d = 1 - f_min / f_maj`.
pub(crate) fn chi_variance(a: &[[f64; 8]; 8], np: usize, fx: f64, fy: f64) -> f64 {
    let mut s = [1.0f64; 8];
    for q in 0..np {
        if !(a[q][q] > 0.0) || !a[q][q].is_finite() {
            return f64::NAN;
        }
        s[q] = a[q][q].sqrt();
    }
    let mut u = [[0.0f64; 8]; 8];
    for i in 0..np {
        for j in 0..np {
            u[i][j] = a[i][j] / (s[i] * s[j]);
        }
    }
    let mut c = [[0.0f64; 3]; 3];
    for k in 0..3 {
        let mut e = [0.0f64; 8];
        e[4 + k] = 1.0;
        let x = match cholesky_solve(&u, &e, np) {
            Some(x) => x,
            None => return f64::NAN,
        };
        for i in 0..3 {
            c[i][k] = x[4 + i] / (s[4 + i] * s[4 + k]);
        }
    }
    let (fmaj, fmin) = if fx >= fy { (fx, fy) } else { (fy, fx) };
    let d = 1.0 - fmin / fmaj;
    let g = if fx >= fy { [fy / (fx * fx), -1.0 / fx] } else { [-1.0 / fy, fx / (fy * fy)] };
    let var_d = g[0] * g[0] * c[0][0] + 2.0 * g[0] * g[1] * c[0][1] + g[1] * g[1] * c[1][1];
    var_d + 4.0 * d * d * c[2][2]
}

/// The solution into the outcome's fit: position (the seed pixel's plus the offsets), widths sorted major first with the
/// angle of the major axis, β (NaN for the Gaussian), amplitude and sky.
fn fill_fit(out: &mut StarOutcome, kind: Kind, par: &[f64; 8], cx: i64, cy: i64) {
    let (mut f1, mut f2, mut th) = (par[4], par[5], par[6]);
    if f2 > f1 {
        std::mem::swap(&mut f1, &mut f2);
        th += std::f64::consts::FRAC_PI_2;
    }
    let beta = beta_of(kind, par);
    out.par = *par;
    out.kind = kind;
    out.fit.x = cx as f64 + par[2];
    out.fit.y = cy as f64 + par[3];
    out.fit.background = par[0];
    out.fit.amplitude = par[1];
    out.fit.fwhm_x = f1;
    out.fit.fwhm_y = f2;
    out.fit.fwtm_x = fwtm_of(f1, beta);
    out.fit.fwtm_y = fwtm_of(f2, beta);
    out.fit.theta = canonical_theta(th);
    out.fit.beta = beta.unwrap_or(f64::NAN);
}

/// Whether the outer ring's residual is flat (the ring excludes clipped pixels): its scatter (1.4826 × MAD) is within
/// `SKY_SCAT` × the expected σ, and the plane fitted to it, slope × the window's length, within `SKY_SLOPE` σ.
#[allow(clippy::too_many_arguments)]
fn sky_is_flat(
    s: &Samples,
    model: &[f64],
    clip: &[bool],
    par: &[f64; 8],
    ring_r2: f64,
    n_side: usize,
    sig2: f64,
    gain: f64,
    pf2: f64,
) -> bool {
    let (mut rr, mut xs, mut ys, mut mm) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    for j in 0..s.len() {
        let (dx, dy) = s.pos[j];
        if (dx * dx + dy * dy) as f64 >= ring_r2 && !clip[j] {
            rr.push(s.d[j] - model[j]);
            xs.push(dx as f64);
            ys.push(dy as f64);
            mm.push(model[j] - par[0]);
        }
    }
    if rr.len() < MIN_RING {
        return true;
    }
    let mm = median(&mut mm).max(0.0);
    let sexp = (sig2 + mm / gain + (SKY_FLOOR * mm).powi(2) + pf2).sqrt();
    let mut t = rr.clone();
    let med = median(&mut t);
    let mut dev: Vec<f64> = rr.iter().map(|v| (v - med).abs()).collect();
    let s_r = 1.4826 * median(&mut dev);
    if s_r > SKY_SCAT * sexp {
        return false;
    }
    // the plane (1, x, y) by least squares
    let nn = rr.len() as f64;
    let (mut sx, mut sy, mut sxx, mut syy, mut sxy) = (0.0, 0.0, 0.0, 0.0, 0.0);
    let (mut sr, mut srx, mut sry) = (0.0, 0.0, 0.0);
    for j in 0..rr.len() {
        sx += xs[j];
        sy += ys[j];
        sxx += xs[j] * xs[j];
        syy += ys[j] * ys[j];
        sxy += xs[j] * ys[j];
        sr += rr[j];
        srx += rr[j] * xs[j];
        sry += rr[j] * ys[j];
    }
    let m = [[nn, sx, sy], [sx, sxx, sxy], [sy, sxy, syy]];
    let det = |a: [[f64; 3]; 3]| {
        a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1]) - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
            + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0])
    };
    let d0 = det(m);
    if d0.abs() > 1e-9 {
        let rep = |col: usize, v: [f64; 3]| {
            let mut a = m;
            for r in 0..3 {
                a[r][col] = v[r];
            }
            det(a)
        };
        let v = [sr, srx, sry];
        let (gx, gy) = (rep(1, v) / d0, rep(2, v) / d0);
        if gx.hypot(gy) * n_side as f64 > SKY_SLOPE * sexp {
            return false;
        }
    }
    true
}

#[cfg(test)]
mod tests {
    use super::super::window::window_of;
    use super::*;
    use crate::geometry::ransac::SplitMix64;
    use crate::star_measure::domain::{Domain, NoiseSource, SkyLevel};
    use crate::star_measure::gain::{frame_gain, GainSource};
    use crate::test_support::{add_noise, integrated_field, IntegratedProfile};

    /// Z1: the mean of the five largest values pushed, in any order; fewer than five values is NaN (the released
    /// path's `top` kept `-inf` slots there and so averaged to `-inf`; this fit never sees it, a fit needs 24 pixels).
    #[test]
    fn top5_is_the_mean_of_the_five_largest_and_nan_under_five() {
        let mut t = Top5::new();
        for v in [3.0, 9.0, 1.0, 7.0] {
            t.push(v);
        }
        assert!(t.mean().is_nan(), "four values");
        for v in [5.0, 8.0, -2.0, 7.0, 0.5, 9.0] {
            t.push(v);
        }
        // 9, 9, 8, 7, 7
        assert_eq!(t.mean().to_bits(), ((9.0 + 9.0 + 8.0 + 7.0 + 7.0) / 5.0f64).to_bits());
        let mut ties = Top5::new();
        for _ in 0..8 {
            ties.push(2.5);
        }
        assert_eq!(ties.mean(), 2.5);
        let mut one = Top5::new();
        for v in [1.0, 2.0, 3.0, 4.0, 5.0] {
            one.push(v);
        }
        assert_eq!(one.mean(), 3.0);
    }

    const SIGMA: f64 = 5.0;
    const BG: f32 = 200.0;
    /// A gain at which the shot term is negligible next to the white noise.
    const GAIN: f64 = 1000.0;

    fn noise(sigma: f64) -> NoiseModel {
        NoiseModel { sigma, source: NoiseSource::Mrs, m_star: 0.0, n_star: 0.0 }
    }

    fn seed(x: f64, y: f64, peak: f64) -> Seed {
        Seed { x, y, peak, flux: peak }
    }

    fn moffat(fwhm: f64, beta: f64) -> IntegratedProfile {
        IntegratedProfile::Moffat { fwhm, beta }
    }

    /// A square plane of round stars `(x, y, amplitude)` of one profile on a flat sky with white noise.
    fn plane(n: usize, stars: &[(f64, f64, f64)], profile: IntegratedProfile, seed: u64) -> Vec<f32> {
        let mut d = integrated_field(n, n, stars, profile, 5, BG);
        add_noise(&mut d, SIGMA as f32, seed);
        d
    }

    /// The window built once by the caller, then the fit: what the driver does.
    fn fit_at(d: &[f32], n: usize, seeds: &[Seed], i: usize, nm: &NoiseModel, gain: f64, sat_level: f64) -> StarOutcome {
        let grid = SeedGrid::new(seeds, n, n);
        let mut sc = RingScratch::default();
        let win = window_of(d, None, n, n, seeds, &grid, i, nm.sigma, &mut sc);
        fit_one(d, None, n, n, seeds, &grid, i, &win, nm, gain, sat_level, &ApertureNoise::WHITE, &mut sc)
    }

    fn run(d: &[f32], n: usize, seeds: &[Seed], i: usize, gain: f64) -> StarOutcome {
        fit_at(d, n, seeds, i, &noise(SIGMA), gain, f64::INFINITY)
    }

    fn one(n: usize, x: f64, y: f64, amp: f64, profile: IntegratedProfile, rng: u64) -> StarOutcome {
        let d = plane(n, &[(x, y, amp)], profile, rng);
        run(&d, n, &[seed(x, y, amp)], 0, GAIN)
    }

    /// The aperture SNR of Howell (1989) from the outcome's own sums.
    fn howell(o: &StarOutcome, sigma: f64, gain: f64) -> f64 {
        let n = o.ap_pixels as f64;
        o.ap_flux / (o.ap_flux.max(0.0) / gain + n * sigma * sigma * (1.0 + n / o.ring_pixels as f64)).sqrt()
    }

    fn sky(median: f64) -> SkyLevel {
        SkyLevel {
            median,
            mad: 0.0,
            median_mean_dev: 0.0,
            location: median,
            scale: 1.0,
            noise_scale_low: 1.0,
            noise_scale_high: 1.0,
        }
    }

    /// A raw frame whose electrons are Poisson (normal approximation) with the level climbing corner to corner,
    /// the star's light added on top.
    fn poisson_frame_with_star(n: usize, gain: f64, star: (f64, f64, f64), profile: IntegratedProfile) -> Vec<f32> {
        let star_plane = integrated_field(n, n, &[star], profile, 5, 0.0);
        let mut rng = SplitMix64(11);
        (0..n * n)
            .map(|i| {
                let (x, y) = ((i % n) as f64, (i / n) as f64);
                let level = 500.0 + 2500.0 * (x + y) / (2.0 * n as f64);
                let (u1, u2) = (rng.next_f64().max(1e-12), rng.next_f64());
                let z = (-2.0 * u1.ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos();
                let e = level * gain;
                ((e + e.sqrt() * z) / gain + star_plane[i] as f64).round() as f32
            })
            .collect()
    }

    #[test]
    fn the_star_snr_reads_the_fits_own_gain() {
        let n = 1024;
        let (x, y) = (400.3, 380.6);
        let d = poisson_frame_with_star(n, 2.0, (x, y, 500.0), moffat(4.5, 3.0));
        // no EGAIN: the frame's gain is the photon-transfer slope of its cells
        let domain = Domain::RawAdu { clip: 65535.0, full_scale: 65535.0, gain_e_per_adu: None };
        let nm = noise(20.0);
        let (g, src) = frame_gain(&d, n, n, None, f64::INFINITY, &domain, &sky(1000.0), &nm, None);
        assert_eq!(src, GainSource::Cells);
        assert!((g - 2.0).abs() < 0.1, "cell gain {g}");
        let seeds = [seed(x, y, 500.0)];
        let o = fit_at(&d, n, &seeds, 0, &nm, g, f64::INFINITY);
        assert_eq!(o.reason, None, "{o:?}");
        let with_cells = howell(&o, 20.0, g);
        assert!((o.fit.snr - with_cells).abs() < 1e-9 * with_cells, "snr {} vs {with_cells}", o.fit.snr);
        // the fallback's 1.0 e-/ADU would read a different SNR from the same sums
        let with_fallback = howell(&o, 20.0, 1.0);
        assert!((with_cells / with_fallback - 1.0).abs() > 0.01, "{with_cells} vs {with_fallback}");
    }

    #[test]
    fn a_moffat_star_at_snr_50_votes() {
        let o = one(96, 48.3, 47.6, 135.0, moffat(4.5, 3.0), 3);
        assert_eq!(o.reason, None, "{o:?}");
        assert!(o.fit.flags.voter() && !o.fit.flags.gaussian(), "{:?}", o.fit.flags);
        assert_eq!(o.no_vote, None);
        assert!(o.fit.snr > 40.0 && o.fit.snr < 65.0, "snr {}", o.fit.snr);
        assert!((o.fit.fwhm_x / 4.5 - 1.0).abs() < 0.03, "fwhm {}", o.fit.fwhm_x);
        assert!(o.fit.beta > 2.2 && o.fit.beta < 4.0, "beta {}", o.fit.beta);
        let eff = o.fit.fwhm_eff.expect("a voter's effective width is measured");
        assert!(eff.is_finite() && (eff / 4.5 - 1.0).abs() < 0.06, "eff {eff}");
        assert_eq!(o.fit.weight, 1.0);
    }

    #[test]
    fn a_gaussian_star_is_refit_as_gaussian_and_votes() {
        let o = one(96, 48.3, 47.6, 250.0, IntegratedProfile::Gaussian { fwhm: 4.5 }, 5);
        assert_eq!(o.reason, None, "{o:?}");
        assert!(o.fit.flags.gaussian() && o.fit.flags.voter(), "{:?} {:?}", o.fit.flags, o.no_vote);
        assert!(o.fit.beta.is_nan());
        assert_eq!(o.kind, Kind::Gauss);
        assert!(o.dchi2 >= 2.706, "dchi2 {}", o.dchi2);
        assert!((o.fit.fwhm_x / 4.5 - 1.0).abs() < 0.03, "fwhm {}", o.fit.fwhm_x);
    }

    #[test]
    fn a_weak_gaussian_limit_does_not_vote() {
        // a Moffat of beta 10 is the Moffat at its bound: the Gaussian refit explains it no better
        let o = one(96, 48.3, 47.6, 160.0, moffat(4.5, 10.0), 1);
        assert_eq!(o.reason, None, "{o:?}");
        assert!(o.fit.flags.gaussian(), "{:?}", o.fit.flags);
        assert!(o.dchi2.is_finite());
        assert!(o.dchi2 < 2.706, "dchi2 {}", o.dchi2);
        assert_eq!(o.no_vote, Some(NoVote::GaussianWeak));
        assert!(!o.fit.flags.voter());
    }

    /// One star of `profile` handed `window(9)`: its free Moffat ends at β's bound there, and the Gaussian it is refit as
    /// needs a wider window, so the window grows after the switch.
    fn grown_after_switch(amp: f64, profile: IntegratedProfile, rng: u64) -> StarOutcome {
        let (x, y) = (48.3, 47.6);
        let d = plane(96, &[(x, y, amp)], profile, rng);
        let mut sc = scene(d, 96, vec![seed(x, y, amp)]);
        sc.win = Some(window(9));
        sc.run()
    }

    #[test]
    fn a_gaussian_limit_whose_window_grows_after_the_switch_votes() {
        let o = grown_after_switch(250.0, IntegratedProfile::Gaussian { fwhm: 4.5 }, 5);
        assert_eq!(o.reason, None, "{o:?}");
        assert_eq!(o.kind, Kind::Gauss);
        assert!(o.fit.flags.gaussian(), "{:?}", o.fit.flags);
        assert!(o.half > 9, "the window did not grow: half {}", o.half);
        // the Moffat at β's bound is refit in the grown window, so the ratio is measured and the star votes
        assert!(o.dchi2.is_finite() && o.dchi2 >= 2.706, "dchi2 {}", o.dchi2);
        assert_eq!(o.no_vote, None);
        assert!(o.fit.flags.voter(), "{:?}", o.fit.flags);
    }

    #[test]
    fn a_weak_gaussian_limit_in_a_grown_window_still_does_not_vote() {
        // a Moffat of beta 10 is the Moffat at its bound: the Gaussian explains it no better, grown window or not
        let o = grown_after_switch(160.0, moffat(4.45, 10.0), 3);
        assert_eq!(o.reason, None, "{o:?}");
        assert_eq!(o.kind, Kind::Gauss);
        assert!(o.fit.flags.gaussian(), "{:?}", o.fit.flags);
        assert!(o.half > 9, "the window did not grow: half {}", o.half);
        assert!(o.dchi2.is_finite() && o.dchi2 < 2.706, "dchi2 {}", o.dchi2);
        assert_eq!(o.no_vote, Some(NoVote::GaussianWeak));
        assert!(!o.fit.flags.voter());
    }

    #[test]
    fn beta_is_bounded_to_1_5_and_10() {
        // wings flatter than beta 1.5: the fit sits at the lower bound
        let lo = one(128, 64.3, 63.6, 150.0, moffat(4.5, 1.15), 13);
        assert_eq!(lo.reason, None, "{lo:?}");
        assert!((lo.fit.beta - 1.5).abs() < 1e-6, "beta {}", lo.fit.beta);
        assert!((lo.par[7] - 1.5f64.ln()).abs() < 1e-12, "ln beta {}", lo.par[7]);
        assert!(lo.fit.flags.beta_at_cap());
        // a Gaussian star: beta never passes 10 (the Gaussian refit takes over there)
        let hi = one(96, 48.3, 47.6, 250.0, IntegratedProfile::Gaussian { fwhm: 4.5 }, 5);
        assert!(hi.fit.flags.gaussian(), "{:?}", hi.fit.flags);
        // the free fit sat on the bound exactly, and the Gaussian refit kept that value: any other upper bound fails here
        assert!((hi.par[7] - 10f64.ln()).abs() < 1e-12, "ln beta {} vs ln 10 {}", hi.par[7], 10f64.ln());
    }

    #[test]
    fn each_refusal_reason_has_a_scene() {
        let mut made = Vec::new();
        for (want, sc) in scenes() {
            let o = sc.run();
            assert_eq!(o.reason, Some(want), "{want:?}: {o:?}");
            assert!(!o.fit.flags.voter(), "{want:?} votes");
            made.push(want);
        }
        // the rest of the enum: reasons of the clipped-star test's own pass, the duplicate drop's, and the two this path
        // never makes (RegionTooSmall is the record's Runaway under OY2, Unfitted is the driver's)
        use RefusalReason as R;
        let elsewhere = [
            R::OutsideImage,
            R::Donut,
            R::Duplicate,
            R::MostlySaturated,
            R::RegionTooSmall,
            R::Unfitted,
            // no natural scene: a valid solve that runs out of MAX_ITER was met once in about 6000 random scenes
            // (noisy or not, faint or bright, any start), a knife-edge across libm; its test is the predicate's
            R::NoConverge,
        ];
        for r in R::ALL {
            assert!(made.contains(&r) != elsewhere.contains(&r), "{r:?} is in both lists or in neither");
        }
    }


    struct Scene {
        d: Vec<f32>,
        n: usize,
        seeds: Vec<Seed>,
        i: usize,
        sat_level: f64,
        /// The pixels the fit may read (a `false` is absent), all of them when `None`.
        mask: Option<Vec<bool>>,
        /// The window the caller hands in, the one `window_of` builds when `None`.
        win: Option<Window>,
    }

    impl Scene {
        fn run(&self) -> StarOutcome {
            let grid = SeedGrid::new(&self.seeds, self.n, self.n);
            let mut sc = RingScratch::default();
            let mask = self.mask.as_deref();
            let win = self.win.unwrap_or_else(|| {
                window_of(&self.d, mask, self.n, self.n, &self.seeds, &grid, self.i, SIGMA, &mut sc)
            });
            fit_one(&self.d, mask, self.n, self.n, &self.seeds, &grid, self.i, &win, &noise(SIGMA), GAIN, self.sat_level, &ApertureNoise::WHITE, &mut sc)
        }
    }

    fn scene(d: Vec<f32>, n: usize, seeds: Vec<Seed>) -> Scene {
        Scene { d, n, seeds, i: 0, sat_level: f64::INFINITY, mask: None, win: None }
    }

    /// A window the caller hands in: the fit's bounds follow its half-size (a centre within `half - 1`, a width within
    /// `half / 2`).
    fn window(half: usize) -> Window {
        Window { s_half: 2.0, bg: BG as f64, half, status: WindowStatus::Ok }
    }

    /// A noiseless star of a flat-topped profile `exp(-ln 2 · 2^p · (r / fwhm)^p)` (a Gaussian at p = 2), integrated
    /// over 3 x 3 sub-samples: a star that is not a Gaussian and not a Moffat.
    fn flat_topped(n: usize, (x0, y0): (f64, f64), amp: f64, fwhm: f64, p: f64) -> Vec<f32> {
        let mut d = vec![BG; n * n];
        let k = std::f64::consts::LN_2 * 2f64.powf(p);
        for py in 0..n {
            for px in 0..n {
                let mut acc = 0.0;
                for iy in 0..3 {
                    for ix in 0..3 {
                        let dx = px as f64 + (ix as f64 + 0.5) / 3.0 - 0.5 - x0;
                        let dy = py as f64 + (iy as f64 + 0.5) / 3.0 - 0.5 - y0;
                        acc += (-k * ((dx * dx + dy * dy).sqrt() / fwhm).powf(p)).exp();
                    }
                }
                d[py * n + px] += (amp * acc / 9.0) as f32;
            }
        }
        d
    }

    /// An elliptical Gaussian star `(x, y, amp, fwhm_major, fwhm_minor, theta)`, integrated over 5 x 5 sub-samples.
    fn ellipse(n: usize, (x, y, amp, fa, fb, theta): (f64, f64, f64, f64, f64, f64), d: &mut [f32]) {
        let k = 4.0 * std::f64::consts::LN_2;
        let (c, s) = (theta.cos(), theta.sin());
        for py in 0..n {
            for px in 0..n {
                let mut acc = 0.0;
                for iy in 0..5 {
                    for ix in 0..5 {
                        let dx = px as f64 + (ix as f64 + 0.5) / 5.0 - 0.5 - x;
                        let dy = py as f64 + (iy as f64 + 0.5) / 5.0 - 0.5 - y;
                        let (u, v) = (dx * c + dy * s, -dx * s + dy * c);
                        acc += (-k * ((u / fa).powi(2) + (v / fb).powi(2))).exp();
                    }
                }
                d[py * n + px] += (amp * acc / 25.0) as f32;
            }
        }
    }

    fn scenes() -> Vec<(RefusalReason, Scene)> {
        use RefusalReason as R;
        let g = |fwhm: f64| IntegratedProfile::Gaussian { fwhm };
        let mut v = Vec::new();
        // a blank sky: the growth curve holds no flux
        let d = vec![BG; 64 * 64];
        v.push((R::NoFlux, scene(d, 64, vec![seed(32.0, 32.0, 50.0)])));
        // a star whose window crosses the frame's edge
        let d = plane(64, &[(6.0, 32.0, 150.0)], moffat(4.5, 3.0), 2);
        v.push((R::Border, scene(d, 64, vec![seed(6.0, 32.0, 150.0)])));
        // every pixel at or above the saturation level: nothing left to fit
        let d = plane(64, &[(32.0, 32.0, 150.0)], moffat(4.5, 3.0), 3);
        let mut sc = scene(d, 64, vec![seed(32.0, 32.0, 150.0)]);
        sc.sat_level = BG as f64 - 100.0;
        v.push((R::TooFewPixels, sc));
        // a ring of light with a dip at the seed: the 3 x 3 block does not rise above the sky
        let mut d = vec![BG; 64 * 64];
        for y in 0..64 {
            for x in 0..64 {
                let r = ((x as f64 - 32.0).powi(2) + (y as f64 - 32.0).powi(2)).sqrt();
                d[y * 64 + x] += (200.0 * (-((r - 6.0) / 2.0).powi(2) / 2.0).exp()) as f32;
                d[y * 64 + x] -= (60.0 * (-(r * r) / 4.0).exp()) as f32;
            }
        }
        add_noise(&mut d, SIGMA as f32, 4);
        v.push((R::Amp, scene(d, 64, vec![seed(32.0, 32.0, 100.0)])));
        // one hot pixel: narrower than a pixel
        let mut d = vec![BG; 64 * 64];
        d[32 * 64 + 32] += 600.0;
        add_noise(&mut d, SIGMA as f32, 5);
        v.push((R::NarrowerThanPixel, scene(d, 64, vec![seed(32.0, 32.0, 600.0)])));
        // a trail: axis ratio 0.15
        let mut d = vec![BG; 96 * 96];
        ellipse(96, (48.0, 48.0, 200.0, 14.0, 2.1, 0.4), &mut d);
        add_noise(&mut d, SIGMA as f32, 6);
        v.push((R::Line, scene(d, 96, vec![seed(48.0, 48.0, 200.0)])));
        // the seed sits 3 px beside the star it found
        let d = plane(96, &[(48.0, 48.0, 200.0)], g(3.0), 7);
        v.push((R::CentreMoved, scene(d, 96, vec![seed(51.0, 48.0, 100.0)])));
        // the star is far wider than the half cap can hold
        let d = plane(220, &[(110.0, 110.0, 80.0)], g(60.0), 8);
        v.push((R::Runaway, scene(d, 220, vec![seed(110.0, 110.0, 80.0)])));
        // noise far above the plane's noise figure: the fit explains none of it
        let mut d = plane(96, &[(48.0, 48.0, 60.0)], g(4.0), 9);
        add_noise(&mut d, 24.0, 19);
        v.push((R::Quality, scene(d, 96, vec![seed(48.0, 48.0, 60.0)])));
        // hot pixels in the core
        let mut d = plane(96, &[(48.0, 48.0, 300.0)], g(5.0), 10);
        for (dx, dy) in [(2i64, 0i64), (-2, 0), (0, 2), (0, -2), (2, 2), (-2, -2), (2, -2), (-2, 2)] {
            d[(48 + dy) as usize * 96 + (48 + dx) as usize] += 2500.0;
        }
        v.push((R::Clipped, scene(d, 96, vec![seed(48.0, 48.0, 300.0)])));
        // a steep sky gradient across the window
        let mut d = plane(96, &[(48.0, 48.0, 100.0)], g(4.0), 11);
        for y in 0..96 {
            for x in 0..96 {
                d[y * 96 + x] += (2.0 * (x as f64 - 48.0)) as f32;
            }
        }
        v.push((R::SkyNotFlat, scene(d, 96, vec![seed(48.0, 48.0, 100.0)])));
        // a second seed on the same star
        let d = plane(96, &[(48.0, 48.0, 200.0)], g(4.0), 12);
        v.push((R::Blend, scene(d, 96, vec![seed(48.0, 48.0, 200.0), seed(49.0, 48.0, 100.0)])));
        // a compact bright star 0.8 px beyond the centre bound of the window the caller hands in (its half-size 10,
        // the bound 9): the fit's centre runs to the rim and stays (noiseless: nothing in the refusal rides on noise)
        v.push((R::CentreAtRim, rim_scene(9.8, 2.0)));
        // a faint wide patch: its window must grow twice and its aperture SNR is 3
        let d = plane(200, &[(100.2, 100.6, 2.0)], g(16.0), 1);
        v.push((R::WideFaint, scene(d, 200, vec![seed(100.2, 100.6, 2.0)])));
        v
    }

    /// A compact Moffat star (FWHM `fwhm`, β 3, amplitude 2000) `dist` px right of the seed on a noiseless plane, and the
    /// window of half-size 10 the caller hands in: the star's core lies in the window, past its centre bound (9).
    fn rim_scene(dist: f64, fwhm: f64) -> Scene {
        let d = integrated_field(128, 128, &[(64.0 + dist, 64.0, 2000.0)], moffat(fwhm, 3.0), 3, BG);
        let mut sc = scene(d, 128, vec![seed(64.0, 64.0, 100.0)]);
        sc.win = Some(window(10));
        sc
    }

    #[test]
    fn a_star_past_the_windows_centre_bound_ends_at_the_rim() {
        // the bound is 9; the star is 0.4 to 1.2 px beyond it: the pull is one way, so the centre ends on the bound
        for dist in [9.4, 9.8, 10.2] {
            for fwhm in [1.8, 2.0] {
                let o = rim_scene(dist, fwhm).run();
                assert_eq!(o.reason, Some(RefusalReason::CentreAtRim), "dist {dist} fwhm {fwhm}: {o:?}");
                let at = o.par[2].abs().max(o.par[3].abs());
                assert!((at - 9.0).abs() < 1e-6, "dist {dist} fwhm {fwhm}: centre offset {at}");
            }
        }
    }

    /// The pixels a mask leaves: a 3 x 3 block about the seed, every pixel of the window's interior, and the first
    /// `ring` pixels (in raster order) of its outer ring.
    fn mask_with_ring(n: usize, half: usize, interior: bool, ring: usize) -> Vec<bool> {
        let hw = half as f64;
        let (ring_r2, r_in2) = ((0.75 * hw).powi(2), (hw + 0.5).powi(2));
        let mut m = vec![false; n * n];
        let mut taken = 0;
        for y in 0..n {
            for x in 0..n {
                let (dx, dy) = (x as i64 - (n / 2) as i64, y as i64 - (n / 2) as i64);
                let r2 = (dx * dx + dy * dy) as f64;
                if dx.abs() <= 1 && dy.abs() <= 1 || (interior && r2 < ring_r2) {
                    m[y * n + x] = true;
                } else if r2 >= ring_r2 && r2 <= r_in2 && taken < ring {
                    m[y * n + x] = true;
                    taken += 1;
                }
            }
        }
        m
    }

    #[test]
    fn too_few_pixels_has_a_ring_test_and_a_pixel_count_test() {
        let (n, half) = (128, 12);
        let d = integrated_field(n, n, &[(64.0, 64.0, 200.0)], moffat(4.0, 3.0), 3, BG);
        let build = |interior, ring| {
            let mut sc = scene(d.clone(), n, vec![seed(64.0, 64.0, 200.0)]);
            sc.win = Some(window(half));
            sc.mask = Some(mask_with_ring(n, half, interior, ring));
            sc
        };
        // plenty of pixels (the block and the interior), but 5 in the ring, under the 8 it needs
        let o = build(true, 5).run();
        assert_eq!(o.reason, Some(RefusalReason::TooFewPixels), "{o:?}");
        assert!(o.n_pix == 0 && o.ring_pixels == 0, "refused before the pixels were counted: {o:?}");
        // the ring is whole enough (12) but the block and the ring are 21 pixels, under the 24 a fit needs
        let o = build(false, 12).run();
        assert_eq!(o.reason, Some(RefusalReason::TooFewPixels), "{o:?}");
        assert_eq!(o.n_pix, 21, "{o:?}");
        // the controls: the same scene with the ring whole, and with 24 pixels
        assert_eq!(build(true, 40).run().reason, None);
        assert_ne!(build(false, 15).run().reason, Some(RefusalReason::TooFewPixels));
    }

    #[test]
    fn an_early_refusal_in_a_grown_window_keeps_the_evaluations_of_its_earlier_solves() {
        // a wide star whose width runs to the bound of the window handed in (half 12), so the window grows (to 18); the
        // mask keeps only the first window's pixels, so the grown window's ring is empty: refused TooFewPixels after
        // one full pass of solves, and the evaluations those solves spent are the record's count
        let n = 128;
        let d = integrated_field(n, n, &[(64.0, 64.0, 500.0)], IntegratedProfile::Gaussian { fwhm: 20.0 }, 3, BG);
        let mask: Vec<bool> = (0..n * n)
            .map(|k| {
                let (dx, dy) = ((k % n) as f64 - 64.0, (k / n) as f64 - 64.0);
                dx * dx + dy * dy <= 12.5 * 12.5
            })
            .collect();
        let mut sc = scene(d, n, vec![seed(64.0, 64.0, 500.0)]);
        sc.win = Some(window(12));
        sc.mask = Some(mask);
        let o = sc.run();
        assert_eq!(o.reason, Some(RefusalReason::TooFewPixels), "{o:?}");
        assert_eq!(o.half, 12, "the refusal came in the grown window, which never counted its pixels: {o:?}");
        assert!(o.evals > 0, "the first window's solves were run and must stay counted: {o:?}");
    }

    #[test]
    fn a_solve_that_did_not_settle_is_refused_no_converge() {
        let par = [200.0, 100.0, 0.1, -0.2, 4.0, 3.5, 0.3, 3.0f64.ln()];
        assert!(!unsettled(&par, true));
        assert!(unsettled(&par, false), "MAX_ITER ran out");
        for q in 0..8 {
            for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
                let mut p = par;
                p[q] = bad;
                assert!(unsettled(&p, true), "parameter {q} = {bad}");
            }
        }
    }

    #[test]
    fn an_extended_seed_votes_by_the_ordinary_rule() {
        let plain = one(96, 48.3, 47.6, 135.0, moffat(4.5, 3.0), 3);
        assert_eq!(plain.reason, None, "{plain:?}");
        assert!(plain.fit.flags.voter() && plain.no_vote.is_none());
        let mut o = plain.clone();
        o.mark_extended();
        assert!(o.fit.flags.extended(), "the report is kept");
        assert!(o.fit.flags.voter(), "an extended seed's vote is not withdrawn: {:?}", o.fit.flags);
        assert_eq!(o.no_vote, None);
        // nothing else moved
        let names: Vec<_> = o.fit.flags.names().into_iter().filter(|n| *n != "extended").collect();
        assert_eq!(names, plain.fit.flags.names());
        assert_eq!((o.fit.snr, o.fit.fwhm_eff, o.fit.sigma_d), (plain.fit.snr, plain.fit.fwhm_eff, plain.fit.sigma_d));
    }

    #[test]
    fn residual_is_the_unweighted_rms_over_the_amplitude() {
        // a 5 x 5 stamp: the model is flat 10; the data differs by +1 on 8 pixels and -1 on 8, 8 are exact, and one
        // pixel (a cosmic ray, clipped) is off by 1000
        let model = vec![10.0; 25];
        let mut d = model.clone();
        let mut clip = vec![false; 25];
        for (j, v) in d.iter_mut().enumerate() {
            if j < 8 {
                *v += 1.0;
            } else if j < 16 {
                *v -= 1.0;
            }
        }
        d[24] += 1000.0;
        clip[24] = true;
        // 16 of the 24 unclipped pixels differ by 1: sqrt(16 / 24) / 5
        let want = (16.0f64 / 24.0).sqrt() / 5.0;
        let got = residual_of(&d, &model, &clip, 5.0);
        assert!((got - want).abs() < 1e-15, "{got} vs {want}");
        // with the clipped pixel counted it would read far larger
        assert!(residual_of(&d, &model, &vec![false; 25], 5.0) > 10.0 * want);
        // the fit's own residual is that quantity: about the noise over the amplitude for a clean star
        let o = one(96, 48.3, 47.6, 135.0, moffat(4.5, 3.0), 3);
        assert_eq!(o.reason, None);
        let r = o.fit.residual;
        assert!(r.is_finite() && r > 0.5 * SIGMA / 135.0 && r < 2.0 * SIGMA / 135.0, "residual {r}");
        // a fit that never reached the model leaves it unmeasured, NaN, never 0
        let miss = one(96, 48.3, 47.6, 0.0, moffat(4.5, 3.0), 3);
        assert!(miss.reason.is_some() && miss.fit.residual.is_nan(), "{:?}", miss.reason);
    }

    /// A noiseless plane: the vote's rule reads the model's sums, not the pixels' noise.
    fn clean(profile: IntegratedProfile, amp: f64) -> StarOutcome {
        let d = integrated_field(128, 128, &[(64.3, 63.6, amp)], profile, 5, BG);
        run(&d, 128, &[seed(64.3, 63.6, amp)], 0, GAIN)
    }

    /// What an accepted fit that does not vote carries: no effective width, no σ_d, and not the voter flag.
    fn assert_no_voter_figures(o: &StarOutcome) {
        assert_eq!(o.reason, None, "{o:?}");
        assert!(!o.fit.flags.voter(), "{:?}", o.fit.flags);
        assert_eq!(o.fit.fwhm_eff, None, "an accepted non-voter has no effective width");
        assert_eq!(o.fit.sigma_d, None, "an accepted non-voter has no sigma_d");
        assert_eq!(o.fit.pre_snr, None, "the fit of record does not run the screen");
    }

    #[test]
    fn a_saturated_star_is_accepted_and_does_not_vote() {
        // a bright Moffat whose core pixels are at or above the level: they are left out, beta is held at 4
        let amp = 150.0;
        let d = integrated_field(128, 128, &[(64.3, 63.6, amp)], moffat(4.5, 3.0), 5, BG);
        let o = fit_at(&d, 128, &[seed(64.3, 63.6, amp)], 0, &noise(SIGMA), GAIN, BG as f64 + 0.8 * amp);
        assert_eq!(o.no_vote, Some(NoVote::Saturated), "{o:?}");
        assert!(o.fit.flags.saturated(), "{:?}", o.fit.flags);
        assert!(o.fit.snr >= NU0, "bright enough to vote on its SNR alone: {}", o.fit.snr);
        assert_eq!(o.kind, Kind::MoffatFixed(4.0));
        assert_no_voter_figures(&o);
    }

    #[test]
    fn a_fit_at_the_upper_beta_bound_without_the_gaussian_limit_does_not_vote() {
        // a noiseless Gaussian (the free fit goes to beta = 10 exactly) at an SNR of 20 to 37: it votes by its SNR but the
        // Gaussian limit is tried from 37 only, so beta stays at its bound
        let o = clean(IntegratedProfile::Gaussian { fwhm: 4.5 }, 90.0);
        assert!(o.fit.snr > NU0 + 3.0 && o.fit.snr < GLIM_SNR - 3.0, "snr {}", o.fit.snr);
        assert!((o.par[7] - 10f64.ln()).abs() < 1e-12, "ln beta {}", o.par[7]);
        assert_eq!(o.no_vote, Some(NoVote::BetaAtUpperBound), "{o:?}");
        assert!(o.fit.flags.beta_at_cap() && !o.fit.flags.gaussian(), "{:?}", o.fit.flags);
        assert_no_voter_figures(&o);
        // the same star bright enough for the Gaussian limit: it is refit and votes
        let b = clean(IntegratedProfile::Gaussian { fwhm: 4.5 }, 150.0);
        assert!(b.fit.flags.voter() && b.fit.flags.gaussian(), "{:?} {:?}", b.fit.flags, b.no_vote);
    }

    #[test]
    fn a_growth_that_began_with_beta_at_the_bound_holds_beta_at_4_and_does_not_vote() {
        // a flat-topped star whose FWHM is the window's half-size: the first fit pins beta at 10 and its width at the
        // window's bound, the window grows, and beta is held at 4 from then on (notes.beta_fixed)
        for half in [8usize, 10, 12] {
            for ratio in [1.93, 1.97, 2.0] {
                let fwhm = 0.5 * half as f64 * ratio;
                let d = flat_topped(128, (64.3, 63.6), 100.0, fwhm, 3.5);
                let mut sc = scene(d, 128, vec![seed(64.3, 63.6, 100.0)]);
                sc.win = Some(window(half));
                let o = sc.run();
                let at = format!("half {half} ratio {ratio}: {o:?}");
                assert_eq!(o.no_vote, Some(NoVote::BetaFixed), "{at}");
                assert_eq!(o.kind, Kind::MoffatFixed(4.0), "{at}");
                assert!(o.half > half, "the window grew: {at}");
                assert!(o.fit.snr >= NU0, "bright enough to vote on its SNR alone: {at}");
                assert_no_voter_figures(&o);
            }
        }
    }

    #[test]
    fn a_flat_topped_star_is_refused_by_the_gaussian_limits_chi2() {
        // exponent 4.5 is no Gaussian: the free fit goes to beta = 10, the Gaussian refit is tried (SNR above 37) and its
        // reduced Pearson chi2 is beyond 3 sigma, so it does not vote, whatever the likelihood ratio says
        for ratio in [1.2, 1.4, 1.6, 1.8] {
            let fwhm = 6.0 * ratio;
            let d = flat_topped(128, (64.3, 63.6), 150.0, fwhm, 4.5);
            let mut sc = scene(d, 128, vec![seed(64.3, 63.6, 150.0)]);
            sc.win = Some(window(12));
            let o = sc.run();
            let at = format!("ratio {ratio}: {o:?}");
            assert_eq!(o.no_vote, Some(NoVote::GaussianRefused), "{at}");
            assert!(o.fit.flags.gaussian() && o.kind == Kind::Gauss, "{at}");
            assert!(o.fit.snr >= GLIM_SNR, "{at}");
            let dof = o.n_pix.saturating_sub(o.n_clipped).saturating_sub(7).max(1) as f64;
            assert!(o.chi2_pearson > 1.0 + BHI_GAUSS * (2.0 / dof).sqrt(), "chi2 {} {at}", o.chi2_pearson);
            assert_no_voter_figures(&o);
        }
    }

    #[test]
    fn a_clipped_pixel_is_left_out_of_the_residual() {
        // a noiseless star and one hot pixel 6 px away: the fit clips it everywhere, and the residual is over the others
        let (n, amp) = (128, 135.0);
        let mut d = integrated_field(n, n, &[(64.3, 63.6, amp)], moffat(4.5, 3.0), 5, BG);
        d[64 * n + 70] += 3000.0;
        let o = run(&d, n, &[seed(64.3, 63.6, amp)], 0, GAIN);
        assert_eq!(o.reason, None, "{o:?}");
        assert!(o.n_clipped >= 1, "the hot pixel is clipped: {o:?}");
        // had the pixel been counted, the residual would be sqrt(3000² / n) / A
        let counted = (3000.0f64.powi(2) / (o.n_pix - o.n_clipped) as f64).sqrt() / amp;
        assert!(o.fit.residual < 0.02 * counted, "residual {} vs {counted} if counted", o.fit.residual);
    }

    fn diag(vals: [f64; 7]) -> [[f64; 8]; 8] {
        let mut a = [[0.0; 8]; 8];
        for (q, v) in vals.iter().enumerate() {
            a[q][q] = *v;
        }
        a
    }

    #[test]
    fn sigma_d_is_none_when_the_matrix_is_singular() {
        // the control: the same shape, healthy, gives one
        assert!(sigma_of_matrix(&diag([1.0, 1.0, 1.0, 1.0, 1e4, 1e4, 1e2]), 7, 3.0, 2.0).is_some());
        let a = diag([1.0, 1.0, 1.0, 1.0, 1e4, 1e4, 0.0]);
        assert_eq!(sigma_of_matrix(&a, 7, 3.0, 2.0), None);
        let b = diag([1.0, 1.0, 1.0, 1.0, 1e4, f64::NAN, 1.0]);
        assert_eq!(sigma_of_matrix(&b, 7, 3.0, 2.0), None);
        // not positive definite though every diagonal is positive: a pivot fails
        let mut c = diag([1.0, 1.0, 1.0, 1.0, 1e4, 1e4, 1e2]);
        c[4][5] = 2e4;
        c[5][4] = 2e4;
        assert_eq!(sigma_of_matrix(&c, 7, 3.0, 2.0), None);
        assert!(chi_variance(&c, 7, 3.0, 2.0).is_nan());
        // an infinite diagonal is not finite: no variance
        let z = diag([1.0, 1.0, 1.0, 1.0, f64::INFINITY, f64::INFINITY, 1e2]);
        assert!(chi_variance(&z, 7, 3.0, 3.0).is_nan());
        assert_eq!(sigma_of_matrix(&z, 7, 3.0, 3.0), None);
        // a finite variance that is not positive: a round star (d = 0) whose widths are so well known and so large
        // that the variance underflows to 0
        let u = diag([1.0, 1.0, 1.0, 1.0, 1e300, 1e300, 1e2]);
        let v = chi_variance(&u, 7, 1e100, 1e100);
        assert!(v.is_finite() && v <= 0.0, "variance {v}");
        assert_eq!(sigma_of_matrix(&u, 7, 1e100, 1e100), None);
    }

    #[test]
    fn the_variance_of_chi_follows_the_delta_method() {
        // var(fx) = 1e-4, var(fy) = 4e-4, var(theta) = 1e-2 (the information is the inverse)
        let a = diag([1.0, 1.0, 1.0, 1.0, 1e4, 2.5e3, 1e2]);
        let (fx, fy) = (3.0, 2.0);
        let d = 1.0 - fy / fx;
        let g = [fy / (fx * fx), -1.0 / fx];
        let want = g[0] * g[0] * 1e-4 + g[1] * g[1] * 4e-4 + 4.0 * d * d * 1e-2;
        let got = chi_variance(&a, 7, fx, fy);
        assert!((got - want).abs() < 1e-15 * want.max(1.0), "{got} {want}");
        // the axes swapped: the same variance
        let b = diag([1.0, 1.0, 1.0, 1.0, 2.5e3, 1e4, 1e2]);
        assert!((chi_variance(&b, 7, fy, fx) - want).abs() < 1e-15 * want.max(1.0));
        let s = sigma_of_matrix(&a, 7, fx, fy).unwrap();
        assert!((s - (0.5 * want).sqrt()).abs() < 1e-15);
    }

    #[test]
    fn a_voter_carries_its_own_sigma_d() {
        let o = one(96, 48.3, 47.6, 135.0, moffat(4.5, 3.0), 3);
        assert!(o.fit.flags.voter());
        let s = o.fit.sigma_d.expect("a voter's covariance is usable");
        // a round star of SNR about 50 reads an ellipticity noise of the order 1 / SNR
        assert!(s > 0.2 / o.fit.snr && s < 5.0 / o.fit.snr, "sigma_d {s} at snr {}", o.fit.snr);
        assert!(o.fit.fwhm_eff.is_some());
        // a refused fit carries none (nor an effective width)
        let miss = one(96, 48.3, 47.6, 0.0, moffat(4.5, 3.0), 3);
        assert!(miss.reason.is_some());
        assert_eq!((miss.fit.sigma_d, miss.fit.fwhm_eff, miss.fit.pre_snr), (None, None, None));
        // an accepted fit that does not vote carries none either
        let faint = clean(IntegratedProfile::Gaussian { fwhm: 4.5 }, 90.0);
        assert!(faint.reason.is_none() && faint.no_vote.is_some());
        assert_eq!(faint.fit.sigma_d, None);
    }

}
