//! The fit's solver (starloom #5, OY1, E6a; spec §4.4): Levenberg-Marquardt on the pixel-integrated elliptical Moffat,
//! Nielsen's damping update, and a projected active set that tests a bound only where it is finite.
//!
//! The model is `b + A · Σ_k w_k · f(x_k, y_k)` per pixel over its [`Samples`], with
//! `f = (1 + κ s)^−β`, `s = (u/Fx)² + (v/Fy)²`, `κ = 4 (2^(1/β) − 1)` (so `f` halves at `s = 1/4`, a half-maximum
//! radius of half the FWHM) and `(u, v)` the offsets rotated by `θ`. The eight parameters are `[b, A, x, y, Fx, Fy, θ,
//! ln β]`; a fixed-β or Gaussian model leaves the eighth out (`np = 7`). The cost is `Σ (w_i (d_i − m_i))²`.
//!
//! Two decisions of the record hold here with no switch to undo them:
//!
//! - **The active set tests finite bounds only** (E6a decision 1, ledger 1377; P1). A parameter is held for a step when
//!   it sits at a bound and its gradient points out of the box. The record's first test, `span = |hi − lo| × 1e-9`,
//!   was infinite for the amplitude's box `[1e-12, ∞)`, so `p ≤ lo + span` held for every amplitude and a start above
//!   the star's peak could never come down. A bound is reached only when it is finite, with the tolerance from the
//!   box's width (or `1e-9 × max(|bound|, 1)` when the other side is open).
//! - **The solution's normal matrix is read where it is used.** [`normal_at`] is `A = JᵀWJ` at the returned parameters
//!   over every pixel of weight above zero, which the covariance of a voter's widths reads; it is formed once, for a
//!   voter, from the final model's evaluation ([`Samples::model_at`]), as the record's `voter_sigma` forms it from its
//!   final buffers, not after every solve.
//!
//! # References
//!
//! - Marquardt, D. W. (1963). An Algorithm for Least-Squares Estimation of Nonlinear Parameters. *Journal of the
//!   Society for Industrial and Applied Mathematics*, 11, 431. doi:10.1137/0111030
//! - Nielsen, H. B. (1999). "Damping Parameter in Marquardt's Method", IMM-REP-1999-05, Technical University of
//!   Denmark (the update of the damping from the gain ratio; not in spec §13); Madsen, K., Nielsen, H. B., &
//!   Tingleff, O. (2004). *Methods for Non-Linear Least Squares Problems* (2nd ed.). Informatics and Mathematical
//!   Modelling, Technical University of Denmark. (§3.2; not checked.)
//! - Kanzow, C., Yamashita, N., & Fukushima, M. (2004). Levenberg–Marquardt methods with strong local convergence
//!   properties for solving nonlinear equations with convex constraints. *Journal of Computational and Applied
//!   Mathematics*, 172, 375. (The projected step on the bounds; not checked on Crossref.)
//! - Moffat, A. F. J. (1969). A Theoretical Investigation of Focal Stellar Images in the Photographic Emulsion and
//!   Application to Photographic Photometry. *Astronomy and Astrophysics*, 3, 455. (No DOI.)
//! - Trujillo, I., Aguerri, J. A. L., Cepa, J., & Gutiérrez, C. M. (2001). The effects of seeing on Sérsic profiles -
//!   II. The Moffat PSF. *Monthly Notices of the Royal Astronomical Society*, 328, 977.
//!   doi:10.1046/j.1365-8711.2001.04937.x (The Gaussian is the Moffat's β → ∞ limit.)

use super::samples::Samples;

/// The most Levenberg-Marquardt iterations of one solve.
pub(crate) const MAX_ITER: usize = 40;

/// The model's profile.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum Kind {
    /// An elliptical Moffat with `ln β` the eighth parameter.
    MoffatFree,
    /// An elliptical Moffat at this β.
    MoffatFixed(f64),
    /// The Gaussian, `exp(−4 ln 2 · s)`.
    Gauss,
}

impl Kind {
    /// The number of free parameters: 8 with β free, else 7.
    pub(crate) fn np(self) -> usize {
        if self == Kind::MoffatFree {
            8
        } else {
            7
        }
    }
}

/// When a solve stops on its steps: the step in position (px) and in relative width, and the relative drop of the cost.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum Conv {
    /// The loose stages: every one of them under 1e-2.
    Loose,
    /// The tight polish of a voter: steps under 1e-3 and the cost under 1e-4.
    Tight,
}

impl Conv {
    /// `(step threshold, relative cost threshold)`.
    fn thresholds(self) -> (f64, f64) {
        match self {
            Conv::Loose => (1e-2, 1e-2),
            Conv::Tight => (1e-3, 1e-4),
        }
    }
}

/// An acceptance bound a solve sat at for 3 accepted steps, which ends it there.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum BoundExit {
    /// A width at its upper bound: the window cannot hold the star.
    WidthHigh,
    /// A width at its lower bound: narrower than a pixel.
    WidthLow,
    /// The centre at the window's rim.
    CentreAtRim,
}

/// What a solve returns.
#[derive(Clone, Debug)]
pub(crate) struct LmResult {
    pub(crate) iters: usize,
    /// Cost evaluations, the first included.
    pub(crate) evals: usize,
    /// The weighted sum of squared residuals at the returned parameters.
    pub(crate) chi2: f64,
    /// The steps and the cost settled (or no downhill step was left: at a minimum for this tolerance); false when
    /// `MAX_ITER` ran out or the solve ended on a bound.
    pub(crate) converged: bool,
    /// The acceptance bound the solve sat at for 3 accepted steps, if one ended it.
    pub(crate) exit: Option<BoundExit>,
}

const LN2: f64 = std::f64::consts::LN_2;

struct BetaTerms {
    beta: f64,
    kappa: f64,
    dkappa: f64,
}

fn beta_terms(kind: Kind, ln_beta: f64) -> BetaTerms {
    let beta = match kind {
        Kind::MoffatFree => ln_beta.exp(),
        Kind::MoffatFixed(b) => b,
        Kind::Gauss => 1.0,
    };
    let c2 = (LN2 / beta).exp() - 1.0;
    // (1 + kappa s) with s = (r / FWHM)^2 halves at r = FWHM / 2: kappa = 4 (2^(1/beta) - 1)
    let kappa = 4.0 * c2;
    let dkappa = -4.0 * (LN2 / beta).exp() * LN2 / (beta * beta);
    BetaTerms {
        beta,
        kappa,
        dkappa,
    }
}

/// Per sample: the profile, `ln(1 + κ s)` and `1 + κ s`; per pixel: the model.
#[derive(Default)]
struct Cache {
    pw: Vec<f64>,
    lnb: Vec<f64>,
    base: Vec<f64>,
    model: Vec<f64>,
}

impl Cache {
    fn sized(s: &Samples) -> Cache {
        let ns = s.sx.len();
        Cache {
            pw: vec![0.0; ns],
            lnb: vec![0.0; ns],
            base: vec![0.0; ns],
            model: vec![0.0; s.len()],
        }
    }
}

/// Whether `v` sits at its lower and at its upper bound for the active set: a bound is reached only when it is
/// finite. The tolerance is `1e-9` of the box's width, or of `max(|bound|, 1)` when the other side is open.
#[inline]
pub(crate) fn at_bounds(v: f64, lo: f64, hi: f64) -> (bool, bool) {
    let tol = |b: f64| {
        if lo.is_finite() && hi.is_finite() {
            (hi - lo).abs() * 1e-9
        } else {
            b.abs().max(1.0) * 1e-9
        }
    };
    (
        lo.is_finite() && v <= lo + tol(lo),
        hi.is_finite() && v >= hi - tol(hi),
    )
}

/// The model per pixel (the quadrature sum over its samples) and the cost; `use_w` skips pixels of weight 0 (their
/// model is NaN) and weights the residuals.
fn eval(s: &Samples, kind: Kind, p: &[f64; 8], use_w: bool, c: &mut Cache) -> f64 {
    let (cs, sn) = (p[6].cos(), p[6].sin());
    let (ifx2, ify2) = (1.0 / (p[4] * p[4]), 1.0 / (p[5] * p[5]));
    let bt = beta_terms(kind, p[7]);
    let int4 = kind == Kind::MoffatFixed(4.0);
    let mut cost = 0.0;
    for i in 0..s.len() {
        let wi = s.w[i];
        if use_w && wi == 0.0 {
            c.model[i] = f64::NAN;
            continue;
        }
        let (s0, s1) = (s.off[i] as usize, s.off[i + 1] as usize);
        let mut acc = 0.0;
        for k in s0..s1 {
            let dx = s.sx[k] - p[2];
            let dy = s.sy[k] - p[3];
            let u = dx * cs + dy * sn;
            let v = -dx * sn + dy * cs;
            let ss = u * u * ifx2 + v * v * ify2;
            let val = if kind == Kind::Gauss {
                (-4.0 * LN2 * ss).exp()
            } else if int4 {
                let q = 1.0 + bt.kappa * ss;
                c.base[k] = q;
                let q2 = q * q;
                1.0 / (q2 * q2)
            } else {
                let q = 1.0 + bt.kappa * ss;
                let l = q.ln();
                c.lnb[k] = l;
                c.base[k] = q;
                (-bt.beta * l).exp()
            };
            c.pw[k] = val;
            acc += s.sw[k] * val;
        }
        let m = p[0] + p[1] * acc;
        c.model[i] = m;
        let r = (s.d[i] - m) * if use_w { wi } else { 1.0 };
        cost += r * r;
    }
    cost
}

/// The model at `p` for every pixel with the profile it was summed from ([`Samples::model_at`]): [`normal_at`] reads
/// it.
pub(crate) struct ModelAt(Cache);

impl ModelAt {
    /// The model per pixel.
    pub(crate) fn model(&self) -> &[f64] {
        &self.0.model
    }
}

impl Samples {
    /// The model at `p` for every pixel, the zero-weight ones included (the clip rounds read the residual of a pixel
    /// they have left out).
    pub(crate) fn model(&self, kind: Kind, p: &[f64; 8]) -> Vec<f64> {
        self.model_at(kind, p).0.model
    }

    /// [`Samples::model`] with the per-sample profile kept for [`normal_at`].
    pub(crate) fn model_at(&self, kind: Kind, p: &[f64; 8]) -> ModelAt {
        let mut c = Cache::sized(self);
        eval(self, kind, p, false, &mut c);
        ModelAt(c)
    }
}

/// `A = JᵀWJ` at `p` over every pixel of weight above zero (the first `kind.np()` rows and columns), from `m`, the
/// model evaluated at the same `p` on the same samples. A pixel's model and its samples' profile are summed the same
/// way whatever its weight, so this is the matrix the solver forms at `p` with the weights `s` holds: the matrix of
/// the last solve when nothing has reweighted `s` since.
pub(crate) fn normal_at(s: &Samples, kind: Kind, p: &[f64; 8], m: &ModelAt) -> [[f64; 8]; 8] {
    let (mut jtj, mut jtr) = ([[0.0; 8]; 8], [0.0; 8]);
    normal_eq(s, kind, p, &m.0, &mut jtj, &mut jtr);
    jtj
}

/// `JᵀWJ` and `JᵀWr` at `p` from the cached profile of its last evaluation.
fn normal_eq(
    s: &Samples,
    kind: Kind,
    p: &[f64; 8],
    c: &Cache,
    jtj: &mut [[f64; 8]; 8],
    jtr: &mut [f64; 8],
) {
    let np = kind.np();
    *jtj = [[0.0; 8]; 8];
    *jtr = [0.0; 8];
    let (cs, sn) = (p[6].cos(), p[6].sin());
    let (ifx2, ify2) = (1.0 / (p[4] * p[4]), 1.0 / (p[5] * p[5]));
    let (ifx3, ify3) = (ifx2 / p[4], ify2 / p[5]);
    let bt = beta_terms(kind, p[7]);
    let free_beta = kind == Kind::MoffatFree;
    let a = p[1];
    for i in 0..s.len() {
        let wi = s.w[i];
        if wi == 0.0 {
            continue;
        }
        let (s0, s1) = (s.off[i] as usize, s.off[i + 1] as usize);
        let mut g = [0.0f64; 8];
        for k in s0..s1 {
            let sw = s.sw[k];
            let dx = s.sx[k] - p[2];
            let dy = s.sy[k] - p[3];
            let u = dx * cs + dy * sn;
            let v = -dx * sn + dy * cs;
            let pwk = c.pw[k];
            let mut dpdlb = 0.0;
            let dpds = if kind == Kind::Gauss {
                -4.0 * LN2 * pwk
            } else {
                let q = c.base[k];
                if free_beta {
                    let ss = u * u * ifx2 + v * v * ify2;
                    dpdlb = bt.beta * pwk * (-c.lnb[k] - bt.beta * bt.dkappa * ss / q);
                }
                -bt.beta * bt.kappa * pwk / q
            };
            let ds = sw * dpds;
            g[1] += sw * pwk;
            g[2] += ds * (-2.0 * (u * cs * ifx2 - v * sn * ify2));
            g[3] += ds * (-2.0 * (u * sn * ifx2 + v * cs * ify2));
            g[4] += ds * (-2.0 * u * u * ifx3);
            g[5] += ds * (-2.0 * v * v * ify3);
            g[6] += ds * (2.0 * u * v * (ifx2 - ify2));
            g[7] += sw * dpdlb;
        }
        g[0] = 1.0;
        for gq in g.iter_mut().skip(2) {
            *gq *= a;
        }
        let r = wi * (s.d[i] - c.model[i]);
        let mut jw = [0.0f64; 8];
        for q in 0..np {
            jw[q] = wi * g[q];
        }
        for q in 0..np {
            jtr[q] += jw[q] * r;
            for q2 in 0..=q {
                jtj[q][q2] += jw[q] * jw[q2];
            }
        }
    }
    for q in 0..np {
        for q2 in 0..q {
            jtj[q2][q] = jtj[q][q2];
        }
    }
}

/// Solve `a x = rhs` for the leading `np × np` block by Cholesky; `None` when it is not positive definite.
pub(super) fn cholesky_solve(a: &[[f64; 8]; 8], rhs: &[f64; 8], np: usize) -> Option<[f64; 8]> {
    let mut l = [[0.0f64; 8]; 8];
    for i in 0..np {
        for j in 0..=i {
            let mut sum = a[i][j];
            for k in 0..j {
                sum -= l[i][k] * l[j][k];
            }
            if i == j {
                if !(sum > 0.0) {
                    return None;
                }
                l[i][i] = sum.sqrt();
            } else {
                l[i][j] = sum / l[j][j];
            }
        }
    }
    let mut y = [0.0f64; 8];
    for i in 0..np {
        let mut sum = rhs[i];
        for k in 0..i {
            sum -= l[i][k] * y[k];
        }
        y[i] = sum / l[i][i];
    }
    let mut x = [0.0f64; 8];
    for i in (0..np).rev() {
        let mut sum = y[i];
        for k in i + 1..np {
            sum -= l[k][i] * x[k];
        }
        x[i] = sum / l[i][i];
    }
    Some(x)
}

/// The acceptance bound `p` sits at: a width at its upper or lower bound, or the centre at the rim.
fn at_bound(p: &[f64; 8], lo: &[f64; 8], hi: &[f64; 8]) -> Option<BoundExit> {
    let at = |q: usize, b: f64| (p[q] - b).abs() <= 1e-9 * b.abs().max(1.0);
    if at(4, hi[4]) || at(5, hi[5]) {
        Some(BoundExit::WidthHigh)
    } else if at(4, lo[4]) || at(5, lo[5]) {
        Some(BoundExit::WidthLow)
    } else if at(2, lo[2]) || at(2, hi[2]) || at(3, lo[3]) || at(3, hi[3]) {
        Some(BoundExit::CentreAtRim)
    } else {
        None
    }
}

/// A Levenberg-Marquardt solve from `p` over the pixels of weight above zero, the loose stages' convergence. See
/// [`lm_with`].
pub(crate) fn lm(
    p: &mut [f64; 8],
    lo: &[f64; 8],
    hi: &[f64; 8],
    s: &Samples,
    kind: Kind,
) -> LmResult {
    lm_with(p, lo, hi, s, kind, Conv::Loose)
}

/// A Levenberg-Marquardt solve (Marquardt 1963) from `p`, the step projected on the box `lo..hi` and a parameter at a
/// finite bound held for the step when its gradient points out of the box. The damping starts at 1e-3 and follows
/// Nielsen's rule from the gain ratio of the projected step. `lo` and `hi` are also the acceptance bounds of the
/// star's window: a width or the centre at one of them for 3 accepted steps in a row ends the solve
/// ([`LmResult::exit`]). `p` is left at the best accepted point.
pub(crate) fn lm_with(
    p: &mut [f64; 8],
    lo: &[f64; 8],
    hi: &[f64; 8],
    s: &Samples,
    kind: Kind,
    conv: Conv,
) -> LmResult {
    let np = kind.np();
    let mut cur = Cache::sized(s);
    let mut cand = Cache::sized(s);
    let mut cost = eval(s, kind, p, true, &mut cur);
    let mut evals = 1;
    let mut lambda = 1e-3;
    let mut nu = 2.0;
    let mut jtj = [[0.0; 8]; 8];
    let mut jtr = [0.0; 8];
    let (mut iters, mut converged, mut exit) = (0usize, false, None);
    let mut bound_run = 0usize;
    let (thr, rel_thr) = conv.thresholds();
    'outer: while iters < MAX_ITER {
        iters += 1;
        normal_eq(s, kind, p, &cur, &mut jtj, &mut jtr);
        let mut tries = 0;
        loop {
            let mut a = jtj;
            for q in 0..np {
                // Marquardt's own damping, in any unit of the plane. A parameter the model does not feel (the angle of a
                // round star) has a diagonal of 0 and would leave the matrix singular: any positive number holds it
                let own = jtj[q][q];
                a[q][q] += lambda * if own > 0.0 { own } else { 1.0 };
            }
            let mut g = jtr;
            for q in 0..np {
                let (at_lo, at_hi) = at_bounds(p[q], lo[q], hi[q]);
                if (at_lo && g[q] < 0.0) || (at_hi && g[q] > 0.0) {
                    for q2 in 0..np {
                        a[q][q2] = 0.0;
                        a[q2][q] = 0.0;
                    }
                    a[q][q] = 1.0;
                    g[q] = 0.0;
                }
            }
            let Some(step) = cholesky_solve(&a, &g, np) else {
                lambda *= 10.0;
                tries += 1;
                if tries > 12 {
                    converged = true;
                    break 'outer;
                }
                continue;
            };
            let mut pn = *p;
            for q in 0..np {
                pn[q] = (p[q] + step[q]).clamp(lo[q], hi[q]);
            }
            let cn = eval(s, kind, &pn, true, &mut cand);
            evals += 1;
            if cn.is_finite() && cn < cost {
                let rel = (cost - cn) / cost.max(1e-300);
                let dpos = (pn[2] - p[2]).abs().max((pn[3] - p[3]).abs());
                let dw = ((pn[4] - p[4]).abs() / p[4]).max((pn[5] - p[5]).abs() / p[5]);
                // the gain ratio of the projected step h: predicted decrease 2 h.J^T r - h.J^T J h (Nielsen 1999)
                let mut h = [0.0f64; 8];
                for q in 0..np {
                    h[q] = pn[q] - p[q];
                }
                let mut pred = 0.0;
                for q in 0..np {
                    let mut jh = 0.0;
                    for q2 in 0..np {
                        jh += jtj[q][q2] * h[q2];
                    }
                    pred += 2.0 * h[q] * jtr[q] - h[q] * jh;
                }
                let rho = if pred > 0.0 { (cost - cn) / pred } else { 1.0 };
                lambda = (lambda * (1.0f64 / 3.0).max(1.0 - (2.0 * rho - 1.0).powi(3))).max(1e-9);
                nu = 2.0;
                *p = pn;
                cost = cn;
                std::mem::swap(&mut cur, &mut cand);
                match at_bound(p, lo, hi) {
                    Some(r) => {
                        bound_run += 1;
                        if bound_run >= 3 {
                            exit = Some(r);
                            break 'outer;
                        }
                    }
                    None => bound_run = 0,
                }
                if rel < rel_thr && dpos < thr && dw < thr {
                    converged = true;
                    break 'outer;
                }
                break;
            }
            lambda *= nu;
            nu *= 2.0;
            tries += 1;
            if tries > 10 {
                converged = true; // no downhill step: at a minimum for this tolerance
                break 'outer;
            }
        }
    }
    LmResult {
        iters,
        evals,
        chi2: cost,
        converged,
        exit,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::star_measure::fit::samples::Samples;

    const HALF: i32 = 9;

    fn window() -> Vec<(i32, i32)> {
        let mut pos = Vec::new();
        for dy in -HALF..=HALF {
            for dx in -HALF..=HALF {
                pos.push((dx, dy));
            }
        }
        pos
    }

    /// Noise-free data: the model of `truth` integrated over every pixel.
    fn star(kind: Kind, truth: &[f64; 8], fwhm0: f64) -> Samples {
        let pos = window();
        let mut s = Samples::exact(&pos, &vec![0.0; pos.len()], fwhm0);
        s.d = s.model(kind, truth);
        s
    }

    fn bounds() -> ([f64; 8], [f64; 8]) {
        let hw = f64::from(HALF);
        (
            [
                -f64::INFINITY,
                1e-12,
                -(hw - 1.0),
                -(hw - 1.0),
                0.5,
                0.5,
                -10.0,
                1.5f64.ln(),
            ],
            [
                f64::INFINITY,
                f64::INFINITY,
                hw - 1.0,
                hw - 1.0,
                0.5 * hw,
                0.5 * hw,
                10.0,
                10.0f64.ln(),
            ],
        )
    }

    // [b, A, x, y, Fx, Fy, theta, ln beta]
    fn moffat_truth() -> [f64; 8] {
        [100.0, 1000.0, 0.25, -0.15, 3.6, 3.0, 0.4, 3.0f64.ln()]
    }

    #[test]
    fn an_infinite_span_never_freezes_the_amplitude() {
        // The P1 case: a start three times the truth's amplitude with beta at its bound. The amplitude's box is
        // [1e-12, inf): under the record's span test every amplitude read as "at the lower bound" and was held.
        assert_eq!(at_bounds(3000.0, 1e-12, f64::INFINITY), (false, false));
        assert_eq!(at_bounds(1e-12, 1e-12, f64::INFINITY), (true, false));
        assert_eq!(
            at_bounds(5.0, f64::NEG_INFINITY, f64::INFINITY),
            (false, false)
        );
        let truth = moffat_truth();
        let s = star(Kind::MoffatFree, &truth, 3.0);
        let (lo, hi) = bounds();
        let mut p = truth;
        p[1] = 3.0 * truth[1];
        p[7] = hi[7];
        p[4] = 3.0;
        p[5] = 3.0;
        p[6] = 0.0;
        let r = lm(&mut p, &lo, &hi, &s, Kind::MoffatFree);
        assert!(r.converged, "{r:?}");
        assert!(
            (p[1] / truth[1] - 1.0).abs() < 0.01,
            "amplitude {} for truth {}",
            p[1],
            truth[1]
        );
    }

    #[test]
    fn a_fit_pinned_at_the_beta_bound_converges() {
        // a Gaussian star asks for ln beta beyond its upper bound; the solve starts on the bound, where the active set
        // holds beta for the step (its gradient points out of the box) and the other seven parameters descend alone
        let mut truth = moffat_truth();
        let s = star(Kind::Gauss, &truth, 3.0);
        let (lo, hi) = bounds();
        truth[7] = hi[7];
        let mut p = truth;
        p[4] = 3.0;
        p[5] = 3.0;
        p[6] = 0.0;
        p[1] = 800.0;
        let r = lm(&mut p, &lo, &hi, &s, Kind::MoffatFree);
        assert!(r.converged, "{r:?}");
        assert_eq!(p[7], hi[7], "a Gaussian star pins ln beta at ln 10");
        // the best the pinned model can do: the Moffat of beta 10, solved tightly from the same start; without the
        // active set the step is computed for a beta that cannot move and the solve stops short of it (chi2 3 x higher)
        let mut q = truth;
        q[4] = 3.0;
        q[5] = 3.0;
        q[6] = 0.0;
        q[1] = 800.0;
        let best = lm_with(&mut q, &lo, &hi, &s, Kind::MoffatFixed(10.0), Conv::Tight);
        assert!(best.converged, "{best:?}");
        assert!(r.chi2 <= 1.01 * best.chi2, "pinned fit {} vs the beta-10 optimum {}", r.chi2, best.chi2);
    }

    #[test]
    fn the_solver_recovers_a_noise_free_moffat() {
        let truth = moffat_truth();
        let s = star(Kind::MoffatFree, &truth, 3.0);
        let (lo, hi) = bounds();
        let mut p = [95.0, 700.0, 0.0, 0.0, 3.0, 3.0, 0.0, 4.0f64.ln()];
        let r = lm_with(&mut p, &lo, &hi, &s, Kind::MoffatFree, Conv::Tight);
        assert!(r.converged && r.exit.is_none(), "{r:?}");
        for q in 0..8 {
            if q == 6 {
                continue;
            }
            assert!(
                (p[q] - truth[q]).abs() < 2e-3 * truth[q].abs().max(1.0),
                "p[{q}] = {} vs {}",
                p[q],
                truth[q]
            );
        }
        assert!(r.chi2 < 1e-3, "chi2 {}", r.chi2);
        // the gradient of the cost vanishes at the solution
        let mut c = Cache::sized(&s);
        eval(&s, Kind::MoffatFree, &p, true, &mut c);
        let (mut jtj, mut jtr) = ([[0.0; 8]; 8], [0.0; 8]);
        normal_eq(&s, Kind::MoffatFree, &p, &c, &mut jtj, &mut jtr);
        for q in 0..8 {
            assert!(
                jtr[q].abs() < 1e-3 * jtj[q][q].sqrt().max(1.0) * 1e3,
                "jtr[{q}] = {}",
                jtr[q]
            );
        }
    }

    #[test]
    fn a_gaussian_and_a_fixed_beta_model_fit_in_seven_parameters() {
        let truth = moffat_truth();
        let (lo, hi) = bounds();
        for kind in [Kind::Gauss, Kind::MoffatFixed(4.0), Kind::MoffatFixed(2.5)] {
            let s = star(kind, &truth, 3.0);
            let mut p = [95.0, 700.0, 0.0, 0.0, 3.0, 3.0, 0.0, 0.0];
            let r = lm(&mut p, &lo, &hi, &s, kind);
            assert!(r.converged, "{kind:?}: {r:?}");
            assert_eq!(kind.np(), 7);
            assert!(
                (p[4] - truth[4]).abs() < 0.02 && (p[5] - truth[5]).abs() < 0.02,
                "{kind:?}: {p:?}"
            );
        }
    }

    /// The solver's own `JᵀWJ` at `p`: the normal pass over the cache of a weighted evaluation there.
    fn solver_normal(s: &Samples, kind: Kind, p: &[f64; 8]) -> [[f64; 8]; 8] {
        let mut c = Cache::sized(s);
        eval(s, kind, p, true, &mut c);
        let (mut jtj, mut jtr) = ([[0.0; 8]; 8], [0.0; 8]);
        normal_eq(s, kind, p, &c, &mut jtj, &mut jtr);
        jtj
    }

    #[test]
    fn the_normal_matrix_at_the_solution_is_the_solvers_own() {
        let truth = moffat_truth();
        let (lo, hi) = bounds();
        for kind in [Kind::MoffatFree, Kind::MoffatFixed(4.0), Kind::MoffatFixed(2.5), Kind::Gauss] {
            let mut s = star(kind, &truth, 3.0);
            // pixels of weight 0 (their model is NaN in the solver's cache, a number in the final model's) and a wild
            // value in one of them
            s.w[40] = 0.0;
            s.w[7] = 0.0;
            s.d[40] = 1e9;
            let mut p = [95.0, 700.0, 0.0, 0.0, 3.0, 3.0, 0.0, if kind == Kind::MoffatFree { 4.0f64.ln() } else { 0.0 }];
            lm(&mut p, &lo, &hi, &s, kind);
            let a = normal_at(&s, kind, &p, &s.model_at(kind, &p));
            assert_eq!(a, solver_normal(&s, kind, &p), "{kind:?}");
            let np = kind.np();
            for q in 0..np {
                assert!(a[q][q] > 0.0, "{kind:?}: diagonal {q}");
                for q2 in 0..np {
                    assert_eq!(a[q][q2], a[q2][q], "{kind:?}: ({q}, {q2})");
                }
            }
            // seven parameters leave the eighth row and column empty
            if np == 7 {
                assert!((0..8).all(|q| a[7][q] == 0.0 && a[q][7] == 0.0), "{kind:?}");
            }
            // the final model is the model the solver sums
            let m = s.model_at(kind, &p);
            assert_eq!(m.model().to_vec(), s.model(kind, &p));
        }
    }

    #[test]
    fn a_pixel_of_weight_zero_leaves_the_solve_and_the_normal_matrix() {
        let truth = moffat_truth();
        let mut s = star(Kind::MoffatFree, &truth, 3.0);
        let (lo, hi) = bounds();
        let p0 = [95.0, 700.0, 0.0, 0.0, 3.0, 3.0, 0.0, 4.0f64.ln()];
        let kind = Kind::MoffatFree;
        let normal = |s: &Samples, p: &[f64; 8]| normal_at(s, kind, p, &s.model_at(kind, p));
        let mut pf = p0;
        lm(&mut pf, &lo, &hi, &s, kind);
        let full = normal(&s, &pf);
        // a wild value in a pixel of weight 0 changes nothing
        s.w[40] = 0.0;
        let mut pb = p0;
        let before = lm(&mut pb, &lo, &hi, &s, kind);
        s.d[40] = 1e9;
        let mut pa = p0;
        let after = lm(&mut pa, &lo, &hi, &s, kind);
        assert_eq!(before.chi2, after.chi2);
        assert_eq!(pb, pa);
        assert_eq!(normal(&s, &pb), normal(&s, &pa));
        assert_ne!(full, normal(&s, &pb));
    }

    #[test]
    fn a_width_held_at_its_upper_bound_ends_the_solve_there() {
        // a star wider than the window's bound: the width runs to the bound and the solve says so
        let truth = [100.0, 1000.0, 0.0, 0.0, 14.0, 14.0, 0.0, 3.0f64.ln()];
        let s = star(Kind::MoffatFree, &truth, 3.0);
        let (lo, hi) = bounds();
        let mut p = [95.0, 700.0, 0.0, 0.0, 3.0, 3.0, 0.0, 4.0f64.ln()];
        let r = lm(&mut p, &lo, &hi, &s, Kind::MoffatFree);
        assert_eq!(r.exit, Some(BoundExit::WidthHigh), "{r:?}");
        assert!(!r.converged);
    }

    #[test]
    fn the_bound_exit_waits_for_three_accepted_steps_on_the_bound() {
        // the same star, started on the width's bound: every outer iteration ends in one accepted step, each of them at
        // the bound, so the exit comes at the third and not the first or second
        let truth = [100.0, 1000.0, 0.0, 0.0, 14.0, 14.0, 0.0, 3.0f64.ln()];
        let s = star(Kind::MoffatFree, &truth, 3.0);
        let (lo, hi) = bounds();
        let mut p = [95.0, 700.0, 0.0, 0.0, hi[4], hi[5], 0.0, 4.0f64.ln()];
        let r = lm(&mut p, &lo, &hi, &s, Kind::MoffatFree);
        assert_eq!(r.exit, Some(BoundExit::WidthHigh), "{r:?}");
        assert_eq!(r.iters, 3, "{r:?}");
        assert!(!r.converged);
        assert_eq!((p[4], p[5]), (hi[4], hi[5]));
    }
}
