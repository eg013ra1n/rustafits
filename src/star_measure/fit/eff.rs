//! The effective width (starloom #5, OY1, E6c; spec §4.4): the FWHM of the PSF as a pixel records it.
//!
//! A pixel integrates the PSF over its 1 × 1 px box, so the profile a frame holds is the model convolved with the box
//! (Anderson & King 2000). The effective FWHM is the half-maximum width of that profile: the model integrated over the
//! box centred at each offset along an axis (Gauss-Legendre 4 × 4 on each of the box's 2 × 2 quarters), the half
//! maximum of its centre value found by bisection, once along each principal axis, and the two widths combined by the
//! geometric mean. A fit that fixes the Gaussian (`beta = None`) reads the Gaussian profile.
//!
//! # References
//!
//! - Anderson, J., & King, I. R. (2000). Toward High-Precision Astrometry with WFPC2. I. Deriving an Accurate
//!   Point-Spread Function. *Publications of the Astronomical Society of the Pacific*, 112, 1360.
//!   doi:10.1086/316632
//! - Abramowitz, M., & Stegun, I. A. (1964). *Handbook of Mathematical Functions with Formulas, Graphs, and Mathematical
//!   Tables*. National Bureau of Standards, Applied Mathematics Series 55. (Table 25.4, the 4-point rule.)
//! - Moffat, A. F. J. (1969). A Theoretical Investigation of Focal Stellar Images in the Photographic Emulsion and
//!   Application to Photographic Photometry. *Astronomy and Astrophysics*, 3, 455. (The profile; no DOI.)
//! - Trujillo, I., Aguerri, J. A. L., Cepa, J., & Gutiérrez, C. M. (2001). The effects of seeing on Sérsic profiles -
//!   II. The Moffat PSF. *Monthly Notices of the Royal Astronomical Society*, 328, 977.
//!   doi:10.1046/j.1365-8711.2001.04937.x (The Gaussian as the Moffat's limit.)

use super::samples::gl;

const LN2: f64 = std::f64::consts::LN_2;
/// Bisection steps on the half-maximum radius. The bracket starts `max(Fx, Fy) + 2` px wide and halves each step: it
/// ends under 1e-6 px while that is under 4.2 px (the narrow stars), and at about 1e-5 px for a star 40 px wide.
const BISECT_STEPS: usize = 22;

/// The effective FWHM of a PSF whose principal axes are aligned with the pixel grid (`theta` 0): `fx` along x, `fy`
/// along y. `beta` is the Moffat's β, `None` a Gaussian. For tests: a fit's axes are never aligned, and its widths are
/// not sorted, so the fit's caller reads [`eff_fwhm_at`].
#[cfg(test)]
pub(crate) fn eff_fwhm(fx: f64, fy: f64, beta: Option<f64>) -> f64 {
    eff_fwhm_at(fx, fy, 0.0, beta)
}

/// The effective FWHM of the fit's PSF with its parameters as fitted: `fx` and `fy` are `par[4]` and `par[5]`, the
/// widths along the model's own x and y axes (not sorted by size), and `theta` is `par[6]`, the angle those axes make
/// with the pixel grid. The 1 × 1 px box keeps the grid's orientation, the half maximum is read along `theta` and
/// `theta + π/2`, and the result is their geometric mean (the one along `theta` first, so the bits follow the
/// arguments' order). `beta` is the Moffat's β, `None` a Gaussian.
pub(crate) fn eff_fwhm_at(fx: f64, fy: f64, theta: f64, beta: Option<f64>) -> f64 {
    let a = along(fx, fy, theta, beta, theta);
    let b = along(fx, fy, theta, beta, theta + std::f64::consts::FRAC_PI_2);
    (a * b).sqrt()
}

/// The profile's full width at half its centre value along the direction `ax` (radians against the grid's x axis).
fn along(fx: f64, fy: f64, theta: f64, beta: Option<f64>, ax: f64) -> f64 {
    let kappa = beta.map(|b| 4.0 * ((LN2 / b).exp() - 1.0));
    let (c, s) = (theta.cos(), theta.sin());
    let (ifx2, ify2) = (1.0 / (fx * fx), 1.0 / (fy * fy));
    let rule = gl(4);
    let boxed = |x: f64, y: f64| -> f64 {
        let mut acc = 0.0;
        for qy in [-0.25, 0.25] {
            for qx in [-0.25, 0.25] {
                for &(oy, wy) in rule {
                    for &(ox, wx) in rule {
                        let (dx, dy) = (x + qx + 0.5 * ox, y + qy + 0.5 * oy);
                        let (u, v) = (dx * c + dy * s, -dx * s + dy * c);
                        let ss = u * u * ifx2 + v * v * ify2;
                        let val = match (beta, kappa) {
                            (Some(b), Some(k)) => (1.0 + k * ss).powf(-b),
                            _ => (-4.0 * LN2 * ss).exp(),
                        };
                        acc += wy * wx * val;
                    }
                }
            }
        }
        0.25 * acc
    };
    let half = 0.5 * boxed(0.0, 0.0);
    let (ex, ey) = (ax.cos(), ax.sin());
    let (mut lo, mut hi) = (0.0, fx.max(fy) + 2.0);
    for _ in 0..BISECT_STEPS {
        let mid = 0.5 * (lo + hi);
        if boxed(mid * ex, mid * ey) > half {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    lo + hi
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_effective_width_adds_the_pixel_box() {
        assert!(eff_fwhm(1.0, 1.0, None) > 1.0);
        assert!((eff_fwhm(20.0, 20.0, Some(4.0)) / 20.0 - 1.0).abs() < 0.002);
        // a Gaussian of sigma s seen through the box has variance s^2 + 1/12: FWHM 2.3548 sqrt(s^2 + 1/12) to the
        // first order for a wide star
        let f: f64 = 8.0;
        let s2 = (f / 2.354_820_045_030_949_3).powi(2);
        let want = 2.354_820_045_030_949_3 * (s2 + 1.0 / 12.0).sqrt();
        assert!(
            (eff_fwhm(f, f, None) / want - 1.0).abs() < 5e-4,
            "{} vs {want}",
            eff_fwhm(f, f, None)
        );
    }

    #[test]
    fn an_elliptical_star_reads_each_axis_and_the_geometric_mean() {
        // a Gaussian's box factorizes, so along an axis its half maximum is the circular star's of that axis
        let (a, b) = (eff_fwhm(5.0, 5.0, None), eff_fwhm(3.0, 3.0, None));
        let e = eff_fwhm(5.0, 3.0, None);
        assert!(
            (e - (a * b).sqrt()).abs() < 1e-5 * e,
            "{e} vs {}",
            (a * b).sqrt()
        );
        // a turn of a quarter swaps the axes against the grid and leaves the mean
        let q = eff_fwhm_at(5.0, 3.0, std::f64::consts::FRAC_PI_2, None);
        assert!((q - e).abs() < 1e-9, "{q} vs {e}");
    }

    /// An independent check of the half maximum: a 400 x 400 midpoint integral of the Moffat over the box, with no
    /// quadrature rule in common with the code under test, halves the centre's value at the returned half width.
    #[test]
    fn the_returned_width_halves_the_boxed_profile() {
        let (f, beta) = (2.4, 2.5);
        let kappa = 4.0 * ((LN2 / beta).exp() - 1.0);
        let boxed = |x: f64| -> f64 {
            let n = 400;
            let mut acc = 0.0;
            for j in 0..n {
                for i in 0..n {
                    let dx = x - 0.5 + (i as f64 + 0.5) / n as f64;
                    let dy = -0.5 + (j as f64 + 0.5) / n as f64;
                    acc += (1.0 + kappa * (dx * dx + dy * dy) / (f * f)).powf(-beta);
                }
            }
            acc / (n * n) as f64
        };
        let w = eff_fwhm(f, f, Some(beta));
        let (centre, edge) = (boxed(0.0), boxed(0.5 * w));
        assert!((edge / centre - 0.5).abs() < 1e-5, "{}", edge / centre);
    }
}
