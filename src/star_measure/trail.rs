//! Trail R²: the Rayleigh statistic of the stars' orientations. 0 means no common direction, 1 that all point the same way.

/// With fewer measured angles than this it is not computed.
const MIN_ANGLES: usize = 20;
/// A field FWHM below this (px) it is not computed (pixel-grid quantization).
const MIN_FIELD_FWHM: f64 = 2.0;

/// Rayleigh R² of the doubled angles, `|Σ e^{2iθ}|² / n²`.
///
/// NaN, not computed, with fewer than 20 angles or a field FWHM under 2 px.
pub fn trail_r_squared(thetas: &[f64], field_fwhm: f64) -> f64 {
    let n = thetas.len();
    if n < MIN_ANGLES || !(field_fwhm >= MIN_FIELD_FWHM) {
        return f64::NAN;
    }
    let (c, s) = thetas.iter().fold((0.0f64, 0.0f64), |(c, s), &t| {
        let a = 2.0 * t;
        (c + a.cos(), s + a.sin())
    });
    (c * c + s * s) / (n as f64 * n as f64)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn twenty_aligned_angles_read_near_one() {
        let t: Vec<f64> = (0..20)
            .map(|i| 0.3 + 0.02 * if i % 2 == 0 { 1.0 } else { -1.0 })
            .collect();
        assert!(trail_r_squared(&t, 3.0) > 0.95);
    }

    #[test]
    fn nineteen_angles_are_not_computed() {
        assert!(trail_r_squared(&[0.3; 19], 3.0).is_nan());
    }

    #[test]
    fn a_field_fwhm_below_two_is_not_computed() {
        assert!(trail_r_squared(&[0.3; 30], 1.9).is_nan());
    }

    #[test]
    fn uniform_angles_read_near_zero() {
        let t: Vec<f64> = (0..200)
            .map(|i| -std::f64::consts::FRAC_PI_2 + std::f64::consts::PI * i as f64 / 200.0)
            .collect();
        assert!(trail_r_squared(&t, 3.0) < 0.01);
    }

    #[test]
    fn mirrored_angles_read_the_same() {
        let t: Vec<f64> = (0..40).map(|i| 0.1 + 0.037 * i as f64).collect();
        let m: Vec<f64> = t.iter().map(|x| -x).collect();
        assert!((trail_r_squared(&t, 3.0) - trail_r_squared(&m, 3.0)).abs() < 1e-12);
    }
}
