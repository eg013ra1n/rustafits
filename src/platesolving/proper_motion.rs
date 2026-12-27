//! Proper motion between two epochs.
//!
//! # References
//!
//! ESA, *The Hipparcos and Tycho Catalogues*, ESA SP-1200 (1997), volume 1, section 1.5.5 (rigorous propagation on the unit
//! vector; here without parallax and radial velocity).

use crate::platesolving::projection::wrap_ra;

/// Proper motion correction: propagate star positions across epochs.
pub struct ProperMotionCorrector;

impl ProperMotionCorrector {
    /// Propagate a star position from one epoch to another: the star moves on its great circle, over a pole too.
    ///
    /// - `ra`, `dec`: position in degrees at `epoch_from`
    /// - `pmra_mas_yr`: proper motion in RA in milliarcseconds/year (includes cos(dec) factor)
    /// - `pmdec_mas_yr`: proper motion in Dec in milliarcseconds/year
    /// - `epoch_from`, `epoch_to`: Julian epoch (e.g. 2000.0, 2016.0, 2025.5)
    ///
    /// Returns (ra', dec') in degrees at `epoch_to`, RA in 0..360.
    pub fn propagate(
        ra: f64,
        dec: f64,
        pmra_mas_yr: f64,
        pmdec_mas_yr: f64,
        epoch_from: f64,
        epoch_to: f64,
    ) -> (f64, f64) {
        let dt = epoch_to - epoch_from;
        if dt.abs() < 1e-10 || (pmra_mas_yr == 0.0 && pmdec_mas_yr == 0.0) {
            return (ra, dec);
        }

        // The unit vector plus the motion along the east and north directions at the star; pmra carries cos(dec) already.
        let ((sin_ra, cos_ra), (sin_dec, cos_dec)) = (ra.to_radians().sin_cos(), dec.to_radians().sin_cos());
        let east = (pmra_mas_yr * dt / 3_600_000.0).to_radians();
        let north = (pmdec_mas_yr * dt / 3_600_000.0).to_radians();
        let outward = cos_dec - north * sin_dec;
        let x = outward * cos_ra - east * sin_ra;
        let y = outward * sin_ra + east * cos_ra;
        let z = sin_dec + north * cos_dec;

        (wrap_ra(y.atan2(x).to_degrees()), z.atan2(x.hypot(y)).to_degrees())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn zero_proper_motion() {
        let (ra, dec) = ProperMotionCorrector::propagate(180.0, 45.0, 0.0, 0.0, 2000.0, 2025.0);
        assert!((ra - 180.0).abs() < 1e-15);
        assert!((dec - 45.0).abs() < 1e-15);
    }

    #[test]
    fn zero_time_delta() {
        let (ra, dec) =
            ProperMotionCorrector::propagate(180.0, 45.0, 100.0, -50.0, 2000.0, 2000.0);
        assert!((ra - 180.0).abs() < 1e-15);
        assert!((dec - 45.0).abs() < 1e-15);
    }

    #[test]
    fn barnards_star() {
        // Barnard's star: RA ~269.452°, Dec ~4.694° (J2000)
        // pmra = -798.58 mas/yr, pmdec = 10328.12 mas/yr
        // Over 25 years (J2000 → J2025):
        //   Dec shift = 10328.12 * 25 / 3_600_000 = 0.07172° ≈ 258.2"
        let (ra, dec) = ProperMotionCorrector::propagate(
            269.452,
            4.694,
            -798.58,
            10328.12,
            2000.0,
            2025.0,
        );

        let dec_shift_arcsec = (dec - 4.694) * 3600.0;
        assert!(
            (dec_shift_arcsec - 258.2).abs() < 1.0,
            "Barnard's star Dec shift: expected ~258.2\", got {dec_shift_arcsec}\""
        );

        // RA shift: -798.58 * 25 / (cos(4.694°) * 3_600_000) ≈ -0.00557°
        let ra_shift = ra - 269.452;
        assert!(
            ra_shift < 0.0,
            "Barnard's star RA should decrease, got shift {ra_shift}"
        );
        assert!(
            ra_shift.abs() < 0.01,
            "Barnard's star RA shift should be small, got {ra_shift}"
        );
    }

    #[test]
    fn ra_wraparound() {
        // Star near RA=0 moving westward with large proper motion
        let (ra, _dec) =
            ProperMotionCorrector::propagate(0.001, 0.0, -10000.0, 0.0, 2000.0, 2025.0);
        // shift = -10000 * 25 / 3600000 = -0.0694° → 0.001 - 0.0694 < 0 → wraps
        assert!(ra > 359.0, "RA should wrap around, got {ra}");
    }

    /// Beside a pole a star moves along its great circle, over the pole if the way leads there.
    #[test]
    fn a_star_beside_the_pole_moves_over_it() {
        for sign in [1.0, -1.0] {
            let move_by = |ra_mas, dec_mas| ProperMotionCorrector::propagate(10.0, sign * 89.9999, ra_mas, sign * dec_mas, 2000.0, 2025.0);
            // 0.36" from the pole and 25" towards it: 24.64" beyond
            let (ra, dec) = move_by(0.0, 1000.0);
            assert!((ra - 190.0).abs() < 1e-6 && (dec - sign * (90.0 - 24.64 / 3600.0)).abs() < 1e-8, "{ra} {dec}");
            // 25" along the parallel: a right triangle with the pole
            let (ra, dec) = move_by(1000.0, 0.0);
            let far = 25f64.hypot(0.36) / 3600.0;
            assert!((ra - (10.0 + 25f64.atan2(0.36).to_degrees())).abs() < 1e-5, "{ra}");
            assert!((dec - sign * (90.0 - far)).abs() < 1e-8, "{dec}");
        }
    }
}
