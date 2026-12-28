//! Gnomonic (tangent plane) projection.

/// Gnomonic (TAN) projection: converts between sky coordinates and a tangent plane.
///
/// The tangent point (ra0, dec0) is the projection center. All inputs/outputs
/// are in degrees for RA/Dec and radians for tangent plane coordinates (xi, eta).
pub struct GnomonicProjection;

impl GnomonicProjection {
    /// Project a sky position onto the tangent plane centered at (ra0, dec0).
    ///
    /// Returns (xi, eta) in radians on the tangent plane.
    ///
    /// # Panics
    /// When the point is 90 degrees or more from the tangent point, where the projection has no value.
    pub fn sky_to_tangent(ra: f64, dec: f64, ra0: f64, dec0: f64) -> (f64, f64) {
        Self::project(ra, dec, ra0, dec0).expect("Point is on the opposite hemisphere from tangent point")
    }

    /// [`Self::sky_to_tangent`], `None` for a point 90 degrees or more away and for a coordinate that is no number.
    pub(super) fn project(ra: f64, dec: f64, ra0: f64, dec0: f64) -> Option<(f64, f64)> {
        let ra_rad = ra.to_radians();
        let dec_rad = dec.to_radians();
        let ra0_rad = ra0.to_radians();
        let dec0_rad = dec0.to_radians();

        let delta_ra = ra_rad - ra0_rad;
        let sin_dec = dec_rad.sin();
        let cos_dec = dec_rad.cos();
        let sin_dec0 = dec0_rad.sin();
        let cos_dec0 = dec0_rad.cos();

        let cos_c = sin_dec0 * sin_dec + cos_dec0 * cos_dec * delta_ra.cos();
        if !(cos_c > 0.0) {
            return None;
        }

        let xi = cos_dec * delta_ra.sin() / cos_c;
        let eta = (cos_dec0 * sin_dec - sin_dec0 * cos_dec * delta_ra.cos()) / cos_c;

        Some((xi, eta))
    }

    /// Inverse gnomonic projection: tangent plane (xi, eta) back to sky (ra, dec).
    ///
    /// (xi, eta) in radians, (ra0, dec0) in degrees. Returns (ra, dec) in degrees.
    pub fn tangent_to_sky(xi: f64, eta: f64, ra0: f64, dec0: f64) -> (f64, f64) {
        let ra0_rad = ra0.to_radians();
        let dec0_rad = dec0.to_radians();

        let sin_dec0 = dec0_rad.sin();
        let cos_dec0 = dec0_rad.cos();

        let rho = (xi * xi + eta * eta).sqrt();

        if rho < 1e-15 {
            return (wrap_ra(ra0), dec0);
        }

        let c = rho.atan();
        let sin_c = c.sin();
        let cos_c = c.cos();

        // at a pole the sine rounds to just above 1
        let dec_rad = (cos_c * sin_dec0 + eta * sin_c * cos_dec0 / rho).clamp(-1.0, 1.0).asin();
        let ra_rad =
            ra0_rad + (xi * sin_c).atan2(rho * cos_dec0 * cos_c - eta * sin_dec0 * sin_c);

        (wrap_ra(ra_rad.to_degrees()), dec_rad.to_degrees())
    }
}

/// A right ascension brought to 0..360 degrees.
pub(super) fn wrap_ra(ra: f64) -> f64 {
    let ra = ra.rem_euclid(360.0);
    // a value just under zero rounds to 360
    if ra >= 360.0 { 0.0 } else { ra }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn roundtrip_identity() {
        let ra0 = 180.0;
        let dec0 = 45.0;

        let test_points = [
            (180.5, 45.3),
            (179.5, 44.7),
            (181.0, 46.0),
            (178.0, 43.0),
            (180.0, 45.0), // tangent point itself
        ];

        for (ra, dec) in &test_points {
            let (xi, eta) = GnomonicProjection::sky_to_tangent(*ra, *dec, ra0, dec0);
            let (ra_back, dec_back) = GnomonicProjection::tangent_to_sky(xi, eta, ra0, dec0);

            let ra_err = (ra_back - ra).abs();
            let dec_err = (dec_back - dec).abs();
            assert!(
                ra_err < 1e-12,
                "RA roundtrip error {ra_err} for ({ra}, {dec})"
            );
            assert!(
                dec_err < 1e-12,
                "Dec roundtrip error {dec_err} for ({ra}, {dec})"
            );
        }
    }

    #[test]
    fn tangent_point_maps_to_origin() {
        let (xi, eta) = GnomonicProjection::sky_to_tangent(123.456, -45.678, 123.456, -45.678);
        assert!(xi.abs() < 1e-15);
        assert!(eta.abs() < 1e-15);
    }

    #[test]
    fn roundtrip_near_pole() {
        let ra0 = 0.0;
        let dec0 = 89.0;

        let (xi, eta) = GnomonicProjection::sky_to_tangent(10.0, 89.5, ra0, dec0);
        let (ra_back, dec_back) = GnomonicProjection::tangent_to_sky(xi, eta, ra0, dec0);
        assert!((ra_back - 10.0).abs() < 1e-10);
        assert!((dec_back - 89.5).abs() < 1e-10);
    }

    #[test]
    fn roundtrip_ra_wraparound() {
        let ra0 = 359.5;
        let dec0 = 0.0;

        let (xi, eta) = GnomonicProjection::sky_to_tangent(0.5, 0.0, ra0, dec0);
        let (ra_back, dec_back) = GnomonicProjection::tangent_to_sky(xi, eta, ra0, dec0);
        assert!((ra_back - 0.5).abs() < 1e-10);
        assert!((dec_back - 0.0).abs() < 1e-10);
    }

    #[test]
    fn a_pole_comes_back_as_the_pole() {
        for i in 0..2000 {
            for sign in [1.0, -1.0] {
                let (ra0, dec0) = (f64::from(i) * 0.18, sign * (60.0 + f64::from(i) * 0.015));
                let (xi, eta) = GnomonicProjection::sky_to_tangent(10.0, sign * 90.0, ra0, dec0);
                let (_, dec) = GnomonicProjection::tangent_to_sky(xi, eta, ra0, dec0);
                assert!((dec - sign * 90.0).abs() < 1e-5, "{ra0} {dec0}: {dec}");
            }
        }
    }

    #[test]
    fn a_right_ascension_is_within_one_turn() {
        for ra0 in [725.0, -355.0, 5.0] {
            let (ra, _) = GnomonicProjection::tangent_to_sky(0.001, 0.0, ra0, 0.0);
            assert!((ra - 5.0573).abs() < 1e-3, "{ra0}: {ra}");
            assert_eq!(GnomonicProjection::tangent_to_sky(0.0, 0.0, ra0, 0.0), (5.0, 0.0));
        }
    }
}
