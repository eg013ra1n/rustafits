//! The world coordinate system of a solved image.

use crate::platesolving::projection::GnomonicProjection;
use crate::platesolving::types::{sip_terms, SipCoefficients};

/// A complete WCS (World Coordinate System) solution mapping pixels to sky coordinates.
///
/// Pixel positions are 0-based like every position in this crate: the centre of the first pixel is (0, 0). Only
/// [`Self::to_fits_headers`] counts from 1, as FITS does.
#[derive(Clone, Debug)]
pub struct WcsSolution {
    /// Reference pixel (typically image center).
    pub crpix: (f64, f64),
    /// Sky coordinates at reference pixel (RA, Dec in degrees).
    pub crval: (f64, f64),
    /// CD matrix: linear part of the pixel-to-sky transform. `cd[0][0]` is `CD1_1`, `cd[0][1]` is `CD1_2`, `cd[1][0]` is
    /// `CD2_1` and `cd[1][1]` is `CD2_2`.
    pub cd: [[f64; 2]; 2],
    /// SIP forward distortion polynomials (A, B). Applied to pixel coords before CD.
    pub sip_forward: Option<(SipCoefficients, SipCoefficients)>,
    /// SIP reverse polynomials (AP, BP). Applied to intermediate coords for sky-to-pixel.
    pub sip_reverse: Option<(SipCoefficients, SipCoefficients)>,
}

impl WcsSolution {
    /// Convert pixel coordinates to sky coordinates (RA, Dec in degrees).
    pub fn pixel_to_sky(&self, x: f64, y: f64) -> (f64, f64) {
        let u = x - self.crpix.0;
        let v = y - self.crpix.1;

        // Apply SIP forward distortion if present
        let (u_corr, v_corr) = if let Some((ref a, ref b)) = self.sip_forward {
            (u + a.evaluate(u, v), v + b.evaluate(u, v))
        } else {
            (u, v)
        };

        // Apply CD matrix to get tangent plane coordinates (degrees)
        let xi_deg = self.cd[0][0] * u_corr + self.cd[0][1] * v_corr;
        let eta_deg = self.cd[1][0] * u_corr + self.cd[1][1] * v_corr;

        // Convert to radians for gnomonic inverse
        let xi_rad = xi_deg.to_radians();
        let eta_rad = eta_deg.to_radians();

        GnomonicProjection::tangent_to_sky(xi_rad, eta_rad, self.crval.0, self.crval.1)
    }

    /// Convert sky coordinates (RA, Dec in degrees) to pixel coordinates. NaN for a position 90 degrees or more from
    /// [`Self::crval`], which has no place on the tangent plane, and for a singular CD matrix.
    pub fn sky_to_pixel(&self, ra: f64, dec: f64) -> (f64, f64) {
        // Project sky to tangent plane
        let Some((xi_rad, eta_rad)) = GnomonicProjection::project(ra, dec, self.crval.0, self.crval.1) else {
            return (f64::NAN, f64::NAN);
        };
        let xi_deg = xi_rad.to_degrees();
        let eta_deg = eta_rad.to_degrees();

        // Invert CD matrix
        let det = self.cd[0][0] * self.cd[1][1] - self.cd[0][1] * self.cd[1][0];
        if det.abs() < 1e-30 {
            return (f64::NAN, f64::NAN);
        }
        let inv_det = 1.0 / det;
        let u = inv_det * (self.cd[1][1] * xi_deg - self.cd[0][1] * eta_deg);
        let v = inv_det * (-self.cd[1][0] * xi_deg + self.cd[0][0] * eta_deg);

        // Apply SIP reverse correction if present
        let (u_corr, v_corr) = if let Some((ref ap, ref bp)) = self.sip_reverse {
            (u + ap.evaluate(u, v), v + bp.evaluate(u, v))
        } else {
            (u, v)
        };

        (u_corr + self.crpix.0, v_corr + self.crpix.1)
    }

    /// Pixel scale in arcseconds per pixel (geometric mean of axes).
    pub fn pixel_scale_arcsec(&self) -> f64 {
        let scale_x = (self.cd[0][0].powi(2) + self.cd[1][0].powi(2)).sqrt();
        let scale_y = (self.cd[0][1].powi(2) + self.cd[1][1].powi(2)).sqrt();
        (scale_x * scale_y).sqrt() * 3600.0
    }

    /// Field rotation in degrees, 0..360, as the FITS keyword `CROTA2` states it: the angle from the image's +Y axis to
    /// north, counter-clockwise with +X to the right and +Y up (clockwise in a mirrored image). It is 360 minus the
    /// position angle of the +Y axis (north through east).
    pub fn field_rotation_deg(&self) -> f64 {
        // Rotation = atan2(-CD1_2, CD2_2) for standard orientation
        let rot_rad = (-self.cd[0][1]).atan2(self.cd[1][1]);
        let mut deg = rot_rad.to_degrees();
        if deg < 0.0 {
            deg += 360.0;
        }
        deg
    }

    /// Generate FITS WCS header keywords from this solution. `CRPIX` is [`Self::crpix`] + 1: FITS counts pixels from 1.
    pub fn to_fits_headers(&self) -> Vec<(String, String)> {
        let mut headers = vec![
            ("WCSAXES".to_string(), "2".to_string()),
            ("CTYPE1".to_string(), "'RA---TAN-SIP'".to_string()),
            ("CTYPE2".to_string(), "'DEC--TAN-SIP'".to_string()),
            (
                "CRPIX1".to_string(),
                format!("{:.6}", self.crpix.0 + 1.0),
            ),
            (
                "CRPIX2".to_string(),
                format!("{:.6}", self.crpix.1 + 1.0),
            ),
            (
                "CRVAL1".to_string(),
                format!("{:.10}", self.crval.0),
            ),
            (
                "CRVAL2".to_string(),
                format!("{:.10}", self.crval.1),
            ),
            (
                "CD1_1".to_string(),
                format!("{:.15E}", self.cd[0][0]),
            ),
            (
                "CD1_2".to_string(),
                format!("{:.15E}", self.cd[0][1]),
            ),
            (
                "CD2_1".to_string(),
                format!("{:.15E}", self.cd[1][0]),
            ),
            (
                "CD2_2".to_string(),
                format!("{:.15E}", self.cd[1][1]),
            ),
        ];

        // Use TAN if no SIP
        if self.sip_forward.is_none() && self.sip_reverse.is_none() {
            headers[1].1 = "'RA---TAN'".to_string();
            headers[2].1 = "'DEC--TAN'".to_string();
        }

        // Every term the solution applies, so that the header states the same transform.
        let polynomials = [("A", "B", &self.sip_forward), ("AP", "BP", &self.sip_reverse)];
        for (a, b, pair) in polynomials.into_iter().filter_map(|(a, b, pair)| Some((a, b, pair.as_ref()?))) {
            headers.extend([(a, &pair.0), (b, &pair.1)].map(|(name, sip)| (format!("{name}_ORDER"), sip.table_order().to_string())));
            for (name, sip) in [(a, &pair.0), (b, &pair.1)] {
                for (i, j) in sip_terms(sip.table_order()).filter(|&(i, j)| sip.coeffs[i][j].abs() > 1e-20) {
                    headers.push((format!("{name}_{i}_{j}"), format!("{:.15E}", sip.coeffs[i][j])));
                }
            }
        }

        headers
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn make_simple_wcs() -> WcsSolution {
        // 1 arcsec/px, no rotation, centered at RA=180 Dec=45
        let scale_deg = 1.0 / 3600.0;
        WcsSolution {
            crpix: (512.5, 512.5),
            crval: (180.0, 45.0),
            cd: [[scale_deg, 0.0], [0.0, scale_deg]],
            sip_forward: None,
            sip_reverse: None,
        }
    }

    #[test]
    fn pixel_to_sky_roundtrip() {
        let wcs = make_simple_wcs();

        let test_pixels = [
            (512.5, 512.5), // center
            (600.0, 512.5),
            (512.5, 400.0),
            (300.0, 700.0),
        ];

        for (x, y) in &test_pixels {
            let (ra, dec) = wcs.pixel_to_sky(*x, *y);
            let (x_back, y_back) = wcs.sky_to_pixel(ra, dec);
            assert!(
                (x_back - x).abs() < 0.01,
                "X roundtrip: {x} → {x_back}"
            );
            assert!(
                (y_back - y).abs() < 0.01,
                "Y roundtrip: {y} → {y_back}"
            );
        }
    }

    #[test]
    fn center_pixel_maps_to_crval() {
        let wcs = make_simple_wcs();
        let (ra, dec) = wcs.pixel_to_sky(512.5, 512.5);
        assert!((ra - 180.0).abs() < 1e-10);
        assert!((dec - 45.0).abs() < 1e-10);
    }

    #[test]
    fn pixel_scale() {
        let wcs = make_simple_wcs();
        let scale = wcs.pixel_scale_arcsec();
        assert!(
            (scale - 1.0).abs() < 0.01,
            "Expected ~1 arcsec/px, got {scale}"
        );
    }

    #[test]
    fn fits_headers_produced() {
        let wcs = make_simple_wcs();
        let headers = wcs.to_fits_headers();

        let keys: Vec<&str> = headers.iter().map(|(k, _)| k.as_str()).collect();
        assert!(keys.contains(&"CRPIX1"));
        assert!(keys.contains(&"CRVAL1"));
        assert!(keys.contains(&"CD1_1"));
        assert!(keys.contains(&"CTYPE1"));
    }

    /// A position on the other half of the sky has no pixel.
    #[test]
    fn a_position_behind_the_tangent_point_is_nan() {
        let wcs = make_simple_wcs();
        for (ra, dec) in [(0.0, -45.0), (0.0, -10.0), (f64::NAN, 10.0), (180.0, f64::NAN)] {
            let (x, y) = wcs.sky_to_pixel(ra, dec);
            assert!(x.is_nan() && y.is_nan(), "{ra} {dec}");
        }
    }

    fn header(wcs: &WcsSolution, key: &str) -> Option<String> {
        wcs.to_fits_headers().into_iter().find(|(k, _)| k == key).map(|(_, v)| v)
    }

    /// The first pixel of a FITS image is pixel 1, of this crate's pixel 0.
    #[test]
    fn the_header_counts_pixels_from_one() {
        let wcs = make_simple_wcs();
        assert_eq!(header(&wcs, "CRPIX1").unwrap().parse(), Ok(513.5));
        assert_eq!(header(&wcs, "CRPIX2").unwrap().parse(), Ok(513.5));
    }

    /// The header states the transform the solution applies, linear terms of `AP` / `BP` included.
    #[test]
    fn every_term_of_the_reverse_polynomial_is_applied_and_written() {
        let mut ap = SipCoefficients::new(2);
        (ap.coeffs[0][0], ap.coeffs[1][0], ap.coeffs[2][0]) = (0.25, 0.5, 1e-6);
        let wcs = WcsSolution { sip_reverse: Some((ap, SipCoefficients::new(2))), ..make_simple_wcs() };
        let (ra, dec) = wcs.pixel_to_sky(532.5, 512.5);
        let (x, y) = wcs.sky_to_pixel(ra, dec);
        assert!((x - (532.5 + 0.25 + 0.5 * 20.0 + 1e-6 * 400.0)).abs() < 1e-6 && (y - 512.5).abs() < 1e-6, "{x} {y}");
        for key in ["AP_0_0", "AP_1_0", "AP_2_0"] {
            assert!(header(&wcs, key).is_some(), "{key}");
        }
        assert_eq!(header(&wcs, "CTYPE1").as_deref(), Some("'RA---TAN-SIP'"));
    }

    /// An order above the table's 5 (the fields are public) reads the table there is.
    #[test]
    fn an_order_above_five_does_not_panic() {
        let mut coeffs = [[0.0; 6]; 6];
        coeffs[2][0] = 1e-6;
        let sip = || SipCoefficients { order: 9, coeffs };
        assert!((sip().evaluate(100.0, 3.0) - 0.01).abs() < 1e-15);
        let wcs = WcsSolution { sip_forward: Some((sip(), sip())), sip_reverse: Some((sip(), sip())), ..make_simple_wcs() };
        assert_eq!(header(&wcs, "A_ORDER").as_deref(), Some("5"));
        assert!(wcs.pixel_to_sky(600.0, 600.0).0.is_finite());
    }
}
