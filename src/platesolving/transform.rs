//! Least-squares transforms from matched pairs.
//!
//! # References
//!
//! - M. R. Calabretta and E. W. Greisen, "Representations of celestial coordinates in FITS", *Astronomy & Astrophysics* 395
//!   (2002), 1077-1122: the CD matrix and the TAN projection.
//! - D. L. Shupe, M. Moshir, J. Li, D. Makovoz, R. Narron and R. N. Hook, "The SIP Convention for Representing Distortion in
//!   FITS Image Headers", *Astronomical Data Analysis Software and Systems XIV*, ASP Conference Series 347 (2005), 491-495.
//! - G. H. Golub and C. F. Van Loan, *Matrix Computations*, 4th edition (2013), section 5.5: least squares and rank by the
//!   singular value decomposition, columns brought to unit length first.

use nalgebra::{DMatrix, DVector, Dyn, SVD};

use crate::platesolving::projection::GnomonicProjection;
use crate::platesolving::types::{sip_terms, FitModel, SipCoefficients};
use crate::platesolving::wcs::WcsSolution;

/// Fits coordinate transforms from matched star pairs.
pub struct TransformFitter;

/// Result of a pixel-to-pixel transform fit (for registration, no sky coords).
#[derive(Clone, Debug)]
pub struct PixelTransform {
    pub model: FitModel,
    pub params: Vec<f64>,
}

impl PixelTransform {
    /// Transform a source pixel to target pixel coordinates.
    pub fn transform(&self, x: f64, y: f64) -> (f64, f64) {
        match self.model {
            FitModel::Affine => {
                // params: [a, b, tx, c, d, ty]
                let xp = self.params[0] * x + self.params[1] * y + self.params[2];
                let yp = self.params[3] * x + self.params[4] * y + self.params[5];
                (xp, yp)
            }
            FitModel::Projective => {
                // params: [h11, h12, h13, h21, h22, h23, h31, h32] (h33=1)
                let w = self.params[6] * x + self.params[7] * y + 1.0;
                let xp = (self.params[0] * x + self.params[1] * y + self.params[2]) / w;
                let yp = (self.params[3] * x + self.params[4] * y + self.params[5]) / w;
                (xp, yp)
            }
            FitModel::Sip { .. } => {
                // SIP only applies to WCS, not pixel transforms
                (x, y)
            }
        }
    }
}

impl TransformFitter {
    /// Fit a WCS solution from matched pixel↔sky pairs.
    ///
    /// `pairs`: (pixel_x, pixel_y) → (ra_deg, dec_deg)
    /// `model`: which transform model to fit
    /// `image_center`: (cx, cy) pixel coords of image center (used as CRPIX), 0-based like the positions
    ///
    /// The stars may stand anywhere in the frame: `CRVAL` is fitted with the rest. A WCS has no projective model, so
    /// [`FitModel::Projective`] gives the affine one. The order of [`FitModel::Sip`] is brought to 2..=5, and with fewer pairs
    /// than its terms from order 2 up and four more (7, 11, 16, 22 pairs for the orders 2 to 5) the solution is the affine
    /// one: `sip_forward` is then `None`.
    ///
    /// An error for fewer than 3 pairs, for a coordinate that is not finite, for a pair 90 degrees or more from the others,
    /// and for stars that fix no transform (all on one line).
    pub fn fit_wcs(
        pairs: &[((f64, f64), (f64, f64))],
        model: FitModel,
        image_center: (f64, f64),
    ) -> Result<WcsSolution, String> {
        if pairs.len() < 3 {
            return Err("Need at least 3 matched pairs for WCS fit".to_string());
        }
        let order = match model {
            FitModel::Affine | FitModel::Projective => 1,
            FitModel::Sip { order } => {
                let order = usize::from(order.clamp(2, 5));
                let distortion_terms = sip_terms(order).count() - 3;
                if pairs.len() < distortion_terms + 4 { 1 } else { order }
            }
        };

        // Tangent-plane coordinates as one polynomial of the pixel offsets, linear and higher terms fitted together: a
        // distortion has a linear part of its own, so a CD matrix fitted first and kept would spoil the rest.
        let offsets: Vec<(f64, f64)> =
            pairs.iter().map(|&((x, y), _)| (x - image_center.0, y - image_center.1)).collect();
        let fit = LeastSquares::polynomial(&offsets, order).ok_or("The stars do not fix a transform (all on one line?)")?;

        // CRVAL is the sky at the image centre: the constant term says how far the tangent point is from it. Each round
        // moves the tangent point there; the first starts at the mean direction of the stars.
        let mut crval = mean_direction(pairs).ok_or("The sky positions have no common direction")?;
        for _ in 0..20 {
            let mut xi = DVector::zeros(pairs.len());
            let mut eta = DVector::zeros(pairs.len());
            for (i, &(_, (ra, dec))) in pairs.iter().enumerate() {
                (xi[i], eta[i]) = GnomonicProjection::project(ra, dec, crval.0, crval.1)
                    .ok_or("A sky position is 90 degrees or more from the others")?;
            }
            let (xi, eta) = (fit.solve(&xi)?, fit.solve(&eta)?);
            // 1e-12 radian is 0.0000002 arcsec
            if xi[0].hypot(eta[0]) < 1e-12 {
                return solution(&xi, &eta, &offsets, order, image_center, crval);
            }
            crval = GnomonicProjection::tangent_to_sky(xi[0], eta[0], crval.0, crval.1);
        }
        Err("The WCS fit did not settle".to_string())
    }

    /// Fit a pixel-to-pixel transform from matched pairs (for registration).
    pub fn fit_pixel(
        pairs: &[((f64, f64), (f64, f64))],
        model: FitModel,
    ) -> Result<PixelTransform, String> {
        match model {
            FitModel::Affine => fit_affine_pixel(pairs),
            FitModel::Projective => fit_projective_pixel(pairs),
            FitModel::Sip { .. } => {
                Err("SIP model only applies to WCS fitting, not pixel transforms".to_string())
            }
        }
    }
}

/// A least-squares problem ready to be solved for several right-hand sides.
pub(super) struct LeastSquares {
    svd: SVD<f64, Dyn, Dyn>,
    /// The length each column had.
    lengths: Vec<f64>,
}

impl LeastSquares {
    /// `None` when the columns do not fix a solution: fewer rows than columns, a value that is not finite, or columns that
    /// depend on each other to 1e-10 of their size. Over a frame of 10000 pixels that is stars within a millionth of a pixel
    /// of one line, which no measured positions are.
    pub(super) fn new(mut a: DMatrix<f64>) -> Option<Self> {
        if a.nrows() < a.ncols() {
            return None;
        }
        let mut lengths = Vec::with_capacity(a.ncols());
        for mut column in a.column_iter_mut() {
            let length = column.norm();
            if !(length.is_finite() && length > 0.0) {
                return None;
            }
            column /= length;
            lengths.push(length);
        }
        let svd = a.svd(true, true);
        (svd.singular_values.min() > 1e-10 * svd.singular_values.max()).then_some(LeastSquares { svd, lengths })
    }

    /// A polynomial of all powers up to `order` in the points, its coefficients in the order of [`sip_terms`].
    fn polynomial(points: &[(f64, f64)], order: usize) -> Option<Self> {
        let terms: Vec<_> = sip_terms(order).collect();
        Self::new(DMatrix::from_fn(points.len(), terms.len(), |row, col| {
            let ((u, v), (i, j)) = (points[row], terms[col]);
            u.powi(i as i32) * v.powi(j as i32)
        }))
    }

    fn solve(&self, b: &DVector<f64>) -> Result<Vec<f64>, String> {
        if b.iter().any(|v| !v.is_finite()) {
            return Err("A coordinate is not finite".to_string());
        }
        let x = self.svd.solve(b, 0.0)?;
        Ok(x.iter().zip(&self.lengths).map(|(x, length)| x / length).collect())
    }
}

/// The mean direction of the sky positions, RA and Dec in degrees. Medians of RA and of Dec would be two stars' coordinates,
/// and nowhere near the field over RA 0 or at a pole.
fn mean_direction(pairs: &[((f64, f64), (f64, f64))]) -> Option<(f64, f64)> {
    let mut sum = [0.0f64; 3];
    for &(_, (ra, dec)) in pairs {
        let ((sin_ra, cos_ra), (sin_dec, cos_dec)) = (ra.to_radians().sin_cos(), dec.to_radians().sin_cos());
        for (s, v) in sum.iter_mut().zip([cos_dec * cos_ra, cos_dec * sin_ra, sin_dec]) {
            *s += v;
        }
    }
    let [x, y, z] = sum;
    let length = x.hypot(y).hypot(z);
    (length > 1e-6 * pairs.len() as f64).then(|| (y.atan2(x).to_degrees(), z.atan2(x.hypot(y)).to_degrees()))
}

/// The WCS of a fitted polynomial, `xi` and `eta` in radians in the order of [`sip_terms`]: its linear part is the CD matrix,
/// and the higher terms brought back through the inverse of that matrix are `A` and `B`.
fn solution(
    xi: &[f64],
    eta: &[f64],
    offsets: &[(f64, f64)],
    order: usize,
    crpix: (f64, f64),
    crval: (f64, f64),
) -> Result<WcsSolution, String> {
    let mut cd = [[0.0; 2]; 2];
    for ((_, j), (xi, eta)) in sip_terms(order).zip(xi.iter().zip(eta)).filter(|((i, j), _)| i + j == 1) {
        // (1, 0) is the column of u, (0, 1) that of v
        (cd[0][j], cd[1][j]) = (xi.to_degrees(), eta.to_degrees());
    }
    let det = cd[0][0] * cd[1][1] - cd[0][1] * cd[1][0];
    let size: f64 = cd.iter().flatten().map(|v| v * v).sum();
    if !(det.abs() > 1e-10 * size) {
        return Err("Singular CD matrix: the sky positions lie on one line".to_string());
    }
    let mut wcs = WcsSolution { crpix, crval, cd, sip_forward: None, sip_reverse: None };
    if order < 2 {
        return Ok(wcs);
    }

    let mut a = SipCoefficients::new(order as u8);
    let mut b = SipCoefficients::new(order as u8);
    for ((i, j), (xi, eta)) in sip_terms(order).zip(xi.iter().zip(eta)).filter(|((i, j), _)| i + j >= 2) {
        let (xi, eta) = (xi.to_degrees(), eta.to_degrees());
        a.coeffs[i][j] = (cd[1][1] * xi - cd[0][1] * eta) / det;
        b.coeffs[i][j] = (cd[0][0] * eta - cd[1][0] * xi) / det;
    }
    wcs.sip_reverse = Some(reverse_sip(&a, &b, offsets, order)?);
    wcs.sip_forward = Some((a, b));
    Ok(wcs)
}

/// `AP` and `BP`, the way back: fitted on a grid over the area of the stars taken through `A` and `B`.
fn reverse_sip(
    a: &SipCoefficients,
    b: &SipCoefficients,
    offsets: &[(f64, f64)],
    order: usize,
) -> Result<(SipCoefficients, SipCoefficients), String> {
    const SIDE: usize = 20;
    let range = |of: fn(&(f64, f64)) -> f64| {
        let values = offsets.iter().map(of);
        (values.clone().fold(f64::INFINITY, f64::min), values.fold(f64::NEG_INFINITY, f64::max))
    };
    let (us, vs) = (range(|p| p.0), range(|p| p.1));
    let at = |(low, high): (f64, f64), k: usize| low + (high - low) * k as f64 / (SIDE - 1) as f64;
    let detected: Vec<(f64, f64)> = (0..SIDE * SIDE).map(|k| (at(us, k % SIDE), at(vs, k / SIDE))).collect();
    let ideal: Vec<(f64, f64)> = detected.iter().map(|&(u, v)| (u + a.evaluate(u, v), v + b.evaluate(u, v))).collect();

    let fit = LeastSquares::polynomial(&ideal, order).ok_or("Singular matrix in the reverse SIP fit")?;
    let table = |of: fn(&(f64, f64)) -> f64| -> Result<SipCoefficients, String> {
        let shifts = DVector::from_iterator(ideal.len(), detected.iter().zip(&ideal).map(|(d, i)| of(d) - of(i)));
        let mut sip = SipCoefficients::new(order as u8);
        for ((i, j), c) in sip_terms(order).zip(fit.solve(&shifts)?) {
            sip.coeffs[i][j] = c;
        }
        Ok(sip)
    };
    Ok((table(|p| p.0)?, table(|p| p.1)?))
}

/// Fit an affine pixel-to-pixel transform.
fn fit_affine_pixel(
    pairs: &[((f64, f64), (f64, f64))],
) -> Result<PixelTransform, String> {
    if pairs.len() < 3 {
        return Err("Need at least 3 pairs for affine fit".to_string());
    }

    let n = pairs.len();
    let mut a_mat = DMatrix::zeros(2 * n, 6);
    let mut b_vec = DVector::zeros(2 * n);

    for (i, ((sx, sy), (tx, ty))) in pairs.iter().enumerate() {
        a_mat[(2 * i, 0)] = *sx;
        a_mat[(2 * i, 1)] = *sy;
        a_mat[(2 * i, 2)] = 1.0;
        b_vec[2 * i] = *tx;

        a_mat[(2 * i + 1, 3)] = *sx;
        a_mat[(2 * i + 1, 4)] = *sy;
        a_mat[(2 * i + 1, 5)] = 1.0;
        b_vec[2 * i + 1] = *ty;
    }

    let x = LeastSquares::new(a_mat).ok_or("Singular matrix in affine pixel fit")?.solve(&b_vec)?;

    Ok(PixelTransform {
        model: FitModel::Affine,
        params: x,
    })
}

/// Fit a projective (homography) pixel-to-pixel transform.
fn fit_projective_pixel(
    pairs: &[((f64, f64), (f64, f64))],
) -> Result<PixelTransform, String> {
    if pairs.len() < 4 {
        return Err("Need at least 4 pairs for projective fit".to_string());
    }

    let n = pairs.len();
    // Each pair gives 2 equations in 8 unknowns (h33 = 1):
    // tx = (h11*sx + h12*sy + h13) / (h31*sx + h32*sy + 1)
    // ty = (h21*sx + h22*sy + h23) / (h31*sx + h32*sy + 1)
    //
    // Rearranged:
    // h11*sx + h12*sy + h13 - h31*sx*tx - h32*sy*tx = tx
    // h21*sx + h22*sy + h23 - h31*sx*ty - h32*sy*ty = ty
    let mut a_mat = DMatrix::zeros(2 * n, 8);
    let mut b_vec = DVector::zeros(2 * n);

    for (i, ((sx, sy), (tx, ty))) in pairs.iter().enumerate() {
        a_mat[(2 * i, 0)] = *sx;
        a_mat[(2 * i, 1)] = *sy;
        a_mat[(2 * i, 2)] = 1.0;
        a_mat[(2 * i, 6)] = -sx * tx;
        a_mat[(2 * i, 7)] = -sy * tx;
        b_vec[2 * i] = *tx;

        a_mat[(2 * i + 1, 3)] = *sx;
        a_mat[(2 * i + 1, 4)] = *sy;
        a_mat[(2 * i + 1, 5)] = 1.0;
        a_mat[(2 * i + 1, 6)] = -sx * ty;
        a_mat[(2 * i + 1, 7)] = -sy * ty;
        b_vec[2 * i + 1] = *ty;
    }

    let x = LeastSquares::new(a_mat).ok_or("Singular matrix in projective fit")?.solve(&b_vec)?;

    Ok(PixelTransform {
        model: FitModel::Projective,
        params: x,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn affine_wcs_fit_simple() {
        // Generate synthetic star pairs with a known WCS
        let ra0 = 180.0;
        let dec0 = 45.0;
        let pixel_scale_deg = 1.0 / 3600.0; // 1 arcsec/px
        let image_center = (512.5, 512.5);

        // Ground truth CD matrix (no rotation)
        let cd = [[pixel_scale_deg, 0.0], [0.0, pixel_scale_deg]];

        // Generate pairs
        let mut pairs = Vec::new();
        let offsets = [
            (-200.0, -200.0),
            (200.0, -200.0),
            (-200.0, 200.0),
            (200.0, 200.0),
            (0.0, 0.0),
            (100.0, -100.0),
            (-150.0, 50.0),
        ];

        for (dx, dy) in &offsets {
            let px = image_center.0 + dx;
            let py = image_center.1 + dy;
            let u = px - image_center.0;
            let v = py - image_center.1;
            let xi_deg: f64 = cd[0][0] * u + cd[0][1] * v;
            let eta_deg: f64 = cd[1][0] * u + cd[1][1] * v;
            let (ra, dec) = GnomonicProjection::tangent_to_sky(
                xi_deg.to_radians(),
                eta_deg.to_radians(),
                ra0,
                dec0,
            );
            pairs.push(((px, py), (ra, dec)));
        }

        let wcs =
            TransformFitter::fit_wcs(&pairs, FitModel::Affine, image_center).unwrap();

        // Check recovered CD matrix
        for i in 0..2 {
            for j in 0..2 {
                assert!(
                    (wcs.cd[i][j] - cd[i][j]).abs() < 1e-12,
                    "CD[{i}][{j}]: expected {}, got {}",
                    cd[i][j],
                    wcs.cd[i][j]
                );
            }
        }

        // Check pixel_to_sky roundtrip
        let (ra, dec) = wcs.pixel_to_sky(600.0, 400.0);
        let (x_back, y_back) = wcs.sky_to_pixel(ra, dec);
        assert!((x_back - 600.0).abs() < 0.01);
        assert!((y_back - 400.0).abs() < 0.01);
    }

    #[test]
    fn affine_wcs_fit_rotated() {
        let ra0 = 83.6;
        let dec0 = -5.4;
        let pixel_scale_deg = 1.5 / 3600.0;
        let image_center = (2048.0, 2048.0);

        // 30 degree rotation
        let angle = 30.0f64.to_radians();
        let cd = [
            [
                pixel_scale_deg * angle.cos(),
                -pixel_scale_deg * angle.sin(),
            ],
            [
                pixel_scale_deg * angle.sin(),
                pixel_scale_deg * angle.cos(),
            ],
        ];

        let mut pairs = Vec::new();
        for dx in [-500.0, 0.0, 500.0] {
            for dy in [-500.0, 0.0, 500.0] {
                let px = image_center.0 + dx;
                let py = image_center.1 + dy;
                let u = px - image_center.0;
                let v = py - image_center.1;
                let xi_deg = cd[0][0] * u + cd[0][1] * v;
                let eta_deg = cd[1][0] * u + cd[1][1] * v;
                let (ra, dec) = GnomonicProjection::tangent_to_sky(
                    xi_deg.to_radians(),
                    eta_deg.to_radians(),
                    ra0,
                    dec0,
                );
                pairs.push(((px, py), (ra, dec)));
            }
        }

        let wcs =
            TransformFitter::fit_wcs(&pairs, FitModel::Affine, image_center).unwrap();

        for i in 0..2 {
            for j in 0..2 {
                assert!(
                    (wcs.cd[i][j] - cd[i][j]).abs() < 1e-10,
                    "CD[{i}][{j}]: expected {}, got {}",
                    cd[i][j],
                    wcs.cd[i][j]
                );
            }
        }
    }

    #[test]
    fn affine_pixel_fit() {
        // Known affine: x' = 2x + 0.1y + 10, y' = -0.1x + 2y + 20
        let pairs: Vec<((f64, f64), (f64, f64))> = vec![
            ((0.0, 0.0), (10.0, 20.0)),
            ((100.0, 0.0), (210.0, 10.0)),
            ((0.0, 100.0), (20.0, 220.0)),
            ((100.0, 100.0), (220.0, 210.0)),
            ((50.0, 50.0), (115.0, 115.0)),
        ];

        let t = TransformFitter::fit_pixel(&pairs, FitModel::Affine).unwrap();

        let (xp, yp) = t.transform(75.0, 25.0);
        let expected_x = 2.0 * 75.0 + 0.1 * 25.0 + 10.0;
        let expected_y = -0.1 * 75.0 + 2.0 * 25.0 + 20.0;
        assert!((xp - expected_x).abs() < 0.01);
        assert!((yp - expected_y).abs() < 0.01);
    }

    #[test]
    fn sip_reduces_distortion_residuals() {
        // Synthetic field with realistic barrel distortion.
        // Setup: true sky positions → linear CD → undistorted pixels → apply distortion → detected pixels.
        // The fitter receives (detected_pixel, sky_position) pairs and should recover the distortion.
        let ra0 = 180.0;
        let dec0 = 45.0;
        let pixel_scale_deg = 2.0 / 3600.0; // 2 arcsec/px
        let image_center = (2048.0, 2048.0);
        let cd = [[pixel_scale_deg, 0.0], [0.0, pixel_scale_deg]];

        // Realistic barrel distortion: ~0.5% at corners of a 4096x4096 sensor
        let k = 3e-10;

        // Generate a grid of sky positions and their distorted pixel positions
        let mut pairs = Vec::new();
        for dx_step in -5..=5 {
            for dy_step in -5..=5 {
                // Undistorted pixel offsets
                let u_true = dx_step as f64 * 350.0;
                let v_true = dy_step as f64 * 350.0;

                // Sky position from undistorted pixels via CD (ground truth)
                let xi_deg = cd[0][0] * u_true + cd[0][1] * v_true;
                let eta_deg = cd[1][0] * u_true + cd[1][1] * v_true;
                let (ra, dec) = GnomonicProjection::tangent_to_sky(
                    xi_deg.to_radians(),
                    eta_deg.to_radians(),
                    ra0, dec0,
                );

                // Apply barrel distortion to get detected pixel positions
                let r2 = u_true * u_true + v_true * v_true;
                let u_detected = u_true * (1.0 + k * r2);
                let v_detected = v_true * (1.0 + k * r2);
                let px = image_center.0 + u_detected;
                let py = image_center.1 + v_detected;

                pairs.push(((px, py), (ra, dec)));
            }
        }

        let wcs_affine =
            TransformFitter::fit_wcs(&pairs, FitModel::Affine, image_center).unwrap();
        let wcs_sip =
            TransformFitter::fit_wcs(&pairs, FitModel::Sip { order: 3 }, image_center).unwrap();

        // Evaluate at corners: compute pixel_to_sky error vs ground truth
        let test_offsets = [(-1800.0, -1800.0), (1800.0, -1800.0), (-1800.0, 1800.0), (1800.0, 1800.0)];

        let mut rms_affine = 0.0;
        let mut rms_sip = 0.0;

        for &(u_true, v_true) in &test_offsets {
            let xi_deg = cd[0][0] * u_true + cd[0][1] * v_true;
            let eta_deg = cd[1][0] * u_true + cd[1][1] * v_true;
            let (ra_true, dec_true) = GnomonicProjection::tangent_to_sky(
                xi_deg.to_radians(), eta_deg.to_radians(), ra0, dec0,
            );

            let r2 = u_true * u_true + v_true * v_true;
            let px = image_center.0 + u_true * (1.0 + k * r2);
            let py = image_center.1 + v_true * (1.0 + k * r2);

            let (ra_a, dec_a) = wcs_affine.pixel_to_sky(px, py);
            let err_a = ((ra_a - ra_true).powi(2) + (dec_a - dec_true).powi(2)).sqrt() * 3600.0;
            rms_affine += err_a * err_a;

            let (ra_s, dec_s) = wcs_sip.pixel_to_sky(px, py);
            let err_s = ((ra_s - ra_true).powi(2) + (dec_s - dec_true).powi(2)).sqrt() * 3600.0;
            rms_sip += err_s * err_s;
        }

        rms_affine = (rms_affine / 4.0).sqrt();
        rms_sip = (rms_sip / 4.0).sqrt();

        assert!(
            wcs_sip.sip_forward.is_some(),
            "SIP forward polynomials should be present"
        );
        assert!(
            rms_sip < rms_affine,
            "SIP should reduce corner residuals: affine={rms_affine:.4}\" vs sip={rms_sip:.4}\""
        );
    }

    type Pairs = Vec<((f64, f64), (f64, f64))>;

    /// The sky position of a tangent-plane point (degrees), by unit vectors: the truth, not this crate's projection.
    fn sky_of(xi: f64, eta: f64, (ra0, dec0): (f64, f64)) -> (f64, f64) {
        let ((sa, ca), (sd, cd)) = (ra0.to_radians().sin_cos(), dec0.to_radians().sin_cos());
        let (xi, eta) = (xi.to_radians(), eta.to_radians());
        let p = [cd * ca - xi * sa - eta * sd * ca, cd * sa + xi * ca - eta * sd * sa, sd + eta * cd];
        (p[1].atan2(p[0]).to_degrees().rem_euclid(360.0), p[2].atan2(p[0].hypot(p[1])).to_degrees())
    }

    /// The angle between two sky positions, arcseconds.
    fn apart(a: (f64, f64), b: (f64, f64)) -> f64 {
        let v = |(ra, dec): (f64, f64)| {
            let ((sa, ca), (sd, cd)) = (ra.to_radians().sin_cos(), dec.to_radians().sin_cos());
            [cd * ca, cd * sa, sd]
        };
        let (a, b) = (v(a), v(b));
        (0..3).map(|k| (a[k] - b[k]).powi(2)).sum::<f64>().sqrt().to_degrees() * 3600.0
    }

    /// 1.5 arcsec per pixel, turned by 20 degrees, east to the left.
    const CD: [[f64; 2]; 2] = {
        let (s, sin, cos) = (1.5 / 3600.0, 0.342_020_143_325_668_7, 0.939_692_620_785_908_4);
        [[-s * cos, s * sin], [s * sin, s * cos]]
    };
    const CENTRE: (f64, f64) = (2047.5, 2047.5);

    /// `n` random stars in the part `x_to` of a 4096 px frame; `bend` moves the offsets before the CD matrix.
    fn field(n: usize, crval: (f64, f64), x_to: f64, bend: impl Fn(f64, f64) -> (f64, f64)) -> Pairs {
        let mut seed = 7u64;
        let mut random = || {
            seed = seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
            (seed >> 11) as f64 / (1u64 << 53) as f64
        };
        (0..n)
            .map(|_| {
                let (x, y) = (random() * x_to, random() * 4096.0);
                let (u, v) = bend(x - CENTRE.0, y - CENTRE.1);
                ((x, y), sky_of(CD[0][0] * u + CD[0][1] * v, CD[1][0] * u + CD[1][1] * v, crval))
            })
            .collect()
    }

    fn worst(wcs: &WcsSolution, pairs: &Pairs) -> (f64, f64) {
        pairs.iter().fold((0.0f64, 0.0f64), |(sky, px), &((x, y), s)| {
            let (bx, by) = wcs.sky_to_pixel(s.0, s.1);
            (sky.max(apart(wcs.pixel_to_sky(x, y), s)), px.max((bx - x).hypot(by - y)))
        })
    }

    /// Stars that stand anywhere give back the solution they were made with, over RA 0 and beside the pole too.
    #[test]
    fn exact_pairs_give_their_own_solution_wherever_the_stars_stand() {
        for crval in [(150.0, 30.0), (0.01, -5.0), (359.99, 60.0), (40.0, 89.95), (200.0, -90.0)] {
            for (n, x_to) in [(3, 4096.0), (30, 4096.0), (300, 4096.0), (40, 2000.0)] {
                let pairs = field(n, crval, x_to, |u, v| (u, v));
                let wcs = TransformFitter::fit_wcs(&pairs, FitModel::Affine, CENTRE).unwrap();
                let (sky, px) = worst(&wcs, &pairs);
                assert!(sky < 1e-5 && px < 1e-5, "{crval:?} n {n}: {sky} arcsec, {px} px");
                assert_eq!(wcs.crpix, CENTRE);
                assert!(apart(wcs.crval, crval) < 1e-4, "{crval:?} n {n}: {:?}", wcs.crval);
                assert!((wcs.pixel_scale_arcsec() - 1.5).abs() < 1e-7, "{crval:?} n {n}");
            }
        }
    }

    /// A distortion that is a SIP polynomial of the fitted order is recovered whole, and the way back holds.
    #[test]
    fn a_sip_fit_recovers_a_distortion_of_its_order() {
        let k = 6.0 / (2048.0f64 * 2048.0 * 2048.0);
        let bend = |u: f64, v: f64| {
            let r2 = u * u + v * v;
            (u + k * u * r2 + 2e-7 * u * v, v + k * v * r2 - 1e-7 * u * u)
        };
        for crval in [(150.0, 30.0), (0.0, 89.5)] {
            for order in [3, 4, 5] {
                let pairs = field(400, crval, 4096.0, bend);
                let wcs = TransformFitter::fit_wcs(&pairs, FitModel::Sip { order }, CENTRE).unwrap();
                let (sky, px) = worst(&wcs, &pairs);
                assert!(sky < 1e-4, "{crval:?} order {order}: {sky} arcsec");
                assert!(px < 0.05, "{crval:?} order {order}: {px} px on the way back");
                let (a, b) = wcs.sip_forward.unwrap();
                assert!((a.coeffs[3][0] / k - 1.0).abs() < 1e-3 && (b.coeffs[2][1] / k - 1.0).abs() < 1e-3, "{a:?}");
                assert_eq!((a.coeffs[0][0], a.coeffs[1][0], a.coeffs[0][1]), (0.0, 0.0, 0.0));
            }
        }
    }

    #[test]
    fn pairs_that_fix_no_solution_are_an_error() {
        let good = field(12, (150.0, 30.0), 4096.0, |u, v| (u, v));
        let fit = |pairs: &Pairs| TransformFitter::fit_wcs(pairs, FitModel::Affine, CENTRE);
        assert!(fit(&good).is_ok());
        for bad in [(f64::NAN, 30.0), (150.0, f64::NAN), (330.0, -30.0)] {
            let mut pairs = good.clone();
            pairs[5].1 = bad;
            assert!(fit(&pairs).is_err(), "{bad:?}");
        }
        let mut pairs = good.clone();
        pairs[5].0 .0 = f64::INFINITY;
        assert!(fit(&pairs).is_err());
        // stars on one line, and stars that are all one star
        let line: Pairs = field(200, (150.0, 30.0), 4096.0, |u, _| (u, 0.4 * u + 11.0))
            .iter()
            .map(|&((x, _), sky)| ((x, 0.4 * (x - CENTRE.0) + 11.0 + CENTRE.1), sky))
            .collect();
        assert!(fit(&line).is_err());
        assert!(fit(&vec![good[0]; 5]).is_err());
        for model in [FitModel::Affine, FitModel::Projective] {
            let row: Pairs = (0..5).map(|i| f64::from(i) * 100.0).map(|x| ((x, 0.7 * x + 3.0), (x + 3.0, 0.7 * x + 1.0))).collect();
            assert!(TransformFitter::fit_pixel(&row, model).is_err());
        }
    }

    /// What the document says of a model that `fit_wcs` does not fit.
    #[test]
    fn a_model_that_cannot_be_fitted_becomes_a_linear_one() {
        let pairs = field(10, (150.0, 30.0), 4096.0, |u, v| (u, v));
        for model in [FitModel::Projective, FitModel::Sip { order: 3 }] {
            assert!(TransformFitter::fit_wcs(&pairs, model, CENTRE).unwrap().sip_forward.is_none());
        }
    }
}
