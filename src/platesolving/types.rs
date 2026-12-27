//! The types the plate-solving modules share.

/// A star from a reference catalog, with epoch-corrected coordinates.
#[derive(Clone, Debug)]
pub struct CatalogStar {
    /// Right ascension in degrees (epoch-corrected).
    pub ra: f64,
    /// Declination in degrees (epoch-corrected).
    pub dec: f64,
    /// Apparent magnitude.
    pub mag: f32,
}

/// A catalog star projected onto a gnomonic tangent plane.
#[derive(Clone, Debug)]
pub struct ProjectedStar {
    /// Tangent plane coordinate (radians).
    pub xi: f64,
    /// Tangent plane coordinate (radians).
    pub eta: f64,
    /// Apparent magnitude.
    pub mag: f32,
    /// Original RA in degrees.
    pub ra: f64,
    /// Original Dec in degrees.
    pub dec: f64,
}

/// A matched pair: image star index to catalog star index.
#[derive(Clone, Debug)]
pub struct StarMatch {
    pub image_idx: usize,
    pub catalog_idx: usize,
    pub residual_px: f64,
}

/// Hints for the plate solver derived from FITS headers or user input.
#[derive(Clone, Debug, Default)]
pub struct SolveHints {
    /// Approximate RA of field center in degrees.
    pub ra: Option<f64>,
    /// Approximate Dec of field center in degrees.
    pub dec: Option<f64>,
    /// Approximate field of view in degrees.
    pub fov_deg: Option<f64>,
    /// Approximate rotation angle in degrees.
    pub rotation: Option<f64>,
    /// Expected pixel scale in arcseconds per pixel.
    pub pixel_scale_arcsec: Option<f64>,
}

/// Settings for a matcher you write yourself. Nothing in this crate reads them:
/// [`build_quads`](super::pattern_matcher::build_quads) and [`match_quads`](super::pattern_matcher::match_quads) take their
/// settings as arguments.
#[derive(Clone, Debug)]
pub struct PatternMatcherConfig {
    /// Maximum number of brightest stars to use.
    pub max_stars: usize,
    /// Tolerance on the distance ratios.
    pub hash_tolerance: f64,
    /// Expected scale, arcsec per pixel.
    pub scale_hint: Option<f64>,
    /// Look in the neighbouring hash bins too, for a matcher that uses a hash table.
    pub multi_probe: bool,
}

impl Default for PatternMatcherConfig {
    fn default() -> Self {
        Self {
            max_stars: 100,
            hash_tolerance: 0.01,
            scale_hint: None,
            multi_probe: true,
        }
    }
}

/// Configuration for RANSAC outlier rejection.
#[derive(Clone, Debug)]
pub struct RansacConfig {
    /// Inlier distance threshold in pixels.
    pub threshold_px: f64,
    /// Maximum iterations.
    pub max_iterations: u32,
    /// Minimum inlier count to accept.
    pub min_inliers: usize,
}

impl Default for RansacConfig {
    fn default() -> Self {
        Self {
            threshold_px: 2.5,
            max_iterations: 100,
            min_inliers: 6,
        }
    }
}

/// Transform model to fit.
#[derive(Clone, Debug)]
pub enum FitModel {
    /// 6-parameter affine transform.
    Affine,
    /// 8-parameter projective (homography) transform.
    Projective,
    /// SIP polynomial distortion correction.
    Sip { order: u8 },
}

/// SIP polynomial coefficients (max order 5).
#[derive(Clone, Debug)]
pub struct SipCoefficients {
    /// The highest `i + j`; a number above 5 counts as 5, the size of the table.
    pub order: u8,
    /// `coeffs[i][j]` belongs to `u^i·v^j`.
    pub coeffs: [[f64; 6]; 6],
}

impl SipCoefficients {
    /// All-zero coefficients.
    ///
    /// # Panics
    /// When `order` is above 5.
    pub fn new(order: u8) -> Self {
        assert!(order <= 5, "SIP order must be <= 5");
        Self {
            order,
            coeffs: [[0.0; 6]; 6],
        }
    }

    /// The polynomial at `(u, v)`: the sum of `coeffs[i][j]·u^i·v^j` over `i + j <= order`, constant and linear terms
    /// included. The SIP convention has none of these in `A` and `B`, but `AP` and `BP` may hold them.
    pub fn evaluate(&self, u: f64, v: f64) -> f64 {
        let mut result = 0.0;
        for (i, j) in sip_terms(self.table_order()) {
            result += self.coeffs[i][j] * u.powi(i as i32) * v.powi(j as i32);
        }
        result
    }

    /// `order`, at most 5: the fields are public and the table holds no more.
    pub(super) fn table_order(&self) -> usize {
        usize::from(self.order.min(5))
    }
}

/// The powers `(i, j)` of a polynomial of this order: every `i + j <= order`.
pub(super) fn sip_terms(order: usize) -> impl Iterator<Item = (usize, usize)> {
    (0..=order).flat_map(move |i| (0..=order - i).map(move |j| (i, j)))
}

/// A star detected in an image, in pixels.
#[derive(Clone, Debug)]
pub struct ImageStar {
    /// Centroid X in pixels (subpixel).
    pub x: f64,
    /// Centroid Y in pixels (subpixel).
    pub y: f64,
    /// Total flux (for brightness sorting).
    pub flux: f64,
}
