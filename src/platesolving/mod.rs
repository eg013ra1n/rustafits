//! Building blocks of a plate solver: match star patterns, reject outliers, fit a transform, state the result as a WCS.
//!
//! There is no star catalogue and no solver here: the caller brings the catalogue stars and decides what a solution is.
//! The steps, in order:
//!
//! 1. [`build_quads`] turns a star list into groups of four stars, described by ratios that do not depend on scale or
//!    rotation; [`match_quads`] finds the groups two lists share; [`fit_affine_from_centers`] fits a first transform.
//! 2. [`RansacFilter`] keeps the star pairs that agree on one transform.
//! 3. [`TransformFitter`] fits a [`WcsSolution`] (pixels to sky) or a [`PixelTransform`] (pixels to pixels).
//!
//! [`GnomonicProjection`] projects the sky on a tangent plane, and [`ProperMotionCorrector`] moves a catalogue position to
//! the epoch of the image.

pub mod pattern_matcher;
pub mod projection;
pub mod proper_motion;
pub mod ransac;
pub mod transform;
pub mod types;
pub mod wcs;

pub use pattern_matcher::{
    build_quads, build_quads_multi, fit_affine_from_centers, match_quads, AffineTransform, Quad,
    QuadMatch,
};
pub use projection::GnomonicProjection;
pub use proper_motion::ProperMotionCorrector;
pub use ransac::RansacFilter;
pub use transform::{PixelTransform, TransformFitter};
pub use types::{
    CatalogStar, FitModel, ImageStar, PatternMatcherConfig, ProjectedStar, RansacConfig,
    SipCoefficients, SolveHints, StarMatch,
};
pub use wcs::WcsSolution;
