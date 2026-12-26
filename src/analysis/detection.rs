//! A detected star and its shape from stamp moments: what `adaptive_detection` lists.

/// A detected star candidate before metric computation.
#[derive(Clone)]
pub struct DetectedStar {
    /// Intensity-weighted centroid X (subpixel).
    pub x: f32,
    /// Intensity-weighted centroid Y (subpixel).
    pub y: f32,
    /// Background-subtracted peak value.
    pub peak: f32,
    /// Total background-subtracted flux.
    pub flux: f32,
    /// Eccentricity from stamp-based moments (0 = round, approaching 1 = elongated).
    pub eccentricity: f32,
}

/// Eccentricity of one detection, from intensity-weighted
/// second moments over a stamp around `(cx_i, cy_i)`.
///
/// `0` is round and values approaching `1` are a streak. Cheap enough to run
/// for every detection — one pass over a small stamp — and, unlike a PSF fit,
/// it always produces an answer: a consumer that has to tell a star from a
/// trail cannot depend on a fit that declines exactly on the frames where the
/// distinction matters.
pub(crate) fn shape_from_moments(
    data: &[f32],
    width: usize,
    cx_i: i32,
    cy_i: i32,
    stamp_r: i32,
    threshold: f32,
    bg_at: &dyn Fn(usize, usize) -> f32,
) -> f32 {
    let mut sf = 0.0_f64;
    let mut six = 0.0_f64;
    let mut siy = 0.0_f64;
    let mut sixx = 0.0_f64;
    let mut siyy = 0.0_f64;
    let mut sixy = 0.0_f64;
    for dy in -stamp_r..=stamp_r {
        let py = (cy_i + dy) as usize;
        for dx in -stamp_r..=stamp_r {
            let px = (cx_i + dx) as usize;
            let bg = bg_at(px, py);
            let v = data[py * width + px] - bg;
            if v <= threshold {
                continue;
            }
            let v = v as f64;
            sf += v;
            six += v * px as f64;
            siy += v * py as f64;
            sixx += v * (px as f64) * (px as f64);
            siyy += v * (py as f64) * (py as f64);
            sixy += v * (px as f64) * (py as f64);
        }
    }
    if sf <= 1e-10 {
        return 0.0;
    }
    let icx = six / sf;
    let icy = siy / sf;
    let mxx = sixx / sf - icx * icx;
    let myy = siyy / sf - icy * icy;
    let mxy = sixy / sf - icx * icy;
    let trace = mxx + myy;
    let det = mxx * myy - mxy * mxy;
    let disc = (trace * trace - 4.0 * det).max(0.0);
    let l1 = (trace + disc.sqrt()) * 0.5;
    let l2 = (trace - disc.sqrt()) * 0.5;
    if l1 > 0.0 {
        (1.0 - l2 / l1).max(0.0).sqrt() as f32
    } else {
        0.0
    }
}
