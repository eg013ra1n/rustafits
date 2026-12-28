//! The seeds that lie on one line of light (Athenaeum #150).
//!
//! Along a trail the filtered plane is a ridge. Noise, and the pixel grid under a slanted ridge, put several local maxima
//! on it, and each became a seed: the pieces hid one another from the fits and passed as stars. [`lines`] finds the
//! maxima that may be such pieces, on the plane they are maxima of. What it finds is a candidate: the fit of the whole
//! decides ([`crate::star_measure::pieces`]).
//!
//! 1. **One object.** The object of a maximum is the connected region around it that stands at half of its height or more:
//!    the half maximum a star's width is defined at. The other maxima in the region are parts of the same light, as in a
//!    tree of isophotes (Rosolowsky et al. 2008). Two equal Gaussian stars of the kernel's width are in one region when they
//!    are less than two widths apart, and the second moments of such a pair are at least 0.39 as wide as long: no line.
//! 2. **As narrow as a star.** A trail is a star's image moved, so it is as wide as a star. The width is read across the
//!    ridge, along the direction of the strongest curvature, at the ridge's own top between the pixels (Steger 1998), and
//!    the median over the region's maxima is taken. A nebula and the core of a cluster are wider. (Trails that are few and
//!    faint give no star width; then every width passes.)
//! 3. **As long as a line.** The length is the region's area over its width, so a bend does not shorten it. The kernel's
//!    width is taken out of both in quadrature, and the object is a line where the fit would call it one: narrower than
//!    [`LINE_RATIO`] of its length.
//!
//! # References
//!
//! - Steger, C. (1998). An Unbiased Detector of Curvilinear Structures. *IEEE Transactions on Pattern Analysis and Machine
//!   Intelligence*, 20(2), 113-125. doi:10.1109/34.659930
//! - Rosolowsky, E. W., Pineda, J. E., Kauffmann, J., & Goodman, A. A. (2008). Structural Analysis of Molecular Clouds:
//!   Dendrograms. *The Astrophysical Journal*, 679(2), 1338-1351. doi:10.1086/587685

use std::collections::HashMap;
use std::f64::consts::FRAC_PI_4;

use rayon::prelude::*;

use super::envelope_floor_factor;
use crate::star_measure::fit::one::LINE_RATIO;
use crate::star_measure::fit::window::HALF_MAX;

/// How far a region is followed from its maximum, cells: the half-size of the widest window a fit has.
const REACH: i64 = HALF_MAX as i64;
/// The step of a width's walk across the ridge, cells.
const WIDTH_STEP: f64 = 0.25;

/// A seed whose light looks like a line, with the fainter seeds on the same light: places in the seed list.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Line {
    pub(crate) head: u32,
    /// In the list's order.
    pub(crate) pieces: Vec<u32>,
}

/// The filtered plane a pass took its maxima from.
pub(super) struct Plane<'a> {
    pub(super) f: &'a [f32],
    pub(super) w: usize,
    pub(super) h: usize,
    /// The kernel's width and the widest star's ([`super::WidthEnvelope`]), cells; `None` when no star's width was read.
    pub(super) fwhm: f64,
    pub(super) widest: Option<f64>,
}

/// The ridge at a cell: its height and place at its own top, across it.
struct Ridge {
    height: f64,
    x: f64,
    y: f64,
    /// The unit vector across the ridge.
    nx: f64,
    ny: f64,
}

impl Plane<'_> {
    /// The ridge at cell `i`: the second-order Taylor polynomial of `ln f` along the direction of its strongest
    /// curvature, its top held inside the cell (Steger 1998). The logarithm makes it exact for a Gaussian. `None` at the
    /// plane's edge, beside a cell that is not positive, and where the plane does not curve down.
    fn ridge(&self, i: usize) -> Option<Ridge> {
        let (x, y) = (i % self.w, i / self.w);
        if x == 0 || y == 0 || x + 1 >= self.w || y + 1 >= self.h {
            return None;
        }
        let mut l = [[0f64; 3]; 3];
        for (j, row) in l.iter_mut().enumerate() {
            for (k, cell) in row.iter_mut().enumerate() {
                let v = f64::from(self.f[(y + j - 1) * self.w + x + k - 1]);
                if !(v > 0.0) {
                    return None;
                }
                *cell = v.ln();
            }
        }
        let (gx, gy) = (0.5 * (l[1][2] - l[1][0]), 0.5 * (l[2][1] - l[0][1]));
        let (xx, yy) = (l[1][2] + l[1][0] - 2.0 * l[1][1], l[2][1] + l[0][1] - 2.0 * l[1][1]);
        let xy = 0.25 * (l[2][2] - l[2][0] - l[0][2] + l[0][0]);
        // the eigenvalue of the Hessian that curves down the most, and its direction
        let curvature = 0.5 * (xx + yy) - (0.5 * (xx - yy)).hypot(xy);
        if !(curvature < 0.0) {
            return None;
        }
        let (ny, nx) = (0.5 * (-2.0 * xy).atan2(yy - xx)).sin_cos();
        let slope = gx * nx + gy * ny;
        let inside = 0.5 / nx.abs().max(ny.abs());
        let t = (-slope / curvature).clamp(-inside, inside);
        let height = f64::from(self.f[i]) * (slope * t + 0.5 * curvature * t * t).exp();
        Some(Ridge { height, x: x as f64 + t * nx, y: y as f64 + t * ny, nx, ny })
    }

    /// The plane between its cells (bilinear); `None` off the plane.
    fn at(&self, x: f64, y: f64) -> Option<f64> {
        let (x0, y0) = (x.floor(), y.floor());
        if x0 < 0.0 || y0 < 0.0 || x0 as usize + 1 >= self.w || y0 as usize + 1 >= self.h {
            return None;
        }
        let (i, a, b) = (y0 as usize * self.w + x0 as usize, x - x0, y - y0);
        let row = |i: usize| f64::from(self.f[i]) * (1.0 - a) + f64::from(self.f[i + 1]) * a;
        Some(row(i) * (1.0 - b) + row(i + self.w) * b)
    }

    /// The ridge's full width at half of its height; `None` when a side does not fall to it within `most` cells.
    fn width(&self, r: &Ridge, most: f64) -> Option<f64> {
        let half = 0.5 * r.height;
        let side = |sign: f64| -> Option<f64> {
            let (mut before, mut d) = (r.height, WIDTH_STEP);
            while d <= most {
                let v = self.at(r.x + sign * d * r.nx, r.y + sign * d * r.ny)?;
                if v < half {
                    return Some(d - WIDTH_STEP * (half - v) / (before - v));
                }
                (before, d) = (v, d + WIDTH_STEP);
            }
            None
        };
        Some(side(1.0)? + side(-1.0)?)
    }
}

/// The buffers a region is followed with, one set per worker.
struct Scratch {
    seen: Vec<u32>,
    stamp: u32,
    open: Vec<(i64, i64)>,
}

/// The lines among the maxima `cells` (each seed's cell, in the list's order) that hold a fainter seed besides their own.
/// `level(i)` is the detection level at cell `i`: a region that reaches below it is not followed.
pub(super) fn lines(p: &Plane, cells: &[usize], level: impl Fn(usize) -> f64 + Sync) -> Vec<Line> {
    let seed_at: HashMap<usize, u32> = cells.iter().enumerate().map(|(i, &c)| (c, i as u32)).collect();
    // with no star width to hold a line to, the fit alone says what is one
    let widest = p.widest.map_or(REACH as f64, |w| w.hypot(p.fwhm));
    let ridges: Vec<Option<(f64, f64)>> = cells
        .par_iter()
        .map(|&c| p.ridge(c).and_then(|r| p.width(&r, widest).map(|w| (r.height, w))))
        .collect();
    let side = 2 * REACH + 1;
    let scratch = || Scratch { seen: vec![0; (side * side) as usize], stamp: 0, open: Vec::new() };
    let line = |s: &mut Scratch, head: usize| -> Option<Line> {
        let (height, _) = ridges[head]?;
        let (c, half) = (cells[head], 0.5 * height);
        if !(half >= level(c)) {
            return None;
        }
        let (cx, cy) = ((c % p.w) as i64, (c / p.w) as i64);
        s.stamp += 1;
        s.open.push((0, 0));
        s.seen[(REACH * side + REACH) as usize] = s.stamp;
        let (mut area, mut members) = (0usize, Vec::new());
        while let Some((dx, dy)) = s.open.pop() {
            area += 1;
            members.extend(seed_at.get(&((cy + dy) as usize * p.w + (cx + dx) as usize)));
            for (dx, dy) in [(dx + 1, dy), (dx - 1, dy), (dx, dy + 1), (dx, dy - 1)] {
                let (x, y) = (cx + dx, cy + dy);
                if dx.abs() > REACH || dy.abs() > REACH || x < 0 || y < 0 || x >= p.w as i64 || y >= p.h as i64 {
                    continue;
                }
                let seen = &mut s.seen[((dy + REACH) * side + dx + REACH) as usize];
                if *seen != s.stamp {
                    *seen = s.stamp;
                    if f64::from(p.f[y as usize * p.w + x as usize]) >= half {
                        s.open.push((dx, dy));
                    }
                }
            }
        }
        members.sort_unstable();
        let pieces: Vec<u32> = members.iter().copied().filter(|&m| m as usize > head).collect();
        if pieces.is_empty() {
            return None;
        }
        // a maximum with no width of a star's is wider than one: it takes the widest place in the order
        let mut widths: Vec<f64> =
            members.iter().map(|&m| ridges[m as usize].map_or(f64::INFINITY, |(_, w)| w)).collect();
        widths.sort_by(f64::total_cmp);
        let width = widths[(widths.len() - 1) / 2];
        if !(width <= widest) {
            return None;
        }
        // each step along a line adds its width to the area, and its two ends together are a disc
        let length = area as f64 / width + (1.0 - FRAC_PI_4) * width;
        let own = |v: f64| (v * v - p.fwhm * p.fwhm).max(0.0).sqrt();
        let narrow = own(width).max(envelope_floor_factor() * p.fwhm) < LINE_RATIO * own(length);
        narrow.then_some(Line { head: head as u32, pieces })
    };
    (0..cells.len()).into_par_iter().map_init(scratch, line).flatten_iter().collect()
}
