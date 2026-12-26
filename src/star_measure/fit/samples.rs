//! The fit's pixel integration: Gauss-Legendre samples on one pixel (starloom #5, OY1 and E6c; spec §4.4).
//!
//! A detector pixel records the PSF integrated over its area, so the model for a pixel is the quadrature
//! `Σ w_k · f(x_k, y_k)` over sample points inside the pixel (Anderson & King 2000; Lauer 1999). The rule is the
//! Gauss-Legendre product rule of order `n` (an `n`-point rule integrates a polynomial of degree `2n − 1` exactly), at
//! `n = 4 / 3 / 2` for a star whose sampling scale is under [`ORDER4_BELOW`] / [`ORDER3_BELOW`] px / above.
//!
//! The loose stages integrate inside [`INTEG_RADIUS`] × the sampling scale and take one point sample outside; the exact
//! finish (E6c, owner ruling, ledger 1437) integrates every pixel at the star's order, which is the rule the voters'
//! tight polish, the Gaussian-limit refit and its likelihood-ratio test read.
//!
//! # References
//!
//! - Abramowitz, M., & Stegun, I. A. (1964). *Handbook of Mathematical Functions with Formulas, Graphs, and Mathematical
//!   Tables*. National Bureau of Standards, Applied Mathematics Series 55. (Table 25.4: the Gauss-Legendre abscissas
//!   and weights. The nodes and weights below are those mathematical constants mapped from `[-1, 1]` to one pixel
//!   `[-1/2, 1/2]`; the tests check them by the rule's exactness, not by a listing.)
//! - Anderson, J., & King, I. R. (2000). Toward High-Precision Astrometry with WFPC2. I. Deriving an Accurate
//!   Point-Spread Function. *Publications of the Astronomical Society of the Pacific*, 112, 1360.
//!   doi:10.1086/316632
//! - Lauer, T. R. (1999). The Photometry of Undersampled Point-Spread Functions. *Publications of the Astronomical
//!   Society of the Pacific*, 111, 1434. doi:10.1086/316460

/// A sampling scale (px) under this takes order 4.
pub(crate) const ORDER4_BELOW: f64 = 1.8;
/// A sampling scale (px) from [`ORDER4_BELOW`] to this takes order 3; above it, order 2.
pub(crate) const ORDER3_BELOW: f64 = 2.6;
/// The loose stages integrate pixels within this many sampling scales of the star's centre.
pub(crate) const INTEG_RADIUS: f64 = 1.0;

/// The Gauss-Legendre nodes and weights on one pixel `[-1/2, 1/2]` (weights summing to 1), orders 1 to 4, as
/// `(node, weight)` pairs. An order outside 1 to 4 reads as the nearest (0 is a point sample, above 4 is 4).
pub(crate) fn gl(order: usize) -> &'static [(f64, f64)] {
    match order {
        0 | 1 => &[(0.0, 1.0)],
        2 => &[
            (-0.288_675_134_594_812_9, 0.5),
            (0.288_675_134_594_812_9, 0.5),
        ],
        3 => &[
            (-0.387_298_334_620_741_7, 0.277_777_777_777_777_8),
            (0.0, 0.444_444_444_444_444_4),
            (0.387_298_334_620_741_7, 0.277_777_777_777_777_8),
        ],
        _ => &[
            (-0.430_568_155_797_026_3, 0.173_927_422_568_726_9),
            (-0.169_990_521_792_428_15, 0.326_072_577_431_273_05),
            (0.169_990_521_792_428_15, 0.326_072_577_431_273_05),
            (0.430_568_155_797_026_3, 0.173_927_422_568_726_9),
        ],
    }
}

/// The order of the integration rule for a star whose sampling scale is `fwhm0` px: 4 under [`ORDER4_BELOW`], 3 under
/// [`ORDER3_BELOW`], else 2.
pub(crate) fn order_for(fwhm0: f64) -> usize {
    if fwhm0 < ORDER4_BELOW {
        4
    } else if fwhm0 < ORDER3_BELOW {
        3
    } else {
        2
    }
}

/// The pixels of one star's window and the sample points that integrate each of them.
///
/// Per pixel: its offset from the window's centre pixel (`pos`), its value (`d`) and its weight in the fit (`w`, the
/// inverse noise; 0 leaves the pixel out of the solve and out of the cost). Per sample: its position in the same
/// offsets (`sx`, `sy`) and its quadrature weight inside its pixel (`sw`, a pixel's weights sum to 1); the pixel `i`
/// owns the samples `off[i]..off[i + 1]`.
#[derive(Clone, Debug, Default)]
pub(crate) struct Samples {
    pub(crate) pos: Vec<(i32, i32)>,
    pub(crate) d: Vec<f64>,
    pub(crate) w: Vec<f64>,
    pub(crate) off: Vec<u32>,
    pub(crate) sx: Vec<f64>,
    pub(crate) sy: Vec<f64>,
    pub(crate) sw: Vec<f64>,
}

impl Samples {
    fn new(pos: &[(i32, i32)], d: &[f64]) -> Samples {
        debug_assert_eq!(pos.len(), d.len());
        Samples {
            pos: pos.to_vec(),
            d: d.to_vec(),
            w: vec![1.0; pos.len()],
            off: Vec::with_capacity(pos.len() + 1),
            sx: Vec::new(),
            sy: Vec::new(),
            sw: Vec::new(),
        }
    }

    fn push_rule(&mut self, dx: i32, dy: i32, order: usize) {
        self.off.push(self.sx.len() as u32);
        let rule = gl(order);
        if rule.len() > 1 {
            for &(oy, wy) in rule {
                for &(ox, wx) in rule {
                    self.sx.push(dx as f64 + ox);
                    self.sy.push(dy as f64 + oy);
                    self.sw.push(wy * wx);
                }
            }
        } else {
            self.sx.push(dx as f64);
            self.sy.push(dy as f64);
            self.sw.push(1.0);
        }
    }

    /// The loose stages' samples: a Gauss-Legendre rule of [`order_for`]`(fwhm0)` for a pixel whose centre is within
    /// [`INTEG_RADIUS`] × `fwhm0` of `centre`, one point sample for the others. `centre` is the seed's sub-pixel offset
    /// in the offsets of `pos`, the same in every pass (the grown and the Gaussian-limit passes too), never the warm
    /// fit's centre: a pixel's rule must not change because the fit moved. Every pixel starts at weight 1.
    pub(crate) fn loose(pos: &[(i32, i32)], d: &[f64], centre: (f64, f64), fwhm0: f64) -> Samples {
        let mut s = Samples::new(pos, d);
        let order = order_for(fwhm0);
        let r2 = (INTEG_RADIUS * fwhm0) * (INTEG_RADIUS * fwhm0);
        for &(dx, dy) in pos {
            let d2 = (dx as f64 - centre.0).powi(2) + (dy as f64 - centre.1).powi(2);
            s.push_rule(dx, dy, if d2 <= r2 { order } else { 1 });
        }
        s.off.push(s.sx.len() as u32);
        s
    }

    /// The exact finish's samples: every pixel integrated at the star's order, [`order_for`]`(fwhm0)`. Every pixel
    /// starts at weight 1.
    pub(crate) fn exact(pos: &[(i32, i32)], d: &[f64], fwhm0: f64) -> Samples {
        let mut s = Samples::new(pos, d);
        let order = order_for(fwhm0);
        for &(dx, dy) in pos {
            s.push_rule(dx, dy, order);
        }
        s.off.push(s.sx.len() as u32);
        s
    }

    /// The same pixels, with their weights, integrated by the exact finish's rule (E6c: a fit that reaches its tight
    /// polish, or the Gaussian-limit refit, rebuilds its window this way before its first evaluation).
    pub(crate) fn to_exact(&self, fwhm0: f64) -> Samples {
        let mut s = Samples::exact(&self.pos, &self.d, fwhm0);
        s.w.copy_from_slice(&self.w);
        s
    }

    /// The number of pixels.
    pub(crate) fn len(&self) -> usize {
        self.d.len()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `∫ x^k dx` over `[-1/2, 1/2]`: 0 for odd `k`, `2 · (1/2)^(k+1) / (k + 1)` for even.
    fn exact_moment(k: i32) -> f64 {
        if k % 2 == 1 {
            0.0
        } else {
            2.0 * 0.5f64.powi(k + 1) / f64::from(k + 1)
        }
    }

    #[test]
    fn gauss_legendre_weights_sum_to_one_for_orders_1_to_4() {
        for n in 1..=4 {
            assert_eq!(gl(n).len(), n);
            assert!(
                (gl(n).iter().map(|w| w.1).sum::<f64>() - 1.0).abs() < 1e-15,
                "order {n}"
            );
        }
    }

    #[test]
    fn an_n_point_rule_integrates_degree_2n_minus_1_exactly() {
        for n in 1..=4usize {
            for k in [2 * n as i32 - 1, 2 * n as i32 - 2] {
                let q: f64 = gl(n).iter().map(|&(x, w)| w * x.powi(k)).sum();
                assert!(
                    (q - exact_moment(k)).abs() < 1e-15,
                    "order {n}, degree {k}: {q} vs {}",
                    exact_moment(k)
                );
            }
            // and the next even power is not exact: the rule is no better than its order
            let k = 2 * n as i32;
            let q: f64 = gl(n).iter().map(|&(x, w)| w * x.powi(k)).sum();
            assert!(
                (q - exact_moment(k)).abs() > 1e-6,
                "order {n} must not integrate degree {k}"
            );
        }
    }

    #[test]
    fn the_nodes_are_the_roots_of_the_legendre_polynomials() {
        // order 2: ±sqrt(3)/6, order 3: ±sqrt(15)/10 and 0 (the roots of P2 and P3 halved onto one pixel)
        let a = 3f64.sqrt() / 6.0;
        assert!((gl(2)[1].0 - a).abs() < 1e-15 && (gl(2)[0].0 + a).abs() < 1e-15);
        let b = 15f64.sqrt() / 10.0;
        assert!((gl(3)[2].0 - b).abs() < 1e-15 && gl(3)[1].0 == 0.0);
        // order 4: the roots of P4, 35 x^4 - 30 x^2 + 3 = 0, halved
        for &(x, _) in gl(4) {
            let t = 2.0 * x;
            assert!((35.0 * t.powi(4) - 30.0 * t * t + 3.0).abs() < 1e-13);
        }
    }

    #[test]
    fn order_is_4_3_2_by_sampling_scale() {
        assert_eq!(
            (
                order_for(1.79),
                order_for(1.8),
                order_for(2.59),
                order_for(2.6)
            ),
            (4, 3, 3, 2)
        );
    }

    fn grid(half: i32) -> (Vec<(i32, i32)>, Vec<f64>) {
        let mut pos = Vec::new();
        for dy in -half..=half {
            for dx in -half..=half {
                pos.push((dx, dy));
            }
        }
        let d = vec![0.0; pos.len()];
        (pos, d)
    }

    #[test]
    fn the_loose_builder_integrates_inside_the_radius_and_samples_a_point_outside() {
        let (pos, d) = grid(6);
        let fwhm0 = 2.0; // order 3, radius 2.0 px
        let s = Samples::loose(&pos, &d, (0.0, 0.0), fwhm0);
        assert_eq!(s.off.len(), pos.len() + 1);
        for (i, &(dx, dy)) in pos.iter().enumerate() {
            let n = (s.off[i + 1] - s.off[i]) as usize;
            let inside = (dx * dx + dy * dy) as f64 <= 4.0;
            assert_eq!(n, if inside { 9 } else { 1 }, "pixel ({dx}, {dy})");
            let wsum: f64 = s.sw[s.off[i] as usize..s.off[i + 1] as usize].iter().sum();
            assert!((wsum - 1.0).abs() < 1e-15);
        }
        assert!(s.w.iter().all(|&w| w == 1.0));
    }

    #[test]
    fn the_exact_builder_integrates_every_pixel_at_the_stars_order() {
        let (pos, d) = grid(6);
        for (fwhm0, order) in [(1.5, 4usize), (2.0, 3), (5.0, 2)] {
            let s = Samples::exact(&pos, &d, fwhm0);
            for i in 0..pos.len() {
                assert_eq!((s.off[i + 1] - s.off[i]) as usize, order * order);
            }
            assert_eq!(s.sx.len(), pos.len() * order * order);
        }
    }

    #[test]
    fn rebuilding_for_the_exact_finish_keeps_the_pixels_and_their_weights() {
        let (pos, d) = grid(4);
        let mut loose = Samples::loose(&pos, &d, (0.3, -0.2), 2.0);
        loose.w[5] = 0.0;
        loose.w[7] = 0.25;
        let ex = loose.to_exact(2.0);
        assert_eq!(ex.pos, loose.pos);
        assert_eq!(ex.w, loose.w);
        assert!(ex.sx.len() > loose.sx.len());
    }
}
