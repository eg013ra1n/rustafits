//! The star limit's candidates (spec §4.6, rule D): which seeds the detection's own data leave a chance to vote.
//!
//! A seed is a *candidate* when its centre is at least [`MIN_HALF_PX`] from every edge of the plane and no pixel of its
//! 3 × 3 block is at or above the saturation level. Both tests read the detection's data only (a seed's position and
//! the plane), so the answer is the same in every frame of a field whatever the limit, which is what lets registration
//! and the frame-common star set meet one list. A non-candidate stays in the detection list, `Unfitted`, and is never
//! visited: no window, no screen, no fit. On the record no uncapped voter fails this gate (S2 gate (i), ledger 1673).
//!
//! Task 7a (this file) holds the candidates alone, so the plane driver can leave a non-candidate `Unfitted` as the
//! record does at every limit; Task 7b adds the block, the rest and the weights.
//!
//! # References
//!
//! - Horvitz, D. G., & Thompson, D. J. (1952). A generalization of sampling without replacement from a finite
//!   universe. *Journal of the American Statistical Association*, 47, 663. (Why a visit set that depends on the data
//!   alone, the candidates, can carry design weights at all.)

use super::Seed;

/// The least start-window half-size (`window::HALF_MIN`): a seed nearer than this to an edge is a `Border` window
/// whatever its size.
pub(crate) const MIN_HALF_PX: i64 = 5;

/// Whether detection's own data leave seed `s` a chance to vote. `data` is the fit's plane (working units), `mask` its
/// present pixels, `sat_level` the level from which a pixel is saturated (infinite: none, only the border counts).
pub(crate) fn is_candidate(
    data: &[f32],
    mask: Option<&[bool]>,
    w: usize,
    h: usize,
    s: &Seed,
    sat_level: f64,
) -> bool {
    let (cx, cy) = (s.x.round() as i64, s.y.round() as i64);
    if cx - MIN_HALF_PX < 0 || cy - MIN_HALF_PX < 0 || cx + MIN_HALF_PX >= w as i64 || cy + MIN_HALF_PX >= h as i64 {
        return false;
    }
    if sat_level.is_finite() {
        for dy in -1..=1i64 {
            for dx in -1..=1i64 {
                let idx = (cy + dy) as usize * w + (cx + dx) as usize;
                if data[idx].is_finite() && mask.map_or(true, |m| m[idx]) && data[idx] as f64 >= sat_level {
                    return false;
                }
            }
        }
    }
    true
}

/// The candidates' indices, in list (flux-rank) order.
pub(crate) fn candidates(
    data: &[f32],
    mask: Option<&[bool]>,
    w: usize,
    h: usize,
    seeds: &[Seed],
    sat_level: f64,
) -> Vec<usize> {
    (0..seeds.len()).filter(|&i| is_candidate(data, mask, w, h, &seeds[i], sat_level)).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn seed(x: f64, y: f64) -> Seed {
        Seed { x, y, peak: 1.0, flux: 1.0 }
    }

    #[test]
    fn a_candidate_is_inside_the_border_and_not_saturated() {
        let (w, h) = (40usize, 40usize);
        let mut data = vec![1.0f32; w * h];
        data[20 * w + 20] = 9.0;
        assert!(is_candidate(&data, None, w, h, &seed(10.0, 10.0), 9.0));
        // a saturated pixel beside the centre (the 3 x 3 block about the rounded position)
        assert!(!is_candidate(&data, None, w, h, &seed(21.2, 19.8), 9.0));
        // near an edge: 4.4 rounds to 4, under the 5 px margin; 5.0 is on it
        assert!(!is_candidate(&data, None, w, h, &seed(4.4, 20.0), 9.0));
        assert!(is_candidate(&data, None, w, h, &seed(5.0, 20.0), 9.0));
        assert!(!is_candidate(&data, None, w, h, &seed(20.0, 34.6), 9.0));
        assert!(is_candidate(&data, None, w, h, &seed(20.0, 34.0), 9.0));
    }

    #[test]
    fn no_saturation_level_leaves_the_border_alone() {
        let (w, h) = (40usize, 40usize);
        let mut data = vec![1.0f32; w * h];
        data[20 * w + 20] = 9.0;
        assert!(is_candidate(&data, None, w, h, &seed(20.0, 20.0), f64::INFINITY));
    }

    #[test]
    fn a_masked_saturated_pixel_does_not_count_and_a_pixel_at_the_level_does() {
        let (w, h) = (40usize, 40usize);
        let mut data = vec![1.0f32; w * h];
        data[20 * w + 20] = 9.0;
        let mut mask = vec![true; w * h];
        mask[20 * w + 20] = false;
        assert!(is_candidate(&data, Some(&mask), w, h, &seed(20.0, 20.0), 9.0));
        assert!(!is_candidate(&data, None, w, h, &seed(20.0, 20.0), 9.0), "at the level is saturated");
        assert!(is_candidate(&data, None, w, h, &seed(20.0, 20.0), 9.5), "under the level is not");
    }

    #[test]
    fn the_candidates_keep_the_lists_order() {
        let (w, h) = (40usize, 40usize);
        let data = vec![1.0f32; w * h];
        let seeds = [seed(2.0, 20.0), seed(20.0, 20.0), seed(30.0, 30.0), seed(39.0, 5.0), seed(10.0, 10.0)];
        assert_eq!(candidates(&data, None, w, h, &seeds, f64::INFINITY), vec![1, 2, 4]);
    }
}
