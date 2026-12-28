//! One trail is one star of the list (Athenaeum #150).
//!
//! The detection finds one seed at each local maximum, and a trail holds several. A fit masks the pixels that are nearer
//! to another seed, so each piece was fitted on its own few pixels and passed as a star, round or long, by the slant of the
//! trail on the pixel grid. Here a group of seeds that may be one line ([`super::seeds::Line`]) is fitted once, at its
//! brightest seed and with its other seeds out of the list. The fit decides, by its own rule for a line
//! ([`RefusalReason::Line`]):
//!
//! - It is a line: the seeds on it, those nearer to its axis than its width, leave the list. The brightest one stays, and
//!   is refused as one line. It counts for all of them where a figure asks how much of the frame is lines
//!   ([`SeedOutcome::maxima`]: the streak share and cover, `top_axis`), so a frame whose stars have a round head and a long
//!   tail reads as trailed as its trails are long.
//! - It is not: every seed stays, and is fitted as if nothing had been asked. So a pair, a cluster and a nebula keep their
//!   stars.
//!
//! A line longer than the widest window stays in the list as several lines.

use std::sync::Arc;

use rayon::prelude::*;

use super::diagnostics::RefusalReason;
use super::fit::window::{RingScratch, SeedGrid};
use super::plane::{outcome_flagged, outcome_of, Inputs, SeedOutcome};
use super::sat::Verdict;
use super::seeds::Line;
use super::{install_in_span, limit};

/// One entry per seed: how many maxima of the detection its object holds. 1 for a star, 0 for a piece of a brighter seed's
/// trail, and for that seed 1 and its pieces. `None` when no seed is a piece.
pub(crate) fn of_trails(inp: &Inputs, lines: &[Line], pool: Option<&Arc<rayon::ThreadPool>>) -> Option<Vec<u32>> {
    if lines.is_empty() {
        return None;
    }
    let grid = SeedGrid::new(inp.seeds, inp.w, inp.h);
    let on_line: Vec<Vec<u32>> = install_in_span(pool, || {
        lines.par_iter().map_init(RingScratch::default, |sc, l| pieces_of(inp, &grid, l, sc)).collect()
    });
    let mut maxima = vec![1u32; inp.seeds.len()];
    // the brightest first: a seed that is a piece itself takes none
    for (l, on_line) in lines.iter().zip(on_line) {
        if maxima[l.head as usize] > 0 {
            for i in on_line {
                maxima[l.head as usize] += std::mem::take(&mut maxima[i as usize]);
            }
        }
    }
    maxima.contains(&0).then_some(maxima)
}

/// The seeds of `l` that lie on the line its head is fitted as; none when the head's fit is not a line.
fn pieces_of(inp: &Inputs, grid: &SeedGrid, l: &Line, sc: &mut RingScratch) -> Vec<u32> {
    let mut line_without = |out: &[u32]| line_at(inp, &grid.without(out), l.head as usize, sc);
    let Some(whole) = line_without(&l.pieces) else { return Vec::new() };
    let (sin, cos) = whole.theta_solved.sin_cos();
    let width = whole.fit.fwhm_x.min(whole.fit.fwhm_y);
    let near = |&i: &u32| {
        let s = &inp.seeds[i as usize];
        ((s.y - whole.fit.y) * cos - (s.x - whole.fit.x) * sin).abs() <= width
    };
    let on_line: Vec<u32> = l.pieces.iter().copied().filter(near).collect();
    // a seed off the line is back in the list, and masks its side again: the line must stand beside it
    if on_line.len() < l.pieces.len() && (on_line.is_empty() || line_without(&on_line).is_none()) {
        return Vec::new();
    }
    on_line
}

/// Seed `i`'s fit, when it is one the frame's own pass would make and it is refused as a line.
fn line_at(inp: &Inputs, grid: &SeedGrid, i: usize, sc: &mut RingScratch) -> Option<SeedOutcome> {
    let fitted = if inp.verdict(i) != Verdict::Clear {
        outcome_flagged(inp, grid, i, sc)
    } else if limit::is_candidate(inp.data, inp.mask, inp.w, inp.h, &inp.seeds[i], inp.floor(i)) {
        outcome_of(inp, grid, i, sc)
    } else {
        return None;
    };
    (fitted.reason == Some(RefusalReason::Line)).then_some(fitted)
}

#[cfg(test)]
mod tests {
    use crate::geometry::ransac::SplitMix64;
    use crate::star_measure::diagnostics::RefusalReason;
    use crate::star_measure::{measure_plane, MeasureOptions, PlaneMeasurement};
    use crate::test_support::add_noise;

    const W: usize = 640;
    const FWHM: f64 = 3.768;
    /// The slants the pixel grid tells apart: along it, across it, and between.
    const SLANTS: [f64; 7] = [0.0, 15.0, 30.0, 45.0, 65.0, 80.0, 90.0];

    /// The light of a star: points (dx, dy, share).
    type Path = Vec<(f64, f64, f64)>;

    /// A star moved along `legs` (length in px, direction in degrees) at an even speed.
    fn moved(legs: &[(f64, f64)]) -> Path {
        let total: f64 = legs.iter().map(|l| l.0).sum();
        let (mut x, mut y, mut path) = (0.0, 0.0, Vec::new());
        for &(len, deg) in legs {
            let (sin, cos) = deg.to_radians().sin_cos();
            let n = (4.0 * len).ceil() as usize;
            for k in 0..n {
                let t = (k as f64 + 0.5) / n as f64 * len;
                path.push((x + t * cos, y + t * sin, len / n as f64 / total));
            }
            (x, y) = (x + len * cos, y + len * sin);
        }
        path
    }

    /// 81 stars in cells of 64 px, away from the frame's edge, bright to faint.
    fn stars(seed: u64) -> Vec<(f64, f64, f64)> {
        let mut r = SplitMix64(seed);
        (0..81)
            .map(|i| {
                let (x, y) = (32.0 + 64.0 * (i % 9) as f64, 32.0 + 64.0 * (i / 9) as f64);
                (x + 20.0 + 24.0 * r.next_f64(), y + 20.0 + 24.0 * r.next_f64(), 10f64.powf(4.6 + r.next_f64()))
            })
            .collect()
    }

    /// Gaussian stars (x, y, light) drawn along `path` on a sky of 1000 with a noise of 10, in 16-bit counts.
    fn field(stars: &[(f64, f64, f64)], path: &Path, seed: u64) -> Vec<f32> {
        let s2 = (FWHM / 2.354_820_045).powi(2);
        let mut d = vec![1000f32; W * W];
        for &(x0, y0, light) in stars {
            for &(dx, dy, share) in path {
                let (cx, cy) = (x0 + dx, y0 + dy);
                let peak = light * share / (2.0 * std::f64::consts::PI * s2);
                for y in (cy - 9.0).max(0.0) as usize..=((cy + 10.0) as usize).min(W - 1) {
                    for x in (cx - 9.0).max(0.0) as usize..=((cx + 10.0) as usize).min(W - 1) {
                        let r2 = (x as f64 - cx).powi(2) + (y as f64 - cy).powi(2);
                        d[y * W + x] += (peak * (-r2 / (2.0 * s2)).exp()) as f32;
                    }
                }
            }
        }
        add_noise(&mut d, 10.0, seed);
        d
    }

    /// The measurement of a field in 16-bit counts, handed over in the unit range as a calibrated frame is.
    fn measure(d: &[f32]) -> PlaneMeasurement {
        let unit: Vec<f32> = d.iter().map(|v| v / 65535.0).collect();
        measure_plane(&unit, W, W, &MeasureOptions::with_limit(9000), None)
    }

    fn seeds_near(m: &PlaneMeasurement, x: f64, y: f64, r: f64) -> usize {
        m.stars.iter().filter(|s| (s.seed.x - x).hypot(s.seed.y - y) <= r).count()
    }

    #[test]
    fn a_trail_is_one_line_at_every_slant() {
        let stars = stars(5);
        for len in [20.0, 40.0] {
            for deg in SLANTS {
                let m = measure(&field(&stars, &moved(&[(len, deg)]), 7));
                let lines = m.stars.iter().filter(|s| s.reason == Some(RefusalReason::Line)).count();
                assert!(m.stars.len() <= 87 && lines >= 77, "{len} px at {deg}: {lines} lines of {} seeds", m.stars.len());
                assert!(m.streak_share.is_some_and(|s| s > 0.9), "{len} px at {deg}: {:?}", m.streak_share);
                let d = m.detection.as_ref().expect("a detection ran");
                assert_eq!((d.extended.len(), d.filter_snr.len()), (m.stars.len(), m.stars.len()));
            }
        }
    }

    #[test]
    fn a_trail_with_a_bend_is_told_at_every_slant() {
        let stars = stars(6);
        for deg in SLANTS {
            let m = measure(&field(&stars, &moved(&[(18.0, deg), (12.0, deg + 70.0)]), 8));
            assert!(m.streak_share.is_some_and(|s| s > 0.5), "at {deg}: {:?}", m.streak_share);
        }
    }

    #[test]
    fn a_close_pair_stays_two_stars() {
        let point: Path = vec![(0.0, 0.0, 1.0)];
        let alone = stars(9);
        for widths in [1.75, 2.0, 2.5, 3.0] {
            for deg in SLANTS {
                let (sin, cos) = f64::to_radians(deg).sin_cos();
                let (dx, dy) = (widths * FWHM * cos, widths * FWHM * sin);
                let pairs: Vec<_> = alone.iter().flat_map(|&(x, y, l)| [(x, y, l), (x + dx, y + dy, l)]).collect();
                let m = measure(&field(&pairs, &point, 10));
                let both = alone
                    .iter()
                    .filter(|&&(x, y, _)| seeds_near(&m, x, y, 2.0) == 1 && seeds_near(&m, x + dx, y + dy, 2.0) == 1)
                    .count();
                assert!(both >= 79, "{widths} widths at {deg}: {both} of 81 pairs are two seeds");
                assert!(m.streak_share.is_none_or(|s| s < 0.05), "{widths} widths at {deg}: {:?}", m.streak_share);
            }
        }
    }

    #[test]
    fn a_satellite_takes_no_round_star() {
        let stars = stars(11);
        let mut d = field(&stars, &vec![(0.0, 0.0, 1.0)], 12);
        let (sin, cos) = 27f64.to_radians().sin_cos();
        for (i, v) in d.iter_mut().enumerate() {
            let (x, y) = ((i % W) as f64 - 310.0, (i / W) as f64 - 330.0);
            *v += (600.0 * (-(y * cos - x * sin).powi(2) / (2.0 * 1.6 * 1.6)).exp()) as f32;
        }
        let m = measure(&d);
        let off = stars.iter().filter(|s| ((s.1 - 330.0) * cos - (s.0 - 310.0) * sin).abs() > 12.0);
        for &(x, y, _) in off {
            assert_eq!(seeds_near(&m, x, y, 2.0), 1, "the star at ({x:.0}, {y:.0})");
        }
        // one line crosses at most 15 of the 64 cells, whatever it weighs in them
        assert!(m.streak_cover <= 15.0 / 64.0, "{}", m.streak_cover);
        let on_the_line: u32 = m.stars.iter().filter(|s| s.reason == Some(RefusalReason::Line)).map(|s| s.maxima).sum();
        let lines = m.stars.iter().filter(|s| s.reason == Some(RefusalReason::Line)).count();
        assert!(on_the_line as usize > 2 * lines, "{lines} lines hold {on_the_line} maxima");
    }

    #[test]
    fn a_round_head_with_a_long_tail_is_told_by_its_tail() {
        // a jump of the guiding: three quarters of the light in the star, a quarter along a slew of 60 px
        let stars = stars(15);
        for deg in [15.0, 65.0] {
            let mut path = moved(&[(60.0, deg)]);
            path.iter_mut().for_each(|p| p.2 *= 0.25);
            path.push((0.0, 0.0, 0.75));
            let m = measure(&field(&stars, &path, 16));
            let heads = m.stars.iter().filter(|s| s.accepted()).count();
            let share = m.streak_share.expect("a judged seed");
            assert!(heads >= 70 && share > 0.4, "at {deg}: {heads} heads, a share of {share}");
        }
    }

    #[test]
    fn a_bright_nebula_keeps_the_stars_on_it() {
        let stars = stars(13);
        let mut d = field(&stars, &vec![(0.0, 0.0, 1.0)], 14);
        // a plateau with ripples as wide as three stars
        for (i, v) in d.iter_mut().enumerate() {
            let (x, y) = ((i % W) as f64 - 320.0, (i / W) as f64 - 320.0);
            let ripple = 1.0 + 0.05 * (x / 5.0).sin() * (y / 5.0).sin();
            *v += (2000.0 * (-(x * x + y * y) / (2.0 * 90.0 * 90.0)).exp() * ripple) as f32;
        }
        let m = measure(&d);
        let kept = stars.iter().filter(|s| seeds_near(&m, s.0, s.1, 2.0) == 1).count();
        assert!(kept >= 79, "{kept} of 81 stars");
        assert!(m.streak_share.is_none_or(|s| s < 0.05), "{:?}", m.streak_share);
    }
}
