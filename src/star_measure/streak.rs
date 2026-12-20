//! The plane's streak facts (Athenaeum #29): how much of a plane's judged star list the fit refused as a streak, and
//! over how much of the field. A host reads them for its own gross trail bar (starloom's stacking selection); no
//! figure of the measurement reads them, so they move no number (`MEASURE_VERSION` stays).
//!
//! A seed is **judged** when its fit window was tried: every outcome but [`RefusalReason::Unfitted`] (the accepted fits
//! and the refused ones, `Border` and `NoFlux` included). A judged seed is a **streak** when the fit refused it as one
//! of [`STREAK_REASONS`]: `Line` (the minor axis under 0.3 of the major), `Runaway` (the window cannot hold the star
//! at its cap), `CentreAtRim` or `CentreMoved` (the fit is not contained in its region). The window grows with its
//! star, so a trail is contained and refused `Line`, or `Runaway` past the cap; production's "cannot be contained in a
//! fit region" (`CentreMoved` / `CentreAtRim` / `RegionTooSmall`) is now this family.
//!
//! - **Streak share** `s`: the streaks' share of the judged seeds, each weighted by its design weight (the star
//!   limit's: 1 in the block and on a whole list, R / visited in the rest; Horvitz & Thompson 1952), so a binding limit
//!   reads the share of the whole list. `None` when no seed was judged.
//! - **Streak cover** `c`: the plane split into [`COVER_CELLS`] × [`COVER_CELLS`] equal cells by seed position; a cell
//!   holding at least [`COVER_MIN_SEEDS`] judged seeds whose weighted streak share is over one half is **streaked**;
//!   `c` = streaked cells / all 64 cells of the plane. So the cover is the share of the field's area where the streaks
//!   are the majority. A trail moves every star of the frame, so its streaks are the majority all over the field; a
//!   satellite, a comet's tail or a tree edge sits on a line and streaks the cells it crosses. A straight line enters
//!   a new cell only by crossing one of the `k - 1` interior grid lines of a direction, so it crosses at most
//!   `2k - 1` = 15 cells of the 8 × 8 grid, and one line reads at most 15 / 64 = 0.234 whatever the field's density.
//!   A bar on the cover is therefore sane from 0.25 up (below 15 / 64 one line can fire it) to 0.8. The bound is per
//!   straight line: two parallel trails streak the cells of both and can read up to about 30 / 64 (0.47; two
//!   diagonals 15 px either side read 26 / 64 on an 80 px plane, pinned in the tests), so a sparse field crossed by two
//!   satellites can read as grossly trailed. That is a residual, not a case the data showed (satellites read 0.17 at
//!   most). The denominator is the whole grid, never the cells that hold stars: a sparse field (few cells with 5
//!   judged seeds) cannot read as grossly trailed by one line, which is left to the label and the user, the safe side.
//!
//! # References
//!
//! - Horvitz, D. G., & Thompson, D. J. (1952). A generalization of sampling without replacement from a finite
//!   universe. *Journal of the American Statistical Association*, 47, 663. (The design weights.)
//! - The cover is the plane split into equal areas, a field-coverage count; no paper is claimed for it. The published
//!   test for "the streaks lie on one line" is the Hough transform (Duda, R. O., & Hart, P. E. (1972). Use of the
//!   Hough transformation to detect lines and curves in pictures. *Communications of the ACM*, 15, 11), which the data
//!   did not need (Athenaeum #29's research note).

use super::diagnostics::RefusalReason;
use super::plane::SeedOutcome;

/// The refusals that make a judged seed a streak.
pub const STREAK_REASONS: [RefusalReason; 4] =
    [RefusalReason::Line, RefusalReason::Runaway, RefusalReason::CentreAtRim, RefusalReason::CentreMoved];

/// The cover's cells per side.
pub const COVER_CELLS: usize = 8;

/// The fewest judged seeds a cell of the cover needs to be streaked (a cell with fewer is never streaked).
pub const COVER_MIN_SEEDS: usize = 5;

/// A plane's streak facts ([`super::PlaneMeasurement::judged`], `streak_share`, `streak_cover`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct StreakFacts {
    pub judged: usize,
    pub share: Option<f64>,
    pub cover: f64,
}

/// Whether `reason` makes a judged seed a streak ([`STREAK_REASONS`]).
pub fn is_streak(reason: Option<RefusalReason>) -> bool {
    reason.is_some_and(|r| STREAK_REASONS.contains(&r))
}

/// A judged seed's design weight: the limit's weight, 1 where none is set (a given position, a clipped star fitted
/// apart carries 1 already).
fn design_weight(s: &SeedOutcome) -> f64 {
    let w = s.fit.weight;
    if w.is_finite() && w > 0.0 {
        w
    } else {
        1.0
    }
}

/// The cover cell of a position on a `w` × `h` plane: `floor(x · COVER_CELLS / w)`, clamped to the grid.
fn cell(x: f64, w: usize) -> usize {
    let k = (x * COVER_CELLS as f64 / w.max(1) as f64).floor();
    if k.is_finite() && k > 0.0 {
        (k as usize).min(COVER_CELLS - 1)
    } else {
        0
    }
}

/// The streak facts of a plane's list `stars` on a `w` × `h` plane (native pixels: a mosaic's seeds are native).
pub(crate) fn facts(stars: &[SeedOutcome], w: usize, h: usize) -> StreakFacts {
    const N: usize = COVER_CELLS * COVER_CELLS;
    let mut judged = 0usize;
    let (mut all, mut streaked) = (0.0f64, 0.0f64);
    let mut count = [0usize; N];
    let mut weight = [0.0f64; N];
    let mut streak_weight = [0.0f64; N];
    for s in stars.iter().filter(|s| s.reason != Some(RefusalReason::Unfitted)) {
        let wt = design_weight(s);
        let streak = is_streak(s.reason);
        judged += 1;
        all += wt;
        let k = cell(s.seed.y, h) * COVER_CELLS + cell(s.seed.x, w);
        count[k] += 1;
        weight[k] += wt;
        if streak {
            streaked += wt;
            streak_weight[k] += wt;
        }
    }
    let streak_cells = (0..N).filter(|&k| count[k] >= COVER_MIN_SEEDS && 2.0 * streak_weight[k] > weight[k]).count();
    StreakFacts {
        judged,
        share: (judged > 0 && all > 0.0).then(|| streaked / all),
        cover: streak_cells as f64 / N as f64,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::star_measure::fit::Seed;
    use crate::star_measure::{measure_plane, Domain, MeasureOptions};
    use crate::test_support::{add_noise, moffat_field, MoffatStar};

    /// A judged (or, with `Unfitted`, unjudged) outcome at `(x, y)` with `reason` and weight `w`.
    fn at(x: f64, y: f64, reason: Option<RefusalReason>, w: f64) -> SeedOutcome {
        let mut o = SeedOutcome::unvisited(Seed { x, y, peak: 1.0, flux: 1.0 }, true);
        o.reason = reason;
        o.fit.weight = w;
        o
    }

    #[test]
    fn no_judged_seed_has_no_share_and_no_cover() {
        let f = facts(&[at(5.0, 5.0, Some(RefusalReason::Unfitted), 0.0)], 80, 80);
        assert_eq!(f, StreakFacts { judged: 0, share: None, cover: 0.0 });
        assert_eq!(facts(&[], 80, 80), StreakFacts { judged: 0, share: None, cover: 0.0 });
    }

    #[test]
    fn the_share_is_weighted_by_the_design_weights_and_counts_every_judged_outcome() {
        // two block seeds (weight 1): one streak, one accepted; one rest seed of weight 3, a streak; a Border seed and
        // an unfitted one: the Border seed is judged, the unfitted one is not
        let stars = [
            at(1.0, 1.0, Some(RefusalReason::Line), 1.0),
            at(2.0, 1.0, None, 1.0),
            at(3.0, 1.0, Some(RefusalReason::Runaway), 3.0),
            at(4.0, 1.0, Some(RefusalReason::Border), 1.0),
            at(5.0, 1.0, Some(RefusalReason::Unfitted), 0.0),
        ];
        let f = facts(&stars, 80, 80);
        assert_eq!(f.judged, 4);
        assert_eq!(f.share, Some(4.0 / 6.0));
        // a weight of 0 counts as 1 (the probe's rule)
        let f = facts(&[at(1.0, 1.0, Some(RefusalReason::CentreMoved), 0.0), at(2.0, 1.0, None, 1.0)], 80, 80);
        assert_eq!(f.share, Some(0.5));
        // the four streak reasons and no other
        for r in RefusalReason::ALL {
            assert_eq!(is_streak(Some(r)), STREAK_REASONS.contains(&r), "{r:?}");
        }
        assert!(!is_streak(None));
        assert!(!is_streak(Some(RefusalReason::RegionTooSmall)), "a region too small is not a streak of the new fit");
    }

    #[test]
    fn a_cell_is_streaked_at_five_judged_seeds_and_over_one_half() {
        // cell (0, 0) of an 80 x 80 plane is 10 x 10 px: 4 seeds there are held, never streaked
        let four: Vec<SeedOutcome> = (0..4).map(|k| at(1.0 + k as f64, 1.0, Some(RefusalReason::Line), 1.0)).collect();
        assert_eq!(facts(&four, 80, 80).cover, 0.0);
        // 5 streaks: streaked, one cell of 64
        let mut five = four.clone();
        five.push(at(6.0, 6.0, Some(RefusalReason::Line), 1.0));
        assert_eq!(facts(&five, 80, 80).cover, 1.0 / 64.0);
        // a second cell (1, 0) with 3 streaks of 6: exactly one half is not over it
        let mut two = five.clone();
        for k in 0..6 {
            two.push(at(12.0 + k as f64, 2.0, if k < 3 { Some(RefusalReason::Line) } else { None }, 1.0));
        }
        assert_eq!(facts(&two, 80, 80).cover, 1.0 / 64.0);
        // the weights decide the cell's share: the 3 accepted seeds weigh 0.5 each, the streaks 1
        let weighted: Vec<SeedOutcome> = (0..6)
            .map(|k| at(12.0 + k as f64, 2.0, if k < 3 { Some(RefusalReason::Line) } else { None }, if k < 3 { 1.0 } else { 0.5 }))
            .collect();
        assert_eq!(facts(&weighted, 80, 80).cover, 1.0 / 64.0);
    }

    /// The cover guard: streaks on one line (a satellite, a tail) can be most of the judged seeds and still streak only
    /// the cells the line crosses. Six accepted seeds in each of the 64 cells, sixty streaks in each diagonal cell.
    #[test]
    fn streaks_on_one_line_read_a_high_share_and_a_low_cover() {
        let mut stars = Vec::new();
        for (cx, cy) in (0..COVER_CELLS).flat_map(|i| (0..COVER_CELLS).map(move |j| (i, j))) {
            for k in 0..6 {
                stars.push(at(10.0 * cx as f64 + 1.0 + k as f64, 10.0 * cy as f64 + 2.0, None, 1.0));
            }
        }
        for c in 0..COVER_CELLS {
            for k in 0..60 {
                let t = 10.0 * c as f64 + 0.1 + 0.16 * k as f64;
                stars.push(at(t, t, Some(RefusalReason::Line), 1.0));
            }
        }
        let f = facts(&stars, 80, 80);
        assert_eq!(f.judged, 384 + 480);
        assert!(f.share.unwrap() > 0.40, "{:?}", f.share);
        assert_eq!(f.cover, 8.0 / 64.0);
    }

    /// Athenaeum #29, Codex r1 and r2: the cover is a share of all 64 cells, so a sparse field (one round star in each
    /// cell) crossed by one satellite line (ten streak seeds in each diagonal cell) has a high streak share and a low
    /// cover; and so does Codex r2's field (two round stars in each of the 16 off-diagonal cells nearest the line, the
    /// rest empty): a field of few stars cannot read as grossly trailed by its few held cells.
    #[test]
    fn a_sparse_field_with_one_satellite_line_reads_a_low_cover() {
        let mut stars = Vec::new();
        for (cx, cy) in (0..COVER_CELLS).flat_map(|i| (0..COVER_CELLS).map(move |j| (i, j))) {
            stars.push(at(10.0 * cx as f64 + 5.0, 10.0 * cy as f64 + 2.0, None, 1.0));
        }
        for c in 0..COVER_CELLS {
            for k in 0..10 {
                let t = 10.0 * c as f64 + 0.5 + 0.9 * k as f64;
                stars.push(at(t, t, Some(RefusalReason::Line), 1.0));
            }
        }
        let f = facts(&stars, 80, 80);
        assert_eq!(f.judged, 64 + 80);
        assert!(f.share.unwrap() > 0.40, "{:?}", f.share);
        assert_eq!(f.cover, 8.0 / 64.0);
        // a field of only the diagonal's cells holds 8 streaked cells of 64, not 8 of 8
        let only: Vec<SeedOutcome> = stars.iter().filter(|s| s.reason.is_some()).cloned().collect();
        assert_eq!(facts(&only, 80, 80).cover, 8.0 / 64.0);
        // one streak seed alone is not a streaked cell
        assert_eq!(facts(&[at(5.0, 5.0, Some(RefusalReason::Line), 1.0)], 80, 80).cover, 0.0);
    }

    /// Athenaeum #29, Codex r2: two round stars in each of 16 off-diagonal cells, ten streak seeds in each of the 8
    /// diagonal cells (streak share 0.714): 8 cells of 64 are streaked, 0.125, under the 0.30 bar.
    #[test]
    fn a_field_of_few_stars_and_one_line_is_not_trailed() {
        let mut stars = Vec::new();
        for c in 0..COVER_CELLS {
            for off in [1usize, 7] {
                let cx = (c + off) % COVER_CELLS;
                for k in 0..2 {
                    stars.push(at(10.0 * cx as f64 + 2.0 + k as f64, 10.0 * c as f64 + 2.0, None, 1.0));
                }
            }
            for k in 0..10 {
                let t = 10.0 * c as f64 + 0.5 + 0.9 * k as f64;
                stars.push(at(t, t, Some(RefusalReason::Line), 1.0));
            }
        }
        let f = facts(&stars, 80, 80);
        assert_eq!(f.judged, 32 + 80);
        assert!((f.share.unwrap() - 80.0 / 112.0).abs() < 1e-12, "{:?}", f.share);
        assert_eq!(f.cover, 8.0 / 64.0);
        assert!(f.cover < 0.30);
    }

    /// The steepest a line can cross the grid: 2k - 1 = 15 cells, the diagonal's 8 and the 7 cells it steps into. Five
    /// streak seeds in each read 15 / 64 = 0.234, under the 0.25 floor of the bar's range, whatever the density.
    #[test]
    fn a_line_crossing_fifteen_cells_reads_fifteen_sixty_fourths() {
        let mut stars = Vec::new();
        for c in 0..COVER_CELLS {
            // the cells (c, c) and (c + 1, c): the staircase of 15 cells the steepest line crosses
            for cx in [c, c + 1] {
                if cx < COVER_CELLS {
                    for k in 0..40 {
                        stars.push(at(10.0 * cx as f64 + 0.2 * k as f64 + 0.1, 10.0 * c as f64 + 0.2 * k as f64 + 0.1, Some(RefusalReason::Runaway), 1.0));
                    }
                }
            }
        }
        let f = facts(&stars, 80, 80);
        assert_eq!(f.share, Some(1.0));
        assert_eq!(f.cover, 15.0 / 64.0);
        assert!(f.cover < 0.25);
    }

    /// Seeds along the line `y = x + d` over an 80 x 80 plane, every 0.05 px, all refused as `Runaway` streaks.
    fn line_of_streaks(d: f64) -> Vec<SeedOutcome> {
        let mut stars = Vec::new();
        for k in 0..1600 {
            let x = 0.05 * k as f64 + 0.01;
            let y = x + d;
            if (0.0..80.0).contains(&y) {
                stars.push(at(x, y, Some(RefusalReason::Runaway), 1.0));
            }
        }
        stars
    }

    /// The bound of 15 / 64 is per straight line: two parallel trails streak the cells of both. The diagonals
    /// `y = x + 15` and `y = x - 15` of an 80 x 80 plane cross 13 cells each, no cell in common, and read 26 / 64
    /// (0.406): past the bar's 0.30 default cover, though one line of them reads 13 / 64. The crude bound for two lines
    /// is 30 / 64 (0.47). So a sparse field crossed by two satellites can read as grossly trailed: a residual the bar
    /// accepts (no research frame came near; satellites read 0.17 at most), pinned here so a change to the cover shows.
    #[test]
    fn two_parallel_lines_read_twice_one_line() {
        let one = facts(&line_of_streaks(15.0), 80, 80);
        assert_eq!(one.cover, 13.0 / 64.0);
        let mut stars = line_of_streaks(15.0);
        stars.extend(line_of_streaks(-15.0));
        let two = facts(&stars, 80, 80);
        assert_eq!(two.share, Some(1.0));
        assert_eq!(two.cover, 26.0 / 64.0);
        assert!(two.cover <= 30.0 / 64.0);
    }

    #[test]
    fn a_seed_on_the_far_edge_falls_in_the_last_cell() {
        assert_eq!(cell(80.0, 80), COVER_CELLS - 1);
        assert_eq!(cell(79.99, 80), COVER_CELLS - 1);
        assert_eq!(cell(-0.4, 80), 0);
        assert_eq!(cell(9.99, 80), 0);
        assert_eq!(cell(10.0, 80), 1);
    }

    const W: usize = 640;
    const H: usize = 480;
    const SKY: f32 = 1000.0;
    const NOISE: f32 = 6.0;

    fn raw_opts() -> MeasureOptions {
        MeasureOptions {
            domain: Domain::RawAdu { clip: 65535.0, full_scale: 65535.0, gain_e_per_adu: Some(1.0) },
            ..MeasureOptions::with_limit(9000)
        }
    }

    /// A Moffat of beta 4 with FWHMs `fx` along x and `fy` along y.
    fn moffat(x: f64, y: f64, amp: f64, fx: f64, fy: f64) -> MoffatStar {
        let k = 2.0 * (2f64.powf(0.25) - 1.0).sqrt();
        MoffatStar { x, y, amp, alpha_x: fx / k, alpha_y: fy / k, theta: 0.0 }
    }

    /// 24 x 22 stars on a grid over the plane (about nine to a cover cell), each of FWHM `fx` x `fy`.
    fn grid_field(fx: f64, fy: f64, seed: u64) -> Vec<f32> {
        let stars: Vec<MoffatStar> = (0..24 * 22)
            .map(|k| {
                let (i, j) = (k % 24, k / 24);
                moffat(14.0 + 26.0 * i as f64, 14.0 + 21.5 * j as f64, 1500.0 + 7.0 * k as f64, fx, fy)
            })
            .collect();
        let mut d = moffat_field(W, H, &stars, 4.0, SKY);
        add_noise(&mut d, NOISE, seed);
        d
    }

    /// Athenaeum #29: a field trailed along x (every star 11 px long, 2.5 px wide: a line to the fit) fires both facts
    /// above the stack's bars (s > 0.40, c > 0.30), over at least 100 judged seeds.
    #[test]
    fn a_trailed_field_is_streaked_all_over() {
        let d = grid_field(11.0, 2.5, 41);
        let pm = measure_plane(&d, W, H, &raw_opts(), None);
        let s = pm.streak_share.expect("judged seeds");
        assert!(pm.judged >= 100, "judged {}", pm.judged);
        assert!(s > 0.40 && pm.streak_cover > 0.30, "s {s:.3} c {:.3} of {} judged", pm.streak_cover, pm.judged);
    }

    /// Round stars: next to no streak, no streaked cell.
    #[test]
    fn a_round_field_is_not_streaked() {
        let d = grid_field(3.0, 3.0, 42);
        let pm = measure_plane(&d, W, H, &raw_opts(), None);
        let s = pm.streak_share.expect("judged seeds");
        assert!(pm.judged >= 100, "judged {}", pm.judged);
        assert!(s < 0.1 && pm.streak_cover == 0.0, "s {s:.3} c {:.3}", pm.streak_cover);
    }

    /// A single bright satellite line across round stars: its seeds are refused as streaks, along one line, and no cell
    /// it crosses is streaked by them; the cover stays under the bar (the cover guard, as above).
    #[test]
    fn a_satellite_line_across_round_stars_streaks_few_cells() {
        let mut d = grid_field(3.0, 3.0, 43);
        // y = 0.6 x + 60, 1.2 px sigma across, 4000 ADU at its crest
        let (a, b, sigma, amp) = (0.6f64, 60.0f64, 1.2f64, 4000.0f64);
        let norm = (1.0 + a * a).sqrt();
        for y in 0..H {
            for x in 0..W {
                let dist = (a * x as f64 - y as f64 + b).abs() / norm;
                d[y * W + x] += (amp * (-0.5 * (dist / sigma).powi(2)).exp()) as f32;
            }
        }
        let pm = measure_plane(&d, W, H, &raw_opts(), None);
        let s = pm.streak_share.expect("judged seeds");
        assert!(pm.judged >= 100, "judged {}", pm.judged);
        assert!(pm.streak_cover < 0.30, "s {s:.3} c {:.3} of {} judged", pm.streak_cover, pm.judged);
        // the line's seeds are streaks: the same field without it has fewer
        let round = measure_plane(&grid_field(3.0, 3.0, 43), W, H, &raw_opts(), None);
        let streaks = |pm: &crate::star_measure::PlaneMeasurement| pm.stars.iter().filter(|o| is_streak(o.reason)).count();
        assert!(streaks(&pm) >= streaks(&round) + 10, "{} streaks with the line, {} without", streaks(&pm), streaks(&round));
    }
}
