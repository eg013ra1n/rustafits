//! How much of a frame is covered by streaks: trails, satellites, anything that looks like a line and not like a star.
//!
//! A seed is **judged** when its fit was tried, accepted or not (every outcome but [`RefusalReason::Unfitted`]). A judged
//! seed is a **streak** when it was refused for one of [`STREAK_REASONS`]: `Line` (the minor axis is under 0.3 of the
//! major), `Runaway` (the largest window cannot hold it), `CentreAtRim` or `CentreMoved` (the fit left its region).
//!
//! - **Streak share**: the share of streaks among the judged seeds, weighted so that a star limit does not change it. A
//!   trail that the detection cut into pieces is one judged seed and weighs as many as it had pieces
//!   ([`SeedOutcome::maxima`]). `None` when no seed was judged.
//! - **Streak cover**: the plane is split into [`COVER_CELLS`] × [`COVER_CELLS`] equal cells; a cell is **streaked** when
//!   more than half of its judged seeds are streaks, by the same weight, and those streaks are not all on one straight
//!   line. The cover is the share of streaked cells among all 64.
//!
//! A trailed frame has streaks all over the field, so its cover is high, and a cell needs only two trailed stars. The pieces
//! of one satellite, however many, are one line and streak no cell by themselves; with a trailed star or a galaxy beside it
//! in every cell it crosses, it could reach 15 of the 64 (0.234), so a limit from 0.25 up does not fire on it. Two satellites
//! through different cells could pass it only with such a seed beside them in about twenty cells.
//!
//! No figure of the measurement reads these numbers.
//!
//! # References
//!
//! - Horvitz, D. G., & Thompson, D. J. (1952). A generalization of sampling without replacement from a finite
//!   universe. *Journal of the American Statistical Association*, 47, 663. (The weights.)

use super::diagnostics::RefusalReason;
use super::plane::SeedOutcome;
use super::signals::Line;

/// The refusals that make a judged seed a streak.
pub const STREAK_REASONS: [RefusalReason; 4] =
    [RefusalReason::Line, RefusalReason::Runaway, RefusalReason::CentreAtRim, RefusalReason::CentreMoved];

/// The cover's cells per side.
pub const COVER_CELLS: usize = 8;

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

/// A judged seed's weight: the limit's design weight, 1 where none is set (a given position, a clipped star fitted
/// apart carries 1 already), for each maximum of the object.
fn weight(s: &SeedOutcome) -> f64 {
    let w = s.fit.weight;
    f64::from(s.maxima) * if w.is_finite() && w > 0.0 { w } else { 1.0 }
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

/// The streaks are pieces of one straight line, as a satellite's are: the line through the two farthest apart holds them all
/// ([`Line::holds`]). A streak whose fit gave no width has no direction, and is on the line when the line crosses its
/// window. One streak is one line.
fn one_line(streaks: &[&SeedOutcome]) -> bool {
    let apart = |a: &SeedOutcome, b: &SeedOutcome| (a.seed.x - b.seed.x).hypot(a.seed.y - b.seed.y);
    let farthest = |a: &SeedOutcome| streaks.iter().copied().max_by(|b, c| apart(a, b).total_cmp(&apart(a, c)));
    let Some(end) = streaks.first().and_then(|s| farthest(s)) else { return true };
    let Some(other) = farthest(end).filter(|o| apart(end, o) > 0.0) else { return true };
    let line = Line::through(end, other);
    streaks.iter().all(|s| {
        if s.fit.fwhm_x.is_finite() && s.fit.fwhm_y.is_finite() {
            line.holds(s)
        } else {
            line.distance(s) <= s.half as f64
        }
    })
}

/// The streak facts of a plane's list `stars` on a `w` × `h` plane (native pixels: a mosaic's seeds are native).
pub(crate) fn facts(stars: &[SeedOutcome], w: usize, h: usize) -> StreakFacts {
    const N: usize = COVER_CELLS * COVER_CELLS;
    let mut judged = 0usize;
    let (mut all, mut streaked) = (0.0f64, 0.0f64);
    let mut streaks: [Vec<&SeedOutcome>; N] = std::array::from_fn(|_| Vec::new());
    let mut all_weight = [0.0f64; N];
    let mut streak_weight = [0.0f64; N];
    for s in stars.iter().filter(|s| s.reason != Some(RefusalReason::Unfitted)) {
        let wt = weight(s);
        let streak = is_streak(s.reason);
        judged += 1;
        all += wt;
        let k = cell(s.seed.y, h) * COVER_CELLS + cell(s.seed.x, w);
        all_weight[k] += wt;
        if streak {
            streaked += wt;
            streak_weight[k] += wt;
            streaks[k].push(s);
        }
    }
    let streak_cells = (0..N).filter(|&k| 2.0 * streak_weight[k] > all_weight[k] && !one_line(&streaks[k])).count();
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
        o.half = 1;
        o
    }

    /// A star drawn out over `len` px along `angle`, refused as a line, that the detection cut into `maxima` pieces.
    fn trail(x: f64, y: f64, len: f64, angle: f64, maxima: u32) -> SeedOutcome {
        let mut o = at(x, y, Some(RefusalReason::Line), 1.0);
        (o.fit.fwhm_x, o.fit.fwhm_y, o.theta_solved, o.maxima) = (len, 0.2 * len, angle, maxima);
        o
    }

    /// The cells of an 80 x 80 plane, 10 px wide each, by their corners.
    fn cells() -> impl Iterator<Item = (f64, f64)> {
        (0..COVER_CELLS * COVER_CELLS).map(|k| (10.0 * (k % COVER_CELLS) as f64, 10.0 * (k / COVER_CELLS) as f64))
    }

    #[test]
    fn no_judged_seed_has_no_share_and_no_cover() {
        let f = facts(&[at(5.0, 5.0, Some(RefusalReason::Unfitted), 0.0)], 80, 80);
        assert_eq!(f, StreakFacts { judged: 0, share: None, cover: 0.0 });
        assert_eq!(facts(&[], 80, 80), StreakFacts { judged: 0, share: None, cover: 0.0 });
    }

    #[test]
    fn a_trail_is_one_judged_seed_and_weighs_as_many_as_its_pieces() {
        let round = at(2.0, 1.0, None, 1.0);
        let list = |n: u32| {
            [trail(1.0, 1.0, 3.0, 0.5, n), trail(1.0, 8.0, 3.0, 0.5, n), round.clone(), round.clone(), round.clone()]
        };
        let whole = facts(&list(1), 80, 80);
        assert_eq!((whole.judged, whole.share, whole.cover), (5, Some(2.0 / 5.0), 0.0));
        // two trails of four pieces against three stars: over half of the cell
        let cut = facts(&list(4), 80, 80);
        assert_eq!((cut.judged, cut.share, cut.cover), (5, Some(8.0 / 11.0), 1.0 / 64.0));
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
    fn a_cell_is_streaked_by_two_trails_and_over_one_half() {
        // one trail streaks no cell, however many pieces it had; two beside each other do
        let one = trail(2.0, 2.0, 4.0, 0.5, 9);
        assert_eq!(facts(&[one.clone()], 80, 80).cover, 0.0);
        let two = vec![one, trail(3.0, 8.0, 4.0, 0.5, 1)];
        assert_eq!(facts(&two, 80, 80).cover, 1.0 / 64.0);
        // a second cell (1, 0) with 3 streaks of 6: exactly one half is not over it
        let half = |w: f64| (0..6).map(move |k| {
            let (x, y) = (12.0 + k as f64, [2.0, 7.0][k % 2]);
            if k < 3 { trail(x, y, 1.0, 1.5, 1) } else { at(x, y, None, w) }
        });
        assert_eq!(facts(&two.iter().cloned().chain(half(1.0)).collect::<Vec<_>>(), 80, 80).cover, 1.0 / 64.0);
        // the weights decide the cell's share: the 3 accepted seeds weigh 0.5 each, the streaks 1
        assert_eq!(facts(&half(0.5).collect::<Vec<_>>(), 80, 80).cover, 1.0 / 64.0);
    }

    /// Athenaeum #150, Codex: a sparse trailed field, four trails of five pieces in every cell, read a share of 1 and a cover
    /// of 0 when a cell needed five seeds.
    #[test]
    fn a_sparse_trailed_field_is_covered() {
        for per_cell in [2, 4] {
            let stars: Vec<SeedOutcome> = cells()
                .flat_map(|(x, y)| (0..per_cell).map(move |k| trail(x + 2.0 + k as f64, y + [2.0, 8.0][k % 2], 2.0, 0.4, 5)))
                .collect();
            let f = facts(&stars, 80, 80);
            assert_eq!((f.judged, f.share, f.cover), (64 * per_cell, Some(1.0), 1.0));
        }
    }

    /// A satellite over a sparse round field, one star in each cell: its pieces are most of the weight in every cell it
    /// crosses, and streak none. A trailed star or a galaxy beside it in each of them does.
    #[test]
    fn a_satellites_pieces_streak_no_cell() {
        let angle = std::f64::consts::FRAC_PI_4;
        let mut stars: Vec<SeedOutcome> = cells().map(|(x, y)| at(x + 5.0, y + 1.0, None, 1.0)).collect();
        stars.extend((0..32).map(|k| 1.25 + 2.5 * k as f64).map(|t| trail(t, t, 2.5, angle, 6)));
        let f = facts(&stars, 80, 80);
        assert!(f.share.unwrap() > 0.40 && f.cover == 0.0, "{f:?}");
        // a piece the largest window could not hold has a place and no direction
        for o in stars.iter_mut().filter(|o| o.maxima == 6).step_by(2) {
            *o = SeedOutcome { maxima: 6, ..at(o.seed.x, o.seed.y, Some(RefusalReason::Runaway), 1.0) };
        }
        assert_eq!(facts(&stars, 80, 80).cover, 0.0);
        stars.extend((0..COVER_CELLS).map(|c| trail(10.0 * c as f64 + 8.0, 10.0 * c as f64 + 2.0, 2.0, 0.0, 1)));
        assert_eq!(facts(&stars, 80, 80).cover, 8.0 / 64.0);
    }

    /// The cover guard: streaks on one line (a satellite, a tail) can be most of the judged seeds and still streak no
    /// cell. Six accepted seeds in each of the 64 cells, sixty streaks in each diagonal cell.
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
        assert_eq!(f.cover, 0.0);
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
        assert_eq!(f.cover, 0.0);
        // a field of only the diagonal's cells, each with a trail beside the line, holds 8 streaked cells of 64, not 8 of 8
        let mut only: Vec<SeedOutcome> = stars.iter().filter(|s| s.reason.is_some()).cloned().collect();
        only.extend((0..COVER_CELLS).map(|c| trail(10.0 * c as f64 + 8.0, 10.0 * c as f64 + 2.0, 2.0, 0.0, 1)));
        assert_eq!(facts(&only, 80, 80).cover, 8.0 / 64.0);
        // one streak seed alone is not a streaked cell
        assert_eq!(facts(&[at(5.0, 5.0, Some(RefusalReason::Line), 1.0)], 80, 80).cover, 0.0);
    }

    /// Athenaeum #29, Codex r2: two round stars in each of 16 off-diagonal cells, ten streak seeds in each of the 8
    /// diagonal cells (streak share 0.714): one line, no cell is streaked.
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
        assert_eq!(f.cover, 0.0);
    }

    /// The most cells a line can cross is 2k - 1 = 15, the diagonal's 8 and the 7 cells it steps into. With a trail beside
    /// it in each they read 15 / 64 = 0.234, under the 0.25 floor of the bar's range, whatever the density.
    #[test]
    fn a_line_with_a_trail_beside_it_streaks_fifteen_cells_at_most() {
        let mut stars = line_of_streaks(0.3);
        let crossed: std::collections::BTreeSet<usize> =
            stars.iter().map(|s| cell(s.seed.y, 80) * COVER_CELLS + cell(s.seed.x, 80)).collect();
        assert_eq!(crossed.len(), 15);
        assert_eq!(facts(&stars, 80, 80).cover, 0.0);
        stars.extend(cells().map(|(x, y)| trail(x + 8.0, y + 4.5, 2.0, 0.0, 1)));
        stars.extend(cells().flat_map(|(x, y)| [at(x + 3.0, y + 3.0, None, 1.0), at(x + 3.5, y + 3.0, None, 1.0)]));
        let f = facts(&stars, 80, 80);
        assert!(f.share.unwrap() > 0.40 && f.cover == 15.0 / 64.0, "{f:?}");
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

    /// Two satellites, `y = x + 15` and `y = x - 15`, cross 13 cells each and none in common: each cell holds one line. Two
    /// that run side by side through the same cells are two lines there, 15 cells at most.
    #[test]
    fn two_satellites_streak_only_the_cells_they_share() {
        let both = |a: f64, b: f64| facts(&[line_of_streaks(a), line_of_streaks(b)].concat(), 80, 80);
        assert_eq!((both(15.0, -15.0).share, both(15.0, -15.0).cover), (Some(1.0), 0.0));
        let near = both(3.0, -3.0).cover;
        assert!(near >= 8.0 / 64.0 && near <= 15.0 / 64.0, "{near}");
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
    /// it crosses is streaked by them alone; the cover stays under the bar (the cover guard, as above).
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
