//! The star limit (spec §4.6, rule D): which seeds the detection's own data leave a chance to vote (the candidates), and
//! in what order and how far the limit visits them.
//!
//! A seed is a *candidate* when the per-star clipped-star test did not flag it (Athenaeum #35, `super::sat`), its centre
//! is at least [`MIN_HALF_PX`] from every edge of the plane and no pixel of its 3 × 3 block is at or above its floor.
//! The tests read the detection's data only (a seed's position and the plane), so the answer is the same in every frame
//! of a field whatever the limit, which is what lets registration and the frame-common star set meet one list. A non-candidate stays in the detection list, `Unfitted`, and is never
//! visited: no window, no screen, no fit. On the record no uncapped voter fails this gate (S2 gate (i), ledger 1673).
//!
//! The limit N counts VOTERS (a voter is a fit that is accepted and votes). [`run_limit`] visits the candidates:
//!
//! 1. **Block.** Brightest first (list order is flux rank) until ⌈N / 2⌉ voters are found or the candidates end, each
//!    visited fit at weight 1 and in the block. A host that reads the block for registration states a [`BlockFloor`]
//!    (Athenaeum #37): whatever its `stars` is against ⌈N / 2⌉, the block goes on until it also holds that many fits the
//!    host keeps ([`BlockFloor::keeps`]: an accepted fit under the host's eccentricity and fit-SNR cuts, a voter or not,
//!    read at the precision a stored list holds), so a limit under twice the budget still hands registration its budget
//!    after its own cuts. A frame whose first ⌈N / 2⌉ voters already hold `stars` kept fits has the block it had without a
//!    floor, bit for bit; only a frame where many voters fail the host's cuts gets a longer block. A `stars` of 0 asks
//!    nothing: the block is ⌈N / 2⌉ voters, every bit as it was. The stop is a function of the visit order alone.
//! 2. **Rest.** The R candidates after the block, in a van der Corput order over their flux rank ([`vdc_order`]), until
//!    the rest's own `N − ⌈N / 2⌉` voters are found (whatever the floor made the block: the floor lengthens the block and
//!    asks no voter of the rest, but the rest is drawn over the candidates the longer block left) or the candidates end. The `v` visited ones weigh R / v, so a kept fit
//!    stands for that many of the frame's candidates (a Horvitz and Thompson sampling weight; the weights select
//!    nothing and re-measure nothing).
//! 3. **Whole.** When every candidate was visited, every weight is 1 and the frame's figures are the uncapped ones, bit
//!    for bit. A frame with exactly N voters is whole only when its N-th voter is the last candidate.
//! 4. **Determinism.** [`visit`] runs a fixed chunk of [`CHUNK`] seeds of the visit order in parallel, scans the results
//!    in visit order and cuts at the voter that reaches the target; the fits after the cut are dropped. The kept set is a
//!    function of the visit order alone: not of the thread count, and not of the chunk size.
//!
//! # References
//!
//! - Horvitz, D. G., & Thompson, D. J. (1952). A generalization of sampling without replacement from a finite
//!   universe. *Journal of the American Statistical Association*, 47, 663. (Why a visit set that depends on the data
//!   alone, the candidates, can carry design weights at all, and the weights R / visited.)
//! - Kuk, A. Y. C. (1988). Estimation of distribution functions and medians under sampling with unequal
//!   probabilities. *Biometrika*, 75, 97. (The weighted median of the voters' widths.)
//! - van der Corput, J. G. (1935). Verteilungsfunktionen. *Proceedings of the Koninklijke Akademie van Wetenschappen te
//!   Amsterdam*, 38, 813. (The radical-inverse order of the rest.)
//! - Haldane, J. B. S. (1945). On a method of estimating frequencies. *Biometrika*, 33, 222. (Sampling until a fixed
//!   number of successes: the stop at the N-th voter.)

use super::fit::eccentricity_of;
use super::fit::window::median;
use super::{Seed, StarFit};

/// The least start-window half-size (`window::HALF_MIN`): a seed nearer than this to an edge is a `Border` window
/// whatever its size.
pub(crate) const MIN_HALF_PX: i64 = 5;
const _: () = assert!(MIN_HALF_PX == super::fit::window::HALF_MIN as i64, "the candidate's border is the window's least half");

/// A host's floor on rule D's block (Athenaeum #37): registration reads the block, so a limit N under twice its budget
/// must still leave it that many stars it keeps. The block is visited brightest first until it holds ⌈N / 2⌉ voters and
/// [`BlockFloor::stars`] fits [`BlockFloor::keeps`] says the host keeps, or the candidates end, whatever `stars` is
/// against ⌈N / 2⌉ (a voter need not pass the host's cuts). The default asks nothing (`stars` 0): the block is ⌈N / 2⌉
/// voters, every bit as the limit alone gives it.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[cfg_attr(feature = "serde", serde(rename_all = "camelCase", default))]
pub struct BlockFloor {
    /// The fits the block must hold that the host keeps (a registration's `maxStars`); 0 asks nothing.
    pub stars: usize,
    /// The host's eccentricity cut: a fit above it is not kept.
    pub max_eccentricity: f64,
    /// The host's cut on `1 / residual`, the fit's amplitude-to-noise: a fit under it is not kept (a residual of 0 or
    /// less is never cut).
    pub min_fit_snr: f64,
}

impl BlockFloor {
    /// No floor: the block is ⌈N / 2⌉ voters.
    pub const NONE: BlockFloor = BlockFloor { stars: 0, max_eccentricity: 1.0, min_fit_snr: 0.0 };

    /// Whether the host keeps the accepted fit `fit`: its eccentricity is at most `max_eccentricity` and its
    /// `1 / residual` at least `min_fit_snr` (a residual of 0 or less passes). Both are read at the precision a stored
    /// list holds them (`fwhm_x`, `fwhm_y` and `residual` rounded to `f32`, as the `.athf` artifact writes them), so a fit
    /// this counts is a fit registration keeps after it reads the list back. The one predicate starloom's registration
    /// cuts and this floor's count share, so the two cannot differ.
    pub fn keeps(&self, fit: &StarFit) -> bool {
        let stored = |v: f64| f64::from(v as f32);
        if eccentricity_of(stored(fit.fwhm_x), stored(fit.fwhm_y)) > self.max_eccentricity {
            return false;
        }
        let residual = stored(fit.residual);
        let snr = if residual > 0.0 { 1.0 / residual } else { f64::INFINITY };
        snr >= self.min_fit_snr
    }
}

impl Default for BlockFloor {
    fn default() -> BlockFloor {
        BlockFloor::NONE
    }
}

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

/// The candidates' indices, in list (flux-rank) order, at one level for every seed (the driver reads each seed's own
/// floor and verdict, `plane::fit_seeds`).
#[cfg(test)]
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

/// The seeds windowed and fitted per parallel step. The kept set does not depend on it (the scan cuts in visit order).
pub(crate) const CHUNK: usize = 256;

/// The van der Corput order over `0..r`: the radical inverse in base 2 of 0, 1, 2, … on ⌈log₂ r⌉ bits, the values ≥ r
/// skipped. A permutation of `0..r` whose every prefix is spread evenly over the range.
pub(crate) fn vdc_order(r: usize) -> Vec<usize> {
    if r <= 1 {
        return (0..r).collect();
    }
    let bits = usize::BITS - (r - 1).leading_zeros();
    let mut out = Vec::with_capacity(r);
    let mut k = 0usize;
    while out.len() < r {
        let v = k.reverse_bits() >> (usize::BITS - bits);
        if v < r {
            out.push(v);
        }
        k += 1;
    }
    out
}

/// Visit `order` in chunks of [`CHUNK`] until `need` voters are found. `run(chunk)` returns one result per index of the
/// chunk, in order (it may work in parallel); `is_vote` says whether a result votes. Returns the kept results in visit
/// order (cut after the voter that reaches `need`; the fits of the same chunk after the cut are dropped) and their
/// number, the seeds visited. `need` 0 visits nothing.
pub(crate) fn visit<T: Send>(
    order: &[usize],
    need: usize,
    run: impl Fn(&[usize]) -> Vec<T> + Sync,
    is_vote: impl Fn(&T) -> bool,
) -> (Vec<T>, usize) {
    visit_until(order, need, 0, run, is_vote, |_| false)
}

/// [`visit`] that goes on past the `need`-th voter until `need_kept` results are also `is_kept` (a result may be both, or
/// either): the cut is the first result in visit order at which both counts are reached, so the kept set stays a function
/// of the order alone. `need_kept` 0 is [`visit`] exactly.
pub(crate) fn visit_until<T: Send>(
    order: &[usize],
    need: usize,
    need_kept: usize,
    run: impl Fn(&[usize]) -> Vec<T> + Sync,
    is_vote: impl Fn(&T) -> bool,
    is_kept: impl Fn(&T) -> bool,
) -> (Vec<T>, usize) {
    let mut kept: Vec<T> = Vec::new();
    let (mut votes, mut held) = (0usize, 0usize);
    if need == 0 {
        return (kept, 0);
    }
    for idx in order.chunks(CHUNK) {
        let results = run(idx);
        debug_assert_eq!(results.len(), idx.len(), "`run` returns one result per index, in order");
        for r in results {
            votes += usize::from(is_vote(&r));
            held += usize::from(need_kept > 0 && is_kept(&r));
            kept.push(r);
            if votes >= need && held >= need_kept {
                let n = kept.len();
                return (kept, n);
            }
        }
    }
    let n = kept.len();
    (kept, n)
}

/// One kept visit: the seed's index in the detection list, its result, its weight and whether the block visited it.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Kept<T> {
    pub seed: usize,
    pub result: T,
    /// 1 for the block, R / visited for the rest.
    pub weight: f64,
    pub block: bool,
}

/// What the limit's visit gave, in visit order (the block, then the rest).
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Visited<T> {
    pub kept: Vec<Kept<T>>,
    pub candidates: usize,
    pub visited: usize,
    /// Every candidate was visited: every weight is 1 and the figures are the uncapped ones.
    pub whole: bool,
}

/// Visit the candidates `cand` (indices into the detection list, flux order) under the limit `n` (rule D, the module
/// doc). `step(idx)` windows and fits the seeds `idx` and returns their results in order. `block_stars` is the host's
/// floor on the block ([`BlockFloor::stars`]): the block goes on until it also holds that many results `is_kept` says the
/// host keeps, whatever it is against ⌈n / 2⌉; 0 asks nothing and the block is ⌈n / 2⌉ voters alone.
pub(crate) fn run_limit<T: Send>(
    cand: &[usize],
    n: usize,
    block_stars: usize,
    step: impl Fn(&[usize]) -> Vec<T> + Sync,
    is_vote: impl Fn(&T) -> bool,
    is_kept: impl Fn(&T) -> bool,
) -> Visited<T> {
    let half = n.div_ceil(2);
    // limit 0 visits nothing, a floor or not
    let (block_need, kept_need) = if n == 0 { (0, 0) } else { (half, block_stars) };
    // the rest keeps its own count whatever the floor made the block
    let rest_need = n - half;
    let (block, _) = visit_until(cand, block_need, kept_need, &step, &is_vote, &is_kept);
    let nb = block.len();
    let mut kept: Vec<Kept<T>> = block
        .into_iter()
        .enumerate()
        .map(|(k, result)| Kept { seed: cand[k], result, weight: 1.0, block: true })
        .collect();
    // the block stopped on its counts, or the candidates ended and the rest is empty
    let rest = &cand[nb..];
    if !rest.is_empty() && rest_need > 0 {
        let order: Vec<usize> = vdc_order(rest.len()).into_iter().map(|k| rest[k]).collect();
        let (tail, visited) = visit(&order, rest_need, &step, &is_vote);
        let weight = rest.len() as f64 / visited.max(1) as f64;
        kept.extend(
            tail.into_iter().enumerate().map(|(k, result)| Kept { seed: order[k], result, weight, block: false }),
        );
    }
    let visited = kept.len();
    Visited { whole: visited == cand.len(), candidates: cand.len(), visited, kept }
}

/// The weighted median of `(value, weight)` pairs (weights positive): the smallest value whose cumulative weight reaches
/// half the total, the midpoint of it and the next one at an exact half (Kuk 1988). With every weight 1 it is the plain
/// median bit for bit. `None` for no pair.
pub(crate) fn weighted_median(v: &mut [(f64, f64)]) -> Option<f64> {
    if v.is_empty() {
        return None;
    }
    if v.iter().all(|p| p.1 == 1.0) {
        let mut x: Vec<f64> = v.iter().map(|p| p.0).collect();
        return Some(median(&mut x));
    }
    v.sort_by(|a, b| a.0.total_cmp(&b.0));
    let total: f64 = v.iter().map(|p| p.1).sum();
    let half = 0.5 * total;
    let mut cum = 0.0;
    for (k, p) in v.iter().enumerate() {
        cum += p.1;
        if cum >= half {
            return Some(if cum == half && k + 1 < v.len() { 0.5 * (p.0 + v[k + 1].0) } else { p.0 });
        }
    }
    Some(v[v.len() - 1].0)
}

#[cfg(test)]
mod tests {
    use super::super::fit::one::StarOutcome;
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

    // a result stands for its seed index; it votes when `votes(i)`
    fn go(order: &[usize], need: usize, chunk_votes: impl Fn(usize) -> bool + Sync) -> (Vec<usize>, usize) {
        visit(order, need, |idx| idx.to_vec(), |&i| chunk_votes(i))
    }

    #[test]
    fn vdc_order_spreads_every_prefix_over_the_rank() {
        assert_eq!(vdc_order(8), vec![0, 4, 2, 6, 1, 5, 3, 7]);
        for r in [0usize, 1, 2, 3, 7, 8, 9, 100, 1000, 6897] {
            let mut o = vdc_order(r);
            assert_eq!(o.len(), r);
            o.sort_unstable();
            assert!(o.iter().enumerate().all(|(i, &v)| i == v), "r {r}: a permutation");
        }
        let (r, o) = (1000usize, vdc_order(1000));
        for k in [8usize, 16, 64, 128] {
            let mut p: Vec<usize> = o[..k].to_vec();
            p.sort_unstable();
            let gap = p.windows(2).map(|w| w[1] - w[0]).max().unwrap().max(p[0]).max(r - 1 - p[k - 1]);
            assert!(gap <= 2 * r / k + 1, "k {k}: gap {gap}");
        }
    }

    #[test]
    fn the_visit_stops_at_the_nth_voter() {
        let order: Vec<usize> = (0..1000).collect();
        let (kept, visited) = go(&order, 50, |i| i % 3 == 0);
        assert_eq!(*kept.last().unwrap(), 147, "the 50th multiple of 3 from 0");
        assert_eq!((kept.len(), visited), (148, 148));
        assert_eq!(kept.iter().filter(|&&i| i % 3 == 0).count(), 50);
        // fewer voters than asked: the whole order is visited
        let (kept, visited) = go(&order[..100], 500, |i| i % 10 == 0);
        assert_eq!((kept.len(), visited), (100, 100));
        // nothing is asked
        assert_eq!(go(&order[..10], 0, |_| true).0.len(), 0);
    }

    fn chunked(order: &[usize], need: usize, chunk: usize, votes: impl Fn(usize) -> bool + Sync) -> Vec<usize> {
        let mut kept = Vec::new();
        let mut v = 0usize;
        for c in order.chunks(chunk) {
            for &i in c {
                kept.push(i);
                if votes(i) {
                    v += 1;
                    if v == need {
                        return kept;
                    }
                }
            }
        }
        kept
    }

    #[test]
    fn the_kept_set_does_not_depend_on_the_chunk_size() {
        // `visit` runs fixed chunks of CHUNK; the cut must equal the one-by-one scan
        let order: Vec<usize> = (0..3000).rev().collect();
        let votes = |i: usize| i % 7 == 0;
        let want = chunked(&order, 123, 1, votes);
        let (kept, _) = go(&order, 123, votes);
        assert_eq!(kept, want);
    }

    /// A limit run over `cand` where seed `i` votes when `votes(i)`; each result is the seed's index.
    fn limited(len: usize, n: usize, votes: impl Fn(usize) -> bool + Sync) -> Visited<usize> {
        let cand: Vec<usize> = (0..len).collect();
        run_limit(&cand, n, 0, |idx| idx.to_vec(), |&i| votes(i), |_| false)
    }

    #[test]
    fn the_block_holds_the_first_half_voters_at_weight_1_with_the_block_bit() {
        // every third seed votes; N 20 -> the block is the brightest 10 voters (seeds 0, 3, ..., 27), 28 visits
        let v = limited(600, 20, |i| i % 3 == 0);
        let block: Vec<&Kept<usize>> = v.kept.iter().filter(|k| k.block).collect();
        assert_eq!(block.len(), 28);
        assert!(block.iter().enumerate().all(|(k, b)| b.seed == k && b.result == k && b.weight == 1.0));
        assert_eq!(block.iter().filter(|b| b.result % 3 == 0).count(), 10);
        // the rest follows the block's seeds, never one of them
        assert!(v.kept[28..].iter().all(|k| !k.block && k.seed >= 28));
    }

    #[test]
    fn an_odd_n_takes_the_ceiling_of_half_for_the_block() {
        // every second seed votes. N 5: ceil(5 / 2) = 3 block voters (seeds 0, 2, 4), so the block is seeds 0..=4 and the
        // rest wants the other 2 voters; the floor would end the block at its 2nd voter, seed 2
        let v = limited(100, 5, |i| i % 2 == 0);
        let block: Vec<usize> = v.kept.iter().filter(|k| k.block).map(|k| k.seed).collect();
        assert_eq!(block, vec![0, 1, 2, 3, 4]);
        assert_eq!(v.kept.iter().filter(|k| !k.block && k.result % 2 == 0).count(), 2, "5 voters in all");
        // N 3: 2 block voters (seeds 0, 2), 1 rest voter; the floor's block would be seed 0 alone
        let v = limited(100, 3, |i| i % 2 == 0);
        let block: Vec<usize> = v.kept.iter().filter(|k| k.block).map(|k| k.seed).collect();
        assert_eq!(block, vec![0, 1, 2]);
        assert_eq!(v.kept.iter().filter(|k| !k.block && k.result % 2 == 0).count(), 1, "3 voters in all");
        assert!(!v.whole);
    }

    #[test]
    fn a_rest_fit_weighs_r_over_visited() {
        let v = limited(600, 20, |i| i % 3 == 0);
        let rest: Vec<&Kept<usize>> = v.kept.iter().filter(|k| !k.block).collect();
        // R = 572 candidates after the block; the rest stops at the 10th further voter
        let want = 572.0 / rest.len() as f64;
        assert!(rest.len() >= 10 && rest.iter().all(|k| k.weight == want), "{} rest fits", rest.len());
        assert_eq!(rest.iter().filter(|k| k.result % 3 == 0).count(), 10);
        // the rest's order is the van der Corput one over the seeds after the block
        let order = vdc_order(572);
        assert!(rest.iter().zip(&order).all(|(k, &o)| k.seed == 28 + o));
        assert_eq!(v.visited, 28 + rest.len());
        assert!(!v.whole && v.candidates == 600);
    }

    #[test]
    fn a_frame_with_fewer_voters_than_n_is_whole() {
        let v = limited(100, 50, |i| i % 10 == 0); // 10 voters in all
        assert!(v.whole && v.visited == 100 && v.kept.len() == 100);
        assert!(v.kept.iter().all(|k| k.block && k.weight == 1.0));
        let uncapped = limited(100, 1_000_000, |i| i % 10 == 0);
        assert_eq!(uncapped.kept.iter().map(|k| (k.seed, k.weight.to_bits(), k.block)).collect::<Vec<_>>(),
                   v.kept.iter().map(|k| (k.seed, k.weight.to_bits(), k.block)).collect::<Vec<_>>());
    }

    /// Athenaeum issue #46: an_absurd_budget_selects_every_seed_without_overflow. A limit at the top of `usize` visits
    /// every candidate, the uncapped visit's seeds and weights, and `⌈N / 2⌉` and `N - ⌈N / 2⌉` do not overflow
    /// (`(n + 1) / 2` panics at `usize::MAX` in a debug build and wraps to 0 in a release one).
    #[test]
    fn an_absurd_limit_visits_every_candidate_without_overflow() {
        let uncapped = limited(100, 1_000_000, |i| i % 10 == 0);
        let key = |v: &Visited<usize>| v.kept.iter().map(|k| (k.seed, k.weight.to_bits(), k.block)).collect::<Vec<_>>();
        // `1 << (BITS - 2)` is 2^62 on a 64-bit target and 2^30 on a 32-bit one (a literal 2^62 does not compile there)
        for n in [usize::MAX, usize::MAX / 2, 1usize << (usize::BITS - 2)] {
            let v = limited(100, n, |i| i % 10 == 0);
            assert!(v.whole && v.visited == 100 && v.kept.len() == 100, "N {n}");
            assert!(v.kept.iter().all(|k| k.block && k.weight == 1.0), "N {n}");
            assert_eq!(key(&v), key(&uncapped), "N {n}");
        }
    }

    #[test]
    fn exactly_n_voters_with_candidates_left_is_not_whole() {
        // 10 voters at seeds 0, 10, ..., 90 of 100 candidates, N 10: the 10th voter is not the last candidate
        let v = limited(100, 10, |i| i % 10 == 0);
        assert!(!v.whole);
        assert!(v.visited < 100);
        let rest: Vec<&Kept<usize>> = v.kept.iter().filter(|k| !k.block).collect();
        assert!(!rest.is_empty() && rest.iter().all(|k| k.weight != 1.0), "the rest's weights are R / visited");
    }

    #[test]
    fn exactly_n_voters_on_the_last_candidate_is_whole() {
        // the only voters sit at seeds 90..100 and N is 10: the 10th voter is the last candidate
        let v = limited(100, 10, |i| i >= 90);
        assert!(v.whole && v.visited == 100);
        assert!(v.kept.iter().all(|k| k.weight == 1.0));
    }

    #[test]
    fn the_block_bit_is_set_on_exactly_the_fits_the_block_visited() {
        let v = limited(400, 40, |i| i % 2 == 0);
        // the block ends at its 20th voter (seed 38): seeds 0..=38 are the block
        assert!(v.kept.iter().all(|k| k.block == (k.seed <= 38)));
        assert_eq!(v.kept.iter().filter(|k| k.block).count(), 39);
    }

    #[test]
    fn a_block_that_ends_the_list_leaves_no_rest() {
        let v = limited(30, 100, |i| i % 2 == 0);
        assert!(v.whole && v.kept.iter().all(|k| k.block));
        // N 1: ceil(1 / 2) = 1 block voter and no rest voter wanted
        let v = limited(30, 1, |i| i % 2 == 0);
        assert_eq!(v.kept.len(), 1);
        assert!(!v.whole && v.kept[0].block);
    }

    /// A limit run with the block's floor of `stars` kept fits (see [`limited`]): seed `i` votes when `votes(i)` and is a
    /// fit the host keeps when `keeps(i)`.
    fn floored(
        len: usize,
        n: usize,
        stars: usize,
        votes: impl Fn(usize) -> bool + Sync,
        keeps: impl Fn(usize) -> bool + Sync,
    ) -> Visited<usize> {
        let cand: Vec<usize> = (0..len).collect();
        run_limit(&cand, n, stars, |idx| idx.to_vec(), |&i| votes(i), |&i| keeps(i))
    }

    #[test]
    fn a_floor_above_half_n_makes_the_block_that_many_kept_fits_and_leaves_the_rest_its_own_count() {
        // every third seed votes and is kept; N 20 with a floor of 50: the block is the brightest 50 of them (seeds 0, 3,
        // ..., 147, 148 visits) at weight 1; the rest still wants N - ceil(N / 2) = 10 voters
        let v = floored(900, 20, 50, |i| i % 3 == 0, |i| i % 3 == 0);
        let block: Vec<&Kept<usize>> = v.kept.iter().filter(|k| k.block).collect();
        assert_eq!(block.len(), 148);
        assert!(block.iter().enumerate().all(|(k, b)| b.seed == k && b.weight == 1.0));
        assert_eq!(block.iter().filter(|b| b.result % 3 == 0).count(), 50);
        let rest: Vec<&Kept<usize>> = v.kept.iter().filter(|k| !k.block).collect();
        assert_eq!(rest.iter().filter(|k| k.result % 3 == 0).count(), 10, "the rest keeps N - ceil(N / 2) voters");
        // the rest is the van der Corput order over what is left (R = 900 - 148), at weight R / visited
        let order = vdc_order(900 - 148);
        assert!(rest.iter().zip(&order).all(|(k, &o)| k.seed == 148 + o));
        let want = (900.0 - 148.0) / rest.len() as f64;
        assert!(rest.iter().all(|k| k.weight == want && k.seed >= 148));
        assert!(!v.whole);
    }

    /// Codex r1 P1-1: the floor counts the fits the host keeps, not the voters. Every second seed votes; only every fifth
    /// seed is a fit the host keeps (the others fail its cuts): a floor of 40 takes the block to the 40th kept fit, seed
    /// 195, where 98 voters are in it, not to the 40th voter.
    #[test]
    fn the_floor_counts_the_fits_the_host_keeps_not_the_voters() {
        let v = floored(900, 20, 40, |i| i % 2 == 0, |i| i % 5 == 0);
        let block: Vec<usize> = v.kept.iter().filter(|k| k.block).map(|k| k.seed).collect();
        assert_eq!(block, (0..=195).collect::<Vec<_>>());
        assert_eq!(v.kept.iter().filter(|k| k.block && k.result % 5 == 0).count(), 40);
        // counting the voters as kept fits stops at the 40th voter (seed 78): the block is the shorter one
        let by_votes = floored(900, 20, 40, |i| i % 2 == 0, |i| i % 2 == 0);
        assert_eq!(by_votes.kept.iter().filter(|k| k.block).count(), 79);
        // the voter count is not given up: with kept fits all up front, the block still ends at ceil(N / 2) voters
        let early = floored(900, 20, 11, |i| i % 2 == 0, |i| i < 11);
        let block: Vec<usize> = early.kept.iter().filter(|k| k.block).map(|k| k.seed).collect();
        assert_eq!(block, (0..=18).collect::<Vec<_>>(), "10 voters (seeds 0, 2, .., 18), 11 kept fits (seeds 0..=10)");
        // a kept fit that does not vote counts for the floor and not for the block's voters
        let silent = floored(900, 20, 30, |i| i % 3 == 0, |i| i % 3 != 0);
        let block = silent.kept.iter().filter(|k| k.block).count();
        assert_eq!(block, 45, "30 kept (seeds not divisible by 3) are reached at seed 44; 15 voters are in it");
    }

    /// Athenaeum #37, Codex r2 P1-1: the floor holds for every positive budget, also one at or under ⌈N / 2⌉, because a
    /// voter need not pass the host's cuts. N 40 (⌈N / 2⌉ = 20), a budget of 20: voters at every third seed, fits the host
    /// keeps at every seventh. The voters alone end the block at the 20th (seed 57) with 9 kept fits; the floor goes on to
    /// the 20th kept fit, seed 133.
    #[test]
    fn a_floor_at_or_under_half_n_still_holds_when_the_voters_fail_the_hosts_cuts() {
        let v = floored(900, 40, 20, |i| i % 3 == 0, |i| i % 7 == 0);
        let block: Vec<usize> = v.kept.iter().filter(|k| k.block).map(|k| k.seed).collect();
        assert_eq!(block, (0..=133).collect::<Vec<_>>());
        assert_eq!(v.kept.iter().filter(|k| k.block && k.result % 7 == 0).count(), 20, "20 kept fits in the block");
        assert!(v.kept.iter().filter(|k| k.block && k.result % 3 == 0).count() >= 20, "and the block's 20 voters");
        let alone = floored(900, 40, 0, |i| i % 3 == 0, |i| i % 7 == 0);
        assert_eq!(alone.kept.iter().filter(|k| k.block).count(), 58, "no floor: 20 voters, seeds 0..=57");
        // the rest still draws its own N - ceil(N / 2) = 20 voters
        assert_eq!(v.kept.iter().filter(|k| !k.block && k.result % 3 == 0).count(), 20);
    }

    /// A field at the default-like limit where the first ⌈N / 2⌉ voters already hold the budget in kept fits (every
    /// voter is a fit the host keeps): a floor of any size up to ⌈N / 2⌉ gives the visit no floor gives, bit for bit.
    #[test]
    fn a_floor_the_first_half_voters_already_hold_and_no_floor_give_the_visit_the_limit_alone_gives() {
        for n in [1usize, 2, 3, 5, 10, 21, 40, 99, 2000] {
            let half = n.div_ceil(2);
            let alone = floored(7000, n, 0, |i| i % 3 == 0, |i| i % 3 == 0);
            for fl in [1usize, half / 2, half.saturating_sub(1), half] {
                assert_eq!(floored(7000, n, fl, |i| i % 3 == 0, |i| i % 3 == 0), alone, "n {n} floor {fl}");
            }
            // and the one without the parameter's meaning is the pre-#37 count: block half voters
            let block: Vec<&Kept<usize>> = alone.kept.iter().filter(|k| k.block).collect();
            assert_eq!(block.iter().filter(|b| b.result % 3 == 0).count(), half, "n {n}");
        }
        // kept fits that are not all voters but still reach the budget inside the first ⌈N / 2⌉ voters: the same
        let alone = floored(900, 40, 0, |i| i % 3 == 0, |i| i % 2 == 0);
        assert_eq!(floored(900, 40, 20, |i| i % 3 == 0, |i| i % 2 == 0), alone);
    }

    #[test]
    fn a_floor_over_the_fits_there_are_makes_the_frame_whole_and_limit_0_visits_nothing() {
        // 10 voters in all: a floor of 500 ends the block at the list's end, whole, every weight 1
        let v = floored(100, 20, 500, |i| i % 10 == 0, |i| i % 10 == 0);
        assert!(v.whole && v.kept.iter().all(|k| k.block && k.weight == 1.0));
        // limit 0: nothing is visited, whatever the floor
        let v = floored(100, 0, 500, |_| true, |_| true);
        assert!(v.kept.is_empty() && !v.whole);
    }

    #[test]
    fn the_cut_is_the_same_whatever_the_chunk_a_floored_block_ends_in() {
        // the block ends in the second chunk (CHUNK 256): the kept fits equal the one-by-one scan
        let (votes, keeps) = (|i: usize| i % 2 == 0, |i: usize| i % 5 == 0);
        let v = floored(3000, 20, 80, votes, keeps);
        let end = (0..).filter(|&i| keeps(i)).nth(79).unwrap();
        assert!(end > CHUNK && v.kept.iter().filter(|k| k.block).count() == end + 1);
    }

    #[test]
    fn the_block_floor_keeps_a_fit_by_eccentricity_and_fit_snr_like_registration() {
        let f = |fwhm_x: f64, fwhm_y: f64, residual: f64| {
            let mut s = StarOutcome::blank().fit;
            s.fwhm_x = fwhm_x;
            s.fwhm_y = fwhm_y;
            s.residual = residual;
            s
        };
        let floor = BlockFloor { stars: 10, max_eccentricity: 0.5, min_fit_snr: 10.0 };
        assert!(floor.keeps(&f(3.0, 3.0, 0.02)));
        assert!(!floor.keeps(&f(10.0, 1.0, 0.02)), "elongated");
        assert!(!floor.keeps(&f(3.0, 3.0, 0.5)), "1 / residual 2 is under 10");
        assert!(floor.keeps(&f(3.0, 3.0, 0.0)) && floor.keeps(&f(3.0, 3.0, -1.0)), "a residual of 0 or less passes");
        // 0.125 is exact in f32: a 1 / residual of exactly 8 passes a cut of 8
        assert!(BlockFloor { min_fit_snr: 8.0, ..floor }.keeps(&f(3.0, 3.0, 0.125)), "1 / residual exactly the cut passes");
    }

    /// Athenaeum #37, Codex r2 P2-3: the count is at the precision the artifact stores (`f32`). A residual of `0.1_f64` is
    /// `0.100000001490116…` as an `f32`: its `1 / residual` is just under 10 and registration, reading the file, does not
    /// keep it; the floor must not count it. Likewise an eccentricity that crosses the cut only after the `f32` rounding.
    #[test]
    fn the_block_floor_keeps_a_fit_at_the_precision_a_stored_list_holds() {
        let f = |fwhm_x: f64, fwhm_y: f64, residual: f64| {
            let mut s = StarOutcome::blank().fit;
            s.fwhm_x = fwhm_x;
            s.fwhm_y = fwhm_y;
            s.residual = residual;
            s
        };
        let floor = BlockFloor { stars: 10, max_eccentricity: 0.5, min_fit_snr: 10.0 };
        // in f64 `1 / 0.1` is exactly 10.0 (kept); the stored f32 residual is above 0.1 (1 / r under 10)
        assert!(1.0 / 0.1f64 >= 10.0 && 1.0 / f64::from(0.1f64 as f32) < 10.0);
        assert!(!floor.keeps(&f(3.0, 3.0, 0.1)), "the stored residual is over 0.1: its 1 / residual is under 10");
        assert!(floor.keeps(&f(3.0, 3.0, f64::from(0.1f64 as f32) - 1e-4)));
        // a width pair whose f64 eccentricity is a hair over the cut and whose stored (f32) one is the cut itself
        let (x, y) = (3.000_000_1f64, 1.5f64);
        let cut = eccentricity_of(f64::from(x as f32), f64::from(y as f32));
        assert!(eccentricity_of(x, y) > cut, "unrounded, the pair is over the cut");
        let at = BlockFloor { max_eccentricity: cut, ..floor };
        assert!(at.keeps(&f(x, y, 0.02)), "the stored widths sit exactly on the cut: kept");
        assert!(!BlockFloor { max_eccentricity: cut - 1e-9, ..floor }.keeps(&f(x, y, 0.02)));
    }

    #[test]
    fn the_weighted_median_with_unit_weights_is_the_plain_median_bit_for_bit() {
        let mut v = vec![(3.0, 1.0), (1.0, 1.0), (2.0, 1.0), (10.0, 1.0)];
        assert_eq!(weighted_median(&mut v).unwrap().to_bits(), 2.5f64.to_bits());
        let mut v = vec![(3.0, 1.0), (1.0, 1.0), (2.0, 1.0)];
        assert_eq!(weighted_median(&mut v).unwrap().to_bits(), 2.0f64.to_bits());
        assert!(weighted_median(&mut []).is_none());
    }

    #[test]
    fn the_weighted_median_follows_the_weights() {
        // value 1 stands for 1, value 2 for 5, value 9 for 1: cumulative 1, 6 >= 3.5 -> 2
        let mut v = vec![(9.0, 1.0), (1.0, 1.0), (2.0, 5.0)];
        assert_eq!(weighted_median(&mut v), Some(2.0));
        // an exact half: weights 1, 1, 2 -> half 2 is reached at the second value exactly: the midpoint of it and the next
        let mut v = vec![(1.0, 1.0), (2.0, 1.0), (7.0, 2.0)];
        assert_eq!(weighted_median(&mut v), Some(4.5));
        let mut v = vec![(4.0, 2.5)];
        assert_eq!(weighted_median(&mut v), Some(4.0));
    }
}
