//! The per-star clipped-star test (Athenaeum #35): which seeds of a plane are clipped stars, each judged on its own
//! region, as the released path judged them (`photometry::saturation_verdict`, rustafits 456fa4d), with the clip read
//! where the star is.
//!
//! A flagged star stays in the star list, flagged SATURATED: it is fitted apart without its pixels at or above its own
//! level, never votes and is in no frame figure (`plane::fit_seeds`). It takes no place in the star limit's order. A
//! seed that is not flagged keeps the one path's handling of a pixel at or above its floor: no candidate when its 3 × 3
//! holds one, flagged and not fitted when its start window does, the pixel left out and the fit flagged when its grown
//! window does.
//!
//! The steps, per plane, all before the fits:
//!
//! 1. **The plane's range.** `range = min(plane max, norm) − bg` when the plane shows clip evidence before any fit: a
//!    tie (two or more present pixels at the plane maximum) or a seed whose 3 × 3 passes the plateau test on the plane
//!    anchored at full scale (`range = norm − bg`). Without evidence the anchored `norm − bg`, so the brightest star of a
//!    clip-free plane does not set the range itself (production's R13b-12 rule for its pre-fit clauses, 456fa4d
//!    `population.rs`, applied here to the verdict too; the released verdict read the plane's own range always, which
//!    flagged that star).
//! 2. **The certified cores.** The released evidence ([`photometry::derive_clip_floor`]): the seeds whose `pixel0` lies
//!    within the clip band of that range (`pixel0 − bg ≥ 0.9·range`) are judged on it, and a core is certified when its
//!    verdict is flagged both by clause 1 (the fitted amplitude beyond the range) and by clause 2 (a plateau whose
//!    `pixel0` lies in the band). Its **clip sample**, a clip the plane shows at that place, is the median of its 3 × 3
//!    pixels at or above its plateau's level, not its `pixel0` alone: a plateau passes with an edge pixel as `pixel0`,
//!    up to 0.1 of the range under the clip (#35 A3: on set 174 such cores lowered the local clip under 30 unclipped
//!    voters at radius 0.66 and beyond, raw peaks 0.94 to 0.98 of the clip). The median of the plateau's pixels is
//!    the clip while at most half of them stand off it.
//! 3. **The local clip** `L` at a seed. **An exact clip:** when the plane ties and a certified core's 3 × 3 holds a pixel
//!    at the tie, the tie is the clip everywhere, `L = tie` for every seed (production's first evidence: a core whose
//!    `pixel0` lies under the tie is a clipped core seen off its centre, its `pixel0` an edge pixel beside tied ones, or a
//!    flat top under the clip, never a lower clip). Otherwise (no tie, or a tie no certified core touches: hot pixels
//!    above a full-well clip) `L` is the least of the tie level (when the plane ties) and the clip samples of the
//!    [`LOCAL_CORES`] certified cores nearest the seed; none when the plane has neither. Flat division spreads a clip `C`
//!    over `C / flat(x, y)`, so one frame-wide level (the lowest core) flags unclipped stars where the flat is low (the
//!    vignetted corners, whose clip is higher) and misses clips where the flat is higher than at every core. The
//!    star's range is `R = L − bg` (the plane's range when it has no `L`), its floor `F = L` on a tie and
//!    `L − FLOOR_SCATTER·(L − bg)` otherwise (the clip's own pixel-to-pixel scatter after the flat; [`FLOOR_SCATTER`]).
//! 4. **The verdict**, on the star's own region at `R` and `F`, the three clauses of the released verdict, each alone
//!    enough: (1) the censored fit's amplitude `> R`, counted only when a pixel of the star's own 3 × 3 about its seed
//!    pixel was left out of the fit (its 3 × 3 maximum at or above the verdict's exclusion level: a fit whose excluded
//!    pixels are a neighbour's clipped core reads the neighbour); (2) a plateau and `pixel0 − bg ≥ 0.9·R`; (3) no plateau
//!    and the 3 × 3 maximum `≥ F`. The verdict's fit leaves out the pixels at or above the plateau's level, and without
//!    a plateau those at or above `F` when the star has a local clip (the level its refit reads), full scale without
//!    one: full scale censored a star the flat had lifted above it under its own floor, and clause 1 flagged it (#35
//!    A3, set 174 frame 80021). A core with too few pixels under its level is refused `MostlySaturated`, as the released path
//!    refused it. The verdict runs only where a clause can fire: clauses 2 and 3 need the 3 × 3 maximum at
//!    `0.9·R` or more above the sky, so the seeds whose 3 × 3 maximum stands under [`PREFILTER`] `· R` are not judged
//!    (clause 1 alone could fire there, from a fit four times its own peak; the measured runs show none).
//!
//! On a tie plane whose clipped cores reach the tie (every raw frame with an ADC clip on a star) `L` and `F` are the tie
//! for every seed and the plane's lowest floor is the tie, as before #35; a raw frame's voters move only where clause 2
//! flags a plateau within 0.1 of the range under the tie (a full-well clip under the ADC code) or clause 1 a star whose
//! censored fit left out a pixel of its own 3 × 3 under the tie (a plateau's level).
//!
//! What reads it: the candidates and the fits read each seed's own floor and flag; the mono gain cells and the list
//! entry read the plane's lowest floor ([`StarSat::lowest`], the plane's pixels, not its stars); the ring census reads
//! each star's floor, flagged or not (its own clip test: a star whose core holds a pixel at its floor is not testable,
//! and a clipped donut, whose hole is not clipped, stays a ring, as before #35). No frame figure and no verdict signal
//! reads a flagged star's fit ([`super::plane::SeedOutcome::clip_flagged`]).
//!
//! A mosaic is judged on its green sites (the mask): a seed whose rounded centre is not a green site has no `pixel0`,
//! so no plateau and no clause 2; clauses 1 and 3 still apply.
//!
//! Failure modes: a clipped star whose local clip no nearby core shows (a flat bump above every core near it by more
//! than [`FLOOR_SCATTER`], clipped on too few pixels for a plateau and with a fit amplitude under `R`) is missed; an
//! unclipped star within [`FLOOR_SCATTER`] of its local clip and without a plateau is flagged (on set 174's raw truth 4
//! to 11 peaks a frame, all but one at a raw peak of 0.98 of the ADC clip or more); a core more than half of whose
//! plateau pixels stand off the clip gives a clip sample under it; a plane whose clipped
//! stars are all one-pixel clips and that has no tie shows no core, so only clause 1 flags there. **The exact clip's
//! limit:** a flat-divided file that ties (an integer file read as raw, or a calibrated file a writer truncated at full
//! scale) whose maximum ties inside a core where the flat is low (a vignetted corner, whose clip is the highest) takes
//! the tie as its one level: its clipped stars where the flat is higher are flagged by their plateaus alone (clause 2),
//! and one clipped on too few pixels for a plateau is missed.
//!
//! # References
//!
//! - Bertin, E., & Arnouts, S. (1996). SExtractor: Software for source extraction. *Astronomy and Astrophysics
//!   Supplement Series*, 117, 393. (A saturation flag per object, against a level in the image's units: here one
//!   level per star, which its verdict, its censored fit and its refit all read.)
//! - Huber, P. J. (1981). *Robust Statistics*. Wiley. (The median as a location estimate whose breakdown point is one
//!   half: a core's clip sample, the median of its plateau's pixels, which an edge pixel does not move.)
//! - Moffat, A. F. J. (1969). A theoretical investigation of focal stellar images in the photographic emulsion and
//!   application to photographic photometry. *Astronomy and Astrophysics*, 3, 455. (The profile the censored fit
//!   reads: clause 1's amplitude.)
//! - Janesick, J. R. (2001). *Scientific Charge-Coupled Devices*. SPIE Press. (Full-well and ADC saturation, and the
//!   flat field's pixel response non-uniformity that spreads a clip after the flat.)
//!
//! Programs read (no code taken; Siril is GPL and was read only): Siril `src/algos/star_finder.c` at 2a724774d (a
//! plateau of near-equal pixels at the top of a star, and a fitted amplitude beyond the image's range, each flag a star
//! saturated; saturated stars are left out of the FWHM); PixInsight PCL `PSFEstimator` (a level relative to the image).

use std::sync::Arc;

use crate::analysis::fitting::PixelSample;

use super::diagnostics::RefusalReason;
use super::fit::{self, FitParams, Seed};
use super::photometry::{self, plateau_test, SaturationPlane, PLATEAU_RANGE};
use super::robust;

/// The certified cores nearest a seed whose least clip sample is its local clip.
pub(crate) const LOCAL_CORES: usize = 6;
/// The floor's margin under a local clip that is not a tie, as a share of the clip above the sky: the scatter of a
/// clip's pixels after the flat. Set 174's raw truth (#35 A3, cores' median samples, [`LOCAL_CORES`] of them): at 1 %
/// 0 to 1 of 366 to 510 small clipped cores a frame lie under it, and 4 to 11 unclipped peaks a frame over it, all but
/// one at a raw peak of 0.98 of the clip or more; at 0.5 % (#35 A) one-pixel clips 0.06 % to 0.16 % under it voted.
pub(crate) const FLOOR_SCATTER: f64 = 0.01;
/// The seeds judged: those whose 3 × 3 maximum stands at least this share of the star's range above the sky.
pub(crate) const PREFILTER: f64 = 0.25;

/// A seed's verdict.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Verdict {
    /// Not judged, or judged and no clause fired.
    Clear,
    /// A clause fired: the star is fitted without its pixels at or above `level` (its plateau level when it has one,
    /// else its floor, else full scale).
    Flagged { level: f64 },
    /// The verdict refused the core: too few pixels under its level (`MostlySaturated`).
    Refused,
}

/// One seed's saturation facts.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct SeedSat {
    /// The local clip `L`, working units; infinite when the plane has none.
    pub clip: f64,
    /// The floor `F` from which a pixel of the seed's window is saturated; infinite when the plane has no clip.
    pub floor: f64,
    pub verdict: Verdict,
}

/// The plane's per-star saturation ([`star_saturation`]).
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct StarSat {
    /// One entry per seed, in list order.
    pub seeds: Vec<SeedSat>,
    /// The plane's lowest floor (the least of the seeds' floors, the tie when there are no seeds), infinite for none:
    /// what reads the plane's pixels rather than its stars reads it.
    pub lowest: f64,
    /// The clip evidence: 1 for a tie, plus the certified cores.
    pub evidence: usize,
    /// The reported clip floor of the plane's own range ([`photometry::derive_clip_floor`] on `sat`), when the cores'
    /// pass already read it (the plane's range is its own); `None` when it did not.
    pub own_floor: Option<Option<(f64, usize)>>,
}

impl StarSat {
    /// Seed `i`'s floor.
    pub(crate) fn floor(&self, i: usize) -> f64 {
        self.seeds.get(i).map_or(self.lowest, |s| s.floor)
    }

    /// Seed `i`'s verdict.
    pub(crate) fn verdict(&self, i: usize) -> Verdict {
        self.seeds.get(i).map_or(Verdict::Clear, |s| s.verdict)
    }

    /// The tie rule alone (no verdict, every floor the tied maximum or none): given positions, which carry no detection,
    /// and the old rule a test holds the new one against.
    pub(crate) fn tie_only(sat: &SaturationPlane, n: usize) -> StarSat {
        let tie = tie_level(sat);
        StarSat {
            seeds: vec![SeedSat { clip: tie, floor: tie, verdict: Verdict::Clear }; n],
            lowest: tie,
            evidence: usize::from(tie.is_finite()),
            own_floor: None,
        }
    }

    /// How many seeds are flagged or refused.
    #[cfg(test)]
    pub(crate) fn flagged(&self) -> usize {
        self.seeds.iter().filter(|s| s.verdict != Verdict::Clear).count()
    }
}

/// The tied plane maximum, else infinite.
pub(crate) fn tie_level(sat: &SaturationPlane) -> f64 {
    if sat.max_count >= 2 {
        sat.plane_max
    } else {
        f64::INFINITY
    }
}

/// The 3 × 3 present pixels about seed `s`'s rounded centre into `stamp` (image coordinates), and their maximum
/// (negative infinity when none).
fn stamp3(data: &[f32], mask: Option<&[bool]>, w: usize, h: usize, s: &Seed, stamp: &mut Vec<PixelSample>) -> f64 {
    stamp.clear();
    let (px, py) = ((s.x + 0.5).floor(), (s.y + 0.5).floor());
    let mut top = f64::NEG_INFINITY;
    if !(px.is_finite() && py.is_finite()) {
        return top;
    }
    for dy in -1..=1i64 {
        for dx in -1..=1i64 {
            let (x, y) = (px as i64 + dx, py as i64 + dy);
            if x < 0 || y < 0 || x >= w as i64 || y >= h as i64 {
                continue;
            }
            let i = y as usize * w + x as usize;
            if !(data[i].is_finite() && mask.map_or(true, |m| m[i])) {
                continue;
            }
            let v = f64::from(data[i]);
            top = top.max(v);
            stamp.push(PixelSample { x: x as f64, y: y as f64, value: v });
        }
    }
    top
}

/// A uniform grid over the certified cores for their `k` nearest to a point.
struct CoreGrid<'a> {
    cores: &'a [(f64, f64, f64)],
    cell: f64,
    nx: usize,
    ny: usize,
    cells: Vec<Vec<usize>>,
}

impl<'a> CoreGrid<'a> {
    fn new(cores: &'a [(f64, f64, f64)], w: usize, h: usize) -> CoreGrid<'a> {
        let area = (w.max(1) * h.max(1)) as f64;
        // about four cores to a cell
        let cell = (4.0 * area / cores.len().max(1) as f64).sqrt().max(8.0);
        let nx = ((w as f64 / cell).ceil() as usize).max(1);
        let ny = ((h as f64 / cell).ceil() as usize).max(1);
        let mut cells = vec![Vec::new(); nx * ny];
        for (k, &(x, y, _)) in cores.iter().enumerate() {
            let (cx, cy) = Self::cell_of(x, y, cell, nx, ny);
            cells[cy * nx + cx].push(k);
        }
        CoreGrid { cores, cell, nx, ny, cells }
    }

    fn cell_of(x: f64, y: f64, cell: f64, nx: usize, ny: usize) -> (usize, usize) {
        let c = |v: f64, n: usize| ((v / cell).floor().max(0.0) as usize).min(n - 1);
        (c(x, nx), c(y, ny))
    }

    /// The least clip sample of the `k` cores nearest `(x, y)` (ties by distance broken by core order); `None` without
    /// cores.
    fn least_of_nearest(&self, x: f64, y: f64, k: usize, found: &mut Vec<(f64, usize)>) -> Option<f64> {
        if self.cores.is_empty() || k == 0 {
            return None;
        }
        found.clear();
        let (qx, qy) = Self::cell_of(x, y, self.cell, self.nx, self.ny);
        let reach = self.nx.max(self.ny);
        for r in 0..=reach {
            let (x0, x1) = (qx.saturating_sub(r), (qx + r).min(self.nx - 1));
            let (y0, y1) = (qy.saturating_sub(r), (qy + r).min(self.ny - 1));
            for cy in y0..=y1 {
                for cx in x0..=x1 {
                    // the ring r only: the cells of Chebyshev distance r from the query's cell
                    if cx.abs_diff(qx).max(cy.abs_diff(qy)) != r {
                        continue;
                    }
                    for &j in &self.cells[cy * self.nx + cx] {
                        let (px, py, _) = self.cores[j];
                        found.push(((px - x).powi(2) + (py - y).powi(2), j));
                    }
                }
            }
            if found.len() >= k {
                found.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
                // a core beyond ring r is at least r cells from the query
                let bound = (r as f64 * self.cell).powi(2);
                if found[k - 1].0 <= bound || r == reach {
                    break;
                }
            }
        }
        found.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
        found.iter().take(k).map(|&(_, j)| self.cores[j].2).reduce(f64::min)
    }
}

/// The plane's per-star saturation (the module's steps 1 to 4): `data` the fit's plane in working units, `mask` its
/// present pixels (a mosaic's green sites), `seeds` the detection list, `sat` the plane's saturation inputs,
/// `field_fwhm` the detection's field width (the verdict's region; no verdict is made without a finite one).
/// `prefilter` false judges every seed (the test that the prefilter moves no flag).
#[allow(clippy::too_many_arguments)]
pub(crate) fn star_saturation(
    data: &[f32],
    mask: Option<&[bool]>,
    w: usize,
    h: usize,
    seeds: &[Seed],
    sat: &SaturationPlane,
    field_fwhm: f64,
    pool: Option<&Arc<rayon::ThreadPool>>,
    prefilter: bool,
) -> StarSat {
    let n = seeds.len();
    let tie = tie_level(sat);
    if !(sat.range.is_finite() && sat.norm.is_finite()) {
        return StarSat::tie_only(sat, n);
    }
    // 1. the plane's range: its own with clip evidence before any fit, else the full scale's
    let anchored = SaturationPlane { range: sat.norm - sat.bg, ..*sat };
    let mut stamp: Vec<PixelSample> = Vec::with_capacity(9);
    let mut tops = Vec::with_capacity(n);
    let mut plateau_core = false;
    for s in seeds {
        tops.push(stamp3(data, mask, w, h, s, &mut stamp));
        plateau_core = plateau_core || (tie.is_infinite() && plateau_test(&stamp, s.x, s.y, &anchored).is_some());
    }
    let plane = if tie.is_finite() || plateau_core { *sat } else { anchored };
    let fw_ok = field_fwhm.is_finite() && field_fwhm > 0.0;
    let params = FitParams::default();
    // 2. the certified cores: the band seeds judged on the plane's range
    let band = (1.0 - PLATEAU_RANGE) * plane.range;
    let high: Vec<usize> = (0..n)
        .filter(|&i| {
            let s = &seeds[i];
            let (px, py) = ((s.x + 0.5).floor(), (s.y + 0.5).floor());
            if !(px >= 0.0 && py >= 0.0 && px < w as f64 && py < h as f64) {
                return false;
            }
            let j = py as usize * w + px as usize;
            mask.map_or(true, |m| m[j]) && data[j].is_finite() && f64::from(data[j]) - sat.bg >= band
        })
        .collect();
    let pass1 = if fw_ok && !high.is_empty() {
        let hs: Vec<Seed> = high.iter().map(|&i| seeds[i]).collect();
        fit::verdict_pass_each(data, w, h, &hs, &params, mask, field_fwhm, &vec![(plane, plane.norm); hs.len()], pool)
    } else {
        Vec::new()
    };
    let ok_verdicts = || {
        pass1.iter().filter_map(|p| match &p.verdict {
            Some(Ok(v)) => Some(v),
            _ => None,
        })
    };
    // the certified cores, each a seed index and its clip sample: the median of its 3 × 3 pixels at or above its
    // plateau's level (a certified core has a plateau), not its `pixel0` alone, which may be an edge pixel of the
    // plateau up to 0.1 of the range under the clip (#35 A3: set 174's unclipped voters lost under such a core)
    let mut sample = Vec::with_capacity(9);
    let certified: Vec<(usize, f64)> = high
        .iter()
        .zip(pass1.iter())
        .filter_map(|(&i, p)| match &p.verdict {
            Some(Ok(v)) if v.by_amplitude && v.by_plateau_clip && v.pixel0.is_finite() => {
                stamp3(data, mask, w, h, &seeds[i], &mut stamp);
                sample.clear();
                sample.extend(stamp.iter().map(|q| q.value).filter(|&q| q >= v.level));
                Some((i, robust::median_f64(&mut sample)))
            }
            _ => None,
        })
        .collect();
    let cores: Vec<(f64, f64, f64)> = certified.iter().map(|&(i, p0)| (seeds[i].x, seeds[i].y, p0)).collect();
    // an exact clip: a certified core whose 3 × 3 holds a pixel at the tie shows the tie is the clip, so it is the clip
    // everywhere (production's first evidence); a core under it is a clip seen off its centre or a flat top under the
    // clip, not a lower clip (#35 A2: on the raw corpus 116 of 169 tie rows took L under the tie, median 0.976 of it)
    let exact = tie.is_finite() && certified.iter().any(|&(i, _)| tops[i] >= tie);
    let own_floor = (plane.range.to_bits() == sat.range.to_bits())
        .then(|| if fw_ok { photometry::derive_clip_floor(sat, ok_verdicts()) } else { photometry::derive_clip_floor(sat, std::iter::empty()) });
    // 3. each seed's local clip, floor and range
    let grid = CoreGrid::new(&cores, w, h);
    let mut found = Vec::new();
    let mut out: Vec<SeedSat> = Vec::with_capacity(n);
    let mut ranges: Vec<f64> = Vec::with_capacity(n);
    for s in seeds {
        let near = if exact { None } else { grid.least_of_nearest(s.x, s.y, LOCAL_CORES, &mut found) };
        let clip = near.map_or(tie, |c| c.min(tie));
        let floor = if !clip.is_finite() {
            f64::INFINITY
        } else if tie.is_finite() && clip.to_bits() == tie.to_bits() {
            clip
        } else {
            clip - FLOOR_SCATTER * (clip - sat.bg)
        };
        let r = clip - sat.bg;
        ranges.push(if r.is_finite() && r > 0.0 { r } else { plane.range });
        out.push(SeedSat { clip, floor, verdict: Verdict::Clear });
    }
    // 4. the verdict where a clause can fire
    let judged: Vec<usize> =
        (0..n).filter(|&i| !prefilter || tops[i] - sat.bg >= PREFILTER * ranges[i]).collect();
    if fw_ok && !judged.is_empty() {
        let js: Vec<Seed> = judged.iter().map(|&i| seeds[i]).collect();
        // a star with a local clip is censored at its own floor where it has no plateau, the level its refit reads
        // (#35 A3: full scale censored a star the flat lifted above it under its floor, and clause 1 flagged it)
        let planes: Vec<(SaturationPlane, f64)> = judged
            .iter()
            .map(|&i| {
                let floor = out[i].floor.is_finite().then_some(out[i].floor);
                (SaturationPlane { range: ranges[i], clip_floor: floor, ..*sat }, floor.unwrap_or(sat.norm))
            })
            .collect();
        let pass2 = fit::verdict_pass_each(data, w, h, &js, &params, mask, field_fwhm, &planes, pool);
        for (&i, p) in judged.iter().zip(pass2.iter()) {
            out[i].verdict = match &p.verdict {
                // clause 1 reads a fit censored at the star's own clip only: a pixel of its own 3 × 3 about the seed
                // pixel was left out (`top3x3 ≥ level`, the verdict's exclusion). A fit that excluded no pixel is the
                // star's own fit on unclipped samples, and an amplitude above R there is a peak between samples (an
                // undersampled star: at FWHM 1.7 px the nearest green site of a star centred on a red one holds 0.39
                // of its peak), not a clip (set 174: 123 to 245 unclipped voters a frame flagged by it uncensored, #35
                // phase A); a fit whose excluded pixels are a neighbour's clipped core reads the neighbour's flux (#35
                // A2: an unclipped star 10 px from a clipped core passes R so, `clause_1_reads_the_stars_own_clip_…`)
                Some(Ok(v)) if v.by_plateau_clip || v.by_near_clip || (v.by_amplitude && v.top3x3 >= v.level) => Verdict::Flagged {
                    level: if v.plateau {
                        v.level
                    } else if out[i].floor.is_finite() {
                        out[i].floor
                    } else {
                        sat.norm
                    },
                },
                Some(Err(RefusalReason::MostlySaturated)) => Verdict::Refused,
                _ => Verdict::Clear,
            };
        }
    }
    let lowest = out.iter().map(|s| s.floor).fold(tie, f64::min);
    StarSat { seeds: out, lowest, evidence: usize::from(tie.is_finite()) + cores.len(), own_floor }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::star_measure::raw::{read_measurement_frame, RawPlanes};
    use crate::star_measure::{green, plane, MeasureOptions, PixelNoise};
    use std::path::Path;

    /// The file at `path` measured as `star_dump` measures it (N 1 000 000, the ring census on), with the verdict's
    /// prefilter on and off: each measurement's whole star list as text, and the flagged seeds.
    fn with_and_without_prefilter(path: &Path) -> (String, String, usize) {
        let frame = read_measurement_frame(path).expect("a readable frame");
        let opts = MeasureOptions {
            domain: frame.domain,
            pixel_noise: PixelNoise::White,
            ring_census: true,
            ..MeasureOptions::with_limit(1_000_000)
        };
        let run = |prefilter: bool| match &frame.planes {
            RawPlanes::Mono(p) => plane::measure_plane_by(p, frame.w, frame.h, &opts, None, prefilter, |_, s| s),
            RawPlanes::Cfa { mosaic, pattern } => {
                green::measure_green_sites_by(mosaic, frame.w, frame.h, *pattern, &opts, None, prefilter)
            }
            RawPlanes::Rgb(_) => panic!("a debayered file"),
        };
        let (on, off) = (run(true), run(false));
        let flagged = on.stars.iter().filter(|o| o.fit.flags.saturated()).count();
        (format!("{:?} {:?}", on.stars, on.frame), format!("{:?} {:?}", off.stars, off.frame), flagged)
    }

    /// The prefilter moves no flag (the measurement is the same bits) on the committed fixtures: the three one-path
    /// crops and the clipped set-174 crop.
    #[test]
    fn the_prefilter_moves_no_flag_on_the_fixtures() {
        let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests").join("fixtures").join("one_path");
        for name in ["mono_lab_512", "osc_lab_512", "mono_raw_lab_512", "osc_clipped_s174_352"] {
            let (on, off, flagged) = with_and_without_prefilter(&dir.join(format!("{name}.fits")));
            assert!(on == off, "{name}: the prefilter moved the measurement");
            eprintln!("{name}: prefilter moves nothing, {flagged} flagged");
        }
    }

    /// The same on the lab's full frames, named in `R35_FRAMES` (paths separated by `;`); run in release with
    /// `--ignored` (Athenaeum #35: set 174's four mosaics).
    #[test]
    #[ignore]
    fn the_prefilter_moves_no_flag_on_the_lab_frames() {
        let list = std::env::var("R35_FRAMES").expect("R35_FRAMES names the frames");
        for p in list.split(';').filter(|p| !p.is_empty()) {
            let (on, off, flagged) = with_and_without_prefilter(Path::new(p));
            assert!(on == off, "the prefilter moved the measurement of a lab frame");
            eprintln!("lab frame: prefilter moves nothing, {flagged} flagged");
        }
    }

    #[test]
    fn the_core_grid_finds_the_k_nearest() {
        // 50 cores on a line, clip sample = their index; the 6 nearest of x = 205 are 18..=23, least 18
        let cores: Vec<(f64, f64, f64)> = (0..50).map(|k| (10.0 * k as f64 + 3.0, 40.0, k as f64)).collect();
        let grid = CoreGrid::new(&cores, 600, 80);
        let mut found = Vec::new();
        for (x, want) in [(205.0, 18.0), (3.0, 0.0), (590.0, 44.0), (-50.0, 0.0)] {
            let brute = {
                let mut d: Vec<(f64, usize)> =
                    cores.iter().enumerate().map(|(j, c)| ((c.0 - x).powi(2) + (c.1 - 40.0).powi(2), j)).collect();
                d.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
                d.iter().take(6).map(|&(_, j)| cores[j].2).reduce(f64::min)
            };
            assert_eq!(grid.least_of_nearest(x, 40.0, 6, &mut found), brute, "x {x}");
            assert_eq!(brute, Some(want), "x {x}");
        }
        assert_eq!(CoreGrid::new(&[], 10, 10).least_of_nearest(1.0, 1.0, 6, &mut found), None);
    }
}
