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
//! **The full scale** `norm` comes with the plane's statistics (`saturation_plane` in the module root): a raw plane's
//! stated integer full scale; a calibrated plane's one unit (`ADU_SCALE`). The plane's own full scale is stated by the
//! reader, not guessed here (Athenaeum #48; #35 A6-A7, moved to the reader): `raw::read_measurement_frame` reads a
//! float file's family and full scale from its pixels (`raw::float_scale`: exact counts of the finite pixels above two
//! units and above each rung of the ladder) and divides the plane by it, so a file in 16-bit ADU reaches the test in the
//! unit range, its sky, noise and gain in the units the rest of the module reads. The reason (#35 A6, Codex r4): the
//! reader took a float FITS as calibrated with its samples as written, some programs write float in ADU (0 to 65535),
//! and its working copy then stood at ADU x 65535: with one unit as full scale and no certified floor the verdict
//! censored every pixel and refused every star `MostlySaturated`. The reader's rule (#35 A6-A7): ADU when more than 1 in
//! 1000 of the finite pixels stand above two units, so no lone pixel moves it, nor clipped cores the flat lifted above
//! one unit (under two units while the flat is 0.5 or more; above it, on fewer than 1 in 1000 pixels); the scale is the
//! first rung of the family's ladder (unit 1, 2; ADU 65535, 131071, ...) the plane is neither beyond (more than 1 in
//! 1000 above twice the rung) nor under (#35 A7, Codex r5 P2: half or more above the rung, which the sky cannot be, a
//! pedestal): a unit-range plane with a constant pedestal of one unit reads at two units, `(v + 1) / 2`, and the same
//! plane at 65535 ADU at 131071. Its limits, kept as written: a unit-range plane with more than 1 in 1000 pixels above
//! two units reads as ADU; a plane in ADU with no more than 1 in 1000 pixels above 2 ADU (its sky at 0, a near-empty
//! field with under 1 ADU of noise) reads as unit range; an integer plane wider than 16 bits takes its width from its
//! maximum (`raw::finite_max_full_scale`); and a plane a HOST states as calibrated is taken as the unit range:
//! stacking's in-place float light in ADU is censored at one unit and every star is `MostlySaturated` (Athenaeum issue
//! #60). The plane's `EGAIN` stays the header's: a file whose card is in other units states a gain in those.
//!
//! The steps, per plane, all before the fits:
//!
//! 1. **The plane's range.** `range = min(plane max, norm) − bg` when the plane shows clip evidence before any fit: a
//!    tie (two or more present pixels at the plane maximum) or a seed whose 3 × 3 passes the plateau test on the plane
//!    anchored at full scale (`range = norm − bg`). Without evidence the anchored `norm − bg`, so the brightest star of a
//!    clip-free plane does not set the range itself (production's R13b-12 rule for its pre-fit clauses, 456fa4d
//!    `population.rs`, applied here to the verdict too; the released verdict read the plane's own range always, which
//!    flagged that star). **The third evidence, a calibrated plane's alone, on a supported top:** with no tie, the range
//!    is anchored on a supported top, not on the plane maximum: the seeds by `pixel0` descending, the first whose 3 × 3
//!    passes the plateau test on its own range (`min(pixel0, norm) − bg`, no fit) and whose band (step 2 on that range)
//!    then certifies a core; the plane takes that range and those are its certified cores. At most [`ANCHOR_TRIES`]
//!    supported tops are tried (one band pass each, a range already tried is not tried again), and the walk ends where
//!    more than [`ANCHOR_TRIES`] seeds stand beyond a top's reach (`range / (1 − PLATEAU_RANGE)` above the sky: brighter
//!    stars stand above it, so it is no top of the plane). None certifies: the plane as before, its own range with an
//!    anchored plateau, the anchored plane without. The reason for the third evidence: a calibrated clip stands wherever
//!    the flat and the camera put it, `C / flat` in the file's scale, so a 14-bit camera calibrated to float clips near
//!    0.25 of full scale, and a clip anywhere under 0.7 of it fails the anchored plateau test (neighbours at 0.7 of the
//!    full-scale range); with no tie (the flat spread it) 59afb62 certified no core there, gave no star a floor and let
//!    every clipped star vote (#35 A4, Codex r2: the committed clipped crop at half its values). The reason for the
//!    supported top: the plane maximum may be one pixel with no support (a one-pixel clip where the flat is lowest, a hot
//!    pixel), and dbc88a8's band `0.9 × (min(plane max, norm) − bg)` then held no clipped core, so none was certified and
//!    every clipped star voted (#35 A5, Codex r3: the crop at half its values with one green pixel at 0.8); at or above
//!    full scale that pixel gave the plane's own range the anchored range's bits and the third evidence was skipped,
//!    and on a clip at 0.75 to 0.9 of full scale (an anchored plateau) one pixel above `clip / 0.9` did the same through
//!    the plane's own range. A raw plane and a tie plane keep their evidence as it was (a raw clip is an ADC code, a tie,
//!    or a full well near it).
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
//!    enough (the region is the fit's own, `fit::seed_pass`): (1) the censored fit's amplitude `> R`, counted only when a pixel of the star's own 3 × 3 about its seed
//!    pixel was left out of the fit (its 3 × 3 maximum at or above the verdict's exclusion level: a fit whose excluded
//!    pixels are a neighbour's clipped core reads the neighbour); (2) a plateau and `pixel0 − bg ≥ 0.9·R`; (3) no plateau
//!    and the 3 × 3 maximum `≥ F`. The verdict's fit leaves out the pixels at or above the plateau's level, and without
//!    a plateau those at or above `F` when the star has a local clip (the level its refit reads), full scale without
//!    one: full scale censored a star the flat had lifted above it under its own floor, and clause 1 flagged it (#35
//!    A3, set 174 frame 80021). A core with too few pixels under its level is refused `MostlySaturated`, as the released path
//!    refused it. The verdict runs only where a clause can fire: clauses 2 and 3 need the 3 × 3 maximum at
//!    `0.9·R` or more above the sky, so the seeds whose 3 × 3 maximum stands under [`PREFILTER`] `· R` are not judged
//!    (clause 1 alone could fire there, from a fit four times its own peak; the measured runs show none). A seed whose
//!    region cannot be built (its width-start box leaves the image, too few pixels, a donut) is judged by the two
//!    clauses that need no fit, on its 3 × 3 ([`pixel_verdict`]): clause 2 or clause 3 flags it, and its refusal is the
//!    flagged fit's (#35 A4, Codex r2: set 174 frame 79979, a seed 6 px from the edge whose 3 × 3 stood above its
//!    floor was read clear and was no candidate, flags 0).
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
//! and one clipped on too few pixels for a plateau is missed. **The third evidence's limits:** a clip-free plane's
//! brightest star is rarely flat-topped (at FWHM 3 px its neighbours stand at 0.5 to 0.75 of its peak, outside the
//! plateau's 0.1 band), so it is no supported top and the plane keeps the anchored range; but a calibrated clip-free
//! plane whose brightest stars are flat-topped (oversampled, defocused or bloated stars, a galaxy's core) reads as
//! clipped at the first of them whose band certifies it: at most [`ANCHOR_TRIES`] of them are tried, each among the
//! seeds no more than [`ANCHOR_TRIES`] of which stand beyond its reach, and that star, the stars of its band and the
//! seeds above it are flagged, as the anchored plane already reads such stars at 0.7 of full scale and above; a clip
//! whose supported tops are all beyond the walk (more than [`ANCHOR_TRIES`] unsupported tops or uncertified plateaus
//! above them, or more than [`ANCHOR_TRIES`] seeds above their reach: hot pixels, or one-pixel clips where the flat is
//! lower by more than a tenth) falls back to the plane maximum's range or the anchored plane and stays missed, as in
//! dbc88a8; a raw plane whose clip lies under 0.7 of full scale with no tie (a full well spread pixel to pixel) shows no
//! core and stays missed, but by clause 1 against the full-scale range. Left open (Athenaeum #47, the re-audit of
//! low-clip calibrated planes): (c) vignetting over about 10 % on a low-clip plane: the band of one top holds only the
//! cores where the flat is lowest (the corners), and a star in the centre takes the higher local clip of those far
//! cores (step 3, the least of the [`LOCAL_CORES`] nearest), so its clip there is missed; (d) a tie at two unrelated
//! pixels above a clip under 0.9 of the tie: the tie plane keeps the tie's range (as the released path), whose band
//! holds no core, and the tie is the local clip and floor of every seed, so the clipped stars under it are missed but by
//! clause 1 (a censored fit beyond the tie's range). **A raw plane whose full scale the reader inferred** (#35 A9, Codex
//! r6 P2; BITPIX 32 and XISF UInt32, the integer planes wider than 16 bits, and a float file read as raw above 65535 ADU:
//! the reader states the smallest `2^k − 1` at or above an integer plane's maximum, `raw::finite_max_full_scale`, and
//! a float plane's rung, `raw::float_scale`, Athenaeum #48): `norm` is not the maximum, which stands on the brightest
//! pixel and would flag the brightest unclipped star by clause 1, but that width (`saturation_plane` keeps it as it is
//! and still guards a host that states a full scale of its own), the width of the integer type the values fit in; above
//! `2^24` the plane is `f32` and the width is compared as `f32` (`2^k`, an `i32` clip at `2^31 − 1` reads `2^31`). The
//! plane's DATAMAX stays its `clip` (capped at the width). On such a plane an untied clip under 0.9 of the inferred width
//! is not seen, as on a 16-bit raw: a full-well clip (no tie) at 0.5 of the width shows no core in the anchored band and
//! its stars vote;
//! a tie or a plateau within 0.1 of the width is flagged as before.
//!
//! # References
//!
//! - Bertin, E., & Arnouts, S. (1996). SExtractor: Software for source extraction. *Astronomy and Astrophysics
//! Supplement Series*, 117, 393. (A saturation flag per object, against a level in the image's units: here one level
//! per star, which its verdict, its censored fit and its refit all read.) - Huber, P. J. (1981). *Robust Statistics*.
//! Wiley. (The median as a location estimate whose breakdown point is one half: a core's clip sample, the median of its
//! plateau's pixels, which an edge pixel does not move.) - Moffat, A. F. J. (1969). A theoretical investigation of
//! focal stellar images in the photographic emulsion and application to photographic photometry. *Astronomy and
//! Astrophysics*, 3, 455. (The profile the censored fit reads: clause 1's amplitude.) - Janesick, J. R. (2001).
//! *Scientific Charge-Coupled Devices*. SPIE Press. (Full-well and ADC saturation, and the flat field's pixel response
//! non-uniformity that spreads a clip after the flat.) - Stetson, P. B. (1987). DAOPHOT: A computer program for
//! crowded-field stellar photometry. *Publications of the Astronomical Society of the Pacific*, 99, 191. (A saturation
//! level in the image's own units, its "high good datum", above which a pixel is not used: the third evidence reads
//! that level from a supported top of the plane where the plane's own cores show it, not from the file's full scale nor
//! from one unsupported pixel.) - Pence, W. D., Chiappetti, L., Page, C. G., Shaw, R. A., & Stobie, E. (2010).
//! Definition of the Flexible Image Transport System (FITS), version 3.0. *Astronomy and Astrophysics*, 524, A42.
//! (`DATAMAX`, the largest valid value, which a file need not state: a float file's full scale says nothing of the
//! camera's bit depth; and a floating-point sample is the physical value as written, in whatever unit its writer chose,
//! so a float file implies no unit range and its full scale is read from its data.)
//!
//! Programs read (no code taken; Siril is GPL and was read only): Siril `src/algos/star_finder.c` at 2a724774d (a
//! plateau of near-equal pixels at the top of a star, and a fitted amplitude beyond the image's range, each flag a star
//! saturated; saturated stars are left out of the FWHM); PixInsight PCL `PSFEstimator` (a level relative to the image).

use std::sync::Arc;

use crate::analysis::fitting::PixelSample;

use super::diagnostics::RefusalReason;
use super::fit::{self, FitParams, Seed, SeedPass};
use super::photometry::{self, plateau_test, SaturationPlane, PLATEAU_RANGE};
use super::robust;
use super::Domain;

/// The certified cores nearest a seed whose least clip sample is its local clip.
pub(crate) const LOCAL_CORES: usize = 6;
/// The floor's margin under a local clip that is not a tie, as a share of the clip above the sky: the scatter of a
/// clip's pixels after the flat. Set 174's raw truth (#35 A3, cores' median samples, [`LOCAL_CORES`] of them): at 1 %
/// 0 to 1 of 366 to 510 small clipped cores a frame lie under it, and 4 to 11 unclipped peaks a frame over it, all but
/// one at a raw peak of 0.98 of the clip or more; at 0.5 % (#35 A) one-pixel clips 0.06 % to 0.16 % under it voted.
pub(crate) const FLOOR_SCATTER: f64 = 0.01;
/// The seeds judged: those whose 3 × 3 maximum stands at least this share of the star's range above the sky.
pub(crate) const PREFILTER: f64 = 0.25;
/// The supported tops a calibrated plane with no tie tries as the anchor of its range (each a band pass), and the most
/// seeds that may stand beyond an anchor's reach (`range / (1 − PLATEAU_RANGE)` above the sky) before the walk ends. Set
/// 174's 16 mosaics (#35 A5, `r35/a5/anchor-rank.txt`): the first seed by `pixel0` whose 3 × 3 is a plateau on its own
/// range stands 1st to 9th (one-pixel and partial clips stand above it), every one of them within 3 % of the plane's top.
pub(crate) const ANCHOR_TRIES: usize = 6;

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

/// Seed `s`'s `pixel0`: the present, finite pixel at its rounded centre (none off the plane, off a mosaic's green sites).
fn pixel0(data: &[f32], mask: Option<&[bool]>, w: usize, h: usize, s: &Seed) -> Option<f64> {
    let (px, py) = ((s.x + 0.5).floor(), (s.y + 0.5).floor());
    if !(px >= 0.0 && py >= 0.0 && px < w as f64 && py < h as f64) {
        return None;
    }
    let j = py as usize * w + px as usize;
    (mask.map_or(true, |m| m[j]) && data[j].is_finite()).then(|| f64::from(data[j]))
}

/// Clauses 2 and 3 of the verdict on seed `s`'s 3 × 3 alone, for a seed whose verdict region cannot be built: a plateau
/// whose `pixel0` stands at `0.9·R` or more above the sky (clause 2, flagged at the plateau's level), or no plateau and a
/// 3 × 3 maximum at or above `floor` (clause 3, flagged at the floor); clause 1 needs the fit. The same pixels and tests
/// as [`photometry::saturation_verdict`] on a region (its 3 × 3 about the seed pixel, the present pixels only).
#[allow(clippy::too_many_arguments)]
fn pixel_verdict(
    data: &[f32],
    mask: Option<&[bool]>,
    w: usize,
    h: usize,
    s: &Seed,
    plane: &SaturationPlane,
    floor: f64,
    stamp: &mut Vec<PixelSample>,
) -> Verdict {
    let top = stamp3(data, mask, w, h, s, stamp);
    match plateau_test(stamp, s.x, s.y, plane) {
        Some((level, pixel0)) if pixel0 - plane.bg >= (1.0 - PLATEAU_RANGE) * plane.range => Verdict::Flagged { level },
        Some(_) => Verdict::Clear,
        None if top >= floor => Verdict::Flagged { level: floor },
        None => Verdict::Clear,
    }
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
/// `field_fwhm` the detection's field width (the verdict's region; no verdict is made without a finite one), `domain`
/// the plane's (a calibrated plane alone reads the third evidence of step 1).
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
    domain: &Domain,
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
    let fw_ok = field_fwhm.is_finite() && field_fwhm > 0.0;
    let params = FitParams::default();
    // 2. the certified cores: the band seeds judged on a plane's range
    let band_pass = |plane: &SaturationPlane| -> (Vec<usize>, Vec<SeedPass>) {
        let band = (1.0 - PLATEAU_RANGE) * plane.range;
        let high: Vec<usize> = (0..n)
            .filter(|&i| pixel0(data, mask, w, h, &seeds[i]).is_some_and(|p| p - sat.bg >= band))
            .collect();
        let pass = if fw_ok && !high.is_empty() {
            let hs: Vec<Seed> = high.iter().map(|&i| seeds[i]).collect();
            fit::verdict_pass_each(data, w, h, &hs, &params, mask, field_fwhm, &vec![(*plane, plane.norm); hs.len()], pool)
        } else {
            Vec::new()
        };
        (high, pass)
    };
    let certifies = |pass: &[SeedPass]| {
        pass.iter().any(|p| matches!(&p.verdict, Some(Ok(v)) if v.by_amplitude && v.by_plateau_clip && v.pixel0.is_finite()))
    };
    // a calibrated plane with no tie takes its range from a supported top, not the plane maximum (#35 A5, Codex r3: one
    // pixel above a low clip's band, a one-pixel clip where the flat is lowest, lifted the band over every core): the
    // seeds by `pixel0` descending, the first whose 3 × 3 is a plateau on its own range and whose band certifies a core
    let supported = || -> Option<(SaturationPlane, Vec<usize>, Vec<SeedPass>)> {
        let mut order: Vec<(f64, usize)> = (0..n).filter_map(|i| pixel0(data, mask, w, h, &seeds[i]).map(|p| (p, i))).collect();
        order.sort_by(|a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
        let top_of = |p: f64| p.min(sat.norm) - sat.bg;
        let mut stamp: Vec<PixelSample> = Vec::with_capacity(9);
        let mut tried: Vec<u64> = Vec::with_capacity(ANCHOR_TRIES);
        let mut beyond = 0usize;
        for &(p0, i) in &order {
            let top = top_of(p0);
            if !(top > 0.0) || tried.len() == ANCHOR_TRIES {
                break;
            }
            // the walk ends where more than ANCHOR_TRIES seeds stand beyond this top's reach (their band would not
            // hold it): a lower seed is then no top of the plane, brighter stars stand above it
            while beyond < order.len() && top_of(order[beyond].0) > top / (1.0 - PLATEAU_RANGE) {
                beyond += 1;
            }
            if beyond > ANCHOR_TRIES {
                break;
            }
            let own = SaturationPlane { range: top, ..*sat };
            stamp3(data, mask, w, h, &seeds[i], &mut stamp);
            if tried.contains(&top.to_bits()) || plateau_test(&stamp, seeds[i].x, seeds[i].y, &own).is_none() {
                continue;
            }
            tried.push(top.to_bits());
            let (high, pass) = band_pass(&own);
            if certifies(&pass) {
                return Some((own, high, pass));
            }
        }
        None
    };
    // the third evidence, a calibrated plane's alone: with no tie, a core certified in the band of a supported top (#35
    // A4: a clip the flat or the camera's bit depth put under 0.7 of full scale, which the anchored plateau test cannot
    // pass; A5: anchored on a supported top); else, as before, the plane's own range when it shows an anchored plateau
    // and the anchored plane when it does not, so a clip-free plane's brightest star votes
    let found = (tie.is_infinite() && matches!(domain, Domain::Calibrated { .. })).then(supported).flatten();
    let (plane, high, pass1) = if let Some(found) = found {
        found
    } else if tie.is_finite() || plateau_core {
        let (high, pass) = band_pass(sat);
        (*sat, high, pass)
    } else {
        let (high, pass) = band_pass(&anchored);
        (anchored, high, pass)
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
        for ((&i, p), (plane_i, _)) in judged.iter().zip(pass2.iter()).zip(planes.iter()) {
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
                // no region (its width-start box leaves the image, too few pixels, a donut): the clauses that need no
                // fit judge the seed on its 3 × 3 (#35 A4: set 174 frame 79979, a clipped seed 6 px from the edge read
                // clear); the flagged fit gives its refusal
                None => pixel_verdict(data, mask, w, h, &seeds[i], plane_i, out[i].floor, &mut stamp),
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
    use crate::star_measure::raw::{read_measurement_frame, RawFrame, RawPlanes};
    use crate::star_measure::{green, plane, MeasureOptions, PixelNoise};
    use crate::test_support::{add_noise, moffat_field, MoffatStar};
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

    /// An untied clip under 0.7 of full scale (#35 A4, Codex r2 P1-2): the committed clipped crop at half its values
    /// clips near 0.5 of full scale with no tie. The plateau test on the plane anchored at full scale cannot pass there
    /// (its neighbours must average 0.7 of that range), so 59afb62 certified no core, gave no star a floor and let the
    /// eight raw-clipped components vote. The plane's own band certifies its cores: every component is flagged (a seed
    /// within 3 px of its centroid carries SATURATED) and none votes, and the crop is still measured.
    #[test]
    fn an_untied_clip_at_half_full_scale_is_flagged_on_a_calibrated_plane() {
        let (pm, bad, max) = clipped_crop(0.5, None);
        assert!(max < 0.6, "the premise: the green maximum {max} under 0.6 of full scale");
        assert!(bad.is_empty(), "clipped components not flagged or voting at half scale:\n{}", bad.join("\n"));
        assert!(pm.sat_level.is_finite(), "a floor read from the crop's own cores");
        assert!(pm.frame.voters >= 10, "the crop is measured: {} voters", pm.frame.voters);
    }

    /// The committed clipped crop scaled by `scale`, its green pixel at (1, 0) set to `poke` (of full scale) when one is
    /// given, measured as `star_dump` measures it (N 1 000 000): the measurement, the record's eight clipped components
    /// that are not flagged or that vote (a seed within 3 px of the component's centroid), and the scaled crop's green
    /// maximum before the poke (the premise: no tie on the green sites).
    fn clipped_crop(scale: f32, poke: Option<f32>) -> (plane::PlaneMeasurement, Vec<String>, f32) {
        let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests").join("fixtures").join("one_path");
        let frame = read_measurement_frame(&dir.join("osc_clipped_s174_352.fits")).expect("a readable frame");
        let RawPlanes::Cfa { mosaic, pattern } = &frame.planes else { panic!("the crop is a mosaic") };
        let mut scaled: Vec<f32> = mosaic.iter().map(|&v| scale * v).collect();
        let gm = crate::processing::cfa::green_mask(frame.w, frame.h, *pattern);
        let green: Vec<f32> = scaled.iter().zip(&gm).filter(|(v, &g)| g && v.is_finite()).map(|(&v, _)| v).collect();
        let max = green.iter().copied().fold(f32::NEG_INFINITY, f32::max);
        assert_eq!(green.iter().filter(|&&v| v == max).count(), 1, "the premise: no tie on the green sites");
        if let Some(v) = poke {
            assert!(gm[1], "the premise: (1, 0) is a green site");
            scaled[1] = v;
        }
        let opts = MeasureOptions {
            domain: frame.domain,
            pixel_noise: PixelNoise::White,
            ring_census: true,
            ..MeasureOptions::with_limit(1_000_000)
        };
        let pm = green::measure_green_sites_by(&scaled, frame.w, frame.h, *pattern, &opts, None, true);
        let bad = clipped_components_bad(&pm);
        (pm, bad, max)
    }

    /// The record's eight clipped components of the committed crop that `pm` does not flag or that vote (a seed within
    /// 3 px of the component's centroid).
    fn clipped_components_bad(pm: &plane::PlaneMeasurement) -> Vec<String> {
        let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests").join("fixtures").join("one_path");
        let text = std::fs::read_to_string(dir.join("osc_clipped_s174_352-clipped.tsv")).expect("the clipped list");
        let mut bad = Vec::new();
        let mut n = 0usize;
        for line in text.lines().skip(1).filter(|l| !l.trim().is_empty()) {
            let c: Vec<f64> = line.split('\t').take(2).map(|v| v.parse().expect("a number")).collect();
            n += 1;
            let near: Vec<_> = pm.stars.iter().filter(|o| (o.seed.x - c[0]).hypot(o.seed.y - c[1]) <= 3.0).collect();
            let flagged = near.iter().any(|o| o.fit.flags.saturated());
            let votes = near.iter().any(|o| o.voter() || o.fit.flags.voter());
            if near.is_empty() || !flagged || votes {
                bad.push(format!("({}, {}): seeds {} flagged {flagged} votes {votes}", c[0], c[1], near.len()));
            }
        }
        assert_eq!(n, 8, "the record's clipped components");
        bad
    }

    /// An isolated high pixel does not lift a low clip's band (#35 A5, Codex r3 P1-2): the crop at half its values (its
    /// clip near 0.5 of full scale, no tie) with one green pixel at 0.8. dbc88a8 anchored the band on the plane maximum
    /// (`0.9 × (0.8 − bg)`), which no clipped core reaches, so none was certified, the fallback read full scale, and the
    /// clipped stars voted. The range is anchored on a supported top (a seed whose own 3 × 3 is a plateau and whose band
    /// certifies a core): all eight components are flagged and none votes, so none is in the voters' flux the PSF weight
    /// reads.
    #[test]
    fn an_isolated_high_pixel_does_not_lift_a_low_clip_band() {
        let (pm, bad, max) = clipped_crop(0.5, Some(0.8));
        assert!(max < 0.6, "the premise: the clip {max} under 0.6 of full scale, the poked pixel above clip / 0.9");
        assert!(bad.is_empty(), "clipped components not flagged or voting beside a 0.8 pixel:\n{}", bad.join("\n"));
        assert!(pm.sat_level < 0.6 * f64::from(crate::star_measure::ADU_SCALE), "the floor from the crop's own cores: {}", pm.sat_level);
        assert!(pm.frame.voters >= 10, "the crop is measured: {} voters", pm.frame.voters);
    }

    /// The same with the pixel at 1.2 of full scale (#35 A5, sibling (a)): the plane maximum at or above full scale gave
    /// the plane's own range the full-scale range's bits, so dbc88a8 skipped the third evidence altogether.
    #[test]
    fn a_high_pixel_above_full_scale_does_not_hide_a_low_clip() {
        let (pm, bad, _) = clipped_crop(0.5, Some(1.2));
        assert!(bad.is_empty(), "clipped components not flagged or voting beside a 1.2 pixel:\n{}", bad.join("\n"));
        assert!(pm.frame.voters >= 10, "the crop is measured: {} voters", pm.frame.voters);
    }

    /// A clip between 0.75 and 0.9 of full scale with one pixel above clip / 0.9 (#35 A5, sibling (b)): the crop at 0.8
    /// of its values shows a plateau on the plane anchored at full scale, so dbc88a8 took the plane's own range, the
    /// band of the 1.0 pixel, which holds no clipped core. The supported anchor certifies them.
    #[test]
    fn a_high_pixel_does_not_lift_the_band_of_a_clip_under_090_of_full_scale() {
        let (pm, bad, max) = clipped_crop(0.8, Some(1.0));
        assert!((0.75..0.9).contains(&max), "the premise: the clip {max} at 0.75 to 0.9 of full scale");
        assert!(bad.is_empty(), "clipped components not flagged or voting beside a 1.0 pixel:\n{}", bad.join("\n"));
        assert!(pm.frame.voters >= 10, "the crop is measured: {} voters", pm.frame.voters);
    }

    /// The committed clipped crop with each sample `f(k, v)` (`k` its index, the committed header kept, its `EGAIN` times
    /// `egain_factor`), written as BITPIX -32 into a temp dir and read back by [`read_measurement_frame`] (a float FITS:
    /// `Domain::Calibrated`; the reader states its full scale, Athenaeum #48).
    fn rewritten_frame(f: impl Fn(usize, f32) -> f32, egain_factor: f64) -> RawFrame {
        let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests").join("fixtures").join("one_path");
        let src = dir.join("osc_clipped_s174_352.fits");
        let bytes = std::fs::read(&src).expect("the committed crop");
        let end = (0..bytes.len() / 80).find(|&c| bytes[c * 80..c * 80 + 8] == *b"END     ").expect("an END card");
        let data_at = ((end + 1) * 80).div_ceil(2880) * 2880;
        let n = 352 * 352;
        let mut out = bytes[..data_at].to_vec();
        if egain_factor != 1.0 {
            let c = (0..end).find(|&c| out[c * 80..c * 80 + 8] == *b"EGAIN   ").expect("an EGAIN card");
            let text = std::str::from_utf8(&out[c * 80 + 10..c * 80 + 80]).expect("an ASCII card").trim().to_string();
            let g: f64 = text.split('/').next().unwrap().trim().parse().expect("a number");
            let card = format!("{:<80}", format!("EGAIN   = {:>20}", format!("{:.12E}", g * egain_factor)));
            out[c * 80..c * 80 + 80].copy_from_slice(card.as_bytes());
        }
        for k in 0..n {
            let at = data_at + 4 * k;
            let v = f32::from_be_bytes(bytes[at..at + 4].try_into().unwrap());
            out.extend_from_slice(&f(k, v).to_be_bytes());
        }
        out.resize(out.len().div_ceil(2880) * 2880, 0);
        let dir = tempfile::tempdir().expect("a temp dir");
        let path = dir.path().join("osc_clipped_rewritten.fits");
        std::fs::write(&path, out).expect("the rewritten crop");
        let frame = read_measurement_frame(&path).expect("a readable frame");
        assert!(matches!(frame.domain, Domain::Calibrated { .. }), "the premise: a float FITS reads as calibrated");
        frame
    }

    /// The mosaic of a crop frame.
    fn crop_mosaic(frame: &RawFrame) -> &[f32] {
        let RawPlanes::Cfa { mosaic, .. } = &frame.planes else { panic!("the crop is a mosaic") };
        mosaic
    }

    /// The stated gain (e- per unit) of a calibrated frame.
    fn stated_gain(frame: &RawFrame) -> f64 {
        match frame.domain {
            Domain::Calibrated { gain_e_per_unit, .. } => gain_e_per_unit.expect("the crop states EGAIN"),
            d => panic!("expected Calibrated, got {d:?}"),
        }
    }

    /// The crop frame measured as [`clipped_crop`] measures it: the measurement and the eight clipped components not
    /// flagged or voting.
    fn measure_crop(frame: &RawFrame) -> (plane::PlaneMeasurement, Vec<String>) {
        let RawPlanes::Cfa { mosaic, pattern } = &frame.planes else { panic!("the crop is a mosaic") };
        let opts = MeasureOptions {
            domain: frame.domain,
            pixel_noise: PixelNoise::White,
            ring_census: true,
            ..MeasureOptions::with_limit(1_000_000)
        };
        let pm = green::measure_green_sites_by(mosaic, frame.w, frame.h, *pattern, &opts, None, true);
        let bad = clipped_components_bad(&pm);
        (pm, bad)
    }

    /// [`rewritten_frame`] with each sample `f(v)`, measured.
    fn rewritten_crop(f: impl Fn(f32) -> f32, egain_factor: f64) -> (plane::PlaneMeasurement, Vec<String>) {
        measure_crop(&rewritten_frame(|_, v| f(v), egain_factor))
    }

    /// Every star's seed (to 0.01 px), whether it is flagged SATURATED and whether it votes, one line each.
    fn clips_and_votes(pm: &plane::PlaneMeasurement) -> Vec<String> {
        pm.stars
            .iter()
            .map(|o| {
                let votes = o.voter() || o.fit.flags.voter();
                format!("{:.2} {:.2} saturated {} votes {votes}", o.seed.x, o.seed.y, o.fit.flags.saturated())
            })
            .collect()
    }

    /// The lines of `a` and `b` that differ, at most 10, and the star counts when they differ.
    fn differing(a: &[String], b: &[String]) -> Vec<String> {
        let mut d: Vec<String> =
            a.iter().zip(b).filter(|(x, y)| x != y).map(|(x, y)| format!("{x} | {y}")).take(10).collect();
        if a.len() != b.len() {
            d.push(format!("{} stars against {}", a.len(), b.len()));
        }
        d
    }

    /// The ADU crop `adu` against the unit-range crop `unit`: the eight clipped components flagged and not voting, the
    /// same SATURATED flag and vote on every star (other bits may move: a free β at its bound on a non-voter flips with
    /// the plane's rounding, 3 of 176 stars), the same refusals and voters.
    fn assert_same_stars(unit: &plane::PlaneMeasurement, adu: &plane::PlaneMeasurement, bad: &[String], what: &str) {
        assert!(bad.is_empty(), "{what}: clipped components not flagged or voting:\n{}", bad.join("\n"));
        let d = differing(&clips_and_votes(unit), &clips_and_votes(adu));
        assert!(d.is_empty(), "{what}: the stars against the unit crop's:\n{}", d.join("\n"));
        assert_eq!(format!("{:?}", adu.refused), format!("{:?}", unit.refused), "{what}: the refusals");
        assert_eq!(adu.frame.voters, unit.frame.voters, "{what}: the voters");
        assert!(adu.frame.voters >= 10, "{what}: the crop is measured: {} voters", adu.frame.voters);
    }

    /// The frame figures two measurements are compared on (FWHM, eccentricity, HFR, the SNR weight): each equal to
    /// `rel` relative.
    fn assert_same_figures(a: &plane::PlaneMeasurement, b: &plane::PlaneMeasurement, rel: f64, what: &str) {
        let pairs = [
            ("fwhm_px", a.frame.fwhm_px, b.frame.fwhm_px),
            ("eccentricity", a.frame.eccentricity, b.frame.eccentricity),
            ("hfr_median", a.frame.hfr_median, b.frame.hfr_median),
            ("snr_weight", a.frame.snr_weight, b.frame.snr_weight),
        ];
        for (name, x, y) in pairs {
            let (x, y) = (x.unwrap_or(f64::NAN), y.unwrap_or(f64::NAN));
            assert!((x - y).abs() <= rel * x.abs().max(y.abs()), "{what}: {name} {x} against {y}");
        }
    }

    /// A flat-divided light of a camera that clips at `clip` units, mono: Moffat stars on a grid, every fifth one twice
    /// over the clip, the sky and stars under a flat that falls to 0.45 in the corners. Every level is `clip` times the
    /// unit-clip scene's, noise included, so the scene at any `clip` divided by it is the scene at 1.
    fn flat_divided_scene(clip: f32) -> (Vec<f32>, usize, usize) {
        let (w, h) = (640usize, 640usize);
        let alpha = 3.5 / (2.0 * (2f64.powf(0.25) - 1.0).sqrt());
        let mut stars = Vec::new();
        for (k, (gx, gy)) in (0..15).flat_map(|gy| (0..15).map(move |gx| (gx, gy))).enumerate() {
            let amp = if k % 5 == 0 { 2.0 } else { 0.1 + 0.04 * (k % 11) as f64 };
            let (x, y) = (30.0 + 41.0 * gx as f64 + 0.3 * (k % 3) as f64, 30.0 + 41.0 * gy as f64 + 0.2 * (k % 4) as f64);
            stars.push(MoffatStar { x, y, amp, alpha_x: alpha, alpha_y: alpha, theta: 0.0 });
        }
        let flat = |i: usize| {
            let (dx, dy) = ((i % w) as f64 - 320.0, (i / w) as f64 - 320.0);
            (1.0 - 0.55 * (dx * dx + dy * dy) / (2.0 * 320.0 * 320.0)) as f32
        };
        // the sensor sees the flat, clips, and the calibration divides it out
        let mut data = moffat_field(w, h, &stars, 4.0, 0.04);
        for (i, v) in data.iter_mut().enumerate() {
            *v *= flat(i);
        }
        add_noise(&mut data, 0.003, 47);
        for (i, v) in data.iter_mut().enumerate() {
            *v = clip * (v.min(1.0) / flat(i));
        }
        (data, w, h)
    }

    /// A stated ceiling is the plane's full scale (Athenaeum issue #47): the scene of a camera that clips at 0.25 with
    /// that ceiling stated has the stars, flags, refusals and voters of the same scene clipped at one unit, which is the
    /// same plane divided by its ceiling. Without the ceiling it reads differently (the premise: the test can fail).
    #[test]
    fn a_stated_ceiling_reads_as_the_plane_divided_by_it() {
        let measure = |clip: f32, ceiling: Option<f64>| {
            let (data, w, h) = flat_divided_scene(clip);
            let opts = MeasureOptions {
                domain: Domain::Calibrated { gain_e_per_unit: Some(20_000.0 / f64::from(clip)), ceiling },
                pixel_noise: PixelNoise::White,
                ..MeasureOptions::with_limit(1_000_000)
            };
            plane::measure_plane(&data, w, h, &opts, None)
        };
        let unit = measure(1.0, None);
        let low = measure(0.25, Some(0.25));
        let flagged = unit.stars.iter().filter(|s| s.fit.flags.saturated()).count();
        assert!(flagged >= 30 && unit.frame.voters >= 100, "the premise: {flagged} flagged, {} voters", unit.frame.voters);
        let d = differing(&clips_and_votes(&unit), &clips_and_votes(&low));
        assert!(d.is_empty(), "ceiling 0.25: the stars against the unit scene's:\n{}", d.join("\n"));
        assert_eq!(format!("{:?}", low.refused), format!("{:?}", unit.refused), "the refusals");
        assert_eq!(low.frame.voters, unit.frame.voters, "the voters");
        let blind = measure(0.25, None);
        assert_ne!(clips_and_votes(&unit), clips_and_votes(&blind), "the premise: without the ceiling the scene reads differently");
        // a ceiling that is no level of the unit range states nothing
        for bad in [f64::NAN, f64::INFINITY, 0.0, -0.25, 1.5] {
            let got = measure(0.25, Some(bad));
            assert_eq!(clips_and_votes(&blind), clips_and_votes(&got), "ceiling {bad}");
            assert_eq!(blind.sat_level.to_bits(), got.sat_level.to_bits(), "ceiling {bad}");
        }
    }

    /// A calibrated float FITS written in 16-bit ADU reads as the unit-range crop (#35 A6, Codex r4 P1-2; Athenaeum
    /// #48): the committed crop x 65535 as BITPIX -32, with the committed `EGAIN` (the camera's e- per ADU). The reader
    /// states the file's full scale (`raw::float_scale`: 65535 ADU) and divides the plane by it, so every sample is
    /// `(v x 65535) / 65535` in f32, the stated gain is the unit crop's, and the stars, flags, refusals, voters and frame
    /// figures are the unit crop's. With `EGAIN / 65535` the header is trusted: the gain is 65535 times smaller.
    #[test]
    fn a_float_fits_in_adu_reads_as_the_unit_crop() {
        let unit_frame = rewritten_frame(|_, v| v, 1.0);
        let (unit, unit_bad) = measure_crop(&unit_frame);
        assert!(unit_bad.is_empty(), "the unit-range crop:\n{}", unit_bad.join("\n"));
        let adu_frame = rewritten_frame(|_, v| v * 65535.0, 1.0);
        for (k, (&got, &v)) in crop_mosaic(&adu_frame).iter().zip(crop_mosaic(&unit_frame)).enumerate() {
            assert_eq!(got.to_bits(), ((v * 65535.0) / 65535.0).to_bits(), "sample {k}");
        }
        assert_eq!(stated_gain(&adu_frame), stated_gain(&unit_frame), "the gain");
        let (adu, bad) = measure_crop(&adu_frame);
        assert_same_stars(&unit, &adu, &bad, "ADU");
        assert_same_figures(&unit, &adu, 1e-6, "ADU");
        // the header is trusted: an EGAIN of the unit crop's / 65535 states a gain 65535 times smaller
        let small = rewritten_frame(|_, v| v * 65535.0, 1.0 / 65535.0);
        let ratio = stated_gain(&unit_frame) / stated_gain(&small);
        assert!((ratio / 65535.0 - 1.0).abs() < 1e-9, "the gain ratio {ratio}");
        let (small_pm, bad) = measure_crop(&small);
        assert!(bad.is_empty(), "EGAIN / 65535: clipped components not flagged or voting:\n{}", bad.join("\n"));
        let sat = |pm: &plane::PlaneMeasurement| pm.stars.iter().map(|o| o.fit.flags.saturated()).collect::<Vec<_>>();
        assert_eq!(sat(&small_pm), sat(&unit), "EGAIN / 65535: the SATURATED flags");
    }

    /// The same with the sky subtracted to about 0 ADU (no pedestal): the plane's upper share still stands above twice
    /// one unit, so it reads as ADU. The stars and the sky are those of the unit-range file `v - sky`, which the ADU file
    /// divided by 65535 is, to rounding. (The sky median of both reads only the samples above 1/65535 of a unit,
    /// `domain::sky_level`, so on a sky at 0 it stands above 0: the same in both.)
    #[test]
    fn a_float_fits_in_adu_without_a_pedestal_keeps_its_stars() {
        let (unit, _) = rewritten_crop(|v| v, 1.0);
        let sky = unit.sky.median as f32;
        let (shifted, _) = rewritten_crop(|v| v - sky, 1.0);
        let (adu, bad) = rewritten_crop(|v| (v - sky) * 65535.0, 1.0);
        assert_same_stars(&shifted, &adu, &bad, "ADU at sky 0");
        assert_same_figures(&shifted, &adu, 1e-6, "ADU at sky 0");
        assert!(
            (adu.sky.median - shifted.sky.median).abs() < 1e-5 * unit.sky.median,
            "the sky median {} against the unit plane's v - sky {}",
            adu.sky.median,
            shifted.sky.median
        );
        let (a, b) = (clips_and_votes(&unit), clips_and_votes(&adu));
        assert_eq!(a.len(), b.len(), "the star counts, the unit crop's {} and the ADU crop's {}", a.len(), b.len());
    }

    /// The `MostlySaturated` refusals of a measurement.
    fn mostly_saturated(pm: &plane::PlaneMeasurement) -> usize {
        pm.refused.by_name().get("mostlySaturated").copied().unwrap_or(0)
    }

    /// A constant pedestal does not erase the frame's voters (#35 A7, Codex r5 P2; Athenaeum #48): the crop plus one unit
    /// is a plane of which every green sample stands above one unit and 19 above two, so b3bdb76 kept one unit as full
    /// scale, the verdict censored every region and every star was `MostlySaturated`. The reader now states two units as
    /// its full scale (the unit ladder's second rung) and reads the plane `(v + 1) / 2`, exactly; its sky is about
    /// `(unit sky + 1) / 2` and its gain `EGAIN x 65535 x 2`. The voters stay (not under 80 % of the unit crop's), the
    /// eight clipped components are flagged and none votes, and no more `MostlySaturated` refusals than the unit crop's.
    #[test]
    fn a_float_fits_with_a_pedestal_of_one_unit_keeps_its_voters() {
        let (unit, _) = rewritten_crop(|v| v, 1.0);
        let unit_gain = stated_gain(&rewritten_frame(|_, v| v, 1.0));
        let frame = rewritten_frame(|_, v| v + 1.0, 1.0);
        let crop = crop_samples();
        for (k, &got) in crop_mosaic(&frame).iter().enumerate() {
            assert_eq!(got.to_bits(), ((crop[k] + 1.0) / 2.0).to_bits(), "sample {k}");
        }
        assert_eq!(stated_gain(&frame), unit_gain * 2.0, "the gain at two units");
        let (pm, bad) = measure_crop(&frame);
        assert!(bad.is_empty(), "clipped components not flagged or voting:\n{}", bad.join("\n"));
        assert!(
            (pm.sky.median - (unit.sky.median + 1.0) / 2.0).abs() < 0.05 * (unit.sky.median + 1.0) / 2.0,
            "the sky median {} against (unit sky {} + 1) / 2",
            pm.sky.median,
            unit.sky.median
        );
        assert!(
            pm.frame.voters * 5 >= unit.frame.voters * 4,
            "{} voters against the unit crop's {}",
            pm.frame.voters,
            unit.frame.voters
        );
        assert!(mostly_saturated(&pm) <= mostly_saturated(&unit), "{} MostlySaturated", mostly_saturated(&pm));
    }

    /// The same at 65535 file units: the crop in ADU with a pedestal of 65535 ADU stands above the full scale of a file
    /// in ADU at 65535, so the reader states the next rung, 131071 (Athenaeum #48), and reads the plane
    /// `x / 131071`; its eight clipped components are flagged and none votes, its voters stay (not under 80 % of the
    /// unit crop's) and no star is refused `MostlySaturated` beyond the unit crop's.
    #[test]
    fn a_float_fits_with_a_pedestal_of_65535_units_keeps_its_voters() {
        let (unit, _) = rewritten_crop(|v| v, 1.0);
        let unit_gain = stated_gain(&rewritten_frame(|_, v| v, 1.0));
        let frame = rewritten_frame(|_, v| v * 65535.0 + 65535.0, 1.0);
        let crop = crop_samples();
        for (k, &got) in crop_mosaic(&frame).iter().enumerate() {
            let written = crop[k] * 65535.0 + 65535.0;
            assert_eq!(got.to_bits(), (written / 131071.0).to_bits(), "sample {k}");
        }
        assert_eq!(stated_gain(&frame), unit_gain / 65535.0 * 131071.0, "the gain at 131071 ADU");
        let (pm, bad) = measure_crop(&frame);
        assert!(bad.is_empty(), "clipped components not flagged or voting:\n{}", bad.join("\n"));
        assert!(
            pm.frame.voters * 5 >= unit.frame.voters * 4,
            "{} voters against the unit crop's {}",
            pm.frame.voters,
            unit.frame.voters
        );
        assert!(mostly_saturated(&pm) <= mostly_saturated(&unit), "{} MostlySaturated", mostly_saturated(&pm));
    }

    /// The samples of the committed crop, decoded once (a test indexes them and maps them by the same `f` as
    /// [`rewritten_frame`] writes).
    fn crop_samples() -> Vec<f32> {
        let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests").join("fixtures").join("one_path");
        let bytes = std::fs::read(dir.join("osc_clipped_s174_352.fits")).expect("the committed crop");
        let end = (0..bytes.len() / 80).find(|&c| bytes[c * 80..c * 80 + 8] == *b"END     ").expect("an END card");
        let at = ((end + 1) * 80).div_ceil(2880) * 2880;
        (0..352 * 352).map(|k| f32::from_be_bytes(bytes[at + 4 * k..at + 4 * k + 4].try_into().unwrap())).collect()
    }

    /// A pedestal under the mosaic's red and blue sites is no pedestal of the green sites the measurement reads (Codex
    /// r1 P1, Athenaeum #48): the crop written `v x 65535 + 65050` has 58 025 of its 61 952 green sites above 65535 but
    /// only 59 824 of its 123 904 samples, so the whole frame counts 65535 as its full scale and leaves nearly every
    /// green site above it. The reader counts the green sites, reads 131071, and the frame is as the unit crop's: the
    /// eight clipped components flagged and none votes, the voters not under 80 % of the unit crop's.
    #[test]
    fn a_float_fits_on_a_pedestal_of_65050_reads_by_its_green_sites() {
        let crop = crop_samples();
        let (unit, _) = rewritten_crop(|v| v, 1.0);
        let unit_gain = stated_gain(&rewritten_frame(|_, v| v, 1.0));
        let frame = rewritten_frame(|_, v| v * 65535.0 + 65050.0, 1.0);
        let RawPlanes::Cfa { pattern, .. } = &frame.planes else { panic!("the crop is a mosaic") };
        let mask = crate::processing::cfa::green_mask(frame.w, frame.h, *pattern);
        let above = |on_green: Option<bool>| {
            crop.iter()
                .zip(&mask)
                .filter(|(_, &g)| on_green.map_or(true, |want| want == g))
                .filter(|(&v, _)| v * 65535.0 + 65050.0 > 65535.0)
                .count()
        };
        assert_eq!((above(Some(true)), above(None)), (58_025, 59_824), "the premise: the pedestal's counts");
        for (k, &got) in crop_mosaic(&frame).iter().enumerate() {
            let written = crop[k] * 65535.0 + 65050.0;
            assert_eq!(got.to_bits(), (written / 131071.0).to_bits(), "sample {k}");
        }
        assert_eq!(stated_gain(&frame), unit_gain / 65535.0 * 131071.0, "the gain at 131071 ADU");
        let (pm, bad) = measure_crop(&frame);
        assert!(bad.is_empty(), "clipped components not flagged or voting:\n{}", bad.join("\n"));
        assert!(
            pm.frame.voters * 5 >= unit.frame.voters * 4,
            "{} voters against the unit crop's {}",
            pm.frame.voters,
            unit.frame.voters
        );
    }

    /// A bright sky under one unit keeps one unit (#35 A7 guard): the crop squeezed to `0.4 v + 0.6` (its sky at about
    /// 0.6, its clip at 1.0, under one unit) is read as written (bit for bit, no division) and measured, the eight
    /// clipped components flagged, and voters stay.
    #[test]
    fn a_unit_plane_with_a_sky_of_0_6_keeps_one_unit() {
        let frame = rewritten_frame(|_, v| 0.4 * v + 0.6, 1.0);
        let crop = crop_samples();
        for (k, &got) in crop_mosaic(&frame).iter().enumerate() {
            assert_eq!(got.to_bits(), (0.4 * crop[k] + 0.6).to_bits(), "sample {k}");
        }
        let (pm, bad) = measure_crop(&frame);
        assert!((0.55..0.7).contains(&pm.sky.median), "the premise: the sky near 0.6, {}", pm.sky.median);
        assert!(bad.is_empty(), "clipped components not flagged or voting:\n{}", bad.join("\n"));
        assert!(pm.frame.voters >= 10, "the crop is measured: {} voters", pm.frame.voters);
    }

    /// The reader's guard: one pixel at 1e6 in the unit-range file keeps one unit: the plane is bit-identical to the
    /// file's and the gain is the file's `EGAIN x 65535`.
    #[test]
    fn a_lone_pixel_at_1e6_leaves_a_unit_file_as_written() {
        let plain = rewritten_frame(|_, v| v, 1.0);
        let poked = rewritten_frame(|k, v| if k == 1 { 1.0e6 } else { v }, 1.0);
        for (k, (&a, &b)) in crop_mosaic(&plain).iter().zip(crop_mosaic(&poked)).enumerate() {
            let want = if k == 1 { 1.0e6f32 } else { a };
            assert_eq!(b.to_bits(), want.to_bits(), "sample {k}");
        }
        assert_eq!(stated_gain(&poked), stated_gain(&plain), "the gain");
    }

    /// The guard: one pixel at 1e6 on the unit-range crop does not move its full scale (one unit): every star's
    /// SATURATED flag and vote are those without it, but for the seeds within 3 px of the pixel, and so is the plane's
    /// lowest floor (to its sky's rounding).
    #[test]
    fn a_lone_pixel_at_1e6_keeps_a_unit_planes_full_scale() {
        let (base, _, _) = clipped_crop(1.0, None);
        let (poked, bad, _) = clipped_crop(1.0, Some(1.0e6));
        assert!(bad.is_empty(), "clipped components not flagged or voting beside a 1e6 pixel:\n{}", bad.join("\n"));
        let far = |pm: &plane::PlaneMeasurement| -> Vec<String> {
            let keep: Vec<_> = pm.stars.iter().filter(|o| (o.seed.x - 1.0).hypot(o.seed.y) > 3.0).cloned().collect();
            clips_and_votes(&plane::PlaneMeasurement { stars: keep, ..pm.clone() })
        };
        let d = differing(&far(&base), &far(&poked));
        assert!(d.is_empty(), "a 1e6 pixel moved the crop's flags:\n{}", d.join("\n"));
        // the floor reads the sky, which the pixel moves in its 7th digit
        let rel = (poked.sat_level - base.sat_level).abs() / base.sat_level;
        assert!(rel < 1e-6, "the plane's lowest floor: {} against {}", poked.sat_level, base.sat_level);
        assert_eq!(poked.frame.voters, base.frame.voters, "the voters");
    }


    /// Athenaeum issue #46: `a_plane_with_a_tie_at_the_max_screens_exactly_as_before`. The deleted scene (a 64 x 64 plane at 0.1 with a
    /// peaked 3 x 3 star, centre 0.8 and its eight neighbours at 0.38, at (20, 20), a dimmer one, centre 0.5, at (44, 44), and the plane's
    /// maximum tied) judged by the plane's per-star saturation, where the tie rule's one level is the tie fallback of a plane with no
    /// certified core (an empty core grid): the star holding the tie, its centre and the pixel beside it both at the maximum 0.8, is
    /// flagged at the tie, the dimmer star is clear, and every seed's clip and floor are the tie. The plane's only clip evidence is the
    /// tie (no core is certified), the plane's lowest floor is the tie, and its own floor is the tie's (one pixel count beyond the first).
    #[test]
    fn a_peaked_star_holding_a_tie_with_no_certified_core_is_flagged_at_the_tie() {
        let (w, h) = (64usize, 64usize);
        let bg = 0.1f32;
        let mut plane = vec![bg; w * h];
        for (cx, cy, v) in [(20usize, 20usize, 0.8f32), (44, 44, 0.5)] {
            for y in cy - 1..=cy + 1 {
                for x in cx - 1..=cx + 1 {
                    plane[y * w + x] = if (x, y) == (cx, cy) { v } else { bg + 0.4 * (v - bg) };
                }
            }
        }
        // the tie: the peaked star's centre and its right neighbour at the plane's maximum
        plane[20 * w + 21] = 0.8;
        let max = plane.iter().copied().fold(f32::MIN, f32::max);
        let count = plane.iter().filter(|&&v| v == max).count();
        assert_eq!(count, 2, "the plane's maximum is tied at two pixels");
        let sat = SaturationPlane::new(f64::from(bg), 0.002, f64::from(max), 1.0, false).with_max_count(count);
        let tie = tie_level(&sat);
        assert_eq!(tie, f64::from(max));
        let seeds = [Seed { x: 20.0, y: 20.0, peak: 1.0, flux: 1.0 }, Seed { x: 44.0, y: 44.0, peak: 1.0, flux: 1.0 }];
        let domain = Domain::RawAdu { clip: 1.0, full_scale: 1.0, gain_e_per_adu: Some(1.0) };
        for field_fwhm in [1.5, 2.0, 3.0] {
            let ss = star_saturation(&plane, None, w, h, &seeds, &sat, field_fwhm, &domain, None, true);
            assert_eq!(ss.evidence, 1, "fwhm {field_fwhm}: the tie alone, no core is certified");
            assert_eq!(ss.verdict(0), Verdict::Flagged { level: tie }, "fwhm {field_fwhm}: the star holding the tie is flagged at the tie");
            assert_eq!(ss.verdict(1), Verdict::Clear, "fwhm {field_fwhm}: the dimmer star is clear");
            for i in 0..2 {
                assert_eq!((ss.seeds[i].clip, ss.seeds[i].floor), (tie, tie), "fwhm {field_fwhm}: seed {i} reads the tie");
            }
            assert_eq!(ss.lowest, tie);
            assert_eq!(ss.flagged(), 1);
            assert_eq!(ss.own_floor, Some(Some((tie, 1))), "fwhm {field_fwhm}");
        }
    }

    /// Athenaeum issue #46: `one_full_scale_plateau_core_without_a_tie_screens_exactly_as_before`, its three seeds. The deleted scene (a
    /// 64 x 64 plane at 0.1 with a peaked 3 x 3 star, centre 0.8 and its eight neighbours at 0.38, at (20, 20), a dimmer one, centre 0.5,
    /// at (44, 44), and a flat 3 x 3 plateau at 0.9, a core with no profile, at (32, 32), 0.889 of the anchored range above the sky; the
    /// saturation plane's maximum stated as 0.8 with one pixel there, so no tie) read `[true, false, true]` by the old pre-fit band
    /// test. At the head, through `star_saturation`, it reads `[Clear, Clear, Flagged]`, per seed: seed 2, the flat plateau, is flagged at
    /// its plateau's level 0.83 (0.9 less 0.1 of the plane's own range 0.7) by clause 2 alone, the plateau clip (the verdict fit names
    /// by_plateau_clip, not clause 1: the profile fitted on the plateau's rim has no amplitude, and not clause 3: no floor); seed 1, the
    /// dim star, is clear; seed 0, the peaked star at the plane's range, is clear of the saturation screen where the deleted rule
    /// screened it: its fit censored at full scale excludes no pixel and its amplitude 0.663 is under the plane's own range 0.7, so no
    /// clause fires, and the pre-fit band test that screened it is gone (#35: each seed is judged on its own pixels, and an unclipped
    /// star is not screened by its plane's range). Whether a clear seed then votes is the limit's, the screen's and the fit's
    /// (`plane.rs`), not this test's. The plateau is no certified core, so the plane's evidence is nil, every clip and floor infinite
    /// and the judgment runs on the plane's own range with no floor: this is the arm a skipped judgment under an infinite floor
    /// would lose.
    #[test]
    fn one_untied_plateau_core_without_a_certified_profile_is_flagged_by_clause_2_alone() {
        let (w, h) = (64usize, 64usize);
        let bg = 0.1f32;
        let mut plane = vec![bg; w * h];
        for (cx, cy, v) in [(20usize, 20usize, 0.8f32), (44, 44, 0.5)] {
            for y in cy - 1..=cy + 1 {
                for x in cx - 1..=cx + 1 {
                    plane[y * w + x] = if (x, y) == (cx, cy) { v } else { bg + 0.4 * (v - bg) };
                }
            }
        }
        for y in 31..=33 {
            for x in 31..=33 {
                plane[y * w + x] = 0.9;
            }
        }
        let seeds = [
            Seed { x: 20.0, y: 20.0, peak: 1.0, flux: 1.0 },
            Seed { x: 44.0, y: 44.0, peak: 1.0, flux: 1.0 },
            Seed { x: 32.0, y: 32.0, peak: 1.0, flux: 1.0 },
        ];
        let sat = SaturationPlane::new(f64::from(bg), 0.002, 0.8, 1.0, false).with_max_count(1);
        assert_eq!(tie_level(&sat), f64::INFINITY, "no tie");
        let domain = Domain::RawAdu { clip: 1.0, full_scale: 1.0, gain_e_per_adu: Some(1.0) };
        for field_fwhm in [1.5, 2.0, 3.0] {
            let ss = star_saturation(&plane, None, w, h, &seeds, &sat, field_fwhm, &domain, None, true);
            // the plateau's level: 0.9 less 0.1 of the own range 0.7
            let level = match ss.verdict(2) {
                Verdict::Flagged { level } => level,
                other => panic!("fwhm {field_fwhm}: the flat plateau is flagged, got {other:?}"),
            };
            assert!((level - 0.83).abs() < 1e-6, "fwhm {field_fwhm}: the plateau's level {level}");
            assert_eq!(ss.verdict(1), Verdict::Clear, "fwhm {field_fwhm}: the dim star is clear");
            assert_eq!(ss.verdict(0), Verdict::Clear, "fwhm {field_fwhm}: the peaked star at the range is clear at the head");
            assert_eq!(ss.flagged(), 1, "fwhm {field_fwhm}");
            assert_eq!(ss.evidence, 0, "fwhm {field_fwhm}: no tie, no certified core");
            assert_eq!(ss.lowest, f64::INFINITY, "fwhm {field_fwhm}");
            for i in 0..3 {
                assert_eq!((ss.seeds[i].clip, ss.seeds[i].floor), (f64::INFINITY, f64::INFINITY), "fwhm {field_fwhm}: seed {i}");
            }
            // which clause: the verdict of `star_saturation`'s step 4 for a seed with no local clip (the plane's own range, no
            // floor, censored at full scale)
            let planes = vec![(SaturationPlane { clip_floor: None, ..sat }, sat.norm); 3];
            let pass = fit::verdict_pass_each(&plane, w, h, &seeds, &FitParams::default(), None, field_fwhm, &planes, None);
            let v = |i: usize| match &pass[i].verdict {
                Some(Ok(v)) => *v,
                other => panic!("fwhm {field_fwhm}: seed {i}: no verdict: {other:?}"),
            };
            let flat = v(2);
            assert!(
                flat.plateau && flat.by_plateau_clip && !flat.by_amplitude && !flat.by_near_clip && flat.saturated,
                "fwhm {field_fwhm}: the plateau is flagged by clause 2 alone: {flat:?}"
            );
            for i in [0, 1] {
                let s = v(i);
                assert!(
                    !s.plateau && !s.by_plateau_clip && !s.by_near_clip && !s.by_amplitude && !s.saturated && s.excluded == 0,
                    "fwhm {field_fwhm}: seed {i} reads no clause: {s:?}"
                );
            }
            assert!(v(0).amplitude < sat.range, "fwhm {field_fwhm}: the peaked star's amplitude {} is under the range {}", v(0).amplitude, sat.range);
        }
    }

    /// Athenaeum issue #46: `a_flat_divided_clip_spans_its_certified_cores`, its class B at a floor read from certified cores, on the
    /// production pass. A raw plane of full scale 1 and sky 0.05 with no tie (a full-well clip): eight clipped cores (Moffat, alpha 3
    /// and beta 4, amplitude 3.0, clipped at 0.95, noise 0.0005 after the clip) around two probes, peaked unclipped stars of FWHM 4 at
    /// beta 4 centred on a pixel, so their 3 x 3 is no plateau (the diagonal neighbours stand at 0.7 of the peak). The cores are
    /// certified (clause 1 and clause 2), so each probe's local clip is the least clip sample of its six nearest cores, about 0.950,
    /// and its floor is 1 % of the clip under it, about 0.941 (`star_saturation`'s step 3 off a tie). The first probe peaks at about
    /// 0.9455, between its floor and its clip: its verdict, censored at the floor, has no plateau (no clause 2) and an amplitude of
    /// about 0.8955 under its range of about 0.8998 (no clause 1), and its 3 x 3 maximum stands at or above the floor, so clause 3
    /// alone flags it, at its floor. The second probe peaks at about 0.936, under its floor, and is clear. The tie test
    /// (`a_peaked_star_holding_a_tie_with_no_certified_core_is_flagged_at_the_tie`) holds clause 3 at a tie floor; this one holds it
    /// at a floor derived from the cores, which a floor passed only when it is the tie would lose.
    #[test]
    fn a_no_plateau_star_between_its_floor_from_certified_cores_and_its_clip_is_flagged_by_clause_3_alone() {
        use crate::test_support::{add_noise, moffat_field, MoffatStar};
        let (w, h) = (200usize, 160usize);
        let bg = 0.05f64;
        let mut stars: Vec<MoffatStar> = [(30.0, 30.0), (100.0, 30.0), (170.0, 30.0), (30.0, 80.0), (170.0, 80.0), (30.0, 130.0), (100.0, 130.0), (170.0, 130.0)]
            .iter()
            .map(|&(x, y)| MoffatStar { x, y, amp: 3.0, alpha_x: 3.0, alpha_y: 3.0, theta: 0.0 })
            .collect();
        let cores = stars.len();
        let mut plane = moffat_field(w, h, &stars, 4.0, bg as f32);
        for v in &mut plane {
            *v = v.min(0.95);
        }
        let alpha = 4.0 / (2.0 * (2f64.powf(0.25) - 1.0).sqrt());
        let probes = [MoffatStar { x: 80.0, y: 80.0, amp: 0.8955, alpha_x: alpha, alpha_y: alpha, theta: 0.0 }, MoffatStar { x: 120.0, y: 80.0, amp: 0.886, alpha_x: alpha, alpha_y: alpha, theta: 0.0 }];
        stars.extend(probes);
        let probe_plane = moffat_field(w, h, &probes, 4.0, 0.0);
        for (v, p) in plane.iter_mut().zip(probe_plane.iter()) {
            *v += *p;
        }
        add_noise(&mut plane, 0.0005, 11);
        let max = plane.iter().copied().fold(f32::MIN, f32::max);
        let count = plane.iter().filter(|&&v| v == max).count();
        assert_eq!(count, 1, "the premise: no tie");
        let sat = SaturationPlane::new(bg, 0.0005, f64::from(max), 1.0, false).with_max_count(count);
        assert_eq!(tie_level(&sat), f64::INFINITY);
        let seeds: Vec<Seed> = stars.iter().map(|s| Seed { x: s.x, y: s.y, peak: 1.0, flux: 1.0 }).collect();
        let domain = Domain::RawAdu { clip: 1.0, full_scale: 1.0, gain_e_per_adu: Some(1.0) };
        let top3 = |i: usize| -> f64 {
            let (cx, cy) = (seeds[i].x as usize, seeds[i].y as usize);
            let mut top = f64::NEG_INFINITY;
            for y in cy - 1..=cy + 1 {
                for x in cx - 1..=cx + 1 {
                    top = top.max(f64::from(plane[y * w + x]));
                }
            }
            top
        };
        let (inside, under) = (cores, cores + 1);
        for field_fwhm in [2.5, 3.0, 4.0] {
            let ss = star_saturation(&plane, None, w, h, &seeds, &sat, field_fwhm, &domain, None, true);
            assert_eq!(ss.evidence, cores, "fwhm {field_fwhm}: every core is certified, no tie");
            for i in 0..cores {
                assert!(matches!(ss.verdict(i), Verdict::Flagged { .. }), "fwhm {field_fwhm}: core {i} is flagged: {:?}", ss.verdict(i));
            }
            for p in [inside, under] {
                let s = ss.seeds[p];
                assert!(s.clip.is_finite() && s.clip < 1.0, "fwhm {field_fwhm}: probe {p}'s clip {} is the cores'", s.clip);
                assert_eq!(s.floor.to_bits(), (s.clip - FLOOR_SCATTER * (s.clip - bg)).to_bits(), "fwhm {field_fwhm}: probe {p}'s floor is 1 % under its clip");
            }
            let s = ss.seeds[inside];
            assert!(top3(inside) >= s.floor && top3(inside) < s.clip, "fwhm {field_fwhm}: the premise: the probe's top {} between its floor {} and its clip {}", top3(inside), s.floor, s.clip);
            assert_eq!(s.verdict, Verdict::Flagged { level: s.floor }, "fwhm {field_fwhm}: the probe between floor and clip is flagged at its floor");
            assert!(top3(under) < ss.seeds[under].floor, "fwhm {field_fwhm}: the premise: the second probe's top under its floor");
            assert_eq!(ss.verdict(under), Verdict::Clear, "fwhm {field_fwhm}: the probe under its floor is clear");
            // which clause: the probe's verdict as `star_saturation`'s step 4 makes it (its own range, its floor as the clip floor
            // and the censor level)
            let range = s.clip - bg;
            let planes = vec![(SaturationPlane { range, clip_floor: Some(s.floor), ..sat }, s.floor)];
            let pass = fit::verdict_pass_each(&plane, w, h, &seeds[inside..=inside], &FitParams::default(), None, field_fwhm, &planes, None);
            let v = match &pass[0].verdict {
                Some(Ok(v)) => *v,
                other => panic!("fwhm {field_fwhm}: no verdict: {other:?}"),
            };
            assert!(
                !v.plateau && !v.by_plateau_clip && !v.by_amplitude && v.by_near_clip && v.amplitude < range,
                "fwhm {field_fwhm}: clause 3 alone: {v:?} (range {range})"
            );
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
