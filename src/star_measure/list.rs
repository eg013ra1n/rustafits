//! The list entry's machinery (forced-list zero point, R-OSP-19; spec §4.8): the fits and the aperture sums of a
//! caller's list of positions on a plane this module has already measured. The public face is the list entry of
//! [`super::analysis_mode`] and its types; everything here is crate-private.
//!
//! A list star is not refitted at a frame β and field width any more. A position within the match radius of an accepted
//! star of the measurement takes that star's fit (the nearest one); an unmatched one is fitted once, at its position, by
//! the one fit ([`fit_one`]) with a window of its own growth curve, outside the screen and the limit, on the
//! measurement's own noise (its correlation and shot spreading with it), gain and saturation level ([`PlaneMeasurement::sat_level`]: the tie rule's maximum or a
//! calibrated plane's clip floor, Athenaeum #35, as the measurement's fits read it). Every fit then goes through the post-fit steps the measure path
//! runs on its voters ([`fit::correct_at_ring`]): the ring sky (the detected seeds, except a list star's own detection,
//! keep their `3F` discs out), the aperture SNR and the half-flux radius, with no aperture correction measured
//! ([`FluxCorrection::Given`] of 1, so no growth curve runs). A list star keeps production's classes (Ruling L, as the
//! released list had them): the saturation verdict's three clauses on the star (the fitted amplitude beyond the plane's
//! range, a plateau at the clip, and the near-clip class from the MEASURED plane's clip floor
//! ([`PlaneMeasurement::clip_floor`]), never one re-derived from the list's seeds: a list holds few or no clipped stars,
//! so its own evidence would miss a floor the plane shows), the blend refusal (a fit with another seed of the plane
//! inside its half-maximum contour is two stars), the duplicate drop (two positions on one star keep the brighter fit
//! once, the other is refused `Duplicate`) and the aperture noise of the measurement (`rho`, `shot_spread`). A frame the
//! measurement could not measure (under [`crate::star_measure::MIN_VOTERS`] voters) has no frame width to guard the
//! blend refusal with: it measures no list ([`ListRefusal::NotMeasured`]). The sums are [`photometry::aperture_sums`], on
//! the same working plane.
//!
//! # References
//!
//! - Howell, S. B. (1989). Two-dimensional aperture photometry: signal-to-noise ratio of point-source observations and
//!   optimal data-extraction techniques. *Publications of the Astronomical Society of the Pacific*, 101, 616. (The
//!   aperture SNR of a list fit.)
//! - Bertin, E., & Arnouts, S. (1996). SExtractor: Software for source extraction. *Astronomy and Astrophysics
//!   Supplement Series*, 117, 393. (A saturation flag per object against one level in the image's units: the list's
//!   fits read the measured plane's level, `plane::saturation_level`.)

use std::borrow::Cow;
use std::sync::Arc;
use std::time::Instant;

use rayon::prelude::*;

use crate::geometry::kdtree::KdTree2;
use crate::star_measure::analysis_mode::{
    ListAperture, ListFit, ListMeasurement, ListPlacement, ListRefusal, ListRequest, ListTimings,
};
use crate::star_measure::fit::one::fit_one;
use crate::star_measure::fit::window::{window_of, RingScratch, SeedGrid, WindowStatus};
use crate::star_measure::fit::{self, Correction, NeighbourSplit, Neighbours};
use crate::star_measure::figures::{blank_outcome, production_fit};
use crate::star_measure::photometry::SaturationPlane;
use crate::star_measure::{
    domain, install_in_span, mask_mismatch, photometry, saturation_plane, ApertureNoise, Domain, FluxCorrection,
    FitParams, Outcome, PlaneMeasurement, RefusalCounts, RefusalReason, Seed, StarFit, StarFlags,
};

/// The frame width the list's blend guard and own-detection radius read: the measurement's frame FWHM, `None` when the
/// frame is not measured (under [`crate::star_measure::MIN_VOTERS`] voters) or has no usable width.
fn frame_width(pm: &PlaneMeasurement) -> Option<f64> {
    pm.frame.fwhm_px.filter(|f| pm.frame.measured() && f.is_finite() && *f > 0.0)
}

/// Drop every fit that has a brighter accepted fit within ±1 px (the released list's duplicate drop, as at bb03e28):
/// the fits in order of amplitude, the first of equal amplitudes first, each kept unless a kept one is within ±1 px in
/// both axes. Two positions of a catalogue's map on one measured star take the same fit, and one of them is kept.
fn dedupe(mut fits: Vec<(usize, StarFit)>) -> Vec<(usize, StarFit)> {
    fits.sort_by(|a, b| b.1.amplitude.total_cmp(&a.1.amplitude));
    let mut grid: std::collections::HashMap<(i64, i64), Vec<(f64, f64)>> = std::collections::HashMap::new();
    let mut out = Vec::with_capacity(fits.len());
    for (seed, f) in fits {
        let (gx, gy) = (f.x.floor() as i64, f.y.floor() as i64);
        let mut clash = false;
        'scan: for dy in -1..=1 {
            for dx in -1..=1 {
                if let Some(list) = grid.get(&(gx + dx, gy + dy)) {
                    for &(x, y) in list {
                        if (x - f.x).abs() <= 1.0 && (y - f.y).abs() <= 1.0 {
                            clash = true;
                            break 'scan;
                        }
                    }
                }
            }
        }
        if clash {
            continue;
        }
        grid.entry((gx, gy)).or_default().push((f.x, f.y));
        out.push((seed, f));
    }
    out
}

/// The plane a list is fitted on, as the measurement read it: the pixels, the domain and the mask of the pixels that
/// carry the plane's own colour (a mosaic's green sites; `None` = mono). A debayered colour file has no list (the entry
/// refuses it), so the plane is never one plane of a colour image.
pub(crate) struct ListPlane<'a> {
    pub(crate) plane: &'a [f32],
    pub(crate) w: usize,
    pub(crate) h: usize,
    pub(crate) domain: Domain,
    pub(crate) mask: Option<&'a [bool]>,
}

/// Which of `detected` is a list star's own detection: for every seed of `listed`, the NEAREST detected seed within
/// `radius` px (ties to the lower index). A list star's own detection sits at distance about 0 and would be read as a
/// neighbour of the star itself, so with `blend_refusal` on every list star would be refused as a `Blend`; `radius` is
/// larger than the kept tolerance because a mosaic's detection is a `2s + 0.5` centroid of the four-site sum plane, up to
/// about a pixel off the star's true position, which the list position (a catalogue's) is not. Only the nearest is
/// taken: a second detection near a list star is a neighbour. The candidates come from `tree` (over `detected`, asked a
/// hair wider than `radius`), and the distance and the tie are judged on the candidates as ever: `hypot`, `<= radius`,
/// the lower index, so the answer does not depend on the tree's own rounding of the boundary.
pub(crate) fn own_detections(
    detected: &[Seed],
    tree: &KdTree2,
    listed: &[Seed],
    radius: f64,
) -> Vec<bool> {
    let mut own = vec![false; detected.len()];
    let wide = radius * (1.0 + 1e-9) + 1e-9;
    for l in listed {
        let mut nearest: Option<(f64, usize)> = None;
        for (j, _) in tree.within(l.x, l.y, wide) {
            let d = (detected[j].x - l.x).hypot(detected[j].y - l.y);
            if d <= radius && nearest.map_or(true, |(best, bj)| d < best || (d == best && j < bj)) {
                nearest = Some((d, j));
            }
        }
        if let Some((_, j)) = nearest {
            own[j] = true;
        }
    }
    own
}

/// A list fit that was not made, or was refused: NaN numbers, both flags false.
pub(crate) fn refused_fit() -> ListFit {
    ListFit {
        x: f64::NAN,
        y: f64::NAN,
        model_flux: f64::NAN,
        snr: f64::NAN,
        flags: StarFlags(0),
        accepted: false,
        kept: false,
        centre_offset_px: f64::NAN,
    }
}

/// One fit pass: a row per requested position, in request order.
pub(crate) struct Pass {
    pub(crate) fits: Vec<ListFit>,
    pub(crate) refused: RefusalCounts,
    pub(crate) ring_fwhm: Option<f64>,
    /// The fit call's own aperture correction and the stars it was measured over: `Some(1.0)` over 0 on every pass (the
    /// given unit correction; no growth curve ran). Read by one test only.
    #[cfg(test)]
    pub(crate) aperture_correction: Option<f64>,
    #[cfg(test)]
    pub(crate) aperture_stars: usize,
}

/// What both passes need of the plane and the measurement before the list is known: the working copy, its saturation
/// plane (a scan of every pixel), a tree over the detected seeds and a tree over the accepted stars' fitted centres.
/// None of it reads the request, so
/// [`measure_raw_frame_and_list`](super::analysis_mode::measure_raw_frame_and_list) builds it on the pool while the
/// caller's callback builds the list.
pub(crate) struct Prebuilt<'a> {
    working: Cow<'a, [f32]>,
    saturation: SaturationPlane,
    tree: KdTree2,
    /// The measurement's accepted stars (indices into `pm.stars`) and a tree over their fitted centres.
    accepted: Vec<usize>,
    fit_tree: KdTree2,
}

impl<'a> Prebuilt<'a> {
    /// `None` when the plane or its mask does not match its geometry (nothing is scanned; [`PassContext::new`] says
    /// why when the list is measured).
    pub(crate) fn new(
        input: &'a ListPlane<'a>,
        pm: &PlaneMeasurement,
        detected: &[Seed],
    ) -> Option<Self> {
        let (w, h) = (input.w, input.h);
        if w == 0
            || h == 0
            || input.plane.len() != w * h
            || input.mask.is_some_and(|m| m.len() != w * h)
        {
            return None;
        }
        let (working, (mut saturation, tree)) = {
            let working = domain::to_working_units(input.plane, &input.domain);
            let both = rayon::join(
                || {
                    saturation_plane(
                        &working,
                        input.mask,
                        &pm.noise,
                        &pm.sky,
                        &input.domain,
                        false,
                    )
                },
                || {
                    let points: Vec<(f64, f64)> = detected.iter().map(|s| (s.x, s.y)).collect();
                    KdTree2::build(&points)
                },
            );
            (working, both)
        };
        // The near-clip class reads the MEASURED plane's floor, never one re-derived from the list's seeds (a list holds
        // few or no clipped stars, so its own evidence would miss a floor the plane shows).
        saturation.clip_floor = pm.clip_floor.map(|r| saturation.bg + r * saturation.range);
        saturation.clip_evidence = pm.clip_evidence;
        let accepted: Vec<usize> = (0..pm.stars.len()).filter(|&j| pm.stars[j].accepted()).collect();
        let centres: Vec<(f64, f64)> = accepted.iter().map(|&j| (pm.stars[j].fit.x, pm.stars[j].fit.y)).collect();
        Some(Prebuilt {
            working,
            saturation,
            tree,
            accepted,
            fit_tree: KdTree2::build(&centres),
        })
    }
}

/// What both passes share: the validated request's tolerance, the working copy of the plane and its saturation plane.
pub(crate) struct PassContext<'a> {
    input: &'a ListPlane<'a>,
    pm: &'a PlaneMeasurement,
    detected: &'a [Seed],
    tol: f64,
    /// The frame's FWHM: the blend guard's, the own-detection radius's and the ring width.
    field_fwhm: f64,
    working: Cow<'a, [f32]>,
    saturation: SaturationPlane,
    tree: KdTree2,
    accepted: Vec<usize>,
    fit_tree: KdTree2,
    pool: Option<&'a Arc<rayon::ThreadPool>>,
}

impl<'a> PassContext<'a> {
    /// `None` (always with a `warn!` or `debug!` that says why) when nothing can be measured: an empty plane, no usable
    /// tolerance, a plane or mask that does not match its geometry, a frame that is not measured. `pre` is [`Prebuilt::new`]'s (built here, on this
    /// thread's pool, when the caller did not).
    pub(crate) fn new(
        input: &'a ListPlane<'a>,
        pm: &'a PlaneMeasurement,
        detected: &'a [Seed],
        tol: f64,
        pool: Option<&'a Arc<rayon::ThreadPool>>,
        pre: Option<Prebuilt<'a>>,
    ) -> Option<Self> {
        let (w, h) = (input.w, input.h);
        if w == 0 || h == 0 {
            tracing::debug!(
                width = w,
                height = h,
                "list: an empty plane; nothing measured"
            );
            return None;
        }
        if !(tol.is_finite() && tol > 0.0) {
            tracing::warn!(
                max_centre_offset_px = tol,
                "list: the centre tolerance must be positive; nothing measured"
            );
            return None;
        }
        if input.plane.len() != w * h {
            tracing::warn!(
                plane_len = input.plane.len(),
                width = w,
                height = h,
                "list: the plane does not match its geometry; nothing measured"
            );
            return None;
        }
        if mask_mismatch(input.mask, w, h) {
            return None;
        }
        let Some(field_fwhm) = frame_width(pm) else {
            tracing::debug!(voters = pm.frame.voters, "list: the frame is not measured; nothing measured");
            return None;
        };
        let Prebuilt {
            working,
            saturation,
            tree,
            accepted,
            fit_tree,
        } = match pre {
            Some(p) => p,
            None => install_in_span(pool, || Prebuilt::new(input, pm, detected))?,
        };
        Some(PassContext {
            input,
            pm,
            detected,
            tol,
            field_fwhm,
            working,
            saturation,
            tree,
            accepted,
            fit_tree,
            pool,
        })
    }

    /// The plane's near-clip floor in working units: `bg + clip_floor * range` of the saturation plane from the
    /// measurement's own floor, `None` when the plane shows no clipped evidence.
    pub(crate) fn clip_level(&self) -> Option<f64> {
        self.saturation.clip_floor
    }

    /// The level from which a pixel of the plane is saturated, as the measurement's fits left it out: the measured plane's
    /// own ([`PlaneMeasurement::sat_level`], `plane::saturation_level`), never one re-derived here (a calibrated plane's
    /// clip floor is read on the detection's cores, which a list of positions does not hold).
    fn sat_level(&self) -> f64 {
        self.pm.sat_level
    }

    /// Fit `positions` (seeds, in request order): a position off the plane or not finite keeps its refused row. A
    /// position takes the fit of the nearest accepted star of the measurement within the tolerance; an unmatched one is
    /// fitted once at its position. Kept: accepted, not saturated, centred within the tolerance of its seed.
    pub(crate) fn fit(&self, positions: &[(f64, f64)]) -> Pass {
        let (w, h) = (self.input.w, self.input.h);
        let mask = self.input.mask;
        let working: &[f32] = &self.working;
        let pm = self.pm;
        let tol = self.tol;
        let saturation = self.saturation;
        let mut fits: Vec<ListFit> = (0..positions.len()).map(|_| refused_fit()).collect();

        // The seeds: a position on the plane (a refused one keeps its NaN row), the working plane at its nearest present
        // pixel less the sky median as its peak and flux, which the window of an unmatched position reads.
        let mut seeds: Vec<Seed> = Vec::with_capacity(positions.len());
        let mut request_of: Vec<usize> = Vec::with_capacity(positions.len());
        for (r, &(x, y)) in positions.iter().enumerate() {
            if !(x.is_finite()
                && y.is_finite()
                && x >= 0.0
                && y >= 0.0
                && x <= (w - 1) as f64
                && y <= (h - 1) as f64)
            {
                continue;
            }
            let i = y.round() as usize * w + x.round() as usize;
            let present = working[i].is_finite() && mask.map_or(true, |m| m[i]);
            let peak = if present {
                (f64::from(working[i]) - saturation.bg).max(0.0)
            } else {
                0.0
            };
            seeds.push(Seed {
                x,
                y,
                peak,
                flux: peak,
            });
            request_of.push(r);
        }
        let outside = positions.len() - seeds.len();
        if outside > 0 {
            tracing::debug!(
                count = outside,
                width = w,
                height = h,
                "list: positions outside the plane or not finite; refused without a fit"
            );
        }
        if seeds.is_empty() {
            return Pass {
                fits,
                refused: RefusalCounts::default(),
                ring_fwhm: None,
                #[cfg(test)]
                aperture_correction: None,
                #[cfg(test)]
                aperture_stars: 0,
            };
        }

        // The ring sky reads every detected seed except a list star's own detection (the nearest one within
        // max(tolerance, 1 F_frame), R2), then the list; the window of an unmatched position masks the same seeds.
        let frame_fwhm = self.field_fwhm;
        let own_radius = tol.max(frame_fwhm);
        let own = own_detections(self.detected, &self.tree, &seeds, own_radius);
        let mut neighbour_seeds: Vec<Seed> = self
            .detected
            .iter()
            .zip(&own)
            .filter(|(_, &o)| !o)
            .map(|(d, _)| *d)
            .collect();
        let first = neighbour_seeds.len();
        neighbour_seeds.extend_from_slice(&seeds);
        let of_fit: Vec<usize> = (first..first + seeds.len()).collect();

        // Each position: the nearest accepted star of the measurement within the tolerance takes its fit, else the
        // position is fitted once, with its own window, on the measurement's noise, gain and saturation level.
        let sat_level = self.sat_level();
        let aperture_noise = ApertureNoise {
            rho: pm.rho,
            shot_spread: pm.shot_spread,
        };
        let matched: Vec<Option<usize>> = seeds
            .iter()
            .map(|s| self.fit_tree.nearest_within(s.x, s.y, tol).map(|(k, _)| self.accepted[k]))
            .collect();
        let grid = matched.iter().any(Option::is_none).then(|| SeedGrid::new(&neighbour_seeds, w, h));
        let start = |sc: &mut RingScratch, k: usize| -> Result<StarFit, RefusalReason> {
            if let Some(j) = matched[k] {
                return Ok(production_fit(&pm.stars[j].fit, pm.stars[j].theta_solved));
            }
            let grid = grid.as_ref().expect("a grid for the unmatched positions");
            // the noise at the position, by the measurement's shape where it has one (Athenaeum issue #42)
            let noise = crate::star_measure::domain::noise_at(
                &pm.noise,
                pm.position_noise.as_deref(),
                seeds[k].x,
                seeds[k].y,
            );
            let win = window_of(working, mask, w, h, &neighbour_seeds, grid, of_fit[k], noise.sigma, sc);
            match win.status {
                WindowStatus::NoFlux => return Err(RefusalReason::NoFlux),
                WindowStatus::Border => return Err(RefusalReason::Border),
                WindowStatus::Ok => {}
            }
            let o = fit_one(
                working,
                mask,
                w,
                h,
                &neighbour_seeds,
                grid,
                of_fit[k],
                &win,
                &noise,
                pm.gain.unwrap_or(f64::INFINITY),
                sat_level,
                // as the measurement's own fits read it, so an unmatched position gets the same fit as a matched one
                &aperture_noise,
                sc,
            );
            match o.reason {
                Some(reason) => Err(reason),
                None => Ok(production_fit(&o.fit, crate::star_measure::plane::theta_solved(&o))),
            }
        };
        let started: Vec<Result<StarFit, RefusalReason>> = install_in_span(self.pool, || {
            (0..seeds.len()).into_par_iter().map_init(RingScratch::default, |sc, k| start(sc, k)).collect()
        });
        let mut refused = RefusalCounts::default();
        // The saturation verdict, the released list's (Ruling L): its three clauses read each fitted star's own pixels at
        // the frame's width, on the plane's saturation inputs with the MEASURED plane's clip floor: the fitted amplitude
        // beyond the plane's range, a plateau within the band of the clip, the near-clip class. A star it flags is
        // saturated though no list star need be clipped; a core that is mostly saturated (no verdict fit possible) is
        // refused, as the released list refused it.
        let fitted: Vec<usize> = started.iter().enumerate().filter(|(_, r)| r.is_ok()).map(|(k, _)| k).collect();
        let fitted_seeds: Vec<Seed> = fitted.iter().map(|&k| seeds[k]).collect();
        let (_, passes) =
            fit::verdict_pass(working, w, h, &fitted_seeds, &FitParams::default(), mask, Some(frame_fwhm), &saturation, self.pool);
        let mut verdict_of: Vec<Option<Result<crate::star_measure::SaturationVerdict, RefusalReason>>> = vec![None; seeds.len()];
        for (&k, p) in fitted.iter().zip(&passes) {
            verdict_of[k] = p.verdict;
        }
        let mut accepted: Vec<(usize, StarFit)> = Vec::new();
        for (k, r) in started.into_iter().enumerate() {
            match r {
                Ok(mut f) => match verdict_of[k] {
                    Some(Err(reason)) => refused.add(reason),
                    verdict => {
                        if verdict.is_some_and(|v| v.is_ok_and(|v| v.saturated)) {
                            f.flags |= StarFlags::SATURATED;
                        }
                        accepted.push((k, f));
                    }
                },
                Err(reason) => refused.add(reason),
            }
        }
        // The blend refusal: a fit with another seed of the plane inside its half-maximum contour is two stars. The
        // detected seeds count (but a list star's own detection), and so do the other list stars.
        let field_fwhm = frame_fwhm;
        let mut outcomes: Vec<Outcome> = vec![Outcome::Refused(RefusalReason::Unfitted); seeds.len()];
        let blend_refused = fit::refuse_blends(
            &mut accepted,
            &mut outcomes,
            &seeds,
            Some(Neighbours {
                seeds: &neighbour_seeds,
                of_fit: &of_fit,
            }),
            Some(NeighbourSplit {
                detected: self.detected,
                tree: &self.tree,
                own: &own,
            }),
            field_fwhm,
            true,
        );
        for _ in &blend_refused {
            refused.add(RefusalReason::Blend);
        }
        // The duplicate drop, after the blend refusal as released: two positions on one star keep one fit.
        let before = accepted.len();
        accepted = dedupe(accepted);
        for _ in accepted.len()..before {
            refused.add(RefusalReason::Duplicate);
        }
        accepted.sort_by_key(|(k, _)| *k);
        let (fit_seeds, starts): (Vec<usize>, Vec<StarFit>) = accepted.into_iter().unzip();
        let mut outcome = blank_outcome(starts, fit_seeds, seeds.len(), field_fwhm);
        outcome.refused = refused;
        outcome.blend_refused = blend_refused;
        let correction = Correction {
            // The list measures no `c`: the unit correction is given, so no growth curve runs (the ring sky and the SNR
            // pass still do; the caller reads the SNR).
            flux: FluxCorrection::Given(1.0),
            saturation: Some(&saturation),
            ring_fwhm: Some(frame_fwhm),
            gain: pm.gain,
            noise: aperture_noise,
            neighbours: Some(Neighbours {
                seeds: &neighbour_seeds,
                of_fit: &of_fit,
            }),
            split: Some(NeighbourSplit {
                detected: self.detected,
                tree: &self.tree,
                own: &own,
            }),
            ..Default::default()
        };
        fit::correct_at_ring(working, mask, w, h, &seeds, &mut outcome, &correction, self.pool);
        for (f, &fit_seed) in outcome.fits.iter().zip(&outcome.fit_seeds) {
            let r = request_of[fit_seed];
            let (px, py) = positions[r];
            let offset = (f.x - px).hypot(f.y - py);
            fits[r] = ListFit {
                x: f.x,
                y: f.y,
                model_flux: photometry::model_flux_in_fwtm(f),
                snr: f.snr,
                flags: f.flags,
                accepted: true,
                kept: !f.flags.saturated() && offset.is_finite() && offset <= tol,
                centre_offset_px: offset,
            };
        }
        Pass {
            fits,
            refused: outcome.refused,
            ring_fwhm: outcome.ring_fwhm,
            #[cfg(test)]
            aperture_correction: outcome.aperture_correction,
            #[cfg(test)]
            aperture_stars: outcome.aperture_stars,
        }
    }

    /// The aperture sums of `placement`, one per aperture position, in parallel on the pool.
    pub(crate) fn apertures(&self, placement: &ListPlacement) -> Vec<ListAperture> {
        let (w, h) = (self.input.w, self.input.h);
        let working: &[f32] = &self.working;
        let mask = self.input.mask;
        // The positions are in the list's key order, scattered over the plane; each sum reads a window of rows. Taken in
        // row order, the stars a worker meets in a row run share those rows' cache lines; every position is summed on its
        // own, so the order it is taken in moves no number, and the sums are put back in the request's order.
        let positions = &placement.aperture_positions;
        let mut order: Vec<usize> = (0..positions.len()).collect();
        order.sort_unstable_by(|&a, &b| {
            positions[a].1.total_cmp(&positions[b].1).then(positions[a].0.total_cmp(&positions[b].0)).then(a.cmp(&b))
        });
        let body = || {
            order
                .par_iter()
                .map_init(photometry::ApertureScratch::default, |scratch, &i| {
                    (
                        i,
                        photometry::aperture_sums_in(
                            scratch,
                            working,
                            mask,
                            w,
                            h,
                            positions[i],
                            placement.radius_px,
                            &placement.extra_radii_px,
                            placement.annulus_start_px,
                            placement.annulus_area_px,
                            placement.peak_radius_px,
                        ),
                    )
                })
                .collect::<Vec<(usize, ListAperture)>>()
        };
        let mut slots: Vec<Option<ListAperture>> = (0..positions.len()).map(|_| None).collect();
        for (i, sums) in install_in_span(self.pool, body) {
            slots[i] = Some(sums);
        }
        slots
            .into_iter()
            .map(|sums| sums.expect("every position was summed once"))
            .collect()
    }
}

/// Fit `req`'s positions on `input` (`pm` is the plane's own measurement, `detected` its detected seeds in native
/// pixels: the matched filter's on a mono plane, the four-site-sum filter's on a mosaic), hand the fits to `place`, fit the
/// placement's refit positions and sum its aperture positions. `None` (always with a `warn!` or `debug!` that says why)
/// when the request cannot be measured: no position, no usable tolerance, a plane or mask that does not match its
/// geometry. A `place` that returns `None`, or an unusable placement (logged), ends the list with the first fits alone.
pub(crate) fn measure_list<P>(
    input: &ListPlane<'_>,
    pm: &PlaneMeasurement,
    detected: &[Seed],
    req: &ListRequest,
    place: P,
    pool: Option<&Arc<rayon::ThreadPool>>,
    pre: Option<Prebuilt<'_>>,
) -> Option<ListMeasurement>
where
    P: FnOnce(&[ListFit]) -> Option<ListPlacement>,
{
    if req.fit_positions.is_empty() {
        tracing::debug!("list: no position asked; nothing measured");
        return None;
    }
    if frame_width(pm).is_none() {
        // no frame width: the blend guard would be NaN and switch the refusal off, so no list is measured at all
        tracing::debug!(voters = pm.frame.voters, "list: the frame is not measured; no list measured");
        return Some(ListMeasurement::refused_layout(ListRefusal::NotMeasured));
    }
    let ctx = PassContext::new(input, pm, detected, req.max_centre_offset_px, pool, pre)?;
    let clip_level = ctx.clip_level();
    let mut timings = ListTimings::default();

    let t = Instant::now();
    let first = ctx.fit(&req.fit_positions);
    timings.fit_ms = t.elapsed().as_millis() as u64;
    let mut out = ListMeasurement {
        fits: first.fits,
        refits: Vec::new(),
        apertures: Vec::new(),
        clip_level,
        beta: pm.frame.beta,
        ring_fwhm: first.ring_fwhm,
        refused: first.refused,
        refit_refused: RefusalCounts::default(),
        timings,
        refusal: None,
    };
    let Some(placement) = place(&out.fits) else {
        tracing::debug!(
            count = req.fit_positions.len(),
            "list: no placement; the first fits alone"
        );
        return Some(out);
    };
    if !placement.is_usable() {
        tracing::warn!(
            radius_px = placement.radius_px,
            extra_radii = placement.extra_radii_px.len(),
            annulus_start_px = placement.annulus_start_px,
            annulus_area_px = placement.annulus_area_px,
            peak_radius_px = placement.peak_radius_px,
            "list: the placement's radii and annulus must be positive and finite; the first fits alone"
        );
        return Some(out);
    }

    let t = Instant::now();
    let second = ctx.fit(&placement.refit_positions);
    out.timings.refit_ms = t.elapsed().as_millis() as u64;
    out.refits = second.fits;
    out.refit_refused = second.refused;

    let t = Instant::now();
    out.apertures = ctx.apertures(&placement);
    out.timings.aperture_ms = t.elapsed().as_millis() as u64;

    tracing::debug!(
        count = req.fit_positions.len(),
        kept = out.fits.iter().filter(|f| f.kept).count(),
        refits = out.refits.iter().filter(|f| f.kept).count(),
        apertures = out.apertures.iter().filter(|a| a.on_frame).count(),
        aperture_ms = out.timings.aperture_ms,
        "list measured"
    );
    Some(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::HashMap;

    /// The own-detection rule as the cell grid wrote it (cells of side `radius`, the 3 x 3 around a list star), kept as
    /// the reference of the tree version.
    fn own_detections_grid(detected: &[Seed], listed: &[Seed], radius: f64) -> Vec<bool> {
        let cell = |x: f64, y: f64| ((x / radius).floor() as i64, (y / radius).floor() as i64);
        let mut grid: HashMap<(i64, i64), Vec<usize>> = HashMap::new();
        for (j, d) in detected.iter().enumerate() {
            grid.entry(cell(d.x, d.y)).or_default().push(j);
        }
        let mut own = vec![false; detected.len()];
        for l in listed {
            let (cx, cy) = cell(l.x, l.y);
            let mut nearest: Option<(f64, usize)> = None;
            for gx in cx - 1..=cx + 1 {
                for gy in cy - 1..=cy + 1 {
                    for &j in grid.get(&(gx, gy)).into_iter().flatten() {
                        let d = (detected[j].x - l.x).hypot(detected[j].y - l.y);
                        if d <= radius
                            && nearest.map_or(true, |(best, bj)| d < best || (d == best && j < bj))
                        {
                            nearest = Some((d, j));
                        }
                    }
                }
            }
            if let Some((_, j)) = nearest {
                own[j] = true;
            }
        }
        own
    }

    fn seed(x: f64, y: f64) -> Seed {
        Seed {
            x,
            y,
            peak: 1.0,
            flux: 1.0,
        }
    }

    /// The tree finds the same own detections as the cell grid: on a half-pixel lattice (many equal distances, points
    /// exactly on the radius), with repeated points and a list star on top of several detections.
    #[test]
    fn the_own_detections_of_the_tree_are_the_grids() {
        let mut state = 0x2545_F491_4F6C_DD1Du64;
        let mut next = move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        };
        for (radius, step) in [(2.0, 0.5), (3.0, 0.5), (1.0, 0.25), (2.5, 1.0)] {
            let lattice = |r: u64| (r % 80) as f64 * step;
            let detected: Vec<Seed> = (0..4000)
                .map(|_| {
                    let r = next();
                    seed(lattice(r), lattice(r >> 20))
                })
                .collect();
            let listed: Vec<Seed> = (0..600)
                .map(|_| {
                    let r = next();
                    seed(lattice(r) + 0.25 * ((r >> 40) % 3) as f64, lattice(r >> 20))
                })
                .collect();
            let points: Vec<(f64, f64)> = detected.iter().map(|s| (s.x, s.y)).collect();
            let tree = KdTree2::build(&points);
            let got = own_detections(&detected, &tree, &listed, radius);
            let want = own_detections_grid(&detected, &listed, radius);
            assert_eq!(got, want, "radius {radius}, step {step}");
            assert!(want.iter().any(|&o| o) && want.iter().any(|&o| !o));
        }
    }
}
