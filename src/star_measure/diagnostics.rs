//! Every seed's outcome (spec 2026-10-07 §3 F-0, ruling F13): a seed is either accepted as a star or refused for a
//! counted reason, never silently dropped. [`RefusalCounts`] is the always-on summary every plane carries
//! (`stars_refused` and its per-reason counts in the stacking adapter's `ChannelMeasurement`); [`FitDiagnostics`] is
//! the released path's per-seed record, which nothing makes any more.

use std::collections::BTreeMap;

#[cfg(feature = "serde")]
use serde::{Deserialize, Serialize};

use super::photometry::SaturationVerdict;

/// Why a seed was not accepted. Serialized as its camelCase name ([`RefusalReason::name`]); the variants a later
/// task introduces are declared now so the names never move.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[cfg_attr(feature = "serde", serde(rename_all = "camelCase"))]
pub enum RefusalReason {
    /// The width-start box (radius `⌈2·F_field⌉`, Task 6b) leaves the image. The saturation test's verdict pass alone
    /// reads it (such a seed gets no verdict fit); no star is refused for it any more (`Border` is that refusal now),
    /// and it stays so that the names and the order do not move.
    OutsideImage,
    /// Fewer than 10 finite pixels in the region.
    TooFewPixels,
    /// The core is darker than the ring (Task 6b's donut test). The saturation test's verdict pass alone reads it (such
    /// a seed gets no verdict fit); no star is refused for it any more, and it stays so that the names and the order do
    /// not move.
    Donut,
    /// The fitter returned `None` (α < 0.3, A ≤ 0, β out of bounds, or a solve that never left its start — fix round
    /// A4), or returned a fit with `A ≤ 0` or an axis `α ≤ 0`. No path makes it any more; it stays so that the names and
    /// the order do not move.
    FitFailed,
    /// A fitted parameter or the fit residual is not finite. No path makes it any more (`NoConverge` is that refusal
    /// now); it stays so that the names and the order do not move.
    NonFinite,
    /// The RMS residual reaches `FitParams::max_fit_residual` of the amplitude: the fit explains nothing. No path makes
    /// it any more; it stays so that the names and the order do not move.
    ResidualTooLarge,
    /// The seed lies outside the fitted star's own half-maximum contour (Task 10b ruling A4-2): the fit is not the seed's star.
    CentreMoved,
    /// The fitted centre lies outside the sampling region shrunk by `FitParams::inner_margin` per side.
    CentreAtRim,
    /// The sampling region cannot hold the aperture: `0.5·k·max(FWTM) > r`. The verdict fit's placement test alone reads
    /// it ([`SaturationVerdict::centred`] is then `false`); no star is refused for it any more (`Runaway` is that refusal
    /// now), and it stays so that the names and the order do not move.
    RegionTooSmall,
    /// `min(fwhm_x, fwhm_y) < 0.8` px (Task 6b; a hot pixel that got a seed).
    NarrowerThanPixel,
    /// A brighter accepted fit lies within ±1 px (the duplicate drop).
    Duplicate,
    /// The whole plane is defocused (owner ruling 2026-10-08). No path makes it any more: a defocused frame is the
    /// verdict's to name (`super::verdict`), and its stars keep their fits. It stays so that the names and the order do
    /// not move.
    Defocused,
    /// The saturation test's verdict fit has no more pixels below the star's level than its 8 parameters (F-3, Task 8;
    /// spec §2.1: n ≤ p). Declared after every earlier reason so each keeps its `Ord` position.
    MostlySaturated,
    /// The whole plane is trailed (Task 10b, F-10; rulings A6, Q1, Q5). No path makes it any more: a trailed frame is the
    /// verdict's to name (`super::verdict`), and its stars keep their fits. It stays so that the names and the order do
    /// not move.
    Trailed,
    /// Another seed of the plane's detection (any seed the detector produced or the caller gave, fitted or not, other
    /// than the fit's own) lies inside the fit's half-maximum ellipse: the fit is two stars (Plan C R-PC-10). Both fits
    /// of a merged pair are refused. Not a containment refusal, so no streak ([`super::streak::STREAK_REASONS`]). The fit
    /// of record makes it on every path, and the star list's entry (`super::list`), which also wants the seed at least
    /// [`super::fit::BLEND_SEED_GUARD`] `· F_field` from the fit's own.
    Blend,
    /// The solve ended without settling: it ran out of iterations, or a parameter is not finite (the fit of record,
    /// `fit::one`). The one-yardstick port's reasons from here on, declared last so every earlier reason keeps its
    /// `Ord` position.
    NoConverge,
    /// The fitted amplitude is not positive, or the seed's 3 × 3 block does not rise above the window's sky.
    Amp,
    /// The minor axis is under 0.3 of the major: a line, not a star (tested early, before a window is grown for it).
    Line,
    /// The window cannot hold the fitted star and cannot grow: its half-size is under twice the fitted FWHM, at the
    /// half cap (a window that would cross the frame's edge is `Border`).
    Runaway,
    /// The reduced χ² against the fit's noise and its 3 % model-error floor is above 3.
    Quality,
    /// More than max(2, n/20) of the pixels inside the fitted core are clipped.
    Clipped,
    /// The sky of the window's outer ring is not flat: its scatter is above 1.3 × the expected σ, or its slope times
    /// the window's length is above 1.5 σ.
    SkyNotFlat,
    /// The star needs a window grown a second time and its aperture SNR is under 5: a faint wide patch, not a star.
    WideFaint,
    /// The window (or the grown window it needs) crosses the frame's edge.
    Border,
    /// The seed's growth curve holds no flux above its sky.
    NoFlux,
    /// A fit at a bound of β is refused for it. Named for the probe's column; no refusal of the fit of record makes it.
    BetaBound,
    /// A seed the screen skipped, or one the star limit did not visit (spec §4.6); set by the driver, never by the fit.
    Unfitted,
}

impl RefusalReason {
    /// Every reason, in declaration (and `Ord`) order.
    pub const ALL: [RefusalReason; 27] = [
        RefusalReason::OutsideImage,
        RefusalReason::TooFewPixels,
        RefusalReason::Donut,
        RefusalReason::FitFailed,
        RefusalReason::NonFinite,
        RefusalReason::ResidualTooLarge,
        RefusalReason::CentreMoved,
        RefusalReason::CentreAtRim,
        RefusalReason::RegionTooSmall,
        RefusalReason::NarrowerThanPixel,
        RefusalReason::Duplicate,
        RefusalReason::Defocused,
        RefusalReason::MostlySaturated,
        RefusalReason::Trailed,
        RefusalReason::Blend,
        RefusalReason::NoConverge,
        RefusalReason::Amp,
        RefusalReason::Line,
        RefusalReason::Runaway,
        RefusalReason::Quality,
        RefusalReason::Clipped,
        RefusalReason::SkyNotFlat,
        RefusalReason::WideFaint,
        RefusalReason::Border,
        RefusalReason::NoFlux,
        RefusalReason::BetaBound,
        RefusalReason::Unfitted,
    ];

    /// The serialized (camelCase) name: the key of `ChannelMeasurement::refused_by_reason` and the `reason` of a
    /// probe `refused` line.
    pub fn name(self) -> &'static str {
        match self {
            RefusalReason::OutsideImage => "outsideImage",
            RefusalReason::TooFewPixels => "tooFewPixels",
            RefusalReason::Donut => "donut",
            RefusalReason::FitFailed => "fitFailed",
            RefusalReason::NonFinite => "nonFinite",
            RefusalReason::ResidualTooLarge => "residualTooLarge",
            RefusalReason::CentreMoved => "centreMoved",
            RefusalReason::CentreAtRim => "centreAtRim",
            RefusalReason::RegionTooSmall => "regionTooSmall",
            RefusalReason::NarrowerThanPixel => "narrowerThanPixel",
            RefusalReason::Duplicate => "duplicate",
            RefusalReason::Defocused => "defocused",
            RefusalReason::MostlySaturated => "mostlySaturated",
            RefusalReason::Trailed => "trailed",
            RefusalReason::Blend => "blend",
            RefusalReason::NoConverge => "noConverge",
            RefusalReason::Amp => "amp",
            RefusalReason::Line => "line",
            RefusalReason::Runaway => "runaway",
            RefusalReason::Quality => "quality",
            RefusalReason::Clipped => "clipped",
            RefusalReason::SkyNotFlat => "skyNotFlat",
            RefusalReason::WideFaint => "wideFaint",
            RefusalReason::Border => "border",
            RefusalReason::NoFlux => "noFlux",
            RefusalReason::BetaBound => "betaBound",
            RefusalReason::Unfitted => "unfitted",
        }
    }
}

/// Every seed's outcome (ruling F13). `NotSelected` and `Trimmed` were the outcomes of a seed budget that is gone: no
/// path makes them any more, and they stay so that the names do not move.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Outcome {
    /// Accepted: `star` indexes the plane's accepted fits (`PlaneMeasurement::stars`).
    Accepted {
        star: usize,
    },
    Refused(RefusalReason),
    NotSelected,
    Trimmed,
}

/// One seed's record on the released path. Nothing makes one any more: the one path's per-seed record is
/// [`super::plane::SeedOutcome`]. The fields a refusal leaves unmeasured read their "not reached" value:
/// `region_radius` the width-start box's radius when the seed was refused before its region grew (`OutsideImage`),
/// `width_start` and `background_start` NaN before they were measured, `growth_steps` 0, `converged` false when the
/// fitter never returned a fit.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FitDiagnostics {
    /// The seed's index in the seed list the fitter was handed (the probe's seed line `i`).
    pub seed: usize,
    /// The seed's position in the plane's native pixels (the handed seed list's `x`, `y`): `seed` is an index into a list
    /// the caller may not hold (the CFA path hands its own), so the lab matches refusals by position. Set where the
    /// record is made, so every fit-function caller sees it; always set (a `NotSelected` record takes the seed's position too).
    pub x: f64,
    /// See [`FitDiagnostics::x`].
    pub y: f64,
    pub outcome: Outcome,
    /// The sampling region's radius, px (the square is `(2r+1)²`).
    pub region_radius: u16,
    /// The background the fit started from: the median of the sampling region's outer 1-px rim (Task 6b, F-7),
    /// working units.
    pub background_start: f64,
    /// The FWHM (px) the fit started from, `F_start`: the star's own half-maximum width where readable (its peak ≥ 10 σ
    /// above the width-start box's rim), else the field width (Task 6b, PA-12 as amended by round 1, ruling R1).
    pub width_start: f64,
    /// Steps the sampling region grew from its start radius.
    pub growth_steps: u8,
    /// The region's present pixels — finite and unmasked — the fit was handed (Task 6a); 0 when the seed was refused
    /// before its region was gathered (`OutsideImage`). The verdict fit read `pixels_used − verdict.excluded` of them.
    pub pixels_used: u32,
    /// The bounded verdict fit's LM iterations (F-4, Task 9): every seed whose verdict fit succeeded has them; `None`
    /// where no verdict ran or its fit failed (the fit at β reports none).
    pub iterations: Option<u16>,
    /// The fitter's own convergence flag (not an acceptance criterion; reported only).
    pub converged: bool,
    /// The seed's saturation verdict (F-3, Task 8): every seed whose region was gathered on the measure path has one.
    /// `None` for a seed refused before its region (`OutsideImage`, `TooFewPixels`), as a `Donut`, or
    /// `MostlySaturated`, and on every path that runs no verdict (`fit_stars_at`, `fit_stars`).
    pub verdict: Option<SaturationVerdict>,
    /// The β of a star of the released frame-β sample. Nothing sets it any more: no such sample is taken, and the frame β
    /// is read from the voters' own fits (`super::shape`).
    pub sample_beta: Option<f64>,
}

/// The refused seeds of one fit call, by reason. `not_selected` and `trimmed` counted the outcomes of a seed budget that
/// is gone: nothing adds to them any more (both read 0), and they stay so that the serialized names do not move.
#[derive(Debug, Clone, Default, PartialEq)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[cfg_attr(feature = "serde", serde(rename_all = "camelCase", default))]
pub struct RefusalCounts {
    pub by_reason: BTreeMap<RefusalReason, usize>,
    pub not_selected: usize,
    pub trimmed: usize,
}

impl RefusalCounts {
    /// Refused seeds only (the F-0 count): the seeds whose fit ran or whose window could not be made, and were refused.
    /// A seed that was never fitted ([`RefusalReason::Unfitted`]: not visited by the star limit, not a candidate, or
    /// stopped by the screen) is not a refusal and is counted apart ([`Self::unfitted`]).
    pub fn total(&self) -> usize {
        self.by_reason.iter().filter(|(r, _)| **r != RefusalReason::Unfitted).map(|(_, n)| n).sum()
    }

    /// Seeds no fit was made for ([`RefusalReason::Unfitted`]), not counted among [`Self::total`]'s refusals.
    pub fn unfitted(&self) -> usize {
        self.by_reason.get(&RefusalReason::Unfitted).copied().unwrap_or(0)
    }

    pub fn add(&mut self, r: RefusalReason) {
        *self.by_reason.entry(r).or_insert(0) += 1;
    }

    /// `accepted + refused + unfitted + not_selected + trimmed` — the identity's left-hand side (ruling F13).
    pub fn accounted(&self, accepted: usize) -> usize {
        accepted + self.total() + self.unfitted() + self.not_selected + self.trimmed
    }

    /// `by_reason` keyed by [`RefusalReason::name`] (the stacking adapter's `refused_by_reason`).
    pub fn by_name(&self) -> BTreeMap<String, usize> {
        self.by_reason
            .iter()
            .map(|(r, n)| (r.name().to_string(), *n))
            .collect()
    }
}

#[cfg(all(test, feature = "serde"))]
mod tests {
    use super::*;

    /// A pin (ruling F28): `name` is the serde name of every reason, so the adapter's string keys and the probe's
    /// `reason` field read exactly what serde writes.
    #[test]
    fn reason_names_are_the_serde_names() {
        for r in RefusalReason::ALL {
            assert_eq!(
                serde_json::to_value(r).unwrap(),
                serde_json::Value::String(r.name().to_string())
            );
            let back: RefusalReason = serde_json::from_str(&format!("\"{}\"", r.name())).unwrap();
            assert_eq!(back, r);
        }
    }

    /// A seed no fit was made for is not a refusal: `total` leaves `Unfitted` out, `unfitted` counts it, and `accounted`
    /// still adds up to every seed.
    #[test]
    fn unfitted_seeds_are_counted_apart_from_refusals() {
        let mut c = RefusalCounts::default();
        c.add(RefusalReason::Amp);
        for _ in 0..7 {
            c.add(RefusalReason::Unfitted);
        }
        assert_eq!((c.total(), c.unfitted()), (1, 7));
        assert_eq!(c.accounted(5), 5 + 1 + 7);
    }

    #[test]
    fn counts_total_accounted_and_round_trip() {
        let mut c = RefusalCounts::default();
        assert_eq!((c.total(), c.accounted(7)), (0, 7));
        c.add(RefusalReason::RegionTooSmall);
        c.add(RefusalReason::RegionTooSmall);
        c.add(RefusalReason::Duplicate);
        c.not_selected = 4;
        c.trimmed = 1;
        assert_eq!(c.total(), 3);
        assert_eq!(c.accounted(10), 10 + 3 + 4 + 1);
        let json = serde_json::to_string(&c).unwrap();
        assert_eq!(
            json,
            "{\"byReason\":{\"regionTooSmall\":2,\"duplicate\":1},\"notSelected\":4,\"trimmed\":1}"
        );
        assert_eq!(serde_json::from_str::<RefusalCounts>(&json).unwrap(), c);
        assert_eq!(
            serde_json::from_str::<RefusalCounts>("{}").unwrap(),
            RefusalCounts::default()
        );
        let names = c.by_name();
        assert_eq!(names.get("regionTooSmall"), Some(&2));
        assert_eq!(names.get("duplicate"), Some(&1));
    }
}
