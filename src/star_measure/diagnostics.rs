//! Every seed's outcome (spec 2026-10-07 §3 F-0, ruling F13): a seed is either accepted as a star or refused for a
//! counted reason, never silently dropped. [`RefusalCounts`] is the always-on summary every plane carries
//! (`stars_refused` and its per-reason counts in the stacking adapter's `ChannelMeasurement`).

use std::collections::BTreeMap;

#[cfg(feature = "serde")]
use serde::{Deserialize, Serialize};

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
    /// The seed lies outside the fitted star's own half-maximum contour (Task 10b ruling A4-2): the fit is not the seed's star.
    CentreMoved,
    /// The fitted centre lies outside the sampling region shrunk by `FitParams::inner_margin` per side.
    CentreAtRim,
    /// The sampling region cannot hold the aperture: `0.5·k·max(FWTM) > r`. The verdict fit's placement test alone reads
    /// it ([`super::photometry::SaturationVerdict::centred`] is then `false`); no star is refused for it any more
    /// (`Runaway` is that refusal now), and it stays so that the names and the order do not move.
    RegionTooSmall,
    /// `min(fwhm_x, fwhm_y) < 0.8` px (Task 6b; a hot pixel that got a seed).
    NarrowerThanPixel,
    /// A brighter accepted fit lies within ±1 px (the duplicate drop).
    Duplicate,
    /// The saturation test's verdict fit has no more pixels below the star's level than its 8 parameters (F-3, Task 8;
    /// spec §2.1: n ≤ p). Declared after every earlier reason so each keeps its `Ord` position.
    MostlySaturated,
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
    /// A seed the screen skipped, or one the star limit did not visit (spec §4.6); set by the driver, never by the fit.
    Unfitted,
}

impl RefusalReason {
    /// Every reason, in declaration (and `Ord`) order.
    pub const ALL: [RefusalReason; 21] = [
        RefusalReason::OutsideImage,
        RefusalReason::TooFewPixels,
        RefusalReason::Donut,
        RefusalReason::CentreMoved,
        RefusalReason::CentreAtRim,
        RefusalReason::RegionTooSmall,
        RefusalReason::NarrowerThanPixel,
        RefusalReason::Duplicate,
        RefusalReason::MostlySaturated,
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
        RefusalReason::Unfitted,
    ];

    /// The serialized (camelCase) name: the key of `ChannelMeasurement::refused_by_reason` and the `reason` of a
    /// probe `refused` line.
    pub fn name(self) -> &'static str {
        match self {
            RefusalReason::OutsideImage => "outsideImage",
            RefusalReason::TooFewPixels => "tooFewPixels",
            RefusalReason::Donut => "donut",
            RefusalReason::CentreMoved => "centreMoved",
            RefusalReason::CentreAtRim => "centreAtRim",
            RefusalReason::RegionTooSmall => "regionTooSmall",
            RefusalReason::NarrowerThanPixel => "narrowerThanPixel",
            RefusalReason::Duplicate => "duplicate",
            RefusalReason::MostlySaturated => "mostlySaturated",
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
            RefusalReason::Unfitted => "unfitted",
        }
    }
}

/// Every seed's outcome (ruling F13).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Outcome {
    /// Accepted: `star` indexes the plane's accepted fits (`PlaneMeasurement::stars`).
    Accepted {
        star: usize,
    },
    Refused(RefusalReason),
}

/// The refused seeds of one fit call, by reason.
#[derive(Debug, Clone, Default, PartialEq)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[cfg_attr(feature = "serde", serde(rename_all = "camelCase", default))]
pub struct RefusalCounts {
    pub by_reason: BTreeMap<RefusalReason, usize>,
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

    /// `accepted + refused + unfitted` — the identity's left-hand side (ruling F13).
    pub fn accounted(&self, accepted: usize) -> usize {
        accepted + self.total() + self.unfitted()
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
        assert_eq!(c.total(), 3);
        assert_eq!(c.accounted(10), 10 + 3);
        let json = serde_json::to_string(&c).unwrap();
        assert_eq!(
            json,
            "{\"byReason\":{\"regionTooSmall\":2,\"duplicate\":1}}"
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

    /// Counts written before `not_selected` and `trimmed` were removed (Athenaeum issue #75) still open: the two keys are
    /// passed over.
    #[test]
    fn counts_written_with_the_removed_budget_keys_still_open() {
        let old = "{\"byReason\":{\"regionTooSmall\":2,\"duplicate\":1},\"notSelected\":0,\"trimmed\":0}";
        let c: RefusalCounts = serde_json::from_str(old).unwrap();
        assert_eq!((c.total(), c.by_reason.get(&RefusalReason::Duplicate)), (3, Some(&1)));
    }
}
