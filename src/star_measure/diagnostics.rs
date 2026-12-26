//! What became of every seed: accepted as a star, or refused for a reason that is counted ([`RefusalCounts`]).

use std::collections::BTreeMap;

#[cfg(feature = "serde")]
use serde::{Deserialize, Serialize};

/// Why a seed was not accepted. Serialized as its camelCase name ([`RefusalReason::name`]); the order of declaration is
/// the `Ord` order.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[cfg_attr(feature = "serde", serde(rename_all = "camelCase"))]
pub enum RefusalReason {
    /// The box the star's width is first read in leaves the image. Only the clipped-star test uses it; a star near the edge is
    /// refused as `Border`.
    OutsideImage,
    /// Fewer than 10 finite pixels in the region.
    TooFewPixels,
    /// The core is darker than the ring around it. Only the clipped-star test uses it; no star is refused for it.
    Donut,
    /// The seed lies outside the fitted star's own half-maximum contour: the fit is not the seed's star.
    CentreMoved,
    /// The fitted centre lies too near the rim of the fitted region.
    CentreAtRim,
    /// The fitted region cannot hold the star. Only the clipped-star test uses it; such a star is refused as `Runaway`.
    RegionTooSmall,
    /// The narrower width is under 0.8 px: a hot pixel, not a star.
    NarrowerThanPixel,
    /// A brighter accepted fit lies within ±1 px (the duplicate drop).
    Duplicate,
    /// The clipped star has no more pixels below its clip level than the 8 parameters of the fit.
    MostlySaturated,
    /// Another seed lies inside the fit's half-maximum ellipse: the fit is of two stars. Both fits of a merged pair are refused.
    Blend,
    /// The fit did not settle: it ran out of iterations, or a parameter is not finite.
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
    /// Not fitted: the star limit did not reach the seed, or its pixels said that it is too faint to vote.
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

    /// The reason's name in camelCase, as `serde` writes it.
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

/// What became of one seed.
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
    /// The refused seeds. A seed that was never fitted ([`RefusalReason::Unfitted`]) is not a refusal and is counted apart
    /// ([`Self::unfitted`]).
    pub fn total(&self) -> usize {
        self.by_reason.iter().filter(|(r, _)| **r != RefusalReason::Unfitted).map(|(_, n)| n).sum()
    }

    /// Seeds no fit was made for ([`RefusalReason::Unfitted`]), not counted among [`Self::total`]'s refusals.
    pub fn unfitted(&self) -> usize {
        self.by_reason.get(&RefusalReason::Unfitted).copied().unwrap_or(0)
    }

    /// Count one more seed under `r`.
    pub fn add(&mut self, r: RefusalReason) {
        *self.by_reason.entry(r).or_insert(0) += 1;
    }

    /// `accepted + refused + unfitted`: the number of seeds, when `accepted` is that of the accepted fits.
    pub fn accounted(&self, accepted: usize) -> usize {
        accepted + self.total() + self.unfitted()
    }

    /// The counts keyed by [`RefusalReason::name`].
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
