//! Is a frame usable? A verdict on one frame from its own figures, with the reasons.
//!
//! [`judge`] reads the [`FrameSignals`] of a frame, most of which a [`super::analysis_mode::FrameSummary`] holds. It looks at no
//! pixels and compares no frames.
//!
//! 1. **Not measured**: the frame has fewer than ten voters ([`Reason::FewerThanTenVoters`]).
//! 2. **Trailed**, when any of five signals passes its fixed limit. A missing signal never does.
//!    - The eccentricity is at least [`TRAIL_ECC`] ([`Reason::Eccentricity`]): a trail 2.7 star widths long.
//!    - The modulus of the mean ellipticity of the stars is at least [`TRAIL_CHI`] ([`Reason::Chi`]; Bernstein & Jarvis
//!      2002). A trail has one direction over the whole field and survives the mean, while the elongations of optical
//!      aberrations turn with the field and average out. The limit is a trail of about 1.4 star widths.
//!    - The median axis ratio of the 200 brightest seeds is at most [`TRAIL_TOP_AXIS`] ([`Reason::TopAxis`]): a trail longer
//!      than the fit's window. One satellite does not cause it; two equally bright ones can.
//!    - A second spot or a tail beside the median star holds more than [`TRAIL_SECOND_IMAGE`] of the light
//!      ([`Reason::SecondImage`]): the guiding jumped, and each star has a tail or stands twice.
//!    - Streaks cover more than [`TRAIL_COVER`] of the field ([`Reason::StreakCover`]). One satellite covers less.
//! 3. **Defocused**: at least [`DEFOCUS_MIN_RINGS`] of the bright stars tested are rings, and at least
//!    [`DEFOCUS_RING_SHARE`] of them ([`Reason::RingStars`]). A star far out of focus is an image of the telescope's pupil: a
//!    disc with the shadow of the central obstruction in it (Tokovinin & Heathcote 2006). A slight defocus, or one of a
//!    telescope without an obstruction, gives soft discs and is not caught.
//!
//! A frame that is not measured can be Trailed by the cover alone: when every star is a line there are no voters. The other four say
//! nothing there: the brightest seeds of a frame without stars are hot pixels, or one satellite. It can be Defocused as well.
//!
//! The limits on the ring stars were set by inspecting real frames; they are not from a publication.
//!
//! # References
//!
//! - Bernstein, G. M., & Jarvis, M. (2002). Shapes and Shears, Stars and Smears: Optimal Measurements for Weak Lensing. *The
//!   Astronomical Journal*, 123, 583–618. (The complex ellipticity.)
//! - Kaiser, N., Squires, G., & Broadhurst, T. (1995). A Method for Weak Lensing Observations. *The Astrophysical Journal*, 449,
//!   460–475. (The mean ellipticity of the stars as the anisotropy of a field.)
//! - Tokovinin, A., & Heathcote, S. (2006). Donut: measuring optical aberrations from a single extrafocal image.
//!   *Publications of the Astronomical Society of the Pacific*, 118, 1165–1175. (A far-defocused star is the image of the
//!   pupil.)

/// Trailed: the frame eccentricity at least this. For a coherent elongation it is a trail 2.7 star widths long.
pub const TRAIL_ECC: f64 = 0.88;
/// Trailed: the modulus of the stars' mean ellipticity at least this. For stars all stretched alike it is
/// `(a² - b²) / (a² + b²)`; a trail of length L adds L² / 12 to one second moment, so 0.32 is a trail about 1.4 star widths
/// long.
pub const TRAIL_CHI: f64 = 0.32;
/// Trailed: the median minor-to-major axis ratio of the 200 brightest seeds at most this, one satellite's line set aside.
pub const TRAIL_TOP_AXIS: f64 = 0.47;
/// Trailed: more than this share of the light stands in one place beside every star
/// ([`super::FrameAggregates::second_image_light`]). A fainter second image makes no frame bad (Athenaeum's decision, #134).
pub const TRAIL_SECOND_IMAGE: f64 = 0.06;
/// Trailed: streaks cover more than this share of the field ([`super::streak`]). One satellite reads at most 15 / 64 = 0.23. It
/// is the default of starloom's bar for a grossly trailed frame, so a frame the stack drops for its trails carries the verdict.
pub const TRAIL_COVER: f64 = 0.30;
/// Defocused: at least this many of the tested stars are rings.
pub const DEFOCUS_MIN_RINGS: u32 = 5;
/// Defocused: the ring stars are at least this share of the frame's testable stars (a quarter; exactly a quarter fires).
pub const DEFOCUS_RING_SHARE: f64 = 0.25;
/// One frame's signals. `None` (or a non-finite value) is a missing signal.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct FrameSignals {
    /// The measurement gave the frame its figures.
    pub measured: bool,
    /// The modulus of the mean ellipticity ([`crate::star_measure::FrameAggregates::chi`]).
    pub chi: Option<f64>,
    /// The frame eccentricity.
    pub ecc: Option<f64>,
    /// The median axis ratio (fmin / fmaj) of the 200 brightest seeds' fits, one satellite's line set aside.
    pub top_axis: Option<f64>,
    /// The share of the field that streaks cover ([`super::PlaneMeasurement::streak_cover`]).
    pub streak_cover: Option<f64>,
    /// The share of the light in a second spot or a tail beside every star
    /// ([`super::FrameAggregates::second_image_light`]); `None` where there is none.
    pub second_image_light: Option<f64>,
    /// The bright stars tested for a ring shape (at most 30) and the rings among them
    /// ([`crate::star_measure::PlaneMeasurement::ring_tested`]). `None`: not counted; Defocused needs both.
    pub ring_tested: Option<u32>,
    pub rings: Option<u32>,
}

/// A frame's verdict.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Verdict {
    NotMeasured,
    Trailed,
    Defocused,
}

impl Verdict {
    /// `not-measured`, `trailed` or `defocused`.
    pub fn as_str(self) -> &'static str {
        match self {
            Verdict::NotMeasured => "not-measured",
            Verdict::Trailed => "trailed",
            Verdict::Defocused => "defocused",
        }
    }

    /// Whether the frame has no star figures to show: true for `NotMeasured` only. A trailed or defocused frame keeps its
    /// figures.
    pub fn withholds(self) -> bool {
        matches!(self, Verdict::NotMeasured)
    }

    /// Whether the frame should not be used: true for every verdict.
    pub fn makes_unusable(self) -> bool {
        matches!(self, Verdict::NotMeasured | Verdict::Trailed | Verdict::Defocused)
    }
}

/// Why a verdict was given: the limit that was passed.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Reason {
    /// Not measured: the measurement found fewer than ten voters.
    FewerThanTenVoters,
    /// Trailed: the frame eccentricity at least [`TRAIL_ECC`].
    Eccentricity,
    /// Trailed: the modulus of the mean ellipticity at least [`TRAIL_CHI`].
    Chi,
    /// Trailed: the brightest seeds' axis ratio at most [`TRAIL_TOP_AXIS`].
    TopAxis,
    /// Trailed: a second spot or a tail beside every star holds more than [`TRAIL_SECOND_IMAGE`] of the light.
    SecondImage,
    /// Trailed: streaks cover more than [`TRAIL_COVER`] of the field.
    StreakCover,
    /// Defocused: at least [`DEFOCUS_MIN_RINGS`] ring stars, and at least [`DEFOCUS_RING_SHARE`] of the testable stars.
    RingStars,
}

impl Reason {
    /// The reason's name in snake_case.
    pub fn as_str(self) -> &'static str {
        match self {
            Reason::FewerThanTenVoters => "fewer_than_ten_voters",
            Reason::Eccentricity => "eccentricity",
            Reason::Chi => "chi",
            Reason::TopAxis => "top_axis",
            Reason::SecondImage => "second_image",
            Reason::StreakCover => "streak_cover",
            Reason::RingStars => "ring_stars",
        }
    }
}

/// What the verdicts were read from: the frame's signals.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Evidence {
    pub signals: FrameSignals,
}

/// One frame's judgement: its verdicts, each with its reasons, in the order Not measured, Trailed, Defocused (empty = nothing wrong found), and
/// the evidence.
#[derive(Clone, Debug, PartialEq)]
pub struct Judgement {
    pub verdicts: Vec<(Verdict, Vec<Reason>)>,
    pub evidence: Evidence,
}

fn finite(x: Option<f64>) -> Option<f64> {
    x.filter(|v| v.is_finite())
}

/// The ring census says the frame's stars are rings: at least [`DEFOCUS_MIN_RINGS`] of them and at least [`DEFOCUS_RING_SHARE`] of the
/// testable stars (the owner's ruling 2026-10-08). Both counts must be there.
fn rings_fire(f: &FrameSignals) -> bool {
    match (f.rings, f.ring_tested) {
        (Some(ring), Some(tested)) => ring >= DEFOCUS_MIN_RINGS && f64::from(ring) >= DEFOCUS_RING_SHARE * f64::from(tested),
        _ => false,
    }
}

/// Judge one frame from its own signals alone.
pub fn judge(f: &FrameSignals) -> Judgement {
    let evidence = Evidence { signals: *f };
    let mut verdicts = Vec::new();
    if !f.measured {
        verdicts.push((Verdict::NotMeasured, vec![Reason::FewerThanTenVoters]));
    }
    // a frame that is not measured is judged by the streaks and the ring census alone
    let measured = |x: Option<f64>| finite(x).filter(|_| f.measured);
    let trailed: Vec<Reason> = [
        (measured(f.ecc).is_some_and(|e| e >= TRAIL_ECC), Reason::Eccentricity),
        (measured(f.chi).is_some_and(|c| c.abs() >= TRAIL_CHI), Reason::Chi),
        (measured(f.top_axis).is_some_and(|a| a <= TRAIL_TOP_AXIS), Reason::TopAxis),
        (measured(f.second_image_light).is_some_and(|s| s > TRAIL_SECOND_IMAGE), Reason::SecondImage),
        (finite(f.streak_cover).is_some_and(|c| c > TRAIL_COVER), Reason::StreakCover),
    ]
    .into_iter()
    .filter_map(|(fires, reason)| fires.then_some(reason))
    .collect();
    if !trailed.is_empty() {
        verdicts.push((Verdict::Trailed, trailed));
    }
    if rings_fire(f) {
        verdicts.push((Verdict::Defocused, vec![Reason::RingStars]));
    }
    Judgement { verdicts, evidence }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A round frame: low |<chi>|, a low eccentricity, round bright seeds.
    fn round() -> FrameSignals {
        FrameSignals { measured: true, chi: Some(0.05), ecc: Some(0.45), top_axis: Some(0.90), ..Default::default() }
    }

    fn trailed_reasons(f: &FrameSignals) -> Vec<Reason> {
        judge(f).verdicts.iter().find(|(v, _)| *v == Verdict::Trailed).map(|(_, r)| r.clone()).unwrap_or_default()
    }

    #[test]
    fn a_round_frame_has_no_verdict() {
        let j = judge(&round());
        assert!(j.verdicts.is_empty());
        assert_eq!(j.evidence.signals, round());
    }

    #[test]
    fn the_eccentricity_bar_fires_on_its_value_and_not_just_under() {
        let at = FrameSignals { ecc: Some(TRAIL_ECC), ..round() };
        assert_eq!(judge(&at).verdicts, vec![(Verdict::Trailed, vec![Reason::Eccentricity])]);
        let under = FrameSignals { ecc: Some(TRAIL_ECC - 1e-9), ..round() };
        assert!(judge(&under).verdicts.is_empty());
        assert_eq!(TRAIL_ECC, 0.88);
    }

    #[test]
    fn the_chi_bar_fires_on_its_value_and_not_just_under() {
        let at = FrameSignals { chi: Some(TRAIL_CHI), ..round() };
        assert_eq!(judge(&at).verdicts, vec![(Verdict::Trailed, vec![Reason::Chi])]);
        let under = FrameSignals { chi: Some(TRAIL_CHI - 1e-9), ..round() };
        assert!(judge(&under).verdicts.is_empty());
        // the modulus is read as it is: a negative value reads by its size
        let neg = FrameSignals { chi: Some(-TRAIL_CHI), ..round() };
        assert_eq!(trailed_reasons(&neg), vec![Reason::Chi]);
        assert_eq!(TRAIL_CHI, 0.32);
    }

    #[test]
    fn the_top_axis_bar_fires_on_its_value_and_not_just_over() {
        let at = FrameSignals { top_axis: Some(TRAIL_TOP_AXIS), ..round() };
        assert_eq!(judge(&at).verdicts, vec![(Verdict::Trailed, vec![Reason::TopAxis])]);
        let over = FrameSignals { top_axis: Some(TRAIL_TOP_AXIS + 1e-9), ..round() };
        assert!(judge(&over).verdicts.is_empty());
        assert_eq!(TRAIL_TOP_AXIS, 0.47);
    }

    #[test]
    fn every_bar_that_fires_is_a_reason_in_order() {
        let all = FrameSignals {
            chi: Some(0.5),
            ecc: Some(0.95),
            top_axis: Some(0.2),
            second_image_light: Some(0.5),
            streak_cover: Some(0.5),
            ..round()
        };
        let reasons = vec![Reason::Eccentricity, Reason::Chi, Reason::TopAxis, Reason::SecondImage, Reason::StreakCover];
        assert_eq!(judge(&all).verdicts, vec![(Verdict::Trailed, reasons)]);
        let two = FrameSignals { chi: Some(0.5), top_axis: Some(0.2), ..round() };
        assert_eq!(trailed_reasons(&two), vec![Reason::Chi, Reason::TopAxis]);
    }

    #[test]
    fn a_missing_or_non_finite_signal_never_fires() {
        let none = FrameSignals { measured: true, ..Default::default() };
        assert!(judge(&none).verdicts.is_empty());
        let nan = FrameSignals { measured: true, chi: Some(f64::NAN), ecc: Some(f64::INFINITY), top_axis: Some(f64::NAN), ..Default::default() };
        assert!(judge(&nan).verdicts.is_empty());
        // the other signals still judge: a missing chi does not hide an eccentricity
        let part = FrameSignals { chi: None, ecc: Some(0.9), top_axis: None, ..round() };
        assert_eq!(trailed_reasons(&part), vec![Reason::Eccentricity]);
    }

    #[test]
    fn a_frame_not_measured_is_trailed_by_its_streaks_alone() {
        let not_measured = (Verdict::NotMeasured, vec![Reason::FewerThanTenVoters]);
        let f = FrameSignals {
            measured: false,
            chi: Some(0.9),
            ecc: Some(0.95),
            top_axis: Some(0.2),
            second_image_light: Some(0.9),
            ..Default::default()
        };
        // no stars at all, only hot pixels or one satellite; and a frame whose cover was not stored
        for streak_cover in [None, Some(f64::NAN), Some(0.0), Some(15.0 / 64.0), Some(TRAIL_COVER)] {
            assert_eq!(judge(&FrameSignals { streak_cover, ..f }).verdicts, vec![not_measured.clone()]);
        }
        // every star is a line, so none votes
        let lines = FrameSignals { streak_cover: Some(0.9), ..f };
        assert_eq!(judge(&lines).verdicts, vec![not_measured, (Verdict::Trailed, vec![Reason::StreakCover])]);
    }

    #[test]
    fn streaks_over_the_field_are_a_trail_and_one_line_is_not() {
        let over = FrameSignals { streak_cover: Some(20.0 / 64.0), ..round() };
        assert_eq!(judge(&over).verdicts, vec![(Verdict::Trailed, vec![Reason::StreakCover])]);
        for cover in [15.0 / 64.0, TRAIL_COVER] {
            assert!(judge(&FrameSignals { streak_cover: Some(cover), ..round() }).verdicts.is_empty());
        }
        assert_eq!(TRAIL_COVER, 0.30);
    }

    #[test]
    fn a_second_image_over_six_per_cent_of_the_light_is_a_trail() {
        let over = FrameSignals { second_image_light: Some(TRAIL_SECOND_IMAGE + 1e-9), ..round() };
        assert_eq!(judge(&over).verdicts, vec![(Verdict::Trailed, vec![Reason::SecondImage])]);
        // a faint second image
        let at = FrameSignals { second_image_light: Some(TRAIL_SECOND_IMAGE), ..round() };
        assert!(judge(&at).verdicts.is_empty());
        assert_eq!(TRAIL_SECOND_IMAGE, 0.06);
    }

    #[test]
    fn a_round_frame_with_low_chi_and_high_top_axis_is_clear() {
        let f = FrameSignals { measured: true, chi: Some(0.02), ecc: Some(0.30), top_axis: Some(0.95), ..Default::default() };
        assert!(judge(&f).verdicts.is_empty());
    }

    #[test]
    fn a_ring_like_frame_is_clear() {
        // defocused ring stars: a high eccentricity of the fits' own, but no direction across the field and round bright seeds
        let f = FrameSignals { measured: true, chi: Some(0.04), ecc: Some(0.72), top_axis: Some(0.92), ..Default::default() };
        assert!(judge(&f).verdicts.is_empty());
    }

    #[test]
    fn a_frame_is_judged_on_its_own_signals_whatever_the_others_are() {
        // the same frame twice among a round and a trailed one reads the same
        let trailed = FrameSignals { chi: Some(0.4), ..round() };
        assert_eq!(judge(&trailed), judge(&trailed));
        assert_eq!(judge(&round()).verdicts, Vec::new());
    }

    #[test]
    fn only_not_measured_withholds() {
        assert!(Verdict::NotMeasured.withholds());
        assert!(!Verdict::Trailed.withholds() && !Verdict::Defocused.withholds());
    }

    #[test]
    fn every_verdict_makes_the_frame_unusable() {
        assert!(Verdict::NotMeasured.makes_unusable() && Verdict::Trailed.makes_unusable() && Verdict::Defocused.makes_unusable());
    }

    /// A frame whose `tested` testable stars hold `ring` rings, otherwise round.
    fn rings(ring: u32, tested: u32) -> FrameSignals {
        FrameSignals { ring_tested: Some(tested), rings: Some(ring), ..round() }
    }

    fn defocused(f: &FrameSignals) -> bool {
        judge(f).verdicts.iter().any(|(v, _)| *v == Verdict::Defocused)
    }

    #[test]
    fn the_ring_rule_needs_five_rings_and_a_quarter_of_the_ring_tested() {
        assert_eq!((DEFOCUS_MIN_RINGS, DEFOCUS_RING_SHARE), (5, 0.25));
        // the minimum: 4 of 4 are all rings but too few; 5 of 5 fire
        assert!(!defocused(&rings(4, 4)));
        assert!(defocused(&rings(5, 5)));
        // the fraction: exactly a quarter fires (5 of 20), just under does not (5 of 21)
        assert!(defocused(&rings(5, 20)));
        assert!(!defocused(&rings(5, 21)));
        assert!(defocused(&rings(6, 24)) && !defocused(&rings(6, 25)));
        // nothing testable, nothing counted
        assert!(!defocused(&rings(0, 0)));
        assert!(!defocused(&round()));
        assert_eq!(judge(&rings(5, 5)).verdicts, vec![(Verdict::Defocused, vec![Reason::RingStars])]);
    }

    #[test]
    fn a_missing_count_never_fires_the_ring_rule() {
        let none = FrameSignals { ring_tested: None, rings: None, ..round() };
        assert!(!defocused(&none));
        assert!(!defocused(&FrameSignals { ring_tested: Some(5), rings: None, ..round() }));
        assert!(!defocused(&FrameSignals { ring_tested: None, rings: Some(5), ..round() }));
    }

    #[test]
    fn a_not_measured_frame_with_rings_reads_both_verdicts_and_a_trailed_one_reads_trailed_then_defocused() {
        let f = FrameSignals { measured: false, rings: Some(8), ring_tested: Some(10), ..Default::default() };
        assert_eq!(
            judge(&f).verdicts,
            vec![(Verdict::NotMeasured, vec![Reason::FewerThanTenVoters]), (Verdict::Defocused, vec![Reason::RingStars])]
        );
        // a frame with no figures reads no Trailed off its voters
        let g = FrameSignals { chi: Some(0.9), ..f };
        assert_eq!(judge(&g).verdicts, judge(&f).verdicts);
        // the list order: Not measured, Trailed, Defocused
        let t = FrameSignals { chi: Some(0.5), ..rings(8, 10) };
        assert_eq!(
            judge(&t).verdicts,
            vec![(Verdict::Trailed, vec![Reason::Chi]), (Verdict::Defocused, vec![Reason::RingStars])]
        );
    }

    #[test]
    fn the_defocused_frame_keeps_its_figures_and_is_unusable() {
        assert!(!Verdict::Defocused.withholds());
        assert!(Verdict::Defocused.makes_unusable());
    }

    #[test]
    fn the_verdict_and_reason_names_are_stable() {
        let v = [Verdict::NotMeasured, Verdict::Trailed, Verdict::Defocused].map(Verdict::as_str);
        assert_eq!(v, ["not-measured", "trailed", "defocused"]);
        let r = [Reason::FewerThanTenVoters, Reason::Eccentricity, Reason::Chi, Reason::TopAxis, Reason::SecondImage, Reason::RingStars].map(Reason::as_str);
        assert_eq!(r, ["fewer_than_ten_voters", "eccentricity", "chi", "top_axis", "second_image", "ring_stars"]);
    }
}
