//! Frame verdicts with reasons (spec §5.9): a frame judged alone from its own signals, each verdict with the reasons that fired and the signals it
//! read. A pure function of one frame's signals: nothing here reads pixels or a catalog, and no rule compares a frame with other frames (the
//! night, its peers or the setup's history; owner, 2026-12-18, Athenaeum #34). The caller measures the signals.
//!
//! **The verdicts** ([`judge`]; Not measured, Trailed and Defocused are the only ones, listed in this order):
//! 1. **Not measured**: the measurement gave the frame no figures (fewer than ten voters, [`Reason::FewerThanTenVoters`]). Trailed is not read
//!    on such a frame (its signals are the voters'); Defocused is, because its evidence does not depend on the voters.
//! 2. **Trailed**, any of the three bars, each a fixed number on one signal of the frame (a missing or non-finite signal never fires; the reasons
//!    come in this order):
//!    - the frame eccentricity is at least [`TRAIL_ECC`] ([`Reason::Eccentricity`]): a trail 2.7 star widths long;
//!    - |<chi>| is at least [`TRAIL_CHI`] ([`Reason::Chi`]): the modulus of the mean complex ellipticity over the shape voters, read as it is
//!      (Bernstein and Jarvis 2002). A trail is one direction across the whole field, so it survives the mean, while a field's aberrations
//!      (coma, tilt, astigmatism turning with the field angle) and ring-shaped stars average out (Kaiser, Squires and Broadhurst 1995 read a
//!      field's anisotropy the same way). For a coherent elongation |<chi>| = (a² - b²) / (a² + b²), and a trail of length L adds L² / 12 to one
//!      second moment, so 0.32 is a trail about 1.4 star widths long;
//!    - the median axis ratio of the 200 brightest seeds' fits is at most [`TRAIL_TOP_AXIS`] ([`Reason::TopAxis`]): a trail longer than the fit
//!      window is fitted as fragments, so the eccentricity and |<chi>| underread, while the brightest seeds are the streaks themselves. A satellite is one
//!      object and counts once: when its line is why the median is low, the signal is read off that line (the module `signals`), so round
//!      stars crossed by one satellite do not fire. Two equally bright satellites still do.
//! 3. **Defocused**, ring-shaped stars (owner, 2026-12-18): at least [`DEFOCUS_MIN_RINGS`] of the frame's testable stars are rings, and those are at
//!    least [`DEFOCUS_RING_SHARE`] of them ([`Reason::RingStars`]). A star far out of focus is the image of the telescope's pupil: a filled
//!    annulus whose hole is the shadow of the central obstruction (Tokovinin and Heathcote 2006). The counts are the ring census of the Analysis
//!    measurement ([`crate::star_measure::PlaneMeasurement::rings`] of [`crate::star_measure::PlaneMeasurement::ring_tested`]; the test is the
//!    module `ring`'s): the brightest 30 testable stars by seed flux, each read from its own radial profile (a core mean under 0.9 of the ring's,
//!    at least 4 of 8 octants lit, a footprint filling 0.6 of its disc), a star with a clipped core or a hole too shallow for its noise not
//!    testable. A soft filled disc (a defocus short of the ring, or a telescope with no obstruction) is not caught: no fixed bar on the frame alone
//!    tells it from a soft sky, and the stacking weights such a frame down instead.
//!
//! [`Verdict::withholds`] decides whether a frame loses its figures (Not measured only: verdicts are labels, Athenaeum issue #29);
//! [`Verdict::makes_unusable`] decides the frame's verdict column.
//!
//! References:
//! - Bernstein G.M., Jarvis M. (2002), "Shapes and Shears, Stars and Smears: Optimal Measurements for Weak Lensing", AJ 123:583-618 (the complex
//!   ellipticity; a trail adds L^2/12 to one second moment, at one angle across the field; second moments add under convolution).
//! - Kaiser N., Squires G., Broadhurst T. (1995), "A Method for Weak Lensing Observations", ApJ 449:460-475 (a field's PSF anisotropy as the mean
//!   of the stars' complex ellipticities).
//! - Tokovinin A., Heathcote S. (2006), "Donut: measuring optical aberrations from a single extrafocal image", PASP 118:1165-1175 (a far-defocused
//!   star is the pupil's image, the obstruction's shadow at its centre).
//! - The census's thresholds and the 5 / quarter rule are Athenaeum's own and published nowhere: the thresholds were set on the catalog's frames
//!   (the reasons are on the constants of the module `ring`) and the rule is the owner's ruling of 2026-10-08.

/// Trailed: the frame eccentricity at least this (ruling R2: 0.88). For a coherent elongation it is |<chi>| 0.63, a trail 2.7 star widths long.
pub const TRAIL_ECC: f64 = 0.88;
/// Trailed: |<chi>| at least this: the modulus of the shape voters' mean complex ellipticity, read as it is. For a coherent elongation
/// |<chi>| = (a² - b²) / (a² + b²), and a trail of length L adds L² / 12 to one second moment, so 0.32 is a trail about 1.4 star widths long.
pub const TRAIL_CHI: f64 = 0.32;
/// Trailed: the median minor-to-major axis ratio of the 200 brightest seeds' fits at most this: the brightest seeds are streaks, and not
/// because of one satellite's line. It is also the bar a seed is long at when the signal looks for that line (the module `signals`).
pub const TRAIL_TOP_AXIS: f64 = 0.47;
/// Defocused: at least this many of the frame's testable stars are ring stars (the owner's 2026-10-08 ruling: 5).
pub const DEFOCUS_MIN_RINGS: u32 = 5;
/// Defocused: the ring stars are at least this share of the frame's testable stars (a quarter; exactly a quarter fires).
pub const DEFOCUS_RING_SHARE: f64 = 0.25;
/// The focus reference of a night's figure: the percentile (nearest rank) of the night figures of one setup, filter and binning. A figure
/// only, no note: there is no judgement of a night as soft.
pub const FOCUS_BEST_PERCENTILE: usize = 20;
/// [`focus_reference`] needs at least this many nights.
const MIN_NIGHTS: usize = 5;

/// One frame's signals. `None` (or a non-finite value) is a missing signal.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct FrameSignals {
    /// The measurement gave the frame its figures.
    pub measured: bool,
    /// |<chi>| over the shape voters.
    pub chi: Option<f64>,
    /// The frame eccentricity.
    pub ecc: Option<f64>,
    /// The median axis ratio (fmin / fmaj) of the 200 brightest seeds' fits, one satellite's line set aside.
    pub top_axis: Option<f64>,
    /// The ring census: the testable stars (at most 30) and the ring stars among them ([`crate::star_measure::PlaneMeasurement::ring_tested`]
    /// and `rings`). `None` = not counted; Defocused never fires without both.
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
    pub fn as_str(self) -> &'static str {
        match self {
            Verdict::NotMeasured => "not-measured",
            Verdict::Trailed => "trailed",
            Verdict::Defocused => "defocused",
        }
    }

    /// The verdict takes the frame's star figures away (FWHM, β, eccentricity, every voter figure): Not measured only, a frame with fewer than
    /// ten voters has none to show. Verdicts are labels (owner, 2026-12-19, Athenaeum issue #29): a Trailed or Defocused frame keeps its
    /// figures, and the user judges it by them.
    pub fn withholds(self) -> bool {
        matches!(self, Verdict::NotMeasured)
    }

    /// The verdict makes the frame unusable (its `frame_verdict`): every verdict does. A Defocused frame is unusable and keeps its figures.
    pub fn makes_unusable(self) -> bool {
        matches!(self, Verdict::NotMeasured | Verdict::Trailed | Verdict::Defocused)
    }
}

/// Why: which bars fired.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Reason {
    /// Not measured: the measurement found fewer than ten voters.
    FewerThanTenVoters,
    /// Trailed: the frame eccentricity at least [`TRAIL_ECC`].
    Eccentricity,
    /// Trailed: |<chi>| at least [`TRAIL_CHI`].
    Chi,
    /// Trailed: the brightest seeds' axis ratio at most [`TRAIL_TOP_AXIS`].
    TopAxis,
    /// Defocused: at least [`DEFOCUS_MIN_RINGS`] ring stars, and at least [`DEFOCUS_RING_SHARE`] of the testable stars.
    RingStars,
}

impl Reason {
    pub fn as_str(self) -> &'static str {
        match self {
            Reason::FewerThanTenVoters => "fewer_than_ten_voters",
            Reason::Eccentricity => "eccentricity",
            Reason::Chi => "chi",
            Reason::TopAxis => "top_axis",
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

/// The reference of a night's figure: the [`FOCUS_BEST_PERCENTILE`]th percentile of the night figures of one setup, filter and binning by
/// nearest rank (the value at rank ceil(p / 100 x n) of the sorted figures; integer arithmetic, so 20 % of 15 nights is exactly rank 3). `None`
/// under five nights; a value that is not a finite figure is no night. There is no judgement of a night as soft: the figure is shown
/// beside the reference and the user judges (owner, 2026-12-13).
pub fn focus_reference(night_figures: &[f64]) -> Option<f64> {
    let mut v: Vec<f64> = night_figures.iter().copied().filter(|x| x.is_finite()).collect();
    if v.len() < MIN_NIGHTS {
        return None;
    }
    v.sort_by(f64::total_cmp);
    let rank = (FOCUS_BEST_PERCENTILE * v.len()).div_ceil(100);
    Some(v[rank.max(1) - 1])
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
        // a frame with no figures: no Trailed (its signals are the voters'); the ring census does not depend on them
        verdicts.push((Verdict::NotMeasured, vec![Reason::FewerThanTenVoters]));
    } else {
        let mut trailed = Vec::new();
        if finite(f.ecc).is_some_and(|e| e >= TRAIL_ECC) {
            trailed.push(Reason::Eccentricity);
        }
        if finite(f.chi).is_some_and(|c| c.abs() >= TRAIL_CHI) {
            trailed.push(Reason::Chi);
        }
        if finite(f.top_axis).is_some_and(|a| a <= TRAIL_TOP_AXIS) {
            trailed.push(Reason::TopAxis);
        }
        if !trailed.is_empty() {
            verdicts.push((Verdict::Trailed, trailed));
        }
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
        let all = FrameSignals { chi: Some(0.5), ecc: Some(0.95), top_axis: Some(0.2), ..round() };
        assert_eq!(judge(&all).verdicts, vec![(Verdict::Trailed, vec![Reason::Eccentricity, Reason::Chi, Reason::TopAxis])]);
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
    fn a_frame_not_measured_reads_not_measured_only() {
        let f = FrameSignals { measured: false, chi: Some(0.9), ecc: Some(0.95), top_axis: Some(0.2), ..Default::default() };
        assert_eq!(judge(&f).verdicts, vec![(Verdict::NotMeasured, vec![Reason::FewerThanTenVoters])]);
        assert_eq!(judge(&FrameSignals::default()).verdicts, vec![(Verdict::NotMeasured, vec![Reason::FewerThanTenVoters])]);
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
        // a frame with no figures reads no Trailed whatever its signals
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
    fn the_focus_reference_is_the_20th_percentile_nearest_rank_and_none_under_five_nights() {
        assert_eq!(FOCUS_BEST_PERCENTILE, 20);
        assert_eq!(focus_reference(&[]), None);
        assert_eq!(focus_reference(&[2.0, 1.0, 3.0, 4.0]), None);
        // five nights: rank ceil(0.2 x 5) = 1, the smallest
        assert_eq!(focus_reference(&[5.0, 3.0, 4.0, 2.0, 6.0]), Some(2.0));
        // six nights: rank ceil(1.2) = 2; ten: 2; eleven: ceil(2.2) = 3; fifteen: exactly 3 (no float rounding up to 4)
        assert_eq!(focus_reference(&[6.0, 5.0, 4.0, 3.0, 2.0, 1.0]), Some(2.0));
        let ten: Vec<f64> = (1..=10).rev().map(f64::from).collect();
        assert_eq!(focus_reference(&ten), Some(2.0));
        let eleven: Vec<f64> = (1..=11).map(f64::from).collect();
        assert_eq!(focus_reference(&eleven), Some(3.0));
        let fifteen: Vec<f64> = (1..=15).map(f64::from).collect();
        assert_eq!(focus_reference(&fifteen), Some(3.0));
        // a value that is not a figure is no night: four finite figures and a NaN stay under five
        assert_eq!(focus_reference(&[1.0, 2.0, 3.0, 4.0, f64::NAN]), None);
    }

    #[test]
    fn the_verdict_and_reason_names_are_stable() {
        let v = [Verdict::NotMeasured, Verdict::Trailed, Verdict::Defocused].map(Verdict::as_str);
        assert_eq!(v, ["not-measured", "trailed", "defocused"]);
        let r = [Reason::FewerThanTenVoters, Reason::Eccentricity, Reason::Chi, Reason::TopAxis, Reason::RingStars].map(Reason::as_str);
        assert_eq!(r, ["fewer_than_ten_voters", "eccentricity", "chi", "top_axis", "ring_stars"]);
    }
}
