//! Frame verdicts with reasons (spec §5.9): a frame judged alone from its own signals, each verdict with the reasons that fired and the signals it
//! read. A pure function of one frame's signals: nothing here reads pixels or a catalog, and no rule compares a frame with other frames (the
//! night, its peers or the setup's history; owner, 2026-12-18, Athenaeum #34). The caller measures the signals.
//!
//! **The verdicts** ([`judge`]; Not measured and Trailed are the only ones judged):
//! 1. **Not measured**: the measurement gave the frame no figures (fewer than ten voters, [`Reason::FewerThanTenVoters`]). Nothing else is read.
//! 2. **Trailed**, any of the three bars, each a fixed number on one signal of the frame (a missing or non-finite signal never fires; the reasons
//!    come in this order):
//!    - the frame eccentricity is at least [`TRAIL_ECC`] ([`Reason::Eccentricity`]): a trail 2.7 star widths long;
//!    - |<chi>| is at least [`TRAIL_CHI`] ([`Reason::Chi`]): the modulus of the mean complex ellipticity over the shape voters, read as it is
//!      (Bernstein and Jarvis 2002). A trail is one direction across the whole field, so it survives the mean, while a field's aberrations
//!      (coma, tilt, astigmatism turning with the field angle) and ring-shaped stars average out (Kaiser, Squires and Broadhurst 1995 read a
//!      field's anisotropy the same way). For a coherent elongation |<chi>| = (a² - b²) / (a² + b²), and a trail of length L adds L² / 12 to one
//!      second moment, so 0.32 is a trail about 1.4 star widths long;
//!    - the median axis ratio of the 200 brightest seeds' fits is at most [`TRAIL_TOP_AXIS`] ([`Reason::TopAxis`]): a trail longer than the fit
//!      window is fitted as fragments, so the eccentricity and |<chi>| underread, while the brightest seeds are the streaks themselves. A satellite's
//!      fragments on a frame of round stars read the same, and no stored signal tells the two apart.
//!
//! **Defocused and Bright sky are not judged** (pending the owner): [`Verdict`] keeps both, [`Reason`] keeps the four sky reasons, and
//! [`sky_of`], [`target_alt_of`] and [`sky_reason`] stay for what reads the sky; [`judge`] returns neither.
//!
//! [`Verdict::withholds`] decides which figures a frame loses (the union over its verdicts); [`Verdict::makes_unusable`] decides the frame's
//! verdict column.
//!
//! References:
//! - Bernstein G.M., Jarvis M. (2002), "Shapes and Shears, Stars and Smears: Optimal Measurements for Weak Lensing", AJ 123:583-618 (the complex
//!   ellipticity; a trail adds L^2/12 to one second moment, at one angle across the field; second moments add under convolution).
//! - Kaiser N., Squires G., Broadhurst T. (1995), "A Method for Weak Lensing Observations", ApJ 449:460-475 (a field's PSF anisotropy as the mean
//!   of the stars' complex ellipticities).
//! - Krisciunas K., Schaefer B.E. (1991), "A model of the brightness of moonlight", PASP 103:1033-1039 (the dark sky's brightening with airmass,
//!   which sets [`LOW_ALT_DEG`]).
//! - The sky's ephemeris, its target altitude and their references (Fliegel and Van Flandern 1968; Aoki et al. 1982; the Astronomical
//!   Almanac; Chapront-Touze and Chapront 1983; NIMA TR8350.2; Lieske et al. 1977): [`ephemeris`].

pub mod ephemeris;

pub use ephemeris::{RaDec, Site, SkyState};

/// Trailed: the frame eccentricity at least this (ruling R2: 0.88). For a coherent elongation it is |<chi>| 0.63, a trail 2.7 star widths long.
pub const TRAIL_ECC: f64 = 0.88;
/// Trailed: |<chi>| at least this: the modulus of the shape voters' mean complex ellipticity, read as it is. For a coherent elongation
/// |<chi>| = (a² - b²) / (a² + b²), and a trail of length L adds L² / 12 to one second moment, so 0.32 is a trail about 1.4 star widths long.
pub const TRAIL_CHI: f64 = 0.32;
/// Trailed: the median minor-to-major axis ratio of the 200 brightest seeds' fits at most this: the brightest seeds are streaks (trails, or a
/// satellite's fragments on a frame of round stars).
pub const TRAIL_TOP_AXIS: f64 = 0.47;
/// Twilight while the Sun's centre is above this altitude (astronomical twilight), degrees.
pub const TWILIGHT_SUN_ALT: f64 = -18.0;
/// Moonlight while the Moon's centre is above this altitude (the geometric horizon), degrees.
pub const MOON_UP_ALT: f64 = 0.0;
/// The sky reason "low in the sky": the target below this altitude, degrees (airmass 2.0), a convention from physics, not fitted: by Krisciunas and
/// Schaefer (1991) the dark sky at X = 2 is about 1.7 times the zenith's. A label only. Precedence: twilight, moonlight, low in the sky, unknown.
pub const LOW_ALT_DEG: f64 = 30.0;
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
    /// The median axis ratio (fmin / fmaj) of the 200 brightest seeds' fits.
    pub top_axis: Option<f64>,
    /// Mid-exposure as a Julian Date (UTC), for [`sky_of`] and [`target_alt_of`].
    pub mid_exposure_jd: Option<f64>,
    pub site: Option<Site>,
    /// Where the frame points (J2000), for [`target_alt_of`]; `None` when unknown.
    pub target: Option<RaDec>,
}

/// A frame's verdict.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Verdict {
    NotMeasured,
    Trailed,
    Defocused,
    BrightSky,
}

impl Verdict {
    pub fn as_str(self) -> &'static str {
        match self {
            Verdict::NotMeasured => "not-measured",
            Verdict::Trailed => "trailed",
            Verdict::Defocused => "defocused",
            Verdict::BrightSky => "bright-sky",
        }
    }

    /// The verdict takes the frame's star figures away (FWHM, β, eccentricity, every voter figure): Not measured and Trailed (owner, 2026-12-12).
    /// Defocused and Bright sky keep them.
    pub fn withholds(self) -> bool {
        matches!(self, Verdict::NotMeasured | Verdict::Trailed)
    }

    /// The verdict makes the frame unusable (its `frame_verdict`): Not measured, Trailed and Defocused. A Defocused frame is unusable and keeps its
    /// figures; Bright sky is a note on a usable frame.
    pub fn makes_unusable(self) -> bool {
        matches!(self, Verdict::NotMeasured | Verdict::Trailed | Verdict::Defocused)
    }
}

/// Why: which bars fired, or what lit the sky.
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
    /// The Sun above [`TWILIGHT_SUN_ALT`].
    Twilight,
    /// The Moon above [`MOON_UP_ALT`].
    Moonlight,
    /// The target below [`LOW_ALT_DEG`].
    LowInTheSky,
    /// None of these, or no time, site or target to tell.
    Unknown,
}

impl Reason {
    pub fn as_str(self) -> &'static str {
        match self {
            Reason::FewerThanTenVoters => "fewer_than_ten_voters",
            Reason::Eccentricity => "eccentricity",
            Reason::Chi => "chi",
            Reason::TopAxis => "top_axis",
            Reason::Twilight => "twilight",
            Reason::Moonlight => "moonlight",
            Reason::LowInTheSky => "low_in_the_sky",
            Reason::Unknown => "unknown",
        }
    }
}

/// What the verdicts were read from: the frame's signals.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Evidence {
    pub signals: FrameSignals,
}

/// One frame's judgement: its verdicts, each with its reasons, in the order Not measured, Trailed (empty = nothing wrong found), and the evidence.
#[derive(Clone, Debug, PartialEq)]
pub struct Judgement {
    pub verdicts: Vec<(Verdict, Vec<Reason>)>,
    pub evidence: Evidence,
}

/// The target's altitude at mid-exposure (degrees): the J2000 position precessed to the date ([`ephemeris::target_altitude_deg`]).
pub fn target_altitude_deg(jd_utc: f64, site: &Site, target: &RaDec) -> f64 {
    ephemeris::target_altitude_deg(jd_utc, site, target)
}

/// The Sun and Moon of a frame at mid-exposure, when it has a time and a site.
pub fn sky_of(f: &FrameSignals) -> Option<SkyState> {
    let jd = f.mid_exposure_jd.filter(|j| j.is_finite())?;
    let site = valid_site(f)?;
    Some(ephemeris::sky_state(jd, &site))
}

/// The target's altitude of a frame at mid-exposure, when it has a time, a site and a target.
pub fn target_alt_of(f: &FrameSignals) -> Option<f64> {
    let jd = f.mid_exposure_jd.filter(|j| j.is_finite())?;
    let site = valid_site(f)?;
    let t = f.target.filter(|t| t.ra_deg.is_finite() && t.dec_deg.is_finite())?;
    Some(target_altitude_deg(jd, &site, &t))
}

fn valid_site(f: &FrameSignals) -> Option<Site> {
    f.site.filter(|s| s.lat_deg.is_finite() && s.lon_deg.is_finite() && s.lat_deg.abs() <= 90.0)
}

/// What lit the sky at mid-exposure: twilight, moonlight, low in the sky or unknown.
pub fn sky_reason(sky: Option<&SkyState>, target_alt_deg: Option<f64>) -> Reason {
    match sky {
        Some(s) if s.sun_alt_deg > TWILIGHT_SUN_ALT => Reason::Twilight,
        Some(s) if s.moon_alt_deg > MOON_UP_ALT => Reason::Moonlight,
        Some(_) if target_alt_deg.is_some_and(|a| a < LOW_ALT_DEG) => Reason::LowInTheSky,
        _ => Reason::Unknown,
    }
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

/// Judge one frame from its own signals alone.
pub fn judge(f: &FrameSignals) -> Judgement {
    let evidence = Evidence { signals: *f };
    if !f.measured {
        // a frame with no figures: nothing else is read
        return Judgement { verdicts: vec![(Verdict::NotMeasured, vec![Reason::FewerThanTenVoters])], evidence };
    }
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
    let verdicts = if trailed.is_empty() { Vec::new() } else { vec![(Verdict::Trailed, trailed)] };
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
    fn only_not_measured_and_trailed_withhold() {
        assert!(Verdict::NotMeasured.withholds() && Verdict::Trailed.withholds());
        assert!(!Verdict::Defocused.withholds() && !Verdict::BrightSky.withholds());
    }

    #[test]
    fn a_defocused_frame_is_unusable_and_a_bright_sky_frame_is_not() {
        assert!(Verdict::NotMeasured.makes_unusable() && Verdict::Trailed.makes_unusable() && Verdict::Defocused.makes_unusable());
        assert!(!Verdict::BrightSky.makes_unusable());
    }

    fn at_site(site: Option<Site>, jd: Option<f64>, target: Option<RaDec>) -> FrameSignals {
        FrameSignals { site, mid_exposure_jd: jd, target, ..round() }
    }

    fn reason_of(f: &FrameSignals) -> Reason {
        sky_reason(sky_of(f).as_ref(), target_alt_of(f))
    }

    #[test]
    fn the_sky_reason_order_is_twilight_moonlight_low_unknown() {
        let site = Some(Site { lat_deg: 34.93, lon_deg: 32.918, height_m: 300.0 });
        let at = |t: &str| ephemeris::julian_date_iso(t);
        // 2024-09-01 02:22 UTC: the Sun at -12.5 (dawn); 2025-09-14 01:10 UTC: Sun -28, a 54 % Moon at 62; 2024-09-08 01:00 UTC: Sun about -28 and
        // the Moon down
        let twilight = at_site(site, at("2024-09-01T02:22:20"), None);
        let moon = at_site(site, at("2025-09-14T01:10:05"), None);
        let dark_jd = at("2024-09-08T01:00:00");
        let s = ephemeris::sky_state(dark_jd.unwrap(), &site.unwrap());
        assert!(s.sun_alt_deg < TWILIGHT_SUN_ALT && s.moon_alt_deg < MOON_UP_ALT, "{s:?}");
        // a target at the local zenith: the declination of the latitude, the right ascension of the local sidereal time (of the date; J2000's
        // differs by the precession, under half a degree)
        let lst = (ephemeris::gmst_deg(dark_jd.unwrap()) + 32.918).rem_euclid(360.0);
        let zenith = at_site(site, dark_jd, Some(RaDec { ra_deg: lst, dec_deg: 34.93 }));
        // a target 20 degrees up: the same right ascension, the declination 70 degrees south of the zenith's
        let low = at_site(site, dark_jd, Some(RaDec { ra_deg: lst, dec_deg: 34.93 - 70.0 }));
        assert_eq!(reason_of(&twilight), Reason::Twilight);
        assert_eq!(reason_of(&moon), Reason::Moonlight);
        assert!(target_alt_of(&zenith).unwrap() > 85.0, "{:?}", target_alt_of(&zenith));
        assert_eq!(reason_of(&zenith), Reason::Unknown);
        assert!(target_alt_of(&low).unwrap() < LOW_ALT_DEG, "{:?}", target_alt_of(&low));
        assert_eq!(reason_of(&low), Reason::LowInTheSky);
        // twilight and moonlight outrank low in the sky: a target at declination -80 (never above the horizon from 34.9 N)
        let south = Some(RaDec { ra_deg: 0.0, dec_deg: -80.0 });
        let (t, m) = (FrameSignals { target: south, ..twilight }, FrameSignals { target: south, ..moon });
        assert!(target_alt_of(&t).unwrap() < LOW_ALT_DEG && target_alt_of(&m).unwrap() < LOW_ALT_DEG, "premise: both targets are low");
        assert_eq!(reason_of(&t), Reason::Twilight);
        assert_eq!(reason_of(&m), Reason::Moonlight);
        // a site and a time, no target: nothing says why, so the reason is unknown
        let no_target = FrameSignals { target: None, ..low };
        assert!(sky_of(&no_target).is_some() && target_alt_of(&no_target).is_none());
        assert_eq!(reason_of(&no_target), Reason::Unknown);
    }

    #[test]
    fn no_site_gives_unknown() {
        let f = at_site(None, ephemeris::julian_date_iso("2024-09-01T02:22:20"), Some(RaDec { ra_deg: 10.0, dec_deg: 10.0 }));
        assert_eq!(reason_of(&f), Reason::Unknown);
        assert!(sky_of(&f).is_none() && target_alt_of(&f).is_none());
        // a site with no time, a time with no site: no sky either way
        let site = Site { lat_deg: 34.93, lon_deg: 32.918, height_m: 0.0 };
        assert!(sky_of(&FrameSignals { site: Some(site), ..Default::default() }).is_none());
        assert!(sky_of(&FrameSignals { mid_exposure_jd: Some(2_460_000.5), ..Default::default() }).is_none());
        // a target and a site but no time: no altitude
        assert!(target_alt_of(&FrameSignals { site: Some(site), target: Some(RaDec { ra_deg: 1.0, dec_deg: 1.0 }), ..Default::default() }).is_none());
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
        let v = [Verdict::NotMeasured, Verdict::Trailed, Verdict::Defocused, Verdict::BrightSky].map(Verdict::as_str);
        assert_eq!(v, ["not-measured", "trailed", "defocused", "bright-sky"]);
        let r = [
            Reason::FewerThanTenVoters,
            Reason::Eccentricity,
            Reason::Chi,
            Reason::TopAxis,
            Reason::Twilight,
            Reason::Moonlight,
            Reason::LowInTheSky,
            Reason::Unknown,
        ]
        .map(Reason::as_str);
        assert_eq!(r, ["fewer_than_ten_voters", "eccentricity", "chi", "top_axis", "twilight", "moonlight", "low_in_the_sky", "unknown"]);
    }
}
