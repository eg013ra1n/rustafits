//! Bad-frame verdicts with reasons (spec §5.9): a frame judged against its peers from a handful of per-frame signals, each verdict with the
//! reasons that fired and the evidence. A pure function of signals: nothing here reads pixels or a catalog; the caller measures the signals,
//! finds the peers and says when and where each frame was taken and where it pointed.
//!
//! **Two peer sets.** The own-night peers (the frame set, the setup, the filter and the exposure, on the frame's own night) are read by chi-z,
//! Defocused and Bright sky; the shape peers (the frame set's frames on that setup over all its nights, the own night's frames among them) are
//! read by the relative Trailed rule. Statistics are over the group's measured frames that carry the signal, the frame itself included, and a group
//! with fewer than [`MIN_GROUP`] such frames does not run the rule that reads the signal, for the own-night and the shape peers alike.
//!
//! **The verdicts** (several may stand; their order in the list is Not measured, Trailed, Defocused, Bright sky):
//! 1. **Not measured**: the measurement gave the frame no figures (fewer than ten voters). Nothing else is read.
//! 2. **Trailed**, any of:
//!    - the eccentricity is at least [`TRAIL_ECC`] ([`Reason::Eccentricity`]);
//!    - with [`MIN_GROUP`] own-night frames carrying |<chi>| (the modulus of the mean complex ellipticity over the shape voters, Bernstein and
//!      Jarvis 2002), its robust z among them is at least [`TRAIL_CHI_Z`] ([`Reason::ChiZ`]); with fewer, the lone rules stand in its place: an
//!      eccentricity at least [`TRAIL_ECC`] ([`Reason::LoneEccentricity`], which then replaces `Eccentricity`) or an axis ratio of the
//!      200 brightest seeds at most [`LONE_TRAIL_AXIS`] ([`Reason::LoneAxis`]);
//!    - with [`MIN_GROUP`] shape peers carrying an eccentricity, the frame's eccentricity less their median is at least [`RELATIVE_ECC`] and,
//!      with [`MIN_GROUP`] shape peers carrying a smear and a major axis as well (the shape voters' medians of each star's paired axes, before the
//!      pixel's box: `shape::figure`), its smear (in sensor pixels) less the peers' median smear, over the peers' median major-axis FWHM, is at
//!      least [`RELATIVE_ECC`] too, or the axis ratio of the 200 brightest seeds is at most [`LONE_TRAIL_AXIS`] ([`Reason::MoreOvalThanPeers`]; no
//!      absolute floor; a trail longer than the fit window is fitted as a fragment whose axes do not hold its length, so its smear underreads,
//!      and an axis ratio at the lone-frame trail bar says the brightest seeds are streaks (trails, or a satellite's fragments on a frame of round
//!      stars); it waives only the smear's bar, so the eccentricity excess still decides; a round-star frame sharper than its peers can show that
//!      excess, and with a satellite's streaks among its brightest seeds it then fires as before issue #28, the one place the size dependence
//!      survives: no stored signal tells the two kinds of streak apart (Codex r8, Fable's judge ruling; owed Athenaeum #33)). Eccentricity is
//!      scale-free (e = s / a, s the smear, a the
//!      major axis), so the same smear reads a higher e on a smaller star and the sharpest round frames of a night would read "more oval" only for
//!      their size; the second condition asks for more smear. The smear and the major axis of a frame come from the same stars as its eccentricity
//!      and, star by star, from one star's two axes, so equal physical smear reads equal whatever the mix of star sizes in a frame. A frame with no
//!      smear or major axis, or a group without the medians, does not fire this rule; no FWHM stands in for them. The smear has the eccentricity
//!      debias's noise floor (`shape`, "The noise floor"): peers whose shape voters mostly sit under it read smear 0, and a sharper frame with
//!      the same smear can then fire; no measured group sits there (lowest peers' smear over major axis 0.30), and no guard is applied.
//! 3. **Defocused**, on a normal sky only (the background ratio is known and under [`BRIGHT_SKY`]): with [`MIN_GROUP`] own-night frames carrying a
//!    FWHM and as many a star count, the FWHM is at least [`DEFOCUS_FWHM`] times and the star count at most [`DEFOCUS_STARS`] times their medians
//!    ([`Reason::SofterThanNight`]). A missing background ratio blocks it.
//! 4. **Bright sky**: with [`MIN_GROUP`] own-night frames carrying a background, the background over their median is at least [`BRIGHT_SKY`]. Its
//!    reason is the sky at mid-exposure: twilight (the Sun above [`TWILIGHT_SUN_ALT`]), else moonlight (the Moon above [`MOON_UP_ALT`]), else low in
//!    the sky (the target below [`LOW_ALT_DEG`]; a label only, it fires nothing), else unknown (also with no time, site or target).
//!
//! [`Verdict::withholds`] decides which figures a frame loses (the union over its verdicts); [`Verdict::makes_unusable`] decides the frame's
//! verdict column. A Defocused frame is unusable and keeps its figures; a Bright sky frame is usable and keeps them (owner, 2026-12-12).
//!
//! The robust z is (x - median) / max([`MAD_SIGMA`] x MAD, [`MAD_FLOOR`]); the floor keeps a group of near-identical frames from turning a 0.001
//! difference into a verdict. The median of an even count is the mean of the two middle values.
//!
//! References:
//! - Bernstein G.M., Jarvis M. (2002), "Shapes and Shears, Stars and Smears: Optimal Measurements for Weak Lensing", AJ 123:583-618 (the complex
//!   ellipticity; a trail adds L^2/12 to one second moment, at one angle across the field; second moments add under convolution, so the smear
//!   s = sqrt(a^2 - b^2) of the relative rule, from a trail's L^2/12, does not depend on the seeing).
//! - Hirata C., Seljak U. (2003), "Shear calibration biases in weak-lensing surveys", MNRAS 343:459-480 (a fixed anisotropic kernel's
//!   ellipticity is diluted by the size of what it convolves: the same smear reads a smaller ellipticity on a larger star).
//! - Rousseeuw P.J., Croux C. (1993), "Alternatives to the Median Absolute Deviation", JASA 88:1273-1283 (the MAD and its consistency factor 1.4826).
//! - Iglewicz B., Hoaglin D.C. (1993), "How to Detect and Handle Outliers", ASQC Quality Press (the robust z on the median and the MAD).
//! - Krisciunas K., Schaefer B.E. (1991), "A model of the brightness of moonlight", PASP 103:1033-1039 (the dark sky's brightening with airmass,
//!   which sets [`LOW_ALT_DEG`]).
//! - The reason's ephemeris, its target altitude and their references (Fliegel and Van Flandern 1968; Aoki et al. 1982; the Astronomical
//!   Almanac; Chapront-Touze and Chapront 1983; NIMA TR8350.2; Lieske et al. 1977): [`ephemeris`].

pub mod ephemeris;

pub use ephemeris::{RaDec, Site, SkyState};

/// A group is at least this many measured frames carrying the rule's signal; a smaller one does not run that rule (Trailed takes the lone-frame
/// rules in chi-z's place).
pub const MIN_GROUP: usize = 5;
/// The MAD's consistency factor for a normal distribution.
pub const MAD_SIGMA: f64 = 1.4826;
/// The floor of the robust z's scale, in |<chi>| units.
pub const MAD_FLOOR: f64 = 0.01;
/// Trailed: the robust z of |<chi>| against the own-night peers (ruling R2 on V1b; the owner's V1c labels).
pub const TRAIL_CHI_Z: f64 = 5.6;
/// Trailed: the frame eccentricity, in a group and alone (ruling R2: 0.88; the bar alone catches whole-night trails no peer rule sees).
pub const TRAIL_ECC: f64 = 0.88;
/// Trailed, a frame more oval than its all-nights peers: its eccentricity less their median at least this (controller, 2026-12-12, V1c). No
/// absolute floor (controller, 2026-12-12, V2: `port/v2/scan-chi.tsv`, `labels-score.txt`; below eccentricity 0.6 it fires on three frames the owner
/// calls normal, but owner-trailed entry 42 reads 0.596, so a floor would be fitted on two or three points; a watch item for the owner's smoke).
/// The same bar, read a second time (issue #28): the frame's smear in sensor pixels less the peers' median smear, over the peers' median major-axis
/// FWHM, must also be at least this. Since e = s / a, that is the eccentricity excess the frame's smear shows on the peers' typical star, so a
/// frame is not "more oval" only because its stars are smaller (the sharpest round frames of a night); no new fitted number. The smear's
/// bar is waived when the brightest seeds' axis ratio is at most [`LONE_TRAIL_AXIS`]: a trail longer than the fit window is fitted as a fragment
/// whose axes do not hold its length, so the smear underreads (issue #28). The comparison itself is still required: a frame without the smear
/// figures, or with no peers carrying them, does not fire (Codex r7).
pub const RELATIVE_ECC: f64 = 0.10;
/// Trailed, with too few own-night frames for chi-z: the median minor-to-major axis ratio of the 200 brightest seeds' fits at most this.
/// In a group the same ratio at most this also stands in for the smear's bar in the relative rule ([`RELATIVE_ECC`]): a low ratio says the brightest
/// seeds are streaks (trails, or a satellite's fragments on a round-star frame), so it fires only with the eccentricity excess (issue #28); no new number.
/// A round-star frame sharper than its peers can carry that excess, and with a satellite among its brightest seeds it fires as before #28 (Codex r8,
/// kept by Fable's judge ruling: the guard's fires are a subset of the old rule's; owed Athenaeum #33).
pub const LONE_TRAIL_AXIS: f64 = 0.47;
/// Defocused: FWHM at least this times the own-night median ...
pub const DEFOCUS_FWHM: f64 = 1.34;
/// ... and the star count at most this times the own-night median.
pub const DEFOCUS_STARS: f64 = 0.70;
/// Bright sky: the background at least this times the own-night median. The number of record is 1.20 (controller, 2026-12-12, V2; the files
/// `port/v2/scan-bright.tsv` and `v2-numbers.txt`), not the rule's 1.15: the catches are flat at 30 and 33 from 1.15 to 1.20 with the same label
/// fires (12 normal; 3, 28 and 49 another defect), so the 142 extra fires at 1.15 (630 against 488) have no label behind them, and a tie goes to
/// fewer fires.
pub const BRIGHT_SKY: f64 = 1.20;
/// Twilight while the Sun's centre is above this altitude (astronomical twilight), degrees.
pub const TWILIGHT_SUN_ALT: f64 = -18.0;
/// Moonlight while the Moon's centre is above this altitude (the geometric horizon), degrees.
pub const MOON_UP_ALT: f64 = 0.0;
/// Bright sky's "low in the sky" reason: the target below this altitude, degrees (airmass 2.0). A convention from physics, not fitted (controller,
/// 2026-12-12, V2; `port/v2/scan-lowalt.tsv`): by Krisciunas and Schaefer (1991) the dark sky at X = 2 is about 1.7 times the zenith's, past the bar.
/// On the data: Slot 0 2024-05-06's 10 fires (20.1 to 27.8 degrees) read low in the sky and its quiet frames start at 28.6; M 45 2023-10-20's 15 fires
/// (47.7 to 54.5 degrees, quiet frames at the same altitudes) stay unknown. A label only: it fires nothing. Precedence: twilight, moonlight, low in the
/// sky, unknown.
pub const LOW_ALT_DEG: f64 = 30.0;
/// The focus reference of a night's figure: the percentile (nearest rank) of the night figures of one setup, filter and binning (controller,
/// 2026-12-12, V2; owner, 2026-12-13: a figure only, no note). There is no margin and no judgement of a night as soft.
pub const FOCUS_BEST_PERCENTILE: usize = 20;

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
    /// The frame FWHM (the effective one, the geometric mean of the axes after the pixel's box; any unit, the same across the group). The
    /// Defocused rule reads it as it is.
    pub fwhm: Option<f64>,
    /// The frame's smear s = a e in image pixels: the median over the shape voters of each star's own smear, from its paired axes before the pixel's
    /// box (the shape voters' pre-pixel geometric FWHM and debiased eccentricity, `shape::figure`). The relative Trailed rule reads it in sensor
    /// pixels, as `smear` x `binning`. Never filled from `fwhm` or any other FWHM: the stars that give the smear are the ones that give `ecc`.
    pub smear: Option<f64>,
    /// The frame's major-axis FWHM a in image pixels: the median over the same shape voters of each star's major axis, paired with `smear`; read in
    /// sensor pixels as `major` x `binning`.
    pub major: Option<f64>,
    /// The frame's binning factor (`None`, non-finite or not positive reads as 1): scales `smear` and `major` to sensor pixels for the relative Trailed
    /// rule, so frames of one setup at different binnings compare their smear in one unit.
    pub binning: Option<f64>,
    /// The star count (the detection's point-like seeds).
    pub stars: Option<f64>,
    /// The sky background: the measurement's own sky median (the green plane for an OSC frame; any unit, the same across the group).
    pub background: Option<f64>,
    /// Mid-exposure as a Julian Date (UTC).
    pub mid_exposure_jd: Option<f64>,
    pub site: Option<Site>,
    /// Where the frame points (J2000), for the "low in the sky" reason; `None` when unknown.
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

/// Why: which tests fired, or what lit the sky.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Reason {
    /// Not measured: the measurement found fewer than ten voters.
    FewerThanTenVoters,
    /// Trailed: the frame eccentricity at least [`TRAIL_ECC`].
    Eccentricity,
    /// Trailed: |<chi>|'s robust z among the own-night peers at least [`TRAIL_CHI_Z`].
    ChiZ,
    /// Trailed: the eccentricity at least [`RELATIVE_ECC`] over the all-nights peers' median, and the smear (sensor pixels) over the peers' median
    /// smear at least [`RELATIVE_ECC`] of the peers' median major-axis FWHM.
    MoreOvalThanPeers,
    /// Trailed, too few own-night frames for chi-z: the eccentricity at least [`TRAIL_ECC`].
    LoneEccentricity,
    /// Trailed, too few own-night frames for chi-z: the brightest seeds' axis ratio at most [`LONE_TRAIL_AXIS`].
    LoneAxis,
    /// Defocused: wider and fewer than the own night.
    SofterThanNight,
    /// Bright sky: the Sun above [`TWILIGHT_SUN_ALT`].
    Twilight,
    /// Bright sky: the Moon above [`MOON_UP_ALT`].
    Moonlight,
    /// Bright sky: the target below [`LOW_ALT_DEG`].
    LowInTheSky,
    /// Bright sky with none of these, or no time, site or target to tell.
    Unknown,
}

impl Reason {
    pub fn as_str(self) -> &'static str {
        match self {
            Reason::FewerThanTenVoters => "fewer_than_ten_voters",
            Reason::Eccentricity => "eccentricity",
            Reason::ChiZ => "chi_z",
            Reason::MoreOvalThanPeers => "more_oval_than_peers",
            Reason::LoneEccentricity => "lone_eccentricity",
            Reason::LoneAxis => "lone_axis",
            Reason::SofterThanNight => "softer_than_night",
            Reason::Twilight => "twilight",
            Reason::Moonlight => "moonlight",
            Reason::LowInTheSky => "low_in_the_sky",
            Reason::Unknown => "unknown",
        }
    }
}

/// What the verdicts were read from: the frame's signals, the groups' statistics and the sky.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Evidence {
    pub signals: FrameSignals,
    /// Measured frames among the own-night peers (the frame's own included).
    pub group_frames: usize,
    /// Fewer than [`MIN_GROUP`] MEASURED own-night frames. This is not the test the Trailed rule runs on: the lone-frame rules stand in for chi-z whenever
    /// fewer than [`MIN_GROUP`] measured frames carry `chi` (`chi_median` is `None`), so a night of five measured frames of which four carry `chi` reads
    /// `lone` false and still takes the lone rules; the reasons say which rule fired.
    pub lone: bool,
    pub chi_median: Option<f64>,
    /// max(MAD_SIGMA x MAD, MAD_FLOOR).
    pub chi_scale: Option<f64>,
    pub chi_z: Option<f64>,
    pub fwhm_median: Option<f64>,
    pub fwhm_ratio: Option<f64>,
    pub stars_median: Option<f64>,
    pub stars_ratio: Option<f64>,
    pub background_median: Option<f64>,
    pub background_ratio: Option<f64>,
    /// The Sun and Moon at mid-exposure; `None` without a time or a site.
    pub sky: Option<SkyState>,
    /// The median eccentricity of the shape peers; `None` below [`MIN_GROUP`] measured peers carrying one.
    pub ecc_peers_median: Option<f64>,
    /// The frame's eccentricity less `ecc_peers_median`.
    pub ecc_excess: Option<f64>,
    /// The frame's smear, sqrt(a^2 - b^2) = a e, in sensor pixels: the shape voters' median smear times the binning (see [`smear_figures`]); `None`
    /// without a finite smear and a finite positive major axis.
    pub smear: Option<f64>,
    /// The median smear of the shape peers carrying one; `None` below [`MIN_GROUP`] measured peers.
    pub smear_peers_median: Option<f64>,
    /// The median major-axis FWHM (sensor pixels) of the shape peers carrying a smear figure; `None` below [`MIN_GROUP`] measured peers.
    pub major_peers_median: Option<f64>,
    /// (`smear` less `smear_peers_median`) over `major_peers_median`: the eccentricity excess the frame's smear shows on the peers' typical star.
    /// `None` without both medians or with a median major axis that is not positive.
    pub smear_excess: Option<f64>,
    /// Measured frames among the shape peers.
    pub shape_frames: usize,
    /// The target's altitude at mid-exposure, degrees; `None` without a time, a site or a target.
    pub target_alt_deg: Option<f64>,
}

/// One frame's judgement: its verdicts, each with its reasons, in the order Not measured, Trailed, Defocused, Bright sky (empty = nothing wrong
/// found), and the evidence.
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

/// What lit the sky at mid-exposure (the bright-sky verdict's reason): twilight, moonlight, low in the sky or unknown.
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

/// The median of the values; an even count takes the mean of the two middle ones.
fn median(mut v: Vec<f64>) -> f64 {
    v.sort_by(f64::total_cmp);
    let n = v.len();
    if n % 2 == 1 {
        v[n / 2]
    } else {
        (v[n / 2 - 1] + v[n / 2]) / 2.0
    }
}

/// A frame's smear `s` and major-axis FWHM `a`, in that order, both in sensor pixels: the shape voters' median smear and major axis
/// ([`FrameSignals::smear`], [`FrameSignals::major`], image pixels, each star's own paired axes) times the binning `b`. A binning that is `None`,
/// not finite or not positive reads as 1. `None` when either figure is missing, not finite, or (the major axis) not positive; no fallback to any FWHM
/// or to the eccentricity: the smear and the major axis are one population of stars, the one the eccentricity is read on.
pub fn smear_figures(f: &FrameSignals) -> Option<(f64, f64)> {
    let s = finite(f.smear).filter(|s| *s >= 0.0)?;
    let a = finite(f.major).filter(|a| *a > 0.0)?;
    let b = finite(f.binning).filter(|b| *b > 0.0).unwrap_or(1.0);
    Some((s * b, a * b))
}

/// The measured frames' finite values of one signal.
fn values(frames: &[FrameSignals], get: impl Fn(&FrameSignals) -> Option<f64>) -> Vec<f64> {
    frames.iter().filter(|f| f.measured).filter_map(|f| finite(get(f))).collect()
}

/// The group median of one signal over the measured frames that carry it; `None` below [`MIN_GROUP`] values.
fn group_median(frames: &[FrameSignals], get: impl Fn(&FrameSignals) -> Option<f64>) -> Option<f64> {
    let v = values(frames, get);
    (v.len() >= MIN_GROUP).then(|| median(v))
}

/// x / m for a positive median; a zero or missing value gives no ratio (no test).
fn ratio(x: Option<f64>, m: Option<f64>) -> Option<f64> {
    match (finite(x), m) {
        (Some(x), Some(m)) if x != 0.0 && m > 0.0 => Some(x / m),
        _ => None,
    }
}

/// The reference of a night's figure: the [`FOCUS_BEST_PERCENTILE`]th percentile of the night figures of one setup, filter and binning by
/// nearest rank (the value at rank ceil(p / 100 x n) of the sorted figures; integer arithmetic, so 20 % of 15 nights is exactly rank 3). `None`
/// under [`MIN_GROUP`] nights; a value that is not a finite figure is no night. There is no judgement of a night as soft: the figure is shown
/// beside the reference and the user judges (owner, 2026-12-13).
pub fn focus_reference(night_figures: &[f64]) -> Option<f64> {
    let mut v: Vec<f64> = night_figures.iter().copied().filter(|x| x.is_finite()).collect();
    if v.len() < MIN_GROUP {
        return None;
    }
    v.sort_by(f64::total_cmp);
    let rank = (FOCUS_BEST_PERCENTILE * v.len()).div_ceil(100);
    Some(v[rank.max(1) - 1])
}

/// Judge one own night's frames: one [`Judgement`] per `own_night` frame, in order. `shape` holds the frames' all-nights shape peers (the own
/// night's frames among them); with no wider peers pass the own night itself.
pub fn judge_night(own_night: &[FrameSignals], shape: &[FrameSignals]) -> Vec<Judgement> {
    let measured = own_night.iter().filter(|f| f.measured).count();
    let lone = measured < MIN_GROUP;
    // the own night's statistics: |<chi>|'s median and scale, then the FWHM, star count and background medians
    let chi_vals = values(own_night, |f| f.chi);
    let (chi_median, chi_scale) = if chi_vals.len() >= MIN_GROUP {
        let m = median(chi_vals.clone());
        let mad = median(chi_vals.iter().map(|c| (c - m).abs()).collect());
        (Some(m), Some((MAD_SIGMA * mad).max(MAD_FLOOR)))
    } else {
        (None, None)
    };
    let fwhm_median = group_median(own_night, |f| f.fwhm);
    let stars_median = group_median(own_night, |f| f.stars);
    let background_median = group_median(own_night, |f| f.background);
    // the shape peers' median eccentricity
    let ecc_peers_median = group_median(shape, |f| f.ecc);
    // and their median smear and major axis (sensor pixels), for the relative rule's second condition
    let smear_peers_median = group_median(shape, |f| smear_figures(f).map(|(s, _)| s));
    let major_peers_median = group_median(shape, |f| smear_figures(f).map(|(_, a)| a));
    let shape_frames = shape.iter().filter(|f| f.measured).count();
    own_night
        .iter()
        .map(|f| {
            let mut ev = Evidence {
                signals: *f,
                group_frames: measured,
                lone,
                chi_median,
                chi_scale,
                chi_z: None,
                fwhm_median,
                fwhm_ratio: None,
                stars_median,
                stars_ratio: None,
                background_median,
                background_ratio: None,
                sky: sky_of(f),
                ecc_peers_median,
                ecc_excess: None,
                smear: None,
                smear_peers_median,
                major_peers_median,
                smear_excess: None,
                shape_frames,
                target_alt_deg: target_alt_of(f),
            };
            if !f.measured {
                // a frame with no figures carries no signal into the evidence's ratios, and nothing else is read
                return Judgement { verdicts: vec![(Verdict::NotMeasured, vec![Reason::FewerThanTenVoters])], evidence: ev };
            }
            ev.chi_z = match (finite(f.chi), chi_median, chi_scale) {
                (Some(c), Some(m), Some(s)) => Some((c - m) / s),
                _ => None,
            };
            ev.fwhm_ratio = ratio(f.fwhm, fwhm_median);
            // a count of zero is a ratio of zero (fewer stars than the night can be none at all)
            ev.stars_ratio = match (finite(f.stars), stars_median) {
                (Some(n), Some(m)) if m > 0.0 => Some(n / m),
                _ => None,
            };
            ev.background_ratio = ratio(f.background, background_median);
            ev.ecc_excess = match (finite(f.ecc), ecc_peers_median) {
                (Some(e), Some(m)) => Some(e - m),
                _ => None,
            };
            ev.smear = smear_figures(f).map(|(s, _)| s);
            ev.smear_excess = match (ev.smear, smear_peers_median, major_peers_median) {
                (Some(s), Some(sm), Some(am)) if am > 0.0 => Some((s - sm) / am),
                _ => None,
            };
            let mut verdicts = Vec::new();
            // Trailed
            let mut trailed = Vec::new();
            let ecc_hit = finite(f.ecc).is_some_and(|e| e >= TRAIL_ECC);
            if chi_median.is_some() {
                if ecc_hit {
                    trailed.push(Reason::Eccentricity);
                }
                if ev.chi_z.is_some_and(|z| z >= TRAIL_CHI_Z) {
                    trailed.push(Reason::ChiZ);
                }
            } else {
                if ecc_hit {
                    trailed.push(Reason::LoneEccentricity);
                }
                if finite(f.top_axis).is_some_and(|a| a <= LONE_TRAIL_AXIS) {
                    trailed.push(Reason::LoneAxis);
                }
            }
            // the trail guard waives the smear's bar, never the smear comparison itself: a frame without the figures, or without peers carrying
            // them, does not fire (Codex r7 on issue #28)
            let smear_hit = ev
                .smear_excess
                .is_some_and(|x| x >= RELATIVE_ECC || finite(f.top_axis).is_some_and(|a| a <= LONE_TRAIL_AXIS));
            if ev.ecc_excess.is_some_and(|x| x >= RELATIVE_ECC) && smear_hit {
                trailed.push(Reason::MoreOvalThanPeers);
            }
            if !trailed.is_empty() {
                verdicts.push((Verdict::Trailed, trailed));
            }
            // Defocused, on a normal sky only: the background ratio is known and under the bar
            let bright = ev.background_ratio.is_some_and(|r| r >= BRIGHT_SKY);
            let normal_sky = ev.background_ratio.is_some() && !bright;
            if normal_sky && ev.fwhm_ratio.is_some_and(|r| r >= DEFOCUS_FWHM) && ev.stars_ratio.is_some_and(|r| r <= DEFOCUS_STARS) {
                verdicts.push((Verdict::Defocused, vec![Reason::SofterThanNight]));
            }
            if bright {
                verdicts.push((Verdict::BrightSky, vec![sky_reason(ev.sky.as_ref(), ev.target_alt_deg)]));
            }
            Judgement { verdicts, evidence: ev }
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A plain frame of a night: round stars, the night's width, count and sky.
    fn plain(i: usize) -> FrameSignals {
        let d = i as f64 * 0.001;
        FrameSignals {
            measured: true,
            chi: Some(0.10 + d),
            ecc: Some(0.45 + d),
            top_axis: Some(0.85),
            fwhm: Some(4.0 + d),
            smear: Some((0.45 + d) * (4.0 + d)),
            major: Some(4.0 + d),
            stars: Some(1000.0 + i as f64),
            background: Some(500.0 + i as f64),
            ..Default::default()
        }
    }

    fn night(n: usize) -> Vec<FrameSignals> {
        (0..n).map(plain).collect()
    }

    fn judged(own: &[FrameSignals]) -> Vec<Judgement> {
        judge_night(own, own)
    }

    fn names(j: &Judgement) -> Vec<Verdict> {
        j.verdicts.iter().map(|(v, _)| *v).collect()
    }

    fn reasons(j: &Judgement, v: Verdict) -> Vec<Reason> {
        j.verdicts.iter().find(|(x, _)| *x == v).map(|(_, r)| r.clone()).unwrap_or_default()
    }

    #[test]
    fn a_plain_night_has_no_verdict() {
        let j = judged(&night(8));
        assert!(j.iter().all(|x| x.verdicts.is_empty()));
        assert!(j.iter().all(|x| !x.evidence.lone && x.evidence.group_frames == 8 && x.evidence.shape_frames == 8));
        assert!((j[0].evidence.fwhm_median.unwrap() - 4.0035).abs() < 1e-12);
    }

    #[test]
    fn a_trailed_frame_with_few_voters_reads_trailed_not_not_measured() {
        // 53 voters is "measured" to the judge (its signals carry the figure); eccentricity 0.927 alone is Trailed
        let mut g = night(7);
        g[0].ecc = Some(0.927);
        let j = judged(&g);
        assert_eq!(names(&j[0]), vec![Verdict::Trailed]);
        assert!(reasons(&j[0], Verdict::Trailed).contains(&Reason::Eccentricity));
        assert!(j[1..].iter().all(|x| x.verdicts.is_empty()));
    }

    #[test]
    fn a_frame_under_ten_voters_reads_not_measured_only() {
        let mut g = night(8);
        g[3] = FrameSignals { measured: false, chi: Some(0.9), ecc: Some(0.95), top_axis: Some(0.2), fwhm: Some(20.0), stars: Some(5.0), background: Some(5000.0), ..g[3] };
        let j = judged(&g);
        assert_eq!(j[3].verdicts, vec![(Verdict::NotMeasured, vec![Reason::FewerThanTenVoters])]);
        // no ratio, no z, no excess on the unmeasured frame; its own night counts seven
        let e = &j[3].evidence;
        assert!(e.chi_z.is_none() && e.fwhm_ratio.is_none() && e.stars_ratio.is_none() && e.background_ratio.is_none() && e.ecc_excess.is_none());
        assert_eq!(e.group_frames, 7);
        assert!(j.iter().enumerate().all(|(i, x)| i == 3 || x.verdicts.is_empty()));
    }

    #[test]
    fn a_night_of_four_frames_takes_the_lone_frame_rules() {
        let mut g = night(4);
        g[0].top_axis = Some(0.45);
        g[1].fwhm = Some(20.0);
        g[1].stars = Some(5.0);
        g[1].background = Some(1e6);
        g[2].ecc = Some(0.93);
        g[2].chi = Some(0.9);
        let j = judged(&g);
        assert!(j.iter().all(|x| x.evidence.lone && x.evidence.chi_z.is_none() && x.evidence.fwhm_median.is_none()));
        // no ChiZ, no BrightSky, no Defocused below five
        assert_eq!(j[0].verdicts, vec![(Verdict::Trailed, vec![Reason::LoneAxis])]);
        assert!(j[1].verdicts.is_empty());
        assert_eq!(j[2].verdicts, vec![(Verdict::Trailed, vec![Reason::LoneEccentricity])]);
        // five measured frames but only four carry |<chi>|: chi-z cannot run, the lone rules stand in its place
        let mut h = night(5);
        h[4].chi = None;
        h[4].top_axis = Some(0.40);
        h[3].ecc = Some(0.9);
        let j = judged(&h);
        assert!(!j[4].evidence.lone && j[4].evidence.chi_median.is_none());
        assert_eq!(j[4].verdicts, vec![(Verdict::Trailed, vec![Reason::LoneAxis])]);
        assert_eq!(reasons(&j[3], Verdict::Trailed)[0], Reason::LoneEccentricity);
    }

    #[test]
    fn a_night_of_five_is_a_night_and_an_unmeasured_fifth_does_not_count() {
        let wide = FrameSignals { fwhm: Some(9.0), stars: Some(200.0), ..plain(0) };
        let mut four = vec![wide];
        four.extend((1..4).map(plain));
        let j4 = judged(&four);
        assert!(j4.iter().all(|x| x.evidence.lone && x.verdicts.is_empty()));
        let mut five = four.clone();
        five.push(plain(4));
        let j5 = judged(&five);
        assert!(j5.iter().all(|x| !x.evidence.lone));
        assert_eq!(names(&j5[0]), vec![Verdict::Defocused]);
        let mut not5 = four.clone();
        not5.push(FrameSignals { measured: false, ..plain(4) });
        let jn = judged(&not5);
        assert!(jn[..4].iter().all(|x| x.evidence.lone && x.verdicts.is_empty()));
        assert_eq!(names(&jn[4]), vec![Verdict::NotMeasured]);
    }

    #[test]
    fn the_relative_rule_reads_the_shape_peers_at_0_10() {
        // the own night: five frames at the peers' median; the shape peers: the own night and nine frames of other nights at 0.50
        let peers: Vec<FrameSignals> = (0..14).map(|_| oval(0.5)).collect();
        let own: Vec<FrameSignals> = peers[..5].to_vec();
        let mut shape = peers.clone();
        let mut under = own.clone();
        under[0].ecc = Some(0.599);
        shape[0] = under[0];
        let j = judge_night(&under, &shape);
        assert!(j[0].verdicts.is_empty());
        assert_eq!(j[0].evidence.ecc_peers_median, Some(0.5));
        assert_eq!(j[0].evidence.shape_frames, 14);
        assert!((j[0].evidence.ecc_excess.unwrap() - 0.099).abs() < 1e-12);
        // 0.60 over 0.50 is 0.09999999999999998 in f64, under the bar: it does not fire (the reference script reads it the same)
        assert!(0.60_f64 - 0.50 < RELATIVE_ECC);
        under[0].ecc = Some(0.60);
        shape[0] = under[0];
        assert!(judge_night(&under, &shape)[0].verdicts.is_empty());
        // fewer than five shape peers carrying an eccentricity: the rule does not run
        let few: Vec<FrameSignals> = peers[..4].to_vec();
        let mut hot = few.clone();
        hot[0].ecc = Some(0.8);
        let j = judge_night(&hot, &hot);
        assert!(j[0].evidence.ecc_peers_median.is_none() && j[0].evidence.ecc_excess.is_none());
        assert!(j[0].verdicts.is_empty());
        // no absolute floor: a round frame of 0.30 over peers at 0.15 fires
        let round: Vec<FrameSignals> = (0..6).map(|_| oval(0.15)).collect();
        let mut r = round.clone();
        r[0] = oval(0.30);
        assert_eq!(judged(&r)[0].verdicts, vec![(Verdict::Trailed, vec![Reason::MoreOvalThanPeers])]);
    }

    /// A frame from its figures in sensor pixels: major-axis FWHM `a`, smear `s` and binning `b` (the signals are in image pixels: `a / b` and `s / b`).
    fn from_axes(a: f64, s: f64, b: f64) -> FrameSignals {
        FrameSignals { ecc: Some(s / a), smear: Some(s / b), major: Some(a / b), binning: Some(b), ..plain(0) }
    }

    /// A plain frame with eccentricity `e`, its smear the major axis times it: the figures of one star population.
    fn oval(e: f64) -> FrameSignals {
        let f = plain(0);
        FrameSignals { ecc: Some(e), smear: Some(e * f.major.unwrap()), ..f }
    }

    /// Judge `frame` among `peers` (its own night is the frame and the first four peers; every peer is a shape peer).
    fn judge_among(frame: FrameSignals, peers: &[FrameSignals]) -> Judgement {
        let own: Vec<FrameSignals> = std::iter::once(frame).chain(peers[..4].iter().copied()).collect();
        let shape: Vec<FrameSignals> = std::iter::once(frame).chain(peers.iter().copied()).collect();
        judge_night(&own, &shape).remove(0)
    }

    /// Fourteen shape peers of mixed sizes (major axes 2.5 to 5.75 sensor pixels, bin 1) that all carry one smear of 0.6 pixel: the M42 30 s night.
    fn mixed_peers() -> Vec<FrameSignals> {
        (0..14).map(|i| from_axes(2.5 + 0.25 * i as f64, 0.6, 1.0)).collect()
    }

    fn more_oval(j: &Judgement) -> bool {
        reasons(j, Verdict::Trailed).contains(&Reason::MoreOvalThanPeers)
    }

    #[test]
    fn a_sharp_frame_with_the_peers_smear_is_not_more_oval_than_them() {
        // major axis 1.6 with the peers' smear 0.6: e 0.375 over the peers' median 0.15 reads 0.225 more oval, only for the star's size
        let j = judge_among(from_axes(1.6, 0.6, 1.0), &mixed_peers());
        let ev = &j.evidence;
        assert!(ev.ecc_excess.unwrap() >= RELATIVE_ECC, "premise: the eccentricity alone would fire: {:?}", ev.ecc_excess);
        assert!((ev.ecc_excess.unwrap() - 0.225).abs() < 1e-9);
        assert!((ev.smear.unwrap() - 0.6).abs() < 1e-12 && (ev.smear_peers_median.unwrap() - 0.6).abs() < 1e-12);
        assert!((ev.major_peers_median.unwrap() - 4.0).abs() < 1e-12);
        assert!(ev.smear_excess.unwrap().abs() < 1e-12);
        assert!(j.verdicts.is_empty(), "{j:?}");
    }

    #[test]
    fn a_sharp_frame_with_more_smear_than_the_peers_fires() {
        // smear 1.1 over 0.6 on a typical star of 4.0: 0.125, past the bar
        let j = judge_among(from_axes(1.6, 1.1, 1.0), &mixed_peers());
        assert!((j.evidence.smear_excess.unwrap() - 0.125).abs() < 1e-9, "{:?}", j.evidence.smear_excess);
        assert_eq!(j.verdicts, vec![(Verdict::Trailed, vec![Reason::MoreOvalThanPeers])]);
        // just under the bar: smear 0.99 reads 0.0975
        let j = judge_among(from_axes(1.6, 0.99, 1.0), &mixed_peers());
        assert!(j.evidence.smear_excess.unwrap() < RELATIVE_ECC && j.verdicts.is_empty(), "{j:?}");
    }

    #[test]
    fn a_gross_trail_fires_the_relative_rule_without_the_smear_reading() {
        // the frame's smear equals the peers' (excess 0) but its brightest seeds' axis ratio is at the lone-frame trail bar: the stars are trails
        let trail = FrameSignals { top_axis: Some(LONE_TRAIL_AXIS), ..from_axes(1.6, 0.6, 1.0) };
        let j = judge_among(trail, &mixed_peers());
        assert!(j.evidence.ecc_excess.unwrap() >= RELATIVE_ECC && j.evidence.smear_excess.unwrap() < RELATIVE_ECC, "{j:?}");
        assert!(!j.evidence.lone, "premise: a chi-z run, the lone rules do not apply: {j:?}");
        assert_eq!(j.verdicts, vec![(Verdict::Trailed, vec![Reason::MoreOvalThanPeers])]);
        // just above the bar the smear reading is needed again
        let j = judge_among(FrameSignals { top_axis: Some(0.48), ..trail }, &mixed_peers());
        assert!(!more_oval(&j) && j.verdicts.is_empty(), "{j:?}");
        // a non-finite axis ratio waives nothing
        let j = judge_among(FrameSignals { top_axis: Some(f64::NAN), ..trail }, &mixed_peers());
        assert!(!more_oval(&j), "{j:?}");
        // a trail axis ratio with the eccentricity not in excess does not fire the relative reason
        let round = FrameSignals { top_axis: Some(0.30), ..from_axes(4.0, 0.6, 1.0) };
        let j = judge_among(round, &mixed_peers());
        assert!(j.evidence.ecc_excess.unwrap() < RELATIVE_ECC, "{:?}", j.evidence.ecc_excess);
        assert!(!more_oval(&j), "{j:?}");
        // the guard waives the smear's bar, not the comparison: no smear or major axis on the frame, no fire
        let j = judge_among(FrameSignals { smear: None, major: None, top_axis: Some(0.30), ..trail }, &mixed_peers());
        assert!(j.evidence.ecc_excess.unwrap() >= RELATIVE_ECC && j.evidence.smear_excess.is_none(), "{j:?}");
        assert!(!more_oval(&j), "{j:?}");
        // ... nor when no peer carries the figures (no peers' median smear)
        let bare: Vec<FrameSignals> = mixed_peers().into_iter().map(|p| FrameSignals { smear: None, major: None, ..p }).collect();
        let j = judge_among(FrameSignals { top_axis: Some(0.30), ..trail }, &bare);
        assert!(j.evidence.ecc_excess.unwrap() >= RELATIVE_ECC && j.evidence.smear_excess.is_none(), "{j:?}");
        assert!(!more_oval(&j), "{j:?}");
    }

    #[test]
    fn a_soft_frame_with_more_smear_but_round_on_its_own_stars_does_not_fire() {
        // major axis 8 with smear 1.2: e 0.15, the peers' median; the smear excess (1.2 - 0.6) / 4 = 0.15 is past the bar but the stars read round
        let j = judge_among(from_axes(8.0, 1.2, 1.0), &mixed_peers());
        assert!(j.evidence.ecc_excess.unwrap() < RELATIVE_ECC, "{:?}", j.evidence.ecc_excess);
        assert!(j.evidence.smear_excess.unwrap() >= RELATIVE_ECC, "{:?}", j.evidence.smear_excess);
        assert!(!more_oval(&j) && j.verdicts.is_empty(), "{j:?}");
    }

    #[test]
    fn binning_scales_the_fwhm_to_sensor_pixels() {
        // a bin-2 frame with the peers' smear in sensor pixels (half the size in its own pixels): does not fire
        let same = judge_among(from_axes(1.6, 0.6, 2.0), &mixed_peers());
        assert!(same.evidence.ecc_excess.unwrap() >= RELATIVE_ECC, "premise: the eccentricity alone would fire");
        assert!((same.evidence.smear.unwrap() - 0.6).abs() < 1e-12);
        assert!(same.verdicts.is_empty(), "{same:?}");
        // with its sensor-pixel smear past the bar it fires; read as bin 1 its smear would be half, 0.55, and it would not
        let past = from_axes(1.6, 1.1, 2.0);
        let j = judge_among(past, &mixed_peers());
        assert!((j.evidence.smear.unwrap() - 1.1).abs() < 1e-12);
        assert_eq!(j.verdicts, vec![(Verdict::Trailed, vec![Reason::MoreOvalThanPeers])]);
        let as_bin1 = judge_among(FrameSignals { binning: None, ..past }, &mixed_peers());
        assert!((as_bin1.evidence.smear.unwrap() - 0.55).abs() < 1e-12 && !more_oval(&as_bin1));
        // a bin-2 frame among the peers counts in sensor pixels too
        let mut peers = mixed_peers();
        peers[3] = from_axes(3.25, 0.6, 2.0);
        let j = judge_among(from_axes(1.6, 0.6, 1.0), &peers);
        assert!((j.evidence.major_peers_median.unwrap() - 4.0).abs() < 1e-12 && j.evidence.smear_excess.unwrap().abs() < 1e-12);
        // no binning, a non-finite or a non-positive one all read 1
        let base = judge_among(FrameSignals { binning: Some(1.0), ..past }, &mixed_peers());
        for b in [None, Some(0.0), Some(-2.0), Some(f64::NAN), Some(f64::INFINITY)] {
            let j = judge_among(FrameSignals { binning: b, ..past }, &mixed_peers());
            assert_eq!(j.evidence.smear, base.evidence.smear, "{b:?}");
            assert_eq!(j.verdicts, base.verdicts, "{b:?}");
        }
        // the Defocused rule reads the FWHM as it is, not scaled by binning
        assert_eq!(base.evidence.fwhm_ratio, ratio(base.evidence.signals.fwhm, base.evidence.fwhm_median));
    }

    #[test]
    fn a_frame_with_no_smear_figure_does_not_fire_the_relative_rule() {
        let peers = mixed_peers();
        // premise of each: the eccentricity alone is far over the peers' median
        let no_smear = judge_among(FrameSignals { smear: None, ..from_axes(1.6, 1.1, 1.0) }, &peers);
        assert!(no_smear.evidence.ecc_excess.unwrap() >= RELATIVE_ECC);
        assert!(no_smear.evidence.smear.is_none() && no_smear.evidence.smear_excess.is_none());
        assert!(no_smear.evidence.smear_peers_median.is_some() && !more_oval(&no_smear));
        let no_major = judge_among(FrameSignals { major: None, ..from_axes(1.6, 1.1, 1.0) }, &peers);
        assert!(no_major.evidence.smear.is_none() && !more_oval(&no_major));
        let zero = judge_among(FrameSignals { major: Some(0.0), ..from_axes(1.6, 1.1, 1.0) }, &peers);
        assert!(zero.evidence.smear.is_none() && !more_oval(&zero));
        for bad in [f64::NAN, f64::INFINITY, -0.1] {
            let j = judge_among(FrameSignals { smear: Some(bad), ..from_axes(1.6, 1.1, 1.0) }, &peers);
            assert!(j.evidence.smear.is_none() && !more_oval(&j), "{bad}");
        }
        // an eccentricity of 1 or more fires the absolute bar; the smear figures are the stars', not read from it
        let one = judge_among(FrameSignals { ecc: Some(1.0), ..from_axes(1.6, 1.1, 1.0) }, &peers);
        assert!(reasons(&one, Verdict::Trailed).contains(&Reason::Eccentricity));
        // a peer without a figure is not in the medians
        let mut fewer = peers.clone();
        for p in fewer.iter_mut().skip(3) {
            p.smear = None;
        }
        let j = judge_among(from_axes(1.6, 1.1, 1.0), &fewer);
        assert!(j.evidence.ecc_excess.unwrap() >= RELATIVE_ECC && j.evidence.ecc_peers_median.is_some());
        // the frame and three peers carry a FWHM: four, under MIN_GROUP
        assert!(j.evidence.smear_peers_median.is_none() && j.evidence.major_peers_median.is_none() && j.evidence.smear_excess.is_none());
        assert!(!more_oval(&j) && j.verdicts.is_empty(), "{j:?}");
        // with exactly MIN_GROUP of them the medians are back
        fewer[3].smear = peers[3].smear;
        let j = judge_among(from_axes(1.6, 1.1, 1.0), &fewer);
        assert!(j.evidence.smear_peers_median.is_some() && j.evidence.smear_excess.is_some());
    }

    /// The smear reads the shape voters' paired figures (`smear`, `major`) and never an FWHM: a frame with the effective `fwhm` but no smear has none,
    /// and two frames equal but for the effective `fwhm` read the same smear.
    #[test]
    fn the_smear_reads_the_shape_voters_paired_figures_and_never_an_fwhm() {
        let peers = mixed_peers();
        let fired = from_axes(1.6, 1.1, 1.0);
        assert!(judge_among(fired, &peers).verdicts.contains(&(Verdict::Trailed, vec![Reason::MoreOvalThanPeers])), "premise: it fires");
        let only_effective = FrameSignals { smear: None, major: None, fwhm: Some(1.4), ..fired };
        let j = judge_among(only_effective, &peers);
        assert!(j.evidence.ecc_excess.unwrap() >= RELATIVE_ECC, "premise: the eccentricity alone would fire");
        assert!(smear_figures(&only_effective).is_none());
        assert!(j.evidence.smear.is_none() && j.evidence.smear_excess.is_none() && !more_oval(&j) && j.verdicts.is_empty(), "{j:?}");
        // equal but for the effective FWHM: the same smear, the same excess, the same verdict
        let base = judge_among(fired, &peers);
        for fwhm in [None, Some(0.5), Some(1.4), Some(9.0)] {
            let j = judge_among(FrameSignals { fwhm, ..fired }, &peers);
            assert_eq!(smear_figures(&FrameSignals { fwhm, ..fired }), smear_figures(&fired), "{fwhm:?}");
            assert_eq!((j.evidence.smear, j.evidence.smear_excess), (base.evidence.smear, base.evidence.smear_excess), "{fwhm:?}");
            assert_eq!(more_oval(&j), more_oval(&base), "{fwhm:?}");
        }
        // a peer with the effective figure only is not in the medians
        let mut fewer = peers.clone();
        for p in fewer.iter_mut().skip(3) {
            p.smear = None;
        }
        assert!(judge_among(fired, &fewer).evidence.smear_peers_median.is_none());
    }

    /// Issue #28, Codex r1: one smear of 1 px before the pixel on stars of minor axis 0.7 px (the frame) and 1.8 px (eight peers). Their effective
    /// FWHM, the fitted profile convolved with the pixel, is 1.23229 and 2.04936 px; read beside the pre-pixel eccentricity (0.819 and 0.486) it made
    /// the frame's smear excess 0.123 and fired. On the fitted axes both smears are 1 px: no excess, no fire, whatever the effective figure says.
    #[test]
    fn equal_prepixel_smear_on_sharper_stars_does_not_fire() {
        let major = |minor: f64| (minor * minor + 1.0).sqrt();
        let peers: Vec<FrameSignals> = (0..8).map(|_| FrameSignals { fwhm: Some(2.04936), ..from_axes(major(1.8), 1.0, 1.0) }).collect();
        let frame = FrameSignals { fwhm: Some(1.23229), ..from_axes(major(0.7), 1.0, 1.0) };
        let j = judge_among(frame, &peers);
        assert!(j.evidence.ecc_excess.unwrap() >= RELATIVE_ECC, "premise: the eccentricity alone would fire, {j:?}");
        assert!(j.evidence.smear_excess.unwrap().abs() < 1e-9, "{j:?}");
        assert!(!more_oval(&j) && j.verdicts.is_empty(), "{j:?}");
    }

    /// Issue #28, Codex r2: every star has a smear of exactly 1 px, and the frame has bright sharp stars (axes sqrt(2) x 1, 10 shape voters) among
    /// faint wide ones (sqrt(5) x 2, 20 of them); its eight peers have stars of sqrt(5) x 2 only. Read from the voters' paired axes, the frame's smear
    /// is 1 and the peers' is 1: no smear excess, no fire, though the eccentricity alone (0.707 over 0.447) would.
    #[test]
    fn equal_smear_on_a_mix_of_star_sizes_does_not_fire() {
        use crate::star_measure::{shape, StarFit};
        let star = |snr: f64, x: f64, y: f64| {
            let mut f = StarFit::test_at(0.0, 0.0, 1.0);
            f.snr = snr;
            f.beta = 3.0;
            f.fwhm_x = x;
            f.fwhm_y = y;
            f.sigma_d = Some(1e-9);
            f
        };
        let signals = |stars: &[StarFit]| {
            let refs: Vec<&StarFit> = stars.iter().collect();
            let fig = shape::figure(&refs);
            FrameSignals { ecc: fig.eccentricity, smear: fig.smear, major: fig.major, ..plain(0) }
        };
        let mut mixed: Vec<StarFit> = (0..10).map(|i| star(200.0 + i as f64, 2f64.sqrt(), 1.0)).collect();
        mixed.extend((0..20).map(|i| star(30.0 + i as f64, 5f64.sqrt(), 2.0)));
        let frame = signals(&mixed);
        let peer_stars: Vec<StarFit> = (0..30).map(|i| star(100.0 + i as f64, 5f64.sqrt(), 2.0)).collect();
        let peers: Vec<FrameSignals> = (0..8).map(|_| signals(&peer_stars)).collect();
        assert!((frame.smear.unwrap() - 1.0).abs() < 1e-6 && (peers[0].smear.unwrap() - 1.0).abs() < 1e-6);
        let j = judge_among(frame, &peers);
        assert!(j.evidence.ecc_excess.unwrap() >= RELATIVE_ECC, "premise: the eccentricity alone would fire, {j:?}");
        assert!(j.evidence.smear_excess.unwrap().abs() < 1e-5, "{j:?}");
        assert!(!more_oval(&j) && j.verdicts.is_empty(), "{j:?}");
    }

    /// Issue #28, Fable's ruling on Codex r3: with the noise the debias is for, it does not bring the size dependence back. Shape voters at SNR 100
    /// (sigma_d = C_D / 100 = 0.015, the fallback) with seeded noise of sigma_d on each of the two ellipticity components, each star of one true
    /// smear of 1 px: eight peers of sqrt(26) x 5 px stars and a frame of sqrt(5) x 2 px stars, 2 000 stars each. The frame's eccentricity alone
    /// would fire; its smear excess stays well under the bar (Fable's simulation: peers 0.80 px, frame 0.995 px, excess about 0.04).
    #[test]
    fn equal_smear_with_real_noise_on_two_star_sizes_does_not_fire() {
        use crate::geometry::ransac::SplitMix64;
        use crate::star_measure::{shape, StarFit};
        use std::f64::consts::PI;
        fn gauss(rng: &mut SplitMix64) -> f64 {
            let u1 = rng.next_f64().max(1e-300);
            let u2 = rng.next_f64();
            (-2.0 * u1.ln()).sqrt() * (2.0 * PI * u2).cos()
        }
        // one star of true axes (major, minor) at SNR 100, its axis at a random angle: the measured complex ellipticity is d e^{2i theta} plus
        // noise of sigma_d on each component; the axes keep the true geometric FWHM
        fn noisy_star(rng: &mut SplitMix64, major: f64, minor: f64) -> StarFit {
            let sd = shape::C_D / 100.0;
            let d = 1.0 - minor / major;
            let phi = 2.0 * PI * rng.next_f64();
            let (c1, c2) = (d * phi.cos() + sd * gauss(rng), d * phi.sin() + sd * gauss(rng));
            let q = 1.0 - (c1 * c1 + c2 * c2).sqrt().min(0.99);
            let f = (major * minor).sqrt();
            let mut s = StarFit::test_at(0.0, 0.0, 1.0);
            s.snr = 100.0;
            s.beta = 3.0;
            s.fwhm_x = f / q.sqrt();
            s.fwhm_y = f * q.sqrt();
            s.sigma_d = None;
            s
        }
        let mut rng = SplitMix64(28);
        let mut signals = |major: f64, minor: f64| {
            let stars: Vec<StarFit> = (0..2000).map(|_| noisy_star(&mut rng, major, minor)).collect();
            let refs: Vec<&StarFit> = stars.iter().collect();
            let fig = shape::figure(&refs);
            FrameSignals { ecc: fig.eccentricity, smear: fig.smear, major: fig.major, ..plain(0) }
        };
        let peers: Vec<FrameSignals> = (0..8).map(|_| signals(26f64.sqrt(), 5.0)).collect();
        let frame = signals(5f64.sqrt(), 2.0);
        let j = judge_among(frame, &peers);
        assert!(j.evidence.ecc_excess.unwrap() >= RELATIVE_ECC, "premise: the eccentricity alone would fire, {j:?}");
        let excess = j.evidence.smear_excess.unwrap();
        assert!(excess < 0.07, "excess {excess}, {j:?}");
        assert!(!more_oval(&j), "{j:?}");
    }

    /// The smear bar is inclusive. Peers with no smear and a major axis of exactly 4 make the median smear 0 and the median major axis 4, so the excess
    /// is the frame's smear over 4: a smear of 0.4 gives an excess of 0.1 to the bit, and the next float below gives 0.09999999999999999.
    #[test]
    fn a_smear_excess_of_exactly_the_bar_fires() {
        let peers: Vec<FrameSignals> = (0..14).map(|_| FrameSignals { ecc: Some(0.0), smear: Some(0.0), major: Some(4.0), ..plain(0) }).collect();
        let on = FrameSignals { ecc: Some(0.3), smear: Some(0.4), major: Some(4.0), ..plain(0) };
        let j = judge_among(on, &peers);
        assert_eq!(j.evidence.smear_peers_median, Some(0.0));
        assert_eq!(j.evidence.major_peers_median, Some(4.0));
        assert_eq!(j.evidence.smear_excess, Some(RELATIVE_ECC), "premise: the excess is the bar to the bit");
        assert_eq!(j.verdicts, vec![(Verdict::Trailed, vec![Reason::MoreOvalThanPeers])]);
        let under = FrameSignals { smear: Some(0.4 - f64::EPSILON / 4.0), ..on };
        let j = judge_among(under, &peers);
        assert!(j.evidence.smear_excess.unwrap() < RELATIVE_ECC && j.verdicts.is_empty(), "{:?}", j.evidence.smear_excess);
    }

    /// The peers are the ALL-NIGHTS shape peers, not the own night: a whole night worse than the rest (five frames at 0.70 over nine other-night frames
    /// at 0.50) fires on every frame, which the own night's median (0.70, an excess of 0) would never.
    #[test]
    fn a_whole_worse_night_is_judged_against_the_other_nights() {
        let own: Vec<FrameSignals> = (0..5).map(|_| oval(0.70)).collect();
        let others: Vec<FrameSignals> = (0..9).map(|_| oval(0.50)).collect();
        let mut shape = own.clone();
        shape.extend(others);
        let j = judge_night(&own, &shape);
        assert!(j.iter().all(|x| x.evidence.ecc_peers_median == Some(0.5) && x.evidence.shape_frames == 14));
        assert!(j.iter().all(|x| x.verdicts == vec![(Verdict::Trailed, vec![Reason::MoreOvalThanPeers])]), "{j:?}");
        // judged alone, the night is its own peers: no verdict
        assert!(judged(&own).iter().all(|x| x.verdicts.is_empty()));
    }

    /// The bars are "at least": an excess of exactly RELATIVE_ECC fires. 0.225 over 0.125 is exactly 0.1 in f64 (both operands are exact binary
    /// fractions up to the rounding of 0.225), so a `>` in place of the `>=` would not fire.
    #[test]
    fn an_excess_of_exactly_the_bar_fires() {
        let peers: Vec<FrameSignals> = (0..14).map(|_| oval(0.125)).collect();
        let mut own: Vec<FrameSignals> = peers[..5].to_vec();
        // the eccentricity excess is the exact one; the smear (2.0 over the peers' 0.5, on a major axis of 4) is far past its own bar
        own[0] = FrameSignals { smear: Some(2.0), ..oval(0.225) };
        let mut shape = peers.clone();
        shape[0] = own[0];
        let j = judge_night(&own, &shape);
        assert_eq!(j[0].evidence.ecc_excess, Some(RELATIVE_ECC), "premise: the excess is the bar to the bit");
        assert_eq!(j[0].verdicts, vec![(Verdict::Trailed, vec![Reason::MoreOvalThanPeers])]);
    }

    /// Every bar with an "at least" or "at most" in the spec is inclusive: the frame sitting exactly on it fires. Inputs chosen so the f64 ratio or
    /// z equals the bar to the bit: 0.256 over a floor night at 0.2 gives z 5.6; 5.36 over 4.0 gives 1.34 (a power-of-two scaling); 700 over 1000
    /// gives 0.70; a top axis of 0.47 is read as it is. One step inside each bar is nothing.
    #[test]
    fn every_inclusive_bar_fires_exactly_on_it() {
        // chi-z 5.6: every |<chi>| 0.2 (the MAD floor 0.01 scales), one at 0.256
        let mut g = night(6);
        for f in g.iter_mut() {
            f.chi = Some(0.2);
        }
        g[0].chi = Some(0.256);
        let j = judged(&g);
        assert_eq!(j[0].evidence.chi_z, Some(TRAIL_CHI_Z), "premise: z is the bar to the bit");
        assert_eq!(j[0].verdicts, vec![(Verdict::Trailed, vec![Reason::ChiZ])]);
        g[0].chi = Some(0.255);
        assert!(judged(&g)[0].verdicts.is_empty());
        // FWHM 1.34 and stars 0.70 together (each alone is nothing): a night of equal frames at 4.0 / 1000 / 500
        let flat = |i: usize| FrameSignals { fwhm: Some(4.0), stars: Some(1000.0), background: Some(500.0), ..plain(i) };
        let with = |fwhm: f64, stars: f64| {
            let mut n: Vec<FrameSignals> = (0..8).map(|_| flat(0)).collect();
            n[0].fwhm = Some(fwhm);
            n[0].stars = Some(stars);
            judged(&n)
        };
        let j = with(5.36, 700.0);
        assert_eq!((j[0].evidence.fwhm_ratio, j[0].evidence.stars_ratio), (Some(DEFOCUS_FWHM), Some(DEFOCUS_STARS)), "premise: both ratios are the bars");
        assert_eq!(j[0].verdicts, vec![(Verdict::Defocused, vec![Reason::SofterThanNight])]);
        assert!(with(5.35, 700.0)[0].verdicts.is_empty(), "FWHM just under 1.34");
        assert!(with(5.36, 701.0)[0].verdicts.is_empty(), "stars just over 0.70");
        // the lone frame's top axis 0.47 (a night of four: the lone rules)
        let mut lone = night(4);
        lone[0].top_axis = Some(LONE_TRAIL_AXIS);
        assert_eq!(judged(&lone)[0].verdicts, vec![(Verdict::Trailed, vec![Reason::LoneAxis])]);
        lone[0].top_axis = Some(0.471);
        assert!(judged(&lone)[0].verdicts.is_empty());
    }

    #[test]
    fn chi_z_reads_the_own_night_peers() {
        // the own night: |<chi>| 0.10 .. 0.106 and one frame at 0.26; the shape peers (other nights) carry a wide chi spread that would hide it
        let mut own = night(6);
        own[0].chi = Some(0.26);
        let wide: Vec<FrameSignals> = (0..20).map(|i| FrameSignals { chi: Some(0.05 + 0.02 * i as f64), ..plain(0) }).collect();
        let mut shape = own.clone();
        shape.extend(wide);
        let j = judge_night(&own, &shape);
        assert_eq!(j[0].verdicts, vec![(Verdict::Trailed, vec![Reason::ChiZ])]);
        assert!(j[0].evidence.chi_z.unwrap() >= TRAIL_CHI_Z);
        // the MAD floor: every |<chi>| the same but one 0.05 higher: z 5.0 < 5.6; 0.06 higher: z 6.0
        let mut g = night(6);
        for f in g.iter_mut() {
            f.chi = Some(0.2);
        }
        g[0].chi = Some(0.25);
        let j = judged(&g);
        assert_eq!(j[0].evidence.chi_scale, Some(MAD_FLOOR));
        assert!((j[0].evidence.chi_z.unwrap() - 5.0).abs() < 1e-9);
        assert!(j[0].verdicts.is_empty());
        g[0].chi = Some(0.26);
        assert_eq!(judged(&g)[0].verdicts, vec![(Verdict::Trailed, vec![Reason::ChiZ])]);
        // a spread night: the MAD, not the floor
        let mut s = night(7);
        for (i, f) in s.iter_mut().enumerate() {
            f.chi = Some(0.1 + 0.01 * i as f64);
        }
        assert!((judged(&s)[0].evidence.chi_scale.unwrap() - MAD_SIGMA * 0.02).abs() < 1e-12);
    }

    #[test]
    fn a_soft_frame_on_a_bright_sky_is_bright_sky_not_defocused() {
        let mut g = night(9);
        g[0] = FrameSignals { fwhm: Some(8.0), stars: Some(300.0), background: Some(2000.0), ..g[0] };
        g[1] = FrameSignals { fwhm: Some(8.0), stars: Some(300.0), ..g[1] };
        let j = judged(&g);
        assert_eq!(j[0].verdicts, vec![(Verdict::BrightSky, vec![Reason::Unknown])]);
        assert_eq!(j[1].verdicts, vec![(Verdict::Defocused, vec![Reason::SofterThanNight])]);
        // wider alone, or fewer alone, is nothing
        let mut h = night(6);
        h[0].fwhm = Some(8.0);
        h[1].stars = Some(100.0);
        assert!(judged(&h).iter().all(|x| x.verdicts.is_empty()));
    }

    #[test]
    fn a_bright_and_trailed_frame_carries_both() {
        let mut g = night(9);
        g[0] = FrameSignals { chi: Some(0.6), ecc: Some(0.9), smear: Some(3.6), fwhm: Some(8.0), stars: Some(300.0), background: Some(2000.0), ..g[0] };
        let j = judged(&g);
        assert_eq!(names(&j[0]), vec![Verdict::Trailed, Verdict::BrightSky]);
        assert_eq!(reasons(&j[0], Verdict::Trailed), vec![Reason::Eccentricity, Reason::ChiZ, Reason::MoreOvalThanPeers]);
        // a trailed frame is not also Defocused on a bright sky; on a normal sky it is both
        g[0].background = Some(500.0);
        let j = judged(&g);
        assert_eq!(names(&j[0]), vec![Verdict::Trailed, Verdict::Defocused]);
    }

    #[test]
    fn the_thresholds_are_inclusive_where_the_rulings_say_at_least() {
        let mut g = night(7);
        g[0].ecc = Some(TRAIL_ECC);
        for f in g.iter_mut() {
            f.background = Some(500.0);
        }
        g[1].background = Some(600.0); // 600 / 500 = 1.20
        let j = judged(&g);
        assert!(reasons(&j[0], Verdict::Trailed).contains(&Reason::Eccentricity));
        assert_eq!(names(&j[1]), vec![Verdict::BrightSky]);
        assert!((j[1].evidence.background_ratio.unwrap() - BRIGHT_SKY).abs() < 1e-12);
        assert_eq!(BRIGHT_SKY, 1.20);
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

    fn bright_night(site: Option<Site>) -> Vec<FrameSignals> {
        let mut g = night(10);
        for f in g.iter_mut() {
            f.site = site;
        }
        g
    }

    #[test]
    fn the_sky_reason_order_is_twilight_moonlight_low_unknown() {
        let site = Site { lat_deg: 34.93, lon_deg: 32.918, height_m: 300.0 };
        let at = |t: &str| ephemeris::julian_date_iso(t);
        let mut g = bright_night(Some(site));
        // 2024-09-01 02:22 UTC: the Sun at -12.5 (dawn); 2025-09-14 01:10 UTC: Sun -28, a 54 % Moon at 62; 2024-09-08 01:00 UTC: Sun about -28 and
        // the Moon down
        g[0].mid_exposure_jd = at("2024-09-01T02:22:20");
        g[1].mid_exposure_jd = at("2025-09-14T01:10:05");
        g[2].mid_exposure_jd = at("2024-09-08T01:00:00");
        g[3].mid_exposure_jd = at("2024-09-08T01:00:00");
        // frame 2 points at the zenith's neighbourhood, frame 3 low: the same instant and site, the target decides
        let s2 = ephemeris::sky_state(g[2].mid_exposure_jd.unwrap(), &site);
        assert!(s2.sun_alt_deg < TWILIGHT_SUN_ALT && s2.moon_alt_deg < MOON_UP_ALT, "{s2:?}");
        let jd = g[2].mid_exposure_jd.unwrap();
        // a target at the local zenith: the declination of the latitude, the right ascension of the local sidereal time (of the date; J2000's
        // differs by the precession, under half a degree)
        let lst = (ephemeris::gmst_deg(jd) + site.lon_deg).rem_euclid(360.0);
        g[2].target = Some(RaDec { ra_deg: lst, dec_deg: site.lat_deg });
        // a target 20 degrees up: the same right ascension, the declination 70 degrees south of the zenith's
        g[3].target = Some(RaDec { ra_deg: lst, dec_deg: site.lat_deg - 70.0 });
        // frame 4 is a frame of the median sky, at frame 3's instant, site and low target: the altitude is known and low, and fires nothing
        g[4].mid_exposure_jd = g[3].mid_exposure_jd;
        g[4].target = g[3].target;
        for f in g.iter_mut().take(4) {
            f.background = Some(2000.0);
        }
        let j = judged(&g);
        assert_eq!(j[0].verdicts, vec![(Verdict::BrightSky, vec![Reason::Twilight])]);
        assert_eq!(j[1].verdicts, vec![(Verdict::BrightSky, vec![Reason::Moonlight])]);
        assert!(j[2].evidence.target_alt_deg.unwrap() > 85.0, "{:?}", j[2].evidence.target_alt_deg);
        assert_eq!(j[2].verdicts, vec![(Verdict::BrightSky, vec![Reason::Unknown])]);
        assert!(j[3].evidence.target_alt_deg.unwrap() < LOW_ALT_DEG, "{:?}", j[3].evidence.target_alt_deg);
        assert_eq!(j[3].verdicts, vec![(Verdict::BrightSky, vec![Reason::LowInTheSky])]);
        // twilight and moonlight outrank low in the sky: frames 0 and 1 with a target at declination -80 (never above the horizon
        // from 34.9 N) still read twilight and moonlight
        let mut h = g.clone();
        h[0].target = Some(RaDec { ra_deg: 0.0, dec_deg: -80.0 });
        h[1].target = Some(RaDec { ra_deg: 0.0, dec_deg: -80.0 });
        assert!(target_alt_of(&h[0]).unwrap() < LOW_ALT_DEG && target_alt_of(&h[1]).unwrap() < LOW_ALT_DEG, "premise: both targets are low");
        let jh = judged(&h);
        assert_eq!(jh[0].verdicts, vec![(Verdict::BrightSky, vec![Reason::Twilight])]);
        assert_eq!(jh[1].verdicts, vec![(Verdict::BrightSky, vec![Reason::Moonlight])]);
        // low in the sky fires nothing by itself: frame 4 has the time, the site and a low target, and the median sky
        assert!(j[4].evidence.sky.is_some() && j[4].evidence.target_alt_deg.unwrap() < LOW_ALT_DEG, "premise: frame 4's altitude is known and low");
        assert!(j[4].verdicts.is_empty(), "{:?}", j[4]);
        // a site and a time, no target: nothing says why, so the reason is unknown
        let mut k = g.clone();
        k[3].target = None;
        let jk = judged(&k);
        assert!(jk[3].evidence.sky.is_some() && jk[3].evidence.target_alt_deg.is_none());
        assert_eq!(jk[3].verdicts, vec![(Verdict::BrightSky, vec![Reason::Unknown])]);
    }

    #[test]
    fn no_site_gives_unknown() {
        let mut g = bright_night(None);
        g[0].background = Some(2000.0);
        g[0].mid_exposure_jd = ephemeris::julian_date_iso("2024-09-01T02:22:20");
        g[0].target = Some(RaDec { ra_deg: 10.0, dec_deg: 10.0 });
        let j = judged(&g);
        assert_eq!(j[0].verdicts, vec![(Verdict::BrightSky, vec![Reason::Unknown])]);
        assert!(j[0].evidence.sky.is_none() && j[0].evidence.target_alt_deg.is_none());
        // a site with no time, a time with no site: no sky either way
        let site = Site { lat_deg: 34.93, lon_deg: 32.918, height_m: 0.0 };
        assert!(sky_of(&FrameSignals { site: Some(site), ..Default::default() }).is_none());
        assert!(sky_of(&FrameSignals { mid_exposure_jd: Some(2_460_000.5), ..Default::default() }).is_none());
        // a target and a site but no time: no altitude
        assert!(target_alt_of(&FrameSignals { site: Some(site), target: Some(RaDec { ra_deg: 1.0, dec_deg: 1.0 }), ..Default::default() }).is_none());
    }

    #[test]
    fn a_missing_background_ratio_blocks_defocused() {
        // the night's frames carry a background but frame 0 does not: no ratio, so no "normal sky" to say Defocused on
        let mut g = night(8);
        g[0] = FrameSignals { fwhm: Some(8.0), stars: Some(300.0), background: None, ..g[0] };
        let j = judged(&g);
        assert!(j[0].evidence.background_ratio.is_none());
        assert!(j[0].verdicts.is_empty());
        // and a night with no background at all blocks it for every frame
        let mut h = night(8);
        for f in h.iter_mut() {
            f.background = None;
        }
        h[0].fwhm = Some(8.0);
        h[0].stars = Some(300.0);
        assert!(judged(&h)[0].verdicts.is_empty());
        // the same frame with its background reads Defocused
        let mut k = night(8);
        k[0].fwhm = Some(8.0);
        k[0].stars = Some(300.0);
        assert_eq!(names(&judged(&k)[0]), vec![Verdict::Defocused]);
    }

    #[test]
    fn missing_signals_are_judged_on_what_is_there_and_nothing_panics() {
        let mut g = night(7);
        g[0].chi = None;
        g[0].ecc = Some(0.9);
        g[1].chi = Some(f64::NAN);
        let j = judged(&g);
        assert!(reasons(&j[0], Verdict::Trailed).contains(&Reason::Eccentricity));
        assert!(j[0].evidence.chi_z.is_none() && j[1].evidence.chi_z.is_none());
        assert!(j[1].verdicts.is_empty());
        let empty = vec![FrameSignals { measured: true, ..Default::default() }; 6];
        assert!(judged(&empty).iter().all(|x| x.verdicts.is_empty()));
        let none_measured = vec![FrameSignals::default(); 3];
        assert!(judged(&none_measured).iter().all(|x| names(x) == vec![Verdict::NotMeasured]));
        assert!(judge_night(&[], &[]).is_empty());
        // a zero FWHM is no FWHM; a zero background no background; a zero star count is a count
        let mut z = night(5);
        z[0].fwhm = Some(0.0);
        z[0].stars = Some(0.0);
        z[1].background = Some(0.0);
        let j = judged(&z);
        assert!(j[0].evidence.fwhm_ratio.is_none() && j[0].evidence.stars_ratio == Some(0.0) && j[1].evidence.background_ratio.is_none());
        assert!(j.iter().all(|x| x.verdicts.is_empty()));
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
            Reason::ChiZ,
            Reason::MoreOvalThanPeers,
            Reason::LoneEccentricity,
            Reason::LoneAxis,
            Reason::SofterThanNight,
            Reason::Twilight,
            Reason::Moonlight,
            Reason::LowInTheSky,
            Reason::Unknown,
        ]
        .map(Reason::as_str);
        assert_eq!(
            r,
            [
                "fewer_than_ten_voters",
                "eccentricity",
                "chi_z",
                "more_oval_than_peers",
                "lone_eccentricity",
                "lone_axis",
                "softer_than_night",
                "twilight",
                "moonlight",
                "low_in_the_sky",
                "unknown"
            ]
        );
    }
}
