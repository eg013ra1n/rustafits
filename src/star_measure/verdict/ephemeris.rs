//! The Sun's altitude, the Moon's topocentric altitude and its illuminated fraction at one instant and site, and the altitude of a target, for
//! the reason of a bright-sky verdict (starloom #5, V1b and Task 8v; [`super`]). Low precision by design: the reason asks whether the Sun is
//! above -18 degrees, whether the Moon is above the horizon and whether the target is below 30 degrees, so a tenth of a degree is plenty.
//!
//! **What, from the published formulas** (written here from the formulas; no program's code is copied):
//! - **Time.** A UTC calendar date and time to a Julian Date by Fliegel and Van Flandern's integer formula. UT1 is taken as UTC (|UT1 - UTC| < 0.9 s,
//!   0.004 degrees of hour angle).
//! - **Sidereal time.** Greenwich mean sidereal time from UT1 by the expression of Aoki et al. (1982); the local mean sidereal time adds the east
//!   longitude. The equation of the equinoxes (at most 1.2 s) is left out.
//! - **Sun.** The Astronomical Almanac's low-precision formulas for the Sun (mean longitude, mean anomaly, ecliptic longitude with the two-term
//!   equation of centre, obliquity of date), stated precision 0.01 degrees from 1950 to 2050. The solar parallax (9 arcsec) is left out.
//! - **Moon.** The Astronomical Almanac's low-precision formulas for the geocentric coordinates of the Moon (six terms in longitude, four in latitude,
//!   five in horizontal parallax: the largest terms of the lunar theory, ELP-2000/82 of Chapront-Touze and Chapront 1983), stated precision 0.3 degrees
//!   in longitude, 0.2 in latitude and 0.003 in parallax from 1900 to 2100. The direction is made topocentric by the Almanac's method: the Moon's
//!   geocentric position in Earth radii (1 / sin(parallax)) less the observer's geocentric position.
//! - **Observer.** The geocentric position of a site from its geodetic latitude and height on the WGS 84 ellipsoid (a = 6 378 137 m,
//!   1/f = 298.257 223 563), as the Almanac's section K gives it (rho sin phi', rho cos phi').
//! - **Illuminated fraction.** k = (1 + cos i) / 2 at the phase angle i (the lit share of a sphere's disk). With the Sun some 390 times farther than the
//!   Moon, i = 180 degrees - psi, psi the Moon's elongation from the Sun as the observer sees it (error under 0.15 degrees of i).
//! - **Altitude.** sin h = sin phi sin delta + cos phi cos delta cos H, H the local hour angle; geometric, no refraction.
//! - **Target.** The target's J2000 right ascension and declination are carried to the mean equator and equinox of the date by the IAU 1976
//!   precession (the angles zeta, z and theta of Lieske et al. 1977, as polynomials in Julian centuries of the date from J2000.0), else the
//!   altitude reads up to 0.35 degrees off in 2026. The date is the frame's mid-exposure in UTC, taken as TT (the difference moves the angles by
//!   less than 1e-5 degrees). No nutation, aberration or refraction (each under 0.01 degrees); the site's height does not enter (a star has no
//!   parallax). Checked against astropy's ICRS to AltAz transform (no refraction) on 638 frames of the owner's catalog: within 0.0062 degrees
//!   (Task V2, step 9).
//!
//! The Sun and Moon formulas equal the diag branch's (3aaab3a) to the last bit on macOS, where the release build fuses each sin/cos pair of one
//! argument into `__sincos_stret`; on another platform the last bit may differ, so a test compares with a tolerance (1e-9 degrees), never bit for
//! bit.
//!
//! Checked against astropy's builtin ephemeris on V1a's 905 frames (`detect-bench/v1/ephem.tsv`): the Sun within 0.012 degrees, the Moon within
//! 0.16 degrees, the illuminated fraction within 0.002 (V1b report).
//!
//! References:
//! - Fliegel H.F., Van Flandern T.C. (1968), "A machine algorithm for processing calendar dates", Communications of the ACM 11(10):657.
//! - Aoki S., Guinot B., Kaplan G.H., Kinoshita H., McCarthy D.D., Seidelmann P.K. (1982), "The new definition of universal time", A&A 105:359-361.
//! - The Astronomical Almanac (U.S. Naval Observatory and H.M. Nautical Almanac Office, annual), section C "Low precision formulas for the Sun",
//!   section D "Low-precision formulae for geocentric coordinates of the Moon" and "topocentric coordinates", section K (geocentric coordinates of
//!   an observer).
//! - Chapront-Touze M., Chapront J. (1983), "The lunar ephemeris ELP 2000", A&A 124:50-62.
//! - National Imagery and Mapping Agency (2000), "Department of Defense World Geodetic System 1984", NIMA TR8350.2, 3rd edition (the ellipsoid).
//! - Lieske J.H., Lederle T., Fricke W., Morando B. (1977), "Expressions for the precession quantities based upon the IAU (1976) system of
//!   astronomical constants", A&A 58:1-16 (zeta, z and theta; the target's precession).

/// A site on the Earth: geodetic latitude and east longitude in degrees, height above the ellipsoid in metres.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Site {
    pub lat_deg: f64,
    /// East positive (the FITS `SITELONG` convention).
    pub lon_deg: f64,
    pub height_m: f64,
}

/// A direction on the sky: right ascension and declination in degrees, equator and equinox of J2000.0.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct RaDec {
    pub ra_deg: f64,
    pub dec_deg: f64,
}

/// The Sun and the Moon as one site sees them at one instant.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct SkyState {
    /// The Sun's geometric altitude, degrees.
    pub sun_alt_deg: f64,
    /// The Moon's topocentric geometric altitude (its centre), degrees.
    pub moon_alt_deg: f64,
    /// The Moon's illuminated fraction, 0 (new) to 1 (full).
    pub moon_illuminated: f64,
}

/// J2000.0 as a Julian Date.
const J2000: f64 = 2_451_545.0;
/// The WGS 84 ellipsoid: equatorial radius (m) and flattening.
const WGS84_A: f64 = 6_378_137.0;
const WGS84_F: f64 = 1.0 / 298.257_223_563;

/// The Julian Date of a calendar date and time (UTC). Fliegel and Van Flandern's formula gives the day number at noon; Fortran's truncating integer
/// division is Rust's `/` on `i64`.
pub fn julian_date(year: i64, month: i64, day: i64, hour: i64, minute: i64, second: f64) -> f64 {
    let a = (month - 14) / 12;
    let jdn = day - 32_075 + 1_461 * (year + 4_800 + a) / 4 + 367 * (month - 2 - a * 12) / 12 - 3 * ((year + 4_900 + a) / 100) / 4;
    jdn as f64 - 0.5 + (hour as f64 + (minute as f64 + second / 60.0) / 60.0) / 24.0
}

/// The Julian Date (UTC) of an ISO 8601 date and time as FITS writes `DATE-OBS`: `YYYY-MM-DDThh:mm:ss[.fff]`, a space allowed for the `T`,
/// optionally ending in `Z` or a `+hh:mm` / `-hh:mm` offset (applied). `None` for a date with no time (the instant is unknown) or text that is not one,
/// and for any text with a non-ASCII character: a date is ASCII, and the parser slices the text at byte offsets, which would panic inside a multi-byte
/// character (a catalog's or a header's text is UTF-8).
pub fn julian_date_iso(text: &str) -> Option<f64> {
    let s = text.trim().trim_matches('\'').trim();
    if !s.is_ascii() || s.len() < 19 {
        return None;
    }
    let (date, rest) = s.split_at(10);
    let mut dp = date.split('-');
    let year: i64 = dp.next()?.parse().ok()?;
    let month: i64 = dp.next()?.parse().ok()?;
    let day: i64 = dp.next()?.parse().ok()?;
    if dp.next().is_some() || !(1..=12).contains(&month) || !(1..=31).contains(&day) {
        return None;
    }
    let rest = rest.strip_prefix('T').or_else(|| rest.strip_prefix(' '))?;
    // the zone: Z, or an offset after the seconds
    let (clock, offset_min) = if let Some(c) = rest.strip_suffix('Z') {
        (c, 0i64)
    } else if rest.len() > 8 && (rest[8..].contains('+') || rest[8..].contains('-')) {
        let k = 8 + rest[8..].find(['+', '-'])?;
        let (c, z) = rest.split_at(k);
        let sign = if z.starts_with('-') { -1 } else { 1 };
        let mut zp = z[1..].split(':');
        let zh: i64 = zp.next()?.parse().ok()?;
        let zm: i64 = zp.next().map_or(Some(0), |v| v.parse().ok())?;
        (c, sign * (zh * 60 + zm))
    } else {
        (rest, 0)
    };
    let mut cp = clock.split(':');
    let hour: i64 = cp.next()?.parse().ok()?;
    let minute: i64 = cp.next()?.parse().ok()?;
    let second: f64 = cp.next()?.parse().ok()?;
    if cp.next().is_some() || !(0..=23).contains(&hour) || !(0..=59).contains(&minute) || !(0.0..61.0).contains(&second) {
        return None;
    }
    // local time = UTC + offset
    Some(julian_date(year, month, day, hour, minute, second) - offset_min as f64 / 1_440.0)
}

/// An angle in degrees written as a number or sexagesimally (`+34 55 59.9`, `34:55:59.9`, `-032d55m`): degrees, minutes, seconds with one sign.
pub fn parse_angle(text: &str) -> Option<f64> {
    let s = text.trim().trim_matches('\'').trim();
    if s.is_empty() {
        return None;
    }
    if let Ok(v) = s.parse::<f64>() {
        return v.is_finite().then_some(v);
    }
    let neg = s.starts_with('-');
    let body = s.trim_start_matches(['+', '-']);
    let parts: Vec<f64> = body
        .split(|c: char| c == ' ' || c == ':' || c == 'd' || c == 'm' || c == 's' || c == '\'' || c == '"')
        .filter(|p| !p.is_empty())
        .map(|p| p.parse::<f64>())
        .collect::<Result<_, _>>()
        .ok()?;
    if parts.is_empty() || parts.len() > 3 {
        return None;
    }
    let v = parts.iter().zip([1.0, 60.0, 3_600.0]).map(|(p, d)| p / d).sum::<f64>();
    let v = if neg { -v } else { v };
    v.is_finite().then_some(v)
}

/// Greenwich mean sidereal time in degrees [0, 360) at the Julian Date `jd` (UT1), Aoki et al. (1982):
/// GMST = 24110.54841 s + 8640184.812866 s T + 0.093104 s T^2 - 6.2e-6 s T^3 at 0h UT1, plus the elapsed UT1 day times the ratio of sidereal to
/// solar time. In one expression over the Julian Date (T in Julian centuries from J2000.0 of UT1): the day's 86400 s x 36525 = 876600 h added to
/// the linear term and the 0h epoch moved to noon (24110.54841 + 43200 = 67310.54841).
pub fn gmst_deg(jd: f64) -> f64 {
    let t = (jd - J2000) / 36_525.0;
    let secs = 67_310.548_41 + (876_600.0 * 3_600.0 + 8_640_184.812_866) * t + 0.093_104 * t * t - 6.2e-6 * t * t * t;
    (secs / 240.0).rem_euclid(360.0)
}

fn sin_d(x: f64) -> f64 {
    x.to_radians().sin()
}

fn cos_d(x: f64) -> f64 {
    x.to_radians().cos()
}

/// The Sun's geocentric unit vector in the equator and equinox of date, and the obliquity of date (radians).
fn sun_vector(jd: f64) -> ([f64; 3], f64) {
    let n = jd - J2000;
    let l = 280.460 + 0.985_647_4 * n;
    let g = 357.528 + 0.985_600_3 * n;
    let lambda = (l + 1.915 * sin_d(g) + 0.020 * sin_d(2.0 * g)).to_radians();
    let eps = (23.439 - 0.000_000_4 * n).to_radians();
    ([lambda.cos(), eps.cos() * lambda.sin(), eps.sin() * lambda.sin()], eps)
}

/// The Moon's geocentric position in Earth radii, equator and equinox of date (`eps` the obliquity, radians).
fn moon_vector(jd: f64, eps: f64) -> [f64; 3] {
    let t = (jd - J2000) / 36_525.0;
    let lambda = 218.32 + 481_267.881 * t + 6.29 * sin_d(135.0 + 477_198.87 * t) - 1.27 * sin_d(259.3 - 413_335.36 * t)
        + 0.66 * sin_d(235.7 + 890_534.22 * t)
        + 0.21 * sin_d(269.9 + 954_397.74 * t)
        - 0.19 * sin_d(357.5 + 35_999.05 * t)
        - 0.11 * sin_d(186.5 + 966_404.03 * t);
    let beta = 5.13 * sin_d(93.3 + 483_202.02 * t) + 0.28 * sin_d(228.2 + 960_400.89 * t)
        - 0.28 * sin_d(318.3 + 6_003.15 * t)
        - 0.17 * sin_d(217.6 - 407_332.21 * t);
    let parallax = 0.950_8
        + 0.051_8 * cos_d(135.0 + 477_198.87 * t)
        + 0.009_5 * cos_d(259.3 - 413_335.36 * t)
        + 0.007_8 * cos_d(235.7 + 890_534.22 * t)
        + 0.002_8 * cos_d(269.9 + 954_397.74 * t);
    let r = 1.0 / sin_d(parallax);
    let (lam, bet) = (lambda.to_radians(), beta.to_radians());
    let l = bet.cos() * lam.cos();
    let m = eps.cos() * bet.cos() * lam.sin() - eps.sin() * bet.sin();
    let n = eps.sin() * bet.cos() * lam.sin() + eps.cos() * bet.sin();
    [r * l, r * m, r * n]
}

/// The observer's geocentric position in Earth (equatorial) radii at local sidereal time `lst` (radians): (rho cos phi' cos lst, rho cos phi' sin lst,
/// rho sin phi').
fn observer_vector(site: &Site, lst: f64) -> [f64; 3] {
    let phi = site.lat_deg.to_radians();
    let ba = 1.0 - WGS84_F;
    let u = (ba * phi.tan()).atan();
    let h = if site.height_m.is_finite() { site.height_m / WGS84_A } else { 0.0 };
    let rho_sin = ba * u.sin() + h * phi.sin();
    let rho_cos = u.cos() + h * phi.cos();
    [rho_cos * lst.cos(), rho_cos * lst.sin(), rho_sin]
}

/// The geometric altitude (degrees) of the direction `v` (equator and equinox of date) at latitude `phi` and local sidereal time `lst` (radians).
fn altitude(v: [f64; 3], phi: f64, lst: f64) -> f64 {
    let r = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    let ra = v[1].atan2(v[0]);
    let dec = (v[2] / r).clamp(-1.0, 1.0).asin();
    let ha = lst - ra;
    (phi.sin() * dec.sin() + phi.cos() * dec.cos() * ha.cos()).clamp(-1.0, 1.0).asin().to_degrees()
}

/// The Sun's altitude, the Moon's topocentric altitude and its illuminated fraction for `site` at the Julian Date `jd_utc`.
pub fn sky_state(jd_utc: f64, site: &Site) -> SkyState {
    let (sun, eps) = sun_vector(jd_utc);
    let moon_geo = moon_vector(jd_utc, eps);
    let lst = (gmst_deg(jd_utc) + site.lon_deg).rem_euclid(360.0).to_radians();
    let obs = observer_vector(site, lst);
    let moon = [moon_geo[0] - obs[0], moon_geo[1] - obs[1], moon_geo[2] - obs[2]];
    let phi = site.lat_deg.to_radians();
    let mr = (moon[0] * moon[0] + moon[1] * moon[1] + moon[2] * moon[2]).sqrt();
    // elongation psi seen by the observer; phase angle i = 180 - psi, k = (1 + cos i) / 2 = (1 - cos psi) / 2
    let cos_psi = ((moon[0] * sun[0] + moon[1] * sun[1] + moon[2] * sun[2]) / mr).clamp(-1.0, 1.0);
    SkyState {
        sun_alt_deg: altitude(sun, phi, lst),
        moon_alt_deg: altitude(moon, phi, lst),
        moon_illuminated: 0.5 * (1.0 - cos_psi),
    }
}

/// A J2000.0 right ascension and declination (degrees) carried to the mean equator and equinox of the date `jd` by the IAU 1976 precession
/// (Lieske et al. 1977): zeta, z and theta in arcseconds, polynomials in Julian centuries `t` from J2000.0. Returns (ra, dec) in degrees,
/// the right ascension in [0, 360).
fn precess_j2000(ra_deg: f64, dec_deg: f64, jd: f64) -> (f64, f64) {
    let t = (jd - J2000) / 36_525.0;
    let zeta = ((2_306.218_1 * t + 0.301_88 * t * t + 0.017_998 * t * t * t) / 3_600.0).to_radians();
    let z = (2_306.218_1 * t + 1.094_68 * t * t + 0.018_203 * t * t * t) / 3_600.0;
    let theta = ((2_004.310_9 * t - 0.426_65 * t * t - 0.041_833 * t * t * t) / 3_600.0).to_radians();
    let (a, d) = (ra_deg.to_radians(), dec_deg.to_radians());
    let aa = d.cos() * (a + zeta).sin();
    let bb = theta.cos() * d.cos() * (a + zeta).cos() - theta.sin() * d.sin();
    let cc = theta.sin() * d.cos() * (a + zeta).cos() + theta.cos() * d.sin();
    ((aa.atan2(bb).to_degrees() + z).rem_euclid(360.0), cc.clamp(-1.0, 1.0).asin().to_degrees())
}

/// The geometric altitude (degrees) of a target (J2000.0) at `site` at the Julian Date `jd_utc`: the position precessed to the date, then the
/// altitude by the hour angle from the Greenwich mean sidereal time and the east longitude.
pub fn target_altitude_deg(jd_utc: f64, site: &Site, target: &RaDec) -> f64 {
    let (ra, dec) = precess_j2000(target.ra_deg, target.dec_deg, jd_utc);
    altitude_of_date(jd_utc, site, ra, dec)
}

/// The altitude of a position given on the equator and equinox of the date (degrees).
fn altitude_of_date(jd: f64, site: &Site, ra_deg: f64, dec_deg: f64) -> f64 {
    let lst = (gmst_deg(jd) + site.lon_deg).rem_euclid(360.0).to_radians();
    let phi = site.lat_deg.to_radians();
    let ha = lst - ra_deg.to_radians();
    let d = dec_deg.to_radians();
    (phi.sin() * d.sin() + phi.cos() * d.cos() * ha.cos()).clamp(-1.0, 1.0).asin().to_degrees()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn julian_dates_of_known_instants() {
        // J2000.0 = 2000-01-01 12:00 TT; as a UTC calendar instant the formula's 12:00 is JD 2451545.0 exactly
        assert_eq!(julian_date(2000, 1, 1, 12, 0, 0.0), 2_451_545.0);
        // the Unix epoch
        assert_eq!(julian_date(1970, 1, 1, 0, 0, 0.0), 2_440_587.5);
        // a leap day and the day after it
        assert_eq!(julian_date(2024, 3, 1, 0, 0, 0.0) - julian_date(2024, 2, 28, 0, 0, 0.0), 2.0);
        let iso = julian_date_iso("2024-09-01T02:12:41.747").unwrap();
        assert!((iso - julian_date(2024, 9, 1, 2, 12, 41.747)).abs() < 1e-9);
        // an offset is applied: 05:12:41 at +03:00 is 02:12:41 UTC
        assert!((julian_date_iso("2024-09-01T05:12:41.747+03:00").unwrap() - iso).abs() < 1e-9);
        assert!((julian_date_iso("'2024-09-01 02:12:41.747Z'").unwrap() - iso).abs() < 1e-9);
        // no time, or not a date: unknown
        assert!(julian_date_iso("2024-09-01").is_none());
        assert!(julian_date_iso("").is_none());
        assert!(julian_date_iso("2024-13-01T00:00:00").is_none());
        assert!(julian_date_iso("yesterday at nine pm").is_none());
    }

    /// A date is ASCII: text with a multi-byte character gives `None` and never a panic from the byte-offset slicing (an `é` at byte 9 to 10 sat across
    /// the split of the date from the time; another at the seconds sat across the zone search).
    #[test]
    fn non_ascii_text_is_no_date_and_never_a_panic() {
        assert!(julian_date_iso("2024-09-0\u{e9}T00:00:00").is_none());
        assert!(julian_date_iso("2024-09-01T00:00:0\u{e9}").is_none());
        assert!(julian_date_iso("2024-09-01T00:00:00\u{2212}03:00").is_none());
        assert!(julian_date_iso("\u{e9}\u{e9}\u{e9}\u{e9}\u{e9}\u{e9}\u{e9}\u{e9}\u{e9}\u{e9}\u{e9}").is_none());
        assert!(julian_date_iso("2024-09-01T00:00:00").is_some());
    }

    #[test]
    fn angles_read_as_numbers_or_sexagesimal() {
        assert_eq!(parse_angle("34.5"), Some(34.5));
        assert!((parse_angle("+34 55 59.999").unwrap() - (34.0 + 55.0 / 60.0 + 59.999 / 3600.0)).abs() < 1e-12);
        assert!((parse_angle("-32:55:05").unwrap() + (32.0 + 55.0 / 60.0 + 5.0 / 3600.0)).abs() < 1e-12);
        assert_eq!(parse_angle(""), None);
        assert_eq!(parse_angle("north"), None);
    }

    #[test]
    fn sidereal_time_at_j2000() {
        // GMST at 2000-01-01 12:00 UT1 is 18h 41m 50.54841s = 280.46061837 degrees
        assert!((gmst_deg(J2000) - 280.460_618_375).abs() < 1e-6, "{}", gmst_deg(J2000));
    }

    #[test]
    fn the_sun_at_a_solstice_noon_and_midnight() {
        // 2024-06-20 20:51 UTC is the June solstice: declination +23.44; at Greenwich the Sun's noon altitude on that day is 90 - 51.48 + 23.44
        let site = Site { lat_deg: 51.4769, lon_deg: 0.0, height_m: 0.0 };
        let noon = julian_date(2024, 6, 20, 12, 1, 30.0);
        let s = sky_state(noon, &site);
        assert!((s.sun_alt_deg - (90.0 - 51.4769 + 23.43)).abs() < 0.1, "{}", s.sun_alt_deg);
        let midnight = julian_date(2024, 6, 21, 0, 1, 30.0);
        let s = sky_state(midnight, &site);
        assert!((s.sun_alt_deg - (23.43 - (90.0 - 51.4769))).abs() < 0.1, "{}", s.sun_alt_deg);
    }

    #[test]
    fn the_moon_full_and_new() {
        // full moon 2024-09-18 02:34 UTC, new moon 2024-10-02 18:49 UTC (the dates of that month's lunar and solar eclipses)
        let site = Site { lat_deg: 34.93, lon_deg: 32.918, height_m: 300.0 };
        let full = sky_state(julian_date(2024, 9, 18, 2, 34, 0.0), &site);
        assert!(full.moon_illuminated > 0.995, "{}", full.moon_illuminated);
        let new = sky_state(julian_date(2024, 10, 2, 18, 49, 0.0), &site);
        assert!(new.moon_illuminated < 0.005, "{}", new.moon_illuminated);
        // the full Moon stands opposite the Sun: near local midnight (00:30 at UTC+3) the Sun is far down and the Moon high
        let night = sky_state(julian_date(2024, 9, 17, 21, 30, 0.0), &site);
        assert!(night.sun_alt_deg < -45.0 && night.moon_alt_deg > 40.0, "{night:?}");
    }

    /// Four of V1a's frames against astropy's builtin ephemeris (`detect-bench/v1/ephem.tsv`: sun and moon altitude to 0.01 degree, the fraction
    /// to 0.001), at DATE-OBS, at the frame's site, 300 m. The bounds are 0.02 degree (Sun), 0.2 degree (Moon) and 0.002 (fraction): the rows are
    /// rounded to 0.01 degree, so the tighter bounds the plan drew from the diag branch's own values (0.012, 0.156, 0.0014) would be fragile here.
    #[test]
    fn the_ephemeris_matches_astropy_on_v1b_rows() {
        let rows = [
            ("2024-09-01T02:22:20.298", 34.933_333_333_333_3, 32.918_055_555_555_6, -12.49, 8.86, 0.035),
            ("2025-09-14T01:10:05.991", 34.933_649_333_333_3, 32.918_174_166_666_7, -28.39, 62.44, 0.541),
            ("2024-09-08T02:22:33.526", 34.9333, 32.918_363_888_888_9, -13.60, -66.13, 0.212),
            ("2025-08-24T02:12:47.453", 34.9333, 32.918_363_888_888_9, -12.93, -22.96, 0.009),
        ];
        for (t, lat, lon, sun, moon, k) in rows {
            let s = sky_state(julian_date_iso(t).unwrap(), &Site { lat_deg: lat, lon_deg: lon, height_m: 300.0 });
            assert!((s.sun_alt_deg - sun).abs() < 0.02, "{t}: sun {} vs {sun}", s.sun_alt_deg);
            assert!((s.moon_alt_deg - moon).abs() < 0.2, "{t}: moon {} vs {moon}", s.moon_alt_deg);
            assert!((s.moon_illuminated - k).abs() < 0.002, "{t}: fraction {} vs {k}", s.moon_illuminated);
        }
    }
    /// The four rows of `four_frames_agree_with_astropy` at the diag branch's own values (3aaab3a's reference run, the owner's V1b table):
    /// the port equals them within 1e-9 degrees (bit for bit on macOS only, so never `==`).
    #[test]
    fn the_ephemeris_equals_the_record_within_1e_9() {
        // (jd, lat, lon, sun_alt, moon_alt, moon_illuminated) as the pinned reference printed them at height 300 m
        let rows = [
            (2_460_554.598_846_041_6, 34.933_333_333_333_3, 32.918_055_555_555_6, -12.489_564_346_138_07, 8.918_621_672_355_705, 0.034_905_340_041_196),
            (2_460_932.548_680_451_2, 34.933_649_333_333_3, 32.918_174_166_666_7, -28.382_185_181_688_985, 62.477_865_151_912_87, 0.541_374_497_264_763),
            (2_460_561.598_999_143_6, 34.9333, 32.918_363_888_888_9, -13.597_828_621_643_897, -66.209_934_013_862_75, 0.212_541_069_490_029_77),
            (2_460_911.592_215_891, 34.9333, 32.918_363_888_888_9, -12.928_740_317_380_937, -22.912_093_287_357_31, 0.008_709_212_253_670_107),
        ];
        for (jd, lat, lon, sun, moon, k) in rows {
            let s = sky_state(jd, &Site { lat_deg: lat, lon_deg: lon, height_m: 300.0 });
            assert!((s.sun_alt_deg - sun).abs() < 1e-9, "sun {} vs {sun}", s.sun_alt_deg);
            assert!((s.moon_alt_deg - moon).abs() < 1e-9, "moon {} vs {moon}", s.moon_alt_deg);
            assert!((s.moon_illuminated - k).abs() < 1e-9, "fraction {} vs {k}", s.moon_illuminated);
        }
    }

    /// Five frames of the owner's catalog against astropy's ICRS to AltAz transform (no refraction, height 0): (jd, lat, lon, ra, dec, alt).
    const TARGET_ROWS: [(f64, f64, f64, f64, f64, f64); 5] = [
        (2_460_967.618_393_321_5, 34.93, 32.91, 56.246_489_836_546_5, 24.201_747_432_571_3, 48.387_695_930_633_91),
        (2_460_974.161_729_028, 34.933_382_833_333_3, 32.918_092_055_555_6, 231.969_208_977_751, 18.673_828_125, 24.044_806_040_439_29),
        (2_460_582.520_887_708_3, 34.933_382_833_333_3, 32.918_092_055_555_6, 312.835_364_504_659, 60.201_210_937_5, 27.183_588_158_328_32),
        (2_460_974.230_994_444_3, 34.93, 32.91, 23.427_400_376_659_5, 30.664_106_111_060_1, 45.506_866_893_251_22),
        (2_460_270.370_718_449, 34.800_049_5, 32.397_536_5, 38.840_386_929_6, 61.787_265_625, 62.530_720_386_751_554),
    ];

    #[test]
    fn target_altitude_matches_the_reference_table() {
        for (jd, lat, lon, ra, dec, alt) in TARGET_ROWS {
            let got = target_altitude_deg(jd, &Site { lat_deg: lat, lon_deg: lon, height_m: 0.0 }, &RaDec { ra_deg: ra, dec_deg: dec });
            assert!((got - alt).abs() < 0.05, "jd {jd}: {got} vs astropy {alt}");
            // the site's height does not enter
            let high = target_altitude_deg(jd, &Site { lat_deg: lat, lon_deg: lon, height_m: 1_480.0 }, &RaDec { ra_deg: ra, dec_deg: dec });
            assert_eq!(got, high);
        }
    }

    #[test]
    fn target_altitude_precesses_to_the_date() {
        // the first row: the J2000 position read as if it were the date's reads 0.35 degrees off; the precession brings it to astropy's
        let (jd, lat, lon, ra, dec, alt) = TARGET_ROWS[0];
        let site = Site { lat_deg: lat, lon_deg: lon, height_m: 0.0 };
        let without = altitude_of_date(jd, &site, ra, dec);
        assert!((without - alt).abs() > 0.3, "without the precession {without} vs {alt}");
        let with = target_altitude_deg(jd, &site, &RaDec { ra_deg: ra, dec_deg: dec });
        assert!((with - alt).abs() < 0.01, "{with} vs {alt}");
        // at J2000.0 itself the angles are zero: the position is unchanged
        let (r, d) = precess_j2000(123.456, -45.0, J2000);
        assert!((r - 123.456).abs() < 1e-9 && (d + 45.0).abs() < 1e-9, "{r} {d}");
    }
}
