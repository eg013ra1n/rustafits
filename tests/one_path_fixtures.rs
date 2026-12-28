//! The one star path against the record, on three small committed fixtures (plan one-yardstick Task 7c; spec section 8.2).
//!
//! `tests/fixtures/one_path/` holds a 512 x 512 mono, a 512 x 512 OSC crop and a 512 x 512 RAW crop of lab frames, and the
//! outputs of the pinned lab probe (`oy_probe-3aaab3a`, run at the flags of record) on them at N 1 000 000 and N 20:
//! `expected-N<n>.tsv` is the probe's summary table (all frames), `expected_dumps/<set>-N<n>/` its per-star dumps. The
//! first two are BITPIX -32 files with an `EGAIN` (a calibrated frame, `v1_domain cal`, `gain_src header`); the third,
//! `mono_raw_lab_512`, is the lab generator's integer-ADU frame (BITPIX 16, BZERO 32768, a bias pedestal near 3277 ADU)
//! with NO `EGAIN`: a raw frame whose gain is the frame's own estimate (`v1_domain raw`, `gain_src cells`), the path of
//! the V2 frames (Task 7z, Task 7c review finding 3). The expected files are the
//! PROBE's, never the port's own output (ruling 7a-IDENTITY): the record is the truth.
//!
//! - `the_one_path_reproduces_the_record_on_the_fixtures`: `star_dump`'s own measurement and formatting of both fixtures
//!   at both N equals the probe's files, the dumps by the port's contract (ruling 7a-IDENTITY: on every row `seed_x`,
//!   `seed_y`, `reason` and `cand`; on an accepted row the fit's columns, the exact columns, the voter, block, Gaussian and
//!   saturated status; on an accepted voter row `sig_cov`) and every summary column the port writes, to 1e-9: the digits
//!   past that are the platform's libm. Since Athenaeum issue #143 the test states the gain the record read off the frame's
//!   cells ([`RECORD_GAIN`]), and leaves out the fits of [`ANGLE_STARS`] and the frame figures they take part in.
//! - `the_fixture_bits_are_pinned_per_platform`: an FNV-1a 64 digest of every `to_bits` of every `StarFit` field, every
//!   outcome field, every aggregate (weights and flags included) and every field of the `PlaneMeasurement` (sky, noise,
//!   detection report, refusal counts, clip floor, `rho`, shot spread), per fixture and N, in rows keyed `<arch>-<os>`
//!   (as `starloom/tests/stage_goldens.rs` keeps its rows). A platform with no row checks that two runs agree and prints
//!   the row it would record; the Linux and Windows rows come from CI logs (Task 9).
//!
//! The disc sums ([`StarFit::ap`], Athenaeum issue #82) are in no digest (their slot holds the NaN it was recorded with);
//! `photometry`'s tests hold them to a brute-force sum.

#[path = "../examples/star_dump.rs"]
#[allow(dead_code, unused)]
mod star_dump;

use std::collections::HashMap;
use std::path::PathBuf;

use astroimage::star_measure::{FrameAggregates, GainSource, NoiseModel, PlaneMeasurement, RefusalReason, Seed, SeedOutcome, SkyLevel, StarFit, StarFlags};

const LIMITS: [usize; 2] = [1_000_000, 20];
const SETS: [&str; 3] = ["mono_lab_512", "osc_lab_512", "mono_raw_lab_512"];
/// The fixtures that are calibrated planes (float files): their fits read the noise by position (Athenaeum issue #42).
const CALIBRATED_SETS: [&str; 2] = ["mono_lab_512", "osc_lab_512"];

fn dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests").join("fixtures").join("one_path")
}

fn measure(set: &str, n: usize) -> star_dump::FrameRun {
    measure_at(set, n, None)
}

/// [`measure`] at a stated gain, for the raw fixture.
fn measure_at(set: &str, n: usize, gain: Option<f64>) -> star_dump::FrameRun {
    let fits = dir().join(format!("{set}.fits"));
    match star_dump::measure_file(set, fits.to_str().unwrap(), None, gain, "cli", n, false, None).expect("the table has a column for every refusal") {
        star_dump::Measured::Run(r) => *r,
        _ => panic!("{set}: the fixture was skipped"),
    }
}

/// A tab separated table: its header and its rows.
fn parse_tsv(text: &str) -> (Vec<String>, Vec<Vec<String>>) {
    let mut lines = text.lines().filter(|l| !l.is_empty());
    let head: Vec<String> = lines.next().expect("a header").split('\t').map(String::from).collect();
    (head, lines.map(|l| l.split('\t').map(String::from).collect()).collect())
}

fn col(head: &[String], name: &str) -> usize {
    head.iter().position(|c| c == name).unwrap_or_else(|| panic!("column {name} missing"))
}

/// The probe's columns the port does not write (the timings and the production path's, trail R^2 and the finite-HFR count).
/// A seed the per-star clipped-star test flagged and the driver fitted apart for the list (Athenaeum #35): flagged,
/// never a candidate, never visited. The record was made before #35, when every such seed of the fixtures (each sits on
/// a tie) was an unvisited non-candidate.
fn apart(o: &SeedOutcome) -> bool {
    o.fit.flags.saturated() && !o.candidate && !o.visited
}

/// `pm` as the record saw it (before Athenaeum #35): each seed fitted apart is the unvisited non-candidate it was, and
/// the refusal and solver counts are without its fit. Nothing else is touched, so a digest of it equal to the pin says
/// that the voters, the frame figures and every other fit did not move.
fn before_35(pm: &PlaneMeasurement) -> PlaneMeasurement {
    let mut out = pm.clone();
    let Some(template) =
        pm.stars.iter().find(|o| o.reason == Some(RefusalReason::Unfitted) && !o.candidate && !o.visited && !apart(o))
    else {
        assert!(!pm.stars.iter().any(apart), "a seed fitted apart and no unvisited non-candidate to stand for it");
        return out;
    };
    for (o, src) in out.stars.iter_mut().zip(&pm.stars) {
        if !apart(src) {
            continue;
        }
        if let Some(r) = src.reason {
            let n = out.refused.by_reason.get_mut(&r).expect("the refusal is counted");
            *n -= 1;
            if *n == 0 {
                out.refused.by_reason.remove(&r);
            }
        }
        *out.refused.by_reason.entry(RefusalReason::Unfitted).or_insert(0) += 1;
        out.lm_iters -= src.lm_iters;
        out.lm_evals -= src.lm_evals;
        *o = SeedOutcome { seed: src.seed, ..template.clone() };
    }
    out
}

/// The summary columns the seeds fitted apart move (Athenaeum #35), with what they add to each, from `pm`.
fn apart_deltas(pm: &PlaneMeasurement) -> HashMap<String, i64> {
    let mut d: HashMap<String, i64> = HashMap::new();
    for o in pm.stars.iter().filter(|o| apart(o)) {
        *d.entry("oy_accepted".into()).or_default() += i64::from(o.accepted());
        *d.entry("oy_fitted".into()).or_default() += i64::from(o.fitted);
        *d.entry("lm_iters".into()).or_default() += o.lm_iters as i64;
        *d.entry("lm_evals".into()).or_default() += o.lm_evals as i64;
        *d.entry("r_Unfitted".into()).or_default() -= 1;
        if let Some(r) = o.reason {
            let n = r.name();
            let name = n[..1].to_uppercase() + &n[1..];
            *d.entry(format!("r_{name}")).or_default() += 1;
        }
    }
    d
}

/// The port's columns the record cannot have (Athenaeum #35's refusal of a clipped core).
fn new_since_record(c: &str) -> bool {
    c == "r_MostlySaturated"
}

fn not_written(c: &str) -> bool {
    c.starts_with("prod_") || c.starts_with("ms_") || matches!(c, "oy_ms" | "ratio" | "oy_trail_r2w" | "oy_s6_hfr_n")
}

const F_SAT: u32 = 1;
const F_VOTE: u32 = 16;
const F_GLIM: u32 = 512;
const ROW_COLS: [&str; 4] = ["seed_x", "seed_y", "reason", "cand"];
const ACCEPTED_COLS: [&str; 12] = ["x", "y", "fwhm_maj", "fwhm_min", "theta", "beta", "amp", "bg", "snr", "feff", "pre_snr", "weight"];
const EXACT_COLS: [&str; 4] = ["fmaj_x", "fmin_x", "beta_x", "feff_x"];

/// Which rows of the reference's dump the star limit's block visited: the candidates (`cand` 1) in list order up to and
/// including the ceil(N / 2)-th voter (every candidate when the voters never reach it).
fn ref_blocks(head: &[String], rows: &[Vec<String>], n: usize) -> Vec<bool> {
    let (cand, reason, flags) = (col(head, "cand"), col(head, "reason"), col(head, "flags"));
    let need = n.div_ceil(2);
    let (mut votes, mut done) = (0, false);
    rows.iter()
        .map(|r| {
            let inb = !done && r[cand] == "1";
            if inb && r[reason] == "ok" && r[flags].parse::<u32>().unwrap() & F_VOTE != 0 {
                votes += 1;
                if votes >= need {
                    done = true;
                }
            }
            inb
        })
        .collect()
}

/// The gain the record read off the raw fixture's cells with the stars in them. The scene was made with [`SCENE_GAIN`]; what is
/// read since Athenaeum issue #143 is held by `the_raw_fixture_reads_its_own_gain`.
const RECORD_GAIN: f64 = 0.0582697923035995;
/// The gain the raw fixture's scene was made with, e⁻/ADU.
const SCENE_GAIN: f64 = 0.763;
/// The seeds of the raw fixture whose solve ran into the limits the angle had until Athenaeum issue #143 (±10 rad). They are
/// nearly round, and their widths differ from the record's by up to 0.5 %.
const ANGLE_STARS: [(&str, &str); 4] = [("154.12", "43.21"), ("95.11", "338.77"), ("117.51", "176.41"), ("370.05", "280.32")];
/// The frame's columns those four take part in, and the word for where the gain came from.
const ANGLE_COLS: [&str; 11] =
    ["lm_iters", "lm_evals", "gain_src", "oy_frame", "v1_fwhm", "oy_hfr", "oy_snr_weight", "oy_psf_signal", "oy_trail_r2", "oy_s6_c", "v1_chi"];

/// Whether two cells say the same: as text, or as numbers to 1e-9.
fn same_cell(a: &str, b: &str) -> bool {
    a == b
        || matches!((a.parse::<f64>(), b.parse::<f64>()), (Ok(x), Ok(y)) if (x - y).abs() <= 1e-9 * x.abs().max(y.abs()))
}

/// The per-star contract of ruling 7a-IDENTITY between the probe's dump and the port's: the differing cells, named.
fn contract_diffs(reference: &str, ours: &str, n: usize) -> Vec<String> {
    let ((ha, ra), (hb, rb)) = (parse_tsv(reference), parse_tsv(ours));
    let mut out = Vec::new();
    for c in ROW_COLS.iter().chain(&ACCEPTED_COLS).chain(&EXACT_COLS).chain(&["flags", "sig_cov"]) {
        for (side, h) in [("reference", &ha), ("port", &hb)] {
            if !h.iter().any(|x| x == c) {
                out.push(format!("column {c} missing on the {side}"));
            }
        }
    }
    if !out.is_empty() {
        return out;
    }
    if ra.len() != rb.len() {
        return vec![format!("rows {} -> {}", ra.len(), rb.len())];
    }
    let blocks = ref_blocks(&ha, &ra, n);
    let block_b = hb.iter().position(|c| c == "block");
    let (fa, fb, rsa) = (col(&ha, "flags"), col(&hb, "flags"), col(&ha, "reason"));
    let cand_b = col(&hb, "cand");
    for (i, (x, y)) in ra.iter().zip(&rb).enumerate() {
        // a seed fitted apart (Athenaeum #35) is the record's unvisited non-candidate
        let flags_y = y[fb].parse::<u32>().unwrap();
        if flags_y & F_SAT != 0 && y[cand_b] == "0" && x[rsa] == "Unfitted" && x[col(&ha, "cand")] == "0" {
            for c in ["seed_x", "seed_y"] {
                if x[col(&ha, c)] != y[col(&hb, c)] {
                    out.push(format!("row {i}: {c}: {} -> {}", x[col(&ha, c)], y[col(&hb, c)]));
                }
            }
            continue;
        }
        let mut diff: Vec<String> = Vec::new();
        let same = |diff: &mut Vec<String>, c: &str| {
            let (a, b) = (&x[col(&ha, c)], &y[col(&hb, c)]);
            if !same_cell(a, b) {
                diff.push(format!("{c}: {a} -> {b}"));
            }
        };
        ROW_COLS.iter().for_each(|c| same(&mut diff, c));
        if x[rsa] == "ok" && ANGLE_STARS.contains(&(&x[col(&ha, "seed_x")], &x[col(&ha, "seed_y")])) {
            // its solve is another one now
        } else if x[rsa] == "ok" {
            ACCEPTED_COLS.iter().chain(&EXACT_COLS).for_each(|c| same(&mut diff, c));
            let (flags_a, flags_b) = (x[fa].parse::<u32>().unwrap(), y[fb].parse::<u32>().unwrap());
            let status_a = (flags_a & F_VOTE != 0, blocks[i], flags_a & F_GLIM != 0, flags_a & F_SAT != 0);
            let status_b = (flags_b & F_VOTE != 0, block_b.is_some_and(|b| y[b] == "1"), flags_b & F_GLIM != 0, flags_b & F_SAT != 0);
            if status_a != status_b {
                diff.push(format!("voter/block/gaussian/saturated: {status_a:?} -> {status_b:?}"));
            }
            if status_a.0 {
                same(&mut diff, "sig_cov");
            }
        }
        if !diff.is_empty() {
            out.push(format!("row {i} (seed {},{}): {}", x[col(&ha, "seed_x")], x[col(&ha, "seed_y")], diff.join("; ")));
        }
    }
    out
}

#[test]
fn the_one_path_reproduces_the_record_on_the_fixtures() {
    let mut failures = Vec::new();
    for n in LIMITS {
        let expected = std::fs::read_to_string(dir().join(format!("expected-N{n}.tsv"))).unwrap();
        let (ehead, erows) = parse_tsv(&expected);
        let ours_head = star_dump::table_header(false);
        let ours_head: Vec<String> = ours_head.trim_end().split('\t').map(String::from).collect();
        for c in ours_head.iter().filter(|c| !new_since_record(c)) {
            assert!(ehead.contains(c), "N {n}: the port writes column {c}, the probe's table has none");
        }
        for c in ehead.iter().filter(|c| !not_written(c)) {
            assert!(ours_head.contains(c), "N {n}: the probe's column {c} is not written and not in the list of left-out ones");
        }
        for set in SETS {
            // the record's calibrated rows read one noise for the plane; since Athenaeum issue #42 a calibrated plane's fits
            // read it by position, so those two fixtures no longer reproduce it (their bits are pinned below), and the raw
            // fixture, which does, is the one this test holds to the record
            if CALIBRATED_SETS.contains(&set) {
                continue;
            }
            let run = measure_at(set, n, Some(RECORD_GAIN));
            let cells: Vec<&str> = run.row.split('\t').collect();
            assert_eq!(cells.len(), ours_head.len(), "{set} N {n}: one cell per column");
            let want = erows.iter().find(|r| r[col(&ehead, "label")] == set).unwrap_or_else(|| panic!("{set}: no row in expected-N{n}.tsv"));
            let deltas = apart_deltas(&run.pm);
            for (ci, c) in ours_head.iter().enumerate() {
                if new_since_record(c) || ANGLE_COLS.contains(&c.as_str()) {
                    continue;
                }
                let w = &want[col(&ehead, c)];
                // the seeds fitted apart (Athenaeum #35) taken back out of the count
                let ours = match deltas.get(c.as_str()) {
                    Some(&d) => (cells[ci].parse::<i64>().expect("a count") - d).to_string(),
                    None => cells[ci].to_string(),
                };
                if !same_cell(&ours, w) {
                    failures.push(format!("{set} N {n} column {c}: {w} -> {}", cells[ci]));
                }
            }
            let file = star_dump::dump_file_name("cli", set, run.plane);
            let reference = std::fs::read_to_string(dir().join("expected_dumps").join(format!("{set}-N{n}")).join(&file)).unwrap();
            for d in contract_diffs(&reference, &run.dump, n) {
                failures.push(format!("{set} N {n} dump {file}: {d}"));
            }
        }
    }
    assert!(failures.is_empty(), "{} differing cells:\n{}", failures.len(), failures.join("\n"));
}

// ---------------------------------------------------------------------------------------------------------------------
// The bits, per platform

fn bits(v: f64) -> String {
    format!("{:016x}", v.to_bits())
}

fn opt_bits(v: Option<f64>) -> String {
    v.map_or_else(|| "none".to_string(), bits)
}

/// Every field of a fit, each float as its bits (a NaN's payload and sign count), the flags byte as it is. The destructuring
/// names every field: a field added to `StarFit` stops this compiling until it is listed.
/// The slot the 3 F aperture sum held until Athenaeum issue #82: the rows are recorded with NaN there.
const NO_SUM: f64 = f64::NAN;

fn fit_bits(f: &StarFit) -> Vec<String> {
    let StarFit {
        x,
        y,
        background,
        amplitude,
        fwhm_x,
        fwhm_y,
        fwtm_x,
        fwtm_y,
        theta,
        beta,
        residual,
        signal,
        area,
        peak5,
        sky_ring,
        sky_ring_sigma,
        sky_ring_n,
        snr,
        ap: _,
        hfr,
        flags,
        fwhm_eff,
        pre_snr,
        sigma_d,
        weight,
    } = *f;
    let mut out: Vec<String> = [
        x, y, background, amplitude, fwhm_x, fwhm_y, fwtm_x, fwtm_y, theta, beta, residual, signal, area, peak5, sky_ring, sky_ring_sigma, snr,
        NO_SUM, hfr, weight,
    ]
    .into_iter()
    .map(bits)
    .collect();
    out.push(sky_ring_n.to_string());
    out.push(flags.0.to_string());
    out.extend([fwhm_eff, pre_snr, sigma_d].into_iter().map(opt_bits));
    out
}

/// The fit of a list star with the ring pass's fields (`signal`, `area`, `sky_ring`, `sky_ring_sigma`,
/// `sky_ring_n`, `hfr`) set to what the one path's fit leaves in them, and `peak5` (Task 8z) set to NaN, what it
/// was when the row was recorded. The digest of the fixtures over this view is the digest of every OTHER field: it did not
/// move when the list's fits began to carry the ring pass's fields (Task 8y), nor when they began to carry `peak5` (8z).
fn without_ring_fields(f: &StarFit) -> StarFit {
    StarFit {
        signal: 0.0,
        area: 0.0,
        sky_ring: f64::NAN,
        sky_ring_sigma: f64::NAN,
        sky_ring_n: 0,
        hfr: f64::NAN,
        peak5: f64::NAN,
        ..*f
    }
}

/// The fit with `peak5` set to NaN, what the one path's fit left in it before Task 8z. The digest over this view is the
/// digest of every OTHER field of the fixtures.
fn without_peak5(f: &StarFit) -> StarFit {
    StarFit { peak5: f64::NAN, ..*f }
}

/// A view of a fit: what a digest reads of it.
type View = fn(&StarFit) -> StarFit;

fn whole(f: &StarFit) -> StarFit {
    *f
}

fn outcome_bits_of(o: &SeedOutcome, view: View) -> Vec<String> {
    let SeedOutcome {
        seed,
        reason,
        fit,
        candidate,
        visited,
        fitted,
        s_half,
        half,
        n_pix,
        n_clipped,
        theta_solved,
        lm_iters,
        lm_evals,
        chi2,
        chi2_pearson,
        dchi2,
        // the per-star saturation's clip and floor (Athenaeum #35) are inputs of the fits, not measured numbers
        sat_clip: _,
        sat_floor: _,
        maxima,
    } = o;
    let Seed { x, y, peak, flux } = *seed;
    let mut out: Vec<String> = [x, y, peak, flux, *s_half, *theta_solved, *chi2, *chi2_pearson, *dchi2].into_iter().map(bits).collect();
    out.push(format!("{reason:?} {candidate} {visited} {fitted} {half} {n_pix} {n_clipped} {lm_iters} {lm_evals}"));
    out.extend(fit_bits(&view(fit)));
    // only on a trail with pieces: the digest of a list without one is the one recorded before the field existed (Athenaeum #150)
    if *maxima != 1 {
        out.push(maxima.to_string());
    }
    out
}

fn frame_bits(f: &FrameAggregates, with_elongation: bool) -> Vec<String> {
    let FrameAggregates {
        voters,
        fwhm_px,
        fwhm_prepixel_px,
        beta,
        eccentricity,
        shape_n,
        shape_cov,
        hfr_median,
        snr_median,
        flux_median,
        peak_median,
        snr_weight,
        psf_signal,
        extended_seeds,
        extended_share,
        chi,
        chi_n,
        top_axis,
        top_n,
        elongation_px,
        // in the whole digest alone ([`bits_of`])
        second_image_light: _,
    } = f;
    let mut out: Vec<String> =
        [fwhm_px, fwhm_prepixel_px, beta, eccentricity, hfr_median, snr_median, flux_median, peak_median, snr_weight, psf_signal, chi, top_axis]
            .into_iter()
            .map(|v| opt_bits(*v))
            .collect();
    out.push(bits(*extended_share));
    out.push(format!("{voters} {shape_n} {shape_cov} {extended_seeds} {chi_n} {top_n}"));
    // last, and only when asked: the digest without it is the one recorded before the field existed (Athenaeum #29 part 2)
    if with_elongation {
        out.push(opt_bits(*elongation_px));
    }
    out
}

/// Every field of a measurement as bits: every outcome, the frame's figures, the plane's sky and noise, the detection's
/// report, the limit's counts, the refusal counts, the gain, the aperture correction and the list entry's inputs (the clip
/// floor, `rho` and the shot spread). The destructuring names every field: a field added to `PlaneMeasurement` stops this
/// compiling until it is listed. The detection report has a field the test cannot name (crate-private), so it goes in as
/// its `Debug` text, which prints every field of it and a float as its shortest round-trip digits (its own bits, a NaN's
/// payload apart).
fn bits_of(pm: &PlaneMeasurement) -> Vec<String> {
    let mut out = bits_of_with(pm, whole);
    // here alone: the digests that leave a field out were recorded before this one existed (Athenaeum #150)
    if pm.frame.second_image_light.is_some() {
        out.push(opt_bits(pm.frame.second_image_light));
    }
    out
}

/// [`bits_of`], with every list fit read through `view`.
fn bits_of_with(pm: &PlaneMeasurement, view: View) -> Vec<String> {
    bits_of_view(pm, view, true)
}

/// [`bits_of_with`], and the frame's `elongation_px` in the digest only when `with_elongation`.
fn bits_of_view(pm: &PlaneMeasurement, view: View, with_elongation: bool) -> Vec<String> {
    let PlaneMeasurement {
        stars,
        frame,
        noise,
        sky,
        // the domain's constant (Athenaeum issue #131), no measured number: named and not hashed
        working_scale: _,
        seeds,
        found,
        candidates,
        visited,
        whole,
        gain,
        gain_source,
        seed_extended,
        extended_seeds,
        detection,
        refused,
        lm_iters,
        lm_evals,
        aperture_correction,
        aperture_se,
        aperture_stars,
        reported_aperture_correction,
        reported_aperture_stars,
        reported_aperture_se,
        clip_floor,
        clip_evidence,
        // the saturation level is an input of the fits (Athenaeum #35): every fit's bits above carry its effect, and the
        // pins were recorded before the field existed, so it is named and not hashed
        sat_level: _,
        sat_evidence: _,
        rho,
        shot_spread,
        // the ring census is the Analysis entry's: the fixtures measure without it, and a measurement with it is the same bits but
        // these two (`the_ring_census_moves_no_measured_number`)
        ring_tested: _,
        rings: _,
        // the streak facts (Athenaeum #29) are counts over the outcomes' reasons, weights and seeds, all hashed above, and
        // the pins were recorded before the fields existed, so they are named and not hashed
        judged: _,
        streak_share: _,
        streak_cover: _,
        // the plane's noise by position (Athenaeum issue #42) is crate-private, so this pattern cannot name it; what it
        // does is in the fits' numbers hashed above (a calibrated plane's σ per star)
        ..
    } = pm;
    let mut out: Vec<String> = stars.iter().flat_map(|o| outcome_bits_of(o, view)).collect();
    out.extend(frame_bits(frame, with_elongation));
    let NoiseModel { sigma, source, m_star, n_star } = *noise;
    out.extend([sigma, m_star, n_star].map(bits));
    out.push(format!("{source:?}"));
    let SkyLevel { median, mad, median_mean_dev, location, scale, noise_scale_low, noise_scale_high } = *sky;
    out.extend([median, mad, median_mean_dev, location, scale, noise_scale_low, noise_scale_high].map(bits));
    out.push(format!("{seeds} {found} {candidates} {visited} {whole} {lm_iters} {lm_evals} {extended_seeds}"));
    out.push(format!("{} {:?}", bits(gain.unwrap_or(f64::INFINITY)), gain_source));
    out.push(seed_extended.iter().map(|&e| if e { '1' } else { '0' }).collect());
    // the pins were recorded when the counts still printed two keys that always read 0 (Athenaeum issue #75 removed them):
    // the text keeps them, so a pin moves only when a count does
    out.push(format!("RefusalCounts {{ by_reason: {:?}, not_selected: 0, trimmed: 0 }}", refused.by_reason));
    // the lines the measurement took out of the report (Athenaeum #150): empty by then, so no number
    out.push(format!("{detection:?}").replace(", lines: []", ""));
    out.extend([aperture_correction, aperture_se, reported_aperture_correction, reported_aperture_se].map(|v| opt_bits(*v)));
    out.push(format!("{aperture_stars:?} {reported_aperture_stars}"));
    out.push(format!("{} {clip_evidence}", opt_bits(*clip_floor)));
    out.push(rho.map_or_else(|| "none".to_string(), |r| r.iter().flatten().map(|v| bits(*v)).collect::<Vec<_>>().join(" ")));
    out.push(bits(*shot_spread));
    out
}

/// FNV-1a 64 (Fowler, Noll and Vo) over the strings, each followed by a newline.
fn fnv1a(parts: &[String]) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for p in parts {
        for b in p.bytes().chain(std::iter::once(b'\n')) {
            h ^= u64::from(b);
            h = h.wrapping_mul(0x0000_0100_0000_01b3);
        }
    }
    h
}

/// The digests of the fixtures at both N, in the order of `SETS` at N 1000000, then at N 20.
fn digests() -> Vec<u64> {
    LIMITS.iter().flat_map(|&n| SETS.iter().map(move |&s| fnv1a(&bits_of(&before_35(&measure(s, n).pm))))).collect()
}

/// The same digests over every field but the seven the ring pass fills ([`without_ring_fields`]), and without `elongation_px`
/// (recorded before it existed).
fn digests_but_ring() -> Vec<u64> {
    LIMITS.iter().flat_map(|&n| SETS.iter().map(move |&s| fnv1a(&bits_of_view(&before_35(&measure(s, n).pm), without_ring_fields, false)))).collect()
}

/// The same digests over every field but `peak5` ([`without_peak5`]), and without `elongation_px` (recorded before it existed).
fn digests_but_peak5() -> Vec<u64> {
    LIMITS.iter().flat_map(|&n| SETS.iter().map(move |&s| fnv1a(&bits_of_view(&before_35(&measure(s, n).pm), without_peak5, false)))).collect()
}

/// The same digests over every field but the frame's `elongation_px` (Athenaeum #29 part 2).
fn digests_but_elongation() -> Vec<u64> {
    LIMITS.iter().flat_map(|&n| SETS.iter().map(move |&s| fnv1a(&bits_of_view(&before_35(&measure(s, n).pm), whole, false)))).collect()
}

/// The same digests over every field but the two figures Athenaeum issue #139 repaired on a mosaic: the half-flux radii (the
/// stars' and the frame's) and the extended marks and their count.
fn digests_but_139() -> Vec<u64> {
    let digest = |set: &str, n: usize| {
        let mut pm = before_35(&measure(set, n).pm);
        pm.frame.hfr_median = None;
        pm.extended_seeds = 0;
        pm.frame.extended_seeds = 0;
        pm.frame.extended_share = 0.0;
        pm.seed_extended.fill(false);
        pm.detection.as_mut().expect("a detection report").extended.fill(false);
        let view = |f: &StarFit| StarFit { hfr: f64::NAN, flags: StarFlags(f.flags.0 & !StarFlags::EXTENDED.0), ..*f };
        fnv1a(&bits_of_view(&pm, view, true))
    };
    LIMITS.iter().flat_map(|&n| SETS.iter().map(move |&s| digest(s, n))).collect()
}

/// The pinned rows, keyed `<arch>-<os>`: every field of the measurement, at `MEASURE_VERSION` 18. Athenaeum issue #143 moved
/// all six: two stars of each calibrated fixture whose solve ran into a limit of the angle, and the raw fixture's gain
/// ([`RECORD_GAIN`]). Issue #150 moved the first two: they hold the figure `second_image_light` as well. The rows are copied from the test's own printed row on that platform, never computed by hand.
///
/// The x86_64-windows rows, here and in the four tables after it, are copied from the output of Athenaeum pipeline 619 (job
/// 2538, our Windows CI runner). On a platform without a row the test checks that two runs agree, and prints the row to record.
fn pinned() -> HashMap<&'static str, [u64; 6]> {
    // linrunner1 (Ubuntu 26.04, glibc 2.43); the dev Mac (macOS 27)
    HashMap::from([
        ("x86_64-linux", [0x1a49f7184e1d2679, 0xa148a99d280c757f, 0x6045fdedc327add0, 0x805040815bfeeccb, 0x4edc6a757b10d3fd, 0x4571e2deb0489f2a]),
        ("aarch64-macos", [0xebfab3dfbc2a535c, 0xd688d4f48ba933a1, 0x2e50114a55d2c445, 0xef29b7200b9bb896, 0x6a0d0fe37f4d4c90, 0xacbba7731c8c38a4]),
        ("x86_64-windows", [0x695bda021a031dca, 0xf3a3caa3b4fa325b, 0xc90046c904c36ce5, 0x4d3e38e9b0abd016, 0xd8e357b78dec5a3c, 0x42e3ffef9bb40c76]),
    ])
}

/// The rows of [`digests_but_ring`]: every field but the ring pass's seven. A change of those alone leaves these.
fn pinned_but_ring() -> HashMap<&'static str, [u64; 6]> {
    // linrunner1 (Ubuntu 26.04, glibc 2.43); the dev Mac (macOS 27)
    HashMap::from([
        ("x86_64-linux", [0xcbddccfd0919002f, 0x94868b283a114539, 0xd0b3516ae7d9d012, 0x75ca287a6e0896f6, 0xfbfb10c9d9dee2fa, 0xa3ba0d51d83f3c11]),
        ("aarch64-macos", [0x42132d468bd16ef0, 0x9c48fef7f87a307a, 0xfd23fcd94fa6fe39, 0xf7ec8fc3583da4d5, 0x22974bc4db4ff0e0, 0xf208a75749e68f29]),
        ("x86_64-windows", [0xa4359dc961a2202e, 0x10aeb4a761180579, 0x9ff6dec52d1f20ee, 0x98cbe94b557564eb, 0x45c0fedd7170e88f, 0xd9ed733d2d578dab]),
    ])
}

/// The rows of [`digests_but_peak5`]: every field but `peak5`. A change of it alone leaves these.
fn pinned_but_peak5() -> HashMap<&'static str, [u64; 6]> {
    // linrunner1 (Ubuntu 26.04, glibc 2.43); the dev Mac (macOS 27)
    HashMap::from([
        ("x86_64-linux", [0x0016a9dd42d6bd5e, 0x363751207ff38ca6, 0x17764dc925806ef3, 0xc9a2b6992195a062, 0xeffad6e957e71389, 0x0c8ac6a0c5ee654d]),
        ("aarch64-macos", [0x4e84d87f341b14bf, 0x5ae2da8f976b9b80, 0xecdd1d53700cf3ac, 0x0b40dc737aa65d54, 0x6d86c810a40060d3, 0x81fc3886b1a7cfcb]),
        ("x86_64-windows", [0x50a497d67d5d4408, 0xc4d6d3e216452be7, 0x0a39079ee2da10d2, 0x2eb3bd61fa29553b, 0x7ca669c767743402, 0x6d87407eebcdca39]),
    ])
}

/// The rows of [`digests_but_elongation`]: every field but the frame's `elongation_px`. A change of it alone leaves these.
fn pinned_but_elongation() -> HashMap<&'static str, [u64; 6]> {
    // linrunner1 (Ubuntu 26.04, glibc 2.43); the dev Mac (macOS 27)
    HashMap::from([
        ("x86_64-linux", [0x44720390cc4f5384, 0xc9a113ebc177d23a, 0x3d76256c5c82bb00, 0xe07cc688af2ca5fa, 0x817e3a5926203335, 0x19930a51b57ae1c8]),
        ("aarch64-macos", [0x14a231a751019f11, 0xf3fb3a04f05027a4, 0xf7d23f6d4b305ffb, 0x51a53f8ee7cdaa1c, 0x433248de26a4a2b7, 0x8b2adc69646726ba]),
        ("x86_64-windows", [0x0000e0c0fc9fc0ee, 0x9ee168c2f13b2e73, 0xdb60ecfe07dd0a55, 0xba1d0d0f437d6eb7, 0x95588cccdaa795ae, 0xf2326043309db7bc]),
    ])
}

/// The rows of [`digests_but_139`]: every field but the half-flux radii and the extended marks. A change of those alone leaves
/// these.
fn pinned_but_139() -> HashMap<&'static str, [u64; 6]> {
    // linrunner1 (Ubuntu 26.04, glibc 2.43); the dev Mac (macOS 27)
    HashMap::from([
        ("x86_64-linux", [0xa92a4f05bc9b0981, 0xbc0c975505fd1fb6, 0x58cc810db7a099a7, 0x38218eadafb9407c, 0x6c3205e18055f0cd, 0xb7bb357d9cec8f01]),
        ("aarch64-macos", [0xfa03655288d5842c, 0xd9920c34d229ebb9, 0xf1777b206312ef37, 0x1512d0e82f582dc5, 0x0d9b4568bc6bfdbc, 0x4f6dda5e79d76beb]),
        ("x86_64-windows", [0x00aca3ecef462d67, 0xdd335cbd08bcd2ac, 0x2800fe5979c8c216, 0x06ca13545db818a7, 0xfb0178e18f4b4d52, 0xf9b6a00a21936f49]),
    ])
}

#[test]
fn the_fixture_bits_but_the_radii_and_extended_marks_did_not_move() {
    let key = format!("{}-{}", std::env::consts::ARCH, std::env::consts::OS);
    let got = digests_but_139();
    let row: Vec<String> = got.iter().map(|d| format!("0x{d:016x}")).collect();
    println!("row but 139 for {key}: [{}]", row.join(", "));
    match pinned_but_139().get(key.as_str()) {
        Some(want) => assert_eq!(&got[..], &want[..], "a field other than the radii and the extended marks moved on {key}; the row it would record: [{}]", row.join(", ")),
        None => assert_eq!(got, digests_but_139(), "two runs on {key} disagree"),
    }
}

#[test]
fn the_fixture_bits_but_elongation_did_not_move() {
    let key = format!("{}-{}", std::env::consts::ARCH, std::env::consts::OS);
    let got = digests_but_elongation();
    let row: Vec<String> = got.iter().map(|d| format!("0x{d:016x}")).collect();
    println!("row but elongation for {key}: [{}]", row.join(", "));
    match pinned_but_elongation().get(key.as_str()) {
        Some(want) => assert_eq!(&got[..], &want[..], "a field other than elongation_px moved on {key}; the row it would record: [{}]", row.join(", ")),
        None => assert_eq!(got, digests_but_elongation(), "two runs on {key} disagree"),
    }
}

#[test]
fn the_fixture_bits_but_peak5_did_not_move() {
    let key = format!("{}-{}", std::env::consts::ARCH, std::env::consts::OS);
    let got = digests_but_peak5();
    let row: Vec<String> = got.iter().map(|d| format!("0x{d:016x}")).collect();
    println!("row but peak5 for {key}: [{}]", row.join(", "));
    match pinned_but_peak5().get(key.as_str()) {
        Some(want) => assert_eq!(&got[..], &want[..], "a field other than peak5 moved on {key}; the row it would record: [{}]", row.join(", ")),
        None => assert_eq!(got, digests_but_peak5(), "two runs on {key} disagree"),
    }
}

/// Task 8z: every accepted list fit of the fixtures carries `peak5` above its own background, every other seed keeps NaN.
#[test]
fn the_fixtures_accepted_fits_carry_peak5() {
    for set in SETS {
        let pm = measure(set, 1_000_000).pm;
        let (mut accepted, mut other) = (0, 0);
        for o in &pm.stars {
            if o.reason.is_none() && o.fitted {
                accepted += 1;
                assert!(o.fit.peak5.is_finite() && o.fit.peak5 > o.fit.background, "{set}: peak5 {} background {}", o.fit.peak5, o.fit.background);
            } else {
                other += 1;
                assert!(o.fit.peak5.is_nan(), "{set}: {:?} has peak5 {}", o.reason, o.fit.peak5);
            }
        }
        assert!(accepted > 20, "{set}: {accepted} accepted, {other} other");
    }
}

#[test]
fn the_fixture_bits_but_the_ring_fields_did_not_move() {
    let key = format!("{}-{}", std::env::consts::ARCH, std::env::consts::OS);
    let got = digests_but_ring();
    let row: Vec<String> = got.iter().map(|d| format!("0x{d:016x}")).collect();
    println!("row but ring for {key}: [{}]", row.join(", "));
    match pinned_but_ring().get(key.as_str()) {
        Some(want) => assert_eq!(&got[..], &want[..], "a field other than the ring pass's moved on {key}; the row it would record: [{}]", row.join(", ")),
        None => assert_eq!(got, digests_but_ring(), "two runs on {key} disagree"),
    }
}

#[test]
fn the_fixture_bits_are_pinned_per_platform() {
    let key = format!("{}-{}", std::env::consts::ARCH, std::env::consts::OS);
    let got = digests();
    let row: Vec<String> = got.iter().map(|d| format!("0x{d:016x}")).collect();
    println!("row for {key}: [{}]", row.join(", "));
    match pinned().get(key.as_str()) {
        Some(want) => assert_eq!(&got[..], &want[..], "the fixture bits moved on {key}; the row it would record: [{}]", row.join(", ")),
        None => {
            assert_eq!(got, digests(), "two runs on {key} disagree");
            println!("no pinned row for {key}: determinism checked only; record the row above");
        }
    }
}

/// The raw fixture states no gain, and its 64 cells of a flat sky, the fewest a gain is read from, give a rough one: 0.28 of the
/// scene's. The SNR of its stars is 0.86 of the SNR at the scene's own gain. The record's gain, read with the stars in the
/// cells, was 0.08 of it.
#[test]
fn the_raw_fixture_reads_its_own_gain() {
    let own = measure("mono_raw_lab_512", 1_000_000).pm;
    let truth = measure_at("mono_raw_lab_512", 1_000_000, Some(SCENE_GAIN)).pm;
    assert_eq!(own.gain_source, GainSource::Cells);
    let gain = own.gain.expect("a gain");
    assert!((gain / 0.211187 - 1.0).abs() < 1e-5, "{gain}");
    assert_eq!(own.stars.len(), truth.stars.len());
    let mut r: Vec<f64> = own.stars.iter().zip(&truth.stars).map(|(a, b)| a.fit.snr / b.fit.snr).collect();
    r.sort_by(f64::total_cmp);
    let median = r[r.len() / 2];
    assert!((median - 0.863).abs() < 0.005, "the stars' SNR over the scene's: {median}");
}

/// The example measures with the ring census on (the Analysis entry's setting), and the pinned digests above were recorded without it:
/// a digest that did not move is the proof that the census moves no measured number. Here the counts are there on every fixture, round
/// stars among them.
#[test]
fn the_ring_census_moves_no_measured_number() {
    for set in SETS {
        let pm = measure(set, 20).pm;
        let (tested, ring) = (pm.ring_tested.expect("counted"), pm.rings.expect("counted"));
        assert!(ring <= tested && tested <= 30, "{set}: {ring} of {tested}");
        assert!(ring < 5, "{set}: a fixture of round stars has no ring frame's count: {ring} of {tested}");
    }
}

/// `--runs N` writes the wall time where the probe does: right after `oy_ecc`, in the header and in every row.
#[test]
fn the_timed_table_puts_oy_ms_after_oy_ecc() {
    let head: Vec<String> = star_dump::table_header(true).trim_end().split('\t').map(String::from).collect();
    let ms = col(&head, "oy_ms");
    assert_eq!(ms, col(&head, "oy_ecc") + 1, "{head:?}");
    let plain: Vec<String> = star_dump::table_header(false).trim_end().split('\t').map(String::from).collect();
    let mut without = head.clone();
    without.remove(ms);
    assert_eq!(without, plain, "the timed header is the plain one with `oy_ms` added");
    let run = match star_dump::measure_file("mono_lab_512", dir().join("mono_lab_512.fits").to_str().unwrap(), None, None, "cli", 20, false, Some(1))
        .expect("the table has a column for every refusal")
    {
        star_dump::Measured::Run(r) => *r,
        _ => panic!("skipped"),
    };
    let cells: Vec<&str> = run.row.split('\t').collect();
    assert_eq!(cells.len(), head.len(), "one cell per column");
    assert!(cells[ms].parse::<f64>().is_ok(), "a wall time in ms: {}", cells[ms]);
    assert_eq!(cells[col(&head, "oy_ecc")], run.row.split('\t').nth(col(&plain, "oy_ecc")).unwrap());
}

// ---------------------------------------------------------------------------------------------------------------------
// A real clipped star (Athenaeum #35)
// ---------------------------------------------------------------------------------------------------------------------

/// `osc_clipped_s174_352.fits` is a 352 x 352 crop of a calibrated OSC light (ASI2600MC Duo, 180 s, RGGB, BITPIX -32,
/// values x 65535 = ADU; set 174 of the #35 lab run), header cut to what the reader reads. Its raw frame clipped eight
/// green-site components of 2 to 12 pixels inside it (`osc_clipped_s174_352-clipped.tsv`: centroid in the crop's file
/// coordinates and the clipped green pixels, from the raw light's ADC ties). The calibrated crop does not tie: the flat
/// spread each clip. Every one of them is flagged (a seed within 3 px of its centroid carries SATURATED and none votes),
/// and the crop's frame is still measured.
#[test]
fn a_real_clipped_star_is_flagged_and_never_votes() {
    let fits = dir().join("osc_clipped_s174_352.fits");
    let run = match star_dump::measure_file("osc_clipped", fits.to_str().unwrap(), None, None, "cli", 1_000_000, false, None)
        .expect("the table has a column for every refusal")
    {
        star_dump::Measured::Run(r) => *r,
        _ => panic!("the clipped crop was skipped"),
    };
    let pm = &run.pm;
    let text = std::fs::read_to_string(dir().join("osc_clipped_s174_352-clipped.tsv")).unwrap();
    let (head, rows) = parse_tsv(&text);
    assert_eq!(rows.len(), 8, "the record's clipped components");
    let (cx, cy) = (col(&head, "x"), col(&head, "y"));
    let mut bad = Vec::new();
    for r in &rows {
        let (x, y): (f64, f64) = (r[cx].parse().unwrap(), r[cy].parse().unwrap());
        let near: Vec<&SeedOutcome> = pm.stars.iter().filter(|o| (o.seed.x - x).hypot(o.seed.y - y) <= 3.0).collect();
        let flagged = near.iter().any(|o| o.fit.flags.saturated());
        let votes = near.iter().any(|o| o.voter());
        if near.is_empty() || !flagged || votes {
            bad.push(format!("({x}, {y}): seeds {} flagged {flagged} votes {votes}", near.len()));
        }
    }
    assert!(bad.is_empty(), "clipped components not flagged or voting:\n{}", bad.join("\n"));
    assert!(pm.sat_level.is_finite() && pm.sat_level < 65535.0 * 1.2, "a floor read from the crop's cores: {}", pm.sat_level);
    assert!(pm.frame.voters >= 10, "the crop is measured: {} voters", pm.frame.voters);
}
