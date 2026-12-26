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
//!   saturated status; on an accepted voter row `sig_cov`) and every summary column the port writes, as text. The probe's
//!   libm gave these digits: aarch64-macos only, skipped elsewhere with a printed line (spec 8.2, platforms).
//! - `the_fixture_bits_are_pinned_per_platform`: an FNV-1a 64 digest of every `to_bits` of every `StarFit` field, every
//!   outcome field, every aggregate (weights and flags included) and every field of the `PlaneMeasurement` (sky, noise,
//!   detection report, refusal counts, clip floor, `rho`, shot spread), per fixture and N, in rows keyed `<arch>-<os>`
//!   (as `starloom/tests/stage_goldens.rs` keeps its rows). A platform with no row checks that two runs agree and prints
//!   the row it would record; the Linux and Windows rows come from CI logs (Task 9).
//! - `the_mosaics_aperture_sums_are_pinned_per_platform`: the digest of the OSC crop's `ap_sum` alone (Athenaeum issue
//!   #83). The digests above are taken with that sum left out, so their rows, recorded before it existed, still hold.

#[path = "../examples/star_dump.rs"]
#[allow(dead_code, unused)]
mod star_dump;

use std::collections::HashMap;
use std::path::PathBuf;

use astroimage::star_measure::{FrameAggregates, NoiseModel, PlaneMeasurement, RefusalReason, Seed, SeedOutcome, SkyLevel, StarFit};

const LIMITS: [usize; 2] = [1_000_000, 20];
const SETS: [&str; 3] = ["mono_lab_512", "osc_lab_512", "mono_raw_lab_512"];
/// The fixtures that are calibrated planes (float files): their fits read the noise by position (Athenaeum issue #42).
const CALIBRATED_SETS: [&str; 2] = ["mono_lab_512", "osc_lab_512"];

fn dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests").join("fixtures").join("one_path")
}

fn measure(set: &str, n: usize) -> star_dump::FrameRun {
    let fits = dir().join(format!("{set}.fits"));
    match star_dump::measure_file(set, fits.to_str().unwrap(), None, "cli", n, false, None).expect("the table has a column for every refusal") {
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
            if a != b {
                diff.push(format!("{c}: {a} -> {b}"));
            }
        };
        ROW_COLS.iter().for_each(|c| same(&mut diff, c));
        if x[rsa] == "ok" {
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
    if !(std::env::consts::ARCH == "aarch64" && std::env::consts::OS == "macos") {
        println!(
            "skipped: the record's digits are aarch64-macos's libm; this is {}-{} (the Linux and Windows rows are pinned in the bits test)",
            std::env::consts::ARCH,
            std::env::consts::OS
        );
        return;
    }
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
            let run = measure(set, n);
            let cells: Vec<&str> = run.row.split('\t').collect();
            assert_eq!(cells.len(), ours_head.len(), "{set} N {n}: one cell per column");
            let want = erows.iter().find(|r| r[col(&ehead, "label")] == set).unwrap_or_else(|| panic!("{set}: no row in expected-N{n}.tsv"));
            let deltas = apart_deltas(&run.pm);
            for (ci, c) in ours_head.iter().enumerate() {
                if new_since_record(c) {
                    continue;
                }
                let w = &want[col(&ehead, c)];
                // the seeds fitted apart (Athenaeum #35) taken back out of the count
                let ours = match deltas.get(c.as_str()) {
                    Some(&d) => (cells[ci].parse::<i64>().expect("a count") - d).to_string(),
                    None => cells[ci].to_string(),
                };
                if ours != *w {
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
        ap_sum,
        hfr,
        flags,
        fwhm_eff,
        pre_snr,
        sigma_d,
        weight,
    } = *f;
    let mut out: Vec<String> = [
        x, y, background, amplitude, fwhm_x, fwhm_y, fwtm_x, fwtm_y, theta, beta, residual, signal, area, peak5, sky_ring, sky_ring_sigma, snr,
        ap_sum, hfr, weight,
    ]
    .into_iter()
    .map(bits)
    .collect();
    out.push(sky_ring_n.to_string());
    out.push(flags.0.to_string());
    out.extend([fwhm_eff, pre_snr, sigma_d].into_iter().map(opt_bits));
    out
}

/// The fit of a list star with the seven fields the ring pass fills (`signal`, `area`, `sky_ring`, `sky_ring_sigma`,
/// `sky_ring_n`, `ap_sum`, `hfr`) set to what the one path's fit leaves in them, and `peak5` (Task 8z) set to NaN, what it
/// was when the row was recorded. The digest of the fixtures over this view is the digest of every OTHER field: it did not
/// move when the list's fits began to carry the ring pass's fields (Task 8y), nor when they began to carry `peak5` (8z).
fn without_ring_fields(f: &StarFit) -> StarFit {
    StarFit {
        signal: 0.0,
        area: 0.0,
        sky_ring: f64::NAN,
        sky_ring_sigma: f64::NAN,
        sky_ring_n: 0,
        ap_sum: f64::NAN,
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
    } = o;
    let Seed { x, y, peak, flux } = *seed;
    let mut out: Vec<String> = [x, y, peak, flux, *s_half, *theta_solved, *chi2, *chi2_pearson, *dchi2].into_iter().map(bits).collect();
    out.push(format!("{reason:?} {candidate} {visited} {fitted} {half} {n_pix} {n_clipped} {lm_iters} {lm_evals}"));
    out.extend(fit_bits(&view(fit)));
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
    bits_of_with(pm, whole)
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
    out.push(format!("{detection:?}"));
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

/// The measurement of fixture `set` as it was before Athenaeum issue #83: a mosaic's stars carried no aperture sum. Every row
/// below was recorded then and holds since, on every platform: nothing but that sum moved. The sums have their own row
/// ([`pinned_mosaic_sums`]).
fn before_83(set: &str, pm: &PlaneMeasurement) -> PlaneMeasurement {
    let mut pm = pm.clone();
    if set == MOSAIC_SET {
        pm.stars.iter_mut().for_each(|o| o.fit.ap_sum = f64::NAN);
    }
    pm
}

/// The one fixture of `SETS` that is a Bayer mosaic.
const MOSAIC_SET: &str = "osc_lab_512";

/// The digest of the mosaic fixture's aperture sums (Athenaeum issue #83), at both N, keyed `<arch>-<os>`; copied from the
/// test's output, never computed by hand. The other platforms' rows wait for their runs.
fn pinned_mosaic_sums() -> HashMap<&'static str, [u64; 2]> {
    HashMap::from([
        // linrunner1 (Ubuntu 26.04), 2026-12-26
        ("x86_64-linux", [0x8dbc199d67de317e, 0x1ae493299f0d925a]),
    ])
}

#[test]
fn the_mosaics_aperture_sums_are_pinned_per_platform() {
    let key = format!("{}-{}", std::env::consts::ARCH, std::env::consts::OS);
    let sums = |n: usize| {
        let pm = measure(MOSAIC_SET, n).pm;
        let (kept, rest): (Vec<_>, Vec<_>) = pm.stars.iter().partition(|o| o.reason.is_none() && o.fitted);
        assert!(rest.iter().all(|o| o.fit.ap_sum.is_nan()));
        let finite = kept.iter().filter(|o| o.fit.ap_sum.is_finite()).count();
        assert!(finite > 20 && 10 * finite > 9 * kept.len(), "{finite} sums of {} stars", kept.len());
        fnv1a(&kept.iter().map(|o| bits(o.fit.ap_sum)).collect::<Vec<_>>())
    };
    let digests = || LIMITS.map(sums).to_vec();
    let got = digests();
    let row: Vec<String> = got.iter().map(|d| format!("0x{d:016x}")).collect();
    println!("row of the mosaic's sums for {key}: [{}]", row.join(", "));
    match pinned_mosaic_sums().get(key.as_str()) {
        Some(want) => assert_eq!(&got[..], &want[..], "the mosaic's sums moved on {key}; the row it would record: [{}]", row.join(", ")),
        None => assert_eq!(got, digests(), "two runs on {key} disagree"),
    }
}

/// The digests of the fixtures at both N, in the order of `SETS` at N 1000000, then at N 20.
fn digests() -> Vec<u64> {
    LIMITS.iter().flat_map(|&n| SETS.iter().map(move |&s| fnv1a(&bits_of(&before_83(s, &before_35(&measure(s, n).pm)))))).collect()
}

/// The same digests over every field but the seven the ring pass fills ([`without_ring_fields`]), and without `elongation_px`
/// (recorded before it existed).
fn digests_but_ring() -> Vec<u64> {
    LIMITS.iter().flat_map(|&n| SETS.iter().map(move |&s| fnv1a(&bits_of_view(&before_83(s, &before_35(&measure(s, n).pm)), without_ring_fields, false)))).collect()
}

/// The same digests over every field but `peak5` ([`without_peak5`]), and without `elongation_px` (recorded before it existed).
fn digests_but_peak5() -> Vec<u64> {
    LIMITS.iter().flat_map(|&n| SETS.iter().map(move |&s| fnv1a(&bits_of_view(&before_83(s, &before_35(&measure(s, n).pm)), without_peak5, false)))).collect()
}

/// The same digests over every field but the frame's `elongation_px` (Athenaeum #29 part 2).
fn digests_but_elongation() -> Vec<u64> {
    LIMITS.iter().flat_map(|&n| SETS.iter().map(move |&s| fnv1a(&bits_of_view(&before_83(s, &before_35(&measure(s, n).pm)), whole, false)))).collect()
}

/// The pinned rows, keyed `<arch>-<os>`. Linux and Windows rows are pasted from CI logs (Task 9). The aarch64-macos row was
/// re-pinned in Task 8y (the list's fits carry the ring pass's seven fields; `pinned_but_ring` holds the row before it) and
/// again in Task 8z (the one fit fills `peak5`; `pinned_but_peak5` holds the row before it) and for `elongation_px`
/// (Athenaeum #29 part 2; `pinned_but_elongation` holds the row before it). The Linux and Windows rows of the elongation re-pin are
/// from Athenaeum pipeline 566 (Athenaeum #29); those of the noise-by-position re-pin (Athenaeum #42) from pipeline 569.
fn pinned() -> HashMap<&'static str, [u64; 6]> {
    // aarch64-macos re-pinned for Athenaeum issue #42 (the noise by position moves the calibrated fixtures, mono_lab_512 and osc_lab_512; mono_raw_lab_512's two entries are the ones before it, held by `the_raw_fixture_did_not_move_for_noise_by_position`), copied from the test's printed row.
    HashMap::from([(
        "aarch64-macos",
        [0x5b2766f9628383af, 0x6533a4e3d6871917, 0x30237c8daf8c3844, 0x6dd53dfb09e60b73, 0xd5e2692ebcb2ac18, 0xc064372f71374411],
    ),
    // x86_64-linux, GitLab runner linrunner1 (Ubuntu 24.04 container, glibc 2.39), rustafits feat/one-yardstick 5b675a4 through Athenaeum's [patch]: copied from the output of Athenaeum pipeline 569 (job 2437, this test run with --nocapture, Athenaeum issue #42), never computed by hand; mono_raw_lab_512's two entries equal the ones before issue #42.
    (
        "x86_64-linux",
        [0x1aeeb27c5c9d7e79, 0xf43a2fdf749f28cc, 0xe2cb0c3f40fd2971, 0x0b56f14705395408, 0x0b847b06e9ba0d1a, 0xcc7147d29fc57c0f],
    ),
    // x86_64-windows, GitLab runner EVO-X2 (Windows 11, MSVC), rustafits feat/one-yardstick 5b675a4 through Athenaeum's [patch]: copied from the output of Athenaeum pipeline 569 (job 2438, this test run with --nocapture, Athenaeum issue #42), never computed by hand; mono_raw_lab_512's two entries equal the ones before issue #42.
    (
        "x86_64-windows",
        [0x89a5d995edb8b60b, 0x311b5e6109db22f8, 0x9948ba6e569530ae, 0x06f43fe9abaf2e2e, 0x35ae7acb33e6a28c, 0xec77dc49ced40257],
    )])
}

/// The `pinned` rows before Athenaeum issue #42 (the noise by position), every platform: the proof that the raw fixture did not move.
fn pinned_before_42() -> HashMap<&'static str, [u64; 6]> {
    // aarch64-macos re-pinned for the frame's `elongation_px` (Athenaeum #29 part 2), copied from the test's printed row; `pinned_but_elongation` holds the row before it.
    HashMap::from([(
        "aarch64-macos",
        [0xd646622490d92993, 0x4840eac4092f00f8, 0x30237c8daf8c3844, 0xa46607b7fd04ae4a, 0x05b6883da928b866, 0xc064372f71374411],
    ),
    // x86_64-linux, GitLab runner linrunner1 (Ubuntu 24.04 container, glibc 2.39), rustafits feat/one-yardstick e9286e6 through Athenaeum's [patch]: copied from the output of Athenaeum pipeline 566 (job 2430, this test run with --nocapture), never computed by hand; its row but elongation there equals `pinned_but_elongation`'s.
    (
        "x86_64-linux",
        [0x36150d1fdfbd3c1a, 0x2a772b4bc1593c69, 0xe2cb0c3f40fd2971, 0xa6e1eb1c1edecc1a, 0x33e086749444d2a2, 0xcc7147d29fc57c0f],
    ),
    // x86_64-windows, GitLab runner EVO-X2 (Windows 11, MSVC), rustafits feat/one-yardstick e9286e6 through Athenaeum's [patch]: copied from the output of Athenaeum pipeline 566 (job 2431, this test run with --nocapture), never computed by hand; its row but elongation there equals `pinned_but_elongation`'s.
    (
        "x86_64-windows",
        [0xa01eaff99b13ce32, 0xacb96809eb42f14b, 0x9948ba6e569530ae, 0xdf415f07ec38867b, 0xacedece9ba154ed5, 0xec77dc49ced40257],
    )])
}

/// The raw fixture (`mono_raw_lab_512`, at both N) reads the plane's one noise: its two digests are the ones recorded before
/// Athenaeum issue #42 on every platform that has a row (a raw plane's figures do not move; the calibrated fixtures' do).
#[test]
fn the_raw_fixture_did_not_move_for_noise_by_position() {
    let key = format!("{}-{}", std::env::consts::ARCH, std::env::consts::OS);
    let got = digests();
    let before = pinned_before_42();
    let Some(want) = before.get(key.as_str()) else { return };
    assert_eq!((got[2], got[5]), (want[2], want[5]), "mono_raw_lab_512 moved on {key}");
    // the calibrated ones are the ones that moved, on the platform whose rows are re-pinned
    if key == "aarch64-macos" {
        assert_ne!((got[0], got[1], got[3], got[4]), (want[0], want[1], want[3], want[4]));
    }
}

/// The pinned rows of the digests over every field but the ring pass's seven (Task 8y). They were recorded on the tree BEFORE
/// the list's fits carried those fields (rustafits 506661a) and are the same after it: nothing else of a fit, a frame or a
/// plane moved.
fn pinned_but_ring() -> HashMap<&'static str, [u64; 6]> {
    // aarch64-macos re-pinned for Athenaeum issue #42 (the noise by position moves the calibrated fixtures, mono_lab_512 and osc_lab_512; mono_raw_lab_512's two entries are the ones before it, held by `the_raw_fixture_did_not_move_for_noise_by_position`), copied from the test's printed row.
    HashMap::from([(
        "aarch64-macos",
        [0x493a100cfb65fc3e, 0x60f969b0f9ca5865, 0x0779e461fa63d473, 0x6d95a39bbdd37e8e, 0x4df1990d5ad5924f, 0xbb5ef046347e9eb5],
    ),
    // x86_64-linux, GitLab runner linrunner1 (Ubuntu 24.04 container, glibc 2.39), rustafits feat/one-yardstick 5b675a4 through Athenaeum's [patch]: copied from the output of Athenaeum pipeline 569 (job 2437, this test run with --nocapture, Athenaeum issue #42), never computed by hand; mono_raw_lab_512's two entries equal the ones before issue #42.
    (
        "x86_64-linux",
        [0x097da66fc58fc89a, 0x510e3c8f1a238ccb, 0xd37ac4bd59f49fdf, 0xf07057ba46627740, 0xf057ea04e510e7a5, 0x74f0cd44dfde9127],
    ),
    // x86_64-windows, GitLab runner EVO-X2 (Windows 11, MSVC), rustafits feat/one-yardstick 5b675a4 through Athenaeum's [patch]: copied from the output of Athenaeum pipeline 569 (job 2438, this test run with --nocapture, Athenaeum issue #42), never computed by hand; mono_raw_lab_512's two entries equal the ones before issue #42.
    (
        "x86_64-windows",
        [0xaeb6e01e11b85208, 0xfcf51554da2f8bea, 0xbc5b40cbb679840e, 0xe011805e8239f577, 0x2aaea3125f2d77fb, 0xf2eb4317167e36b5],
    )])
}

/// The pinned rows of the digests over every field but `peak5` (Task 8z). They are the `pinned` row recorded in Task 8y,
/// on the tree BEFORE the one fit filled `peak5` (rustafits e930056, where `peak5` was NaN in every fit, so the digest over
/// every field and the one with `peak5` set to NaN are the same number), and are the same after it.
fn pinned_but_peak5() -> HashMap<&'static str, [u64; 6]> {
    // aarch64-macos re-pinned for Athenaeum issue #42 (the noise by position moves the calibrated fixtures, mono_lab_512 and osc_lab_512; mono_raw_lab_512's two entries are the ones before it, held by `the_raw_fixture_did_not_move_for_noise_by_position`), copied from the test's printed row.
    HashMap::from([(
        "aarch64-macos",
        [0xfce2f80de6eb611b, 0xa97a85fd5adc73a7, 0xd0044b5b27b44b05, 0xa83eb8e4ae965605, 0x39bfd467324a00eb, 0x25838f9ceda36b90],
    ),
    // x86_64-linux, GitLab runner linrunner1 (Ubuntu 24.04 container, glibc 2.39), rustafits feat/one-yardstick 5b675a4 through Athenaeum's [patch]: copied from the output of Athenaeum pipeline 569 (job 2437, this test run with --nocapture, Athenaeum issue #42), never computed by hand; mono_raw_lab_512's two entries equal the ones before issue #42.
    (
        "x86_64-linux",
        [0x6c39f0380b6ddc4f, 0x283952b73f7dbf3b, 0xa263c1be5962a1bc, 0x71ee37ef6e5da9b1, 0x44ca53030dfe821e, 0x634150422d0c50ea],
    ),
    // x86_64-windows, GitLab runner EVO-X2 (Windows 11, MSVC), rustafits feat/one-yardstick 5b675a4 through Athenaeum's [patch]: copied from the output of Athenaeum pipeline 569 (job 2438, this test run with --nocapture, Athenaeum issue #42), never computed by hand; mono_raw_lab_512's two entries equal the ones before issue #42.
    (
        "x86_64-windows",
        [0x07a56af3b7469551, 0xc08a849f73f98ee9, 0xeb936d787cfab335, 0xfff8a7f9a23233f1, 0xe674d031dec85390, 0x5c49aaf5e720a18a],
    )])
}

/// The pinned rows of the digests over every field but the frame's `elongation_px` (Athenaeum #29 part 2): the `pinned` rows
/// recorded before the field existed (rustafits 7c6cd06), the same after it on every platform (Linux and Windows: Athenaeum
/// pipeline 566, where their `pinned` rows were recorded).
fn pinned_but_elongation() -> HashMap<&'static str, [u64; 6]> {
    // aarch64-macos re-pinned for Athenaeum issue #42 (the noise by position moves the calibrated fixtures, mono_lab_512 and osc_lab_512; mono_raw_lab_512's two entries are the ones before it, held by `the_raw_fixture_did_not_move_for_noise_by_position`), copied from the test's printed row.
    HashMap::from([(
        "aarch64-macos",
        [0x68e97aa1bec10df7, 0xfa53442d76118255, 0x2d975569a92053ba, 0x6e947cc03ecf0679, 0x65b530a4ead122bb, 0x587da3d80c8f5fdf],
    ),
    // x86_64-linux, GitLab runner linrunner1 (Ubuntu 24.04 container, glibc 2.39), rustafits feat/one-yardstick 5b675a4 through Athenaeum's [patch]: copied from the output of Athenaeum pipeline 569 (job 2437, this test run with --nocapture, Athenaeum issue #42), never computed by hand; mono_raw_lab_512's two entries equal the ones before issue #42.
    (
        "x86_64-linux",
        [0x3075b994d15d7b03, 0x61b02ecfc5809189, 0xd09d49ba9bc78373, 0x5bef3ff4e1138a89, 0x0a73920a83593dc2, 0xcdc23843529ae0d9],
    ),
    // x86_64-windows, GitLab runner EVO-X2 (Windows 11, MSVC), rustafits feat/one-yardstick 5b675a4 through Athenaeum's [patch]: copied from the output of Athenaeum pipeline 569 (job 2438, this test run with --nocapture, Athenaeum issue #42), never computed by hand; mono_raw_lab_512's two entries equal the ones before issue #42.
    (
        "x86_64-windows",
        [0xc6df483d83c4d9cd, 0x3c5d78609c20fc43, 0x8e81c588dc6dc8fe, 0x9081fd9f5018cd6d, 0x893c902a28d387d4, 0x980901377c609569],
    )])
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
    let run = match star_dump::measure_file("mono_lab_512", dir().join("mono_lab_512.fits").to_str().unwrap(), None, "cli", 20, false, Some(1))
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
    let run = match star_dump::measure_file("osc_clipped", fits.to_str().unwrap(), None, "cli", 1_000_000, false, None)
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
