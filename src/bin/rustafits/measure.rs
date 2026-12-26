//! What `analyze` and `convert --annotate` share: one measurement of a file on `star_measure::analysis_mode`
//! (Athenaeum's Analysis numbers), the range checks of the two options both commands take, and the notice an option
//! kept for old scripts prints. One copy of each, so the two commands cannot drift apart.

use std::path::Path;
use std::sync::Arc;

use anyhow::Result;
use astroimage::star_measure::analysis_mode::{measure_raw_frame, FrameOptions, FrameSummary};
use astroimage::star_measure::raw::read_measurement_frame;
use astroimage::star_measure::seeds::{MAX_THRESHOLD, MIN_THRESHOLD};
use astroimage::star_measure::PlaneMeasurement;
use astroimage::ThreadPool;

/// The star limit's range, the host range of the one path (spec §4.9): 10 to 1 000 000 voters.
const MIN_BUDGET: usize = 10;
const MAX_BUDGET: usize = 1_000_000;

/// Why `--measure-cap` does nothing, for the one notice both commands print (see [`warn_ignored`]).
pub(crate) const MEASURE_CAP_WHY: &str = "the star budget is --max-stars";

/// Why `--no-debayer` does nothing on `analyze`: a mosaic is measured on its green sites, not on a debayered image.
pub(crate) const NO_DEBAYER_WHY: &str = "a mosaic is measured on its green sites";

/// One file, measured: what the commands read off it. The planes are not kept (a 26 MP frame is hundreds of MB), only
/// the frame's geometry the star positions need, and neither is the per-seed list (one outcome per detected seed, about
/// 360 bytes each, tens of thousands on a dense frame, and `analyze` holds every file's `Measured` until it prints):
/// `accepted` is the one count a command reads off it. A command that draws the stars asks for the list apart
/// ([`measure_file_with_stars`]).
pub(crate) struct Measured {
    /// The native size: a mosaic is measured, and its stars positioned, on this grid.
    pub frame_w: usize,
    pub frame_h: usize,
    pub channels: usize,
    /// The file is bottom-up; star positions are in file row order, so a render flips them.
    pub flip_vertical: bool,
    /// The seeds the fit accepted.
    pub accepted: usize,
    pub summary: FrameSummary,
}

/// Read `path`, measure it with `opts` on `pool` and summarise it; the star list is dropped as soon as it is counted.
pub(crate) fn measure_file(path: &Path, opts: &FrameOptions, pool: &Arc<ThreadPool>) -> Result<Measured> {
    measure_file_with_stars(path, opts, pool).map(|(m, _)| m)
}

/// [`measure_file`] and the measurement itself, for the command that draws the stars (`convert --annotate`: one file
/// at a time, so the list is held for that file alone).
pub(crate) fn measure_file_with_stars(
    path: &Path,
    opts: &FrameOptions,
    pool: &Arc<ThreadPool>,
) -> Result<(Measured, PlaneMeasurement)> {
    let mut frame = read_measurement_frame(path)?;
    frame.drop_unmeasured_planes();
    let pm = measure_raw_frame(&frame, opts, Some(pool));
    let summary = FrameSummary::from_measurement(&pm, opts);
    let measured = Measured {
        frame_w: frame.w,
        frame_h: frame.h,
        channels: frame.channels,
        flip_vertical: frame.flip_vertical,
        accepted: pm.accepted().count(),
        summary,
    };
    Ok((measured, pm))
}

/// `--max-stars`: the star limit, 10 to 1 000 000.
pub(crate) fn budget_parser(s: &str) -> Result<usize, String> {
    let n: usize = s.parse().map_err(|e| format!("{e}"))?;
    if (MIN_BUDGET..=MAX_BUDGET).contains(&n) {
        Ok(n)
    } else {
        Err(format!("must be between {MIN_BUDGET} and {MAX_BUDGET}"))
    }
}

/// `--detection-threshold`: sigma, 2 to 20 (`star_measure::seeds`). NaN is out of range.
pub(crate) fn threshold_parser(s: &str) -> Result<f64, String> {
    let v: f64 = s.parse().map_err(|e| format!("{e}"))?;
    if (MIN_THRESHOLD..=MAX_THRESHOLD).contains(&v) {
        Ok(v)
    } else {
        Err(format!("must be between {MIN_THRESHOLD} and {MAX_THRESHOLD}"))
    }
}

/// Why `--psf-model` does nothing (since 2.0.0).
pub(crate) const PSF_MODEL_WHY: &str = "the star profile is the fitted Moffat, its beta free";

/// The text of the notice for a flag that is still accepted but does nothing since the release `since`.
fn ignored_notice(flag: &str, since: &str, why: &str) -> String {
    format!("warning: {flag} has no effect since {since}: {why}")
}

/// The notice for a flag that is still accepted but does nothing. It goes to stderr whatever `--quiet` says: the user
/// asked for something that did not happen.
pub(crate) fn warn_ignored(flag: &str, since: &str, why: &str) {
    eprintln!("{}", ignored_notice(flag, since, why));
}

/// The line for a file that failed: `error: {e:#}`, with `{path}: ` in front only when the message does not already
/// name the file (`read_measurement_frame` puts the path in its errors, and the file would otherwise appear twice).
fn file_error_line(path: &Path, e: &anyhow::Error) -> String {
    let message = format!("{e:#}");
    if message.contains(&path.display().to_string()) {
        format!("error: {message}")
    } else {
        format!("error: {}: {message}", path.display())
    }
}

/// Print [`file_error_line`] to stderr: every command that goes file by file reports a failure this way.
pub(crate) fn report_file_error(path: &Path, e: &anyhow::Error) {
    eprintln!("{}", file_error_line(path, e));
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The list of a dense frame is never held by the per-file result `analyze` keeps for every file of a batch: the
    /// result is a count and the summary, far smaller than the measurement.
    #[test]
    fn a_measured_file_keeps_the_count_not_the_star_list() {
        assert!(std::mem::size_of::<Measured>() < std::mem::size_of::<PlaneMeasurement>());
    }

    #[test]
    fn an_ignored_flag_names_the_release_that_ignored_it() {
        assert_eq!(
            ignored_notice("--psf-model", "2.0.0", PSF_MODEL_WHY),
            "warning: --psf-model has no effect since 2.0.0: the star profile is the fitted Moffat, its beta free"
        );
        assert_eq!(
            ignored_notice("--measure-cap", "1.8.0", MEASURE_CAP_WHY),
            "warning: --measure-cap has no effect since 1.8.0: the star budget is --max-stars"
        );
    }

    #[test]
    fn the_path_appears_once_in_an_error_line() {
        let path = Path::new("dir/broken.fits");
        let own = anyhow::anyhow!("short read").context("dir/broken.fits: Failed to read header");
        assert_eq!(file_error_line(path, &own), "error: dir/broken.fits: Failed to read header: short read");
        let bare = anyhow::anyhow!("short read").context("Failed to read image");
        assert_eq!(file_error_line(path, &bare), "error: dir/broken.fits: Failed to read image: short read");
    }
}
