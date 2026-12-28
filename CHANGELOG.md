# Changelog

All notable changes to rustafits will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [3.0.0] — 2026-12-28

**What you gain**

- The HFR and the star count of an undebayered colour frame are right. The HFR was about 1.8 times too large.
- A picture never replaces the frame it was made from, whatever the names are.
- A 16-bit colour FITS is drawn in colour, and a damaged file gives an error with its reason where the program stopped.
- A trailed frame is told at every angle, with few stars too, and so is a frame whose guiding jumped.
- A frame that another program aligned is measured on the pixels it covers.

`MEASURE_VERSION` goes from 16 to 18: measure your frames again. The figures that change much are those of undebayered
colour frames (HFR), of aligned frames, and of frames without a stated gain. On a mono light straight from the camera with
`EGAIN` in its header the medians move by under 1 %. A debayered light lists about 1 % fewer stars, and a stacked image more
(6 and 17 % on two masters, faint real ones); their noise, widths and weights stay within 1 %.

**What breaks**, for a program that calls the library. The command line keeps its options and columns.

| 2.1 | 3.0 |
| ---- | ---- |
| `verdict::Reason`, matched variant by variant | Two more: `SecondImage` and `StreakCover` |
| `PixelNoise`, matched variant by variant | One more: `Resampled` |
| `rho` of `PlaneMeasurement` and `photometry::ApertureNoise`: `[[f64; 5]; 5]` | `[[f64; 7]; 7]`, the correlation up to 3 px |
| `verdict::FrameSignals` and `FrameAggregates` built by hand | New fields: `second_image_light` in both, `streak_cover` in `FrameSignals` |
| `SeedOutcome` built by hand | New field `maxima`: how many peaks the detection found on the star or trail |
| `streak::COVER_MIN_SEEDS` | Gone |
| 1 added to `CRPIX` of `WcsSolution::to_fits_headers` | Add nothing: the cards count from 1 |

### Added

- `PixelNoise::Resampled`, for a mono light that was aligned: neighbouring pixels share noise, and hot pixels are still
  single pixels.
- `star_measure::domain::covered_pixels` tells which pixels of an aligned image hold data.
- **A frame whose guiding jumped is called Trailed.** Each star then has a tail or stands twice while its bright part is
  round. The new reason is `second_image`, the figure `FrameSummary::second_image_light`: the share of the light in the
  brightest place beside the median star, 3 star widths to 100 px away. Up to 6 % gets no verdict.
- **A frame with streaks over more than 0.30 of the field is called Trailed**, also when fewer than ten stars were measured. The
  new reason is `streak_cover`, the figure `FrameSummary::streak_cover`. A satellite covers nothing by itself.
- **`streak_cover` tells a trailed frame with few stars.** A cell of the field needed five measured stars, which a trailed
  narrowband frame often does not have. Two trails that are not on one line are enough now.
  `star_measure::streak::COVER_MIN_SEEDS` is gone.

### Fixed

- **A slanted trail is one star of the list.** It was cut into up to six pieces, which passed as stars, so `streak_share` told a
  frame of 20 px trails only near 0, 45 and 90 degrees. It tells them now at every angle, bent trails of 25 px and more
  included. A frame of trails lists fewer stars; on an ordinary one the count moves by under 0.1 %.
- **The HFR of an undebayered colour frame** was about 1.8 times too large. It is now the radius that holds half of the
  star's light, as on a mono frame.
- **Clipped stars of an undebayered colour frame** are counted in `stars_detected`. Some were taken for extended objects.
- **`FrameSummary::trail_r_squared` is `None` when it was not computed** (fewer than 20 stars measured, or stars narrower
  than 2 px). It was 0, which reads as "no common direction". `star_measure::trail::trail_r_squared` returns NaN there.
- **An aligned (registered) frame** is measured on the pixels it covers. The black border was taken for sky, and the smoother
  noise of interpolated pixels let false stars through: an aligned mono frame could list twice its stars, or give up.
- **A calibrated frame with its sky near zero** keeps its stars. The gain was taken from that sky, and none passed.
- **The gain of a raw frame without `EGAIN`** is read from its background without the stars in it. They made it too low, up to
  5 times on a dense field and 13 times on a small flat one, and the star SNR with it. A flat sky still gives a rough gain:
  `EGAIN` in the header, or `night_gain`, removes that.
- **HFR, flux and `snr_weight`** no longer drop by a fifth and more when fewer than 5 stars of a frame stand alone.
- About 1 % of the stars had their angle held at a limit and read too round. The angle has no limit now.
- A strip (a side of 128 px or less) gets a background that follows its sky. It was one constant.
- A frame of 1 or 2 pixels, a position far outside the image, and a plane or mask of the wrong length no longer panic or
  give wrong stars: nothing is measured there.
- `PlaneMeasurement::detection` gives the widths of an undebayered colour frame in the frame's own pixels. They were half.
- **The gain of a night (`night_gain`)** was too high, up to 2.6 times, on a few dithered frames of a dense star field under a
  steady sky, and too low where faint stars crowd or the sky rises at dawn. `NIGHT_GAIN_VERSION` is 2: measure your nights
  again. A mono frame that another program aligned (it has an empty border) gives no gain: its interpolation took part of
  the noise.
- `night_gain` no longer loses the clipping level to a NaN pixel.
- The documentation of `star_measure` lists the known limits of the measurement.
- `ImageAnalyzer::detect_fast*` finds the stars of a FITS file whose values run from 0 to 1 (it found none), so a plate
  solver works on such files. An image whose sky lies above 65000 or around zero (a sum of frames, 32-bit integers, a
  calibrated frame without a pedestal) gets its real background and noise, and one above 65000 is no longer very slow.
  Infinite pixels no longer spoil the noise. `peak`, `flux`, `background` and `noise` are in the image's own unit, and
  so are the levels of `DetectionLevels::Absolute`.
- An 8 or 16-bit integer FITS with three planes is drawn in colour. It came out grey, from its red plane.
- An XISF with an alpha channel is drawn by its own colours, without the alpha.
- A sky at or below zero, a sky above 65 536 and a frame that is empty over more than half its area are drawn with their
  tones. They came out black and white, or white all over.
- The stretch reads the whole frame. An image of 0.5 to 1 megapixel was stretched by its first 500 000 pixels, and larger
  ones left out the last rows, so pictures can change slightly.
- The Bayer pattern of an XISF that states it only in PixInsight's property `PCL:CFASourcePattern` is found again (2.1.1
  lost it). It counts for a one-channel image without `BAYERPAT` and `ColorFilterArray`, when it is one of the four 2x2
  patterns. A channel that PixInsight's Debayer split off has the property too and stays mono: its
  `PCL:CFASourceInterpolation` says so.
- `BITPIX` 16 with a `BZERO` other than 0 or 32768, or a `BSCALE` other than 1, keeps its values, as `Float32`. They were
  cut to whole numbers from 0 to 65535. A measurement takes the largest value the two can state as the clip level.
- XISF blocks compressed in subblocks are read, and `pixelStorage="Normal"` is read for any number of channels.
- A damaged file is an error that says what is wrong: an image larger than the file can hold (it aborted the process), an
  XISF block shorter than its image, a compressed block that gives fewer bytes than it states, an unknown or missing
  `sampleFormat`, no channels.
- An image smaller than the downscale factor is an error. It panicked.
- **Names outside ASCII are read right.** A FITS card is UTF-8 when its bytes are, else Latin-1 (`Hα` came out as one
  character for each byte), and the `header` module decodes the XML entities of XISF values (`M81 &amp; M82`).
- `FrameFacts` states the type of a DWARF light, whose header has none (`Light`, told by the name the telescope gives the
  file; its darks, flats, biases and stacks stay without a type), and the camera of a Seestar S50 Pro, which only
  `CREATOR` names.
- **`ImageAnalyzer::detect_fast*` measures a star about its own centre.** It measured about the pixel it met the star at, so a
  bright star could get a hundredth of its light and stand far down the brightest-first list, and a wide or clipped star was
  pixels off its place. Positions are closer to the fitted ones on nearly every frame we compared, most of all for wide stars and on
  nebulae, stars side by side are told apart more often, and it is faster. The list of every image changes: solve again where
  you compare solutions.
- `ImageAnalyzer::with_centroid_refine` fits faint stars on a bright sky (it started from a wrong height and gave some up), and
  a fit that never left its start is no longer returned as one, with a `fwhm` of 7.06.
- **An output that is one of the inputs is refused**, by any spelling of its path, link or letter case. A FITS file named
  `.jpg` was replaced by its own picture, and the frame was lost. `ImageConverter::convert` refuses it too.
- `rustafits DIR -r` reports a subfolder it cannot read and goes on (the exit code is 1), and does not walk a link back to
  a parent folder again.
- The `._name.fits` files macOS leaves beside frames are not taken from a folder.
- Two inputs whose outputs differ only in letter case are refused on Windows and macOS. One replaced the other.
- `rustafits info` passes over a blank keyword to the next one that has the value.
- An odd `--downscale` or `with_downscale` factor holds for a debayered image: 3 gave half the size, not a third.
- The example `analyze_batch` without files prints how to call it.
- **A damaged FITS file is an error with its reason.** A wrong size in a gzipped, compressed or extension file panicked, a
  tile-compressed file could keep the reader busy forever, take gigabytes of memory or give an empty image, and a file
  without an `END` card was read into memory whole.
- A FITS file with a character outside ASCII in a comment (a Latin-1 degree sign) reads in every form. The card was lost,
  and the gzipped or compressed file was refused.
- A FITS image is read when a later extension of the file is cut short. An image with a real fourth axis is refused; its
  first plane was read as the whole.
- `BLANK` pixels of an integer FITS image are NaN in `read_stored` and in a `Float32` result of `read_raw`. An 8-bit image
  with values below 0 or above 255 (`BZERO` -128) keeps them, as `Float32`.
- The first of a repeated FITS card counts for the pixels too, as in the `header` module. `BAYERPAT` is read in any letter
  case.
- A FITS string that ends in `&` keeps it when no `CONTINUE` card follows (a filter named `L&`), and a `<FITSKeyword>` of an XISF
  that has an end tag is read.
- `ImageHeader::keywords` lists a FITS string of several cards (`CONTINUE`) as one keyword, and the `header` module keeps
  the blank between the pieces. A repeated keyword no longer adds to the first, and a `HIERARCH` string continues too.
- An XISF image whose data stands in the header is read from its own `<Data>`. The first data
  of the whole header was taken.
- `FrameFacts` of an XISF file with several images states the size, the sample format and the `ColorFilterArray` of the
  image that is read. A `<Property>` with an end tag is read.
- An integer keyword that is `NaN`, infinite or over 64 bits is absent. It read as 0 or as the largest integer.
- **Pixels fewer than the stated width and height are refused.** `process_data` and `detect_fast_data` / `detect_fast_raw`
  return an error, and the functions of `processing` panic, where some read memory past the end of the slice.
- `ImageAnalyzer::with_max_stars` takes any number: under 8 it gives that many stars (it gave 8), and `usize::MAX` is no
  limit (it panicked). A pixel without a value (NaN) near a star no longer spoils its fit in `with_centroid_refine`.
- A picture that cannot be written to the end is an error and leaves no file. A full disk went unnoticed for a small JPEG,
  and a PNG left its first bytes behind.
- **Saving replaces a file, it no longer writes into it.** An output that was a hard link to the frame, which Windows does not
  tell from another file, was the frame overwritten. The picture goes into a new file that then takes the name, in the library
  as in the command, so the folder must be writable and a link at that name is replaced. The new file is never one that is
  there already.
- A tile-compressed FITS file with a tile that has no data, or fewer samples than its size, is an error. The missing part came
  back as zeros.
- A `BSCALE` or `BZERO` card that states no finite number is an error that names it, it was read as 1 or 0. The rest of the
  header still reads.
- Annotation: a star at a NaN, infinite or very far position is not drawn (it left a dot in the corner, or panicked), and a
  `min_radius` above `max_radius` does not panic.
- arm64: white is 255 in pictures of float and colour images, it was 254. Other tones may differ by one step from 2.1.
- `processing`: an image narrower than the downscale factor gives an empty result, not a panic, and
  `super_pixel_debayer_u16` without a pattern gives zeros as its `f32` twin does.
- `scale`: a negative value with a fraction marks an integer frame as fractional, so it states no shift and no ceiling.
- **`platesolving::TransformFitter::fit_wcs` gives the right place.** It put the median star at the image centre, tens to
  hundreds of pixels off for real star lists. `CRVAL` is now fitted. A SIP fit takes up the whole distortion of its order; it
  left most of it. Stars on one line, a NaN and a star on the other half of the sky are errors.
- **`WcsSolution::to_fits_headers` writes `CRPIX` + 1**: positions in this crate count from 0, FITS counts from 1. Do not add 1
  yourself any more. The header and `sky_to_pixel` both take every term of `AP` / `BP`, linear ones too.
- `WcsSolution::sky_to_pixel` gives NaN for a position 90 degrees or more away, it panicked. `field_rotation_deg` is
  documented as what it is, FITS `CROTA2`.
- The last digits of `fit_pixel` and `fit_wcs` can differ from 2.1: the least squares are solved another way.
- `build_quads_multi` uses all the stars of a field smaller than `group_size` and passes over a star at NaN.
  `RansacFilter::filter` gives nothing for fewer than 3 matches, it never returned. `ProperMotionCorrector` moves a star over
  the pole; elsewhere positions change by hundredths of an arcsecond, more within a degree of a pole.

## [2.1.1] — 2026-12-27

### Fixed

- XISF images stay monochrome when an object name or comment contains a word such as `RGGB`.
  The reader takes the Bayer pattern from the selected image's `BAYERPAT` keyword or, when that
  keyword is missing or blank, its `ColorFilterArray` element ([#19](https://github.com/eg013ra1n/rustafits/issues/19)).

## [2.1.0] — 2026-12-27

`rustafits analyze` shows the real sky level of a calibrated frame, in the unit of its noise. Everything else is as in
2.0.0: no field, column or figure changes its meaning or its value, and frames need no new measurement
(`MEASURE_VERSION` stays 16).

### Added

- **`FrameSummary::sky` and `FrameSummary::sky_snr`**: the sky level in the unit of `noise`, and the sky over the noise.
  The unit is one on every kind of frame: ADU for an integer file, 1/65535 of full scale for a float file (values 0 to
  1). `background` stays on the scale the frame is read on (0 to 1 for a float file) and `frame_snr` stays
  `background / noise`, which on a calibrated frame is 65535 times too small: use `sky_snr` instead. If you multiplied
  `frame_snr` by 65535 yourself, that still works, and `sky_snr` is the same number.
- `PlaneMeasurement::working_scale`: what takes the plane's own values to the unit of its noise.
- `rustafits analyze --csv` and `--json` end with two more fields, `sky` and `sky_snr`.

### Fixed

- The table of `rustafits analyze` shows the sky of a calibrated frame (`BG`) in the unit of `NOISE`. It showed 0.

## [2.0.0] — 2026-12-27

**What you gain**

- Star figures you can compare between frames. Every star is found, fitted and judged in one way, and FWHM, HFR,
  eccentricity and SNR are medians over at least 10 good stars. A frame with fewer has no figures instead of doubtful
  ones.
- Clipped, blended and extended objects no longer count towards the figures, also when a camera clips below the top of
  its range or a flat has raised the corners.
- Files read more reliably: a float file written in 0 to 65535, a 16-bit FITS file without `BZERO`, a 12- or 14-bit
  camera whose values are stored shifted up.
- New for library users: `verdict` (is this frame trailed or defocused?), `scale` (what do the numbers of a file
  mean?) and `stored` (the pixels exactly as the file states them).
- A documented library: every module on docs.rs says what it is for, and the README starts with first use.

**What breaks**

- `ImageAnalyzer::analyze` and its relatives, deprecated in 1.8.0, are gone, and so is a large part of the lower-level
  `star_measure` API.
- Every star figure is computed anew (`MEASURE_VERSION` goes from 8 to 16). Do not compare figures of 1.x with those of
  2.0: measure the frames again.
- The CSV and JSON of `rustafits analyze` have two columns fewer, and figures can be empty.
- The oldest supported Rust version is 1.90.

Converting images (`ImageConverter`), reading headers and fast detection (`detect_fast*`) keep their API. Fast detection
finds the same stars on the same pixels.

### Upgrading from 1.x

**On the command line**

| 1.x | 2.0 |
| ---- | ---- |
| `analyze` CSV and JSON with `possibly_trailed` and `psf_model` | Both are gone and later columns move: read columns by name |
| A number in every figure | Empty in CSV and `null` in JSON when the frame has fewer than 10 good stars |
| `--max-stars`: default 500, 10 to 2000 | Default 1000, 10 to 1 000 000 |
| `--psf-model` | Accepted with a warning, does nothing. Remove it |
| `rustafits-debug` | Gone |

**In Rust**

| 1.x | 2.0 |
| ---- | ---- |
| `ImageAnalyzer::analyze(path)` | `raw::read_measurement_frame(path)`, then `analysis_mode::measure_raw_frame`, then `FrameSummary::from_measurement` |
| `ImageAnalyzer::analyze_batch` | The same three calls per file, on your own threads: `examples/analyze_batch.rs` |
| `AnalysisResult` | `FrameSummary` for the figures of the frame, `PlaneMeasurement` for the stars |
| `StarMetrics` | `SeedOutcome` and its `fit` (`PlaneMeasurement::accepted()`) |
| `compute_annotations`, `create_annotation_layer`, `annotate_image` | `compute_overlay`, `create_overlay_layer`, `annotate_image_with`, on a `StarOverlay::from_measurement` |
| `FrameSummary::median_fwhm` and other figures as `f64` | `Option<f64>`: `None` when the frame is not measured |
| `FrameSummary::verdict` | `measured`, and `star_measure::verdict::judge` for trailed and defocused frames |
| `FrameOptions::psf_model` | Nothing: the profile is always chosen by the data |
| `MeasureOptions::default()` | `MeasureOptions::with_limit(n)` |
| `Domain::Calibrated { .. }` built by hand | Add `ceiling: None`, or the level at which the camera clipped |
| `with_detection_sigma`, `with_min_star_area`, `with_max_star_area`, `with_saturation_fraction` | Still compile and do nothing. Remove them |

A measurement in 2.0:

```rust
use std::path::Path;
use astroimage::star_measure::analysis_mode::{measure_raw_frame, FrameOptions, FrameSummary};
use astroimage::star_measure::raw::read_measurement_frame;

let frame = read_measurement_frame(Path::new("light.fits"))?;
let opts = FrameOptions::default();
let measurement = measure_raw_frame(&frame, &opts, None);
let summary = FrameSummary::from_measurement(&measurement, &opts);
```

### Removed

Fields and helpers that were reached only through a removed item are not listed one by one.

- **`ImageAnalyzer::analyze`, `analyze_data`, `analyze_raw` and `analyze_batch`**, deprecated since 1.8.0. Use
  `star_measure::analysis_mode` (`raw::read_measurement_frame`, `measure_raw_frame`, `FrameSummary`);
  `examples/analyze_batch.rs` measures many files. With them:
  - the types `AnalysisResult`, `StarMetrics`, `StageTiming`, `FitMethod` and `AnalysisConfig`;
  - the builder methods only they read: `with_trail_threshold`, `with_optics`, `with_mrs_layers`, `with_measure_cap`,
    `with_fit_max_iter`, `with_fit_tolerance`, `with_fit_max_rejects`. `with_detection_sigma`, `with_min_star_area`,
    `with_max_star_area` and `with_saturation_fraction` stay so that callers compile, and do nothing: `detect_fast*`
    never read them;
  - `compute_annotations`, `create_annotation_layer`, `annotate_image` and `StarOverlay::from(&AnalysisResult)`. Use
    `compute_overlay`, `create_overlay_layer`, `annotate_image_with` and `StarOverlay::from_measurement`;
  - the `debug-pipeline` feature, which made the modules `analysis` and `formats` public, and the `rustafits-debug`
    program;
  - the examples `fastdump`, `trail_test` and `bg_bench`.
- **The other ways to measure in `star_measure`**: `PsfModel`, `Mode`, `SeedSpec`, `BetaSource`, `frame_beta`,
  `frame_shape`, `prepare_plane`, `finish_plane`, `plane_beta`, `PlanePrep`, `cross_plane_flags`, `sibling_seeds`,
  `point_like_sibling_seeds`, `measure_raw_frame_with`, `green::native_seed`, `CROSS_PLANE_MATCH_PX`, the modules `beta`, `budget` and
  `population` with their types (`analysis_mode::DEFAULT_STAR_LIMIT` takes the place of `budget::DEFAULT_BUDGET`), `fit::fit_stars`, `fit_stars_with_beta` and `fit_stars_with_model`, and
  `FrameAggregates::of*`. `seeds::detect`, `seeds::field_width_of` and `FieldWidth` are private.
- **Types and fields nothing fills any more**: `FitDiagnostics` (the record of a seed is `SeedOutcome`); `Outcome` and
  `RefusalCounts` lose `NotSelected` / `not_selected` and `Trimmed` / `trimmed` (JSON that still has the two keys
  deserializes, they are ignored); `RefusalReason` loses `FitFailed`, `NonFinite`, `ResidualTooLarge`, `Defocused` and
  `Trailed` (JSON that names one does not deserialize); `PhaseTimings` loses `detect_ms` and `fit_ms`; the sub-step
  timers (`SubSteps`, `Step`, `Span`, `Leaf`) are gone.
- **`StarFlags::BLEND_NEIGHBOUR`**, `blend_neighbour`, `mark_blend_neighbours` and `FitOutcome::blend_refused`. A
  blended star is still refused (`RefusalReason::Blend`).
- **`StarFit::ap_sum`**, `AP_SUM_RADIUS_PER_FWHM`, `HfrScan` and `hfr_scan`. `StarFit::ap` takes the sum's place (see
  Added); `hfr` stays.
- **`fit`**: `trail_share` and the `TRAIL_*` constants. **`photometry`**: `NearIndex`, `point_source_match_px`, the
  `POINT_SOURCE_MATCH_*` constants, `ApertureScreens::point_source` and `rescued`.
- **`PlanePrep::zero_timings`** of the `test-support` feature.

### Changed

- **`measure_plane` measures one way.** `MeasureOptions` has no `Default`: `MeasureOptions::with_limit(n)` makes it, with
  the star limit `n` counted in voters. It gains `detection_threshold`, `block_floor` and `ring_census` and loses
  `psf_model`, `seeds`, `fit`, `noise`, `sky`, `mode`, `diagnostics`, `field_width`, `detect_width_hint` and
  `given_extended`.
- **`PlaneMeasurement::stars` holds one `SeedOutcome` per detected star**, in flux order, fitted or not: its seed, its
  fit, the reason it was refused, whether it votes. `accepted()` gives the accepted ones. The measurement also carries
  `found`, `candidates`, `visited`, `whole`, `gain`, `gain_source`, `sat_level`, `sat_evidence`, `rho`,
  `seed_extended`, `lm_iters`, `lm_evals` and the streak and ring counts below. Gone: `beta`, `beta_source`, `field_width`, `detected`, `diagnostics`, `budget`, `population`, `timings`,
  `sub_steps`; the verdict fields `trailed`, `trail_share`, `defocused`, `defocus_donuts`, `verdict_fit_failed`; and the
  counters `cross_flags`, `snr_missing`, `snr_noise`, `point_source_screened`, `aperture_below_snr`, `aperture_rescued`,
  `aperture_ratios`, `ring_sky_missing`. `snr_gain` is now `gain`; `aperture_stars` is `Option<usize>`.
- **`FrameAggregates`** loses `stars_fitted`, `stars_unsaturated`, `tflux`, `tmean_flux` and `mean_flux_rejected`: sum
  them over the stars you take. It gains `voters`, `beta`, `elongation_px`, `shape_n`, `shape_cov`, `flux_median`,
  `peak_median`, `snr_weight`, `psf_signal`, `fwhm_prepixel_px`, the extended-object counts, `chi`, `top_axis` and `measured()`. `ListMeasurement::beta` is `Option<f64>`.
- **`fit_stars_at` and `correct_at_ring` take the plane in its own units**, stated by `FitStarsOptions::domain`
  (`[0, 1]` for `Domain::Calibrated`, ADU for `Domain::RawAdu`), and `full_scale` in the same units; the gain is in
  working units. Before, the two calls read `full_scale` in different units. A caller that handed `correct_at_ring` a
  plane in working units hands it the original one. `fit_stars_at` has no `beta` argument. `FitStarsOptions` gains
  `domain`, `colour`, `scale_estimator` and `sat_level` and loses `fit`, `field_width`, `diagnostics`,
  `defocus_verdict` and `trail_verdict`; `FitOutcome` gains `field_fwhm` and loses `beta`, `beta_source`,
  `field_width`, `diagnostics` and the verdict fields.
- **`analysis_mode`.** `FrameOptions` is `detection_threshold` and `max_stars` (the star limit, 1000 by default; was
  a budget of 500). The figures of `FrameSummary` are `Option`: a frame with fewer than 10
  voters is not measured and has none. New fields: `measured`, `voters`, `whole`, `chi`, `chi_n`, `top_axis`, `top_n`,
  `extended_share`, `ring_tested`, `rings`, `gain_source`. `median_beta` is the voters' median, not only under a free
  profile. `FrameSummary::verdict` and `analysis_mode::Verdict` are gone: `star_measure::verdict` judges.
- **A star the fit never ran on is not counted as refused**: `RefusalReason::Unfitted`, `RefusalCounts::unfitted()`;
  `RefusalCounts::total()` leaves it out.
  `RefusalReason` has new reasons for the new fit (`NoConverge`, `Amp`, `Line`, `Runaway`, `Quality`, `Clipped`,
  `SkyNotFlat`, `WideFaint`, `Border`, `NoFlux`).
- **A clipped star stays in the list, flagged `SATURATED`, and never votes.** Each star is judged at the clip level of
  the nearest well-measured clipped cores instead of one level per plane, so a sensor that clips under the top of its
  range, or a flat that raised the corners, no longer hides clipped stars. A core with too few pixels under the level is
  refused `MostlySaturated`.
- **`Domain::Calibrated` has a second field, `ceiling`**: the level at which the camera clipped, in the plane's units,
  when you know it. `None` is right when you do not; the crate's own readers state none. `Domain` implements
  `Default`.
- **On a calibrated plane a fit reads the noise at the star's place**, not one noise for the plane.
- **`star_measure::domain`**: `noise_model`, `noise_model_with`, `sky_level`, `background_residual`,
  `background_residual_from` and `noise_mrs` take one more argument, `mask: Option<&[bool]>`, the pixels to read. `None`
  reads them all, as before.
- **The sky of a calibrated plane is the median of every finite pixel**, zeros and negatives included. It can be 0 or
  negative: `frame_snr` is then 0 and `snr_weight` is `None`. The sky of a raw frame is as before.
- **The gain has a stated source and no invented value** (`GainSource`): the file's own (`SLM_GAIN`, else `EGAIN`); on a
  raw frame the photon-transfer slope of its background; `sky / noise²` when the sky is positive; else none, and the
  figures carry no photon term.
- **A raw frame's `EGAIN` is read per ADU of the file.** A 12- or 14-bit camera whose values are stored shifted into 16
  bits states its gain per ADU of the sensor; the measurement reads `EGAIN / 2^shift`.
- **The scale of a float file is told from its pixels** by one rule, for FITS and XISF alike: a file written in 0 to
  65535 is no longer read as if it were in 0 to 1, and one hot pixel above 1 no longer changes the scale of the file.
  `DATAMAX` is read in the units of the file. An integer XISF (UInt8, UInt32) is measured in its own ADU.
- **`BITPIX` 16 without `BZERO` is read as written** (every reader, the image converter too): signed values, negatives
  kept, as `PixelData::Float32`. With a `BZERO` card that states 0 it is unsigned data stored less 32768. `BZERO` 32768
  is read as before.
- **An XISF of `Int32` samples is refused**: it is not a format of the specification, and was read as floats.
- **`OverlayStar`s come from every accepted fit** (`StarOverlay::from_measurement`), more stars than before.
- **Command line.** `analyze` prints 23 columns (`possibly_trailed` and `psf_model` are gone, so columns after them move);
  a figure a frame does not have is an empty cell, `null` in JSON; a frame with fewer than 10 voters reads `no_stars`.
  It no longer says that a frame is trailed or defocused (`frame_verdict` in CSV and JSON, the table's verdict): a library
  user asks `star_measure::verdict`. `--max-stars` is the star limit, here and for `--annotate` of the converter (default
  1000, was 500; 10 to 1 000 000, was 10 to 2000). `--psf-model` is accepted, warns and does nothing.

### Added

- **`star_measure::raw::read_measurement_frame`**, the reader for a measurement: an integer file is a raw frame in its
  ADU, a float file a calibrated one, a colour file is measured on its G plane.
- **`star_measure::verdict`**: `judge` says from one frame's own figures whether it is Not measured, Trailed or
  Defocused, and why (`Reason`), by fixed limits; it never compares frames. A satellite across the frame does not make
  it Trailed. `Verdict::withholds` is true for Not measured only.
- **Ring stars** (`MeasureOptions::ring_census`, on in `analysis_mode`): `ring_tested` and `rings` count the brightest
  stars that are images of the telescope's pupil, the sign of a defocused frame.
- **Streak facts**: `judged`, `streak_share` and `streak_cover` of a `PlaneMeasurement`, and the module
  `star_measure::streak`: how much of the frame is covered by objects that look like lines, not stars.
- **`FrameAggregates::elongation_px`**: how much longer than wide the stars are, in pixels. The aggregates also carry
  the voters' `beta`, `chi`, `top_axis`, `fwhm_prepixel_px` and their counts.
- **`StarFit::ap`**: a star's light in discs of fixed radii, `4 x 2^(k/2)` px from 4 to 32, each less its own ring of
  sky, so that the same star can be compared between two frames; on a Bayer mosaic it is twice the green sites' light.
  `photometry::disc_sums` reads it. New too: `fwhm_eff`, `pre_snr`, `sigma_d`, `weight` and the flags `VOTER`,
  `GAUSSIAN` and `BLOCK`.
- **`fit_stars_in_rounds`**: `fit_stars_at` where the caller sees the fits so far and names the next stars.
- **`MeasureOptions::block_floor`** (`BlockFloor`): for a caller that needs a number of good stars, to
  register frames say: the brightest stars are fitted until it is met.
- **`ListFit::stands`** and `ListRefusal::NotMeasured` in the list entry (`measure_raw_frame_and_list`). A listed
  position on a detected star takes that star's own fit, so it does not depend on the star limit.
- **`star_measure::night_gain`**: a camera's gain from pairs of raw frames of one night, for cameras that write no
  `EGAIN`. The measurement does not use it.
- **`astroimage::scale`**: what the numbers of a file mean: the value of one sample on the 0 to 1 scale and the rule that
  told it, the unused low bits of a 16-bit file, the level at which the frame clips. `near_zero_master_is_counts`
  settles a float dark or bias near zero; `file_gain` gives the gain per ADU of the file, and
  `star_measure::raw::raw_file_gain` reads it from a raw file.
- **`astroimage::stored`**: the values as the file stores them, without the display scaling: `Layout`, `Reader` (rows by
  position, for several threads) and `read_stored` (a whole image of any format as `f32`).
- `rust-version` in the manifest, and documentation of every public module. The package on crates.io no longer carries
  tests, plans and packaging files.
- `examples/seed_dump.rs` and `examples/star_dump.rs`, in the repository: the detected and the measured stars of frames
  as tables.

### Fixed

- A FITS keyword that begins with `BZERO` (`BZERO1`) was read as `BZERO`, and a number with a Fortran `D` exponent was
  cut at the `D`.
- A crowded star whose sky ring was covered by its neighbours is measured on the part it owns.
- A plane measured under `MeasureOptions::mask` or `FitStarsOptions::mask` reads its noise and its sky from the present
  pixels only; before, a plane mostly absent took the noise of the fill, and no star was found. A star's disc sums
  (`StarFit::ap`) are read under a mask too, out to the first absent pixel. Without a mask no bit moves.

## [1.10.0] — 2026-11-24

FITS files read from `.fits.gz`, `.fz` and extension HDUs (PR #5), a public header reader that follows Athenaeum's
catalog rules, and a Moffat profile with the caller's own beta. No pixel of a plain FITS or XISF file decodes
differently, and `MEASURE_VERSION` stays 8; the XISF header values that read differently are listed under Changed.

### Changed

- **The header values rustafits decides by are read by Athenaeum's catalog reader**, as the new `header` module ports
  it: the FITS reader's `XBAYROFF` / `YBAYROFF`, the XISF reader's Bayer offsets, `star_measure::raw`'s `BITPIX` /
  `BZERO` / `BSCALE` / `DATAMAX` / `EGAIN` and `rustafits info --facts`; the crate-private copy of the older Analysis
  rules (`formats::stored_keys`) is gone. A Bayer offset is read as the catalog's `frames.xbayroff` / `ybayroff`
  columns are, so the render, the Analysis and the catalog agree. The built-in and `-k` columns of `rustafits info`
  and `--all` / `--json` are unchanged: they list the decode's own keywords. What reads differently after the
  switch, for library users:
  - FITS: nothing. A FITS file's `BITPIX` / `BZERO` / `BSCALE` / `DATAMAX` / `EGAIN` and its offsets are read on the
    key as written, the first card winning, as before (`HIERARCH egain` is still not `EGAIN`). On 38,691 real FITS and
    XISF files (an Athenaeum catalog and the test folders) no number or fold moves.
  - XISF, `DATAMAX` / `EGAIN` / offsets: the last `<FITSKeyword>` of a name wins (was the first non-empty one, so an
    empty value after a real one now hides it); a value
    is read as written, so a ` / comment` after a number makes it no number (`XBAYROFF = 1 / off` is 0,
    `EGAIN = 1.5 / e-/ADU` and `DATAMAX = 0.9 / saturation` are absent); a Fortran exponent such as `1.5D0` is read
    for `DATAMAX` / `EGAIN` and is no number for an offset; `1.5'` (a stray quote) is no number; an offset's fraction
    is cut, not rounded (`0.6` is 0, was 1); an infinite offset (`inf`) is now odd, so it folds (was 0); a value that
    holds a `<FITSKeyword>` element is no second keyword (the offset it names is absent, the pattern unshifted).
  - XISF, the Bayer offsets only: the name is the one written (` XBAYROFF` and `xbayroff` are not `XBAYROFF`);
    `DATAMAX` / `EGAIN` names are still trimmed and upper-cased.
  - An XISF header with no `<?xml` declaration or no `</xisf>` has no `DATAMAX` / `EGAIN` and no offsets (a warning
    names the file); `read_header_key_map` and `read_frame_facts` refuse such a file, as Athenaeum's catalog does.
    The XISF header is read up to 64 MB there (the pixel reader allows 100 MB).
  - A gzipped, tile-compressed or extension-HDU FITS file is read by its logical header, the header the pixel reader
    decodes. The catalog reads the primary header of a `.fits` with an image extension, so for that class a fact here
    and the catalog's column can differ.

### Added

- **`header`** (public): `header_text`, `header_key_map` / `read_header_key_map` and `HeaderKeyMap`,
  `resolve_default`, `read_frame_facts` and `FrameFacts` (the facts of a frame as the catalog's scanner reads them,
  `serde` with camelCase names; `FrameFacts`, `HeaderField`, `HeaderValue` and `HeaderFormat` are
  `#[non_exhaustive]`, and a `FrameFacts` document missing a later field decodes). `rustafits info --facts` prints
  one JSON object per line, the `file` as given first, then the `FrameFacts` fields (a file that cannot be read gives
  `{"file": …, "error": …}`); the `cli`
  feature now also enables `serde` and an optional `serde_json`.
- **FITS: gzipped, tile-compressed and extension-HDU images (PR #5)** — `.fits.gz`
  (gzip magic bytes), `.fz` tile-compressed images (RICE_1, GZIP_1, GZIP_2,
  HCOMPRESS_1, PLIO_1, lossless or quantized floats) and an image in the first
  image extension behind an empty primary (`NAXIS = 0`) are read through
  [`fitsio-pure`](https://crates.io/crates/fitsio-pure) (pure Rust, its
  `parallel` feature on the rayon already in the tree). Its uncompressed
  header and big-endian data unit then go through the plain reader's own
  keyword parsing and BZERO / BSCALE / BITPIX conversions, so metadata
  (channels, Bayer pattern incl. `XBAYROFF` / `YBAYROFF`, flip) and pixels
  equal those of the same image stored plain. `read_header` / `rustafits info`
  list the image HDU's cards; for a tile-compressed image that is the image's
  logical header (`ZBITPIX`, `ZNAXISn`, … as `BITPIX`, `NAXISn`, …; table and
  compression keywords dropped). Directory inputs pick up `.fz`. Plain FITS
  with the image in the primary HDU is read in place exactly as before
  (same bytes, same speed). 26 MP 16-bit frame (64-core x86_64): plain 46 ms,
  `.fz` RICE_1 ~120 ms, `.fits.gz` ~310 ms.
- **`PsfModel::Moffat(β)`**: a Moffat profile at the caller's own β, on the config wire as `{"moffat": β}`. It fits as
  `PsfModel::Fixed` does, in one pass and with no β sample, and `Moffat(4.0)` measures bit for bit like `Moffat4`
  though it is a different config value. A β outside 1.5 to 100 fails to decode with "moffat beta must be within
  [1.5, 100], got X". `"auto"` and `"moffat4"` serialize as before, so no stored hash moves.
- **`examples/decode_hashes.rs`**: a decode-hash harness. `cargo run --release --example decode_hashes -- FILES_OR_DIRS`
  prints a SHA-256 of what `ImageConverter::read_raw` returns for each file and of the output of every converter
  mode (`plain`, `downscale2`, `downscale3`, `preview`, `no-debayer`, `vng`, `rgb`, `rgba`); `--synthetic <dir>`
  first writes 20 synthetic FITS files (every BITPIX, BZERO 0 and 32768, both row orders, widths of every
  remainder modulo 8, an OSC file with Bayer offsets, f32 with NaN, f32 RGB). Run it before and after a change to
  a reader: two runs that agree prove no decoded bit moved. It uses the public API only, so it builds against an
  older checkout.

## [1.9.1] — 2026-11-23

A test hook for downstream goldens. No library output moves and `MEASURE_VERSION` stays 8.

### Added

- `star_measure::PlanePrep::zero_timings` under the `test-support` feature (`#[doc(hidden)]`, not semver-covered):
  zeroes a record's `PhaseTimings` and its verdict time, the only stored fields that differ between two runs on the
  same plane, so a downstream test can pin a stored first pass byte for byte. It replaces a rewrite of the record's
  serialised tail that such a test had to do, which broke on any change of the field order.

### Fixed

- `tests/fast_detect_real.rs`: the "fast is not slower than slow" assertion runs in a release build only, the
  file header's command. The host application's workspace test run builds this crate at opt-level 2 with debug
  assertions; there, on a 16-core machine, the slow path's parallel stages finished first on `osc.fits` (225 ms
  against 160 ms) and the test failed with every detection gate passing. The count and coverage gates still run in
  every build. No library code changes.

## [1.9.0] — 2026-11-19

The forced-list entry for photometric zero points: `measure_raw_frame_and_list`
fits and sums a caller's list of catalogue positions on the plane the Analysis
measurement measured (mono, or a Bayer mosaic's green sites), and a mosaic
reports its green-site aperture correction apart, never applied. Additive: no
existing output moves and `MEASURE_VERSION` stays 8.

### Added

- `measure_raw_frame_and_list`: on a Bayer mosaic the first callback's `PlaneMeasurement::detected` carries the matched
  filter's seeds, as on a mono plane: in the frame's own pixels (file row order, the pixels of the stars' fits), each
  peak the green-sum peak halved in the plane's working units (about 0.8 of the star's brightest green site above the
  sky, on the scale of `noise.sigma`), each flux the green sites' own sum. They are lent to the callback only: the
  returned measurement and every figure of it are unchanged (`detected` stays empty on a mosaic).
- `star_measure::PlaneMeasurement::reported_aperture_correction`, `reported_aperture_stars` and
  `reported_aperture_se`: the aperture correction a Bayer mosaic measures on its green sites, reported apart and never
  applied. The growth flux at `5F` sums the green sites within the disc and scales the sum by the star's own fitted
  model's all-sites over green-sites sum within `5F` (the model point-sampled at the pixel centres, as the fit
  evaluated it), so the dependence of a green sum on where the star's centre falls on the checkerboard cancels
  (±10 % per star at FWHM 1.25 px, ±3 % at 1.5, ±0.5 % at 1.8). A disc whose green share is outside 0.45 to 0.55, or a
  model whose green share is outside 0.35 to 0.65 or has no light, refuses the star; every candidate screen is the mono
  path's. `None` / 0 on every other path.
- `star_measure::CFA_APERTURE_VERSION` (2): the version of that number, bumped when only it changes. 1 divided the
  green sum by the constant lattice density 0.5; 2 is the phase-matched growth above. `MEASURE_VERSION` stays 8.
- `star_measure::analysis_mode::measure_raw_frame_and_list` with `ListRequest`, `ListPlacement`, `ListFit`,
  `ListAperture`, `ListTimings`, `ListMeasurement` and `ListRefusal` (all `#[non_exhaustive]`): the Analysis
  measurement, then a caller's list of native-pixel positions fitted and summed on the same plane (mono, a mosaic's
  green sites). Two callbacks of the caller drive it. The first builds a `ListRequest` (`fit_positions`, the centre
  tolerance) from the measurement; the first fit pass fits those positions at the measurement's β and field width with
  the saturation verdict and the plane's mask, the near-clip class is the measured plane's own clip floor, and a detected
  star other than a list star's own detection (the nearest one within the larger of the tolerance and one field FWHM)
  keeps its `3F` disc out of the ring sky. The second callback gets those fits, in request order, and returns a
  `ListPlacement`: the seeds of a second fit pass (`refit_positions`) and the centres, radii and sky annulus of the
  aperture sums. `None` from it ends the list with the first fits alone. No aperture correction is measured: both passes
  take the given unit correction, so no growth curve runs. Each fit returns its fitted centre, model flux, SNR, flags and
  whether it was kept (accepted, not saturated or near the clip, centred within the tolerance of its seed).
  Each `ListAperture` is a plain sum (no fit) at a position, in the fits' working units: the sky-subtracted sum inside
  `radius_px` and one per extra radius, a pixel on the edge counting by its 4 × 4 sub-sampled share of the disc; on a
  mosaic the green sites only, each green phase less its own sky and the sum scaled by the disc's area over its green
  area. The sky is the mean over the phases of the annulus' grouped median (a fractional level read out of quantised
  data, the quantum taken from the data: 1 on a 16-bit camera, 4 or 16 on a 14- or 12-bit one scaled to 16 bits; the
  plain median otherwise), with the annulus' scatter and the highest pixel within a peak radius. `on_frame` is false
  and every number NaN when the annulus or a disc leaves the plane, a site pixel in a disc is not finite or the annulus
  holds no present pixel. A placement whose annulus starts inside the largest disc (less than its radius plus 0.75 px) is
  unusable and ends the list with the first fits alone. The quantum is read from the window's gaps, each a whole
  multiple of it, so a float file's `f32`-coded lattice stays quantised. `ListMeasurement` also carries the second pass's fits (`refits`), the plane's near-clip level
  in working units (`clip_level`), the refusals of both passes and the wall time of the three steps (`ListTimings`). No
  list is measured on a trailed or defocused plane (neither callback is called and the result is `None`: the plane's
  verdict is the reason), for an empty request or for a tolerance that is not positive. A debayered three-plane file
  returns an empty `ListMeasurement` with `refusal == Some(ListRefusal::ColourFrame)`. With the `test-support` feature,
  `ListFit::test_kept` / `test_refused`, `ListAperture::test_new` and `ListMeasurement::test_new` build rows for a
  caller's own tests.

The Analysis measurement is bit-identical with and without a list (a test pins every `StarFit` field, every
`FrameSummary` field and every `PlaneMeasurement` field but the wall-clock `timings` / `sub_steps`, on a mono frame,
an RGGB and a GBRG mosaic and a 3-plane file, with both passes and the apertures run); `MEASURE_VERSION` stays 8.

No existing output moves: `measure_green_sites` still returns `aperture_correction` `None`, no star's `signal`
changes, and `aperture_stars`, `aperture_se`, `aperture_ratios` and the population's `aperture_se` are as before.
`MeasureOptions` and `FitStarsOptions` gain no field. `PlaneMeasurement` gains three public fields, so it can no
longer be built by a struct literal outside the crate (no known caller does).

## [1.8.0] — 2026-11-05

The Analysis-mode entry of Athenaeum's star measurement moves here (port plan
phase 4): the raw-frame input, the measurement with the frame figures its
Analysis tab shows, and the two helpers under them, copied from Athenaeum's
`analysis/` at e6344ddd, the float code unchanged. Athenaeum's Analysis tab,
Blink and plate-solve gate call them. Plus the XISF `XBAYROFF` / `YBAYROFF`
fix (see Fixed): the raw input leaves the offsets to the readers. Additive for
existing callers, bar that fix.

Port plan phase 5: `rustafits analyze` and `convert --annotate` measure with
`star_measure::analysis_mode`, so the CLI prints the numbers Athenaeum's
Analysis tab shows. The annotation API draws any star list, not only a legacy
`AnalysisResult`. `ImageAnalyzer::analyze*` is deprecated and goes in 2.0. A
FITS `XBAYROFF` / `YBAYROFF` is read by Athenaeum's rule. The library stays
additive, hence a minor bump; the CLI's numbers change by design (see Changed).

### Added

- **`star_measure::raw`**: `read_raw_frame` reads a FITS / XISF file as a
  `RawFrame` (mono, a Bayer mosaic or RGB planes, in the file's ADU) with the
  facts the measurement needs: full scale, the clip from `DATAMAX`, the gain
  from `EGAIN`. The header facts are read by Athenaeum's own header-value
  rules, copied into the crate (not by `ImageConverter::read_header`'s
  parsing), so that the Analysis numbers do not move on any input, malformed
  header values included; the Bayer pattern is the readers' own (both fold
  `XBAYROFF` / `YBAYROFF`).
- **`star_measure::analysis_mode`**: `FrameOptions` (6.0 σ, Moffat 4, 500
  stars: Athenaeum's Analysis defaults), `measure_raw_frame` and
  `FrameSummary` (the frame figures the Analysis tab shows: medians, frame
  SNR, SNR weight, PSF signal, background and noise, trail R², refusals,
  verdict). Together with `raw`, the stable entry of `star_measure`;
  `FrameOptions` and `FrameSummary` are `#[non_exhaustive]`, so fields can be
  added in 1.x.
- **`star_measure::green`** (a Bayer mosaic measured on its green sites) and
  **`star_measure::trail`** (trail R²: the Rayleigh statistic of the measured
  stars' angles): the two helpers `analysis_mode` calls, public like the rest
  of `star_measure`'s submodules, outside the stable entry.
- **`StarOverlay` and `OverlayStar`**: the star list the annotation functions
  draw: each star's position and ellipse shape in the pixels the frame was
  measured on, and the frame's median FWHM. `StarOverlay::from_measurement`
  builds one from an `analysis_mode` measurement, and `StarOverlay::from(&result)`
  from a legacy `AnalysisResult`. Both are plain structs with public fields, so
  a caller can fill one from its own measurements. Their fields are fixed for
  1.x.
- **`compute_overlay`, `create_overlay_layer`, `annotate_image_with`**: the
  three annotation tiers (raw geometry, a transparent RGBA layer, burn-in) over
  a `StarOverlay`. `compute_annotations`, `create_annotation_layer` and
  `annotate_image` stay and give the same results: they call the new functions.
  `StarAnnotation` now derives `Debug`, `Clone`, `Copy` and `PartialEq`.
- **`rustafits analyze --detection-threshold <SIGMA>`** (2 to 20, default 6.0),
  **`--psf-model moffat4|auto`** (default `moffat4`) and **`--max-stars <N>`**
  (10 to 2000, default 500): the three settings of Athenaeum's Analysis tab.

### Changed

- **`rustafits analyze` and `convert --annotate` measure with
  `star_measure::analysis_mode`**, so their numbers change: they are Athenaeum's
  Analysis numbers (a 6.0 σ matched-filter threshold, a Moffat profile with
  beta fixed at 4, the brightest 500 good stars), no longer `ImageAnalyzer`'s.
  `convert -a` draws the stars that measurement kept. On `analyze`:
  - the table's VERDICT column replaces TRAIL. A frame the measurement judges
    trailed, defocused or without stars shows that word, `-` for its medians,
    and `--sort` by a metric ranks it after every other frame;
  - the CSV and JSON keep their first 19 columns in their order and append six:
    `channels`, `stars_refused`, `frame_verdict`, `measure_version`,
    `detection_threshold`, `psf_model`;
  - `median_beta` is empty (`null` in JSON) unless `--psf-model auto`, because
    Moffat 4 fixes beta;
  - `--max-stars` is the star budget the measurement works with. On
    `convert --max-stars` it is now 10 to 2000: a value below 10 is refused.
- `analyze` and `convert -a` run about as fast as before on 26 MP frames (the
  timing ran on a loaded machine, so there are no percentages), with 0.1 to
  0.25 GB more peak memory at one and at two jobs. The `-j` default for both
  stays 2.
- `convert -a` now fails a file that the measurement's reader refuses (it reads
  the file's ADU facts, `star_measure::raw::read_raw_frame`), even when a plain
  render could read it. The error names the file. `analyze` refuses the same
  files.
- `examples/analyze_batch.rs` shows `analysis_mode` (rayon over files, one
  shared pool) and takes the files on the command line.

### Deprecated

- **`ImageAnalyzer::analyze`, `analyze_data`, `analyze_raw` and
  `analyze_batch`**: use `star_measure::analysis_mode` (`raw::read_raw_frame`,
  `measure_raw_frame`, `FrameSummary`). They are removed in 2.0. `detect_fast*`
  and the builder are not deprecated.
- The CLI flags of the old analyzer, still accepted so scripts keep running and
  hidden from `--help`; each prints a warning on stderr and goes in 2.0:
  `analyze --sigma` (now `--detection-threshold`, for another detector: default
  6.0, it was 5.0), `--measure-cap` on `analyze` and `convert` (no effect: the
  budget is `--max-stars`) and `analyze --no-debayer` (no effect: a mosaic is
  measured on its green sites).

### Fixed

- XISF: `XBAYROFF` / `YBAYROFF` (`<FITSKeyword>`) are folded into the Bayer
  pattern, as they are for FITS since 1.7.0: an odd `XBAYROFF` swaps the 2×2
  cell's columns (RGGB → GRBG), an odd `YBAYROFF` its rows (RGGB → GBRG). A
  mosaic with an odd offset was debayered with the wrong phase by the
  super-pixel and the VNG render (red and blue exchanged, or green and
  magenta), and with one odd offset `ImageAnalyzer`'s green interpolation
  (`analyze*`, `detect_fast*`) took red / blue sites for green. `read_header`
  and `rustafits info` report the folded pattern. An XISF offset is read by
  Athenaeum's rule for header values, copied into the crate: a number, rounded
  (`0.6` counts as 1), the first non-empty value of the keyword, so that the
  XISF figures of Athenaeum's Analysis tab, which always read it this way, do
  not move on any input. Since 1.8.0 the FITS reader reads its offsets by
  Athenaeum's FITS rule too (see the FITS entry below); the two rules still
  differ on a fraction, on an empty first card and on blanks around the name.
  The keyword list of `read_header` and `rustafits info` still shows
  `XBAYROFF` by `ImageHeader`'s own rule, so on an unusual value it can differ
  from the folded pattern. The offsets are folded onto whatever pattern
  the file declares (`BAYERPAT` or `<ColorFilterArray>`), as that tab always
  did: a file whose `<ColorFilterArray>` already includes its odd offset has it
  counted twice. Files without the keywords, or with even offsets, read and
  render exactly as before.
- FITS: `XBAYROFF` / `YBAYROFF` are read by Athenaeum's catalog rule: a quoted
  value (`'1'` counts as 1), the keyword in any case, and the first card of a
  repeated keyword. The reader used to take the integer prefix of an unquoted
  card only (`'1'` read 0), to match upper case only and to keep the last card
  of a repeat, so on such a file its Bayer pattern disagreed with the one
  Athenaeum's catalog records, and the render and the measurement used the
  wrong phase. A fractional value still truncates in FITS (`0.6` is 0) and
  rounds in XISF (`0.6` is 1): that is each format's rule in Athenaeum, kept by
  design. A file with plain integer offsets reads exactly as before.

## [1.7.0] — 2026-11-04

Athenaeum's star-measurement path moves here (`star_measure`, `stats`),
bit-identical to Athenaeum's own copy, which Athenaeum has now dropped for a
re-export of this one; plus CFA green-site helpers and the `XBAYROFF` /
`YBAYROFF` fix (see Fixed). Additive for existing callers, hence a minor bump.

### Added

- **`star_measure`**: Athenaeum's one star-measurement path — per-star Moffat
  fit with canonical axes, per-frame β, frame aggregates, sky and noise, the
  Analysis budget (≤ N stars over the field), trail / defocus verdicts, refusal
  counts — copied from `athenaeum-core` at 0b6fb183 with only paths, serde
  gates and visibility changed. Bit-identical to Athenaeum's copy on the same
  machine: its 288 module tests pass here exactly as Athenaeum's own do, and a
  full dump of every entry point over synthetic fields and the test frames is
  byte-for-byte the same from both copies. Athenaeum now uses this copy (port
  plan phase 3, Athenaeum PR 23): its own is gone, and the switch moved no
  number — its full test suite with the exact aarch64 pins, the digest of
  Athenaeum's `main` against the switched branch, and a star probe over its
  whole star-test corpus all came out identical.
  `star_measure::adapter` lists the `#[doc(hidden)]` helpers Athenaeum's
  stacking calls; they are outside semver. `MEASURE_VERSION` (8) comes along.
- **`stats`**: the robust statistics `star_measure` reads (median / MAD /
  biweight midvariance two-sided about the median, the 1/16 stratified sample,
  noise-scale factors), from Athenaeum's `integration::stats`.
- Features **`serde`** (off by default: `Serialize` / `Deserialize` on the
  `star_measure` and `stats` types, the wire Athenaeum stores) and
  **`test-support`** (`StarFit::test_at` and `PlanePrep::for_pin` for
  downstream tests).
- `astroimage::lm_counters` under `lm-counters`, without `debug-pipeline`.
- **`processing::cfa`**: green-site helpers for measuring a raw CFA mosaic
  without interpolation — `green_mask` (`true` on the green sites, file row
  order), `green_sum` (`G1 + G2` per 2×2 cell at half width and height, equal
  to twice the green plane of `super_pixel_debayer_f32`) and `green_phase`
  (the G1 sample of every cell, a half-resolution plane of real samples for
  sky / noise statistics). Odd last row / column left out; `BayerPattern::None`
  gives an empty result. Parallel (rayon).

### Changed

- `libc` is a regular dependency (the thread CPU clock of
  `star_measure`'s sub-step timers, unix), no longer tied to the `cli` feature.

### Fixed

- FITS: `XBAYROFF` / `YBAYROFF` are folded into the Bayer pattern. It used to
  come from `BAYERPAT` alone, so a file with an odd offset was debayered with
  the wrong phase — red and blue exchanged (odd X and Y), or green and magenta
  (one of them) — by both the super-pixel and the VNG render, and with one odd
  offset the analysis' green interpolation took red / blue sites for green. An
  odd `XBAYROFF` swaps the 2×2 cell's columns (RGGB → GRBG), an odd `YBAYROFF`
  its rows (RGGB → GBRG). `read_header` reports the same folded pattern. Files
  without the keywords, or with even offsets, read and render exactly as before.
- Docs:
  - README and CLAUDE.md no longer claim that `rustafits analyze` shows
    Athenaeum's numbers: Athenaeum's Analysis tab has measured with its own
    `star_measure` module since 2026-10-24.
  - CLAUDE.md lists what Athenaeum and solvemyastro use from rustafits, including
    the `analysis::fitting` / `analysis::background` functions behind Athenaeum's
    stacking numbers.
  - `docs/platesolving.md` no longer says solvemyastro drives `platesolving`.
  - The Athenaeum integration guide marks which of its sections still apply.
  - The plan to move `star_measure` into rustafits is
    `docs/superpowers/plans/2026-11-03-star-measure-port.md`; its bit-identity
    tools are in `scripts/star_measure_port/` (`port_digest.rs`, the digest of
    every entry point, and `mac_check.sh`, the aarch64 gate run).

## [1.6.0] — 2026-10-24

Render-path speed work (same bytes), selectable PNG compression, and fixes.
One behaviour change: `save_processed` / `convert` refuse an unsupported
output extension (see Changed), hence a minor bump when released.

### Added

- **A new CLI (clap)** with batch conversion. The classic
  `rustafits in.fits out.jpg` writes the same bytes as before. New: several
  inputs and directories (`-r` mirrors the tree under `-o DIR`), output next
  to the input by default, `-o FILE|DIR|-` (stdout), `-f jpg|png`,
  `-n/--skip-existing`, `-j/--jobs` (default min(4, cores), 2 with
  `--annotate`) and `--threads`, a progress bar and summary, `-v` per-file
  timings, `--quiet`, `--vng`, short flags `-q -d -p -a`. Errors in one file
  don't stop the batch (exit 1 at the end); bad output names are rejected
  before any work; writes are atomic (temp file + rename). 9 real 26 MP
  frames on 4 cores: 0.9 s in one call vs 2.5 s for a shell loop.
- **`rustafits info`**: header summary without reading pixels (size, type,
  Bayer, exposure, filter, gain, temperature, date, object; `-k KEY` extra
  columns, `--all`, `--json`, `--csv`).
- **`rustafits analyze`**: per-frame stars, FWHM, HFR, eccentricity, SNR,
  SNR weight, background, noise, trail flag — library defaults, i.e. the same
  numbers Athenaeum shows. `--sort … --reverse`, `--json`, `--csv`, arcsec
  with `--focal-length/--pixel-size`, parallel frames, progress bar.
- **`rustafits completions <shell>`** (bash, zsh, fish, elvish, powershell).
- **`ImageConverter::read_header`** → `ImageHeader` (layout + every FITS card
  or XISF FITSKeyword/Property, `get(key)`), without reading pixel data.
  New public types `ImageHeader`, `HeaderKeyword`, `FileFormat`.
- **The `cli` feature** (default): clap, clap_complete and indicatif are
  optional and only the binary needs them — library users can set `default-features = false`.
- **`encode_png`**: in-memory PNG encoding next to `encode_jpeg`.
- **`PngCompression`** (`None` / `Fast` / `Balanced` / `High`) with
  `ImageConverter::with_png_compression`, `ImageConverter::save_processed_with`
  and the CLI flag `--png-compression`. The default `Fast` writes exactly
  what `save_processed` always wrote. On a 6252 × 4176 RGB render: none
  ~0.1 s / 78 MB, fast ~0.27 s / 77 MB, balanced ~7.8 s / 30 MB, high ~12 s /
  28.5 MB.
- **`OutputFormat::from_path`**: the extension → format rule, public so a
  caller can validate an output path before processing.

### Changed

- **Unsupported output extensions are an error.** `.png` → PNG; `.jpg`,
  `.jpeg` or no extension → JPEG; anything else (e.g. `.tif`) used to receive
  a JPEG stream silently and now fails before anything is written.
  `convert()` and the CLI check it before reading the input.
- **CLI `--log` writes to stderr**, keeping stdout clean; it is now an alias
  of `-v/--verbose` and prints one line per file with timings instead of the
  settings banner.
- **CLI usage errors exit with code 2** (clap's convention); conversion
  failures still exit 1.

### Changed — same bytes, less time

- **Render passes run in parallel.** Mono: stretch and gray → RGB/RGBA fused
  into one pass over 32K-pixel chunks, no full-frame gray buffer. Colour: the
  three planes and alpha interleaved per chunk in parallel. `vertical_flip`
  swaps row pairs in parallel. Chunks start on multiples of 8 pixels, so the
  SIMD bodies and scalar tails (which round differently) see exactly the
  pixels they saw before. `process_data`, 4 cores: mono.fits RGB 101 → 39 ms,
  RGBA 127 → 51 ms; osc.fits RGB 58 → 43 ms, RGBA 70 → 44 ms.
- **FITS 16- and 32-bit samples are read straight into the pixel buffer** and
  converted in place: no 52 MB raw copy for a 26 MP frame; `read_raw` on
  mono.fits 39.8 → 30.9 ms.
- End to end (CLI, median of 7): mono.fits → JPEG 379 → 281 ms, osc.fits →
  JPEG 180 → 138 ms.

### Fixed

- FITS: BITPIX 16 files with BZERO 0 are read correctly — data stored as
  unsigned with a −32768 offset (more than 1 % negative samples) gets the
  32768 offset; signed data clamps negatives to 0 instead of wrapping them to
  32768–65535.
- `cargo test` passes on x86_64: the two bit-for-bit fitting pins (recorded
  on aarch64) failed there since they were added — and with them the AUR
  PKGBUILD's `check()`. They stay exact on aarch64 and allow
  1e-12 · max(1, |pin|) per field elsewhere (libm rounding; iteration counts
  and flags still exact).
- `rustafits … | head` exits quietly instead of panicking on a closed pipe.
- CLI help and README gave `--max-stars` a default of 200; the CLI default is
  500 (the library default stays 200).
- README claimed `--log` shows stretch parameters; it shows the settings.
- CLAUDE.md and docs/athenaeum-integration.md now document
  `with_vng_debayer()` (native-resolution VNG in the render pipeline).
- `bg_bench` asserts a float32 input instead of panicking out of bounds.

### Tests

- The replaced single-pass render bodies kept as oracles: chunked stretch vs
  one pass for every kernel the host runs (dispatch, scalar, SSE2, AVX2),
  sizes 0–17, around the chunk size, RGB and RGBA, NaN; parallel flip vs the
  serial body; a test that a misaligned split *would* change bytes. PNG:
  default level pinned to the old encoder output, every level round-trips.
  Output extension rules. `tests/cli.rs`: the binary end to end on synthetic
  FITS (classic form vs the library, batch, -r, -n, stdout, failures).

## [1.5.0] — 2026-10-24

Six commits since 1.4.0, all speed work on the analysis kernels from the
star-measurement work in the host application. Every change keeps the output
bit for bit: the previous bodies are kept as test oracles and the new code is
pinned against them as bits. Minor, not patch: the crate gains a feature and
public API under it (`lm-counters`).

### Added

- **The `lm-counters` feature and `analysis::fitting::lm_counters`**:
  debug-only Moffat solver counters (solves, iterations, accepted and refused
  steps, Jacobian and cost passes computed and reused, pixels and a window-size
  histogram, by parameter count); `lm_counters()` reads them and
  `lm_counters_reset()` clears them. Zero numeric effect; without the feature
  none of it is compiled.
- **The `bg_bench` example** (requires `debug-pipeline`): times the background
  mesh and the multiresolution noise against the previous bodies.

### Changed — same bits, less CPU

- **Background mesh and multiresolution noise.** The B3 smoothers run their
  interior as contiguous slice passes (the same five-tap f32 add order per
  pixel); bicubic interpolation takes per-column tables built once; the
  per-cell MAD median is an integer selection on reusable scratch. Single
  thread on a 6224 × 4168 mono plane: mesh 0.97 → 0.50 s, noise 0.61 → 0.11 s.
- **Moffat Levenberg–Marquardt normal equations.** The pass is monomorphized
  for the two parameter counts the solvers build (7 at a fixed β, 8 at a free
  one) with fixed-size accumulators in registers — NEON lanes on aarch64
  (multiply then add, never fused), fixed-size scalar code elsewhere — and a
  refused step reuses JᵀJ / Jᵀr instead of rebuilding the same bits. Measure on
  three real frames, single thread: 10.97 → 6.07 s, 4.66 → 3.19 s,
  16.62 → 10.43 s.
- **Moffat Jacobian columns on aarch64**: two pixels per NEON step, one lane
  per pixel, each lane running the scalar expression in the same operand order
  (`vdivq_f64` is the correctly rounded division, never a reciprocal
  multiply); an odd last pixel and every other target run the scalar row. A
  further 3–5 % on the same frames.

### Tests

- The new accumulators and the two-pixel kernel against the scalar code as
  bits (signed zeros, subnormals, an infinity; every β arm, both θ columns,
  every window size 12–60), and the whole solver against a verbatim copy of
  the previous one on every fixture star and arm, the free ln-β arms included.
  Mutation checks (an FMA, a reciprocal instead of the division, a wrong lane)
  fail them. The `lm-counters` test is ignored by default.

## [1.4.0] — 2026-10-12

Seven commits since 1.3.0, all in the analysis Moffat fitter
(`src/analysis/fitting.rs`), from the star-measurement work in the host
application. Minor, not patch: the crate gains public API under
`debug-pipeline`. The 1.3.0 entry points (`fit_moffat_2d`,
`fit_moffat_2d_fixed_beta`) return the same output as before, pinned by golden
tests recorded before each change.

### Added

- **`fit_moffat_2d_bounded` and `Moffat2DBoundedResult`** (under
  `debug-pipeline`): a free-β elliptical Moffat fit that carries ln β with
  caller-supplied bounds, so β never leaves the caller's range and the step is
  even across it. A `subsample` factor k ≥ 2 fits the pixel-integrated Moffat
  (model and Jacobian are the mean over k × k midpoint sub-samples of each
  pixel), so the β of an undersampled star is no longer read high; k = 1 is the
  point model.
- **`fit_moffat_2d_fixed_beta_conditioned`** (under `debug-pipeline`): a
  fixed-β fit on a conditioned problem, with the θ column of the Jacobian at its
  correct sign. It accepts a fixed β above 20 (up to the Gaussian limit at 100)
  for a caller whose per-frame β reaches it; at β ≤ 20 its output equals the
  previous fixed-β arm.

### Changed

- The solver's β switch is now an internal `BetaParam` (fixed, free linear,
  free in ln β); the free linear arm that `fit_moffat_2d` runs is unchanged
  operation for operation.

### Fixed

- Both new fitters refuse a solve that never left its start (they return
  `None` instead of the starting parameters), and a step refused by a guard
  before the first accepted step no longer spends the reject budget.

## [1.3.0] — 2026-09-20

Fifteen commits since 1.2.0, from three cycles of the stacking work in the
host application: the M4a quality round (detection levels, the XISF reader),
the full-resolution debayer option, and two performance tiers on the analysis
kernels. Minor, not patch: the crate gains public API. One feature-gated struct
is marked `#[non_exhaustive]` — see **Changed** for why that is not a major.

### Added

- **`DetectionLevels` and `ImageAnalyzer::with_detection_levels`.** The fast
  detector used to pick its two ladder levels from a bright-pixel rank budget
  derived from `max_stars` — blind to sky brightness — and then descended
  through a fixed 30-σ arm and a per-tile adaptive pass until the cap was
  reached, so a caller that wanted a threshold-defined population had no way to
  ask for one. `DetectionLevels::NoiseRelative { k1, k2 }` puts the two levels
  at `background + k·noise` and runs only those two arms; `DetectionLevels::
  Absolute` takes the two levels verbatim in ADU above background, for a caller
  that pre-filters the image and must keep the threshold still while the filter
  reshapes the population. `RankBudget` stays the default and reproduces the
  previous behaviour exactly.
- **`ProcessConfig.vng_debayer` / `ImageConverter::with_vng_debayer`** route a
  CFA frame through the gradient debayer (`processing::vng`) instead of the
  super-pixel one, keeping the native pixel grid. Off by default; the two
  debayers reduce differently (super-pixel *is* a 2× downscale), and the new
  path applies the whole `downscale_factor` rather than inheriting the `/2`
  compensation.
- **`LmResult::iters`** (under `debug-pipeline`): the Levenberg–Marquardt
  solvers report their iteration count, so a caller can pin that an arithmetic
  change left the control flow untouched.

### Changed

- **`LmResult` is `#[non_exhaustive]`** (under `debug-pipeline`). It is a
  solver *result*: nothing outside the crate has a reason to construct one, and
  every in-tree destructure already uses `..`. The attribute lets the solvers
  grow report fields without a major bump each time. If you destructure it
  exhaustively, add `..`.
- **XISF float samples keep the u16-domain convention on purpose.** The reader
  briefly stopped scaling Float32/Float64 samples by 65 535 (the render pipeline
  is provably invariant to a uniform rescale), then restored it: other consumers
  of this reader spill the samples into ADU-domain scratch and hand them to
  ADU-domain detectors. The convention is now a documented cross-crate contract
  rather than an accident.

### Fixed

- **XISF: the largest `<Image>` wins, `byteOrder="big"` and `bounds="lo:hi"` are
  honoured, and an un-parsable `<Image>` candidate no longer fails the whole
  read.** A master written by an external tool carries a same-size weight map
  after the data; the reader used to take the first image it saw. The
  multi-image scan introduced a regression — a parse error in any candidate
  failed the read — which is closed with fixture tests; Float64 samples keep
  f64 arithmetic until the final cast.

### Performance

All bit-identical to the previous code unless stated; measured on real
26-megapixel frames on a 10-core machine.

- **The adaptive detector takes the caller's background/noise pair** instead of
  recomputing it, skips the dead noise-map interpolation, and borrows a
  single-channel luminance rather than copying it (detect −15…−18 ms per plane,
  background −40 ms).
- **`estimate_noise_mrs`** runs on ping-pong buffers (peak residency unchanged
  — the à-trous layers are the floor — but no per-layer allocation).
- **HFD measurement** (`hfd_at`) uses a single-copy scratch window with an
  interior fast path, a static r² table and selection-based medians; the
  histograms are built in parallel. Detection on a 6224×4168 frame −45 %.
- **The Moffat solver does one transcendental per sample-iteration**:
  `base^-β` is evaluated once and its derivative is `−β·power/base`; `powi`
  replaces `powf` when β is integral; the residual vector is reused from the
  last accepted Jacobian pass; the Cholesky solve runs on a thread-local
  scratch. Control flow untouched — over 180 solves (36 stamps × fixed
  β 2.5/4/6/10 + free β) the iteration count and convergence verdict are
  identical, positions move ≤ 7e-15 px and fluxes ≤ 2e-14 relative — while a
  fit takes 30–35 % less time. A `debug_assert` pins the one contract the reuse
  relies on (`params[7]` equals the fixed β).

## [1.2.0] — 2026-09-06

### Added

- **`FastStar::eccentricity` — the fast detector measures star shape.** It was
  computed only by the full analysis path, so anything reading `detect_fast`
  could not tell a star from a streak; a plate solver would happily build
  quads out of streak fragments and return a confident, wrong position. The
  moment maths is now shared (`shape_from_moments`) and runs for every fast
  detection: 0 is round, approaching 1 is a streak.

  The stamp follows the star's own size (2 × HFD, clamped) rather than a fixed
  width. This is the whole point of the change: a window narrower than the
  object sees only its bright core and reports it round, which is exactly what
  happens on wind-shaken frames whose stars are 13 px across.

  Read this rather than `sx`/`sy` when the question is "star or trail".
  Those come from the optional Moffat fit, which declines almost everything on
  a trailed frame — leaving them zero precisely when the shape matters most.
  Measured on real frames: healthy fields sit at median eccentricity 0.50,
  frames whose stars are streaks at 0.97.

  Minor, not patch, on the same reasoning as v1.1.0's `FastStar` additions:
  the struct gains a public field.

### Documentation

- `docs/platesolving.md` is new — what the crate does and does not provide for
  a solver (detection, quads, the shape gate above), written against the
  shipped API rather than an intended one. `docs/detection.md` and
  `docs/fitting.md` gained the sections that had drifted out of them.
- README, `CLAUDE.md` and `docs/usage.md` describe the API as it ships: the
  VNG entry point, `encode_jpeg`, and the fact that a one-shot-colour frame
  rendered through `ImageConverter` still goes through the half-resolution
  super-pixel path.

## [1.1.0] — 2026-09-05

### Added

- **`processing::vng::vng_debayer_f32` — full-resolution 8-gradient VNG
  demosaic.** Unlike `super_pixel_debayer_f32`, which averages each 2×2 CFA
  block and so halves both axes and broadens every star profile, VNG keeps the
  native pixel grid and returns planar RGB at the input geometry. This is what a
  one-shot-colour frame needs when the output is going into stacking rather than
  onto a screen. Validated against an external reference demosaic on real
  26 MP frames: median |difference| on interior pixels is 0 in green and ~3e-5
  in red and blue on a 0..65535 scale. Bit-identity with another implementation
  is not a goal — gradient thresholds are an implementation choice.

  The interior pass runs on rayon in 64-row bands. The split is by output row
  only and every band reads the same immutable mosaic, so the result does not
  depend on the thread count or on where a band boundary falls; a serial
  reference in the test module pins that. Measured on a 6248×4176 frame:
  3.9 s serial → 0.74 s.

- `encode_jpeg` — in-memory RGB/RGBA → baseline JPEG (4:2:0) encoding on the
  library surface, for embedders that need JPEG bytes without a file write
  (Athenaeum's Perseus preview). Backed by the same encoder `save_image` uses;
  RGBA alpha is read and discarded, so callers pass frames through without a
  de-interleaving copy.

- **Adaptive multi-level fast detection** replaces the single global threshold:
  a falling-threshold ladder with an occupancy mask, a saturation-aware level
  clip and a per-tile deep background, so long-focal-length and
  nebula-swamped fields still yield enough well-centroided stars to solve.
  `detect_fast`/`_data`/`_raw` use it; the analysis-UI detector is untouched.
- `build_quads_multi` — quad-pool densification for sparse fields via a
  configurable per-star group size. `build_quads` is preserved exactly as the
  `group_size = 4` case.
- Per-star SNR on `FastStar`. `detect_stars_adaptive` already computed an
  aperture-photometry SNR and discarded it; exposing it lets a solver re-rank
  its quad pool, because extended nebula and galaxy knots carry huge flux at
  low SNR and would otherwise crowd the top of a flux-ranked pool. No behaviour
  change on its own — the consumer opts in.
- Opt-in PSF centroid refinement: `ImageAnalyzer::with_centroid_refine`, plus
  `FastStar { sx, sy, fwhm }`. Default OFF, so `detect_fast` output is
  unchanged unless asked. `raw_x`/`raw_y` keep the pass-1 intensity-weighted
  centroid alongside the refined one, so a caller can compare the two per frame.
- `AnnotationConfig::ellipse_scale` (default 1.2× FWHM, was a hardcoded 2.5×).
  The old scale drew ~50 px lassos on oversampled frames, where clean single
  stars visually covered their neighbours and read as blends.
- `tracing` as a facade (no subscriber in library code): the analysis
  pipeline's already-measured stage durations are now also emitted as
  structured `debug!` events instead of being available only as returned
  `StageTiming`/`FastDetectTiming` data.
- `DataType` is re-exported, so consumers and tests can build an
  `ImageMetadata` without reaching into a private module.

### Changed

- **JPEG encoding moved off the `turbojpeg` C binding to a pure-Rust
  libjpeg-turbo reimplementation** (`libjpeg-turbo-rs`, pinned to `=0.8.0`).
  Output was **byte-identical** in every comparison run — the full-frame
  `cocoon`, `mono` and `osc` test images hash the same under both backends on
  aarch64, and a width sweep matches C libjpeg-turbo byte-for-byte on aarch64
  and x86_64 — and encode time is unchanged (69.1 ms vs 69.0 ms for a 6252×4176
  frame at q90 on Apple Silicon).

  The point is the build, not the speed: `turbojpeg-sys` compiled libjpeg-turbo
  from source and therefore required **cmake and nasm**. Those are now gone from
  the README install instructions, the Homebrew formula, the PKGBUILD, the RPM
  spec and the CI jobs — `cargo install rustafits`, cross-compilation and distro
  packaging need nothing beyond the Rust toolchain. The crate is now what
  `rustafits.spec` already claimed: no C dependencies.

  0.8.0 is the first release we build on because it carries the fix for a 4:2:0
  trailing-MCU divergence from C libjpeg-turbo that we reported upstream
  (issue #362, fixed in 0.7.0). See `docs/libjpeg-turbo-rs-issue.md` for the
  verification table and the re-check procedure for future version bumps.

- `save_image` no longer builds an intermediate RGB copy for RGBA frames: the
  encoder reads 4 bytes per pixel and discards alpha itself, so a `W*H*3`
  allocation per frame is gone.

- **Out-of-range JPEG quality now clamps to 1..=100 instead of returning an
  error.** The `turbojpeg` binding rejected a quality outside 1..=100; the new
  encoder clamps, and `encode_jpeg` now makes that explicit. This also changes
  `ImageConverter::save_processed` (shipped in 1.0.1), which passes its
  `quality` argument straight through — a call that used to fail with
  `Image save failed` now succeeds at the clamped quality.
  `ImageConverter::with_quality` and the CLI already clamped/validated, so they
  are unaffected.

- Pass-2 measurement now rejects blended close pairs. Tight pairs used to
  collapse into one elongated pseudo-star, and slightly wider ones fragmented
  into two survivors each measuring the other's light: on a dense oversampled
  bench frame ~31 % of measured stars had a second significant peak inside
  their fitting window.

### Fixed

- **A frame containing NaN no longer renders black.** `compute_stretch_params`
  skips non-finite samples; quickselect is comparison-based, so a single NaN
  in the sample set poisoned the median and MADN and every stretch parameter
  came back NaN — with no error anywhere. Float FITS/XISF routinely carries NaN
  in registration borders and rejected pixels. A fully non-finite frame now
  falls back to neutral parameters; scattered NaN pixels still render black
  individually, which is the right display for missing data.
- **The fast detector's star cap is applied after a full scan, not in scan
  order.** `scan_region` returned as soon as `max_stars` detections had
  accumulated — row-major, so on a dense frame the fast path only ever saw a
  horizontal stripe (on `cocoon.fits`, all 500 stars sat above y = 1470 of
  4176, a 3 % overlap with the slow pipeline's top 100). Plate solving received
  spatially degenerate star sets, and registration fitted a transform on one
  stripe and extrapolated it across the frame.
- Per-star fit sigma is floored at the field sigma from bright-star
  calibration. On defocused frames the per-star half-max estimate collapsed and
  shrank the fit window to ~5 px, reporting 0.5–3 px FWHM for true 9–16 px
  stars. Defocused reference sets now land within ~5 % of an external
  measurement tool.
- `moments_ellipse` confines its initialising moments to the circular fitting
  disc instead of summing over the whole square stamp, where corners and
  neighbouring stars skewed the initial axis ratio and angle enough to strand
  the LM fit in a rounder local minimum. Matched-set eccentricity delta against
  an external per-star reference improves from a median of −0.019 to −0.007,
  and theta RMS from 19.7° to 13.8°.
- The FITS reader rejects `NAXIS3` outside {1, 3} with an error naming the
  offending value, instead of letting it flow through and corrupt downstream
  channel-count assumptions. `NAXIS < 3` keeps the mono default.
- XISF headers containing a dangling `&` in element text load again.
  quick-xml 0.41 rejects a lone ampersand where 0.36/0.37 read straight
  through; the reader opts back into permissive parsing. XISF headers are
  machine-written so this is rare, but a malformed one should still render
  rather than fail to load.
- XISF `Uint8` samples scale by 257, not 256, so 255 maps to 65535 — 8-bit data
  rendered about 0.4 % darker than the same image stored as `u16`.
- `ImageConverter::with_downscale` clamps its factor to ≥ 1; zero divided by
  zero inside the downscale kernels.

### Dependencies

- quick-xml 0.41, nalgebra 0.35, lz4_flex 0.14, ruzstd 0.9, base64 0.23.
- The unused `criterion` dev-dependency is gone.

## [1.0.1] — 2026-05-07

### Fixed

- **FITS `ROWORDER` interpretation now matches astronomical-software
  convention.** The `flip_vertical` flag computed by the FITS reader had
  its truth condition inverted: it was set when `ROWORDER='TOP-DOWN'`
  (the case that *doesn't* need a flip) and cleared when `ROWORDER` was
  absent or `'BOTTOM-UP'` (the cases that *do*). The corrected rule:

  | `ROWORDER`     | `flip_vertical` |
  | -------------- | --------------- |
  | `TOP-DOWN`     | `false`         |
  | `BOTTOM-UP`    | `true`          |
  | (missing)      | `true`          |
  | (other)        | `true`          |

  This matches PixInsight, ds9, Siril, and AstroImageJ — all of which
  treat the absence of `ROWORDER` as bottom-up by default and flip for
  screen display. The comparison is now case-insensitive so non-canonical
  spellings (`'top-down'`) are still recognized.

### Behavior change for downstream consumers

This is a **semantics change** for the existing `ImageMetadata.flip_vertical`
field, not an API change. Files that previously rendered "right-side up"
under the inverted rule will now render flipped 180° vertically (and vice
versa). For libraries written by N.I.N.A. and similar capture software
(which set `ROWORDER='TOP-DOWN'` explicitly), the displayed JPEG will
*no longer* be flipped — the on-screen orientation will match what
PixInsight shows for the same file.

Consumers that pass `flip_vertical` through to a UI overlay (e.g., star
annotations) automatically stay aligned with the rendered image because
the flag still flows from a single source.

## [1.0.0] — 2026-04-14

First stable release. Establishes a public API commitment: additive changes may
land in 1.x; breaking changes will require 2.0.

### Added

- **Plate solving module** (`astroimage::platesolving`) — quad-based pattern
  matching, gnomonic (TAN) projection, proper-motion propagation, RANSAC
  outlier filter, WCS solution (`WcsSolution`), and similarity/affine/SIP
  transform fitting (`TransformFitter`). Reusable for both catalog-matched
  plate solving and frame-to-frame star registration. rustafits does not
  touch the filesystem — callers pass pre-loaded star lists.
- **Fast star detection** — `ImageAnalyzer::detect_fast`, `detect_fast_data`,
  and `detect_fast_raw` methods that produce lean `FastStar { x, y, peak, flux }`
  centroids in ~300–500 ms on a full-frame image (release build). The pipeline
  skips PSF calibration, second-pass detection, Levenberg–Marquardt Moffat
  fitting, SNR photometry, and trail detection. Intended for pipelines that
  only need positions and brightness ordering — blind plate solving, quad
  hash matching, quick previews.
- New public types: `FastStar`, `FastAnalysisResult`, `FastDetectTiming`.
- New dependency: `nalgebra = "0.33"` (used by the plate-solving transform fit).
- `criterion` as a dev-dependency for future benchmarks.

### Changed

- README gains a "Fast star detection" section with a code example, method
  table, pipeline description, and field tables for the three new result types.

### Removed

- Orphan benchmark `benches/plate_solve.rs` (referenced an API from an earlier
  design iteration that was superseded during development).

### Notes

- No migration required. All changes are additive. Existing consumers of
  `ImageAnalyzer::analyze` and the precise pipeline are unaffected.
- Fast detection produces pass-1 centroids (~0.3–0.5 px accuracy). Use
  `analyze` when you need FWHM, eccentricity, HFR, SNR, or any PSF metric.

[1.1.0]: https://github.com/eg013ra1n/rustafits/releases/tag/v1.1.0
[1.0.0]: https://github.com/eg013ra1n/rustafits/releases/tag/v1.0.0
