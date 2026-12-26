# Changelog

All notable changes to rustafits will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased] — the one yardstick (a breaking release: the major bump is made at release time)

`MEASURE_VERSION` 11. Star measurement is ONE path: a matched filter lists the stars, rule D's star limit picks the voters,
the fit of record runs on every seed, the frame figures are read off the voters. The released path (the frame beta and
its sample, the plane-level defocus and trail verdicts, the budget and population modes, the cross-plane rule) is gone.
Every number a fit, a frame or a list star carries is recomputed (the stage hashes and Analysis rows that read one with it).

### Added

- **A star's light in discs of fixed radii** (Athenaeum issues #82 and #83). `StarFit::ap` holds, for the radii
  `4 x 2^(k/2)` px (4 to 32), the light in the disc less the plain mean of the ring of the next two radii;
  `photometry::disc_sums` reads it, on a Bayer mosaic as twice the green sites' light. It replaces `StarFit::ap_sum` (the
  light within 3 ring FWHM, NaN on a mosaic): a disc of each frame's own FWHM holds more of a soft frame's star, so two
  frames could not be compared by it. `HfrScan` and `hfr_scan` are gone (`hfr` is unchanged), and so is
  `AP_SUM_RADIUS_PER_FWHM`. Where a star falls on a mosaic's checkerboard moves one sharp star either way (up to 10 % at
  1.25 px FWHM, 1 % at 1.9 px) and leaves a median over stars alone. Every other figure of every image is bit for bit as
  before. `MEASURE_VERSION` 16.

- **`star_measure::fit_stars_in_rounds`** (Athenaeum issue #50): `fit_stars_at` on the seeds the caller names, round by
  round. The plane is prepared once, the caller is handed the fits so far and answers with the next seeds or none, and a
  seed that is never named is still a neighbour of the ones that are. `fit_stars_at` is this with every seed named, so no
  measured number moves. `FitOutcome::seeds` counts the seeds fitted.

- **`star_measure::night_gain`: the camera's gain from one night's raw lights** (Athenaeum issue #71). `pair_cells` gives
  the background cells (level, pixel variance) of two consecutive raw frames, stars masked and cells with a clipped pixel
  left out; `cells_gain` puts the photon-transfer line through the cells of a night's pairs, by the fit `gain` uses for
  one frame. For a host whose lights state no `EGAIN`; no calibration frame is needed. Nothing in the crate calls it, so
  no measured number moves (`NIGHT_GAIN_VERSION` 1).

- **`astroimage::stored`: one reader of a file's stored values** (Athenaeum issue #73). `Layout` (data offset,
  `SampleKind`, width, height, planes) comes from the FITS reader's own header parse, from a file or from header bytes;
  `Reader` reads rows of an uncompressed primary-HDU image by position, so threads may share it; `read_stored` gives the
  whole image of any format the crate reads, in `f32`, an XISF float less the lower bound its `bounds` state. The display
  reader `read_raw` gives what it gave, except on a FITS header it misread: `BZERO1` counted as `BZERO`, and a number with a
  Fortran `D` exponent was cut at the `D`. `scale::FileScale` has no `read_raw_unit` (it was not released): `of_path` reads
  stored values, so a FITS integer under a `BZERO` / `BSCALE` other than the usual ones is no longer clamped to
  0..65535 before its scale is told.

- **`astroimage::scale`: what a frame's stored numbers mean** (Athenaeum issue #70). `of_path`, `Scale::of_u16` /
  `of_f32` and a mergeable block-by-block `Accumulator` give a frame's scale record: the value of one sample on the 0-1
  scale with the rule that decided it (integer container, the float rule of #48, which moved here unchanged, or an XISF's
  `bounds`), or why it cannot be told; `shift`, the zero low bits all samples of a 16-bit file share; and the raw level
  where the frame clips (at least 3 pixels tied at the maximum and outnumbering the 16 steps below it). The measurement
  reader takes its float scale from it. `scale::near_zero_master_is_counts` settles a float dark or bias near zero that
  states no scale: the unit range, unless it would then scatter more than the frame it is subtracted from; no answer when
  that frame has no scatter. XISF `bounds` have one reader for the pixels and the record;
  an `Int32` XISF, not a format of the specification, is refused instead of being read as floats.

- **A raw frame's `EGAIN` is read in the file's ADU** (Athenaeum issue #54). A 12- or 14-bit camera written shifted into
  16 bits states its gain per sensor ADU (the ZWO SDK's value, as N.I.N.A. writes it); the raw measurement now reads
  `EGAIN / 2^shift`. `star_measure::raw::raw_file_gain` gives that figure and `scale::file_gain` is the rule. A frame
  with no shift reads `EGAIN` as written.
- **A 32-bit integer frame that stays within 65535 holds counts** (`Rule::Counts32`, unit 1/65535; Athenaeum issue #70).

### Changed (breaking)

- **A calibrated plane's sky is the median of every finite pixel** (Athenaeum issue #70), zeros and negatives included,
  and its scale and noise-scale factors come from the same sample; a sample cut at 0 read a dark sky high. The sky can
  be 0 or negative: `frame_snr` is then 0 and `snr_weight` is `None`. A raw frame's sky does not change.
- **The gain has no fallback** (Athenaeum issue #70). It is the stated gain (`SLM_GAIN`, e- per 1.0 of the file's own
  values, else `EGAIN`); else a raw frame's cells; else `sky / noise²` when the sky is positive; else the frame has no
  photon term and `gain_source` is `GainSource::None` (`Fallback` and the figures 16 000 e- per unit and 1.0 e- per ADU
  are removed). `PlaneMeasurement::gain` is `Option<f64>`.
- **BITPIX 16 with a `BZERO` card that states 0 is data stored less 32768** (`scale::fits_bzero`, Athenaeum issue #70):
  read as unsigned 16-bit, as `BZERO` 32768, by every reader; the header alone decides.
- **BITPIX 16 with no `BZERO` is read as written** (Athenaeum issue #70): signed values, negatives kept, as
  `PixelData::Float32`, with no lift by 32768 and no clamp; the unit is the container's, 1/65535, and a raw frame of one
  clips at 32767. A file with `BZERO` 32768 is unchanged.
- **A calibrated plane reads the camera's stated ceiling as its full scale** (Athenaeum issue #47). `Domain::Calibrated`
  gains `ceiling: Option<f64>`, the level (in the plane's own unit) at which a clipped pixel stood before the flat
  divided it: a 12- or 14-bit camera written unscaled clips far under one unit, and the clipped-star test, which reads
  its range from the full scale, then missed those stars once the flat had raised the corners over them. With a ceiling
  the verdicts are those of the plane divided by it; pixels, fluxes, gain and noise keep their unit, and no rule or
  threshold of the test changed. `None` measures bit for bit as before, and the readers (`read_measurement_frame`, so
  Analysis) state none. `MEASURE_VERSION` 14 (13 was never released). `star_dump`'s list takes an optional ceiling
  column.
- **The star SNR reads the plane's noise correlation again** (Athenaeum issue #57). The fit's own SNR (the vote and the
  fit's SNR thresholds) and the voters' figure take `kappa(A)` over the aperture and the debayer's shot spreading on a
  plane stated `Mixed` or `Unknown`, so debayered colour files and integrated masters measure differently; a mono light
  and a Bayer mosaic are bit for bit as before. `MEASURE_VERSION` 15.

- **`star_measure::measure_plane`** is the entry; `measure_plane_released`, `measure_green_released`, `ReleasedOptions`,
  `ReleasedMeasurement`, `ReleasedFrame`, `Mode`, `SeedSpec`, `PsfModel`, `BetaSource`, `frame_beta`, `frame_shape`,
  `fit_stars_with_model`, `prepare_plane` / `finish_plane` / `plane_beta` / `cross_plane_flags` / `sibling_seeds` /
  `point_like_sibling_seeds`, `PlanePrep`, `Population*`, `BudgetReport`, `detect_width_hint` and the `beta`, `budget`
  and `population` modules are removed. `FieldWidth` is crate-private.
- **`fit_stars_at(plane, w, h, seeds, opts, pool)`** drops its `beta` argument and fits each seed with the one fit,
  outside the screen and the limit, then runs the post-fit steps (ring sky, aperture SNR, aperture correction, half-flux
  radius). `FitStarsOptions` mirrors `MeasureOptions` (`domain`, `colour`, `scale_estimator`, `sat_level`, the gain) and
  loses `field_width`, `diagnostics`, `defocus_verdict`, `trail_verdict` and `fit`; `FitOutcome` loses `beta`,
  `beta_source`, `field_width`, `diagnostics`, `defocused`, `defocus_donuts`, `trailed`, `trail_share` and
  `verdict_fit_failed` and gains `field_fwhm`.
- **`fit_stars_at` and `correct_at_ring` take the plane NATIVE, in `opts.domain`** (a `Domain::Calibrated` plane is
  read in `[0, 1]`, a `RawAdu` plane in ADU). Before, `fit_stars_at` converted the plane to the working units itself
  while `correct_at_ring` and `full_scale` stayed in whatever units the caller held, so a caller that passed LN's
  `[0, 1]` plane with `full_scale` 1.0 had its aperture correction screened out whole. Now both calls convert the plane,
  `full_scale` (native) and the gain (working units) in one place; the gain is the caller's `gain_e_per_working_adu`,
  else the frame's own as `measure_plane` reads it, in `correct_at_ring` as in `fit_stars_at`; a call without
  `full_scale` reads the plane's own saturation plane in both. A caller that handed `correct_at_ring` a working-unit
  plane hands it the native one.
- **Removed or crate-private**: `fit::fit_stars` and `fit_stars_with_beta` (removed), `seeds::detect` and
  `seeds::field_width_of` (crate-private), `frame::of*` (removed), `analysis_mode::Verdict` (removed; the judge is
  `star_measure::verdict`), `MeasureOptions::default()` (removed; `MeasureOptions::with_limit(n)` is the constructor).
- **`stars_refused` / `RefusalCounts::total()`** count the fits that were refused, as before: a seed no fit was made for
  (`RefusalReason::Unfitted`: not visited by the star limit, not a candidate, or stopped by the screen) is not a refusal
  and is counted apart (`RefusalCounts::unfitted()`; `accounted()` still adds up to every seed).
- **`MeasureOptions`** has no `noise` and no `sky`; **`PlaneMeasurement`** gains the aperture and reported aperture
  figures, `clip_floor`, `clip_evidence`, `rho`, `shot_spread` and `gain_source`, and loses `detected` (a caller reads
  `stars[i].seed`); `seed_extended` is added; `green::native_seed` is removed. `Domain` implements `Default`.
- **`analysis_mode`**: `FrameOptions { detection_threshold, max_stars }` (`psf_model` is gone; `max_stars` defaults to
  1000, `DEFAULT_STAR_LIMIT`, range 10 to 1 000 000). `FrameSummary` has no `verdict`; its figures are `Option`
  (`None` when the frame is not measured, under 10 voters) and it gains `measured`, `voters`, `whole`, `chi`, `chi_n`,
  `top_axis`, `top_n`, `extended_share` and `gain_source`. `median_beta` may be `None` on a measured frame.
  `trail_r_squared` is the voters' Rayleigh R^2 at the pre-pixel width. `measure_raw_frame_with` is removed.
- **CLI 2.0**: 23 columns (`possibly_trailed` and `psf_model` are gone); `--psf-model` is hidden and ignored with a
  warning; `--max-stars` defaults to 1000 and accepts 10 to 1 000 000; a frame under 10 voters prints `no_stars` with
  empty figures.
- **`star_measure::verdict::Verdict::withholds`** is true for Not measured only (Athenaeum issue #29: verdicts are
  labels). A Trailed frame keeps its figures, as a Defocused one already did; `makes_unusable` is unchanged.
- **Integer XISF** (UInt8, UInt32) is read in the file's ADU by the measurement readers (the display reader is
  unchanged), so `EGAIN` and `DATAMAX`, which are in file units, apply to it.
- **A BITPIX 32 file** whose header the catalog's parser rejects is now refused by the measurement reader (it was read
  as calibrated).
- Moffat-profile helpers the released path alone used are removed from `photometry` (`integrated_beta`, the sibling
  and population arguments of `aperture_correction` and `ring_skies`, `NearIndex`, the point-source screen).

### Removed

- **The blend-neighbour mark** (Athenaeum issue #56): `StarFlags::BLEND_NEIGHBOUR` and `StarFlags::blend_neighbour`
  (its `"blendNeighbour"` name with them), `FitOutcome::blend_refused` and `mark_blend_neighbours`. Nothing had set the
  mark since the one yardstick, so no measured number moves. Bit 16 of the flags byte is free. The blend refusal itself
  is unchanged.
- **What the one yardstick left without a user in `star_measure`** (Athenaeum issue #75); no measured number moves:
  - `FitDiagnostics`. The per-seed record is `SeedOutcome`.
  - `RefusalReason::{FitFailed, NonFinite, ResidualTooLarge, Defocused, Trailed, BetaBound}`: no fit is refused for them.
    The frame verdicts `verdict::Verdict::{Trailed, Defocused}` are another type and stay. `RefusalReason::ALL` has 21
    entries. JSON of your own that names one of the six as a `RefusalReason` no longer deserializes.
  - `RefusalCounts::not_selected` and `trimmed`, always 0, and `Outcome::NotSelected` and `Trimmed`. JSON that still has
    the keys `notSelected` and `trimmed` deserializes; they are ignored.
  - `PhaseTimings::detect_ms` and `fit_ms`, always 0; `background_ms` and `noise_ms` stay.
  - `adapter::envelope_floor_factor`, a doc-hidden re-export.
  - The sub-step timer recorder: `SubSteps`, `Step`, and `substeps`' `Span`, `Leaf`, `span`, `leaf` and `N_STEPS`. Every call
    of the detection and the noise model passed none. `substeps::thread_cpu_ns` stays.

### Fixed

- **The reader states a float plane's full scale** (Athenaeum issue #48; no `MEASURE_VERSION` bump: 12 is unreleased and
  raw and unit-range frames do not move). `raw::read_measurement_frame` took a float FITS as `Domain::Calibrated` with
  its samples as written, so a file written in 16-bit ADU (0 to 65535) was read as if in [0, 1]: its sky 0 to 1 ADU and
  `EGAIN` x 65535 per unit 65535 times off, mended only in the saturation verdict (#35 A6-A7, from the plane's pixels).
  The reader now reads the plane's family and full scale from exact counts (`float_scale`: ADU when more than 1 in 1000
  of the finite pixels stand above two units, else the unit range; the first rung of the family's ladder, unit 1, 2 or
  ADU 65535, 131071, ..., the plane is neither beyond nor under) and divides the plane by it (`x / 65535` for a file in
  ADU; a unit-range file at one unit is left bit for bit); the stated gain is `EGAIN` x 65535 x S for a unit-range file
  and `EGAIN` x S for a file in ADU. `read_raw_frame` takes a float FITS and XISF Float32 by the same rule instead of
  the plane's maximum (a unit-range plane with a pixel at 1.5 reads as unit range), and an integer plane wider than 16
  bits (BITPIX 32, XISF UInt32) takes the smallest `2^k - 1` at or above its maximum as full scale. The saturation test
  of a `Domain::Calibrated` plane no longer guesses its full scale: `norm` is one unit (a host that states a plane
  calibrated states its unit range). The scale is counted on the samples the measurement reads (a mosaic's green sites,
  a three-plane file's G plane, a mono plane all of it) and divides the whole frame, so a pedestal under the red and
  blue sites does not move the green sites' scale; `read_raw_frame`'s `DATAMAX` is read in the file's units (x65535,
  capped at full scale, when it is at most twice the `S` units the unit-range plane was read at or is the plane's
  maximum; as written otherwise), and a UInt16 XISF is read as the integer plane it is (65535, `DATAMAX` as written).
- **A clipped star is judged on its own region and listed flagged, never a voter** (`MEASURE_VERSION` 11, issue #35).
  The one saturation level per plane is replaced by the released verdict's three clauses run per star at the local clip
  of the nearest certified cores (`star_measure::sat`): a clip under 0.9 of full scale, a full-well clip under the ADC
  tie, a clip where the flat is high and a core clipped on one to four pixels are flagged, and an unclipped star above
  the centre's clip votes. A flagged star stays in the list flagged `SATURATED`, fitted without its pixels at or above its
  level; it is in no frame figure, and a core with too few pixels under its level is refused `MostlySaturated`. The list
  and `stars_refused` (stored in Analysis rows) move on a raw frame with clipped stars.
- **A crowded star is no longer refused `NoFlux` for a sky its neighbours own** (`MEASURE_VERSION` 10, issue #24). The
  fit window's growth curve returned a non-finite half-flux radius when the outer 30 % of its rings held no pixel because
  neighbour masks or the frame's edge cut the star's area short; the curve now goes back to half its rings and ends there
  (the glow rule, else the last sky-free ring), the apertures the star owns (Stetson 1990). A curve at 16 rings with no
  pixel in its sky rings is still `NoFlux`. No growth curve that was finite moves.
- **A Gaussian-limit fit whose window grew after the switch can vote** (`MEASURE_VERSION` 10, issue #25). A free Moffat
  that ended at β's upper bound is refit as a Gaussian; when the Gaussian's width then needed a bigger window, the
  window grew and the Moffat at the bound was never fitted there, so Δχ² stayed NaN and the star was refused its vote
  (`GaussianWeak`). The Moffat at β's bound is now refit in the grown window, from where the free fit ended, on the
  pixels and the noise the Gaussian was solved with, and a refit that does not settle still leaves no vote. A fit whose
  window did not move is not touched.

### Added

- **`FrameAggregates::elongation_px`** (Athenaeum issue #29): the frame's smear in pixels, the median over the shape
  voters of each star's long-axis FWHM less its short-axis FWHM before the pixel's box, the short axis debiased by the
  star's own debiased eccentricity (b = a * sqrt(1 - e^2)); the same voters and the same plain median as `eccentricity`,
  and `None` exactly where it is `None`. No existing figure moves; `MEASURE_VERSION` stays 11.

- **The plane's streak facts** (Athenaeum #29, module `star_measure::streak`): `PlaneMeasurement` gains `judged` (the
  seeds whose fit window was tried: every outcome but `Unfitted`), `streak_share` (the judged seeds refused `Line`,
  `Runaway`, `CentreAtRim` or `CentreMoved`, as a share weighted by the star limit's design weights; `None` when none was
  judged) and `streak_cover` (the cells of the plane's 8 × 8 grid that hold 5 or more judged seeds with a weighted streak share
  over one half, as a share of all 64 cells, the share of the field's area where streaks are the majority: one straight
  line crosses at most 15 cells, so a satellite or a tree edge reads at most 15 / 64 = 0.234 whatever the field's
  density, and a sparse field cannot read as grossly trailed by one line; the bound is per line, two parallel trails can
  read up to about 30 / 64 = 0.47, pinned by a test, a residual no research frame came near), on every path (a mosaic's on its green sites). `streak::STREAK_REASONS`, `COVER_CELLS`,
  `COVER_MIN_SEEDS` and `is_streak` name the rule. A host reads them for a gross trail bar (starloom's stacking
  selection); no figure reads them, so no number moves and `MEASURE_VERSION` stays 11.
- **`MeasureOptions::block_floor`** (`BlockFloor`), a host's floor on rule D's block (Athenaeum #37). A host that reads the
  block for registration states its budget `stars` and its cuts `max_eccentricity` and `min_fit_snr`; the one predicate
  `BlockFloor::keeps(&StarFit)` (eccentricity at most the cut, `1 / residual` at least the cut, a residual of 0 or less
  passes, read at the `f32` precision a stored list holds: the widths and the residual rounded as `.athf` writes them)
  says which accepted fits it keeps. For every positive `stars`, whatever it is against ⌈N / 2⌉ (a voter need not pass
  the host's cuts), the block is visited brightest first until it holds ⌈N / 2⌉ voters and `stars` kept fits, or the
  candidates end; the rest keeps its own `N − ⌈N / 2⌉` voters, drawn over what the longer block left. `with_limit` sets
  `BlockFloor::NONE` and `stars` 0 asks nothing; a frame whose first ⌈N / 2⌉ voters already hold `stars` kept fits has
  the limit alone's list, bit for bit (`MEASURE_VERSION` stays 11: the Analysis passes none).
- **`StarFlags::BLOCK` is on the clipped stars fitted apart** (Athenaeum #35's flagged fits, when their fit ran), so a
  reader of the block tells them from a rest fit that is `SATURATED` alone (its window met a clipped pixel). BLOCK now
  means "a fit every frame of a field shares"; these fits never vote and are in no frame figure, so none moves.
- **The measurement's list fits carry their ring-pass fields.** Each accepted `PlaneMeasurement::stars[i].fit` now has
  `signal` (the model's flux inside the FWTM ellipse times the plane's applied `c`), `area`, `sky_ring`,
  `sky_ring_sigma`, `sky_ring_n`, `ap_sum` and `hfr`, the values the voter figures' ring pass already computed and
  dropped (no new pixel pass; `measure_green_sites` the same, `ap_sum` NaN on a mosaic by design). A plane under 10 voters
  runs no ring pass: its accepted fits carry the uncorrected model flux as `signal` and their `area`, and the ring
  fields stay NaN / 0. A refused or unfitted seed keeps the blanks. Every other field, the frame figures and the
  forced list are unchanged (the fixture digests over every other field are the ones recorded before; the full
  digests are re-pinned).
- **`StarFit::peak5` is filled again on the one path.** Every accepted fit (the list's, `fit_stars_at`'s, the green-site
  and forced-list ones) carries the mean of the five brightest present pixels of the window the fit gathers, in working
  units like every other fit field (a calibrated plane times `ADU_SCALE`): the peak LN's SNR cut reads. A pixel a brighter
  neighbour's mask covers is not counted; a clipped pixel is. It rides the window's own gather (no new pixel pass), a
  refused or unfitted seed keeps NaN, it is not persisted (NaN on a decoded fit), and no other field moves (the fixture
  digests over every field but `peak5` are the ones recorded before; the full digests are re-pinned).
- The list entry (`analysis_mode::measure_raw_frame_and_list`): a detected star has one fit, the measurement's
  (Athenaeum issue #79). A position with a detection of its own takes that star's outcome, accepted or refused; a star
  the limit or the screen left unfitted is fitted by the measurement's own function at its place in the detection list,
  so the list's fits do not depend on the star limit. Only a position where nothing was detected is fitted as asked.
  `ListFit::stands` says whether a star stands at the position, whatever became of its fit. The seeds of every fit are
  in flux order (`fit_stars_at` too; a debug build checks it): the fit reads a seed's place in the list as its
  brightness. The list keeps production's classes as the released list had them: the saturation verdict's three clauses
  (the fitted amplitude beyond the plane's range, a plateau at the clip, the near-clip class from the plane's measured
  clip floor), the blend refusal, the duplicate drop (two positions on one star keep one fit; the other is refused `Duplicate`) and the
  aperture noise of the measurement. A frame that is not measured (under 10 voters) measures no list:
  `ListMeasurement::refusal` is `ListRefusal::NotMeasured` (`"not_measured"`) and `fits` is empty.
- `star_measure::verdict` (the bad-frame judge): one frame judged alone from its own signals by fixed bars, never against the night or its
  peers (Athenaeum #34). Not measured, Trailed (`TRAIL_ECC`, `TRAIL_CHI`, `TRAIL_TOP_AXIS`) and Defocused: at least `DEFOCUS_MIN_RINGS` (5)
  ring stars and at least `DEFOCUS_RING_SHARE` (a quarter) of the testable stars, reason `RingStars` (`ring_stars`). `top_axis` counts a
  satellite once (Athenaeum #33): when more than half of the long seeds among its 200 lie on one straight line and the median read again
  on the 200 brightest seeds off that line is over the bar, the second reading is the frame's, so round stars crossed by one satellite are not Trailed. No fit, voter or
  frame figure moves. The ring census
  is `MeasureOptions::ring_census` (off by default; `analysis_mode` sets it), read from `PlaneMeasurement::ring_tested` / `rings` and
  `FrameSummary::ring_tested` / `rings` (`None` = not counted; `FrameSignals::ring_tested` / `rings`). The census (the module `ring`, crate-private)
  reads each of the plane's brightest detection seeds from its own radial profile, after Tokovinin and Heathcote (2006): a far-defocused star is
  the image of an obstructed pupil, a filled annulus whose hole is the obstruction's shadow. It builds distinct stars brightest-first until 30 are
  testable (a clipped core or a hole too shallow for its noise is not) or 1 000 are built; a ring has a core under 0.9 of its ring, at least 4 of 8
  octants lit and a footprint filling 0.6 of its disc. No measured number moves. There is no Bright sky and no ephemeris: `Verdict::BrightSky`,
  the sky `Reason`s, `sky_of`, `target_alt_of`, `target_altitude_deg`, `sky_reason`, the `ephemeris` module and `FrameSignals`' `mid_exposure_jd`,
  `site` and `target` never shipped.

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
