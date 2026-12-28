# Measuring stars from Rust

`star_measure::analysis_mode` measures the stars of a frame. `rustafits analyze` and
`rustafits convert -a` run it. For positions and fluxes only, use
`ImageAnalyzer::detect_fast` ([below](#fast-detection)).

Reading a file, measuring it and reading the figures are three calls; a fourth judges the frame. `FrameOptions` has
two settings.

A **voter** is a star that counts for the figures of the frame: found by the detector,
fitted well, not clipped. A blended, clipped or extended object does not vote.

```rust
use std::path::Path;
use astroimage::star_measure::analysis_mode::{measure_raw_frame, FrameOptions, FrameSummary};
use astroimage::star_measure::raw::read_measurement_frame;

let mut frame = read_measurement_frame(Path::new("light_001.fits"))?;
frame.drop_unmeasured_planes();

let opts = FrameOptions::default();               // 6.0 σ, 1000 voters
let pm = measure_raw_frame(&frame, &opts, None);  // None: rayon's global pool
let s = FrameSummary::from_measurement(&pm, &opts);

println!("Stars detected: {}", s.stars_detected);
if s.measured {
    println!("Median FWHM:    {:.2} px", s.median_fwhm.unwrap());
    println!("Median HFR:     {:.2} px", s.median_hfr.unwrap());
    println!("Frame SNR:      {:.1}", s.sky_snr);
}
```

`raw` and `analysis_mode` are the stable entry of `star_measure`. `FrameOptions` and
`FrameSummary` are `#[non_exhaustive]`, so a minor release can add fields to them. The rest of
`star_measure` is public but may change in a minor release.

## 1. Read: `raw::read_measurement_frame`

`read_measurement_frame(path)` reads a FITS or XISF light as a `RawFrame`. The sample format decides how the numbers are
taken:

- an integer file (FITS `BITPIX` 8, 16, 32; XISF UInt8, UInt16, UInt32) is a raw frame in the camera's units
  (`Domain::RawAdu`);
- a float file (FITS `BITPIX` -32, -64; XISF Float32, Float64) is a calibrated frame (`Domain::Calibrated`).

A file must have one plane or three; any other count is an error. The fields of `RawFrame`:

- `planes`: one plane for a mono file, the mosaic and its Bayer pattern for a one-shot-colour file, or three planes for a
  colour file. The values are neither stretched nor debayered.
- `w`, `h`: the size of the stored image. A mosaic keeps its full size.
- `flip_vertical`: the file is bottom-up. The rows are still in file order.
- `domain`: raw or calibrated, as above.
- `channels`: 1, or 3 for a colour file.

A file that cannot be read is an error that names the file.

`frame.drop_unmeasured_planes()` frees the red and blue planes of a debayered file
(about two thirds of its memory). The measurement uses the green plane only. It does
nothing for mono and mosaic frames.

## 2. Measure: `measure_raw_frame`

`measure_raw_frame(&frame, &opts, pool)` returns a `PlaneMeasurement`: the star list
(`pm.stars`), the sky, the noise and the frame statistics. Mono frames are measured as
they are. A mosaic is measured on its green sites, at its native size, with no
interpolation. A debayered file is measured on its green plane.

| `FrameOptions` field | Default | Meaning |
|----------------------|---------|---------|
| `detection_threshold` | 6.0 | Detection threshold, σ above the noise. Useful from 2 to 20 |
| `max_stars` | 1000 | The star limit: how many voters are collected. Useful from 10 to 1 000 000. The brightest stars are taken first, then a sample of the rest |

The struct is `#[non_exhaustive]`, so set fields on the default:

```rust
let mut opts = FrameOptions::default();
opts.detection_threshold = 4.0;
opts.max_stars = 9000;
```

The last argument is `Option<&Arc<rayon::ThreadPool>>`. `None` runs on the global pool.
To keep several frames from fighting over the cores, pass one shared pool:

```rust
use std::sync::Arc;
use astroimage::star_measure::analysis_mode::measure_raw_frame;
use astroimage::ThreadPoolBuilder;

let pool = Arc::new(ThreadPoolBuilder::new().num_threads(4).build()?);
let pm = measure_raw_frame(&frame, &opts, Some(&pool));
```

## 3. Summarize: `FrameSummary`

`FrameSummary::from_measurement(&pm, &opts)` gives the frame figures:

| Field | Type | Description |
|-------|------|-------------|
| `stars_detected` | `usize` | Stars the detector found, extended objects left out |
| `measured`, `voters`, `whole` | `bool`, `usize`, `bool` | There were at least 10 voters; how many; the star limit left no star out |
| `median_fwhm`, `median_hfr` | `Option<f64>` | Medians in pixels |
| `median_eccentricity` | `Option<f64>` | 0 = round |
| `median_snr` | `Option<f64>` | Median per-star SNR |
| `median_beta` | `Option<f64>` | Median exponent β of the fitted Moffat profile; `None` too when the stars are Gaussian |
| `snr_weight` | `Option<f64>` | SNR weight for stacking; `None` when the sky is not positive |
| `psf_signal` | `Option<f64>` | Median star amplitude over the noise |
| `sky`, `noise` | `f64` | Sky level and noise σ, in one unit: ADU for an integer file, 1/65535 of full scale (the ADU of a 16-bit camera) for a float file |
| `sky_snr` | `f64` | `sky / noise`, 0 when the sky is not positive |
| `background` | `f64` | The sky level on the scale the frame is read on: ADU for an integer file, 0 to 1 for a float file, also when its values are in ADU (they are divided by the full scale) |
| `frame_snr` | `f64` | `background / noise`, kept for older code: 65535 times too small for a calibrated frame. Use `sky_snr` |
| `trail_r_squared` | `Option<f64>` | Rayleigh statistic of the voters' angles. 0 = no preferred direction, 1 = all aligned. `None` with fewer than 20 stars or stars narrower than 2 px |
| `second_image_light` | `Option<f64>` | The share of the light, 0 to 1, in the brightest place beside the median star. After a jump of the guiding every star has a tail or stands twice. `None` when no place stands out of the noise |
| `streak_cover` | `f64` | The share of the field, 0 to 1, where most of what was found are streaks and not stars. One satellite covers nothing by itself |
| `chi`, `top_axis`, `ring_tested`, `rings` | | More signals of a trailed or defocused frame, see [Judge](#4-judge-verdictjudge) |
| `extended_share` | `f64` | The share of extended objects among what the detector found |
| `gain_source` | `GainSource` | Where the gain came from: the header, the pixels, or nowhere |
| `stars_refused` | `usize` | Stars whose fit was refused |

A frame with fewer than 10 voters is not measured: its star figures are `None`.

The gain matters for the star SNR and the weights of the fit. It is the first of these that exists: the header's
`SLM_GAIN`, else `EGAIN`; for a raw frame, the slope of noise against level in its background; the sky level over the
noise squared, when the sky is positive. With none of them the figures leave the photon noise out.

## 4. Judge: `verdict::judge`

`star_measure::verdict::judge` tells whether a frame is usable, from its own figures alone. It reads no pixels and
compares no frames.

```rust
use astroimage::star_measure::verdict::{judge, FrameSignals};

let judgement = judge(&FrameSignals {
    measured: s.measured,
    ecc: s.median_eccentricity,
    chi: s.chi,
    top_axis: s.top_axis,
    second_image_light: s.second_image_light,
    streak_cover: Some(s.streak_cover),
    ring_tested: s.ring_tested,
    rings: s.rings,
});
for (verdict, reasons) in &judgement.verdicts {
    let reasons: Vec<&str> = reasons.iter().map(|r| r.as_str()).collect();
    println!("{}: {}", verdict.as_str(), reasons.join(", "));   // trailed: streak_cover
}
```

An empty list means that nothing wrong was found. One reason is enough for a verdict:

| Verdict | Reason | When |
|---------|--------|------|
| `not-measured` | `fewer_than_ten_voters` | Fewer than 10 stars count |
| `trailed` | `eccentricity` | The median eccentricity is 0.88 or more: a trail 2.7 star widths long |
| `trailed` | `chi` | The stars are drawn out in one direction over the whole field, by 0.32 or more: about 1.4 star widths |
| `trailed` | `top_axis` | The 200 brightest stars are at most 0.47 as wide as long (their median): trails longer than the window of the fit |
| `trailed` | `second_image` | More than 0.06 of the light stands beside every star: the guiding jumped |
| `trailed` | `streak_cover` | Streaks cover more than 0.30 of the field. This one works with few stars too, and on a frame that is not measured |
| `defocused` | `ring_stars` | At least 5 of the bright stars, and a quarter of them, are rings. A slight defocus is not caught, nor one of a telescope without a central obstruction |

A signal that is missing (`None`) gives no verdict. The limits are constants of `verdict`.

## Frames that another program aligned

Registration fills the canvas around the moved image with zeros. `measure_raw_frame` leaves that border out by itself: it
is no sky. A mono frame with such a border is also read as an interpolated one, because interpolation makes the
noise of neighbouring pixels alike and lower than the camera's.

A mono frame that was aligned and then cropped has no border left to tell it by, and lists false stars. Say so yourself
and call `measure_plane`:

```rust
use astroimage::star_measure::{measure_plane, MeasureOptions, PixelNoise};

let opts = MeasureOptions {
    domain: frame.domain,
    pixel_noise: PixelNoise::Resampled,
    ..MeasureOptions::with_limit(1000)
};
let pm = measure_plane(&pixels, width, height, &opts, None);
```

`star_measure::domain::covered_pixels` gives the pixels that hold data, one flag for each, for the `mask` of
`MeasureOptions`; it returns `None` when the image fills its canvas.

## The camera's gain from the frames of a night

Many cameras state no gain in their files. `star_measure::night_gain` measures it, in electrons per ADU of the file, from
pairs of consecutive raw frames. No bias, dark or flat is needed: photon noise grows with the level of the sky, and the
slope is the gain.

```rust
use std::path::Path;
use astroimage::star_measure::night_gain::{cells_gain, pair_cells};
use astroimage::star_measure::raw::read_measurement_frame;

let mut cells = Vec::new();
for (first, second) in [("l_001.fits", "l_002.fits"), ("l_040.fits", "l_041.fits")] {
    let first = read_measurement_frame(Path::new(first))?;
    let second = read_measurement_frame(Path::new(second))?;
    cells.extend(pair_cells(&first, &second, None));
}
match cells_gain(&cells) {
    Some(gain) => println!("{gain:.3} e-/ADU"),
    None => println!("these frames do not tell the gain"),
}
```

- Take the frames of one night and one camera setting, and the two of a pair with the same target, filter and exposure.
- Four pairs spread over the night are a good number. Against the gain from flats, over 312 nights of 9 cameras, the result
  was within 20 % on 307. Of runs of two pairs 97 in 100 were, of single pairs 90.
- The sky has to change over the night. Under a steady dark sky, as in H-alpha at a dark site, the gain can come out twice
  too high.
- Raw frames only, mono or a Bayer mosaic. A calibrated, debayered or aligned frame gives no cells.

## The star list and the overlay

`pm.stars` holds one `SeedOutcome` per detected star, `pm.accepted()` those with an accepted fit, in file row order (not flipped). A display
flips them when `frame.flip_vertical` is true. To draw them on a rendered image, build
a `StarOverlay`:

```rust
use astroimage::star_measure::analysis_mode::FrameSummary;
use astroimage::{annotate_image_with, AnnotationConfig, ImageConverter, StarOverlay};

let summary = FrameSummary::from_measurement(&pm, &opts);
let mut image = ImageConverter::new().process("light_001.fits")?;

let overlay = StarOverlay::from_measurement(frame.w, frame.h, &pm, &summary);
annotate_image_with(&mut image, &overlay, &AnnotationConfig::default());
ImageConverter::save_processed(&image, "annotated.jpg", 95)?;
```

`frame.w` and `frame.h` are the measured grid. For a mosaic the render is half that
size, and the annotation functions scale the stars onto it. The overlay carries the
frame's median FWHM too, so `ColorScheme::Fwhm` can color each star by its ratio to
it. See the [Annotation Documentation](annotation.md) for the three tiers
(`compute_overlay`, `create_overlay_layer`, `annotate_image_with`) and for building a
`StarOverlay` from your own star list.

## Many frames

There is no batch call. Run one read, one measurement and one summary per file on your
own workers, and pass the same shared pool to every `measure_raw_frame`. Keep the
`FrameSummary` and the star list of each frame, not the `RawFrame`: a 26 MP frame is
hundreds of MB. Measuring a 26 MP frame peaked at 0.8 GB on a 10-core machine, so measure only a
few at a time; the command line does two.
`examples/analyze_batch.rs` shows the pattern.

## Fast detection

When you need only positions and fluxes, use `ImageAnalyzer::detect_fast`. It fits no
profiles. See [Find stars quickly](../README.md#find-stars-quickly) in the README.
