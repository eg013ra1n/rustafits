# Analysis API Usage Guide

`star_measure::analysis_mode` is the measurement behind Athenaeum's Analysis tab, and the
one `rustafits analyze` and `rustafits convert -a` run. `ImageAnalyzer::detect_fast*` only
lists positions and fluxes, for plate solving. (`ImageAnalyzer::analyze*`, the analyzer of
1.x, is gone in 2.0.)

## Star measurement: `analysis_mode`

Reading a file, measuring it and reading the figures are three calls. Nothing is
configured by a builder: `FrameOptions` has two settings.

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
    println!("Frame SNR:      {:.1}", s.frame_snr);
}
```

`raw` and `analysis_mode` are the stable entry of `star_measure`. `FrameOptions` and
`FrameSummary` are `#[non_exhaustive]`, so a minor release can add fields to them. The rest of
`star_measure` is public but outside that promise.

### 1. Read: `raw::read_measurement_frame`

`read_measurement_frame(path)` reads a FITS or XISF light as a `RawFrame` and states its domain by the file's sample
format: an integer file (FITS BITPIX 8, 16, 32; XISF UInt8, UInt16, UInt32) is the camera's own ADU
(`Domain::RawAdu`, the clip from `DATAMAX` and the gain from `EGAIN`), a float file (BITPIX -32, -64; XISF Float32,
Float64) is calibrated in the unit range (`Domain::Calibrated`, with the gain `EGAIN` states). A file of three
planes (an RGB master, an externally debayered file) takes the same rule and comes back as `RawPlanes::Rgb`, measured on
its G plane; any other channel count is an error. (`read_raw_frame` is the lower reader the integer case is
built on; a host that measures calls `read_measurement_frame`.)

- `planes`: one plane for a mono file, the mosaic plus its Bayer pattern for a one-shot-color file, or three planes for a colour file. Values have no
  stretch and no debayer.
- `w`, `h`: the size of the stored image. A mosaic keeps its full size.
- `flip_vertical`: the file is bottom-up. The rows are still in file order.
- `domain`: as above.
- `channels`: 1, or 3 for a colour file.

The header facts are read by Athenaeum's own rules, so a malformed value gives the
same number here as in the Analysis tab. A file that cannot be read is an error that
names the file.

`frame.drop_unmeasured_planes()` frees the red and blue planes of a debayered file
(about two thirds of its memory). The measurement uses the green plane only. It does
nothing for mono and mosaic frames.

### 2. Measure: `measure_raw_frame`

`measure_raw_frame(&frame, &opts, pool)` returns a `PlaneMeasurement`: the star list
(`pm.stars`), the sky, the noise and the frame statistics. Mono frames are measured as
they are. A mosaic is measured on its green sites, at its native size, with no
interpolation. A debayered file is measured on its green plane.

| `FrameOptions` field | Default | Meaning |
|----------------------|---------|---------|
| `detection_threshold` | 6.0 | Matched-filter threshold, σ above the noise. Athenaeum accepts 2 to 20 |
| `max_stars` | 1000 | The star limit: how many voters (stars the frame figures are read from) are collected, 10 to 1 000 000 |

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
use astroimage::ThreadPoolBuilder;

let pool = Arc::new(ThreadPoolBuilder::new().num_threads(4).build()?);
let pm = measure_raw_frame(&frame, &opts, Some(&pool));
```

### 3. Summarize: `FrameSummary`

`FrameSummary::from_measurement(&pm, &opts)` gives the frame figures:

| Field | Type | Description |
|-------|------|-------------|
| `stars_detected` | `usize` | Stars the matched filter found, extended objects left out |
| `measured`, `voters`, `whole` | `bool`, `usize`, `bool` | At least 10 voters; how many; the limit visited every candidate |
| `median_fwhm`, `median_hfr` | `Option<f64>` | Medians in pixels |
| `median_eccentricity` | `Option<f64>` | 0 = round |
| `median_snr` | `Option<f64>` | Median per-star SNR |
| `median_beta` | `Option<f64>` | The voters' median profile exponent; `None` for a Gaussian-limit frame too |
| `snr_weight` | `Option<f64>` | SNR weight for stacking; `None` when the sky is not positive |
| `psf_signal` | `Option<f64>` | Median star amplitude over the noise |
| `frame_snr` | `f64` | `background / noise`, 0 when the sky is not positive |
| `background`, `noise` | `f64` | Sky median and noise σ, in ADU |
| `trail_r_squared` | `Option<f64>` | Rayleigh statistic of the voters' angles. 0 = no preferred direction, 1 = all aligned |
| `chi`, `top_axis`, `ring_tested`, `rings`, `extended_share` | | The signals `star_measure::verdict::judge` reads, and the share of extended objects |
| `gain_source` | `GainSource` | Where the gain came from |
| `stars_refused` | `usize` | Stars the fit refused |

A frame with fewer than 10 voters is not measured: its figures are `None`, and
`rustafits analyze` leaves them empty.

### The star list and the overlay

`pm.stars` holds one `SeedOutcome` per detected star, `pm.accepted()` those with an accepted fit, in file row order (not flipped). A display
flips them when `frame.flip_vertical` is true. To draw them on a rendered image, build
a `StarOverlay`:

```rust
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

### Many frames

There is no batch call. Run one read, one measurement and one summary per file on your
own workers, and pass the same shared pool to every `measure_raw_frame`. Keep the
`FrameSummary` and the star list of each frame, not the `RawFrame`: a 26 MP frame is
hundreds of MB. On 26 MP frames the CLI peaks near 0.9 GB with one frame at a time and
near 1.5 GB with two, which is why its `-j` default is 2.
`examples/analyze_batch.rs` shows the pattern.

### Fast detection

When you need only `(x, y, flux)` centroids, `ImageAnalyzer::detect_fast*` does less work
(no PSF fits, no verdicts). See the README's "Fast star detection".
