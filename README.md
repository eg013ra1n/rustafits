# rustafits

Turn FITS and XISF astronomical images into stretched JPEG or PNG, list their headers, and measure their stars. A
command-line program and a Rust library, written in pure Rust: no C compiler, no system libraries.

```bash
rustafits light.fits                      # writes light.jpg next to it
rustafits night1/ -r -o previews/         # a whole folder tree
rustafits info night1/                    # exposure, filter, gain, temperature per file
rustafits analyze night1/ --sort fwhm     # star count, FWHM, HFR, eccentricity; sharpest first
```

What it does:

- **Reads** FITS (also gzipped and tile-compressed) and XISF.
- **Renders** an auto-stretched image, with debayering for one-shot-colour cameras.
- **Lists headers** of many files at once, without reading the pixels.
- **Measures stars**: FWHM, HFR, eccentricity and SNR of a frame, to sort out bad subs.
- **Marks the stars** on the image, coloured by their shape.
- **As a library**, also: fast star detection and the building blocks of a plate solver.

Coming from 2.x? The table "What breaks" of [3.0.0](CHANGELOG.md) lists what changed for a program that uses the library.
Coming from 1.x? See [Upgrading from 1.x](CHANGELOG.md#upgrading-from-1x).

## Installation

### Cargo

```bash
cargo install rustafits
```

This needs Rust 1.90 or newer and nothing else.

### Homebrew (macOS and Linux)

```bash
brew tap eg013ra1n/rustafits
brew install rustafits
```

Homebrew builds the program from source.

### Linux x86_64: archive or Debian package

Every [release](https://github.com/eg013ra1n/rustafits/releases) carries `rustafits-linux-x86_64.tar.gz` (the program,
with a `.sha256` beside it) and `rustafits-<version>-amd64.deb`:

```bash
tar xzf rustafits-linux-x86_64.tar.gz && sudo cp rustafits /usr/local/bin/
# or
sudo dpkg -i rustafits-<version>-amd64.deb
```

### From source

```bash
git clone https://github.com/eg013ra1n/rustafits
cd rustafits
cargo build --release
# the program is target/release/rustafits
```

[BUILD_MACOS.md](BUILD_MACOS.md) covers building for the other Mac architecture.

## Supported files

| Format | Files | Samples |
| ---- | ---- | ---- |
| FITS | `.fits`, `.fit`, `.fts`; gzipped `.fits.gz`; tile-compressed `.fz` (RICE_1, GZIP_1, GZIP_2, HCOMPRESS_1, PLIO_1) | 8, 16 and 32-bit integer, 32 and 64-bit float |
| XISF | `.xisf`, plain or compressed with zlib, LZ4, LZ4-HC or Zstandard | UInt8, UInt16, UInt32, Float32, Float64 |

A damaged file is an error with its reason. One case has no check: an HCOMPRESS_1 image may compress to a few bytes whatever its
size, so a damaged header that states a huge one makes the reader ask for that much memory first.

## The command line

### Convert

```bash
# One file: input, output
rustafits image.fits output.jpg
rustafits image.xisf output.png

# Output next to the input (light.jpg), or PNG with -f
rustafits light.fits
rustafits light.fits -f png

# Many files or folders into one output folder
rustafits *.fits -o previews/
rustafits night1/ -r -o out/ -n      # recurse, mirror the tree, skip what exists

# JPEG on stdout
rustafits m31.xisf -o - > m31.jpg

# Smaller, annotated, full resolution
rustafits large.fits -p                       # 2x2 binning (mono)
rustafits large.fits -d 4                     # a quarter of the width and height
rustafits image.fits annotated.jpg -a -v      # ellipses on the stars, with details
rustafits osc.fits full.jpg --vng             # colour at the full size of the sensor
```

Inputs are `.fits`, `.fit`, `.fts`, `.fz` and `.xisf` files, or folders holding them. A `.fits.gz` is read when you name
it, but not picked up from a folder, and neither are the `._name.fits` files macOS leaves beside a frame. With exactly two paths, the second is the output if it is `-`, ends in `.jpg`,
`.jpeg` or `.png`, or does not exist yet.

A batch shows a progress bar and a summary on stderr. A file that fails, or a subfolder that cannot be read, is reported
and the others carry on; the exit code is 1 if any failed. Output names are checked before any work starts: an unsupported
extension, two inputs with the same output, an output that is one of the inputs, or `-` with several inputs is an error. Each output is written under a temporary name and renamed, so an
interrupted run leaves no half-written image under the final name.

| Option | Default | Meaning |
| ---- | ---- | ---- |
| `-o, --output <PATH>` | next to the input | Output file (one input; `-` is stdout) or folder (several inputs, an existing folder, or a path ending in `/`) |
| `-f, --format jpg\|png` | jpg | Format for derived names and stdout. A file name you give decides its own |
| `-r, --recursive` | off | Descend into subfolders (mirrored under `-o DIR`) |
| `-n, --skip-existing` | off | Skip inputs whose output already exists |
| `-j, --jobs <N>` | min(4, cores, files); 2 with `-a` | Files converted at once |
| `--threads <N>` | all cores | Threads for pixel work, shared by all jobs |
| `-q, --quality <Q>` | 95 | JPEG quality, 1 to 100 |
| `--png-compression <LEVEL>` | fast | `none`, `fast`, `balanced` or `high`. `balanced` makes files less than half the size of `fast`, but takes many times longer |
| `-d, --downscale <N>` | 1 | Whole-number factor. For a Bayer image the 2x2 debayer already counts as 2: `1` and `2` are the debayer only, `4` the debayer and another 2 |
| `-p, --preview` | off | 2x2 binning for mono images |
| `--no-debayer` | off | Keep the raw Bayer mosaic, as a grey image |
| `--vng` | off | Debayer at full resolution (VNG) instead of 2x2 blocks; slower |
| `-a, --annotate` | off | Draw ellipses on the stars that `analyze` measures |
| `--max-stars <N>` | 1000 | Star limit for `-a`, see [below](#measure-stars-rustafits-analyze); 10 to 1 000 000 |
| `-v, --verbose` | off | Details and timings per file, on stderr (`--log` is another name) |
| `--quiet` | off | Errors only |

Converting is the default command. `rustafits convert …` spells it out, for an input file that is really named `info`,
`analyze` or `completions`.

### List headers: `rustafits info`

Reads only the header, so a whole night takes a moment:

```console
$ rustafits info tests/
FILE             SIZE       TYPE  BAYER    EXP  FILTER  GAIN   TEMP  DATE-OBS                 OBJECT
tests/mono.fits  6252x4176  u16   -       30.0  L         56   -9.5  2025-10-25T16:22:10.582  C/2025 A6 (Lemmon)
tests/osc.fits   6248x4176  u16   RGGB    15.0  -        100  -10.4  2025-10-25T15:53:47.995  C/2025 A6 (Lemmon)
tests/test.xisf  6224x4168  u16   RGGB   120.0  -        101  -10.0  2025-09-26T17:25:21.185  Ghost Nebula
```

| Option | Meaning |
| ---- | ---- |
| `-k, --keyword <KEY>` | One more column from a header keyword; repeat it for more (`-k FOCALLEN -k AIRMASS`) |
| `--all` | Every keyword of every file |
| `--json` | One object per file, with every keyword |
| `--csv` | The table as CSV |
| `--facts` | One JSON object per line and file: size, frame type, exposure, gain, filter, Bayer pattern and offsets, and more, with the usual alternative keywords resolved. An unreadable file gives `{"file": …, "error": …}` |
| `-r, --recursive` | Descend into subfolders |

The columns come from the FITS keywords that capture programs write, with the XISF property of the same meaning as a
fallback.

### Measure stars: `rustafits analyze`

One line per frame, for picking out the bad ones:

```console
$ rustafits analyze tests/mono.fits tests/osc.fits tests/test.xisf --sort fwhm
FILE             STARS  FWHM   HFR    ECC   SNR  WEIGHT    BG  NOISE  VERDICT
tests/mono.fits   4626  1.99  1.17  0.470  45.9   205.6   850   33.5  -
tests/osc.fits     652  2.41  1.57  0.304  42.0   151.3  1272   61.8  -
tests/test.xisf  37016  2.74  1.56  0.560  44.3    1753   291   11.7  -
```

```bash
rustafits analyze night1/ --csv > night1.csv                     # full precision
rustafits analyze night1/ --focal-length 448 --pixel-size 3.76   # sizes in arcseconds too
rustafits analyze night1/ --detection-threshold 4                # fainter stars
```

| Column | Meaning |
| ---- | ---- |
| `STARS` | Stars found. Extended objects are left out |
| `FWHM`, `HFR` | Star size in pixels: full width at half maximum, half-flux radius |
| `ECC` | Eccentricity: 0 is round, towards 1 is elongated |
| `SNR` | Signal-to-noise ratio of the middle star |
| `WEIGHT` | A weight for stacking, from the signal and noise of the frame |
| `BG`, `NOISE` | Sky level and noise, in one unit: the camera's (ADU) for a raw frame, 1/65535 of full scale for a calibrated frame (values 0 to 1). In CSV and JSON they are `sky` and `noise`; `background` is the sky on the scale the frame is read on: ADU for an integer file, 0 to 1 for a float file, also when its values are in ADU |
| `VERDICT` | `no stars` when there are too few stars to measure, else `-` |

How the numbers are made: the program finds the stars, fits a profile to them, and takes the median over the good ones.
`--max-stars` limits how many good stars are collected: the brightest first, then a sample of the rest. With fewer than 10 good stars a
frame is not measured. Its figures are then shown as `-` (empty in CSV, `null` in JSON), never as 0, and `--sort` by a
figure puts it last. A one-shot-colour frame is measured on its green pixels, without debayering.

| Option | Default | Meaning |
| ---- | ---- | ---- |
| `--detection-threshold <SIGMA>` | 6.0 | How far above the noise a star must stand, 2 to 20 |
| `--max-stars <N>` | 1000 | Star limit: how many good stars the figures are read from, 10 to 1 000 000 |
| `--focal-length <MM>`, `--pixel-size <UM>` | none | Together they add FWHM and HFR in arcseconds. Give the binned pixel size |
| `-s, --sort <METRIC>` | input order | `stars`, `fwhm`, `hfr`, `ecc`, `snr`, `weight` (best first) or `name` |
| `--reverse` | off | Turn the order round |
| `--json`, `--csv` | table | One object or row per frame, 25 fields, full precision |
| `-j, --jobs <N>` | min(2, cores, files) | Frames measured at once. One frame already uses every core |
| `--threads <N>` | all cores | Threads for pixel work, shared by all jobs |
| `-r, --recursive` | off | Descend into subfolders |
| `--quiet` | off | Errors only |

A file that cannot be read is reported on stderr, the others carry on, and the exit code is 1.

Old options that are still accepted, with a warning: `--sigma` is now `--detection-threshold`; `--measure-cap`,
`--no-debayer` and `--psf-model` do nothing here.

### Shell completion

```bash
rustafits completions zsh  > ~/.zfunc/_rustafits
rustafits completions bash > ~/.local/share/bash-completion/completions/rustafits
rustafits completions fish > ~/.config/fish/completions/rustafits.fish
```

`elvish` and `powershell` work too.

## The library

The package is `rustafits`; in code it is called `astroimage`.

```toml
[dependencies]
rustafits = "3"
# without the command-line program and its dependencies:
# rustafits = { version = "3", default-features = false }
```

The full reference is on [docs.rs](https://docs.rs/rustafits). The examples below use `?`, so they belong in a function
that returns a `Result`, for example `anyhow::Result<()>`.

### Convert a file

```rust
use astroimage::ImageConverter;

ImageConverter::new()
    .with_preview_mode()
    .with_quality(90)
    .convert("input.fits", "output.jpg")?;
```

### Pixels in memory

For a viewer or a web server: the rendered image without a file.

```rust
use astroimage::{ImageConverter, ProcessedImage};

let image: ProcessedImage = ImageConverter::new()
    .with_downscale(2)
    .process("input.fits")?;

// image.data                 Vec<u8>, interleaved RGB (or RGBA) bytes
// image.width, image.height  size in pixels
// image.channels             3, or 4 after with_rgba_output()
// image.is_color             false for a mono image (its grey is in all three channels)
```

| Method of `ImageConverter` | Effect |
| ---- | ---- |
| `with_downscale(n)` | Smaller by a whole factor, by taking every n-th pixel. For a Bayer image the 2x2 debayer counts as 2 |
| `with_preview_mode()` | 2x2 binning (mono images) |
| `with_quality(q)` | JPEG quality, 1 to 100 |
| `with_png_compression(level)` | PNG compression: `PngCompression::None`, `Fast` (default), `Balanced` or `High` |
| `without_debayer()` | Keep the Bayer mosaic |
| `with_vng_debayer()` | Debayer at full resolution instead of 2x2 blocks |
| `with_rgba_output()` | RGBA instead of RGB |
| `with_thread_pool(pool)` | Run on your own rayon pool |

`ImageConverter::read_raw(path)` gives the pixels before any stretch, `ImageConverter::read_header(path)` the header, and
`ImageConverter::save_processed(&image, path, quality)` writes an image you have changed. The extension decides the
format: `.png` is PNG; `.jpg`, `.jpeg` or none is JPEG; any other is an error.

### Debayer at full resolution

The default debayer averages each 2x2 block, so the colour image has half the width and half the height. The VNG
debayer (variable number of gradients) keeps every pixel. It takes much longer: use it for pixel-level work, not for
previews. `with_vng_debayer()` renders with it; to work on the numbers, call it yourself:

```rust
use astroimage::processing::vng::vng_debayer_f32;
use astroimage::BayerPattern;

// `mosaic`: one f32 per pixel, width * height long.
let rgb: Vec<f32> = vng_debayer_f32(&mosaic, width, height, BayerPattern::Rggb);
// The red plane, then the green, then the blue, each width * height long.
```

### Measure stars

The numbers of `rustafits analyze`, in three calls:

```rust
use std::path::Path;
use astroimage::star_measure::analysis_mode::{measure_raw_frame, FrameOptions, FrameSummary};
use astroimage::star_measure::raw::read_measurement_frame;

let mut frame = read_measurement_frame(Path::new("light.fits"))?;
frame.drop_unmeasured_planes();                     // a colour file is measured on green: free the rest

let opts = FrameOptions::default();                 // 6.0 sigma, 1000 stars
let pm = measure_raw_frame(&frame, &opts, None);    // None: rayon's global pool

let s = FrameSummary::from_measurement(&pm, &opts);
if let (Some(fwhm), Some(hfr)) = (s.median_fwhm, s.median_hfr) {
    println!("{} stars, FWHM {fwhm:.2} px, HFR {hfr:.2} px", s.stars_detected);
}
```

The figures of a frame with too few stars are `None`, not 0. `pm` also holds the star list. The
[usage guide](docs/usage.md) explains the options, every figure, the star list, and how to measure many files at once. It
also shows how to judge a frame (trailed, defocused), how to measure frames that another program aligned, and how to get a
camera's gain from the frames of a night.

`star_measure::raw` and `star_measure::analysis_mode` are the stable entry. The rest of `star_measure` is public, but may
change in a minor release.

### Draw the stars

```rust
use astroimage::{annotate_image_with, AnnotationConfig, ImageConverter, StarOverlay};

// `frame`, `pm` and `s` are from the example above.
let mut image = ImageConverter::new().process("light.fits")?;
let overlay = StarOverlay::from_measurement(frame.w, frame.h, &pm, &s);
annotate_image_with(&mut image, &overlay, &AnnotationConfig::default());
ImageConverter::save_processed(&image, "annotated.jpg", 95)?;
```

By default green is a round star, yellow a slightly elongated one, red an elongated one. You can also get the ellipses as
a transparent layer or as plain numbers, colour them by size, and draw your own star list: see
[annotation.md](docs/annotation.md).

### Find stars quickly

`ImageAnalyzer::detect_fast` gives rough positions and fluxes, brightest first, which is what a plate solver needs. It
fits no profiles.

```rust
use astroimage::ImageAnalyzer;

let result = ImageAnalyzer::new()
    .with_max_stars(500)
    .detect_fast("light.fits")?;

for star in result.stars.iter().take(10) {
    println!("{:.2} {:.2} flux {:.0}", star.x, star.y, star.flux);
}
```

| Method of `ImageAnalyzer` | Effect |
| ---- | ---- |
| `with_max_stars(n)` | Keep the n brightest stars (default 200) |
| `with_centroid_refine(true)` | Fit each star for a better position and a FWHM |
| `with_detection_levels(levels)` | How the detection levels are chosen |
| `without_debayer()` | Take a Bayer mosaic as it is, without filling in the green pixels |
| `with_thread_pool(pool)` | Run on your own rayon pool |

`detect_fast_data` takes pixels you already have as `f32`, `detect_fast_raw` what `read_raw` returned. How the detector
works: [detection.md](docs/detection.md).

### Read headers and stored values

```rust
use std::path::Path;
use astroimage::{header, scale, stored};

let path = Path::new("light.fits");

// The facts of a frame, whichever of the usual keywords the capture program wrote.
let facts = header::read_frame_facts(path)?;
println!("{:?} s, filter {:?}, Bayer {:?}", facts.exptime_s, facts.filter, facts.bayerpat);

// The pixels as the file states them, without any scaling for display.
let image = stored::read_stored(path)?;
println!("{} x {} x {}", image.width, image.height, image.channels);

// What the numbers mean.
let file = scale::of_path(path)?;
let unit = file.scale.unit?;          // or the reason why it cannot be told
println!("one sample is {} of the full range; the frame clips at {:?}", unit.per_sample, file.scale.ceiling);
```

`scale` also says how many low bits of a 16-bit file are unused, as with a 12- or 14-bit camera whose values were
shifted up (`file.scale.shift`).

### Solve plates

`astroimage::platesolving` has the parts of a plate solver: matching star patterns, rejecting outliers, fitting the
transform, and a WCS you can write to a FITS header. It has no star catalogue and is not a solver by itself. See
[platesolving.md](docs/platesolving.md).

### Many images at once

All pixel work runs on rayon's global thread pool. If you process images from several threads of your own, give them all
one pool, so that they do not compete for the cores:

```rust
use std::sync::Arc;
use astroimage::{ImageConverter, ThreadPoolBuilder};

let threads = std::thread::available_parallelism()?.get();
let pool = Arc::new(ThreadPoolBuilder::new().num_threads(threads).build()?);

let workers: Vec<_> = paths
    .into_iter()
    .map(|path| {
        let pool = Arc::clone(&pool);
        std::thread::spawn(move || ImageConverter::new().with_thread_pool(pool).process(&path))
    })
    .collect();

for worker in workers {
    let image = worker.join().unwrap()?;
    println!("{} x {}", image.width, image.height);
}
```

This starts one thread per image, and each holds its image in memory. For more than a few images, limit how many run at
the same time.

### Cargo features

| Feature | Default | Effect |
| ---- | ---- | ---- |
| `cli` | on | The `rustafits` program. Turns on `serde` |
| `serde` | with `cli` | `Serialize` and `Deserialize` on the types of `header`, `star_measure` and `stats` |
| `lm-counters` | off | Counters of the star fit's solver, for debugging |
| `test-support` | off | Helpers for the tests of other crates. Not covered by semantic versioning |

## Speed

One call of the program on a 26-megapixel, 16-bit frame, with the file already in the disk cache. Middle of several runs
on a 10-core Intel Core i9-10900 with Linux that was doing other work too, so take them as a rough guide:

| Task | Time | Peak memory |
| ---- | ---- | ---- |
| Mono FITS to JPEG | 0.17 s | 0.13 GB |
| One-shot-colour FITS to JPEG | 0.08 s | 0.15 GB |
| One-shot-colour FITS to JPEG, `--vng` | 1.3 s | 0.41 GB |
| XISF to JPEG | 0.16 s | 0.22 GB |
| Mono FITS to JPEG, `--annotate` | 0.9 s | 0.79 GB |
| `rustafits analyze`, one frame | 0.4 to 0.7 s | 0.3 to 0.8 GB |

The hot loops use SSE2, SSSE3 or AVX2 on x86_64 (chosen when the program runs) and NEON on aarch64, with plain Rust code
elsewhere.

## When something looks wrong

- **The image is all black or all white.** The stretch is computed from the median and the scatter of the frame. A blank
  or fully saturated frame has nothing to stretch. When more than half of a frame is empty (0), the rest sets the stretch.
- **`--downscale 2` changes nothing on a colour camera's file.** The 2x2 debayer already halves the image. Use `4` or
  more.
- **`analyze` shows `-` for a frame.** Fewer than 10 good stars were found. Look at the image; a lower
  `--detection-threshold` may help.

## References

- [The FITS standard](https://fits.gsfc.nasa.gov/fits_standard.html)
- [The XISF specification](https://pixinsight.com/xisf/)

Each module that implements a published method names the papers in its documentation, under *References*.

## License

Apache-2.0. See [LICENSE](LICENSE).
