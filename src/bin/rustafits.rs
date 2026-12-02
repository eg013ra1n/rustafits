use anyhow::{Context, Result};
use astroimage::{annotate_image, AnnotationConfig, ImageAnalyzer, ImageConverter};
use std::env;
use std::process;

fn print_usage(program: &str) {
    eprintln!("FITS/XISF to JPEG Converter");
    eprintln!();
    eprintln!("Usage: {} <input> [output.jpg] [OPTIONS]", program);
    eprintln!();
    eprintln!("Supported input formats:");
    eprintln!("  .fits, .fit   - FITS (Flexible Image Transport System)");
    eprintln!("  .xisf         - XISF (PixInsight native format)");
    eprintln!();
    eprintln!("Options:");
    eprintln!("  --downscale <N>      Downscale factor (1 = no downscaling, default: 1)");
    eprintln!("  --quality <Q>        JPEG quality 1-100 (default: 95)");
    eprintln!("  --no-debayer         Disable Bayer pattern debayering");
    eprintln!("  --preview            Enable preview mode (2x2 binning for mono, faster)");
    eprintln!("  --annotate           Overlay star detection ellipses on the output image");
    eprintln!("  --max-stars <N>      Max stars for annotation analysis (default: 500)");
    eprintln!("  --measure-cap <N>    Max stars to PSF-fit (default: 2000, 0 = all)");
    eprintln!("  --analyze-json       Analyze image quality and print JSON (output path optional)");
    eprintln!("  --focal-length <mm>  Focal length in mm for arcsec metrics");
    eprintln!("  --pixel-size <um>    Pixel size in microns for arcsec metrics");
    eprintln!("  --log                Show detailed conversion information");
    eprintln!();
    eprintln!("Examples:");
    eprintln!("  {} image.fits image.jpg", program);
    eprintln!("  {} image.xisf image.jpg", program);
    eprintln!("  {} image.fits image.jpg --downscale 2 --quality 90", program);
    eprintln!("  {} raw.fits output.jpg --no-debayer --log", program);
    eprintln!("  {} light.fits --analyze-json --focal-length 530 --pixel-size 3.76", program);
}

fn json_f32(v: f32) -> String {
    if v.is_finite() {
        format!("{:.4}", v)
    } else {
        "null".to_string()
    }
}

fn json_opt_f32(v: Option<f32>) -> String {
    match v {
        Some(x) if x.is_finite() => format!("{:.4}", x),
        _ => "null".to_string(),
    }
}

fn main() {
    if let Err(e) = run() {
        eprintln!("Error: {}", e);
        process::exit(1);
    }
}

fn run() -> Result<()> {
    let args: Vec<String> = env::args().collect();

    if args.len() < 2 {
        print_usage(&args[0]);
        return Err(anyhow::anyhow!("Missing required arguments"));
    }

    if args[1] == "--help" || args[1] == "-h" {
        print_usage(&args[0]);
        return Ok(());
    }

    let input_path = &args[1];
    let mut output_path: Option<&str> = None;

    // Parse optional arguments
    let mut downscale = 1;
    let mut quality = 95;
    let mut apply_debayer = true;
    let mut preview_mode = false;
    let mut annotate = false;
    let mut analyze_json = false;
    let mut focal_length: Option<f64> = None;
    let mut pixel_size: Option<f64> = None;
    let mut max_stars: usize = 500;
    let mut measure_cap: usize = 2000;
    let mut log_enabled = false;

    let mut i = 2;
    if i < args.len() && !args[i].starts_with("--") && args[i] != "-h" {
        output_path = Some(&args[i]);
        i += 1;
    }

    while i < args.len() {
        match args[i].as_str() {
            "--downscale" => {
                if i + 1 >= args.len() {
                    return Err(anyhow::anyhow!("--downscale requires a value"));
                }
                downscale = args[i + 1]
                    .parse::<usize>()
                    .context("Invalid downscale factor")?;
                if downscale == 0 {
                    return Err(anyhow::anyhow!("Downscale factor must be >= 1"));
                }
                i += 2;
            }
            "--quality" => {
                if i + 1 >= args.len() {
                    return Err(anyhow::anyhow!("--quality requires a value"));
                }
                quality = args[i + 1]
                    .parse::<u8>()
                    .context("Invalid quality value")?;
                if quality < 1 || quality > 100 {
                    return Err(anyhow::anyhow!("Quality must be between 1 and 100"));
                }
                i += 2;
            }
            "--no-debayer" => {
                apply_debayer = false;
                i += 1;
            }
            "--preview" => {
                preview_mode = true;
                i += 1;
            }
            "--annotate" => {
                annotate = true;
                i += 1;
            }
            "--analyze-json" => {
                analyze_json = true;
                i += 1;
            }
            "--focal-length" => {
                if i + 1 >= args.len() {
                    return Err(anyhow::anyhow!("--focal-length requires a value"));
                }
                focal_length = Some(
                    args[i + 1]
                        .parse::<f64>()
                        .context("Invalid focal-length value")?,
                );
                i += 2;
            }
            "--pixel-size" => {
                if i + 1 >= args.len() {
                    return Err(anyhow::anyhow!("--pixel-size requires a value"));
                }
                pixel_size = Some(
                    args[i + 1]
                        .parse::<f64>()
                        .context("Invalid pixel-size value")?,
                );
                i += 2;
            }
            "--max-stars" => {
                if i + 1 >= args.len() {
                    return Err(anyhow::anyhow!("--max-stars requires a value"));
                }
                max_stars = args[i + 1]
                    .parse::<usize>()
                    .context("Invalid max-stars value")?;
                if max_stars == 0 {
                    return Err(anyhow::anyhow!("--max-stars must be >= 1"));
                }
                i += 2;
            }
            "--measure-cap" => {
                if i + 1 >= args.len() {
                    return Err(anyhow::anyhow!("--measure-cap requires a value"));
                }
                measure_cap = args[i + 1]
                    .parse::<usize>()
                    .context("Invalid measure-cap value")?;
                i += 2;
            }
            "--log" => {
                log_enabled = true;
                i += 1;
            }
            "--help" | "-h" => {
                print_usage(&args[0]);
                return Ok(());
            }
            _ => {
                return Err(anyhow::anyhow!("Unknown option: {}", args[i]));
            }
        }
    }

    if analyze_json {
        let mut analyzer = ImageAnalyzer::new()
            .with_max_stars(max_stars)
            .with_measure_cap(measure_cap);
        if !apply_debayer {
            analyzer = analyzer.without_debayer();
        }
        if let (Some(fl), Some(px)) = (focal_length, pixel_size) {
            if fl > 0.0 && px > 0.0 {
                analyzer = analyzer.with_optics(fl, px);
            }
        }
        let result = analyzer.analyze(input_path).context("Analysis failed")?;
        println!(
            "{{\"width\":{},\"height\":{},\"background\":{},\"noise\":{},\"stars_detected\":{},\"stars_measured\":{},\"median_fwhm\":{},\"median_fwhm_arcsec\":{},\"median_eccentricity\":{},\"median_hfr\":{},\"median_hfr_arcsec\":{},\"median_snr\":{},\"plate_scale\":{},\"trail_r_squared\":{},\"possibly_trailed\":{},\"total_ms\":{:.1}}}",
            result.width,
            result.height,
            json_f32(result.background),
            json_f32(result.noise),
            result.stars_detected,
            result.stars_measured,
            json_f32(result.median_fwhm),
            json_opt_f32(result.median_fwhm_arcsec),
            json_f32(result.median_eccentricity),
            json_f32(result.median_hfr),
            json_opt_f32(result.median_hfr_arcsec),
            json_f32(result.median_snr),
            json_opt_f32(result.plate_scale),
            json_f32(result.trail_r_squared),
            result.possibly_trailed,
            result.stage_timing.total_ms,
        );
        return Ok(());
    }

    let output_path = output_path.ok_or_else(|| {
        print_usage(&args[0]);
        anyhow::anyhow!("Missing required output path")
    })?;

    if log_enabled {
        println!("Converting to JPEG...");
        println!("  Input:  {}", input_path);
        println!("  Output: {}", output_path);
        println!("  Downscale: {}x", downscale);
        println!("  Quality: {}", quality);
        println!("  Debayer: {}", if apply_debayer { "enabled" } else { "disabled" });
        println!("  Preview mode: {}", if preview_mode { "enabled" } else { "disabled" });
    }

    // Build converter with options
    let mut converter = ImageConverter::new()
        .with_downscale(downscale)
        .with_quality(quality);

    if !apply_debayer {
        converter = converter.without_debayer();
    }

    if preview_mode {
        converter = converter.with_preview_mode();
    }

    if annotate {
        // Shared thread pool for analysis + conversion
        let pool = std::sync::Arc::new(
            rayon::ThreadPoolBuilder::new().build()
                .context("Failed to create thread pool")?
        );

        // Read raw pixels once, share between analyzer and converter
        let (meta, pixels) = ImageConverter::read_raw(input_path)
            .context("Failed to read image")?;

        // Analyze first (borrows pixels)
        let result = ImageAnalyzer::new()
            .with_max_stars(max_stars)
            .with_measure_cap(measure_cap)
            .with_thread_pool(pool.clone())
            .analyze_raw(&meta, &pixels)
            .context("Analysis failed")?;

        if log_enabled {
            println!("Analysis: {} stars detected, median FWHM={:.2}, median ecc={:.3}",
                result.stars_detected, result.median_fwhm, result.median_eccentricity);
        }

        // Process image (consumes pixels — borrow released above)
        converter = converter.with_thread_pool(pool);
        let mut image = converter.process_data(meta, pixels)
            .context("Image processing failed")?;

        // Annotate
        annotate_image(&mut image, &result, &AnnotationConfig::default());

        // Save
        ImageConverter::save_processed(&image, output_path, quality)
            .context("Image save failed")?;
    } else {
        // Standard conversion
        converter.convert(input_path, output_path)
            .context("Conversion failed")?;
    }

    if log_enabled {
        println!("Conversion successful!");
    }

    Ok(())
}
