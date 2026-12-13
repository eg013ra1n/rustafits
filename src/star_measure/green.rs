//! The CFA green-site path of the one star path (Plan C, Task C3, ruling PC-4).
//!
//! A Bayer mosaic is measured on its green sites. Detection runs on the 2x2 sum of the four sites of each block
//! (R + G1 + G2 + B, spec §4.2 rule O, plane 2: the sum's noise is white and it keeps all of a star's light), after
//! the event mask has run on the native mosaic (`seeds::osc_plane`); the fit reads green only, so R / B sky, chromatic
//! focus and the fit's own pixels are unchanged (ruling R-PC-3 still holds for the fit). Every seed is mapped to
//! native pixels, and those the matched filter flagged
//! extended (knots, R-PC-8) are handed to the fit flagged: fitted, and kept out of the frame statistic as on the mono
//! path; the fit runs on the native mosaic with the green-site mask; the plane's sky and noise are read from one
//! green phase. `c` is not applied here (Analysis star fluxes on an OSC frame stay uncorrected, PC-4); since the OSC zero point it is
//! measured on the green sites and reported apart (`PlaneMeasurement::reported_aperture_correction`).
//!
//! Positions are in FILE row order (the pattern addresses that order, see `raw::RawPlanes`): the caller flips them
//! for display.
//!
//! **In rustafits** (port plan phase 4, `docs/superpowers/plans/2026-11-04-star-measure-port-phase-4.md`): copied from
//! Athenaeum's `analysis/cfa.rs` at e6344ddd, paths only. The rulings the docs cite (`PC-…`, `R-PC-…`) are Athenaeum's.

// Athenaeum's test helper `site` as copied (port plan G-3): the clippy style lint it trips is allowed, not "fixed".
#![allow(clippy::manual_is_multiple_of)]

use std::sync::Arc;

use crate::processing::cfa::{green_mask, green_phase};
use crate::BayerPattern;
use tracing::error;

use crate::star_measure::gain::{frame_gain};
use crate::star_measure::figures;
use crate::star_measure::plane::{self, Inputs, MeasureOptions, PlaneMeasurement};
use crate::star_measure::{domain, seeds, NoiseSource, PixelNoise};

/// Native-pixel offset of a super-pixel seed. The module's pixel-centre convention puts a pixel's centre at its integer
/// coordinate, so super-pixel `i` (native columns `2i`, `2i + 1`) is centred at native `2i + 0.5`: a seed at `s` on the
/// super-pixel plane is at `2s + SUPERPIXEL_CENTRE_OFFSET` natively. Pinned at seed level by
/// `the_super_pixel_offset_is_half_a_pixel_at_seed_level` (the fit's position test cannot: the fitted centre is free).
pub const SUPERPIXEL_CENTRE_OFFSET: f64 = 0.5;

/// Measure a Bayer mosaic on its green sites by the one path (spec §4, §4.6): the same driver as
/// [`star_measure::measure_plane`](super::measure_plane), run on the mosaic's native pixels with the green sites as the
/// mask. The sky and the noise are the green phase's (one green site per 2 x 2 cell); the frame's gain is read on that
/// phase plane too, with no mask and no saturation level (3aaab3a `oy.rs` 1269-1276), while the mosaic's own saturation
/// level and the green mask go to the fits. The detection is the R + G1 + G2 + B super-pixel sum after the native event
/// mask, its seeds in native pixels with their extended flag. `opts.mask`, `opts.colour` and `opts.pixel_noise` are
/// not read (a mosaic's are its own).
///
/// # Panics
/// When `mosaic.len() != w * h` (the reader guarantees it).
pub fn measure_green_sites(
    mosaic: &[f32],
    w: usize,
    h: usize,
    pattern: BayerPattern,
    opts: &MeasureOptions,
    pool: Option<&Arc<rayon::ThreadPool>>,
) -> PlaneMeasurement {
    assert_eq!(mosaic.len(), w * h, "mosaic does not match its geometry");
    let (phase, pw, ph) = green_phase(mosaic, w, h, pattern);
    let sky = domain::sky_level(&phase, pw, ph, &opts.domain, opts.scale_estimator);
    let phase_working = domain::to_working_units(&phase, &opts.domain);
    let (noise, _) = domain::noise_model(&phase_working, pw, ph, pool);
    if noise.source == NoiseSource::None {
        error!(width = w, height = h, "cfa green sites: no noise estimate on the green phase");
    }
    let (gain, gain_source) =
        frame_gain(&phase_working, pw, ph, None, f64::INFINITY, &opts.domain, &sky, &noise, pool);
    drop(phase_working);
    drop(phase);
    let gmask = green_mask(w, h, pattern);
    let working = domain::to_working_units(mosaic, &opts.domain);
    let saturation =
        super::saturation_plane(&working, Some(&gmask), &noise, &sky, &opts.domain, false);
    let sat_level = if saturation.max_count >= 2 { saturation.plane_max } else { f64::INFINITY };
    // the list is never cut: the detection is asked for every seed it finds
    let (native, width, report) =
        seeds::detect_osc(&working, w, h, opts.detection_threshold, usize::MAX, pool);
    let extended = report.extended.clone();
    let inp = Inputs {
        data: &working,
        mask: Some(&gmask),
        w,
        h,
        seeds: &native,
        extended: &extended,
        noise: &noise,
        gain,
        sat_level,
        max_stars: opts.max_stars,
    };
    let ctx = figures::Context {
        sat: &saturation,
        // the detection's width is in super-pixel units: doubled to native pixels, as the released path hands it (record
        // 3aaab3a `seeds/e5f.rs` 295 `2.0 * width.fwhm_px`)
        field_fwhm: 2.0 * width.fwhm_px,
        report_aperture: true,
        working_scale: figures::working_scale(&opts.domain),
        // a mosaic's pixels are sensor sites: white, every pixel a site of the green plane
        pixel_noise: PixelNoise::White,
        cfa_site_share: None,
    };
    plane::assemble(&inp, &ctx, gain_source, sky, Some(report), pool)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::star_measure::{Domain};
    use crate::test_support::{add_noise, moffat_field, MoffatStar};

    const LAYOUTS: [BayerPattern; 4] = [
        BayerPattern::Rggb,
        BayerPattern::Bggr,
        BayerPattern::Grbg,
        BayerPattern::Gbrg,
    ];

    /// 'R', 'G' or 'B' at `(x, y)`.
    fn site(p: BayerPattern, x: usize, y: usize) -> char {
        let (ex, ey) = (x % 2 == 0, y % 2 == 0);
        match (p, ex, ey) {
            (BayerPattern::Rggb, true, true) | (BayerPattern::Grbg, false, true) => 'R',
            (BayerPattern::Rggb, false, false) | (BayerPattern::Grbg, true, false) => 'B',
            (BayerPattern::Bggr, true, true) | (BayerPattern::Gbrg, false, true) => 'B',
            (BayerPattern::Bggr, false, false) | (BayerPattern::Gbrg, true, false) => 'R',
            _ => 'G',
        }
    }

    fn star(x: f64, y: f64, amp: f64, fwhm: f64) -> MoffatStar {
        // Moffat beta 4: FWHM = 2 alpha sqrt(2^(1/4) - 1).
        let alpha = fwhm / (2.0 * (2f64.powf(0.25) - 1.0).sqrt());
        MoffatStar {
            x,
            y,
            amp,
            alpha_x: alpha,
            alpha_y: alpha,
            theta: 0.0,
        }
    }

    /// A 256x256-style mosaic: scene stars (flux 1.0 on G) x site gains + sky per site + Gaussian noise.
    fn mosaic(p: BayerPattern, w: usize, h: usize, stars: &[MoffatStar], seed: u64) -> Vec<f32> {
        let scene = moffat_field(w, h, stars, 4.0, 0.0);
        let mut m: Vec<f32> = (0..w * h)
            .map(|i| {
                let (gain, sky) = match site(p, i % w, i / w) {
                    'R' => (0.5, 900.0),
                    'B' => (0.4, 800.0),
                    _ => (1.0, 1000.0),
                };
                scene[i] * gain + sky
            })
            .collect();
        add_noise(&mut m, 6.0, seed);
        m
    }

    fn field_stars(bright: (f64, f64), w: usize, h: usize, seed: u64) -> Vec<MoffatStar> {
        let mut rng = crate::geometry::ransac::SplitMix64(seed);
        let mut stars = vec![star(bright.0, bright.1, 3000.0, 4.0)];
        while stars.len() < 41 {
            let x = 16.0 + rng.next_f64() * (w as f64 - 32.0);
            let y = 16.0 + rng.next_f64() * (h as f64 - 32.0);
            if stars.iter().any(|s| (s.x - x).hypot(s.y - y) < 20.0) {
                continue;
            }
            stars.push(star(
                x,
                y,
                250.0 + rng.next_f64() * 500.0,
                3.6 + rng.next_f64() * 0.8,
            ));
        }
        stars
    }

    fn base() -> MeasureOptions {
        MeasureOptions {
            domain: Domain::RawAdu {
                clip: 65535.0,
                full_scale: 65535.0,
                gain_e_per_adu: None,
            },
            ..MeasureOptions::with_limit(1000)
        }
    }

    #[test]
    fn green_mask_marks_the_green_sites_of_each_layout() {
        let at = |m: &[bool], x: usize, y: usize| m[y * 4 + x];
        for (p, g00) in [
            (BayerPattern::Rggb, false),
            (BayerPattern::Bggr, false),
            (BayerPattern::Grbg, true),
            (BayerPattern::Gbrg, true),
        ] {
            let m = green_mask(4, 6, p);
            assert_eq!(m.len(), 24);
            assert_eq!(at(&m, 0, 0), g00, "{p:?} (0,0)");
            assert_eq!(at(&m, 1, 0), !g00, "{p:?} (1,0)");
            assert_eq!(at(&m, 0, 1), !g00, "{p:?} (0,1)");
            assert_eq!(at(&m, 1, 1), g00, "{p:?} (1,1)");
            assert_eq!(m.iter().filter(|&&b| b).count(), 12);
            for (i, &g) in m.iter().enumerate() {
                assert_eq!(
                    g,
                    site(p, i % 4, i / 4) == 'G',
                    "{p:?} site ({}, {})",
                    i % 4,
                    i / 4
                );
            }
        }
    }

    /// The detection's width is in super-pixel units and the aperture correction's isolation radius (6 field widths) is in
    /// native pixels: the field width is handed doubled (record 3aaab3a `seeds/e5f.rs` 295). Ten stars stand alone and
    /// five pairs stand 18 px apart: at the native width (about 4 px: radius 24) a pair's stars are not isolated and `c` is
    /// the ten loners'; at the super-pixel width (radius 12) the pairs would count too, 20 qualifiers.
    #[test]
    fn the_mosaics_isolation_radius_reads_the_field_width_in_native_pixels() {
        let p = BayerPattern::Rggb;
        let (w, h) = (620usize, 460usize);
        let mut stars: Vec<MoffatStar> = Vec::new();
        for k in 0..10 {
            stars.push(star(90.0 + 110.0 * (k % 5) as f64, 90.0 + 100.0 * (k / 5) as f64, 1800.0 - 30.0 * k as f64, 4.0));
        }
        for k in 0..5 {
            let (x, y) = (130.0 + 110.0 * k as f64, 320.0 + 20.0 * (k % 2) as f64);
            stars.push(star(x, y, 1700.0, 4.0));
            stars.push(star(x + 18.0, y, 1650.0, 4.0));
        }
        // one bright star sets the plane's clip range above all the others' amplitudes (it is itself screened out)
        stars.push(star(580.0, 425.0, 9000.0, 4.0));
        let m = mosaic(p, w, h, &stars, 14);
        let opts = MeasureOptions {
            domain: Domain::RawAdu { clip: 65535.0, full_scale: 65535.0, gain_e_per_adu: None },
            ..MeasureOptions::with_limit(9000)
        };
        let pm = measure_green_sites(&m, w, h, p, &opts, None);
        assert!(pm.frame.measured(), "voters {}", pm.frame.voters);
        let wf = pm.frame.fwhm_px.unwrap();
        assert!((3.0..5.5).contains(&wf), "the frame width is about the stars' 4 px: {wf}");
        // the applied `c` of a mosaic is none; the reported one is over the loners alone
        assert_eq!(pm.aperture_correction, None);
        assert_eq!((pm.aperture_stars, pm.aperture_se), (None, None));
        assert_eq!(pm.reported_aperture_stars, 10, "the pairs are inside the isolation radius of 6 native field widths");
        assert!(pm.reported_aperture_correction.is_some_and(|c| c.is_finite() && c > 1.0 && c < 1.6));
        assert!(pm.reported_aperture_se.is_some_and(|se| se.is_finite() && se >= 0.0));
    }

    /// A mosaic of pixel-integrated Moffat stars (β 2.5 wings): `(field, stars (x, y, amplitude))` on an RGGB mosaic with
    /// R / B gains 0.5 / 0.4 and green sites of gain `g1` on even rows and `g2` on odd rows, sky 1000 per site (+ `ped2`
    /// on the odd-row greens), Gaussian noise 4.
    fn integrated_mosaic(
        fwhm: f64,
        gains: (f64, f64),
        ped2: f64,
        seed: u64,
    ) -> (Vec<f32>, Vec<(f64, f64, f64)>) {
        integrated_mosaic_beta(fwhm, 2.5, gains, ped2, seed)
    }

    /// [`integrated_mosaic`] with the stars' wing exponent `beta` stated.
    fn integrated_mosaic_beta(
        fwhm: f64,
        beta: f64,
        (g1, g2): (f64, f64),
        ped2: f64,
        seed: u64,
    ) -> (Vec<f32>, Vec<(f64, f64, f64)>) {
        use crate::test_support::{integrated_field, IntegratedProfile};
        let (w, h) = (400usize, 400usize);
        let mut rng = crate::geometry::ransac::SplitMix64(seed);
        let mut stars: Vec<(f64, f64, f64)> = Vec::new();
        let mut attempts = 0;
        while stars.len() < 30 && attempts < 20000 {
            attempts += 1;
            let x = 45.0 + rng.next_f64() * (w as f64 - 90.0);
            let y = 45.0 + rng.next_f64() * (h as f64 - 90.0);
            if stars.iter().any(|s| (s.0 - x).hypot(s.1 - y) < 50.0) {
                continue;
            }
            stars.push((x, y, 1500.0 + rng.next_f64() * 3500.0));
        }
        let scene = integrated_field(
            w,
            h,
            &stars,
            IntegratedProfile::Moffat { fwhm, beta },
            5,
            0.0,
        );
        let mut m: Vec<f32> = (0..w * h)
            .map(|i| {
                let (x, y) = (i % w, i / w);
                let (gain, sky) = match site(BayerPattern::Rggb, x, y) {
                    'R' => (0.5, 900.0),
                    'B' => (0.4, 800.0),
                    _ if y % 2 == 0 => (g1, 1000.0),
                    _ => (g2, 1000.0 + ped2),
                };
                (scene[i] as f64 * gain + sky) as f32
            })
            .collect();
        add_noise(&mut m, 4.0, seed + 1);
        (m, stars)
    }

    /// A round Moffat's analytic flux inside radius `r` (peak `amp`, FWHM `fwhm`, exponent `beta`).
    fn moffat_flux_within(amp: f64, fwhm: f64, beta: f64, r: f64) -> f64 {
        let alpha = fwhm / (2.0 * (2f64.powf(1.0 / beta) - 1.0).sqrt());
        std::f64::consts::PI * alpha * alpha * amp / (beta - 1.0)
            * (1.0 - (1.0 + r * r / (alpha * alpha)).powf(1.0 - beta))
    }

    /// One star's growth flux at `5F` on a mosaic's green sites, twice: `(old, new)`. `old` is task 1's (the green sum
    /// over the constant lattice density 0.5), `new` the phase-matched growth the reported `c` is made of. `f_ring` is
    /// the plane's `F`, B_i the fit's own ring sky.
    fn green_growth_old_new(
        m: &[f32],
        w: usize,
        h: usize,
        p: BayerPattern,
        f: &crate::star_measure::StarFit,
        f_ring: f64,
    ) -> Option<(f64, f64)> {
        let mask = green_mask(w, h, p);
        let mut scratch = Vec::new();
        let new = crate::star_measure::photometry::growth_curve_in(
            m,
            Some(&mask),
            None,
            w,
            h,
            f.x,
            f.y,
            f_ring,
            f.sky_ring,
            Some(f),
            &mut scratch,
        )?;
        let r2 = (crate::star_measure::photometry::GROWTH_RADIUS_PER_FWHM * f_ring).powi(2);
        let sum: f64 = (0..w * h)
            .filter(|&i| {
                mask[i] && ((i % w) as f64 - f.x).powi(2) + ((i / w) as f64 - f.y).powi(2) <= r2
            })
            .map(|i| m[i] as f64 - f.sky_ring)
            .sum();
        Some((sum / 0.5, new))
    }

    /// 16 pixel-integrated Moffat stars (peak `amp` over a sky of 1000 per site, noise 3) on an RGGB mosaic, one at each
    /// of the checkerboard's 4 x 4 sub-pixel phases `((i + 0.5) / 4, (j + 0.5) / 4)`, 60 px apart (an even pitch keeps
    /// the parity of the integer part). Returns the mosaic and the stars `(x, y, peak)`.
    fn phase_grid_mosaic(fwhm: f64, beta: f64, amp: f64, seed: u64) -> (Vec<f32>, Vec<(f64, f64, f64)>) {
        use crate::test_support::{integrated_field, IntegratedProfile};
        let (w, h) = (300usize, 300usize);
        let mut stars = Vec::new();
        for j in 0..4 {
            for i in 0..4 {
                // The peaks differ by a few percent each, so no two pixels share the plane's maximum.
                let k = (j * 4 + i) as f64;
                stars.push((
                    42.0 + 60.0 * i as f64 + (i as f64 + 0.5) / 4.0,
                    42.0 + 60.0 * j as f64 + (j as f64 + 0.5) / 4.0,
                    amp * (1.0 - 0.012 * k),
                ));
            }
        }
        let scene = integrated_field(
            w,
            h,
            &stars,
            IntegratedProfile::Moffat { fwhm, beta },
            5,
            0.0,
        );
        let mut m: Vec<f32> = scene.iter().map(|&v| (v as f64 + 1000.0) as f32).collect();
        add_noise(&mut m, 3.0, seed);
        (m, stars)
    }

    #[test]
    fn the_one_path_measures_a_mosaic_on_its_green_sites() {
        let stars = field_stars((100.3, 80.7), 256, 256, 11);
        let m = mosaic(BayerPattern::Rggb, 256, 256, &stars, 21);
        let o = MeasureOptions {
            domain: base().domain,
            ..MeasureOptions::with_limit(1000)
        };
        let pm = measure_green_sites(&m, 256, 256, BayerPattern::Rggb, &o, None);
        assert!(pm.seeds >= 30, "seeds {}", pm.seeds);
        assert_eq!(pm.stars.len(), pm.seeds, "the list is never cut");
        assert_eq!((pm.found, pm.whole), (pm.seeds, true));
        assert!(pm.gain.is_finite() && pm.gain > 0.0);
        assert!(pm.frame.voters >= 10, "voters {}", pm.frame.voters);
        let fw = pm.frame.fwhm_px.expect("a measured mosaic has a frame width");
        assert!((fw - 4.0).abs() < 0.6, "frame width {fw}");
        // a seed sits at its native pixels: every voter lies on a green site's neighbourhood of its seed
        assert!(pm.voters().all(|v| (v.fit.x - v.seed.x).abs() < 3.0 && (v.fit.y - v.seed.y).abs() < 3.0));
    }
}
