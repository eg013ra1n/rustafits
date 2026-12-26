//! The plane's domain (spec 2026-10-07 §2.1 `domain`): a calibrated float plane in `[0, 1]` or a raw ADU plane, the
//! module's working units, the plane's noise (MRS, with the large-scale background residual as its fallback) and the
//! stratified-sample sky statistic. `ADU_SCALE`, `NoiseSource`, `background_residual`, `noise_mrs` and their
//! constants, the stacking Measure stage's two noise blocks (→ [`noise_model`]) and its sample-statistics block (→
//! [`sky_level`], ruling F4 / PA-21) moved here verbatim in Plan A Task 2.
//!
//! The preparation runs on the record's fast implementation (one-yardstick port, Task 1): [`mesh`] (the background
//! mesh and its interpolation, with an optional mask) and [`mrs`] (banded B3 smoothing, the significance judged where
//! read, exact histogram order statistics, the residual) and `sky` (the stratified-sample sky statistic, its sample and
//! filters gathered in parallel). Their numbers are the released bits of
//! `crate::analysis::background` (kept as the tests' reference), pinned by this module's tests.

mod mesh;
mod mrs;
mod noise_shape;
mod sky;

pub(crate) use noise_shape::{noise_at, PositionNoise};

use std::borrow::Cow;
use std::sync::Arc;
use std::time::Instant;

#[cfg(feature = "serde")]
use serde::{Deserialize, Serialize};
use tracing::warn;

use super::PhaseTimings;
use crate::stats::{
    self, LocationScale, ScaleEstimator,
};

/// Calibrated frames are float32 in `[0, 1]`; the detector and the MRS
/// estimator carry absolute floors tuned for 16-bit ADU data, so they see a
/// copy scaled by this factor. Every estimator this module reports is
/// scale-invariant (PSF Signal Weight, PSF SNR) or divided back into
/// native units.
pub const ADU_SCALE: f32 = 65535.0;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[cfg_attr(feature = "serde", serde(rename_all = "camelCase"))]
pub enum NoiseSource {
    #[default]
    Mrs,
    /// MRS was unavailable; `noise` is `N*`.
    BackgroundResidual,
    /// Neither estimate measured the plane (MRS at its floor on a constant or near-constant plane, and `N*` missing
    /// or zero): `sigma` is 0, the matched filter has no threshold and seeds nothing (Review Focus 4, Plan A Task 6a).
    /// Serialized `none` in the stacking `metrics` payload (ruling F43).
    None,
}

/// What the plane handed to the module is.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Domain {
    /// A calibrated float plane in [0, 1]; the module multiplies by `ADU_SCALE` exactly where the adapter did. Its full
    /// scale is one unit, or the stated `ceiling`: a plane above it is censored there (the saturation test's `norm`,
    /// Athenaeum #48, #47). A file in ADU is divided by its full scale by the reader (`raw::read_measurement_frame`,
    /// `raw::float_scale`), not guessed here; a HOST that states a plane as calibrated states its unit range (stacking's
    /// in-place float light in ADU is censored at one unit, Athenaeum issue #60).
    Calibrated {
        gain_e_per_unit: Option<f64>,
        /// The camera's ceiling in the plane's own unit (Athenaeum issue #47): the level a clipped pixel of this frame
        /// stood at before the flat divided it, when the host knows it (a 12- or 14-bit camera written unscaled clips
        /// far under one unit). It takes the place of one unit as the saturation test's full scale and of nothing else:
        /// pixels, fluxes, gain and noise keep their unit. `None`, or a value that is not finite in `(0, 1]`, is one
        /// unit.
        ceiling: Option<f64>,
    },
    /// A raw ADU plane; `clip` = the sensor's clip level in the plane's own units (BITPIX/BZERO or DATAMAX).
    /// `full_scale` = what the reader states for the plane's type: `2^bits − 1` from BITPIX/BZERO for an unsigned
    /// integer of 16 bits or fewer (65535 for unsigned 16-bit, 255 for 8-bit; never DATAMAX; 32767 for a BITPIX 16 file with no BZERO,
    /// whose values are signed), and, where no type states it, the reader's own: an integer plane wider than
    /// 16 bits (BITPIX 32, XISF UInt32) takes 65535 or, above it, the smallest `2^k − 1` at or above its finite maximum
    /// (`raw::finite_max_full_scale`: counts are bounded by the ADC); a float plane read as raw (`read_raw_frame`) takes
    /// the full scale its pixels state (`raw::float_scale`, Athenaeum #48: 65535 × the unit rung for a unit-range file,
    /// the ADU rung for one in ADU), never its maximum (a cold flat pixel reads 1e6). The saturation test reads it as
    /// `norm` (F-3, Task 8, Q2) up to 65535, and above that as the smallest `2^k − 1` at or above it
    /// (`saturation_plane`; #35 A9, idempotent on the reader's values; it still guards a host that states a full scale
    /// of its own): an inferred maximum is no independent evidence of a clip. `clip` keeps its own readers.
    RawAdu {
        clip: f64,
        full_scale: f64,
        gain_e_per_adu: Option<f64>,
    },
}

impl Default for Domain {
    /// A calibrated plane with no stated gain (the record's `MeasureOptions::with_limit` value).
    fn default() -> Self {
        Domain::Calibrated { gain_e_per_unit: None, ceiling: None }
    }
}


/// Whether a fit reads the plane's noise by position (Athenaeum issue #42): true for a calibrated plane only. A calibrated
/// light has been divided by a flat, so its pixel noise follows the flat (`1 / sqrt(flat)` sky-limited) and one noise for
/// the whole frame reads a corner's too low; a raw plane's noise is the sensor's and its figures stay as they are (issue
/// #42's Done when: raw-frame figures do not move). This is the ONE place that decides; every fit, window and screen reads
/// it through the plane's [`PositionNoise`], built only where this is true.
pub(crate) fn noise_by_position(domain: &Domain) -> bool {
    matches!(domain, Domain::Calibrated { .. })
}

impl Domain {
    /// The domain's gain in e- per ADU of the WORKING-unit plane (Task 11, ruling R11-6): a calibrated plane's
    /// `gain_e_per_unit` (e- per calibrated unit, `EGAIN x ATH_CSCL`) over [`ADU_SCALE`], a raw plane's
    /// `gain_e_per_adu` as is. `None` when the domain states none, or one that is not a positive number (the SNR then
    /// omits its shot term and says so; no camera table is consulted).
    pub fn gain_e_per_working_adu(&self) -> Option<f64> {
        let g = match *self {
            Domain::Calibrated { gain_e_per_unit, .. } => gain_e_per_unit.map(|g| g / ADU_SCALE as f64),
            Domain::RawAdu { gain_e_per_adu, .. } => gain_e_per_adu,
        };
        g.filter(|g| g.is_finite() && *g > 0.0)
    }
}

/// The plane's noise in the module's working units (ADU-scaled for a `Calibrated` plane, the plane's own ADU for
/// `RawAdu`): `sigma` is the MRS σ, or `n_star` when MRS refused the plane (`source` says which); `m_star`, `n_star`
/// are `M*`, `N*` of the large-scale background residual (math reference §1.3), zero when the background model was
/// unavailable.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub struct NoiseModel {
    pub sigma: f64,
    pub source: NoiseSource,
    pub m_star: f64,
    pub n_star: f64,
}

/// `N* = 2.48308·MAD(R)`: the MAD of a half-normal sample to its σ.
// The reference's constant; the analytic half-normal value is 2.5064 — the
// 1 % difference is deliberate parity, not an error.
pub const N_STAR_FROM_MAD: f64 = 2.48308;
/// Mesh cell of the large-scale background model (model scale ≈ 256 px).
pub const BACKGROUND_MODEL_CELL_PX: usize = 128;
pub const MRS_LAYERS: usize = 4;
/// Gaussian noise-propagation factor of the first B3-spline à-trous layer
/// (math reference §2.1): the estimator reports layer-1 coefficients, which
/// carry this fraction of the pixel noise σ.
pub const MRS_LAYER1_GAIN: f32 = 0.8907;

/// The plane's one background mesh (Plan A Task 10b, rulings A2 and Q4): the 128-px mesh model over the plane's
/// PRESENT pixels (finite and, when a mask is given, `mask[i] == true`). It is the large-scale background residual's
/// model `L` (`N*`, [`background_residual_from`]), the matched filter's background and — with `noise` — the per-cell
/// clipped σ the detection noise σ_f propagates (its noise map, [`super::seeds`]). [`super::measure_plane`] computes it
/// ONCE per plane and hands it to both; nothing builds a second one.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct BackgroundMesh {
    /// The per-pixel background model; `None` when the mesh model was unavailable.
    pub background: Option<Vec<f32>>,
    /// The per-pixel noise map (the bicubic interpolation of the per-cell clipped σ); `None` when it was not asked
    /// for or the model was unavailable.
    pub noise: Option<Vec<f32>>,
}

/// The mesh model (cell [`BACKGROUND_MODEL_CELL_PX`]) of `data` over its present pixels (a pixel with
/// `mask[i] == false` enters as absent, like a non-finite one), with the per-pixel noise map when `want_noise` (a
/// second bicubic interpolation pass; it changes no other field of the estimate, so the background map is the same
/// bytes either way). A geometry mismatch gives an empty mesh and a `warn!`.
pub fn background_mesh(
    data: &[f32],
    w: usize,
    h: usize,
    mask: Option<&[bool]>,
    want_noise: bool,
) -> BackgroundMesh {
    if data.len() != w * h || mask.is_some_and(|m| m.len() != w * h) {
        tracing::warn!(
            len = data.len(),
            width = w,
            height = h,
            "background mesh: plane (or mask) length does not match the geometry"
        );
        return BackgroundMesh::default();
    }
    let maps =
        mesh::estimate_background_mesh(data, mask, w, h, BACKGROUND_MODEL_CELL_PX, want_noise);
    BackgroundMesh {
        background: Some(maps.background),
        noise: maps.noise,
    }
}

/// `M*`, `N*` of the large-scale background residual (math reference
/// §1.3): the model `L` is the mesh background (cell 128 px);
/// `R = {L − v : v ≠ 0, v < L}` over the stratified sample;
/// `M* = median(R)`, `N* = 2.48308·MAD(R)`. `None` below 100 residuals. A pixel with `mask[i] == false` is absent from
/// the model and the sample.
pub fn background_residual(
    data: &[f32],
    w: usize,
    h: usize,
    mask: Option<&[bool]>,
) -> Option<(f64, f64)> {
    if data.len() != w * h || mask.is_some_and(|m| m.len() != w * h) {
        tracing::warn!(
            len = data.len(),
            width = w,
            height = h,
            "background residual: plane (or mask) length does not match the geometry"
        );
        return None;
    }
    // Only the background map is read — the per-pixel noise map would cost a second bicubic interpolation pass for
    // nothing.
    let mesh = background_mesh(data, w, h, mask, false);
    background_residual_from(data, w, h, mesh.background.as_deref()?, mask)
}

/// [`background_residual`] against a model `L` already computed — the plane's one [`BackgroundMesh`]. `None` below
/// 100 residuals, or when `data`, `model` or `mask` does not match the geometry.
pub fn background_residual_from(
    data: &[f32],
    w: usize,
    h: usize,
    model: &[f32],
    mask: Option<&[bool]>,
) -> Option<(f64, f64)> {
    if data.len() != w * h || model.len() != w * h || mask.is_some_and(|m| m.len() != w * h) {
        tracing::warn!(
            len = data.len(),
            width = w,
            height = h,
            "background residual: plane, model or mask length does not match the geometry"
        );
        return None;
    }
    mrs::residual(data, w, h, model, mask)
}

/// MRS noise (`estimate_noise_mrs`, 4 layers). The estimator carries an
/// absolute floor tuned for 16-bit ADU data, so callers feed it ADU-scaled
/// values ([`ADU_SCALE`]); `None` when the result sits on that
/// floor (a constant or near-constant plane). The raw estimate is divided by
/// `MRS_LAYER1_GAIN` to recover σ from the first layer's coefficients (§2.2). With a `mask` the estimate reads the
/// present pixels only, a coefficient only where its whole support is present; `None` too when they leave under 100
/// samples.
pub fn noise_mrs(data: &[f32], w: usize, h: usize, mask: Option<&[bool]>) -> Option<f32> {
    if data.len() != w * h || mask.is_some_and(|m| m.len() != w * h) {
        warn!(len = data.len(), width = w, height = h, "mrs noise: plane (or mask) length does not match the geometry");
        return None;
    }
    let raw = mrs::estimate_noise_mrs(data, w, h, MRS_LAYERS, mask);
    if raw.is_finite() && raw > 0.002 {
        Some(raw / MRS_LAYER1_GAIN)
    } else {
        None
    }
}

/// The ADU-scaled copy of a `Calibrated` plane, or the plane itself for `RawAdu`.
pub fn to_working_units<'a>(plane: &'a [f32], domain: &Domain) -> Cow<'a, [f32]> {
    match domain {
        Domain::Calibrated { .. } => Cow::Owned(plane.iter().map(|v| v * ADU_SCALE).collect()),
        Domain::RawAdu { .. } => Cow::Borrowed(plane),
    }
}

/// `background_residual` + `noise_mrs` on the working-unit plane, in that order, with the fallbacks and `warn!`s the
/// stacking Measure stage has always applied: no background model → `M* = N* = 0`; no MRS estimate → σ = `N*`,
/// [`NoiseSource::BackgroundResidual`]. When neither measured the plane (no MRS estimate and no positive `N*`) the
/// σ is 0 and the source [`NoiseSource::None`] (Plan A Task 6a), with its own `warn!`. Both run on `pool` when given
/// one. The returned timings carry `background_ms` and `noise_ms`.
///
/// `mask` names the plane's present pixels (`None` = all): a stack on a canvas larger than its frames is 0 outside them,
/// and those zeros are no sky and no noise. Both estimates read the present pixels only.
pub fn noise_model(
    working: &[f32],
    w: usize,
    h: usize,
    mask: Option<&[bool]>,
    pool: Option<&Arc<rayon::ThreadPool>>,
) -> (NoiseModel, PhaseTimings) {
    noise_model_with(working, w, h, None, mask, pool)
}

/// [`noise_model`] with `N*` read against the plane's one [`BackgroundMesh`] when the caller already computed it
/// ([`super::measure_plane`], ruling Q4), so the mesh is not built a second time; `None` = built here, as
/// [`noise_model`] does. `background_ms` then covers the residual alone (the mesh is the caller's phase).
///
/// On a masked plane the shared mesh leaves the absent pixels out, so `N*` reads the masked mesh (ruling D-1): an
/// absent pixel is not sky. `mask` is the mask the mesh was built with.
pub fn noise_model_with(
    working: &[f32],
    w: usize,
    h: usize,
    mesh: Option<&BackgroundMesh>,
    mask: Option<&[bool]>,
    pool: Option<&Arc<rayon::ThreadPool>>,
) -> (NoiseModel, PhaseTimings) {
    let t = Instant::now();
    let residual = || {
        match mesh {
            Some(m) => m
                .background
                .as_deref()
                .and_then(|model| background_residual_from(working, w, h, model, mask)),
            None => background_residual(working, w, h, mask),
        }
    };
    let bg = super::install_in_span(pool, residual);
    let background_ms = t.elapsed().as_millis() as u64;
    let (m_star, n_star) = match bg {
        Some(v) => v,
        None => {
            warn!(
                width = w,
                height = h,
                "large-scale background model unavailable; M* and N* are zero"
            );
            (0.0, 0.0)
        }
    };
    let t = Instant::now();
    let mrs = super::install_in_span(pool, || {
        noise_mrs(working, w, h, mask)
    });
    let (sigma, source) = match mrs {
        Some(n) => (n as f64, NoiseSource::Mrs),
        None if n_star.is_finite() && n_star > 0.0 => {
            warn!(
                n_star,
                "MRS noise unavailable; using the background residual scale"
            );
            (n_star, NoiseSource::BackgroundResidual)
        }
        None => {
            warn!(
                n_star,
                width = w,
                height = h,
                "no noise estimate: MRS and the background residual both refused the plane"
            );
            (0.0, NoiseSource::None)
        }
    };
    let noise_ms = t.elapsed().as_millis() as u64;
    (
        NoiseModel {
            sigma,
            source,
            m_star,
            n_star,
        },
        PhaseTimings {
            background_ms,
            noise_ms,
        },
    )
}

/// The stratified-sample sky statistic (I-8, PA-21) in the plane's NATIVE units: the median, MAD and mean absolute
/// deviation of the clipped sample, the normalization location and two-sided scale, and the noise-scale factors.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub struct SkyLevel {
    pub median: f64,
    pub mad: f64,
    pub median_mean_dev: f64,
    pub location: f64,
    pub scale: f64,
    pub noise_scale_low: f64,
    pub noise_scale_high: f64,
}

/// The stratified-sample sky statistic (`stats::stratified_sample` → median / MAD / avg-dev / `location_scale` /
/// `noise_scale_factors`) on the NATIVE plane, moved from the stacking Measure stage so every consumer reads one value
/// (I-8, PA-21). A `Calibrated` plane's sample is every finite pixel of it, zeros and negatives included: a dark sky
/// stands around 0, and a sample cut there reads it high. A `RawAdu { clip }` plane is clipped to `[1, clip − 1]`, with
/// the noise-scale factors on `[2, clip − 2]`, in the plane's own ADU: a raw sample at 0 or at the clip is no sky.
/// The median, and with it `location`, can be 0 or negative; a consumer that divides by it states no figure then.
///
/// The `stats` chain's numbers by the record's way of reading them (`sky`): the sample and its filters gathered in
/// parallel in order, every median by the exact histogram select, every sum the released serial sum, the independent
/// ones side by side. It runs on the caller's rayon pool.
///
/// A pixel with `mask[i] == false` is no sample (the empty canvas around a stack is no sky). A mask of another length
/// than the plane is no mask of it: nothing is sampled.
pub fn sky_level(
    native: &[f32],
    w: usize,
    h: usize,
    mask: Option<&[bool]>,
    domain: &Domain,
    est: ScaleEstimator,
) -> SkyLevel {
    let sample = if mask.is_some_and(|m| m.len() != w * h) {
        warn!(width = w, height = h, "sky level: mask length does not match the geometry");
        Vec::new()
    } else {
        sky::stratified_sample(native, w, h, mask)
    };
    let (lo, hi, noise_lo, noise_hi) = match domain {
        Domain::Calibrated { .. } => (f32::NEG_INFINITY, f32::INFINITY, f32::NEG_INFINITY, f32::INFINITY),
        Domain::RawAdu { clip, .. } => (1.0, (clip - 1.0) as f32, 2.0, (clip - 2.0) as f32),
    };
    let clipped = sky::clip(&sample, lo, hi);
    // the exact median of the clipped sample: the sky's median and `location_scale`'s location
    let m = (!clipped.is_empty()).then(|| mrs::median_exact(&clipped));
    let ((mad_avg, ls), noise) = rayon::join(
        || {
            rayon::join(
                || m.map(|m| rayon::join(|| sky::mad_about(&clipped, m), || stats::avg_dev_about(&clipped, m))),
                || m.and_then(|m| sky::location_scale(&clipped, m, est)),
            )
        },
        || sky::noise_scale_factors_within(&sample, noise_lo, noise_hi),
    );
    let (median, mad, median_mean_dev) = match (m, mad_avg) {
        (Some(m), Some((mad, avg))) => (m as f64, mad as f64, avg as f64),
        _ => {
            warn!(samples = sample.len(), "no sky sample: the plane has no pixel inside its domain's range");
            (0.0, 0.0, 0.0)
        }
    };
    let ls = ls.unwrap_or(LocationScale {
        location: median as f32,
        scale: 0.0,
    });
    let (noise_scale_low, noise_scale_high) = noise
        .map(|(a, b)| (a as f64, b as f64))
        .unwrap_or((0.0, 0.0));
    SkyLevel {
        median,
        mad,
        median_mean_dev,
        location: ls.location as f64,
        scale: ls.scale as f64,
        noise_scale_low,
        noise_scale_high,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_support::{add_noise, gaussian_field, moffat_field, MoffatStar};

    #[test]
    fn background_residual_of_pure_noise_is_half_normal() {
        let (w, h) = (512, 512);
        let mut data = vec![0.1f32; w * h];
        for y in 0..h {
            for x in 0..w {
                data[y * w + x] += 0.005 * x as f32 / w as f32; // a 5 % gradient the model must follow
            }
        }
        add_noise(&mut data, 0.01, 21);
        let (m, n) = background_residual(&data, w, h, None).unwrap();
        assert!((m - 0.006745).abs() < 0.15 * 0.006745, "M* {m}");
        assert!((n - 0.01).abs() < 0.10 * 0.01, "N* {n}");
        assert!(background_residual(&[0.5; 64], 8, 8, None).is_none());
    }

    #[test]
    fn background_residual_refuses_a_length_mismatch() {
        // A length that would read out of bounds without the guard — the
        // stratified sample over 512x512 touches indices near `w * h - 1`,
        // so a caller-supplied buffer one short of `w * h` used to panic.
        assert!(background_residual(&vec![0.0f32; 512 * 512 - 1], 512, 512, None).is_none());
    }

    #[test]
    fn mrs_noise_tracks_the_true_sigma_and_survives_stars() {
        let (w, h) = (512, 512);
        let mut plain = vec![1000.0f32; w * h]; // ADU-scaled units, 20 ADU of noise
        add_noise(&mut plain, 20.0, 31);
        let n = noise_mrs(&plain, w, h, None).unwrap();
        assert!((n - 20.0).abs() < 0.05 * 20.0, "pure noise: {n}");
        let stars: Vec<(f64, f64, f64)> = (0..200)
            .map(|i| {
                (
                    16.0 + (i % 20) as f64 * 24.0,
                    16.0 + (i / 20) as f64 * 48.0,
                    500.0 + 100.0 * (i % 7) as f64,
                )
            })
            .collect();
        let mut field = gaussian_field(w, h, &stars, 2.0, 1000.0);
        add_noise(&mut field, 20.0, 32);
        let n = noise_mrs(&field, w, h, None).unwrap();
        assert!((n - 20.0).abs() < 0.08 * 20.0, "star field: {n}");
        assert!(noise_mrs(&[5.0; 256], 16, 16, None).is_none());
    }

    // ---- the preparation's pinned bits (Task 1, E8c) ----------------------------------------------------------

    /// FNV-1a 64 over bytes.
    fn fnv(h: &mut u64, bytes: &[u8]) {
        for &b in bytes {
            *h ^= b as u64;
            *h = h.wrapping_mul(0x0000_0100_0000_01b3);
        }
    }

    fn fnv_f32s(v: &[f32]) -> u64 {
        let mut h = 0xcbf2_9ce4_8422_2325u64;
        for x in v {
            fnv(&mut h, &x.to_bits().to_le_bytes());
        }
        h
    }

    /// A 1024-class mono plane in ADU: flat sky, a gradient, `n` Moffat stars (some saturated), Gaussian noise.
    fn prep_field(w: usize, h: usize, n: usize, seed: u64) -> Vec<f32> {
        let mut rng = crate::geometry::ransac::SplitMix64(seed);
        let stars: Vec<MoffatStar> = (0..n)
            .map(|_| MoffatStar {
                x: rng.next_f64() * w as f64,
                y: rng.next_f64() * h as f64,
                amp: 400.0 + rng.next_f64() * 60_000.0,
                alpha_x: 2.0 + rng.next_f64(),
                alpha_y: 2.0 + rng.next_f64(),
                theta: rng.next_f64() * 3.0,
            })
            .collect();
        let mut d = moffat_field(w, h, &stars, 3.0, 1200.0);
        for y in 0..h {
            for x in 0..w {
                d[y * w + x] += 0.02 * x as f32 + 0.01 * y as f32;
            }
        }
        add_noise(&mut d, 18.0, seed ^ 0x5eed);
        for v in d.iter_mut() {
            *v = v.clamp(0.0, 65535.0);
        }
        d
    }

    /// Every output of the preparation functions on one working plane, as `(name, FNV-1a 64)` rows: the mesh's two
    /// maps (the masked mesh when `mask` is given), the noise model read against that mesh and on its own mesh, `noise_mrs`
    /// and the sky level on the native plane.
    fn prep_rows(
        case: &str,
        working: &[f32],
        native: &[f32],
        w: usize,
        h: usize,
        mask: Option<&[bool]>,
        domain: &Domain,
    ) -> Vec<(String, u64)> {
        let mut rows = Vec::new();
        let mesh = background_mesh(working, w, h, mask, true);
        rows.push((
            format!("{case}/background"),
            fnv_f32s(mesh.background.as_deref().unwrap_or(&[])),
        ));
        rows.push((
            format!("{case}/noise_map"),
            fnv_f32s(mesh.noise.as_deref().unwrap_or(&[])),
        ));
        let plain = background_mesh(working, w, h, mask, false);
        rows.push((
            format!("{case}/background_only"),
            fnv_f32s(plain.background.as_deref().unwrap_or(&[])),
        ));
        let mut scalars = 0xcbf2_9ce4_8422_2325u64;
        for (nm, _) in [
            noise_model_with(working, w, h, Some(&mesh), None, None),
            noise_model(working, w, h, None, None),
        ] {
            fnv(&mut scalars, &nm.sigma.to_bits().to_le_bytes());
            fnv(&mut scalars, &[nm.source as u8]);
            fnv(&mut scalars, &nm.m_star.to_bits().to_le_bytes());
            fnv(&mut scalars, &nm.n_star.to_bits().to_le_bytes());
        }
        let mrs = noise_mrs(working, w, h, None);
        fnv(
            &mut scalars,
            &mrs.map_or(u32::MAX, f32::to_bits).to_le_bytes(),
        );
        rows.push((format!("{case}/noise_scalars"), scalars));
        let sky = sky_level(native, w, h, None, domain, ScaleEstimator::Bwmv);
        let mut s = 0xcbf2_9ce4_8422_2325u64;
        for v in [
            sky.median,
            sky.mad,
            sky.median_mean_dev,
            sky.location,
            sky.scale,
            sky.noise_scale_low,
            sky.noise_scale_high,
        ] {
            fnv(&mut s, &v.to_bits().to_le_bytes());
        }
        rows.push((format!("{case}/sky_level"), s));
        rows
    }

    /// The four fields of Task 1 Step 1: a mono White field, the same with a 64 px saturated block, an RGGB mosaic
    /// masked to one green phase, and a 512 px plane of mixed content (a calibrated float plane with NaN, zeros and
    /// saturated cores).
    fn prep_all_rows() -> Vec<(String, u64)> {
        let raw = Domain::RawAdu {
            clip: 65535.0,
            full_scale: 65535.0,
            gain_e_per_adu: None,
        };
        let (w, h) = (1024, 1024);
        let mono = prep_field(w, h, 700, 7);
        let mut rows = prep_rows("mono", &mono, &mono, w, h, None, &raw);

        let mut block = mono.clone();
        for y in 300..364 {
            for x in 400..464 {
                block[y * w + x] = 65535.0;
            }
        }
        rows.extend(prep_rows(
            "saturated_block",
            &block,
            &block,
            w,
            h,
            None,
            &raw,
        ));

        // RGGB: R (even, even), G (odd, even) and (even, odd), B (odd, odd); the mask keeps the green sites of
        // even rows.
        let mut mosaic = mono.clone();
        for y in 0..h {
            for x in 0..w {
                let gain = match (x & 1, y & 1) {
                    (0, 0) => 0.8,
                    (1, 1) => 0.55,
                    _ => 1.0,
                };
                mosaic[y * w + x] *= gain;
            }
        }
        let mask: Vec<bool> = (0..w * h)
            .map(|i| (i % w) & 1 == 1 && (i / w) & 1 == 0)
            .collect();
        rows.extend(prep_rows(
            "green_phase",
            &mosaic,
            &mosaic,
            w,
            h,
            Some(&mask),
            &raw,
        ));

        let (mw, mh) = (512, 512);
        let mut mixed = prep_field(mw, mh, 150, 11);
        for (i, v) in mixed.iter_mut().enumerate() {
            *v /= 65535.0;
            match i % 997 {
                0 => *v = f32::NAN,
                1 | 2 => *v = 0.0,
                _ => {}
            }
        }
        for y in 0..mh {
            mixed[y * mw + mw / 3] = 0.0;
        }
        let cal = Domain::Calibrated { gain_e_per_unit: None, ceiling: None };
        let working = to_working_units(&mixed, &cal);
        rows.extend(prep_rows("calibrated", &working, &mixed, mw, mh, None, &cal));
        rows
    }

    /// The pinned rows, keyed `<arch>-<os>` (`std::env::consts`), pasted from the `--nocapture` output of a run on
    /// the released code (456fa4d). A platform with no row checks determinism and prints its row.
    fn pinned_prep_rows() -> Option<&'static [(&'static str, u64)]> {
        match (std::env::consts::ARCH, std::env::consts::OS) {
            ("aarch64", "macos") => Some(&[
                ("mono/background", 0xaaffa6d336929e6d),
                ("mono/noise_map", 0x8b35936eca978baf),
                ("mono/background_only", 0xaaffa6d336929e6d),
                ("mono/noise_scalars", 0x3cb92f0cd3149323),
                ("mono/sky_level", 0x18123d9263f0ac0d),
                ("saturated_block/background", 0x4d308ec2cb7a715e),
                ("saturated_block/noise_map", 0x134a840a92e4affe),
                ("saturated_block/background_only", 0x4d308ec2cb7a715e),
                ("saturated_block/noise_scalars", 0xd88210bcfa4ed934),
                ("saturated_block/sky_level", 0x15c4fbae8d70e30f),
                ("green_phase/background", 0xfd949e971e6b48ee),
                ("green_phase/noise_map", 0x2d357fb846612f0b),
                ("green_phase/background_only", 0xfd949e971e6b48ee),
                ("green_phase/noise_scalars", 0xacdb9fab320a83fa),
                ("green_phase/sky_level", 0x87820c119481cce5),
                ("calibrated/background", 0xa49bda788bc5198e),
                ("calibrated/noise_map", 0xa47eec602e7c6f4d),
                ("calibrated/background_only", 0xa49bda788bc5198e),
                ("calibrated/noise_scalars", 0x4301cfeead5d7ff6),
                ("calibrated/sky_level", 0x0dd53b35f0f7ed92),
            ]),
            // x86_64-linux, GitLab runner linrunner1 (Ubuntu 24.04 container, glibc 2.39), rustafits feat/one-yardstick bb6cc89 through Athenaeum's [patch]: copied from the output of Athenaeum pipeline 548 (job 2386), never computed by hand.
            ("x86_64", "linux") => Some(&[
                ("mono/background", 0xaaffa6d336929e6d),
                ("mono/noise_map", 0x8b35936eca978baf),
                ("mono/background_only", 0xaaffa6d336929e6d),
                ("mono/noise_scalars", 0x3cb92f0cd3149323),
                ("mono/sky_level", 0x18123d9263f0ac0d),
                ("saturated_block/background", 0x4d308ec2cb7a715e),
                ("saturated_block/noise_map", 0x134a840a92e4affe),
                ("saturated_block/background_only", 0x4d308ec2cb7a715e),
                ("saturated_block/noise_scalars", 0xd88210bcfa4ed934),
                ("saturated_block/sky_level", 0x15c4fbae8d70e30f),
                ("green_phase/background", 0xfd949e971e6b48ee),
                ("green_phase/noise_map", 0x2d357fb846612f0b),
                ("green_phase/background_only", 0xfd949e971e6b48ee),
                ("green_phase/noise_scalars", 0xacdb9fab320a83fa),
                ("green_phase/sky_level", 0x87820c119481cce5),
                ("calibrated/background", 0xa49bda788bc5198e),
                ("calibrated/noise_map", 0xa47eec602e7c6f4d),
                ("calibrated/background_only", 0xa49bda788bc5198e),
                ("calibrated/noise_scalars", 0x4301cfeead5d7ff6),
                ("calibrated/sky_level", 0x0dd53b35f0f7ed92),
            ]),
            // x86_64-windows, GitLab runner EVO-X2 (Windows 11, MSVC), rustafits feat/one-yardstick bb6cc89 through Athenaeum's [patch]: copied from the output of Athenaeum pipeline 548 (job 2387; rustafits rows re-printed from its binaries, pipeline 549).
            ("x86_64", "windows") => Some(&[
                ("mono/background", 0xaaffa6d336929e6d),
                ("mono/noise_map", 0x8b35936eca978baf),
                ("mono/background_only", 0xaaffa6d336929e6d),
                ("mono/noise_scalars", 0x3cb92f0cd3149323),
                ("mono/sky_level", 0x18123d9263f0ac0d),
                ("saturated_block/background", 0x4d308ec2cb7a715e),
                ("saturated_block/noise_map", 0x134a840a92e4affe),
                ("saturated_block/background_only", 0x4d308ec2cb7a715e),
                ("saturated_block/noise_scalars", 0xd88210bcfa4ed934),
                ("saturated_block/sky_level", 0x15c4fbae8d70e30f),
                ("green_phase/background", 0xfd949e971e6b48ee),
                ("green_phase/noise_map", 0x2d357fb846612f0b),
                ("green_phase/background_only", 0xfd949e971e6b48ee),
                ("green_phase/noise_scalars", 0xacdb9fab320a83fa),
                ("green_phase/sky_level", 0x87820c119481cce5),
                ("calibrated/background", 0xa49bda788bc5198e),
                ("calibrated/noise_map", 0xa47eec602e7c6f4d),
                ("calibrated/background_only", 0xa49bda788bc5198e),
                ("calibrated/noise_scalars", 0x4301cfeead5d7ff6),
                ("calibrated/sky_level", 0x0dd53b35f0f7ed92),
            ]),
            _ => None,
        }
    }

    #[test]
    fn prep_bits_are_pinned() {
        let rows = prep_all_rows();
        let printed: String = rows
            .iter()
            .map(|(n, d)| format!("                (\"{n}\", {d:#018x}),\n"))
            .collect();
        println!(
            "PIN ROW {}-{}:\n{printed}",
            std::env::consts::ARCH,
            std::env::consts::OS
        );
        match pinned_prep_rows() {
            Some(pin) => {
                assert_eq!(pin.len(), rows.len(), "row count");
                for ((n, d), (pn, pd)) in rows.iter().zip(pin) {
                    assert_eq!(n, pn, "row name");
                    assert_eq!(*d, *pd, "{n}: {d:#018x} != pinned {pd:#018x}");
                }
            }
            None => assert_eq!(rows, prep_all_rows(), "two runs agree"),
        }
    }

    // ---- the E8c tests, rewritten (Task 1) ----------------------------------------------------------------------

    /// A raw-ADU-like plane: a gradient, noise, stars, saturated cores, a dead column, a few NaN and saturated pixels.
    fn scene(w: usize, h: usize, seed: u64) -> Vec<f32> {
        let mut rng = crate::geometry::ransac::SplitMix64(seed);
        let stars: Vec<(f64, f64, f64)> = (0..(w * h / 700).max(3))
            .map(|_| {
                (
                    (rng.next_f64() * w as f64).floor(),
                    (rng.next_f64() * h as f64).floor(),
                    300.0 + (rng.next_f64() * 40_000.0).floor(),
                )
            })
            .collect();
        let mut d = gaussian_field(w, h, &stars, 2.2, 1500.0);
        for y in 0..h {
            for x in 0..w {
                d[y * w + x] += 0.4 * x as f32 + 0.2 * y as f32;
            }
        }
        add_noise(&mut d, 25.0, seed ^ 0x9e37);
        for v in d.iter_mut() {
            *v = v.round().clamp(0.0, 65535.0);
        }
        for y in 0..h {
            d[y * w + w / 3] = 0.0;
        }
        for _ in 0..5 {
            d[(rng.next_f64() * (w * h) as f64) as usize % (w * h)] = f32::NAN;
            d[(rng.next_f64() * (w * h) as f64) as usize % (w * h)] = 65535.0;
        }
        d
    }

    fn assert_bits(a: &[f32], b: &[f32], what: &str) {
        assert_eq!(a.len(), b.len(), "{what}: length");
        for (i, (x, y)) in a.iter().zip(b).enumerate() {
            assert_eq!(
                x.to_bits(),
                y.to_bits(),
                "{what}: differs at {i}: {x} vs {y}"
            );
        }
    }

    /// E8c's sign rule: the preparation reads a median only through `|v - median|`, in which the sign of a zero is
    /// lost, so a median that is a zero compares equal to either zero.
    fn sign_rule(v: f32) -> u32 {
        if v == 0.0 {
            0.0f32.to_bits()
        } else {
            v.to_bits()
        }
    }

    #[test]
    fn histogram_median_equals_quickselect_on_random_samples() {
        let mut rng = crate::geometry::ransac::SplitMix64(7);
        for &n in &[1usize, 2, 3, 4, 10, 11, 257, 5000, 300_000] {
            let v: Vec<f32> = (0..n)
                .map(|_| match (rng.next_f64() * 6.0) as u32 {
                    0 => 0.0,
                    1 => -0.0,
                    2 => (rng.next_f64() * 100.0).floor() as f32,
                    3 => -((rng.next_f64() * 1000.0).floor() as f32) * 0.37,
                    4 => 5.0,
                    _ => (rng.next_f64() * 2000.0) as f32 - 1000.0,
                })
                .collect();
            let mut sorted = v.clone();
            sorted.sort_by(|a, b| a.total_cmp(b));
            for &k in &[0, n / 3, n / 2, n - 1] {
                // the histogram order statistic is the sorted element, bit for bit (the same total order)
                assert_eq!(
                    mrs::kth(&v, k).to_bits(),
                    sorted[k].to_bits(),
                    "n {n} k {k}"
                );
            }
            let mut q = v.clone();
            let quick = crate::processing::stretch::find_median(&mut q);
            assert_eq!(
                sign_rule(mrs::kth(&v, n / 2)),
                sign_rule(quick),
                "n {n} quickselect"
            );
            let mut c = v.clone();
            let released = stats::median_in_place(&mut c);
            assert_eq!(
                mrs::median_exact(&v).to_bits(),
                released.to_bits(),
                "n {n} median"
            );
        }
        assert!(mrs::median_exact(&[]).is_nan());
    }

    #[test]
    fn banded_smoothing_equals_the_whole_plane_smoothing() {
        let mut rng = crate::geometry::ransac::SplitMix64(3);
        for &(w, h) in &[
            (97usize, 83usize),
            (300, 211),
            (40, 33),
            (64, 700),
            (9, 9),
            (5, 40),
        ] {
            let data: Vec<f32> = (0..w * h)
                .map(|_| rng.next_f64() as f32 * 6000.0 - 100.0)
                .collect();
            for (spacing, clamp) in [(1, false), (2, true), (4, true), (8, true), (16, true)] {
                let mut banded = vec![0.0f32; w * h];
                let mut whole = vec![0.0f32; w * h];
                mrs::b3_smooth(&data, w, h, &mut banded, spacing, clamp);
                mrs::b3_smooth_whole_plane(&data, w, h, &mut whole, spacing, clamp);
                assert_bits(&banded, &whole, &format!("{w}x{h} spacing {spacing}"));
            }
        }
    }

    #[test]
    fn mesh_interpolation_equals_the_per_pixel_form() {
        let mut rng = crate::geometry::ransac::SplitMix64(5);
        for &(w, h, cell) in &[
            (700usize, 520usize, 128usize),
            (333, 301, 128),
            (1024, 257, 128),
            (96, 80, 16),
            (130, 130, 128),
            (100, 100, 128),
            (17, 400, 16),
        ] {
            let (nx, ny) = (w.div_ceil(cell), h.div_ceil(cell));
            let grid: Vec<f32> = (0..nx * ny)
                .map(|_| rng.next_f64() as f32 * 4000.0)
                .collect();
            assert_bits(
                &mesh::interpolate_grid_to_map(&grid, nx, ny, w, h, cell),
                &mesh::interpolate_grid_to_map_per_pixel(&grid, nx, ny, w, h, cell),
                &format!("{w}x{h} cell {cell}"),
            );
        }
    }

    #[test]
    fn the_masked_mesh_equals_the_released_bits() {
        let (w, h) = (640, 480);
        let d = scene(w, h, 9);
        let mut rng = crate::geometry::ransac::SplitMix64(12);
        let mut masks: Vec<Vec<bool>> = vec![
            (0..w * h).map(|i| (i % w) % 37 != 5).collect(),
            (0..w * h)
                .map(|i| (i % w) & 1 == 1 && (i / w) & 1 == 0)
                .collect(),
            (0..w * h).map(|_| rng.next_f64() > 0.3).collect(),
        ];
        // one mesh cell fully absent, one almost so (it refuses its own estimate and takes a neighbour's)
        let mut holes: Vec<bool> = vec![true; w * h];
        for y in 128..256 {
            for x in 256..384 {
                holes[y * w + x] = false;
            }
        }
        for y in 256..384 {
            for x in 0..128 {
                holes[y * w + x] = (x + y) % 17 == 0;
            }
        }
        masks.push(holes);
        for (k, m) in masks.iter().enumerate() {
            let nan_copy: Vec<f32> = d
                .iter()
                .zip(m)
                .map(|(&v, &keep)| if keep { v } else { f32::NAN })
                .collect();
            let released =
                crate::analysis::background::estimate_background_mesh(&nan_copy, w, h, 128, true);
            let mine = mesh::estimate_background_mesh(&d, Some(m), w, h, 128, true);
            assert_bits(
                &mine.background,
                released.background_map.as_deref().unwrap(),
                &format!("mask {k} background"),
            );
            assert_bits(
                mine.noise.as_deref().unwrap(),
                released.noise_map.as_deref().unwrap(),
                &format!("mask {k} noise map"),
            );
            // and through the public entry, which also reads the shared mesh in the noise model
            let public = background_mesh(&d, w, h, Some(m), true);
            assert_bits(
                public.background.as_deref().unwrap(),
                &mine.background,
                &format!("mask {k} entry"),
            );
        }
    }

    #[test]
    fn the_prepared_plane_equals_the_released_functions() {
        for (w, h, seed) in [
            (700usize, 520usize, 1u64),
            (333, 301, 2),
            (1024, 257, 3),
            (96, 80, 4),
            (300, 300, 5),
        ] {
            let d = if seed == 5 {
                vec![1234.0f32; w * h]
            } else {
                scene(w, h, seed)
            };
            let mine = background_mesh(&d, w, h, None, true);
            let released =
                crate::analysis::background::estimate_background_mesh(&d, w, h, 128, true);
            assert_bits(
                mine.background.as_deref().unwrap(),
                released.background_map.as_deref().unwrap(),
                "background",
            );
            assert_bits(
                mine.noise.as_deref().unwrap(),
                released.noise_map.as_deref().unwrap(),
                "noise map",
            );
            let raw = crate::analysis::background::estimate_noise_mrs(&d, w, h, MRS_LAYERS);
            assert_eq!(
                mrs::estimate_noise_mrs(&d, w, h, MRS_LAYERS, None).to_bits(),
                raw.to_bits(),
                "mrs {w}x{h}"
            );
            for layers in [1usize, 2, 6] {
                assert_eq!(
                    mrs::estimate_noise_mrs(&d, w, h, layers, None).to_bits(),
                    crate::analysis::background::estimate_noise_mrs(&d, w, h, layers).to_bits(),
                    "mrs {w}x{h} layers {layers}"
                );
            }
            // the residual: the exact medians against the released form (a stratified sample, `median_in_place`)
            let model = mine.background.as_deref().unwrap();
            let mut r: Vec<f32> = Vec::new();
            stats::for_each_stratified(w, h, |i| {
                let (v, l) = (d[i], model[i]);
                if v.is_finite() && l.is_finite() && v != 0.0 && v < l {
                    r.push(l - v);
                }
            });
            let want = (r.len() >= 100).then(|| {
                let m = stats::median_in_place(&mut r);
                (m as f64, N_STAR_FROM_MAD * stats::mad_about(&r, m) as f64)
            });
            let got = background_residual_from(&d, w, h, model, None);
            assert_eq!(
                got.map(|(a, b)| (a.to_bits(), b.to_bits())),
                want.map(|(a, b)| (a.to_bits(), b.to_bits())),
                "residual {w}x{h}"
            );
        }
    }

    #[test]
    fn the_sky_level_reads_the_exact_median() {
        let (w, h) = (700, 520);
        let raw = scene(w, h, 21);
        let cal: Vec<f32> = raw.iter().map(|v| v / 65535.0).collect();
        for (plane, domain) in [
            (
                &raw,
                Domain::RawAdu {
                    clip: 65535.0,
                    full_scale: 65535.0,
                    gain_e_per_adu: None,
                },
            ),
            (
                &cal,
                Domain::Calibrated { gain_e_per_unit: None, ceiling: None },
            ),
        ] {
            let sky = sky_level(plane, w, h, None, &domain, ScaleEstimator::Bwmv);
            let (lo, hi) = match domain {
                Domain::Calibrated { .. } => (f32::NEG_INFINITY, f32::INFINITY),
                Domain::RawAdu { clip, .. } => (1.0, (clip - 1.0) as f32),
            };
            let clipped = stats::clip_sample(&stats::stratified_sample(plane, w, h), lo, hi);
            assert_eq!(
                sky.median.to_bits(),
                (stats::median_of(&clipped) as f64).to_bits()
            );
        }
    }

    /// Athenaeum issue #70: a calibrated plane's sky is the median of every finite sample. On a plane whose sky stands at
    /// 2 ADU under 10 ADU of noise, a sample cut at 0 read about 7; a plane with a sky below 0 reads it below 0.
    #[test]
    fn a_calibrated_sky_takes_the_zeros_and_negatives() {
        let (w, h) = (512, 512);
        let cal = Domain::Calibrated { gain_e_per_unit: None, ceiling: None };
        for adu in [2.0f32, -4.0] {
            let mut d = vec![adu / 65535.0; w * h];
            add_noise(&mut d, 10.0 / 65535.0, 7);
            d[0] = 0.0;
            d[1] = f32::NAN;
            let sky = sky_level(&d, w, h, None, &cal, ScaleEstimator::Bwmv);
            assert_eq!(sky.median, stats::median_of(&stats::stratified_sample(&d, w, h)) as f64);
            assert!((sky.median * 65535.0 - f64::from(adu)).abs() < 0.3, "sky {} ADU for {adu}", sky.median * 65535.0);
            assert!(sky.location == sky.median && sky.scale > 0.0 && sky.noise_scale_low > 0.0);
        }
    }

    /// The released `sky_level` body: the serial `stats` chain the fast one (`sky`) is held to, bit for bit.
    fn sky_level_released(native: &[f32], w: usize, h: usize, domain: &Domain, est: ScaleEstimator) -> SkyLevel {
        let sample = stats::stratified_sample(native, w, h);
        let (lo, hi, noise_lo, noise_hi) = match domain {
            Domain::Calibrated { .. } => (f32::NEG_INFINITY, f32::INFINITY, f32::NEG_INFINITY, f32::INFINITY),
            Domain::RawAdu { clip, .. } => (1.0, (clip - 1.0) as f32, 2.0, (clip - 2.0) as f32),
        };
        let clipped = stats::clip_sample(&sample, lo, hi);
        let (median, mad, median_mean_dev) = if clipped.is_empty() {
            (0.0, 0.0, 0.0)
        } else {
            let m = stats::median_of(&clipped);
            (m as f64, stats::mad_about(&clipped, m) as f64, stats::avg_dev_about(&clipped, m) as f64)
        };
        let ls = stats::location_scale(&clipped, est).unwrap_or(LocationScale { location: median as f32, scale: 0.0 });
        let (noise_scale_low, noise_scale_high) = stats::noise_scale_factors_within(&sample, noise_lo, noise_hi)
            .map(|(a, b)| (a as f64, b as f64))
            .unwrap_or((0.0, 0.0));
        SkyLevel {
            median,
            mad,
            median_mean_dev,
            location: ls.location as f64,
            scale: ls.scale as f64,
            noise_scale_low,
            noise_scale_high,
        }
    }

    fn sky_bits(s: &SkyLevel) -> [u64; 7] {
        [s.median, s.mad, s.median_mean_dev, s.location, s.scale, s.noise_scale_low, s.noise_scale_high].map(f64::to_bits)
    }

    /// The sky statistic gathered and read in parallel is the released serial chain's, bit for bit: raw and calibrated
    /// planes with NaN, zero and saturated pixels, a plane whose sample passes the histogram select's parallel size
    /// (2^18), small and degenerate planes (constant, nothing in range, under 4 and under 8 samples), every estimator,
    /// on 1 and 4 threads.
    #[test]
    fn the_sky_level_is_the_released_chains_bit_for_bit() {
        let raw = Domain::RawAdu { clip: 65535.0, full_scale: 65535.0, gain_e_per_adu: None };
        let cal = Domain::Calibrated { gain_e_per_unit: None, ceiling: None };
        let big = scene(2100, 2100, 41);
        let big_cal: Vec<f32> = big.iter().map(|v| v / 65535.0).collect();
        let small = scene(37, 23, 5);
        // a dark sky: the plane stands around 0, half of it below
        let around_zero: Vec<f32> = small.iter().map(|v| (v - 1000.0) / 65535.0).collect();
        let constant = vec![1234.0f32; 64 * 64];
        let zeros = vec![0.0f32; 64 * 64];
        let mut few = vec![0.0f32; 16 * 16];
        for (k, i) in [0usize, 4, 8, 12, 64 + 1, 64 + 5].into_iter().enumerate() {
            few[i] = 100.0 + 7.0 * k as f32;
        }
        let mut three = vec![f32::NAN; 16 * 16];
        for (k, i) in [0usize, 4, 8].into_iter().enumerate() {
            three[i] = 50.0 + k as f32;
        }
        let cases: [(&str, &[f32], usize, usize, &Domain); 8] = [
            ("around zero", &around_zero, 37, 23, &cal),
            ("big raw", &big, 2100, 2100, &raw),
            ("big calibrated", &big_cal, 2100, 2100, &cal),
            ("small raw", &small, 37, 23, &raw),
            ("constant", &constant, 64, 64, &raw),
            ("zeros", &zeros, 64, 64, &raw),
            ("six samples", &few, 16, 16, &raw),
            ("three samples", &three, 16, 16, &raw),
        ];
        assert!(stats::stratified_sample(&big, 2100, 2100).len() >= 1 << 18, "premise: the parallel select runs");
        for threads in [1, 4] {
            let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build().unwrap();
            for (what, plane, w, h, domain) in cases {
                for est in [ScaleEstimator::Bwmv, ScaleEstimator::Mad, ScaleEstimator::AvgDev] {
                    let fast = pool.install(|| sky_level(plane, w, h, None, domain, est));
                    let released = sky_level_released(plane, w, h, domain, est);
                    assert_eq!(sky_bits(&fast), sky_bits(&released), "{what} {est:?} on {threads} threads: {fast:?} vs {released:?}");
                }
            }
        }
    }
}
