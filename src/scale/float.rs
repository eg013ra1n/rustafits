//! The float half of the scale record: the full scale a float plane's stored values state (Athenaeum #48; moved here from
//! the measurement reader, #70). One rule for the measurement and for [`super::Scale`]: the counts it needs are taken in
//! one pass over any blocks ([`FloatCounts`]), so no rung needs a second look at the plane.
//!
//! The full scale a float plane's STORED values state, and the family they are in (Athenaeum #48; #35 A6-A7, moved from
//! the saturation test to the reader). A FITS float is read as written; an XISF float as the display reader gives it
//! divided by 65535 (after its `bounds` normalization). Counts are exact, over the finite values.
//!
//! - **Family.** `Adu` when more than [`BEYOND_SHARE`] of the present values stand above [`BEYOND_FACTOR`] units; else
//!   `Unit`. No lone pixel moves it.
//! - **Scale.** The first rung `S` of the family's ladder at which the plane is neither beyond `2 S` (more than
//!   [`BEYOND_SHARE`] of the present values above it) nor under its sky ([`ABOVE_SHARE`] or more above `S`). `Unit`
//!   ladder: 1, 2, 4, ... `Adu` ladder: 65535, 131071, 262143, ... (`2^k - 1` as `f32` values, as
//!   `raw_full_scale_norm` reads them). No present value: `Unit`, 1.
//!
//! The values counted are the samples the measurement reads, not the whole frame (Codex r1): a mono plane all of it, a
//! mosaic its green sites, a three-plane file its G plane ([`measured_float_scale`]); a red or blue site on a pedestal
//! of its own does not move the scale of the green sites that are measured. The rung found divides the whole frame.
//!
//! What the rule cannot tell, kept as limits: a unit-range plane with more than 1 in 1000 pixels above two units reads
//! as ADU; a plane in ADU with no more than 1 in 1000 pixels above 2 ADU (a sky at 0, under 1 ADU of noise) reads as unit
//! range.

use rayon::prelude::*;

use crate::processing::cfa::green_parity;
use crate::BayerPattern;

/// ADU scale of 16-bit counts.
const UNIT_SCALE: f32 = 65535.0;

/// A float plane is in ADU when more than this share of its present (finite) values stands above [`BEYOND_FACTOR`] units,
/// and a full-scale candidate `S` is beyond the plane when more than this share stands above `BEYOND_FACTOR × S`: a lone
/// pixel, or a few clipped cores a flat lifted above full scale, move neither (#35 A6, moved to the reader by #48).
pub(crate) const BEYOND_SHARE: f64 = 1e-3;
/// See [`BEYOND_SHARE`].
pub(crate) const BEYOND_FACTOR: f64 = 2.0;
/// A full-scale candidate `S` is also not the plane's when this share or more of its present values stands above `S`
/// itself (#35 A7): the sky cannot stand above full scale, so a plane on a pedestal is not at the scale it sits above.
const ABOVE_SHARE: f64 = 0.5;

/// What a float plane's stored values are in (Athenaeum #48).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum FloatFamily {
    /// The values are in units, the plane's full scale `S` units (1, 2, 4, ...): one unit is 65535 ADU of the camera.
    Unit,
    /// The values are in the camera's own ADU, the plane's full scale `S` ADU (65535, 131071, 262143, ...).
    Adu,
}

impl FloatFamily {
    pub(crate) fn name(self) -> &'static str {
        match self {
            FloatFamily::Unit => "unit",
            FloatFamily::Adu => "adu",
        }
    }
}

/// The family and full scale a float plane's stored values state ([`FloatCounts::scale`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct FloatScale {
    pub family: FloatFamily,
    /// In the family's own units: `Unit` 1, 2, 4, ...; `Adu` 65535, 131071, ...
    pub full_scale: f64,
}

impl FloatScale {
    /// The plane as the reader's usual float: one unit, or 65535 ADU.
    pub(crate) fn is_usual(self) -> bool {
        match self.family {
            FloatFamily::Unit => self.full_scale == 1.0,
            FloatFamily::Adu => self.full_scale == f64::from(UNIT_SCALE),
        }
    }
}

/// The bins of [`FloatCounts`]: four per octave up to 2^128.
const BINS: usize = 129 * 4;

/// The bin of a value of 1 or more. Within the octave `[p, 2p)` the bins end at `p`, `2p - 2`, `2p - 1` and `2p`: every
/// threshold the ladders compare with (`2^m`, `2^k - 1`, `2 (2^k - 1)`, and their `f32` roundings) is a bin's upper end,
/// so the number of values above a threshold is the sum of the bins after its own.
fn bin(v: f64) -> usize {
    let e = ((v.to_bits() >> 52) & 0x7ff) as usize - 1023;
    let p = f64::from_bits(((e + 1023) as u64) << 52);
    let sub = if v == p {
        0
    } else if v <= 2.0 * p - 2.0 {
        1
    } else if v <= 2.0 * p - 1.0 {
        2
    } else {
        3
    };
    e * 4 + sub
}

/// The counts the rule reads, taken block by block and mergeable.
#[derive(Clone)]
pub(crate) struct FloatCounts {
    present: u64,
    bins: Box<[u64; BINS]>,
}

impl Default for FloatCounts {
    fn default() -> Self {
        FloatCounts { present: 0, bins: Box::new([0; BINS]) }
    }
}

impl FloatCounts {
    #[inline]
    pub(crate) fn add(&mut self, v: f32) {
        if v.is_finite() {
            self.present += 1;
            if v > 1.0 {
                self.bins[bin(f64::from(v))] += 1;
            }
        }
    }

    pub(crate) fn merge(&mut self, other: &FloatCounts) {
        self.present += other.present;
        for (a, b) in self.bins.iter_mut().zip(other.bins.iter()) {
            *a += b;
        }
    }

    pub(crate) fn present(&self) -> u64 {
        self.present
    }

    /// Present values above `s`, a threshold of the ladders (1 or more).
    fn above(&self, s: f64) -> u64 {
        self.bins[(bin(s) + 1).min(BINS)..].iter().sum()
    }

    /// Whether the full-scale candidate `s` is not the plane's: more than [`BEYOND_SHARE`] of the present values stand
    /// above `BEYOND_FACTOR x s` (the plane is beyond it), or [`ABOVE_SHARE`] or more stand above it (a pedestal).
    fn rejected(&self, s: f64) -> bool {
        let p = self.present as f64;
        self.above(BEYOND_FACTOR * s) as f64 > BEYOND_SHARE * p
            || (self.present > 0 && self.above(s) as f64 >= ABOVE_SHARE * p)
    }

    /// The family and the first rung of its ladder that the counts do not reject.
    pub(crate) fn scale(&self) -> FloatScale {
        let adu0 = f64::from(UNIT_SCALE);
        if self.present == 0 {
            return FloatScale { family: FloatFamily::Unit, full_scale: 1.0 };
        }
        if self.above(BEYOND_FACTOR) as f64 > BEYOND_SHARE * self.present as f64 {
            if !self.rejected(adu0) {
                return FloatScale { family: FloatFamily::Adu, full_scale: adu0 };
            }
            for k in 17..=127i32 {
                let s = f64::from((2f64.powi(k) - 1.0) as f32);
                if !self.rejected(s) || k == 127 {
                    return FloatScale { family: FloatFamily::Adu, full_scale: s };
                }
            }
            unreachable!("the ladder returns at its last rung")
        }
        if !self.rejected(1.0) {
            return FloatScale { family: FloatFamily::Unit, full_scale: 1.0 };
        }
        for m in 1..=126i32 {
            let s = 2f64.powi(m);
            if !self.rejected(s) || m == 126 {
                return FloatScale { family: FloatFamily::Unit, full_scale: s };
            }
        }
        unreachable!("the ladder returns at its last rung")
    }
}

/// The samples of a block (its first at index `first` of the frame) that the rule counts: a mono plane all of them, a
/// mosaic its green sites, a three-plane frame its G plane.
pub(crate) fn measured_samples<T: Copy>(
    w: usize,
    h: usize,
    channels: usize,
    pattern: BayerPattern,
    first: usize,
    block: &[T],
    mut on: impl FnMut(T),
) {
    if channels == 3 {
        let plane = w * h;
        let lo = plane.saturating_sub(first).min(block.len());
        let hi = (2 * plane).saturating_sub(first).min(block.len());
        block[lo..hi].iter().for_each(|&v| on(v));
        return;
    }
    let Some(g1x) = green_parity(pattern) else {
        block.iter().for_each(|&v| on(v));
        return;
    };
    let w = w.max(1);
    let mut at = 0;
    while at < block.len() {
        let (x, y) = ((first + at) % w, (first + at) / w);
        let run = (w - x).min(block.len() - at);
        // the green sites of row `y` stand at the columns `x` with `(x + y) & 1 == g1x`
        block[at..at + run].iter().skip((g1x + y + x) & 1).step_by(2).for_each(|&v| on(v));
        at += run;
    }
}

/// Samples each parallel piece takes.
const PIECE: usize = 1 << 18;

/// The float scale of the samples a measurement reads, counted without copying the plane (Athenaeum #48, Codex r1): a
/// mono plane all of it, a mosaic its green sites (the sites `green` measures, by the pattern as the reader folded it,
/// in file row order), a three-plane file its G plane. `stored` is the plane as the reader holds it and `unit` what
/// divides a sample back to its stored value (1 for a FITS float, 65535 for an XISF float). The scale found is the
/// frame's: the caller divides the WHOLE frame by it, whatever sites it was counted on.
pub(crate) fn measured_float_scale(
    stored: &[f32],
    unit: f32,
    w: usize,
    h: usize,
    channels: usize,
    pattern: BayerPattern,
) -> FloatScale {
    stored
        .par_chunks(PIECE)
        .enumerate()
        .fold(FloatCounts::default, |mut counts, (k, block)| {
            measured_samples(w, h, channels, pattern, k * PIECE, block, |x| counts.add(x / unit));
            counts
        })
        .reduce(FloatCounts::default, |mut a, b| {
            a.merge(&b);
            a
        })
        .scale()
}

/// [`measured_float_scale`] of a whole mono plane.
#[cfg(test)]
pub(crate) fn float_scale(stored: &[f32]) -> FloatScale {
    measured_float_scale(stored, 1.0, stored.len(), 1, 1, BayerPattern::None)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A float plane of `n` samples: `base` everywhere, then `tail` samples at `top` from the start.
    fn plane_of(n: usize, base: f32, tail: usize, top: f32) -> Vec<f32> {
        let mut v = vec![base; n];
        for x in v.iter_mut().take(tail) {
            *x = top;
        }
        v
    }

    /// Athenaeum #48: the share rule and the two ladders of `float_scale`, counted exactly.
    #[test]
    fn float_scale_reads_the_family_and_the_rung_from_exact_counts() {
        let unit = |s: f64| FloatScale { family: FloatFamily::Unit, full_scale: s };
        let adu = |s: f64| FloatScale { family: FloatFamily::Adu, full_scale: s };
        // exactly 1 in 1000 above two units: unit range; one more: ADU
        assert_eq!(float_scale(&plane_of(1000, 0.1, 1, 3.0)), unit(1.0));
        assert_eq!(float_scale(&plane_of(1000, 0.1, 2, 3.0)), adu(65535.0));
        // a lone pixel, whatever its height
        assert_eq!(float_scale(&plane_of(100_000, 0.1, 1, 1.0e6)), unit(1.0));
        // a plane at one unit and a little, none above two: the Unit ladder's second rung. A plane at three is above two
        // units everywhere: ADU. (The ladder's next rung, 4, is unreachable by the rule: the family needs 1 in 1000 or
        // fewer above two units, and a plane with half of it above two is not in that family.)
        assert_eq!(float_scale(&plane_of(5000, 1.5, 0, 0.0)), unit(2.0));
        assert_eq!(float_scale(&plane_of(5000, 2.0, 0, 0.0)), unit(2.0));
        assert_eq!(float_scale(&plane_of(5000, 3.0, 0, 0.0)), adu(65535.0));
        // a bright sky under one unit and a third of the plane above it keep one unit; half of it above does not
        assert_eq!(float_scale(&plane_of(3000, 0.6, 1000, 1.5)), unit(1.0));
        assert_eq!(float_scale(&plane_of(3000, 0.6, 1501, 1.5)), unit(2.0));
        // the Adu ladder: a pedestal of 65535 ADU, and a plane beyond twice 65535 on more than 1 in 1000
        assert_eq!(float_scale(&plane_of(5000, 40_000.0, 0, 0.0)), adu(65535.0));
        assert_eq!(float_scale(&plane_of(5000, 65_600.0, 0, 0.0)), adu(131_071.0));
        assert_eq!(float_scale(&plane_of(1000, 500.0, 2, 140_000.0)), adu(131_071.0));
        assert_eq!(float_scale(&plane_of(1000, 500.0, 1, 140_000.0)), adu(65535.0), "one pixel beyond twice 65535 is no share");
        assert_eq!(float_scale(&plane_of(5000, 140_000.0, 0, 0.0)), adu(262_143.0));
        // above 2^24 the rung is the f32 of 2^k - 1
        assert_eq!(float_scale(&plane_of(5000, 2.0e7, 0, 0.0)), adu(f64::from((2f64.powi(25) - 1.0) as f32)));
        // not-a-number and infinities are no pixels
        let mut v = plane_of(2000, 0.3, 0, 0.0);
        v[0] = f32::NAN;
        v[1] = f32::INFINITY;
        v[2] = f32::NEG_INFINITY;
        assert_eq!(float_scale(&v), unit(1.0));
        let mut v = plane_of(2000, 40_000.0, 0, 0.0);
        v[0] = f32::NAN;
        v[1] = f32::INFINITY;
        assert_eq!(float_scale(&v), adu(65535.0));
        // no present value
        assert_eq!(float_scale(&[]), unit(1.0));
        assert_eq!(float_scale(&[f32::NAN, f32::INFINITY]), unit(1.0));
    }

    /// Codex r1 P1 (Athenaeum #48): the scale is counted on the samples the measurement reads. A mosaic's green sites
    /// are those of `green_mask` for every pattern, on even and odd sizes, and a mask-free iterator of them is the same
    /// sites; a plane whose green sites stand above one unit and whose red and blue do not is at two units, one whose
    /// red and blue stand above one unit and whose green sites do not is at one; a three-plane file's G plane decides.
    #[test]
    fn the_float_scale_is_counted_on_the_samples_the_measurement_reads() {
        use crate::processing::cfa::green_mask;
        let unit = |s: f64| FloatScale { family: FloatFamily::Unit, full_scale: s };
        for pattern in [BayerPattern::Rggb, BayerPattern::Bggr, BayerPattern::Grbg, BayerPattern::Gbrg] {
            for (w, h) in [(6, 4), (5, 3), (7, 6)] {
                let mask = green_mask(w, h, pattern);
                let plane = |on_green: f32, off_green: f32| -> Vec<f32> {
                    mask.iter().map(|&g| if g { on_green } else { off_green }).collect()
                };
                let what = format!("{pattern:?} {w}x{h}");
                let high_green = plane(1.5, 0.2);
                let high_off = plane(0.2, 1.5);
                if (w * h) % 2 == 0 {
                    assert_eq!(float_scale(&high_off), unit(2.0), "{what}: the whole plane has half above one unit");
                }
                let at = |v: &[f32]| measured_float_scale(v, 1.0, w, h, 1, pattern);
                assert_eq!(at(&high_green), unit(2.0), "{what}: the green sites are all above one unit");
                assert_eq!(at(&high_off), unit(1.0), "{what}: the red and blue sites on a pedestal");
                // the same through an XISF-style plane (x65535, divided back on the fly)
                let xisf: Vec<f32> = high_green.iter().map(|x| x * UNIT_SCALE).collect();
                assert_eq!(measured_float_scale(&xisf, UNIT_SCALE, w, h, 1, pattern), unit(2.0), "{what}: XISF");
                // no pattern: the whole plane
                assert_eq!(
                    measured_float_scale(&high_green, 1.0, w, h, 1, BayerPattern::None),
                    float_scale(&high_green),
                    "{what}: no pattern"
                );
            }
        }
        // three planes: the G plane (the second) decides
        let (w, h) = (4, 4);
        let mut rgb = vec![0.2f32; 3 * w * h];
        rgb[w * h..2 * w * h].fill(1.5);
        assert_eq!(measured_float_scale(&rgb, 1.0, w, h, 3, BayerPattern::None), unit(2.0), "G on a pedestal");
        let mut rgb = vec![1.5f32; 3 * w * h];
        rgb[w * h..2 * w * h].fill(0.2);
        assert_eq!(measured_float_scale(&rgb, 1.0, w, h, 3, BayerPattern::None), unit(1.0), "R and B on a pedestal");
    }
}
