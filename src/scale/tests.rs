use super::*;
use crate::PixelData;

fn card(key: &str, value: impl std::fmt::Display) -> String {
    format!("{:<80}", format!("{key:<8}= {value:>20}"))
}

/// A 2-D FITS: `extra` cards after the axes, `data` big-endian.
fn write_fits(path: &Path, bitpix: i32, w: usize, h: usize, extra: &[(&str, String)], data: &[u8]) {
    let mut cards = vec![card("SIMPLE", "T"), card("BITPIX", bitpix), card("NAXIS", 2), card("NAXIS1", w), card("NAXIS2", h)];
    cards.extend(extra.iter().map(|(k, v)| card(k, v)));
    cards.push(format!("{:<80}", "END"));
    let mut bytes = cards.concat().into_bytes();
    bytes.resize(bytes.len().div_ceil(2880) * 2880, b' ');
    bytes.extend_from_slice(data);
    bytes.resize(bytes.len().div_ceil(2880) * 2880, 0);
    std::fs::write(path, bytes).unwrap();
}

/// A grey XISF with one attached image of `format`, its `bounds` attribute when given, `data` little-endian.
fn write_xisf(path: &Path, format: &str, w: usize, h: usize, bounds: Option<&str>, data: &[u8]) {
    let bounds = bounds.map_or(String::new(), |b| format!(r#" bounds="{b}""#));
    let xml = |at: usize| {
        format!(
            r#"<?xml version="1.0" encoding="UTF-8"?><xisf version="1.0"><Image geometry="{w}:{h}:1" sampleFormat="{format}" colorSpace="Gray"{bounds} location="attachment:{at:08}:{}"/></xisf>"#,
            data.len()
        )
    };
    let at = 16 + xml(0).len();
    let mut bytes = b"XISF0100".to_vec();
    bytes.extend((xml(at).len() as u32).to_le_bytes());
    bytes.extend([0u8; 4]);
    bytes.extend(xml(at).into_bytes());
    bytes.extend_from_slice(data);
    std::fs::write(path, bytes).unwrap();
}

const N: usize = 200;

/// The research's frame: a 14-bit sky of 1000 ± 30 with a 5 x 5 block clipped at 16383.
fn sky14() -> Vec<u32> {
    let mut state = 1u64;
    let mut uniform = || {
        state = state.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
        ((state >> 11) as f64 + 0.5) / (1u64 << 53) as f64
    };
    let mut a: Vec<u32> = (0..N * N)
        .map(|_| {
            let normal = (-2.0 * uniform().ln()).sqrt() * (std::f64::consts::TAU * uniform()).cos();
            (1000.0 + 30.0 * normal).round().max(0.0) as u32
        })
        .collect();
    for y in 50..55 {
        a[y * N + 50..y * N + 55].fill(16383);
    }
    a
}

fn u16_fits(path: &Path, values: impl Iterator<Item = u32>) {
    let data: Vec<u8> = values.flat_map(|v| ((v as i32 - 32768) as i16).to_be_bytes()).collect();
    write_fits(path, 16, N, N, &[("BZERO", "32768".into()), ("BSCALE", "1".into())], &data);
}

fn f32_fits(path: &Path, values: impl Iterator<Item = f32>) {
    let data: Vec<u8> = values.flat_map(f32::to_be_bytes).collect();
    write_fits(path, -32, N, N, &[], &data);
}

fn record(path: &Path) -> (f64, Rule, u8, Option<u16>) {
    let s = of_path(path).unwrap().scale;
    let u = s.unit.unwrap();
    (u.per_sample, u.rule, s.shift, s.ceiling)
}

/// The eight formats of the research (Athenaeum #47, `r47/bits/mk.py`).
#[test]
fn the_eight_formats() {
    let dir = tempfile::tempdir().unwrap();
    let p = dir.path().join("a.fits");
    let a = sky14();
    let int = |bits| Rule::Integer { bits };

    let data: Vec<u8> = a.iter().map(|&v| (v as f64 / 64.25).min(255.0) as u8).collect();
    write_fits(&p, 8, N, N, &[], &data);
    assert_eq!(record(&p), (1.0 / 255.0, int(8), 0, Some(254)));

    u16_fits(&p, a.iter().copied());
    assert_eq!(record(&p), (1.0 / 65535.0, int(16), 0, Some(16383)), "14 bits unshifted");
    u16_fits(&p, a.iter().map(|&v| (v * 4).min(65535)));
    assert_eq!(record(&p), (1.0 / 65535.0, int(16), 2, Some(65532)), "14 bits shifted into 16");

    let data: Vec<u8> = a.iter().flat_map(|&v| (v as i32).to_be_bytes()).collect();
    for extra in [vec![], vec![("DATAMAX", "16383".to_string())]] {
        write_fits(&p, 32, N, N, &extra, &data);
        assert_eq!(record(&p), (1.0 / 65535.0, Rule::Counts32, 0, None), "a 32-bit container of counts");
    }
    // one hot pixel beyond 65535 decides nothing; a frame on the 32-bit scale does
    let data: Vec<u8> =
        a.iter().enumerate().flat_map(|(i, &v)| if i == 7 { 1 << 30 } else { v as i32 }.to_be_bytes()).collect();
    write_fits(&p, 32, N, N, &[], &data);
    assert_eq!(record(&p).1, Rule::Counts32);
    let data: Vec<u8> = a.iter().flat_map(|&v| (v as i32 * 65536).to_be_bytes()).collect();
    write_fits(&p, 32, N, N, &[], &data);
    assert_eq!(record(&p), (1.0 / 4_294_967_295.0, int(32), 0, None));

    f32_fits(&p, a.iter().map(|&v| v as f32));
    assert_eq!(record(&p), (1.0 / 65535.0, Rule::FloatCounts { full_scale: 65535.0 }, 0, None));
    let unit = (1.0, Rule::FloatUnitRange { full_scale: 1.0 }, 0, None);
    f32_fits(&p, a.iter().map(|&v| v as f32 / 65535.0));
    assert_eq!(record(&p), unit);
    f32_fits(&p, a.iter().map(|&v| v as f32 / 16383.0 * 1.6));
    assert_eq!(record(&p), unit);
}

#[test]
fn an_xisf_float_is_read_by_its_bounds() {
    let dir = tempfile::tempdir().unwrap();
    let p = dir.path().join("a.xisf");
    let counts: Vec<u8> = (0..64).flat_map(|i| (i as f32 * 100.0).to_le_bytes()).collect();
    for (bounds, hi) in [("0:1", 1.0), ("0:65535", 65535.0)] {
        write_xisf(&p, "Float32", 8, 8, Some(bounds), &counts);
        let f = of_path(&p).unwrap();
        let want = Unit { per_sample: 1.0 / hi, rule: Rule::Bounds { lo: 0.0, hi } };
        assert_eq!(f.scale.unit, Ok(want), "{bounds}");
    }
    // the stored reader and the record together give the 0-1 value: black is 0, whatever the lower bound
    let signed: Vec<u8> = (0..64).flat_map(|i| (i as f32 / 31.5 - 1.0).to_le_bytes()).collect();
    write_xisf(&p, "Float32", 8, 8, Some("-1:1"), &signed);
    let u = of_path(&p).unwrap().scale.unit.unwrap();
    assert_eq!(u, Unit { per_sample: 0.5, rule: Rule::Bounds { lo: -1.0, hi: 1.0 } });
    let data = crate::stored::read_stored(&p).unwrap().data;
    let value = |i: usize| f64::from(data[i]) * u.per_sample;
    assert_eq!((value(0), value(63)), (0.0, 1.0));
    for bad in ["1:1", "low:high"] {
        write_xisf(&p, "Float32", 8, 8, Some(bad), &counts);
        let f = of_path(&p).unwrap();
        assert!(matches!(f.scale.unit, Err(Untold::BadBounds { .. })), "{bad}: {:?}", f.scale.unit);
    }
    // no bounds: by the values, as a FITS float
    write_xisf(&p, "Float32", 8, 8, None, &counts);
    let f = of_path(&p).unwrap();
    assert_eq!(f.scale.unit.unwrap().rule, Rule::FloatCounts { full_scale: 65535.0 });
    let ints: Vec<u8> = (0..64u16).flat_map(|i| (i * 16).to_le_bytes()).collect();
    write_xisf(&p, "UInt16", 8, 8, None, &ints);
    let f = of_path(&p).unwrap();
    assert_eq!((f.scale.unit.unwrap().rule, f.scale.shift), (Rule::Integer { bits: 16 }, 4));
}

fn facts(encoding: Encoding, w: usize, h: usize) -> Facts {
    Facts { encoding, width: w, height: h, channels: 1, pattern: BayerPattern::None, combined: false }
}

#[test]
fn a_frame_with_no_finite_sample_has_no_unit() {
    let float = facts(Encoding::Float { bounds: None }, 4, 1);
    let s = Scale::of_f32(float, &[f32::NAN, f32::INFINITY, f32::NAN, f32::NEG_INFINITY]);
    assert_eq!(s.unit, Err(Untold::NoFiniteSample));
    assert_eq!(Scale::of_f32(float, &[]).unit, Err(Untold::NoFiniteSample));
    let odd = facts(Encoding::Integer { bits: 64 }, 4, 1);
    assert_eq!(Scale::of_u16(odd, &[1, 2, 3, 4]).unit, Err(Untold::UnsupportedBits(64)));
}

fn of_u16(values: &[u16]) -> (u8, Option<u16>) {
    let s = Scale::of_u16(facts(Encoding::Integer { bits: 16 }, values.len(), 1), values);
    (s.shift, s.ceiling)
}

/// `(level, pixels)` pairs.
fn frame(levels: &[(u16, usize)]) -> Vec<u16> {
    levels.iter().flat_map(|&(v, n)| std::iter::repeat_n(v, n)).collect()
}

#[test]
fn a_ceiling_is_a_pile_up_not_a_tie() {
    let sky = [(498, 40), (499, 90), (500, 120), (501, 90), (502, 40)];
    let with = |top: &[(u16, usize)]| of_u16(&frame(&[&sky[..], top].concat()));
    assert_eq!(with(&[(3000, 2)]), (0, None), "two bright pixels tie by chance");
    assert_eq!(with(&[(3000, 3)]), (0, Some(3000)), "a low ceiling: three alone over the sky");
    assert_eq!(with(&[(503, 12), (504, 9), (505, 5)]), (0, None), "the tail of a bias frame: more just below");
    assert_eq!(with(&[(64242, 1), (65535, 3)]), (0, Some(65535)), "the smallest real clip");
    assert_eq!(with(&[(53967, 1)]), (0, None), "no clip");
    assert_eq!(with(&[(16383, 25)]), (0, Some(16383)));
}

#[test]
fn the_shift_is_the_zero_low_bits_all_samples_share() {
    let shifted = |step: u16, top: u16| of_u16(&frame(&[(100 * step, 9), (101 * step, 9), (103 * step, 9), (top, 1)])).0;
    assert_eq!(shifted(16, 65504), 4);
    assert_eq!(shifted(4, 65532), 2);
    assert_eq!(shifted(1, 65535), 0);
    assert_eq!(shifted(512, 65024), 0, "a step over 8 bits is no camera's");
    assert_eq!(of_u16(&frame(&[(0, 50), (4096, 50)])), (0, None), "two levels say nothing");
    assert_eq!(of_u16(&[7; 100]), (0, None), "a constant frame");
    // negative samples share the low bits too
    let facts = facts(Encoding::Integer { bits: 16 }, 6, 1);
    assert_eq!(Scale::of_f32(facts, &[-32.0, 16.0, 32.0, 48.0, 64.0, -16.0]).shift, 4);
    assert_eq!(Scale::of_f32(facts, &[-3.0, 16.0, 32.0, 48.0, 64.0, -16.0]).shift, 0);
}

#[test]
fn a_master_and_fractions_state_no_shift() {
    let values = frame(&[(1600, 9), (1616, 9), (1632, 9), (65520, 9)]);
    let mut f = facts(Encoding::Integer { bits: 16 }, values.len(), 1);
    assert_eq!(Scale::of_u16(f, &values).shift, 4);
    f.combined = true;
    let s = Scale::of_u16(f, &values);
    assert_eq!((s.shift, s.ceiling, s.unit.is_ok()), (0, None, true));
    f.combined = false;
    let fractions: Vec<f32> = values.iter().map(|&v| f32::from(v) * 0.5 + 0.25).collect();
    assert_eq!(Scale::of_f32(f, &fractions).shift, 0);
    let decoded: Vec<f32> = values.iter().map(|&v| f32::from(v)).collect();
    assert_eq!(Scale::of_f32(f, &decoded), Scale::of_u16(f, &values), "integers decoded to f32");

    for (key, value, want) in
        [("NCOMBINE", "20", true), ("STACKCNT", "1", false), ("IMAGETYP", "Master Dark", true), ("IMAGETYP", "Light Frame", false)]
    {
        assert_eq!(Facts::header_says_combined(|k| (k == key).then_some(value)), want, "{key} {value}");
    }
}

/// Any split into blocks, fed in any order to several accumulators, gives the slice form's record.
#[test]
fn blocks_give_the_slice_forms_record() {
    let (w, h) = (101, 77);
    let ints: Vec<u16> = (0..w * h).map(|i| if i % 97 == 0 { 65520 } else { (i % 50) as u16 * 16 }).collect();
    // green sites (x + y odd on RGGB) near 0.3, the others on a pedestal that must not count
    let floats: Vec<f32> =
        (0..w * h).map(|i| if (i % w + i / w) % 2 == 1 { 0.3 + (i % 13) as f32 * 0.01 } else { 40_000.0 }).collect();
    let mut mosaic = facts(Encoding::Float { bounds: None }, w, h);
    mosaic.pattern = BayerPattern::Rggb;
    let integer = facts(Encoding::Integer { bits: 16 }, w, h);

    let whole_ints = Scale::of_u16(integer, &ints);
    let whole_floats = Scale::of_f32(mosaic, &floats);
    assert_eq!(whole_floats.unit.unwrap().rule, Rule::FloatUnitRange { full_scale: 1.0 });
    assert_eq!((whole_ints.shift, whole_ints.ceiling), (4, Some(65520)));

    for size in [1, 7, 101, 1000, w * h] {
        let mut a = [Accumulator::new(integer), Accumulator::new(integer)];
        let mut b = [Accumulator::new(mosaic), Accumulator::new(mosaic)];
        for k in (0..(w * h).div_ceil(size)).rev() {
            let (lo, hi) = (k * size, ((k + 1) * size).min(w * h));
            a[k % 2].push_u16(lo, &ints[lo..hi]);
            b[k % 2].push_f32(lo, &floats[lo..hi]);
        }
        let [mut x, y] = a;
        x.merge(&y);
        assert_eq!(x.finish(), whole_ints, "blocks of {size}");
        let [mut x, y] = b;
        x.merge(&y);
        assert_eq!(x.finish(), whole_floats, "blocks of {size}");
    }
}

#[test]
fn egain_is_per_sensor_adu() {
    assert_eq!(file_gain(1.6, 4), 0.1);
    assert_eq!(file_gain(1.0, 2), 0.25);
    // no shift, and a step of 2, which is no camera depth
    assert_eq!((file_gain(1.0056, 0), file_gain(1.0, 1)), (1.0056, 1.0));
}

/// Athenaeum issue #70: a master near zero with no stated scale is counts only when, read as the unit range, it would
/// scatter more than the light.
#[test]
fn a_near_zero_master_is_counts_when_it_would_out_scatter_the_light() {
    let light: Vec<f32> = (0..1000).map(|i| 1000.0 + (i % 41) as f32).collect();
    let around_zero = |step: f32| (0..1000).map(|i| ((i % 5) as f32 - 2.0) * step).collect::<Vec<f32>>();
    // half a count of noise: as the unit range it would scatter by a whole frame
    assert_eq!(near_zero_master_is_counts(&around_zero(0.4), 1.0, &light, 65535.0), Some(true));
    // the same noise written in the unit range
    assert_eq!(near_zero_master_is_counts(&around_zero(0.4 / 65535.0), 1.0, &light, 65535.0), Some(false));
    assert_eq!(near_zero_master_is_counts(&[0.0; 16], 1.0, &light, 65535.0), Some(false));
    assert_eq!(near_zero_master_is_counts(&[], 1.0, &light, 65535.0), Some(false));
}

/// A light whose noise is under one step has no scatter to compare with: a master that has some cannot be told.
#[test]
fn a_light_with_no_scatter_tells_nothing_about_a_master_that_has_some() {
    // 8-bit counts: 98 % of the pixels at 20
    let light: Vec<f32> = (0..1000).map(|i| if i % 50 == 0 { 21.0 } else { 20.0 }).collect();
    let master: Vec<f32> = (0..1000).map(|i| (1000 + i % 11) as f32 / 65535.0).collect();
    assert_eq!(near_zero_master_is_counts(&master, 1.0, &light, 255.0), None);
    assert_eq!(near_zero_master_is_counts(&[0.0; 16], 1.0, &light, 255.0), Some(false));
}

#[test]
fn xisf_pixels_and_record_read_one_bounds() {
    let dir = tempfile::tempdir().unwrap();
    let p = dir.path().join("b.xisf");
    let data: Vec<u8> = [1000.0f32; 64].iter().flat_map(|v| v.to_le_bytes()).collect();
    let pixel = || match ImageConverter::read_raw(&p).unwrap().1 {
        PixelData::Float32(v) => v[0],
        PixelData::Uint16(v) => f32::from(v[0]),
    };
    write_xisf(&p, "Float32", 8, 8, Some("0: 65535"), &data);
    assert_eq!(of_path(&p).unwrap().scale.unit.unwrap().rule, Rule::Bounds { lo: 0.0, hi: 65535.0 });
    assert_eq!(pixel(), 1000.0);
    // what does not parse is refused by the record and shown as 0:1
    for bounds in ["0:65535:7", "low:high", "65535"] {
        write_xisf(&p, "Float32", 8, 8, Some(bounds), &data);
        assert!(matches!(of_path(&p).unwrap().scale.unit, Err(Untold::BadBounds { .. })), "{bounds}");
        assert_eq!(pixel(), 1000.0 * 65535.0, "{bounds}");
    }
    write_xisf(&p, "Int32", 8, 8, None, &data);
    assert!(of_path(&p).unwrap_err().to_string().contains("Int32"));
}

/// A negative value with a fraction is no level either: the frame states neither a shift nor a ceiling.
#[test]
fn a_fraction_below_zero_is_a_fraction() {
    let facts = Facts {
        encoding: Encoding::Integer { bits: 16 },
        width: 4,
        height: 2,
        channels: 1,
        pattern: crate::BayerPattern::None,
        combined: false,
    };
    let scale = |values: &[f32]| {
        let mut acc = Accumulator::new(facts);
        acc.push_f32(0, values);
        let s = acc.finish();
        (s.shift, s.ceiling)
    };
    assert_eq!(scale(&[0.0, 0.0, 16.0, 32.0, 48.0, 48.0, 48.0, 48.0]).0, 4);
    assert_eq!(scale(&[-0.5, -1.5, 16.0, 32.0, 48.0, 48.0, 48.0, 48.0]), (0, None));
}
