use super::*;

/// FITS cards as written, END and padding.
fn header(cards: &[&str]) -> Vec<u8> {
    let mut bytes: Vec<u8> = cards.iter().chain([&"END"]).flat_map(|c| format!("{c:<80}").into_bytes()).collect();
    bytes.resize(bytes.len().div_ceil(2880) * 2880, b' ');
    bytes
}

const PLANE: [&str; 5] = [
    "SIMPLE  =                    T",
    "BITPIX  =                   16",
    "NAXIS   =                    2",
    "NAXIS1  =                    4",
    "NAXIS2  =                    3",
];

fn layout_with(extra: &[&str]) -> Option<Layout> {
    let cards: Vec<&str> = PLANE.iter().chain(extra).copied().collect();
    Layout::read(&mut header(&cards).as_slice())
}

#[test]
fn a_layout_states_the_offset_the_kind_and_the_shape() {
    let want = Layout {
        data_offset: 2880,
        kind: SampleKind::I16Be { bzero: 32768.0, bscale: 1.0 },
        axes: 2,
        width: 4,
        height: 3,
        planes: 1,
    };
    assert_eq!(layout_with(&["BZERO   =                32768"]), Some(want));
    assert_eq!(want.plane_bytes(), 24);
}

/// A structural value that is no number as a whole gives no layout: the whole-frame reader takes the file instead.
#[test]
fn a_header_with_a_broken_number_is_refused() {
    for card in ["BZERO   =              32768 ADU", "BSCALE  = 'one'", "BZERO   =", "NAXIS3  =                    0"] {
        assert_eq!(layout_with(&[card]), None, "{card}");
    }
    assert_eq!(Layout::read(&mut header(&PLANE[..3]).as_slice()), None, "no axes");
    assert_eq!(Layout::read(&mut &b"XISF0100"[..]), None);
}

/// Numbers in every spelling the standard allows, and keywords that only begin like a structural one.
#[test]
fn a_header_is_read_by_whole_keywords_and_whole_numbers() {
    let plane = layout_with(&["BZERO   =                32768"]);
    for cards in [
        &["BZERO   =              3.2768D4 / offset"][..],
        &["BZERO   =             +3.2768E4"],
        &["BZERO   =                32768", "BZERO1  =                  100", "BSCALEX =                    2"],
        &["BZERO   =                32768", "NAXIS11 =                    9", "BITPIXEL=                    8"],
    ] {
        assert_eq!(layout_with(cards), plane, "{cards:?}");
    }
    let cards = PLANE.map(|card| if card.starts_with("NAXIS1") { "NAXIS1  =                1.0E3" } else { card });
    assert_eq!(Layout::read(&mut header(&cards).as_slice()).unwrap().width, 1000);
}

/// Dimensions whose product has no size are refused by every reader, not wrapped (Athenaeum issue #73, Codex r2).
#[test]
fn dimensions_that_overflow_are_refused() {
    let dir = tempfile::tempdir().unwrap();
    let p = dir.path().join("a.fits");
    for [w, h, planes] in [["2", "4611686018427387904", "3"], ["1.0E30", "1.0E30", "1"], ["4", "2305843009213693952", "1"]] {
        let axes = [("NAXIS ", "3"), ("NAXIS1", w), ("NAXIS2", h), ("NAXIS3", planes)].map(|(k, v)| format!("{k}  = {v:>20}"));
        let cards: Vec<&str> = PLANE[..2].iter().copied().chain(axes.iter().map(String::as_str)).collect();
        let bytes = header(&cards);
        assert_eq!(Layout::read(&mut bytes.as_slice()), None, "{axes:?}");
        std::fs::write(&p, bytes).unwrap();
        for refused in [read_stored(&p).map(|_| ()), crate::ImageConverter::read_raw(&p).map(|_| ())] {
            assert!(format!("{:#}", refused.unwrap_err()).contains("too large"), "{axes:?}");
        }
    }
}

/// The whole-frame readers go by the same scan (Athenaeum issue #73, Codex r1).
#[test]
fn an_unrelated_keyword_does_not_move_the_values() {
    let dir = tempfile::tempdir().unwrap();
    let p = dir.path().join("a.fits");
    let cards: Vec<&str> = PLANE.iter().copied().chain(["BZERO   =                32768", "BZERO1  =                  100"]).collect();
    let mut bytes = header(&cards);
    bytes.resize(bytes.len() + 2880, 0);
    std::fs::write(&p, bytes).unwrap();
    assert_eq!(read_stored(&p).unwrap().data, vec![32768.0; 12]);
    let crate::PixelData::Uint16(display) = crate::ImageConverter::read_raw(&p).unwrap().1 else { panic!("unsigned 16-bit") };
    assert_eq!(display, vec![32768; 12]);
}

/// Rows a plane does not have are refused, never read out of the next plane or the padding.
#[test]
fn rows_outside_the_plane_are_refused() {
    let dir = tempfile::tempdir().unwrap();
    let p = dir.path().join("a.fits");
    let cards = [PLANE[0], PLANE[1], "NAXIS   =                    3", PLANE[3], PLANE[4], "NAXIS3  =                    3"];
    let mut bytes = header(&cards);
    bytes.resize(bytes.len() + 2880, 0);
    std::fs::write(&p, bytes).unwrap();
    let reader = Reader::open(&p).unwrap();
    let refused = |plane, y0, len: usize| {
        reader.read_rows(plane, y0, &mut vec![0; len]).err().map(|e| e.kind()) == Some(std::io::ErrorKind::InvalidInput)
    };
    assert!(!refused(2, 0, 3 * 8) && !refused(0, 2, 8) && !refused(0, 3, 0), "rows of the image");
    assert!(refused(0, 2, 2 * 8), "over the end of the plane");
    assert!(refused(3, 0, 8), "a plane it does not have");
    assert!(refused(0, 4, 0) && refused(0, usize::MAX, 8), "a row it does not have");
    assert!(refused(0, 0, 9), "not whole rows");
}

/// A grey XISF with one attached image of `format` samples under `bounds`.
fn write_xisf(path: &Path, format: &str, bounds: &str, n: usize, data: &[u8]) {
    let xml = |at: usize| {
        format!(
            r#"<?xml version="1.0" encoding="UTF-8"?><xisf version="1.0"><Image geometry="{n}:1:1" sampleFormat="{format}" colorSpace="Gray" bounds="{bounds}" location="attachment:{at:08}:{}"/></xisf>"#,
            data.len()
        )
    };
    let at = 16 + xml(0).len();
    let mut bytes = b"XISF0100".to_vec();
    bytes.extend((xml(at).len() as u32).to_le_bytes());
    bytes.extend([0u8; 4]);
    bytes.extend(xml(at).into_bytes());
    bytes.extend(data);
    std::fs::write(path, bytes).unwrap();
}

fn write_xisf_f32(path: &Path, bounds: &str, data: &[f32]) {
    write_xisf(path, "Float32", bounds, data.len(), &data.iter().flat_map(|v| v.to_le_bytes()).collect::<Vec<_>>());
}

/// A float is less its lower bound before it is narrowed; an integer has no `bounds`, and a pair that is no range moves
/// nothing (Athenaeum issue #73, Codex r1).
#[test]
fn only_a_float_xisf_is_less_its_lower_bound_and_in_f64() {
    let dir = tempfile::tempdir().unwrap();
    let p = dir.path().join("a.xisf");
    write_xisf(&p, "Float64", "100000000:100000008", 2, &[1e8f64 + 1.0, 1e8 + 8.0].map(f64::to_le_bytes).concat());
    assert_eq!(read_stored(&p).unwrap().data, [1.0, 8.0]);
    write_xisf_f32(&p, "-1:1", &[-1.0, 0.5]);
    assert_eq!(read_stored(&p).unwrap().data, [0.0, 1.5]);
    write_xisf_f32(&p, "2:1", &[0.25, 0.5]);
    assert_eq!(read_stored(&p).unwrap().data, [0.25, 0.5]);
    write_xisf(&p, "UInt16", "100:65535", 2, &[100u16, 65535].map(u16::to_le_bytes).concat());
    assert_eq!(read_stored(&p).unwrap().data, [100.0, 65535.0]);
}

/// A float XISF is read as stored. The display reader's value goes through x 65535 in f32, so brought back it stands
/// at most 1 ulp away (Athenaeum issue #73).
#[test]
fn a_float_xisf_is_its_stored_f32_within_an_ulp_of_the_display_round_trip() {
    let dir = tempfile::tempdir().unwrap();
    let p = dir.path().join("a.xisf");
    let unit: Vec<f32> = (0..200_000).map(|i| (i as f32 + 0.37) / 200_000.0).collect();
    let counts: Vec<f32> = unit.iter().map(|&v| v * 65535.0).collect();
    for (bounds, hi, data) in [("0:1", 1.0f64, &unit), ("0:65535", 65535.0, &counts)] {
        write_xisf_f32(&p, bounds, data);
        let image = read_stored(&p).unwrap();
        assert!(image.data.iter().zip(data).all(|(a, b)| a.to_bits() == b.to_bits()), "{bounds}: the stored values");
        let crate::PixelData::Float32(display) = crate::ImageConverter::read_raw(&p).unwrap().1 else {
            panic!("the XISF reader returns float")
        };
        let mut moved = 0;
        for (&shown, &stored) in display.iter().zip(&image.data) {
            let back = (f64::from(shown) * hi / 65535.0) as f32;
            let ulps = (i64::from(back.to_bits()) - i64::from(stored.to_bits())).abs();
            assert!(ulps <= 1, "{bounds}: {stored} came back as {back}");
            moved += usize::from(ulps == 1);
        }
        println!("{bounds}: {moved} of {} values came back 1 ulp away", image.data.len());
    }
}

// The decode of each kind, pinned on hand-built bytes (moved from starloom's band reader).

/// `decode` and `decode_run` must agree, sample by sample, over every
/// sample in `bytes` — `decode_run` is the bulk path every production
/// caller reaches through (`decode_frame_into`/`decode_row_into`), so it
/// must never diverge from the scalar path `sample()` uses.
fn assert_decode_and_run_agree(kind: SampleKind, bytes: &[u8], n: usize) {
    let mut run = vec![0f32; n];
    kind.decode_run(bytes, 0, &mut run);
    for i in 0..n {
        assert_eq!(kind.decode(bytes, i), run[i], "decode/decode_run disagree at sample {i}");
    }
}

#[test]
fn u8_applies_bscale_and_bzero() {
    // Non-unity scale AND non-zero offset: dropping either one changes
    // the result, so a lost `bscale` or a lost `bzero` both fail this.
    let kind = SampleKind::U8 { bzero: 1.0, bscale: 2.5 };
    let bytes = [10u8, 20, 30];
    assert_eq!(kind.decode(&bytes, 0), 10.0 * 2.5 + 1.0);
    assert_eq!(kind.decode(&bytes, 1), 20.0 * 2.5 + 1.0);
    assert_eq!(kind.decode(&bytes, 2), 30.0 * 2.5 + 1.0);
    assert_decode_and_run_agree(kind, &bytes, 3);
}

#[test]
fn i16be_negative_stored_value_with_unsigned_convention() {
    // The real unsigned-16 FITS convention: BZERO=32768, BSCALE=1, and
    // the on-disk value is SIGNED, with the negative half of the range
    // representing the upper half of the unsigned range. -500 stored
    // means physical 32268 — a wrong-endian read or a dropped BZERO both
    // fail this.
    let kind = SampleKind::I16Be { bzero: 32768.0, bscale: 1.0 };
    let mut bytes = Vec::new();
    bytes.extend_from_slice(&(-500i16).to_be_bytes());
    bytes.extend_from_slice(&(1000i16).to_be_bytes());
    assert_eq!(kind.decode(&bytes, 0), 32268.0);
    assert_eq!(kind.decode(&bytes, 1), 33768.0);
    assert_decode_and_run_agree(kind, &bytes, 2);
}

#[test]
fn i32be_negative_stored_value() {
    let kind = SampleKind::I32Be { bzero: 7.0, bscale: 3.0 };
    let mut bytes = Vec::new();
    bytes.extend_from_slice(&(-123456i32).to_be_bytes());
    bytes.extend_from_slice(&(654321i32).to_be_bytes());
    assert_eq!(kind.decode(&bytes, 0), -123456.0 * 3.0 + 7.0);
    assert_eq!(kind.decode(&bytes, 1), 654321.0 * 3.0 + 7.0);
    assert_decode_and_run_agree(kind, &bytes, 2);
}

/// The offset is added before the value is narrowed: 2147483647 is no f32 (Athenaeum issue #73, Codex r1).
#[test]
fn i32be_keeps_an_offset_that_is_no_f32() {
    let kind = SampleKind::for_bitpix(32, 2147483647.0, 1.0).unwrap();
    let bytes = (-2147418112i32).to_be_bytes();
    assert_eq!(kind.decode(&bytes, 0), 65535.0);
    assert_decode_and_run_agree(kind, &bytes, 1);
}

#[test]
fn f32be_byte_order_matters() {
    // A value whose big-endian and little-endian byte patterns differ, so
    // a byte-order slip in the decode arm is caught rather than passing
    // by coincidence (a byte-palindromic bit pattern would not catch it).
    // Two distinct samples so `decode_run` is checked over an actual run,
    // not just a single-sample slice.
    let kind = SampleKind::F32Be { bzero: 0.0, bscale: 1.0 };
    let v1: f32 = 12345.625;
    let v2: f32 = -876.5;
    let be1 = v1.to_be_bytes();
    let le1 = v1.to_le_bytes();
    assert_ne!(be1, le1, "test value's BE/LE byte patterns must differ to be a real test");
    let mut bytes = Vec::new();
    bytes.extend_from_slice(&be1);
    bytes.extend_from_slice(&v2.to_be_bytes());
    assert_eq!(kind.decode(&bytes, 0), v1);
    assert_eq!(kind.decode(&bytes, 1), v2);
    assert_decode_and_run_agree(kind, &bytes, 2);
}

#[test]
fn f64be_casts_only_at_the_end() {
    // Catastrophic cancellation: `raw` and `-bzero` are equal to within a
    // residual f32 cannot resolve at this magnitude (f32's spacing at 1e8
    // is 8), so casting each operand to f32 BEFORE adding throws the
    // residual away entirely and gives exactly 0.0. Doing the same
    // subtraction in f64 first keeps the residual, and only THEN casting
    // to f32 preserves it. This is the textbook case for needing the
    // wider type — exactly what BITPIX -64 arithmetic depends on.
    // Verified below rather than hand-computed, so the test cannot be
    // fooled by an arithmetic slip of its own.
    let raw: f64 = 100_000_000.0;
    let bscale: f64 = 1.0;
    let bzero: f64 = -raw + 1e-7;
    let correct = (raw * bscale + bzero) as f32;
    let wrong_early_cast = (raw as f32) * (bscale as f32) + (bzero as f32);
    assert_ne!(
        correct, wrong_early_cast,
        "test input does not discriminate early-cast from late-cast — pick different numbers"
    );
    assert_ne!(correct, 0.0, "the whole point is that the f64 path keeps a nonzero residual");

    // A second, unrelated sample so `decode_run` is checked over an
    // actual multi-sample run, not just a single-sample slice.
    let raw2: f64 = 42.0;
    let expected2 = (raw2 * bscale + bzero) as f32;

    let kind = SampleKind::F64Be { bzero, bscale };
    let mut bytes = Vec::new();
    bytes.extend_from_slice(&raw.to_be_bytes());
    bytes.extend_from_slice(&raw2.to_be_bytes());
    assert_eq!(kind.decode(&bytes, 0), correct);
    assert_eq!(kind.decode(&bytes, 1), expected2);
    assert_decode_and_run_agree(kind, &bytes, 2);
}

#[test]
fn f32le_applies_no_scaling() {
    // A caller's scratch plane (XISF / RGB FITS / nonstandard
    // headers): the spilled data is already physical, little-endian, no
    // BZERO/BSCALE. Confirm the raw value comes back completely
    // unscaled — there is no bzero/bscale field on this variant to drop,
    // so the only way to get this wrong is to apply some anyway.
    // Two samples so `decode_run` is checked over an actual multi-sample
    // run, not just a single-sample slice.
    let kind = SampleKind::F32Le;
    let v1: f32 = -42.5;
    let v2: f32 = 1234.75;
    let mut bytes = Vec::new();
    bytes.extend_from_slice(&v1.to_le_bytes());
    bytes.extend_from_slice(&v2.to_le_bytes());
    assert_eq!(kind.decode(&bytes, 0), v1, "F32Le must not apply any scale/offset");
    assert_eq!(kind.decode(&bytes, 1), v2, "F32Le must not apply any scale/offset");
    assert_decode_and_run_agree(kind, &bytes, 2);
}
