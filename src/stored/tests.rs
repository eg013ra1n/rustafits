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

/// A card whose value the header parse and the column rule read differently, or that does not parse at all, is no
/// layout: the whole-frame reader takes the file instead.
#[test]
fn a_header_it_cannot_read_one_way_is_refused() {
    for card in ["BZERO   =                1.0D0", "BSCALE  = 'one'", "NAXIS1  =                1.0E3", "NAXIS3  =                    0"] {
        assert_eq!(layout_with(&[card]), None, "{card}");
    }
    assert_eq!(Layout::read(&mut header(&PLANE[..3]).as_slice()), None, "no axes");
    assert_eq!(Layout::read(&mut &b"XISF0100"[..]), None);
}

/// A grey XISF with one attached `Float32` image under `bounds`.
fn write_xisf_f32(path: &Path, bounds: &str, data: &[f32]) {
    let xml = |at: usize| {
        format!(
            r#"<?xml version="1.0" encoding="UTF-8"?><xisf version="1.0"><Image geometry="{}:1:1" sampleFormat="Float32" colorSpace="Gray" bounds="{bounds}" location="attachment:{at:08}:{}"/></xisf>"#,
            data.len(),
            data.len() * 4
        )
    };
    let at = 16 + xml(0).len();
    let mut bytes = b"XISF0100".to_vec();
    bytes.extend((xml(at).len() as u32).to_le_bytes());
    bytes.extend([0u8; 4]);
    bytes.extend(xml(at).into_bytes());
    bytes.extend(data.iter().flat_map(|v| v.to_le_bytes()));
    std::fs::write(path, bytes).unwrap();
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
        assert_eq!(image.bounds, Some((0.0, hi)));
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
