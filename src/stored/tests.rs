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
