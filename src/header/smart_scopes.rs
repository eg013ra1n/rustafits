//! What smart telescopes leave out of their FITS headers and state elsewhere (issue #145): a DWARF light has no
//! `IMAGETYP`, a Seestar S50 Pro frame no `INSTRUME`. Athenaeum's
//! `athenaeum-fits/src/fits_parser/smart_scopes.rs`, bodies and tests unchanged.

use super::keys::HeaderKeyMap;
use std::path::Path;

fn stated<'a>(keys: &'a HeaderKeyMap, key: &str) -> Option<&'a str> {
    keys.get(key).map(str::trim).filter(|v| !v.is_empty())
}

/// A light frame of a DWARF telescope (`ORIGIN = 'DWARFLAB'`), as the file came from it.
///
/// Its header has no type, and nothing says that those of its darks, flats, biases and stacks do, so the file's name decides:
/// `M 17_60s60_Duo-Band_20250523-031603960_15C.fits` (target, exposure and gain, filter, time, temperature; `failed_` in
/// front when the telescope did not stack the frame). Its other files are named `raw_15s_60_0000_…_22C`,
/// `dark_exp_15.000000_gain_60_bin_1_…`, `bias_gain_2_bin_1`, `stacked-16_…` (no temperature) and `stacked`. A file with
/// another name, a header with a type of its own and a `RESTACK` (Mega Stack) result are not named lights.
///
/// Sources: DWARFLAB, "Get to Know the Files Stored in DWARF 3" and "… in DWARF mini" (help.dwarflab.com); the individual
/// darks: github.com/stevejcl/dwarfium-scope-archive, `api/dark_library_legacy.py`; frames of a DWARF III and a mini.
pub(super) fn is_dwarf_light(keys: &HeaderKeyMap, path: &Path) -> bool {
    stated(keys, "ORIGIN") == Some("DWARFLAB")
        && stated(keys, "IMAGETYP").is_none()
        && stated(keys, "FRAME").is_none()
        && stated(keys, "RESTACK").is_none_or(|v| v == "0")
        && !path.components().any(|c| c.as_os_str() == "CALI_FRAME" || c.as_os_str() == "DWARF_DARK")
        && path.file_stem().and_then(|s| s.to_str()).is_some_and(is_dwarf_light_name)
}

fn is_dwarf_light_name(stem: &str) -> bool {
    let digits = |s: &str, n: usize| s.len() == n && s.bytes().all(|b| b.is_ascii_digit());
    let mut parts = stem.rsplit('_');
    let temperature = parts.next().and_then(|t| t.strip_suffix('C')).is_some_and(|t| t.parse::<i32>().is_ok());
    let time = parts.next().and_then(|t| t.split_once('-')).is_some_and(|(d, t)| digits(d, 8) && digits(t, 9));
    // what is left ends in the filter; the exposure stands after the target, which may hold a `_` too
    let exposure = parts.any(|p| {
        p.split_once('s').is_some_and(|(s, gain)| s.parse::<f64>().is_ok() && gain.parse::<u32>().is_ok())
    });
    temperature && time && exposure && parts.next().is_some() && !stem.starts_with("stacked")
}

/// The camera of a Seestar frame without `INSTRUME`: the model in `CREATOR` (`'ZWO Seestar S50 Pro'`), spelled as the
/// models that do write `INSTRUME` spell it (`Seestar S50`). Only for a Seestar: other programs write their own name into
/// `CREATOR` (ASIAIR, Sequence Generator Pro).
pub(super) fn seestar_camera(keys: &HeaderKeyMap) -> Option<&str> {
    stated(keys, "CREATOR")?.strip_prefix("ZWO ").filter(|model| model.starts_with("Seestar"))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn keys(pairs: &[(&str, &str)]) -> HeaderKeyMap {
        HeaderKeyMap::from_first_wins(pairs.iter().map(|(k, v)| (k.to_string(), v.to_string())))
    }

    #[test]
    fn a_dwarf_light_is_told_by_its_name() {
        let dwarf = keys(&[("ORIGIN", "DWARFLAB"), ("RESTACK", "0")]);
        let light = |name: &str| is_dwarf_light(&dwarf, Path::new(name));
        for name in [
            "M 17_60s60_Duo-Band_20250523-031603960_15C.fits",
            "HD 23630_15s60_Astro_20261030-210735981_23C.fits",
            "failed_HD 23630_15s60_Astro_20261030-210619098_23C.fits",
            "M 31_180s140_HO_20261104-223146508_-5C.fits",
            "my_target(1)_0.5s0_VIS_20261104-223146508_7C.fits",
        ] {
            assert!(light(name), "{name}");
        }
        for name in [
            // darks, flats and biases
            "dark_exp_15.000000_gain_60_bin_1_38C_stack_10.fits",
            "dark_exp_15.0_gain_80_bin_1_14C.fits",
            "raw_15s_60_0000_20251118-064019594_22C.fits",
            "raw_15s_60_0000.fits",
            "flat_gain_2_bin_1_ir_1.fits",
            "bias_gain_2_bin_1.fits",
            "CALI_FRAME/dark/M 17_60s60_Astro_20250523-031603960_15C.fits",
            "DWARF_DARK/tele/M 17_60s60_Astro_20250523-031603960_15C.fits",
            // stacks
            "stacked-16_HD 23630_15s60_Astro_20261030-211015814.fits",
            "stacked-16_HD 23630_15s60_Astro_20261030-211015814_23C.fits",
            "stacked.fits",
            // no telling
            "0001.fits",
            "60s60_Astro_20250523-031603960_15C.fits",
            "M 17_60s60_Duo-Band_20250523-031603960_15C_c.fits",
        ] {
            assert!(!light(name), "{name}");
        }
    }

    #[test]
    fn the_header_of_a_dwarf_frame_has_the_first_word() {
        let name = Path::new("M 17_60s60_Duo-Band_20250523-031603960_15C.fits");
        let origin = ("ORIGIN", "DWARFLAB");
        assert!(is_dwarf_light(&keys(&[origin, ("IMAGETYP", "  ")]), name));
        for pairs in [
            &[][..],
            &[("ORIGIN", "Another")],
            &[origin, ("RESTACK", "1")],
            &[origin, ("IMAGETYP", "Dark")],
            &[origin, ("IMAGETYP", "Something")],
            &[origin, ("FRAME", "Flat")],
        ] {
            assert!(!is_dwarf_light(&keys(pairs), name), "{pairs:?}");
        }
    }

    #[test]
    fn only_a_seestar_is_named_by_creator() {
        for (creator, camera) in [
            ("ZWO Seestar S50 Pro", Some("Seestar S50 Pro")),
            (" ZWO Seestar S30 ", Some("Seestar S30")),
            ("ZWO ASIAIR Plus", None),
            ("ASIAIR PRO", None),
            ("ZWO 2600AIR", None),
            ("Sequence Generator Pro v4", None),
        ] {
            assert_eq!(seestar_camera(&keys(&[("CREATOR", creator)])), camera, "{creator}");
        }
    }
}
