#![allow(non_snake_case)]
#![allow(non_camel_case_types)]
#![allow(unused_imports)]

use crate::*;

#[doc = "Original class `SoloReadFlagClass` at STAR/source/SoloCommon.h:26."]
#[derive(Clone, Debug, Default, PartialEq)]
pub struct SoloReadFlagClass {
    pub flag: u32,
    pub flag_counts:
        std::collections::BTreeMap<u64, [u64; crate::include_define::SOLO_READ_FLAG_N_BITS]>,
    pub flag_counts_no_cb: [u64; crate::include_define::SOLO_READ_FLAG_N_BITS],
}

/// Format a double like C++ `std::ostream << double` with the default flags and precision 6
/// (printf `%g`): 6 significant digits, trailing zeros removed, scientific notation for exponents
/// < -4 or >= 6 with a two-digit exponent. NaN is printed as glibc does on x86-64 for NaNs
/// produced by arithmetic (`-nan`, the default NaN has the sign bit set there); infinities as
/// `inf` / `-inf`.
pub fn solo_format_double(x: f64) -> String {
    const PRECISION: i32 = 6;
    if x.is_nan() {
        return "-nan".to_string();
    }
    if x.is_infinite() {
        return if x > 0.0 { "inf" } else { "-inf" }.to_string();
    }
    if x == 0.0 {
        return if x.is_sign_negative() { "-0" } else { "0" }.to_string();
    }
    // exponent after rounding to PRECISION significant digits
    let sci = format!("{:.*e}", (PRECISION - 1) as usize, x);
    let (mantissa, exp) = sci.split_once('e').unwrap_or((sci.as_str(), "0"));
    let exp: i32 = exp.parse().unwrap_or(0);
    fn strip_zeros(s: &str) -> &str {
        if s.contains('.') {
            s.trim_end_matches('0').trim_end_matches('.')
        } else {
            s
        }
    }
    if (-4..PRECISION).contains(&exp) {
        let fixed = format!("{:.*}", (PRECISION - 1 - exp) as usize, x);
        strip_zeros(&fixed).to_string()
    } else {
        format!(
            "{}e{}{:02}",
            strip_zeros(mantissa),
            if exp < 0 { '-' } else { '+' },
            exp.abs()
        )
    }
}

/// C++ `SoloFeatureTypes::Names`, indexed by feature type.
pub const SOLO_FEATURE_TYPE_NAMES: [&str; 8] = [
    "SJ",
    "Transcript3p",
    "GeneFull",
    "GeneFull_ExonOverIntron",
    "GeneFull_Ex50pAS",
    "Gene",
    "VelocytoSimple",
    "Velocyto",
];
