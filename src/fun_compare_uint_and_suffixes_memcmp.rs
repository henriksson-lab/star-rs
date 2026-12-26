#![allow(non_snake_case)]
#![allow(non_camel_case_types)]
#![allow(unused_imports)]

use crate::*;

#[doc = "Original `funCompareUintAndSuffixesMemcmp` at STAR/source/funCompareUintAndSuffixesMemcmp.cpp:7. Args: a: void, b: void"]
pub fn funcompareuintandsuffixesmemcmp_l7_funcompareuintandsuffixesmemcmp(
    a: &[u64],
    b: &[u64],
    g: &[u8],
    l: usize,
) -> i32 {
    if a[0] > b[0] {
        1
    } else if a[0] < b[0] {
        -1
    } else {
        let ia = a[1] as usize;
        let ib = b[1] as usize;
        if l == 0 {
            return if a[1] > b[1] { 1 } else { -1 };
        }
        // C++ memcmp(G+ia, G+ib, L) reads past the buffer when L exceeds what
        // is left. Compare within bounds; past the end behaves like STAR's
        // padding (GENOME_spacingChar).
        let mut comp = 0i32;
        for k in 0..l {
            let ca = g.get(ia.wrapping_add(k)).copied().unwrap_or(GENOME_SPACING_CHAR);
            let cb = g.get(ib.wrapping_add(k)).copied().unwrap_or(GENOME_SPACING_CHAR);
            if ca != cb {
                comp = ca as i32 - cb as i32;
                break;
            }
            if ia.wrapping_add(k) >= g.len() && ib.wrapping_add(k) >= g.len() {
                break;
            }
        }
        if comp != 0 {
            comp
        } else if a[1] > b[1] {
            1
        } else {
            -1
        }
    }
}
