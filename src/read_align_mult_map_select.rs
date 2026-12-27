#![allow(non_snake_case)]
#![allow(non_camel_case_types)]
#![allow(unused_imports)]

use crate::*;

#[doc = "Original `ReadAlign::multMapSelect` at STAR/source/ReadAlign_multMapSelect.cpp:8. Args: "]
pub fn readalign_multmapselect_l8_readalign_multmapselect(
    read_align: &mut crate::read_align::ReadAlign,
    map_gen: &crate::genome::Genome,
    tr_all: &[Vec<crate::transcript::Transcript>],
    out_filter_multimap_score_range: i32,
    out_filter_multimap_nmax: u64,
    out_multimapper_order_random: bool,
    out_sam_mult_nmax_is_limited: bool,
    out_sam_primary_flag: &str,
) -> Result<Vec<crate::transcript::Transcript>, String> {
    let mut tr_mult = Vec::new();
    let mut tr_all = tr_all.to_vec();
    let res = readalign_multmapselect_inner(
        &mut read_align.n_tr,
        &mut read_align.tr_best,
        read_align.l_read,
        read_align.n_w,
        &read_align.n_win_tr,
        map_gen,
        &mut tr_all,
        out_filter_multimap_score_range,
        out_filter_multimap_nmax,
        out_multimapper_order_random,
        out_sam_mult_nmax_is_limited,
        out_sam_primary_flag,
        &mut read_align.rng_mult_order,
        &mut tr_mult,
        &mut read_align.tr_mult_origin,
    );
    read_align.tr_mult_best_index = res?;
    Ok(tr_mult)
}

/// `MAX_N_MULTMAP` in IncludeDefine.h.
const MAX_N_MULTMAP_CPP: usize = 100_000;

/// Identity test for "this trAll entry is the object trBest points to" in C++.
/// Rust keeps `tr_best` as a copy, so compare the fields that identify an
/// alignment (primary/ro/c fields are written later and are ignored).
fn same_alignment(a: &crate::transcript::Transcript, b: &crate::transcript::Transcript) -> bool {
    a.max_score == b.max_score
        && a.g_start == b.g_start
        && a.g_length == b.g_length
        && a.r_start == b.r_start
        && a.r_length == b.r_length
        && a.str_ == b.str_
        && a.n_exons == b.n_exons
        && a.exons[..a.n_exons as usize] == b.exons[..b.n_exons as usize]
}

/// `ReadAlign::multMapSelect` on the fields of a ReadAlign.
///
/// In C++ `trMult[]` and `trBest` are pointers into `trAll`, so every field
/// multMapSelect writes (Chr/Str/roStr/roStart/cStart/primaryFlag) is visible
/// through `trAll` and `trBest` too. Here `tr_mult` holds copies; the writes
/// are mirrored back into `tr_all` and `tr_best`. Returns the index in
/// `tr_mult` of the alignment `trBest` points to (C++ pointer identity).
pub fn readalign_multmapselect_inner(
    n_tr_out: &mut u64,
    tr_best: &mut crate::transcript::Transcript,
    l_read: u64,
    n_w: u64,
    n_win_tr_all: &[u64],
    map_gen: &crate::genome::Genome,
    tr_all: &mut [Vec<crate::transcript::Transcript>],
    out_filter_multimap_score_range: i32,
    out_filter_multimap_nmax: u64,
    out_multimapper_order_random: bool,
    out_sam_mult_nmax_is_limited: bool,
    out_sam_primary_flag: &str,
    rng_mult_order: &mut crate::std_random::Mt19937,
    tr_mult: &mut Vec<crate::transcript::Transcript>,
    origin: &mut Vec<(usize, usize)>,
) -> Result<Option<usize>, String> {
    *n_tr_out = 0;
    origin.clear();
    if n_w == 0 {
        tr_mult.truncate(0);
        return Ok(None);
    }

    let mut max_score = -10 * l_read as i32;
    for iw in 0..n_w as usize {
        if max_score < tr_all[iw][0].max_score {
            max_score = tr_all[iw][0].max_score;
        }
    }

    if max_score != tr_best.max_score {
        return Err("BUG: maxScore!=trBest->maxScore in multMapSelect".to_string());
    }

    // trBest always points to trAll[iW][0] of a window with the top score;
    // fall back to the first such window if no exact match is found.
    let best_win = (0..n_w as usize)
        .find(|&iw| same_alignment(&tr_all[iw][0], tr_best))
        .or_else(|| (0..n_w as usize).find(|&iw| tr_all[iw][0].max_score == max_score));

    // origin[k] = (iW, iTr) of the trAll entry trMult[k] points to (kept for
    // the C++ pointer-identity test in chimericDetectionOld).
    let mut selected = 0usize;
    for iw in 0..n_w as usize {
        let n_win_tr = (n_win_tr_all.get(iw).copied().unwrap_or(0) as usize).min(tr_all[iw].len());
        for itr in 0..n_win_tr {
            if tr_all[iw][itr].max_score + out_filter_multimap_score_range >= max_score {
                if selected == MAX_N_MULTMAP_CPP {
                    return Err("EXITING: Fatal ERROR: number of alignments exceeds MAX_N_MULTMAP, increase it and re-compile STAR".to_string());
                }
                if selected == tr_mult.len() {
                    tr_mult.push(crate::transcript::Transcript::default());
                }
                tr_all[iw][itr].chr = tr_all[iw][0].chr;
                tr_all[iw][itr].str_ = tr_all[iw][0].str_;
                tr_all[iw][itr].ro_str = tr_all[iw][0].ro_str;
                tr_mult[selected].copy_from(&tr_all[iw][itr]);
                origin.push((iw, itr));
                selected += 1;
                *n_tr_out += 1;
            }
        }
    }
    tr_mult.truncate(selected);
    if let Some(bw) = best_win {
        let src = &tr_all[bw][0];
        tr_best.chr = src.chr;
        tr_best.str_ = src.str_;
        tr_best.ro_str = src.ro_str;
    }
    let mut best_index = best_win.and_then(|bw| origin.iter().position(|&o| o == (bw, 0)));
    if *n_tr_out > out_filter_multimap_nmax || *n_tr_out == 0 {
        return Ok(best_index);
    }

    for tr in tr_mult.iter_mut() {
        tr.ro_start = if tr.ro_str == 0 {
            tr.r_start
        } else {
            l_read.wrapping_sub(tr.r_start).wrapping_sub(tr.r_length)
        };
        tr.c_start = tr.g_start.wrapping_sub(map_gen.chr_start[tr.chr as usize]);
    }

    let n_tr = *n_tr_out as usize;
    if n_tr == 1 {
        tr_mult[0].primary_flag = true;
    } else {
        let mut nbest = 0usize;
        let mut swap = |tr_mult: &mut Vec<crate::transcript::Transcript>, a: usize, b: usize| {
            tr_mult.swap(a, b);
            origin.swap(a, b);
        };
        if out_multimapper_order_random || out_sam_mult_nmax_is_limited {
            for itr in 0..n_tr {
                if tr_mult[itr].max_score == max_score {
                    swap(tr_mult, itr, nbest);
                    nbest += 1;
                }
            }
        }

        if out_multimapper_order_random {
            // Fisher-Yates shuffle, separately for the best and the rest.
            for itr in (1..nbest).rev() {
                let rand1 = (rng_mult_order.uniform_real_0_1() * itr as f64 + 0.5) as usize;
                swap(tr_mult, itr, rand1);
            }
            for itr in (1..(n_tr - nbest)).rev() {
                let rand1 = (rng_mult_order.uniform_real_0_1() * itr as f64 + 0.5) as usize;
                swap(tr_mult, nbest + itr, nbest + rand1);
            }
        }
        best_index = best_win.and_then(|bw| origin.iter().position(|&o| o == (bw, 0)));

        if out_sam_primary_flag == "AllBestScore" {
            for itr in 0..n_tr {
                if tr_mult[itr].max_score == max_score {
                    tr_mult[itr].primary_flag = true;
                }
            }
        } else if out_multimapper_order_random || out_sam_mult_nmax_is_limited {
            tr_mult[0].primary_flag = true;
        } else if let Some(bi) = best_index {
            // old way: trBest->primaryFlag=true
            tr_mult[bi].primary_flag = true;
        }
    }

    // Mirror the writes C++ makes through the trMult pointers.
    for (k, &(iw, itr)) in origin.iter().enumerate() {
        let t = &tr_mult[k];
        let dst = &mut tr_all[iw][itr];
        dst.ro_start = t.ro_start;
        dst.c_start = t.c_start;
        dst.primary_flag = t.primary_flag;
    }
    if let Some(bi) = best_index {
        let t = &tr_mult[bi];
        tr_best.ro_start = t.ro_start;
        tr_best.c_start = t.c_start;
        tr_best.primary_flag = t.primary_flag;
    } else {
        tr_best.ro_start = if tr_best.ro_str == 0 {
            tr_best.r_start
        } else {
            l_read.wrapping_sub(tr_best.r_start).wrapping_sub(tr_best.r_length)
        };
        tr_best.c_start = tr_best.g_start.wrapping_sub(map_gen.chr_start[tr_best.chr as usize]);
    }

    Ok(best_index)
}
