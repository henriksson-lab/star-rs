#![allow(non_snake_case)]
#![allow(non_camel_case_types)]
#![allow(unused_imports)]

use crate::*;

#[doc = "Original `ReadAlign::transformGenome` at STAR/source/ReadAlign_transformGenome.cpp:5. Args: "]
pub fn readalign_transformgenome_l5_readalign_transformgenome(
    read_align: &crate::read_align::ReadAlign,
    map_gen: &crate::genome::Genome,
    tr_mult: &mut [crate::transcript::Transcript],
    out_filter_multimap_nmax: u64,
    max_score: i32,
    out_multimapper_order_random: bool,
    out_sam_mult_nmax_is_limited: bool,
    out_sam_primary_flag: &str,
    rng_mult_order: &crate::std_random::Mt19937,
) -> crate::quantifications::ReadAlignGenomeTransformResult {
    // STAR's C++ does `alignsGenOut.alBest = trBest` (pointer assignment).
    // The Rust port has to copy. Defer the copy past the early-exit check so
    // that reads which skip transformation (the common case when no genome
    // transformation is configured) don't pay for it.
    let mut aligns_gen_out = crate::quantifications::ReadAlignGenomeTransformResult::default();

    if !map_gen.genome_out.conv_yes
        || map_gen.p_ge.transform.type_ == 0
        || read_align.n_tr > out_filter_multimap_nmax
        || read_align.n_tr == 0
    {
        aligns_gen_out.al_best.copy_from(&read_align.tr_best);
        return aligns_gen_out;
    }

    aligns_gen_out.al_best.copy_from(&read_align.tr_best);

    for i_tr in 0..read_align.n_tr as usize {
        // C++: `trBest == trMult[iTr]` (pointer identity).
        let is_best = read_align.tr_mult_best_index == Some(i_tr);
        tr_mult[i_tr].haplo_type = if tr_mult[i_tr].chr < (map_gen.n_chr_real / 2) as u64 {
            1
        } else {
            2
        };

        let mut converted = tr_mult[i_tr].clone();
        if transcript_transformgenome_l4_transcript_transformgenome(
            &tr_mult[i_tr],
            map_gen,
            &mut converted,
        ) {
            if is_best {
                aligns_gen_out.al_best = converted.clone();
            }
            aligns_gen_out.al_mult.push(converted);
        }
    }

    if map_gen.p_ge.transform.type_ == 2 {
        let n_tr1 = aligns_gen_out.al_mult.len();
        let mut keep_tr = vec![true; n_tr1];

        for ia1 in 0..n_tr1 {
            if !keep_tr[ia1] {
                continue;
            }
            for ia2 in ia1 + 1..n_tr1 {
                if !keep_tr[ia1] {
                    continue;
                }

                let a1 = &aligns_gen_out.al_mult[ia1];
                let a2 = &aligns_gen_out.al_mult[ia2];
                // C++ compares `exons[nExons]`, one past the last exon (stale
                // or out of bounds). The intended comparison is the end of the
                // last exon: see core_decisions.md (F14).
                let end_of = |a: &crate::transcript::Transcript| {
                    let e = &a.exons[(a.n_exons as usize).max(1) - 1];
                    e[EX_G].wrapping_add(e[EX_L]).wrapping_sub(e[EX_R])
                };

                if a1.chr == a2.chr
                    && a1.str_ == a2.str_
                    && a1.exons[0][EX_G].wrapping_sub(a1.exons[0][EX_R])
                        == a2.exons[0][EX_G].wrapping_sub(a2.exons[0][EX_R])
                    && end_of(a1) == end_of(a2)
                {
                    let (s1, s2) = (a1.max_score, a2.max_score);
                    aligns_gen_out.al_mult[ia1].haplo_type = 0;
                    aligns_gen_out.al_mult[ia2].haplo_type = 0;
                    if s1 > s2 {
                        keep_tr[ia2] = false;
                    } else {
                        keep_tr[ia1] = false;
                    }
                }
            }
        }

        let mut kept = Vec::new();
        for (ia1, keep) in keep_tr.into_iter().enumerate() {
            if keep {
                kept.push(aligns_gen_out.al_mult[ia1].clone());
            }
        }
        aligns_gen_out.al_mult = kept;
        aligns_gen_out.al_n = aligns_gen_out.al_mult.len() as u64;
    } else {
        aligns_gen_out.al_n = aligns_gen_out.al_mult.len() as u64;
    }

    funprimaryalignmark_l3_funprimaryalignmark(
        &mut aligns_gen_out.al_mult,
        aligns_gen_out.al_n as u64,
        max_score,
        out_multimapper_order_random,
        out_sam_mult_nmax_is_limited,
        out_sam_primary_flag,
        rng_mult_order.clone(),
    );

    aligns_gen_out
}
