#![allow(non_snake_case)]
#![allow(non_camel_case_types)]
#![allow(unused_imports)]

use crate::*;

#[doc = "Original `ReadAlign::quantTranscriptome` at STAR/source/ReadAlign_quantTranscriptome.cpp:7. Args: Tr: Transcriptome, nAlignG: uint, alignG: Transcript, alignT: Transcript"]
pub fn readalign_quanttranscriptome_l7_readalign_quanttranscriptome(
    read_align: &crate::read_align::ReadAlign,
    p: &crate::parameters_chimeric::Parameters,
    map_gen: &crate::genome::Genome,
    transcriptome: &crate::transcriptome::Transcriptome,
    align_g: &[crate::transcript::Transcript],
    primary_pick_fraction: f64,
) -> crate::quantifications::QuantTranscriptomeResult {
    let mut align_t = Vec::<crate::transcript::Transcript>::new();
    let mut n_align_t = 0_u64;

    for align1_in in align_g {
        if !p.quant_tr_sam_indel && (align1_in.n_del > 0 || align1_in.n_ins > 0) {
            continue;
        }
        if !p.quant_tr_sam_single_end
            && p.read_nmates == 2
            && align1_in.exons[0][EX_IFRAG]
                == align1_in.exons[align1_in.n_exons as usize - 1][EX_IFRAG]
        {
            continue;
        }

        let mut align2_storage;
        let align1 = if !p.quant_tr_sam_soft_clip {
            let mut n_mm1 = 0_u64;
            let r = if align1_in.ro_str == 0 {
                &read_align.read1[0]
            } else {
                &read_align.read1[2]
            };
            align2_storage = align1_in.clone();

            for iab in 0..align2_storage.n_exons as usize {
                let mut left1 = 0_u64;
                let mut right1 = 0_u64;
                if iab == 0 {
                    left1 = align2_storage.exons[iab][EX_R];
                } else if align2_storage.canon_sj[iab - 1] == -3 {
                    left1 = align2_storage.exons[iab][EX_R]
                        .saturating_sub(
                            read_align.read_length
                                [align2_storage.exons[iab - 1][EX_IFRAG] as usize],
                        )
                        .saturating_sub(1);
                }

                if iab == align2_storage.n_exons as usize - 1 {
                    right1 = read_align
                        .l_read
                        .saturating_sub(align2_storage.exons[iab][EX_R])
                        .saturating_sub(align2_storage.exons[iab][EX_L]);
                } else if align2_storage.canon_sj[iab] == -3 {
                    right1 = read_align.read_length[align2_storage.exons[iab][EX_IFRAG] as usize]
                        .saturating_sub(align2_storage.exons[iab][EX_R])
                        .saturating_sub(align2_storage.exons[iab][EX_L]);
                }

                // Genome reads before G[0] / past the end hit STAR's spacer
                // padding (value 5, never counted as mismatch): docs D1.
                let ex_r = align2_storage.exons[iab][EX_R] as i64;
                let ex_g = align2_storage.exons[iab][EX_G] as i64;
                let ex_l = align2_storage.exons[iab][EX_L] as i64;
                let read_base = |i: i64| -> u8 {
                    if i < 0 {
                        MARK_FRAG_SPACER_BASE
                    } else {
                        r.get(i as usize).copied().unwrap_or(MARK_FRAG_SPACER_BASE)
                    }
                };
                for b in 1..=left1 as i64 {
                    let r1 = read_base(ex_r - b);
                    let g1 = crate::suffix_array_funs::genome_base_padded(&map_gen.g, ex_g - b);
                    if r1 != g1 && r1 < 4 && g1 < 4 {
                        n_mm1 += 1;
                    }
                }
                for b in 0..right1 as i64 {
                    let r1 = read_base(ex_r + ex_l + b);
                    let g1 =
                        crate::suffix_array_funs::genome_base_padded(&map_gen.g, ex_g + ex_l + b);
                    if r1 != g1 && r1 < 4 && g1 < 4 {
                        n_mm1 += 1;
                    }
                }
                // C++ uint arithmetic: a start extended before the genome start
                // wraps and then matches no transcript.
                align2_storage.exons[iab][EX_R] =
                    align2_storage.exons[iab][EX_R].wrapping_sub(left1);
                align2_storage.exons[iab][EX_G] =
                    align2_storage.exons[iab][EX_G].wrapping_sub(left1);
                align2_storage.exons[iab][EX_L] =
                    align2_storage.exons[iab][EX_L].wrapping_add(left1.wrapping_add(right1));
            }

            if align2_storage.n_mm + n_mm1
                > read_align
                    .out_filter_mismatch_nmax_total
                    .min((p.out_filter_mismatch_nover_lmax * (read_align.l_read - 1) as f64) as u64)
            {
                continue;
            }
            &mut align2_storage
        } else {
            align2_storage = align1_in.clone();
            &mut align2_storage
        };

        // C++ quantAlign(*align1, alignT+nAlignT): projections of every genomic
        // alignment are appended after the previous ones.
        let mut projections = Vec::new();
        let added = transcriptome_quantalign_l91_transcriptome_quantalign(
            transcriptome,
            align1,
            &mut projections,
        );
        projections.truncate(added as usize);
        align_t.extend(projections);
        n_align_t += added as u64;
    }

    let mut bam_requests = Vec::new();
    if p.quant_tr_sam_bam_yes && n_align_t > 0 {
        let n_align_t_requested = n_align_t as usize;
        let n_align_t_available = align_t.len().min(n_align_t_requested);
        let mut primary_index = (primary_pick_fraction * n_align_t_available as f64) as usize;
        if primary_index >= n_align_t_available {
            primary_index = n_align_t_available - 1;
        }
        align_t[primary_index].primary_flag = true;

        for iatr in 0..n_align_t_available {
            bam_requests.push(crate::quantifications::QuantTranscriptomeBamRequest {
                transcript: align_t[iatr].clone(),
                n_align_t,
                i_align_t: iatr as u64,
            });
        }
    }

    crate::quantifications::QuantTranscriptomeResult {
        n_align_t,
        align_t,
        bam_requests,
    }
}
