#![allow(non_snake_case)]
#![allow(non_camel_case_types)]
#![allow(unused_imports)]

use crate::*;

#[doc = "Original `ReadAlign::waspMap` at STAR/source/ReadAlign_waspMap.cpp:3. Args: "]
pub fn readalign_waspmap_l3_readalign_waspmap(
    read_align: &mut crate::read_align::ReadAlign,
    wasp_ra: &mut crate::read_align::ReadAlign,
    p: &crate::parameters_chimeric::Parameters,
    map_gen: &crate::genome::Genome,
    gen_out: Option<&crate::genome::Genome>,
    aligns_gen_out: Option<&mut crate::quantifications::ReadAlignGenomeTransformResult>,
    remap_outcomes: &[crate::quantifications::WaspMapOutcome],
) -> Result<crate::quantifications::WaspMapResult, String> {
    let mut result = crate::quantifications::WaspMapResult::default();

    if !p.wasp_yes {
        read_align.wasp_type = -1;
        result.wasp_type = read_align.wasp_type;
        return Ok(result);
    }

    let mut n_tr1 = read_align.n_tr;
    let mut align1 = read_align.tr_best.clone();
    let mut var1 = &map_gen.var;
    if p.p_ge.transform.out_yes {
        if let Some(gen_out) = gen_out {
            var1 = &gen_out.var;
        }
        if let Some(aligns_gen_out) = aligns_gen_out {
            n_tr1 = aligns_gen_out.al_n as u64;
            // C++: align1 = alignsGenOut.alMult[0]; align1->variationAdjust(...)
            // modifies the output transcript in place.
            if let Some(al) = aligns_gen_out.al_mult.first_mut() {
                if let Some(gen_out) = gen_out {
                    let read_index = if al.str_ == 0 { 0 } else { 2 };
                    transcript_variationadjust_l4_transcript_variationadjust(
                        al,
                        gen_out,
                        &read_align.read1[read_index],
                    );
                }
                align1 = al.clone();
            }
        }
    }

    if align1.var_allele.is_empty() {
        read_align.wasp_type = -1;
        result.wasp_type = read_align.wasp_type;
        return Ok(result);
    } else if n_tr1 > 1 {
        read_align.wasp_type = 2;
        result.wasp_type = read_align.wasp_type;
        return Ok(result);
    } else if align1.var_allele.len() > 10 {
        read_align.wasp_type = 7;
        result.wasp_type = read_align.wasp_type;
        return Ok(result);
    }

    crate::read_align::readalign_ensure_aux_initialized(wasp_ra, read_align, p, map_gen);
    readalign_waspmap_l115_readalign_copyread(wasp_ra, read_align);
    let v_a = align1.var_allele.clone();
    for &a in &v_a {
        if a > 3 {
            read_align.wasp_type = 3;
            result.wasp_type = read_align.wasp_type;
            return Ok(result);
        }
    }

    let mut vv_a: Vec<Vec<u8>> = vec![Vec::new()];
    for _ in &v_a {
        let mut r = Vec::with_capacity(vv_a.len() * 2);
        for x in &vv_a {
            for y in [1_u8, 2_u8] {
                let mut x1 = x.clone();
                x1.push(y);
                r.push(x1);
            }
        }
        vv_a = r;
    }

    for v_a1 in vv_a {
        if v_a1 == v_a {
            continue;
        }

        for iv in 0..v_a1.len() {
            let isnp = align1.var_ind[iv] as usize;
            let allele = v_a1[iv] as usize;
            let mut nt2 = var1.snp.nt[isnp][allele];
            let mut vr = align1.var_read_coord[iv] as i64;
            if align1.str_ == 1 {
                nt2 = 3 - nt2;
                vr = read_align.l_read as i64 - 1 - vr;
            }
            let vr_usize = vr as usize;
            wasp_ra.read1[0][vr_usize] = nt2;
            wasp_ra.read1[1][vr_usize] = 3 - nt2;
            let rev_index = (read_align.l_read as i64 - 1 - vr) as usize;
            wasp_ra.read1[2][rev_index] = 3 - nt2;
        }

        result
            .requests
            .push(crate::quantifications::WaspMapRequest {
                alleles: v_a1.clone(),
                read1: wasp_ra.read1.clone(),
            });

        let (unmap_type2, n_tr2, align2) = if remap_outcomes.is_empty() {
            // C++: waspRA->mapOneRead(); multMapSelect(); mappedFilter();
            readalign_maponeread_l6_readalign_maponeread(wasp_ra, map_gen, p)?;
            wasp_ra.tr_mult_best_index = readalign_multmapselect_inner(
                &mut wasp_ra.n_tr,
                &mut wasp_ra.tr_best,
                wasp_ra.l_read,
                wasp_ra.n_w,
                &wasp_ra.n_win_tr,
                map_gen,
                &mut wasp_ra.tr_all,
                p.out_filter_multimap_score_range,
                p.out_filter_multimap_nmax,
                p.out_multimapper_order_random,
                p.out_sam_mult_nmax_is_limited,
                &p.out_sam_primary_flag,
                &mut wasp_ra.rng_mult_order,
                &mut wasp_ra.tr_mult,
                &mut wasp_ra.tr_mult_origin,
            )?;
            readalign_mappedfilter_l3_readalign_mappedfilter(
                wasp_ra,
                p.out_filter_score_min,
                p.out_filter_score_min_over_lread,
                p.out_filter_match_nmin,
                p.out_filter_match_nmin_over_lread,
                p.out_filter_mismatch_nover_lmax,
                p.out_filter_multimap_nmax,
            );
            if p.p_ge.transform.out_yes {
                let mut tr_mult = std::mem::take(&mut wasp_ra.tr_mult);
                let gen_res = readalign_transformgenome_l5_readalign_transformgenome(
                    wasp_ra,
                    map_gen,
                    &mut tr_mult,
                    p.out_filter_multimap_nmax,
                    wasp_ra.tr_best.max_score,
                    p.out_multimapper_order_random,
                    p.out_sam_mult_nmax_is_limited,
                    &p.out_sam_primary_flag,
                    &wasp_ra.rng_mult_order,
                );
                wasp_ra.tr_mult = tr_mult;
                let al = gen_res.al_mult.first().cloned().unwrap_or_default();
                (wasp_ra.unmap_type, gen_res.al_n, al)
            } else {
                (wasp_ra.unmap_type, wasp_ra.n_tr, wasp_ra.tr_best.clone())
            }
        } else {
            // Pre-computed remapping results (unit tests).
            let Some(outcome) = remap_outcomes.get(result.requests.len() - 1) else {
                return Err("BUG: waspMap: missing remap outcome".to_string());
            };
            let (n_tr2, align2) = if p.p_ge.transform.out_yes {
                if let Some(transformed) = &outcome.transformed {
                    (
                        transformed.al_n as u64,
                        transformed
                            .al_mult
                            .first()
                            .cloned()
                            .unwrap_or_else(|| outcome.align.clone()),
                    )
                } else {
                    (outcome.n_tr, outcome.align.clone())
                }
            } else {
                (outcome.n_tr, outcome.align.clone())
            };
            (outcome.unmap_type, n_tr2, align2)
        };

        if unmap_type2 != -1 {
            read_align.wasp_type = 4;
            result.wasp_type = read_align.wasp_type;
            return Ok(result);
        } else if n_tr2 > 1 {
            read_align.wasp_type = 5;
            result.wasp_type = read_align.wasp_type;
            return Ok(result);
        } else if align2.n_exons != align1.n_exons {
            read_align.wasp_type = 6;
            result.wasp_type = read_align.wasp_type;
            return Ok(result);
        } else {
            for ii in 0..align1.n_exons as usize {
                for jj in 0..=2 {
                    if align1.exons[ii][jj] != align2.exons[ii][jj] {
                        read_align.wasp_type = 6;
                        result.wasp_type = read_align.wasp_type;
                        return Ok(result);
                    }
                }
            }
        }
    }

    read_align.wasp_type = 1;
    result.wasp_type = read_align.wasp_type;
    Ok(result)
}

#[doc = "Original `ReadAlign::copyRead` at STAR/source/ReadAlign_waspMap.cpp:115. Args: r: ReadAlign"]
pub fn readalign_waspmap_l115_readalign_copyread(
    read_align: &mut crate::read_align::ReadAlign,
    r: &crate::read_align::ReadAlign,
) {
    read_align.l_read = r.l_read;
    if read_align.read_length.len() < 2 {
        read_align.read_length.resize(2, 0);
    }
    if read_align.read_length_original.len() < 2 {
        read_align.read_length_original.resize(2, 0);
    }
    read_align.read_length[0] = *r.read_length.first().unwrap_or(&0);
    read_align.read_length[1] = *r.read_length.get(1).unwrap_or(&0);
    read_align.read_length_original[0] = *r.read_length_original.first().unwrap_or(&0);
    read_align.read_length_original[1] = *r.read_length_original.get(1).unwrap_or(&0);
    read_align.read_length_pair_original = r.read_length_pair_original;
    read_align.out_filter_mismatch_nmax_total = r.out_filter_mismatch_nmax_total;
    read_align.read_name = r.read_name.clone();
    read_align.i_read_all = r.i_read_all;
    read_align.read_filter = r.read_filter;
    read_align.read_files_index = r.read_files_index;

    let l_read = r.l_read as usize;
    for ii in 0..=2 {
        read_align.read1[ii].clear();
        read_align.read1[ii].extend_from_slice(&r.read1[ii][..l_read]);
    }
}

pub fn streamfuns_create_dir(path: &str, mode: u32) -> std::io::Result<()> {
    #[cfg(unix)]
    {
        use std::os::unix::fs::DirBuilderExt;
        std::fs::DirBuilder::new().mode(mode).create(path)
    }
    #[cfg(not(unix))]
    {
        let _ = mode;
        std::fs::create_dir(path)
    }
}
