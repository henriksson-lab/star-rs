#![allow(non_snake_case)]
#![allow(non_camel_case_types)]
#![allow(unused_imports)]
use crate::io_utils::CWhitespace;

use crate::*;

#[doc = "Original `SoloFeature::sumThreads` at STAR/source/SoloFeature_sumThreads.cpp:8. Args: "]
pub fn solofeature_sumthreads_l8_solofeature_sumthreads(
    solo_feature: &mut crate::solo_feature::SoloFeature,
    p: &crate::parameters_chimeric::Parameters,
    p_solo: &mut crate::parameters_solo::ParametersSolo,
    read_bar_sum: &mut crate::solo_read_barcode::SoloReadBarcode,
    read_feat_all: &[crate::solo_read_feature::SoloReadFeature],
    stats_all_read_n: u64,
) -> Result<(), String> {
    solo_feature.n_reads_input = stats_all_read_n + 1;
    solo_feature.read_feat_all_len = read_feat_all.len();

    let read_feat_sum = solo_feature
        .read_feat_sum
        .as_mut()
        .expect("SoloFeature::sumThreads requires readFeatSum");

    for read_feat in read_feat_all {
        soloreadfeature_l29_soloreadfeature_addcounts(read_feat_sum, read_feat);
    }

    if !p_solo.cb_wl_yes && p_solo.cb_type_type == 2 && !p_solo.cb_type_str_perm.is_empty() {
        // the records carry provisional --soloCBtype String indices: renumber to first-seen order
        let provisional = std::mem::take(&mut read_feat_sum.cb_read_count_map);
        for (cb, count) in provisional {
            let cb = p_solo.cb_type_final_index(cb)?;
            *read_feat_sum.cb_read_count_map.entry(cb).or_insert(0) += count;
        }
    }

    if !p_solo.cb_wl_yes && solo_feature.feature_type == SOLO_FEATURE_VELOCYTO {
        // a4-1: C++ redefines the global CB list from Velocyto's own reads here, but Velocyto
        // counting indexes it with Gene's readInfo.cb (an index into Gene's list), so the matrix
        // columns went to the wrong cells (upstream bug). Velocyto keeps Gene's list (which the
        // caller leaves in p_solo), as with a whitelist; its reads are counted per Gene CB index.
        // Velocyto CBs that Gene does not have can never be counted (their readInfo.cb is -1).
        let n = p_solo.cb_wl_size as usize;
        read_feat_sum.cb_read_count.clear();
        read_feat_sum.cb_read_count.resize(n, 0);
        for (cb, count) in read_feat_sum.cb_read_count_map.iter() {
            if let Ok(icb) = p_solo.cb_wl[..n.min(p_solo.cb_wl.len())].binary_search(cb) {
                read_feat_sum.cb_read_count[icb] += *count;
            }
        }
        // readBarSum.cbReadCountExact keeps Gene's values (Velocyto does not use it)
    } else if !p_solo.cb_wl_yes {
        p_solo.cb_wl_size = read_feat_sum.cb_read_count_map.len() as u32;
        p_solo.cb_wl.resize(p_solo.cb_wl_size as usize, 0);
        p_solo
            .cb_wl_str
            .resize(p_solo.cb_wl_size as usize, String::new());
        read_feat_sum
            .cb_read_count
            .resize(p_solo.cb_wl_size as usize, 0);
        read_bar_sum
            .cb_read_count_exact
            .resize(p_solo.cb_wl_size as usize, 0);

        if p_solo.cb_type_type == 1 {
            for (icb, (cb, count)) in read_feat_sum.cb_read_count_map.iter().enumerate() {
                p_solo.cb_wl[icb] = *cb;
                p_solo.cb_wl_str[icb] =
                    sequencefuns_l267_convertnuclint64tostring(p_solo.cb_wl[icb], p_solo.cb_l);
                read_feat_sum.cb_read_count[icb] = *count;
                read_bar_sum.cb_read_count_exact[icb] = *count;
            }
        } else if p_solo.cb_type_type == 2 {
            for (icb, (cb, count)) in read_feat_sum.cb_read_count_map.iter().enumerate() {
                let cb_string = usize::try_from(*cb)
                    .ok()
                    .and_then(|i| p_solo.cb_type_strs.get(i))
                    .ok_or_else(|| {
                        format!("Malformed STARsolo feature record: cell barcode string index {cb} is unknown")
                    })?;
                p_solo.cb_wl[icb] = *cb;
                p_solo.cb_wl_str[icb].clone_from(cb_string);
                read_feat_sum.cb_read_count[icb] = *count;
                read_bar_sum.cb_read_count_exact[icb] = *count;
            }
        }

        if p_solo.cb_match_wl.mm1_multi_pc {
            for ii in 0..p_solo.cb_wl_size as usize {
                read_bar_sum.cb_read_count_exact[ii] += 1;
            }
        }
    }

    if p.run_restart_type == 1 {
        // C++ takes the 4th (SJ: 5th) token, which is the gene or cbMatch, not the CB (S-18).
        // Record layout: umi [iRead flag] feature(SJ: start gap) cbMatch cb.
        // (runRestart.type is never set from the command line, in C++ or star-rs.)
        let read_index_yes = usize::try_from(solo_feature.feature_type)
            .ok()
            .and_then(|ft| p_solo.read_index_yes.get(ft).copied())
            .unwrap_or(false);
        let feature_pos = if read_index_yes { 3 } else { 1 };
        let feature_tokens = if solo_feature.feature_type == SOLO_FEATURE_SJ { 2 } else { 1 };
        for (read_feat_i, read_feat) in read_feat_all.iter().enumerate() {
            let mut reader = read_feat.stream_reads.reader()?;
            let mut line1 = String::new();
            let mut line_i = 0usize;
            while reader.next_line(&mut line1)? {
                line_i += 1;
                let line_i = line_i - 1;
                let tokens: Vec<&str> = line1.split_c_whitespace().collect();
                let cb_pos = if tokens.get(feature_pos) == Some(&"-1") {
                    feature_pos + 2
                } else {
                    feature_pos + feature_tokens + 1
                };
                let cb_token = tokens.get(cb_pos).ok_or_else(|| {
                    format!(
                        "Malformed STARsolo restart record: missing cell barcode index in read feature {read_feat_i} line {}",
                        line_i + 1
                    )
                })?;
                let cb1 = cb_token.parse::<usize>().map_err(|_| {
                    format!(
                        "Malformed STARsolo restart record: invalid cell barcode index {cb_token} in read feature {read_feat_i} line {}",
                        line_i + 1
                    )
                })?;
                if cb1 >= read_feat_sum.cb_read_count.len() {
                    return Err(format!(
                        "Malformed STARsolo restart record: cell barcode index {cb1} is outside whitelist"
                    ));
                }
                read_feat_sum.cb_read_count[cb1] += 1;
            }
        }
    }

    solo_feature.n_cb = 0;
    solo_feature.n_reads_mapped = 0;
    for ii in 0..p_solo.cb_wl_size as usize {
        if read_feat_sum.cb_read_count[ii] > 0 {
            solo_feature.n_cb += 1;
            solo_feature.n_reads_mapped += read_feat_sum.cb_read_count[ii] as u64;
        }
    }

    solo_feature
        .ind_cb_wl
        .resize(p_solo.cb_wl_size as usize, u32::MAX);
    solo_feature.ind_cb.resize(solo_feature.n_cb as usize, 0);
    solo_feature.n_cb = 0;
    for ii in 0..p_solo.cb_wl_size as usize {
        if read_feat_sum.cb_read_count[ii] > 0 {
            solo_feature.ind_cb[solo_feature.n_cb as usize] = ii as u32;
            solo_feature.ind_cb_wl[ii] = solo_feature.n_cb;
            solo_feature.n_cb += 1;
        }
    }
    Ok(())
}
