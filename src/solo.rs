#![allow(non_snake_case)]
#![allow(non_camel_case_types)]
#![allow(unused_imports)]

use crate::*;

#[doc = "Original class `Solo` at STAR/source/Solo.h:11."]
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Solo {
    pub p_solo: ParametersSolo,
    pub solo_feat: Vec<SoloFeature>,
    pub read_bar_sum: Option<SoloReadBarcode>,
}

#[doc = "Original `Solo::Solo` at STAR/source/Solo.cpp:5. Args: RAchunkIn: ReadAlignChunk, Pin: Parameters, inTrans: Transcriptome"]
pub fn solo_l5_solo_solo(
    p: &crate::parameters_chimeric::Parameters,
    trans: &crate::transcriptome::Transcriptome,
) -> crate::solo::Solo {
    let mut solo = crate::solo::Solo {
        p_solo: p.p_solo.clone(),
        ..Default::default()
    };

    if solo.p_solo.solo_type == SOLO_TYPE_NONE {
        return solo;
    }

    solo.read_bar_sum = Some(soloreadbarcode_l4_soloreadbarcode_soloreadbarcode(
        p.p_solo.solo_type,
        p.p_solo.cb_wl_yes,
        p.p_solo.cb_wl_size,
        p.p_solo.umi_l,
    ));

    if solo.p_solo.solo_type == SOLO_TYPE_CB_SAM_TAG_OUT {
        return solo;
    }

    solo.solo_feat = Vec::with_capacity(solo.p_solo.n_features as usize);
    for ii in 0..solo.p_solo.n_features as usize {
        solo.solo_feat.push(solofeature_l4_solofeature_solofeature(
            p,
            solo.p_solo.features[ii] as i32,
            trans.n_ge,
        ));
    }
    solo
}

/// `Solo::Solo` for the run (STAR.cpp): like `solo_l5_solo_solo`, but the CB whitelist is moved
/// from `p.p_solo` into `Solo::p_solo` instead of being copied (C++ has one `P.pSolo`; a5-1).
/// `p.p_solo` keeps the configuration; `solo_l48_solo_processandoutput` moves the whitelist back
/// into `p.p_solo` when it is done.
pub fn solo_l5_solo_solo_moving_whitelist(
    p: &mut crate::parameters_chimeric::Parameters,
    trans: &crate::transcriptome::Transcriptome,
) -> crate::solo::Solo {
    let wl = p.p_solo.take_whitelist();
    let mut solo = solo_l5_solo_solo(p, trans);
    solo.p_solo.restore_whitelist(wl);
    solo
}

#[doc = "Original `Solo::Solo` at STAR/source/Solo.cpp:23. Args: Pin: Parameters, inTrans: Transcriptome"]
pub fn solo_l23_solo_solo(
    p: &crate::parameters_chimeric::Parameters,
    trans: &crate::transcriptome::Transcriptome,
    current_dir: &str,
) -> Result<crate::solo_filtered_cells::SoloConstructorCellFilteringResult, String> {
    // C++ builds this Solo only for --runMode soloCellFiltering; do not copy the parameters
    // (with the whitelist) for the other run modes (a4-3)
    if p.run_mode_in.first().map(|s| s.as_str()) != Some("soloCellFiltering") {
        return Ok(Default::default());
    }
    let mut result = crate::solo_filtered_cells::SoloConstructorCellFilteringResult {
        solo: crate::solo::Solo {
            p_solo: p.p_solo.clone(),
            ..Default::default()
        },
        ..Default::default()
    };

    result.log_stdout.push_str(&format!(
        "{} ..... starting SoloCellFiltering\n",
        timefunctions_l4_timemonthdaytime()
    ));

    result.solo.solo_feat = vec![solofeature_l4_solofeature_solofeature(p, -1, trans.n_ge)];
    let mut p_solo = std::mem::take(&mut result.solo.p_solo);
    let load_log = solofeature_loadrawmatrix_l7_solofeature_loadrawmatrix(
        &mut result.solo.solo_feat[0],
        p,
        &mut p_solo,
    )?;
    result.log_main.push_str(&load_log);
    result.solo.p_solo = p_solo;

    let cell_filtering = solofeature_cellfiltering_l5_solofeature_cellfiltering(
        &mut result.solo.solo_feat[0],
        &result.solo.p_solo,
        None,
        p,
        trans,
        current_dir,
    )?;
    result.log_main.push_str(&cell_filtering.log_main);
    if let Some(out) = &cell_filtering.output_results {
        result.log_main.push_str(&out.log_main);
    }
    result.cell_filtering = Some(cell_filtering);

    result.log_stdout.push_str(&format!(
        "{} ..... finished successfully\n",
        timefunctions_l4_timemonthdaytime()
    ));
    result.log_main.push_str("ALL DONE!\n");
    result.exited = true;
    Ok(result)
}

#[doc = "Original `Solo::processAndOutput` at STAR/source/Solo.cpp:48. Args: "]
pub fn solo_l48_solo_processandoutput<FCount, FQuant>(
    solo: &mut crate::solo::Solo,
    p: &mut crate::parameters_chimeric::Parameters,
    trans: &crate::transcriptome::Transcriptome,
    ra_chunks: &mut [crate::read_align_chunk::ReadAlignChunk],
    g_stats_all: &crate::stats::Stats,
    current_dir: &str,
    sj_start_gap_rows: &[(u64, u64)],
    time_counting_start: &str,
    time_counting_finish: &str,
    _time_process_start: &str,
    time_writing_raw_matrix: &str,
    time_cell_filtering: &str,
    time_finished_redistribution: &str,
    time_finished_collapsing: &str,
    time_finished_counting: &str,
    linux_proc_memory: &str,
    mut count_cb_gene_umi: FCount,
    mut quant_transcript: FQuant,
) -> Result<crate::solo_filtered_cells::SoloProcessAndOutputResult, String>
where
    FCount: FnMut(
        usize,
        &mut crate::solo_feature::SoloFeature,
        &crate::parameters_chimeric::Parameters,
        &crate::parameters_solo::ParametersSolo,
    ) -> Result<String, String>,
    FQuant: FnMut(
        usize,
        &mut crate::solo_feature::SoloFeature,
        &crate::parameters_chimeric::Parameters,
        &crate::parameters_solo::ParametersSolo,
    ) -> Result<String, String>,
{
    let mut result = crate::solo_filtered_cells::SoloProcessAndOutputResult::default();
    if solo.p_solo.solo_type == SOLO_TYPE_NONE {
        return Ok(result);
    }

    {
        let read_bar_sum = solo
            .read_bar_sum
            .as_mut()
            .ok_or_else(|| "Solo::processAndOutput requires readBarSum".to_string())?;
        if solo.p_solo.cb_wl_yes {
            for ii in 0..p.run_thread_n as usize {
                if let Some(read_bar) = ra_chunks
                    .get_mut(ii)
                    .and_then(|chunk| chunk.ra.solo_read.read_bar.take())
                {
                    soloreadbarcode_l26_soloreadbarcode_addcounts(read_bar_sum, &read_bar);
                    soloreadbarcode_l38_soloreadbarcode_addstats(read_bar_sum, &read_bar);
                }
            }
        }

        crate::solo_common::solo_write_file(
            &format!(
                "{}{}Barcodes.stats",
                p.out_file_name_prefix,
                solo.p_solo
                    .out_file_names
                    .first()
                    .cloned()
                    .unwrap_or_default()
            ),
            soloreadbarcode_l44_soloreadbarcode_statsout(read_bar_sum).as_bytes(),
            "Solo.cpp:62:processAndOutput",
        )?;

        if solo.p_solo.cb_match_wl.mm1_multi_pc {
            for ii in 0..solo.p_solo.cb_wl_size as usize {
                read_bar_sum.cb_read_count_exact[ii] += 1;
            }
        }
    }

    if solo.p_solo.solo_type == SOLO_TYPE_CB_SAM_TAG_OUT {
        // the whitelist goes back into p.p_solo, as at the end of counting (a4-5)
        let wl = solo.p_solo.take_whitelist();
        p.p_solo.restore_whitelist(wl);
        result.returned_after_barcode_output = true;
        return Ok(result);
    }

    result.log_stdout.push_str(&format!(
        "{} ..... started Solo counting\n",
        time_counting_start
    ));
    result.log_main.push_str(&format!(
        "{} ..... started Solo counting\n",
        time_counting_start
    ));

    // statsOutput only needs the RNA-read quality histograms of each chunk; do not clone the whole
    // ReadAlign (it owns the per-chunk solo records).
    let ra_reads: Vec<crate::read_align::ReadAlign> = ra_chunks
        .iter()
        .map(|chunk| crate::read_align::ReadAlign {
            qual_hist: chunk.ra.qual_hist.clone(),
            ..Default::default()
        })
        .collect();
    // the one copy of the solo parameters with the whitelist (C++ P.pSolo) is moved, not cloned
    let mut p_solo = std::mem::take(&mut solo.p_solo);
    solo.p_solo = p_solo.clone_without_whitelist();
    let mut read_bar_sum = solo
        .read_bar_sum
        .take()
        .ok_or_else(|| "Solo::processAndOutput requires readBarSum".to_string())?;

    // a4-1: without a whitelist each feature defines its own CB list in p_solo (C++ global
    // pSolo.cbWL/cbWLstr). C++ tags the BAM with whatever list the last feature left there, while
    // readInfo.cb indexes the samAttrFeature's list (upstream bug when it is not the last). Keep
    // the tag feature's list when it finishes, and give Velocyto Gene's list (see sumThreads).
    let features_sorted: Vec<i32> = solo.solo_feat.iter().map(|sf| sf.feature_type).collect();
    let velocyto_reuses_gene =
        !p_solo.cb_wl_yes && features_sorted.contains(&SOLO_FEATURE_VELOCYTO);
    // the feature whose CB list p_solo holds after the loop
    let final_list_owner = if velocyto_reuses_gene {
        SOLO_FEATURE_GENE
    } else {
        features_sorted.last().copied().unwrap_or(-1)
    };
    let keep_tag_list =
        p_solo.sam_attr_yes && !p_solo.cb_wl_yes && p_solo.sam_attr_feature != final_list_owner;
    // only VelocytoSimple can sit between Gene and Velocyto (features are sorted by type)
    let keep_gene_list = velocyto_reuses_gene
        && features_sorted
            .iter()
            .position(|&ft| ft == SOLO_FEATURE_VELOCYTO)
            .and_then(|i| i.checked_sub(1))
            .map(|i| features_sorted[i])
            != Some(SOLO_FEATURE_GENE);
    let mut tag_cb_wl_str: Option<Vec<String>> = None;
    let mut gene_cb_list: Option<(Vec<u64>, Vec<String>)> = None;

    for ii in 0..p_solo.n_features as usize {
        if ii >= solo.solo_feat.len() {
            return Err(format!(
                "Solo::processAndOutput: feature {ii} was not constructed"
            ));
        }
        let feature_type = solo.solo_feat[ii].feature_type;
        // C++: readFeatAll[ichunk] = RAchunk[ichunk]->RA->soloRead->readFeat[featureInd[featureType]].
        // The per-chunk records are only consumed by this feature, so move them out.
        let mut read_feat_all: Vec<crate::solo_read_feature::SoloReadFeature> = ra_chunks
            .iter_mut()
            .take(p.run_thread_n.max(0) as usize)
            .filter_map(|chunk| {
                chunk
                    .ra
                    .solo_read
                    .read_feat
                    .iter_mut()
                    .find(|rf| rf.feature_type == feature_type)
                    .map(std::mem::take)
            })
            .collect();
        // end of writing the per-chunk temporary record files
        for rf in read_feat_all.iter_mut() {
            rf.stream_reads.finish()?;
        }
        // Velocyto (and its cell filtering) uses the Gene feature, which is always processed before
        // it because features are sorted by type (Gene < Velocyto).
        let (done_feats, rest_feats) = solo.solo_feat.split_at_mut(ii);
        let gene_solo_feature = done_feats
            .iter()
            .find(|sf| sf.feature_type == SOLO_FEATURE_GENE);
        if feature_type == SOLO_FEATURE_VELOCYTO && gene_solo_feature.is_none() {
            return Err("EXITING because of fatal PARAMETERS error: --soloFeatures Velocyto requires --soloFeatures Gene\nSOLUTION: re-run adding Gene to --soloFeatures\n".to_string());
        }

        if feature_type == SOLO_FEATURE_VELOCYTO {
            if let Some((cb_wl, cb_wl_str)) = gene_cb_list.take() {
                p_solo.cb_wl_size = cb_wl.len() as u32;
                p_solo.cb_wl = cb_wl;
                p_solo.cb_wl_str = cb_wl_str;
            }
        }

        let time_process_start = timefunctions_l4_timemonthdaytime();
        let feature_result = solofeature_processrecords_l8_solofeature_processrecords(
            &mut rest_feats[0],
            p,
            &mut p_solo,
            &mut read_bar_sum,
            read_feat_all,
            gene_solo_feature,
            trans,
            g_stats_all,
            &ra_reads,
            current_dir,
            sj_start_gap_rows,
            &time_process_start,
            time_writing_raw_matrix,
            time_cell_filtering,
            time_finished_redistribution,
            time_finished_collapsing,
            time_finished_counting,
            linux_proc_memory,
            |sf, p1, p_solo1| count_cb_gene_umi(ii, sf, p1, p_solo1),
            |sf, p1, p_solo1| quant_transcript(ii, sf, p1, p_solo1),
        )?;
        result.log_main.push_str(&feature_result.log_main);
        result.feature_results.push(feature_result);

        if keep_tag_list && feature_type == p_solo.sam_attr_feature {
            tag_cb_wl_str = Some(p_solo.cb_wl_str.clone());
        }
        if keep_gene_list && feature_type == SOLO_FEATURE_GENE {
            gene_cb_list = Some((p_solo.cb_wl.clone(), p_solo.cb_wl_str.clone()));
        }
    }

    if p_solo.sam_attr_yes {
        // C++ BAM sorting reads soloFeat[featureInd[samAttrFeature]]->readInfo afterwards
        let tags_feature = solo
            .solo_feat
            .iter_mut()
            .find(|sf| sf.feature_type as i32 == p_solo.sam_attr_feature)
            .ok_or_else(|| {
                "EXITING because of fatal PARAMETERS error: CB/UB SAM attributes require the corresponding --soloFeatures\n".to_string()
            })?;
        p_solo.shared.lock().bam_tags = Some(std::sync::Arc::new(
            crate::parameters_solo::SoloBamTags {
                read_info: std::mem::take(&mut tags_feature.read_info),
                // moved, not copied: after counting only the BAM tags read the CB strings
                // (p.p_solo.cb_wl_str is left empty when CB/UB tags are requested)
                // (no whitelist: the tag feature's own list, a4-1)
                cb_wl_str: tag_cb_wl_str
                    .take()
                    .unwrap_or_else(|| std::mem::take(&mut p_solo.cb_wl_str)),
                umi_l: p_solo.umi_l,
            },
        ));
    }

    solo.p_solo = p_solo.clone_without_whitelist();
    solo.read_bar_sum = Some(read_bar_sum);
    // C++ pSolo is P.pSolo: sumThreads (no-whitelist mode) defines the whitelist in the global
    // parameters, which later consumers (BAM CB/UB tags) read.
    p.p_solo = p_solo;

    // An empty finish time means "now" (the caller cannot know it in advance).
    let time_counting_finish = if time_counting_finish.is_empty() {
        timefunctions_l4_timemonthdaytime()
    } else {
        time_counting_finish.to_string()
    };
    result.log_stdout.push_str(&format!(
        "{} ..... finished Solo counting\n",
        time_counting_finish
    ));
    result.log_main.push_str(&format!(
        "{} ..... finished Solo counting\n",
        time_counting_finish
    ));
    Ok(result)
}
