#![allow(non_snake_case)]
#![allow(non_camel_case_types)]
#![allow(unused_imports)]
use crate::io_utils::CWhitespace;

use crate::*;

#[doc = "Original `SoloFeature::redistributeReadsByCB` at STAR/source/SoloFeature_redistributeReadsByCB.cpp:8. Args: "]
pub fn solofeature_redistributereadsbycb_l8_solofeature_redistributereadsbycb(
    solo_feature: &mut crate::solo_feature::SoloFeature,
    p_solo: &crate::parameters_solo::ParametersSolo,
    run_thread_n: i32,
    out_file_tmp: &str,
) -> Result<String, String> {
    let read_feat_sum = solo_feature
        .read_feat_sum
        .as_ref()
        .ok_or_else(|| "SoloFeature::redistributeReadsByCB requires readFeatSum".to_string())?;
    let n_read_rec = read_feat_sum
        .cb_read_count
        .iter()
        .fold(0_u64, |acc, x| acc + *x as u64);
    let n_read_rec_bin = n_read_rec / (p_solo.redistr_reads_nfiles as u64).max(1);
    let log_main = format!(
        "     Redistributing reads into {}files; nReadRec={};   nReadRecBin={}\n",
        p_solo.redistr_reads_nfiles, n_read_rec, n_read_rec_bin
    );

    solo_feature.redistr_files_cb_first.clear();
    solo_feature.redistr_files_cb_first.push(0);
    solo_feature
        .redistr_files_cb_index
        .resize(solo_feature.n_cb as usize, 0);
    solo_feature.redistr_files_nreads.clear();

    let mut nreads = 0_u64;
    let mut ind = 0_u32;
    for icb in 0..solo_feature.n_cb as usize {
        solo_feature.redistr_files_cb_index[icb] = ind;
        nreads += read_feat_sum.cb_read_count[solo_feature.ind_cb[icb] as usize] as u64;
        if nreads >= n_read_rec_bin {
            ind += 1;
            solo_feature.redistr_files_cb_first.push(icb as u32 + 1);
            solo_feature.redistr_files_nreads.push(nreads);
            nreads = 0;
        }
    }
    if nreads > 0 {
        solo_feature.redistr_files_cb_first.push(solo_feature.n_cb);
        solo_feature.redistr_files_nreads.push(nreads);
    }

    // C++: fstrOpen(P.outFileTmp + "solo"+Names[featureType]+"_redistr_"+ii)
    let feature_name = usize::try_from(solo_feature.feature_type)
        .ok()
        .and_then(|ft| crate::solo_common::SOLO_FEATURE_TYPE_NAMES.get(ft))
        .copied()
        .unwrap_or("");
    solo_feature.redistr_files_streams = (0..solo_feature.redistr_files_nreads.len())
        .map(|ii| {
            crate::solo_common::SoloRecordStream::new(if out_file_tmp.is_empty() {
                None
            } else {
                Some(format!("{out_file_tmp}solo{feature_name}_redistr_{ii}"))
            })
        })
        .collect();

    // Record layout: umi [iRead flag] feature(SJ: start gap) cbMatch cb. C++ always assumes
    // there is no read index (S-19: wrong field with --soloCellReadStats Standard).
    let read_index_yes = usize::try_from(solo_feature.feature_type)
        .ok()
        .and_then(|ft| p_solo.read_index_yes.get(ft).copied())
        .unwrap_or(false);
    let feature_pos = if read_index_yes { 3 } else { 1 };
    let feature_tokens = if solo_feature.feature_type == SOLO_FEATURE_SJ { 2 } else { 1 };
    let cb_pos = feature_pos + feature_tokens + 1;

    for ii in 0..(run_thread_n.max(0) as usize).min(solo_feature.read_feat_all.len()) {
        let mut reader = solo_feature.read_feat_all[ii].stream_reads.reader()?;
        let mut line1 = String::new();
        while reader.next_line(&mut line1)? {
            let line1 = line1.as_str();
            if line1.is_empty() {
                break;
            }
            let tokens: Vec<&str> = line1.split_c_whitespace().collect();
            if tokens.get(feature_pos) == Some(&"-1") {
                // no-feature record (readInfo/readStats only): not counted by countSmartSeq
                continue;
            }
            let cb1 = tokens
                .get(cb_pos)
                .and_then(|x| x.parse::<usize>().ok())
                .ok_or_else(|| format!("Malformed STARsolo SmartSeq record: invalid cell barcode index in record {line1}"))?;
            let file_index = solo_feature
                .ind_cb_wl
                .get(cb1)
                .and_then(|&icb| solo_feature.redistr_files_cb_index.get(icb as usize))
                .copied()
                .ok_or_else(|| {
                    format!("Malformed STARsolo SmartSeq record: cell barcode index {cb1} is not a detected cell")
                })? as usize;
            solo_feature.redistr_files_streams[file_index].push_str(line1);
            solo_feature.redistr_files_streams[file_index].push('\n');
        }
    }
    for stream in solo_feature.redistr_files_streams.iter_mut() {
        stream.finish()?;
    }

    Ok(log_main)
}
