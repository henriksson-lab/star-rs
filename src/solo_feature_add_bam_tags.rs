#![allow(non_snake_case)]
#![allow(non_camel_case_types)]
#![allow(unused_imports)]

use crate::*;

#[doc = "Original `SoloFeature::addBAMtags` at STAR/source/SoloFeature_addBAMtags.cpp:5. Args: bam0: char, size0: uint32, bam1: char"]
pub fn solofeature_addbamtags_l5_solofeature_addbamtags(
    bam0: &[u8],
    size0: u32,
    read_info: &[crate::solo_feature::SoloFeatureReadInfo],
    cb_wlstr: &[String],
    umi_l: u32,
) -> Vec<u8> {
    let size0_usize = size0 as usize;
    let iread_word = bam0
        .get(size0_usize..size0_usize + 8)
        .and_then(|b| b.try_into().ok())
        .map(u64::from_le_bytes)
        .unwrap_or(u64::MAX);
    solofeature_addbamtags_record(
        bam0.get(..size0_usize).unwrap_or(bam0),
        iread_word,
        read_info,
        cb_wlstr,
        umi_l,
    )
}

/// `SoloFeature::addBAMtags` on a BAM record whose iRead trailer word (iRead in the upper 32
/// bits) has already been read.
pub fn solofeature_addbamtags_record(
    record: &[u8],
    iread_word: u64,
    read_info: &[crate::solo_feature::SoloFeatureReadInfo],
    cb_wlstr: &[String],
    umi_l: u32,
) -> Vec<u8> {
    let iread = (iread_word >> 32) as usize;

    let mut cb = "-".to_string();
    let mut umi = "-".to_string();
    if let Some(info) = read_info.get(iread) {
        if info.cb + 1 != 0
            && let Some(cb_str) = usize::try_from(info.cb).ok().and_then(|i| cb_wlstr.get(i))
        {
            cb = cb_str.clone();
        }
        if info.umi.wrapping_add(1) != 0 {
            umi = sequencefuns_l267_convertnuclint64tostring(info.umi as u64, umi_l);
        }
    }

    let size0 = record.len();
    let mut bam1 = vec![0u8; size0 + cb.len() + umi.len() + 16];
    bam1[..size0].copy_from_slice(record);
    let mut size1 = size0;
    size1 += bamfunctions_l124_bamattrarraywrite(cb.as_str(), b"CB", &mut bam1[size1..]) as usize;
    size1 += bamfunctions_l124_bamattrarraywrite(umi.as_str(), b"UB", &mut bam1[size1..]) as usize;
    let block_len = (size1 as u32).saturating_sub(std::mem::size_of::<u32>() as u32);
    bam1[..4].copy_from_slice(&block_len.to_le_bytes());
    bam1.truncate(size1);
    bam1
}

/// Add CB/UB tags to a sorted BAM record if Solo published them (`pSolo.samAttrYes`).
/// Returns `None` when no tags are to be added.
pub fn solo_bam_tags_add(
    p_solo: &crate::parameters_solo::ParametersSolo,
    record: &[u8],
    iread_word: u64,
) -> Option<Vec<u8>> {
    if !p_solo.sam_attr_yes {
        return None;
    }
    let tags = p_solo.shared.lock().bam_tags.clone()?;
    Some(solofeature_addbamtags_record(
        record,
        iread_word,
        &tags.read_info,
        &tags.cb_wl_str,
        tags.umi_l,
    ))
}
