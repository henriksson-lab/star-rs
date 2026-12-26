#![allow(non_snake_case)]
#![allow(non_camel_case_types)]
#![allow(unused_imports)]

use crate::*;

#[doc = "Original `ChimericAlign::chimericBAMoutput` at STAR/source/ChimericAlign_chimericBAMoutput.cpp:7. Args: al1: Transcript, al2: Transcript, RA: ReadAlign, iTr: uint, chimN: uint, isBestChimAlign: bool, P: Parameters"]
pub fn chimericalign_chimericbamoutput_l7_chimericalign_chimericbamoutput(
    al1: &crate::transcript::Transcript,
    al2: &crate::transcript::Transcript,
    read_align: &crate::read_align::ReadAlign,
    map_gen: &crate::genome::Genome,
    i_tr: u64,
    chim_n: u64,
    is_best_chim_align: bool,
    p: &crate::parameters_chimeric::Parameters,
) -> crate::quantifications::ChimericBamOutputResult {
    let mut tr_chim = [al1.clone(), al2.clone()];
    let mut result = crate::quantifications::ChimericBamOutputResult {
        chim_represent: -999,
        ..Default::default()
    };

    if tr_chim[0].exons[0][EX_IFRAG]
        != tr_chim[0].exons[(tr_chim[0].n_exons as usize).saturating_sub(1)][EX_IFRAG]
    {
        result.chim_represent = 0;
        result.chim_type = 1;
    } else if tr_chim[1].exons[0][EX_IFRAG]
        != tr_chim[1].exons[(tr_chim[1].n_exons as usize).saturating_sub(1)][EX_IFRAG]
    {
        result.chim_represent = 1;
        result.chim_type = 1;
    } else if tr_chim[0].exons[0][EX_IFRAG] != tr_chim[1].exons[0][EX_IFRAG] {
        result.chim_represent = -1;
        result.chim_type = 2;
    } else {
        result.chim_represent = if tr_chim[0].max_score > tr_chim[1].max_score {
            0
        } else {
            1
        };
        result.chim_type = 3;
    }

    result.representative_request_index = -1;
    result.supplementary_request_index = -1;

    for itr in 0..2usize {
        tr_chim[itr].primary_flag = is_best_chim_align;
        let mate_chr: u64;
        let mate_start_abs: u64;
        let mate_strand: i8;
        let align_type: i32;

        if result.chim_type == 2 {
            mate_chr = tr_chim[1 - itr].chr;
            mate_start_abs = tr_chim[1 - itr].exons[0][EX_G];
            mate_strand = i8::from(tr_chim[1 - itr].str_ != tr_chim[1 - itr].exons[0][EX_IFRAG]);
            align_type = -10;
        } else {
            mate_chr = u64::MAX;
            mate_start_abs = u64::MAX;
            mate_strand = 0;
            if result.chim_represent == itr as i32 {
                align_type = -10;
                result.representative_request_index = result.bam_requests.len() as i32;
            } else {
                align_type = if p.p_ch.out_bam_hard_clip {
                    if (itr as u64) == tr_chim[itr].str_ {
                        -12
                    } else {
                        -11
                    }
                } else {
                    -13
                };
                result.supplementary_request_index = result.bam_requests.len() as i32;
                if result.chim_type == 1 {
                    let chim_represent = result.chim_represent as usize;
                    let mut iex = 0usize;
                    while iex < tr_chim[chim_represent].n_exons.saturating_sub(1) as usize {
                        if tr_chim[chim_represent].exons[iex][EX_IFRAG]
                            != tr_chim[itr].exons[0][EX_IFRAG]
                        {
                            break;
                        }
                        iex += 1;
                    }
                    let mate_chr1 = tr_chim[chim_represent].chr;
                    let mate_start1 = tr_chim[chim_represent].exons[iex][EX_G];
                    let mate_strand1 = i8::from(
                        tr_chim[chim_represent].str_
                            != tr_chim[chim_represent].exons[iex][EX_IFRAG],
                    );
                    let tr_chr_start = map_gen.chr_start[tr_chim[itr].chr as usize];
                    let mate_start = mate_start1.wrapping_sub(
                        map_gen.chr_start[mate_chr1.min(map_gen.n_chr_real as u64 - 1) as usize],
                    );
                    result
                        .bam_requests
                        .push(crate::quantifications::AlignBamRequest {
                            transcript: tr_chim[itr].clone(),
                            n_tr_out: chim_n,
                            i_tr_out: i_tr,
                            tr_chr_start,
                            mate_chr: mate_chr1,
                            mate_start,
                            mate_strand: mate_strand1,
                            align_type,
                            mate_map: None,
                        });
                    continue;
                }
            }
        }

        let tr_chr_start = map_gen.chr_start[tr_chim[itr].chr as usize];
        let mate_chr_index = if mate_chr < map_gen.n_chr_real as u64 {
            mate_chr
        } else {
            0
        };
        let mate_start = mate_start_abs.wrapping_sub(map_gen.chr_start[mate_chr_index as usize]);
        result
            .bam_requests
            .push(crate::quantifications::AlignBamRequest {
                transcript: tr_chim[itr].clone(),
                n_tr_out: chim_n,
                i_tr_out: i_tr,
                tr_chr_start,
                mate_chr,
                mate_start,
                mate_strand,
                align_type,
                mate_map: None,
            });
    }

    let _ = read_align;
    result
}

/// Generate the BAM records of one chimeric alignment (STAR:
/// ChimericAlign_chimericBAMoutput.cpp:73-107): runs `align_bam` for every
/// request in order and adds the `SA:Z` tag to the representative and the
/// supplementary records (each points at the other). Records are returned in
/// output order; zero-size records are kept as empty vectors (the caller skips
/// them), so that record indices match STAR's `bamN` counting.
pub fn chimericalign_chimericbamoutput_records<F>(
    chim_bam: &crate::quantifications::ChimericBamOutputResult,
    chr_name: &[String],
    mut align_bam: F,
) -> Result<Vec<Vec<u8>>, String>
where
    F: FnMut(
        &crate::quantifications::AlignBamRequest,
    ) -> Result<crate::quantifications::AlignBamResult, String>,
{
    let mut records: Vec<Vec<u8>> = Vec::new();
    let mut bam_i_repr = -1i64;
    let mut bam_i_suppl = -1i64;
    for (k, request) in chim_bam.bam_requests.iter().enumerate() {
        let bam_n = records.len() as i64;
        if k as i32 == chim_bam.representative_request_index {
            bam_i_repr = bam_n;
            // the next mate is chimerically split
            if let Some(other) = chim_bam.bam_requests.get(1 - k.min(1)) {
                if request.transcript.exons[0][EX_IFRAG] != other.transcript.exons[0][EX_IFRAG] {
                    bam_i_repr += 1;
                }
            }
        }
        if k as i32 == chim_bam.supplementary_request_index {
            bam_i_suppl = bam_n;
        }
        let bam = align_bam(request)?;
        for iline in 0..(bam.n_lines as usize).min(2) {
            let size = (bam.record_sizes[iline] as usize).min(bam.records[iline].len());
            records.push(bam.records[iline][..size].to_vec());
        }
    }

    let tags: Vec<Option<Vec<u8>>> = (0..records.len() as i64)
        .map(|ii| {
            let tag_i = if ii == bam_i_repr {
                bam_i_suppl
            } else if ii == bam_i_suppl {
                bam_i_repr
            } else {
                -1
            };
            if tag_i < 0 || records[ii as usize].is_empty() {
                return None;
            }
            records
                .get(tag_i as usize)
                .and_then(|src| chimeric_sa_tag(src, chr_name))
        })
        .collect();
    for (record, tag) in records.iter_mut().zip(tags) {
        if let Some(tag) = tag {
            record.extend_from_slice(&tag);
            let block_size = (record.len() - 4) as u32;
            record[0..4].copy_from_slice(&block_size.to_le_bytes());
        }
    }
    Ok(records)
}

/// `SA` tag bytes ("SAZ" + "chr,pos,strand,CIGAR,MAPQ,NM;" + '\0') describing
/// BAM record `rec` (with its leading block_size), as STAR builds it.
fn chimeric_sa_tag(rec: &[u8], chr_name: &[String]) -> Option<Vec<u8>> {
    let rd_u32 = |off: usize| -> Option<u32> {
        rec.get(off..off + 4)
            .map(|b| u32::from_le_bytes([b[0], b[1], b[2], b[3]]))
    };
    let rd_u16 = |off: usize| -> Option<u16> {
        rec.get(off..off + 2)
            .map(|b| u16::from_le_bytes([b[0], b[1]]))
    };
    let tid = rd_u32(4)? as i32;
    let pos = rd_u32(8)? as i32;
    let l_read_name = *rec.get(12)? as usize;
    let mapq = *rec.get(13)?;
    let n_cigar = rd_u16(16)? as usize;
    let flag = rd_u16(18)?;
    let l_seq = rd_u32(20)? as usize;
    let cigar_off = 36 + l_read_name;
    let mut cigar = String::new();
    for ic in 0..n_cigar {
        let op = rd_u32(cigar_off + 4 * ic)?;
        cigar.push_str(&(op >> 4).to_string());
        cigar.push(
            b"MIDNSHP=XB"
                .get((op & 0xf) as usize)
                .map(|&c| c as char)
                .unwrap_or('?'),
        );
    }
    let aux_off = cigar_off + 4 * n_cigar + l_seq.div_ceil(2) + l_seq;
    let nm = chimeric_bam_aux_int(rec.get(aux_off..)?, b"NM");
    let chr = chr_name.get(usize::try_from(tid).ok()?)?;
    let mut tag = b"SAZ".to_vec();
    tag.extend_from_slice(
        format!(
            "{},{},{},{},{},{};",
            chr,
            (pos as u32).wrapping_add(1),
            if flag & 0x10 == 0 { '+' } else { '-' },
            cigar,
            mapq as u32,
            nm as u32
        )
        .as_bytes(),
    );
    tag.push(0);
    Some(tag)
}

/// htslib `bam_aux2i(bam_aux_get(b, tag))`: integer value of an aux tag, 0 if
/// absent or not an integer.
fn chimeric_bam_aux_int(aux: &[u8], tag: &[u8; 2]) -> i64 {
    let mut p = 0usize;
    while p + 3 <= aux.len() {
        let key = [aux[p], aux[p + 1]];
        let ty = aux[p + 2];
        p += 3;
        let size = match ty {
            b'A' | b'c' | b'C' => 1,
            b's' | b'S' => 2,
            b'i' | b'I' | b'f' => 4,
            b'd' => 8,
            b'Z' | b'H' => match aux[p..].iter().position(|&b| b == 0) {
                Some(n) => n + 1,
                None => return 0,
            },
            b'B' => {
                let Some(&sub) = aux.get(p) else { return 0 };
                let Some(cnt) = aux.get(p + 1..p + 5) else {
                    return 0;
                };
                let cnt = u32::from_le_bytes([cnt[0], cnt[1], cnt[2], cnt[3]]) as usize;
                let elem = match sub {
                    b'c' | b'C' => 1,
                    b's' | b'S' => 2,
                    _ => 4,
                };
                5 + cnt * elem
            }
            _ => return 0,
        };
        let Some(v) = aux.get(p..p + size) else {
            return 0;
        };
        if &key == tag {
            return match ty {
                b'c' => v[0] as i8 as i64,
                b'C' => v[0] as i64,
                b's' => i16::from_le_bytes([v[0], v[1]]) as i64,
                b'S' => u16::from_le_bytes([v[0], v[1]]) as i64,
                b'i' => i32::from_le_bytes([v[0], v[1], v[2], v[3]]) as i64,
                b'I' => u32::from_le_bytes([v[0], v[1], v[2], v[3]]) as i64,
                _ => 0,
            };
        }
        p += size;
    }
    0
}
