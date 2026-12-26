#![allow(non_snake_case)]
#![allow(non_camel_case_types)]
#![allow(unused_imports)]

use crate::*;

/// Byte `i` of a BAM record stored as native-endian u32 words.
fn byte_at(p: &[u32], i: usize) -> Option<u8> {
    p.get(i / 4).map(|w| w.to_ne_bytes()[i % 4])
}

/// Unaligned u32 at byte offset `off` of a record stored as u32 words.
fn u32_at(p: &[u32], off: usize) -> Option<u32> {
    Some(u32::from_ne_bytes([
        byte_at(p, off)?,
        byte_at(p, off + 1)?,
        byte_at(p, off + 2)?,
        byte_at(p, off + 3)?,
    ]))
}

fn cigar_offset(p: &[u32]) -> usize {
    9 * 4 + ((p[3] << 24) >> 24) as usize
}

fn compare_return<T: PartialOrd>(a: T, b: T) -> Option<i32> {
    if a > b {
        Some(1)
    } else if a < b {
        Some(-1)
    } else {
        None
    }
}

#[doc = "Original `funCompareNames` at STAR/source/bamRemoveDuplicates.cpp:13. Args: a: void, b: void"]
pub fn bamremoveduplicates_l13_funcomparenames(a: &[u32], b: &[u32]) -> i32 {
    let la = (a[3] << 24) >> 24;
    let lb = (b[3] << 24) >> 24;
    if let Some(r) = compare_return(la, lb) {
        return r;
    }
    for ii in 0..la as usize {
        // C++ compares `char`, which is signed on x86 (the reference build).
        let byte_a = byte_at(a, 36 + ii).unwrap_or(0) as i8;
        let byte_b = byte_at(b, 36 + ii).unwrap_or(0) as i8;
        if let Some(r) = compare_return(byte_a, byte_b) {
            return r;
        }
    }
    let fa = a[4] >> 16;
    let fb = b[4] >> 16;
    compare_return(fa & 0x80, fb & 0x80).unwrap_or(0)
}

#[doc = "Original `funStartExtendS` at STAR/source/bamRemoveDuplicates.cpp:34. Args: p: uint32"]
pub fn bamremoveduplicates_l34_funstartextends(p: &[u32]) -> u32 {
    let cig0 = u32_at(p, cigar_offset(p)).unwrap_or(0);
    if ((cig0 << 28) >> 28) == 4 {
        p[2].wrapping_sub(cig0 >> 4)
    } else {
        p[2]
    }
}

#[doc = "Original `funCigarExtendS` at STAR/source/bamRemoveDuplicates.cpp:43. Args: p: uint32, cout: uint32. Callers must validate the record first (`dedup_validate_record`): 1..=100 CIGAR operations inside the record, not a lone S operation."]
pub fn bamremoveduplicates_l43_funcigarextends(p: &[u32], cout: &mut [u32]) -> u32 {
    let cig = cigar_offset(p);
    let n = (p[4] << 16) >> 16;
    if n == 0 {
        return 0;
    }
    let op = |i: usize| u32_at(p, cig + i * 4).unwrap_or(0);
    let mut n1 = n;
    let cig0 = op(0);
    if ((cig0 << 28) >> 28) == 4 {
        n1 -= 1;
        for i in 0..n1 as usize {
            cout[i] = op(i + 1);
        }
        if n1 > 0 {
            cout[0] = cout[0].wrapping_add((cig0 >> 4) << 4);
        }
    } else {
        for i in 0..n as usize {
            cout[i] = op(i);
        }
    }
    let cign_1 = op(n as usize - 1);
    if ((cign_1 << 28) >> 28) == 4 && n1 > 0 {
        n1 -= 1;
        if n1 > 0 {
            cout[n1 as usize - 1] = cout[n1 as usize - 1].wrapping_add((cign_1 >> 4) << 4);
        }
    }
    n1
}

#[doc = "Original `funCompareCigarsExtendS` at STAR/source/bamRemoveDuplicates.cpp:61. Args: pa: uint32, pb: uint32"]
pub fn bamremoveduplicates_l61_funcomparecigarsextends(pa: &[u32], pb: &[u32]) -> i32 {
    let mut ca = [0u32; 100];
    let mut cb = [0u32; 100];
    let na = bamremoveduplicates_l43_funcigarextends(pa, &mut ca);
    let nb = bamremoveduplicates_l43_funcigarextends(pb, &mut cb);
    if na > nb {
        return 1;
    } else if na < nb {
        return -1;
    }
    for ii in 0..na as usize {
        if ca[ii] > cb[ii] {
            return 1;
        } else if ca[ii] < cb[ii] {
            return -1;
        }
    }
    0
}

#[doc = "Original `funCompareCoordFlagCigarSeq` at STAR/source/bamRemoveDuplicates.cpp:72. Args: a: void, b: void"]
pub fn bamremoveduplicates_l72_funcomparecoordflagcigarseq(
    pa1: &[u32],
    pa2: &[u32],
    pb1: &[u32],
    pb2: &[u32],
    mate2_bases_n: u32,
) -> i32 {
    let start_a1 = bamremoveduplicates_l34_funstartextends(pa1);
    let start_b1 = bamremoveduplicates_l34_funstartextends(pb1);
    if start_a1 > start_b1 {
        return 1;
    } else if start_a1 < start_b1 {
        return -1;
    }

    let start_a2 = bamremoveduplicates_l34_funstartextends(pa2);
    let start_b2 = bamremoveduplicates_l34_funstartextends(pb2);
    if start_a2 > start_b2 {
        return 1;
    } else if start_a2 < start_b2 {
        return -1;
    }

    let flag_a1 = pa1[4] >> 16;
    let flag_b1 = pb1[4] >> 16;
    if flag_a1 > flag_b1 {
        return 1;
    } else if flag_a1 < flag_b1 {
        return -1;
    }

    let flag_a2 = pa2[4] >> 16;
    let flag_b2 = pb2[4] >> 16;
    if flag_a2 > flag_b2 {
        return 1;
    } else if flag_a2 < flag_b2 {
        return -1;
    }

    let mut ret1 = bamremoveduplicates_l61_funcomparecigarsextends(pa1, pb1);
    if ret1 != 0 {
        return ret1;
    }
    ret1 = bamremoveduplicates_l61_funcomparecigarsextends(pa2, pb2);
    if ret1 != 0 {
        return ret1;
    }

    // Sequence of mate 2. Reads are bounded to each record (C++ reads past the
    // sequence, into qualities or beyond the record, when lengths differ).
    let sa_byte = cigar_offset(pa2) + ((pa2[4] << 16) >> 16) as usize * 4;
    let sb_byte = cigar_offset(pb2) + ((pb2[4] << 16) >> 16) as usize * 4;
    let sa = |i: u32| byte_at(pa2, sa_byte + (i / 2) as usize).unwrap_or(0);
    let sb = |i: u32| byte_at(pb2, sb_byte + (i / 2) as usize).unwrap_or(0);

    if ((pa2[4] >> 16) & 0x10) == 0 {
        let mut ii = 1u32;
        while ii < mate2_bases_n {
            if let Some(r) = compare_return(sa(ii), sb(ii)) {
                return r;
            }
            ii += 2;
        }
        if mate2_bases_n % 2 > 0 {
            if let Some(r) = compare_return(sa(ii) >> 4, sb(ii) >> 4) {
                return r;
            }
        }
    } else {
        let mut ii = pa2[5].wrapping_sub(mate2_bases_n);
        if ii % 2 > 0 {
            if let Some(r) = compare_return(sa(ii) & 15, sb(ii) & 15) {
                return r;
            }
            ii = ii.wrapping_add(1);
        }
        while ii < pa2[5] {
            if let Some(r) = compare_return(sa(ii), sb(ii)) {
                return r;
            }
            ii += 2;
        }
    }

    0
}

/// Checks the parts of a unique (NH==1) record that the deduplication
/// comparators read.
fn dedup_validate_record(record: &[u32]) -> Result<(), String> {
    let n_cigar = ((record[4] << 16) >> 16) as usize;
    let cig = cigar_offset(record);
    if n_cigar == 0 {
        return Err("EXITING because of fatal ERROR: malformed BAM CIGAR for deduplication: unique alignment without CIGAR\n".to_string());
    }
    if n_cigar > 100 {
        // STAR-DEVIATION: upstream copies the CIGAR into uint32[100] (stack overflow)
        return Err("EXITING because of fatal ERROR: malformed BAM CIGAR for deduplication: more than 100 CIGAR operations\n".to_string());
    }
    if cig + n_cigar * 4 > record.len() * 4 {
        return Err("EXITING because of fatal ERROR: malformed BAM CIGAR for deduplication: truncated CIGAR\n".to_string());
    }
    let op = |i: usize| u32_at(record, cig + i * 4).unwrap_or(0);
    let first_s = (op(0) & 15) == 4;
    let last_s = (op(n_cigar - 1) & 15) == 4;
    if n_cigar <= first_s as usize + last_s as usize {
        // STAR-DEVIATION: upstream underflows the CIGAR length and writes
        // cout[0xFFFFFFFE] (memory corruption) for a CIGAR made only of S.
        return Err("EXITING because of fatal ERROR: malformed BAM CIGAR for deduplication: CIGAR contains only soft-clipping\n".to_string());
    }
    Ok(())
}

#[doc = "Original `bamRemoveDuplicates` at STAR/source/bamRemoveDuplicates.cpp:114. Args: bamFileName: string, bamFileNameOut: string, P: Parameters. Records are processed in file order; duplicates are collapsed within groups that end at a chromosome change or when an alignment starts past the rightmost mate start of the group, as upstream does."]
pub fn bamremoveduplicates_l114_bamremoveduplicates(
    bam_records: &mut [Vec<u32>],
    mate2_bases_n: u32,
    mark_multi: bool,
) -> Result<(), String> {
    let mut dedup = BamDedupStream::new(mate2_bases_n, mark_multi, u64::MAX);
    let mut out_idx = 0usize;
    for idx in 0..bam_records.len() {
        let record = std::mem::take(&mut bam_records[idx]);
        let len = record.len() * 4;
        let push = dedup.push(record, len);
        // records are emitted in input order, never ahead of the input
        for (rec, _) in dedup.take_ready() {
            bam_records[out_idx] = rec;
            out_idx += 1;
        }
        if let Err(err) = push {
            // put back what is still pending so the slice stays complete
            for (rec, _) in dedup.take_pending() {
                bam_records[out_idx] = rec;
                out_idx += 1;
            }
            return Err(err);
        }
    }
    let finish = dedup.finish();
    for (rec, _) in dedup.take_ready().into_iter().chain(dedup.take_pending()) {
        bam_records[out_idx] = rec;
        out_idx += 1;
    }
    finish
}

/// Streaming bamRemoveDuplicates: records (as native-endian u32 words, with
/// their byte length) are pushed in file order; a group is processed as soon
/// as it closes, and its records (plus the multimappers between them) become
/// ready for output in input order. Memory is bounded by one group, like
/// upstream's `bamLengthMax` (= limitBAMsortRAM, 16e9 when 0) buffer.
pub struct BamDedupStream {
    mate2_bases_n: u32,
    mark_multi: bool,
    bam_length_max: u64,
    pending: Vec<Vec<u32>>,
    pending_lens: Vec<usize>,
    pending_bytes: u64,
    group: Vec<usize>,
    ready: Vec<(Vec<u32>, usize)>,
    chr_s: u32,
    right_max: u32,
    first: bool,
}

impl BamDedupStream {
    pub fn new(mate2_bases_n: u32, mark_multi: bool, bam_length_max: u64) -> BamDedupStream {
        BamDedupStream {
            mate2_bases_n,
            mark_multi,
            bam_length_max,
            pending: Vec::new(),
            pending_lens: Vec::new(),
            pending_bytes: 0,
            group: Vec::new(),
            ready: Vec::new(),
            chr_s: 0,
            right_max: 0,
            first: true,
        }
    }

    /// Records ready for output (in input order).
    pub fn take_ready(&mut self) -> Vec<(Vec<u32>, usize)> {
        std::mem::take(&mut self.ready)
    }

    fn take_pending(&mut self) -> Vec<(Vec<u32>, usize)> {
        self.group.clear();
        self.pending_bytes = 0;
        let lens = std::mem::take(&mut self.pending_lens);
        std::mem::take(&mut self.pending).into_iter().zip(lens).collect()
    }

    fn close_group(&mut self) -> Result<(), String> {
        let mut group = std::mem::take(&mut self.group);
        dedup_process_group(&mut self.pending, &mut group, self.mate2_bases_n)?;
        self.group = group;
        let ready = self.take_pending();
        self.ready.extend(ready);
        Ok(())
    }

    pub fn push(&mut self, mut record: Vec<u32>, record_len: usize) -> Result<(), String> {
        if record.len() < 9 {
            self.pending.push(record);
            self.pending_lens.push(record_len);
            return Err(dedup_malformed());
        }
        let n_mult = match dedup_bam_aux_i(&record, b"NH") {
            Ok(Some(v)) => v,
            Ok(None) => {
                self.pending.push(record);
                self.pending_lens.push(record_len);
                return Err("EXITING because of fatal ERROR: SAM tag NH is missing from a read, but it's required for deduplication. \nSOLUTION: re-generate BAM file with NH and AS tags.".to_string());
            }
            Err(err) => {
                self.pending.push(record);
                self.pending_lens.push(record_len);
                return Err(err);
            }
        };
        if n_mult == 1 || (n_mult > 1 && self.mark_multi) {
            record[4] |= DUP_FLAG_WORD;
        }
        let chr_e = record[1];
        let left_e = record[2];
        let right_e = record[7];
        if self.first {
            self.chr_s = chr_e;
            self.first = false;
        }
        if chr_e != self.chr_s || (self.right_max > 0 && left_e > self.right_max) {
            self.close_group()?;
            self.right_max = 0;
            self.chr_s = chr_e;
        }
        if self.pending_bytes + record_len as u64 > self.bam_length_max {
            self.pending.push(record);
            self.pending_lens.push(record_len);
            return Err(format!(
                "EXITING because of fatal ERROR: not enough memory for marking duplicates \nSOLUTION: re-run STAR with at least --limitBAMsortRAM {}",
                self.bam_length_max.saturating_mul(2)
            ));
        }
        let idx = self.pending.len();
        if n_mult == 1 {
            if let Err(err) = dedup_validate_record(&record) {
                self.pending.push(record);
                self.pending_lens.push(record_len);
                return Err(err);
            }
            self.group.push(idx);
            if right_e > left_e {
                self.right_max = self.right_max.max(right_e);
            }
        }
        self.pending.push(record);
        self.pending_lens.push(record_len);
        self.pending_bytes += record_len as u64;
        Ok(())
    }

    /// Process the last group; all records become ready.
    pub fn finish(&mut self) -> Result<(), String> {
        self.close_group()
    }
}

const DUP_FLAG_WORD: u32 = 0x400 << 16;

fn dedup_malformed() -> String {
    "EXITING because of fatal ERROR: malformed BAM record for deduplication\n".to_string()
}

fn dedup_aux_start(record: &[u32]) -> Option<usize> {
    let name_len = ((record[3] << 24) >> 24) as usize;
    let n_cigar = ((record[4] << 16) >> 16) as usize;
    let seq_len = record[5] as usize;
    let end = 36usize
        .checked_add(name_len)?
        .checked_add(n_cigar.checked_mul(4)?)?
        .checked_add(seq_len.div_ceil(2))?
        .checked_add(seq_len)?;
    // block_size+4 = record length in bytes
    let rec_len = (record[0] as usize).checked_add(4)?;
    if end > rec_len || rec_len > record.len() * 4 {
        return None;
    }
    Some(end)
}

/// bam_aux_get + bam_aux2i
fn dedup_bam_aux_i(record: &[u32], tag: &[u8; 2]) -> Result<Option<i32>, String> {
    let malformed = dedup_malformed;
    let mut pos = dedup_aux_start(record).ok_or_else(malformed)?;
    let end = record[0] as usize + 4;
    let b = |i: usize| byte_at(record, i).unwrap_or(0);
    let rd = |i: usize, n: usize| -> Result<[u8; 4], String> {
        if i + n > end {
            return Err(malformed());
        }
        let mut v = [0u8; 4];
        for k in 0..n {
            v[k] = b(i + k);
        }
        Ok(v)
    };
    while pos + 3 <= end {
        let matches = b(pos) == tag[0] && b(pos + 1) == tag[1];
        let type_ = b(pos + 2);
        pos += 3;
        let (value, size): (Option<i32>, usize) = match type_ {
            b'A' => (Some(0), 1),
            b'c' => (Some(rd(pos, 1)?[0] as i8 as i32), 1),
            b'C' => (Some(rd(pos, 1)?[0] as i32), 1),
            b's' => {
                let v = rd(pos, 2)?;
                (Some(i16::from_le_bytes([v[0], v[1]]) as i32), 2)
            }
            b'S' => {
                let v = rd(pos, 2)?;
                (Some(u16::from_le_bytes([v[0], v[1]]) as i32), 2)
            }
            b'i' => (Some(i32::from_le_bytes(rd(pos, 4)?)), 4),
            b'I' => (Some(u32::from_le_bytes(rd(pos, 4)?) as i32), 4),
            b'f' => (Some(0), 4),
            b'Z' | b'H' => {
                let mut q = pos;
                while q < end && b(q) != 0 {
                    q += 1;
                }
                if q >= end {
                    return Err(malformed());
                }
                (Some(0), q + 1 - pos)
            }
            b'B' => {
                let sub = rd(pos, 1)?[0];
                let cnt = u32::from_le_bytes(rd(pos + 1, 4)?) as usize;
                let es = match sub {
                    b'c' | b'C' => 1,
                    b's' | b'S' => 2,
                    b'i' | b'I' | b'f' => 4,
                    _ => return Err(malformed()),
                };
                (Some(0), 5 + cnt.checked_mul(es).ok_or_else(malformed)?)
            }
            _ => return Err(malformed()),
        };
        if matches {
            // bam_aux2i returns 0 for non-integer types
            return Ok(match type_ {
                b'c' | b'C' | b's' | b'S' | b'i' | b'I' => value,
                _ => Some(0),
            });
        }
        pos += size;
    }
    Ok(None)
}

fn dedup_process_group(
    bam_records: &mut [Vec<u32>],
    group: &mut Vec<usize>,
    mate2_bases_n: u32,
) -> Result<(), String> {
    let as_ordering = |x: i32| x.cmp(&0);
    // qsort by name, then pairs by coordinate/flag/CIGAR/sequence. Rust's
    // sorts are stable; upstream's qsort is not (only matters for exact
    // ties, i.e. records with identical names and mate flag).
    group.sort_by(|&a, &b| {
        as_ordering(bamremoveduplicates_l13_funcomparenames(&bam_records[a], &bam_records[b]))
    });
    let pair_n = group.len() / 2;
    let mut pairs: Vec<[usize; 2]> =
        (0..pair_n).map(|ii| [group[ii * 2], group[ii * 2 + 1]]).collect();
    let cmp = |a: &[usize; 2], b: &[usize; 2], recs: &[Vec<u32>]| {
        bamremoveduplicates_l72_funcomparecoordflagcigarseq(
            &recs[a[0]],
            &recs[a[1]],
            &recs[b[0]],
            &recs[b[1]],
            mate2_bases_n,
        )
    };
    pairs.sort_by(|a, b| as_ordering(cmp(a, b, bam_records)));

    let mut best_score = -999;
    let mut best_pair = 0usize;
    for pp in 0..pairs.len() {
        let score = dedup_bam_aux_i(&bam_records[pairs[pp][0]], b"AS")?.ok_or_else(|| {
            "EXITING because of fatal ERROR: SAM tag AS is missing from a read, but it's required for deduplication. \nSOLUTION: re-generate BAM file with NH and AS tags.".to_string()
        })?;
        if score > best_score {
            best_score = score;
            best_pair = pp;
        }
        if pp == pairs.len() - 1 || cmp(&pairs[pp], &pairs[pp + 1], bam_records) != 0 {
            bam_records[pairs[best_pair][1]][4] ^= DUP_FLAG_WORD;
            bam_records[pairs[best_pair][0]][4] ^= DUP_FLAG_WORD;
            best_score = -999;
        }
    }
    group.clear();
    Ok(())
}
