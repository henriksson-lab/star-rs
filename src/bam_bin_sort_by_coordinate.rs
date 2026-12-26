#![allow(non_snake_case)]
#![allow(non_camel_case_types)]
#![allow(unused_imports)]

use crate::*;

/// Sort the records of one loaded coordinate bin (`bam_in`, exactly the
/// concatenated thread files) and write them, with solo tags, to `out`
/// (BAMbinSortByCoordinate.cpp:40-80). The header is the caller's.
pub fn bambinsortbycoordinate_sort_loaded(
    i_bin: u32,
    bin_n: u64,
    bam_in: &[u8],
    p: &crate::parameters_chimeric::Parameters,
    out: &mut dyn crate::in_out_streams::BamSink,
) -> Result<(), String> {
    let start_pos = bambinsortbycoordinate_sort_index(i_bin, bin_n, bam_in)?;
    bambinsortbycoordinate_write_sorted(bam_in, &start_pos, p, out)
}

/// Parse and sort the record index of one loaded coordinate bin: entries
/// `[coordinate, iRead, offset]` in output order (funCompareArrays<uint,3>).
/// Validates every record offset and size, so
/// [`bambinsortbycoordinate_write_sorted`] can slice without checks.
pub fn bambinsortbycoordinate_sort_index(
    i_bin: u32,
    bin_n: u64,
    bam_in: &[u8],
) -> Result<Vec<[u64; 3]>, String> {
    let bam_in_bytes = bam_in.len();
    let truncated = || {
        format!(
            "EXITING because of FATAL ERROR: truncated temporary BAM coordinate bin: {}",
            i_bin
        )
    };
    // 24 bytes per record (upstream's startPos), like the limitBAMsortRAM
    // accounting (binS + 24*binN).
    let mut start_pos = Vec::with_capacity(bin_n.min(bam_in_bytes as u64 / 12) as usize);
    let mut ib = 0usize;
    for _ in 0..bin_n {
        if ib.checked_add(12).is_none_or(|end| end > bam_in_bytes) {
            return Err(truncated());
        }
        let bam_in32_0 = u32::from_le_bytes(bam_in[ib..ib + 4].try_into().unwrap());
        let bam_in32_1 = u32::from_le_bytes(bam_in[ib + 4..ib + 8].try_into().unwrap());
        let bam_in32_2 = u32::from_le_bytes(bam_in[ib + 8..ib + 12].try_into().unwrap());
        let coord = ((bam_in32_1 as u64) << 32) | bam_in32_2 as u64;
        let offset = ib as u64;
        ib = ib
            .checked_add(bam_in32_0 as usize)
            .and_then(|v| v.checked_add(4))
            .ok_or_else(|| {
                format!(
                    "EXITING because of FATAL ERROR: malformed temporary BAM coordinate bin: {}",
                    i_bin
                )
            })?;
        if ib.checked_add(8).is_none_or(|end| end > bam_in_bytes) {
            return Err(truncated());
        }
        let i_read = u64::from_le_bytes(bam_in[ib..ib + 8].try_into().unwrap());
        ib += 8;
        start_pos.push([coord, i_read, offset]);
    }
    if ib != bam_in_bytes {
        return Err(format!(
            "EXITING because of FATAL ERROR: temporary BAM coordinate bin has trailing bytes: {}",
            i_bin
        ));
    }

    // funCompareArrays<uint,3>: coordinate, read order, file offset (unique).
    start_pos.sort_unstable();
    Ok(start_pos)
}

/// Write the records of a loaded bin in `start_pos` order (from
/// [`bambinsortbycoordinate_sort_index`] on the same `bam_in`), with solo tags.
pub fn bambinsortbycoordinate_write_sorted(
    bam_in: &[u8],
    start_pos: &[[u64; 3]],
    p: &crate::parameters_chimeric::Parameters,
    out: &mut dyn crate::in_out_streams::BamSink,
) -> Result<(), String> {
    for entry in start_pos {
        let offset = entry[2] as usize;
        // offsets and sizes were validated by bambinsortbycoordinate_sort_index
        let size0 = u32::from_le_bytes(bam_in[offset..offset + 4].try_into().unwrap()) as usize + 4;
        let record = &bam_in[offset..offset + size0];
        match crate::solo_bam_tags_add(&p.p_solo, record, entry[1]) {
            Some(tagged) => out.bam_records(&tagged)?,
            None => out.bam_records(record)?,
        }
    }
    Ok(())
}

/// Temporary file of bin `i_bin` of thread `it`.
pub fn bambinsortbycoordinate_file_name(dir_bamsort: &str, it: u64, i_bin: u32) -> String {
    format!("{}{}/{}", dir_bamsort, it, i_bin)
}

/// Load the temporary files of bin `i_bin` from disk (removing them, like
/// upstream) into one buffer of `bin_s` bytes.
pub fn bambinsortbycoordinate_load_files(
    i_bin: u32,
    bin_s: u64,
    n_threads: u64,
    dir_bamsort: &str,
) -> Result<Vec<u8>, String> {
    let mut bam_in = Vec::with_capacity(bin_s as usize);
    for it in 0..n_threads {
        let bam_in_file = bambinsortbycoordinate_file_name(dir_bamsort, it, i_bin);
        let mut file = std::fs::File::open(&bam_in_file).map_err(|_| {
            crate::error_warning::fatal_error(
                1,
                format!(
                    "EXITING because of FATAL ERROR: failed reading from temporary file: {}",
                    bam_in_file
                ),
            )
        })?;
        std::io::Read::read_to_end(&mut file, &mut bam_in).map_err(|_| {
            crate::error_warning::fatal_error(
                1,
                format!(
                    "EXITING because of FATAL ERROR: failed reading from temporary file: {}",
                    bam_in_file
                ),
            )
        })?;
        drop(file);
        let _ = std::fs::remove_file(&bam_in_file);
    }
    if bam_in.len() as u64 != bin_s {
        return Err(crate::error_warning::fatal_error(
            1,
            format!(
                "EXITING because of FATAL ERROR: number of bytes expected from the BAM bin does not agree with the actual size on disk: Expected bin size={} ; size on disk={} ; bin number={}\n",
                bin_s,
                bam_in.len(),
                i_bin
            ),
        ));
    }
    Ok(bam_in)
}

#[doc = "Original `BAMbinSortByCoordinate` at STAR/source/BAMbinSortByCoordinate.cpp:7. Args: iBin: uint32, binN: uint, binS: uint, nThreads: uint, dirBAMsort: string, P: Parameters, genome: Genome, solo: Solo"]
pub fn bambinsortbycoordinate_l7_bambinsortbycoordinate(
    i_bin: u32,
    bin_n: u64,
    bin_s: u64,
    n_threads: u64,
    dir_bamsort: &str,
    p: &crate::parameters_chimeric::Parameters,
    genome: &crate::genome::Genome,
    temp_files: &[Vec<u8>],
) -> Result<(Vec<u8>, Vec<String>), String> {
    if bin_s == 0 {
        return Ok((Vec::new(), Vec::new()));
    }

    let mut bam_in = Vec::with_capacity(bin_s as usize);
    let mut removed_files = Vec::new();
    for it in 0..n_threads as usize {
        let file_bytes = temp_files.get(it).map(|v| v.as_slice()).unwrap_or(&[]);
        bam_in.extend_from_slice(file_bytes);
        removed_files.push(bambinsortbycoordinate_file_name(dir_bamsort, it as u64, i_bin));
    }

    if bam_in.len() as u64 != bin_s {
        return Err(format!(
            "EXITING because of FATAL ERROR: number of bytes expected from the BAM bin does not agree with the actual size on disk: Expected bin size={} ; size on disk={} ; bin number={}\n",
            bin_s,
            bam_in.len(),
            i_bin
        ));
    }

    // Upstream writes a BAM header into every temporary bin file; bam_cat
    // keeps only the first one when concatenating (bamSortByCoordinate).
    let mut bgzf_bin = bamfunctions_l77_outbamwriteheader(
        &p.sam_header_sorted_coord,
        &genome.chr_name_all,
        &genome.chr_length_all,
    );
    bambinsortbycoordinate_sort_loaded(i_bin, bin_n, &bam_in, p, &mut bgzf_bin)?;
    Ok((bgzf_bin, removed_files))
}
