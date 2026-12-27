#![allow(non_snake_case)]
#![allow(non_camel_case_types)]
#![allow(unused_imports)]

use crate::*;

#[doc = "Original class `BAMoutput` at STAR/source/BAMoutput.h:8."]
#[derive(Clone, Debug, Default, PartialEq)]
pub struct BAMoutput {
    pub n_bins: u32,
    pub bin_total_n: Vec<u64>,
    pub bin_total_bytes: Vec<u64>,
    pub bam_array_size: u64,
    pub bam_array: Vec<u8>,
    pub bin_size: u64,
    pub bin_size1: u64,
    pub bin_bytes: Vec<u64>,
    pub bin_bytes1: u64,
    pub bin_buffers: Vec<Vec<u8>>,
    pub bin_streams: Vec<Vec<u8>>,
    pub bin_stream_by_sjout: Vec<bool>,
    /// Contents of the `<bin>.BySJout` temp file of the unmapped bin
    /// (written after coordUnmappedPrepareBySJout).
    pub by_sjout_stream: Vec<u8>,
    pub bgzf_bam: Vec<u8>,
    pub bam_dir: String,
    /// Bin streams are the temporary files `<bam_dir>/<iBin>` (and
    /// `<bam_dir>/<iBin>.BySJout`) like upstream, instead of `bin_streams` /
    /// `by_sjout_stream` in memory. Set by [`bamoutput_open_bin_files`].
    pub bin_files: bool,
    /// Genomic start loci of the sorting bins as known to this output
    /// (C++ `P.outBAMsortingBinStart`): initialised from the parameters and
    /// set from the run-wide shared value by coordBins. Kept per output
    /// (per thread) so that mapping threads can share `&Parameters`.
    pub bin_start: Vec<u64>,
    /// coordBins log lines not yet written to Log.out (drained by mapChunk).
    pub log: String,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct BamCore {
    pub tid: i32,
    pub pos: i32,
    pub bin: u32,
    pub qual: u32,
    pub l_qname: u32,
    pub flag: u32,
    pub n_cigar: u32,
    pub l_qseq: i32,
    pub mtid: i32,
    pub mpos: i32,
    pub isize: i32,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Bam1 {
    pub core: BamCore,
    pub l_data: i32,
    pub m_data: i32,
    pub data_offset: usize,
}

#[doc = "Original `BAMoutput::BAMoutput` at STAR/source/BAMoutput.cpp:9. Args: iChunk: int, tmpDir: string, Pin: Parameters"]
pub fn bamoutput_l9_bamoutput_bamoutput(
    i_chunk: i32,
    tmp_dir: &str,
    p: &crate::parameters_chimeric::Parameters,
) -> crate::bam_output::BAMoutput {
    let mut n_bins = p.out_bam_coord_nbins;
    let bin_size = p.chunk_out_bam_size_bytes / n_bins as u64;
    let bam_array_size = bin_size * n_bins as u64;
    let bam_array = vec![0u8; bam_array_size as usize];
    let bam_dir = format!("{}{}", tmp_dir, i_chunk as u32);
    let bin_buffers = vec![Vec::new(); n_bins as usize];
    let bin_streams = vec![Vec::new(); n_bins as usize];
    let bin_stream_by_sjout = vec![false; n_bins as usize];
    let bin_bytes = vec![0u64; n_bins as usize];
    let bin_total_n = vec![0u64; n_bins as usize];
    let bin_total_bytes = vec![0u64; n_bins as usize];
    let bin_size1 = bin_size * (n_bins as u64 - 1);
    n_bins = 1;

    crate::bam_output::BAMoutput {
        n_bins,
        bin_total_n,
        bin_total_bytes,
        bam_array_size,
        bam_array,
        bin_size,
        bin_size1,
        bin_bytes,
        bin_bytes1: 0,
        bin_buffers,
        bin_streams,
        bin_stream_by_sjout,
        by_sjout_stream: Vec::new(),
        bgzf_bam: Vec::new(),
        bam_dir,
        bin_files: false,
        bin_start: p.out_bam_sorting_bin_start.clone(),
        log: String::new(),
    }
}

/// Path of the temporary file of bin `i_bin` (`by_sjout`: the BySJout file of
/// the unmapped bin) of a coordinate BAMoutput.
pub fn bamoutput_bin_file_path(bam_dir: &str, i_bin: usize, by_sjout: bool) -> String {
    if by_sjout {
        format!("{}/{}.BySJout", bam_dir, i_bin)
    } else {
        format!("{}/{}", bam_dir, i_bin)
    }
}

/// BAMoutput.cpp:17-28: create the thread's directory and (empty) temporary
/// bin files; afterwards bin streams are written to these files.
pub fn bamoutput_open_bin_files(
    bam_output: &mut crate::bam_output::BAMoutput,
    run_dir_perm: u32,
) -> Result<(), String> {
    let _ = crate::create_dir_with_perm(&bam_output.bam_dir, run_dir_perm);
    for i_bin in 0..bam_output.bin_streams.len() {
        let path = bamoutput_bin_file_path(&bam_output.bam_dir, i_bin, false);
        std::fs::File::create(&path).map_err(|err| bin_file_error(&path, err))?;
    }
    bam_output.bin_files = true;
    Ok(())
}

fn bin_file_error(path: &str, err: std::io::Error) -> String {
    crate::error_warning::fatal_error(
        crate::error_warning::EXIT_CODE_FILE_OPEN,
        format!(
            "BAMoutput.cpp:27:BAMoutput: exiting because of *OUTPUT FILE* error: could not create output file {}: {}\nSOLUTION: check that the path exists and you have write permission for this file. Also check \"ulimit -n\" and increase it to allow more open files.\n",
            path, err
        ),
    )
}

#[doc = "Original `BAMoutput::BAMoutput` at STAR/source/BAMoutput.cpp:36. Args: bgzfBAMin: BGZF, Pin: Parameters"]
pub fn bamoutput_l36_bamoutput_bamoutput(
    bgzf_bam_in: Vec<u8>,
    p: &crate::parameters_chimeric::Parameters,
) -> crate::bam_output::BAMoutput {
    crate::bam_output::BAMoutput {
        bam_array_size: p.chunk_out_bam_size_bytes,
        bam_array: vec![0u8; p.chunk_out_bam_size_bytes as usize],
        bin_bytes1: 0,
        bgzf_bam: bgzf_bam_in,
        bin_size: 0,
        bin_streams: Vec::new(),
        bin_buffers: Vec::new(),
        bin_bytes: Vec::new(),
        bin_total_bytes: Vec::new(),
        bin_total_n: Vec::new(),
        n_bins: 0,
        ..Default::default()
    }
}

/// `binStream[iBin]->write(binStart[iBin],binBytes[iBin]); binBytes[iBin]=0;`
/// After coordUnmappedPrepareBySJout the stream of that bin is the
/// `<bin>.BySJout` file.
fn bin_stream_write(
    bam_output: &mut crate::bam_output::BAMoutput,
    i_bin: usize,
) -> Result<(), String> {
    let buf = std::mem::take(&mut bam_output.bin_buffers[i_bin]);
    let by_sjout = bam_output.bin_stream_by_sjout.get(i_bin).copied().unwrap_or(false);
    let res = if bam_output.bin_files {
        if buf.is_empty() {
            Ok(())
        } else {
            let path = bamoutput_bin_file_path(&bam_output.bam_dir, i_bin, by_sjout);
            std::fs::OpenOptions::new()
                .append(true)
                .create(true)
                .open(&path)
                .and_then(|mut file| std::io::Write::write_all(&mut file, &buf))
                .map_err(|err| {
                    crate::error_warning::fatal_error(
                        crate::error_warning::EXIT_CODE_FILE_WRITE,
                        format!(
                            "EXITING because of fatal OUTPUT error: could not write temporary BAM sorting file {}: {}\nSOLUTION: check that the disk is not full\n",
                            path, err
                        ),
                    )
                })
        }
    } else {
        if by_sjout {
            bam_output.by_sjout_stream.extend_from_slice(&buf);
        } else {
            bam_output.bin_streams[i_bin].extend_from_slice(&buf);
        }
        Ok(())
    };
    bam_output.bin_buffers[i_bin] = buf;
    bam_output.bin_buffers[i_bin].clear();
    bam_output.bin_bytes[i_bin] = 0;
    res
}

#[doc = "Original `BAMoutput::unsortedOneAlign` at STAR/source/BAMoutput.cpp:52. Args: bamIn: char, bamSize: uint, bamSize2: uint"]
pub fn bamoutput_l52_bamoutput_unsortedonealign(
    bam_output: &mut crate::bam_output::BAMoutput,
    bam_in: &[u8],
    bam_size: u64,
    bam_size2: u64,
) -> Result<(), String> {
    if bam_size == 0 {
        return Ok(());
    }

    if bam_size as usize > bam_in.len() {
        return Err(format!(
            "malformed BAM record for unsorted output: record size {} exceeds input buffer {}",
            bam_size,
            bam_in.len()
        ));
    }
    if bam_size > bam_output.bam_array_size {
        return Err(format!(
            "malformed BAM record for unsorted output: record size {} exceeds output buffer {}",
            bam_size, bam_output.bam_array_size
        ));
    }

    let needed = bam_output
        .bin_bytes1
        .checked_add(bam_size2)
        .ok_or_else(|| {
            "malformed BAM unsorted output state: bin byte count overflow".to_string()
        })?;
    if needed > bam_output.bam_array_size {
        bam_output
            .bgzf_bam
            .extend_from_slice(&bam_output.bam_array[..bam_output.bin_bytes1 as usize]);
        bam_output.bin_bytes1 = 0;
    }

    let start = bam_output.bin_bytes1 as usize;
    let end = start.checked_add(bam_size as usize).ok_or_else(|| {
        "malformed BAM unsorted output state: bin byte count overflow".to_string()
    })?;
    if end > bam_output.bam_array.len() {
        return Err(format!(
            "malformed BAM record for unsorted output: record size {} exceeds output buffer {}",
            bam_size,
            bam_output.bam_array.len()
        ));
    }
    bam_output.bam_array[start..end].copy_from_slice(&bam_in[..bam_size as usize]);
    bam_output.bin_bytes1 = bam_output.bin_bytes1.checked_add(bam_size).ok_or_else(|| {
        "malformed BAM unsorted output state: bin byte count overflow".to_string()
    })?;
    Ok(())
}

#[doc = "Original `BAMoutput::unsortedFlush` at STAR/source/BAMoutput.cpp:70. Args: "]
pub fn bamoutput_l70_bamoutput_unsortedflush(
    bam_output: &mut crate::bam_output::BAMoutput,
) {
    bam_output
        .bgzf_bam
        .extend_from_slice(&bam_output.bam_array[..bam_output.bin_bytes1 as usize]);
    bam_output.bin_bytes1 = 0;
}

#[doc = "Original `BAMoutput::coordOneAlign` at STAR/source/BAMoutput.cpp:77. Args: bamIn: char, bamSize: uint, iRead: uint"]
pub fn bamoutput_l77_bamoutput_coordonealign(
    bam_output: &mut crate::bam_output::BAMoutput,
    p: &crate::parameters_chimeric::Parameters,
    bam_in: &[u8],
    bam_size: u64,
    i_read: u64,
) -> Result<(), String> {
    let mut i_bin = 0usize;
    if bam_size == 0 {
        return Ok(());
    } else {
        if bam_size as usize > bam_in.len() {
            return Err(format!(
                "malformed BAM record for coordinate output: record size {} exceeds input buffer {}",
                bam_size,
                bam_in.len()
            ));
        }
        if bam_size < 12 {
            return Err(format!(
                "malformed BAM record for coordinate output: record size {} is too small",
                bam_size
            ));
        }
        let bam_in32_1 = u32::from_le_bytes(bam_in[4..8].try_into().unwrap());
        let bam_in32_2 = u32::from_le_bytes(bam_in[8..12].try_into().unwrap());
        let align_g = ((bam_in32_1 as u64) << 32) | bam_in32_2 as u64;
        if bam_in32_1 == u32::MAX {
            i_bin = (p.out_bam_coord_nbins - 1) as usize;
        } else if bam_output.n_bins > 1 {
            let i_bin_i = servicefuns_l239_binarysearch1a(
                align_g,
                &bam_output.bin_start,
                bam_output.n_bins as i32 - 1,
            );
            if i_bin_i < 0 {
                return Err(format!(
                    "malformed BAM record for coordinate output: genomic coordinate {} is outside sorting bins",
                    align_g
                ));
            }
            i_bin = i_bin_i as usize;
        }
    }
    if i_bin >= bam_output.bin_buffers.len() || i_bin >= bam_output.bin_bytes.len() {
        return Err(format!(
            "malformed BAM coordinate output state: bin {} is outside {} bins",
            i_bin,
            bam_output.bin_buffers.len()
        ));
    }

    let limit = if i_bin > 0 || bam_output.n_bins > 1 {
        bam_output.bin_size
    } else {
        bam_output.bin_size1
    };
    let needed = bam_output.bin_bytes[i_bin]
        .checked_add(bam_size)
        .and_then(|v| v.checked_add(8))
        .ok_or_else(|| {
            "malformed BAM coordinate output state: bin byte count overflow".to_string()
        })?;
    if needed > limit {
        if bam_output.n_bins > 1 || i_bin == (p.out_bam_coord_nbins - 1) as usize {
            bin_stream_write(bam_output, i_bin)?;
        } else {
            bamoutput_l118_bamoutput_coordbins(bam_output, p)?;
            if bam_output.n_bins > 1 {
                bamoutput_l77_bamoutput_coordonealign(bam_output, p, bam_in, bam_size, i_read)?;
                return Ok(());
            }
            // bins still undetermined (bin 0 was empty): keep the record in
            // bin 0, the next coordBins call bins it
        }
    }

    bam_output.bin_buffers[i_bin].extend_from_slice(&bam_in[..bam_size as usize]);
    bam_output.bin_bytes[i_bin] = bam_output.bin_bytes[i_bin]
        .checked_add(bam_size)
        .ok_or_else(|| {
            "malformed BAM coordinate output state: bin byte count overflow".to_string()
        })?;
    bam_output.bin_buffers[i_bin].extend_from_slice(&i_read.to_le_bytes());
    bam_output.bin_bytes[i_bin] = bam_output.bin_bytes[i_bin].checked_add(8).ok_or_else(|| {
        "malformed BAM coordinate output state: bin byte count overflow".to_string()
    })?;
    let total_add = bam_size.checked_add(8).ok_or_else(|| {
        "malformed BAM coordinate output state: total byte count overflow".to_string()
    })?;
    bam_output.bin_total_bytes[i_bin] = bam_output.bin_total_bytes[i_bin]
        .checked_add(total_add)
        .ok_or_else(|| {
            "malformed BAM coordinate output state: total byte count overflow".to_string()
        })?;
    bam_output.bin_total_n[i_bin] =
        bam_output.bin_total_n[i_bin]
            .checked_add(1)
            .ok_or_else(|| {
                "malformed BAM coordinate output state: record count overflow".to_string()
            })?;
    Ok(())
}

#[doc = "Original `BAMoutput::coordBins` at STAR/source/BAMoutput.cpp:118. Args: "]
pub fn bamoutput_l118_bamoutput_coordbins(
    bam_output: &mut crate::bam_output::BAMoutput,
    p: &crate::parameters_chimeric::Parameters,
) -> Result<(), String> {
    bam_output.n_bins = p.out_bam_coord_nbins;

    // Bin starts are computed once per run, by the first coordBins call (on
    // any thread/chunk) that has mapped reads, and shared through
    // Parameters::shared_map_state (upstream: shared P under mutexBAMsortBins).
    let n_bins = bam_output.n_bins as usize;
    let bin_total_n0 = bam_output.bin_total_n[0];
    let bin_buffer0 = &bam_output.bin_buffers[0];
    let bin_start_in = &bam_output.bin_start;
    let mut log = String::new();
    let bins = crate::read_align_chunk_map_chunk::shared_bam_sorting_bins_determine(p, bin_total_n0 > 0, |_p| {
        if bin_total_n0 == 0 {
            // STAR-DEVIATION: upstream reads the uninitialized startPos[0] here
            // and sets every bin start to garbage. With no mapped reads there
            // is nothing to base the bins on; leave them undetermined so a
            // later coordBins call with data determines them.
            return Ok(None);
        }
        let mut start_pos = Vec::with_capacity(bin_total_n0 as usize + 1);
        let mut ib = 0usize;
        for _ in 0..bin_total_n0 {
            if ib + 12 > bin_buffer0.len() {
                return Err(
                    "malformed BAM coordinate bin buffer: truncated record header".to_string(),
                );
            }
            let bam_in32_0 = u32::from_le_bytes(bin_buffer0[ib..ib + 4].try_into().unwrap());
            let bam_in32_1 = u32::from_le_bytes(bin_buffer0[ib + 4..ib + 8].try_into().unwrap());
            let bam_in32_2 =
                u32::from_le_bytes(bin_buffer0[ib + 8..ib + 12].try_into().unwrap());
            start_pos.push(((bam_in32_1 as u64) << 32) | bam_in32_2 as u64);
            let next = ib
                .checked_add(bam_in32_0 as usize)
                .and_then(|v| v.checked_add(4 + 8))
                .ok_or_else(|| {
                    "malformed BAM coordinate bin buffer: record size overflow".to_string()
                })?;
            if next > bin_buffer0.len() {
                return Err(
                    "malformed BAM coordinate bin buffer: truncated record body".to_string()
                );
            }
            ib = next;
        }
        start_pos.sort_unstable();

        log.push_str(&format!("BAM sorting: {} mapped reads\n", bin_total_n0));
        log.push_str("BAM sorting bins genomic start loci:\n");

        let mut bins = bin_start_in.clone();
        if bins.len() < n_bins {
            bins.resize(n_bins, 0);
        }
        bins[0] = 0;
        for ib in 1..n_bins.saturating_sub(1) {
            bins[ib] = start_pos[bin_total_n0 as usize / (n_bins - 1) * ib];
            log.push_str(&format!(
                "{}\t{}\t{}\n",
                ib,
                bins[ib] >> 32,
                (bins[ib] << 32) >> 32
            ));
        }
        Ok(Some(bins))
    })?;
    bam_output.log.push_str(&log);
    match bins {
        Some(bins) => bam_output.bin_start = bins,
        None => {
            // bins undetermined (bin 0 empty, no thread decided yet): stay
            // with one bin so that a later coordBins call decides them,
            // instead of binning later records against the initial starts
            // (a7-6). Bin 0 is empty, nothing to redistribute.
            bam_output.n_bins = 1;
            return Ok(());
        }
    }

    let bin_total_n_old = bam_output.bin_total_n[0];
    let bin_start_old = bam_output.bin_buffers[0].clone();
    bam_output.bin_buffers[0].clear();
    bam_output.bin_bytes[0] = 0;
    bam_output.bin_total_n[0] = 0;
    bam_output.bin_total_bytes[0] = 0;

    let mut ib = 0usize;
    for _ in 0..bin_total_n_old {
        if ib + 4 > bin_start_old.len() {
            return Err(
                "malformed BAM coordinate bin buffer: truncated stored record size".to_string(),
            );
        }
        let bam_in32_0 = u32::from_le_bytes(bin_start_old[ib..ib + 4].try_into().unwrap());
        let ib1 = ib
            .checked_add(bam_in32_0 as usize)
            .and_then(|v| v.checked_add(4))
            .ok_or_else(|| {
                "malformed BAM coordinate bin buffer: stored record size overflow".to_string()
            })?;
        if ib1
            .checked_add(8)
            .is_none_or(|end| end > bin_start_old.len())
        {
            return Err(
                "malformed BAM coordinate bin buffer: truncated stored read order".to_string(),
            );
        }
        let i_read = u64::from_le_bytes(bin_start_old[ib1..ib1 + 8].try_into().unwrap());
        bamoutput_l77_bamoutput_coordonealign(
            bam_output,
            p,
            &bin_start_old[ib..ib1],
            bam_in32_0 as u64 + 4,
            i_read,
        )?;
        ib = ib1 + 8;
    }
    Ok(())
}

#[doc = "Original `BAMoutput::coordFlush` at STAR/source/BAMoutput.cpp:168. Args: "]
pub fn bamoutput_l168_bamoutput_coordflush(
    bam_output: &mut crate::bam_output::BAMoutput,
    p: &crate::parameters_chimeric::Parameters,
) -> Result<(), String> {
    if bam_output.n_bins == 1 {
        bamoutput_l118_bamoutput_coordbins(bam_output, p)?;
    }
    // all bins, including the unmapped one, also when the bins stayed
    // undetermined (no mapped reads in this thread)
    let n_bins = std::cmp::max(bam_output.n_bins, p.out_bam_coord_nbins) as usize;
    for i_bin in 0..n_bins.min(bam_output.bin_buffers.len()) {
        bin_stream_write(bam_output, i_bin)?;
    }
    Ok(())
}

#[doc = "Original `BAMoutput::coordUnmappedPrepareBySJout` at STAR/source/BAMoutput.cpp:179. Args: "]
pub fn bamoutput_l179_bamoutput_coordunmappedpreparebysjout(
    bam_output: &mut crate::bam_output::BAMoutput,
    p: &crate::parameters_chimeric::Parameters,
) -> Result<(), String> {
    let i_bin = (p.out_bam_coord_nbins - 1) as usize;
    if i_bin >= bam_output.bin_buffers.len() {
        return Ok(());
    }
    bin_stream_write(bam_output, i_bin)?;
    // binStream[iBin] now refers to "<bin>.BySJout"
    bam_output.bin_stream_by_sjout[i_bin] = true;
    if bam_output.bin_files {
        let path = bamoutput_bin_file_path(&bam_output.bam_dir, i_bin, true);
        std::fs::File::create(&path).map_err(|err| bin_file_error(&path, err))?;
    }
    Ok(())
}
