#![allow(non_snake_case)]
#![allow(non_camel_case_types)]
#![allow(unused_imports)]

use crate::*;

/// Where the coordinate-sorting bins come from.
pub enum BamSortBinSource<'a> {
    /// In-memory bin streams: for each bin, one stream per thread; for the
    /// last (unmapped) bin, each thread's stream followed by its BySJout
    /// stream (see [`bamsortbycoordinate_collect_temp_files`]).
    Memory(&'a [Vec<Vec<u8>>]),
    /// Temporary files `<outBAMsortTmpDir><thread>/<bin>[.BySJout]` written
    /// while mapping (BAMoutput with `bin_files`), removed once read.
    Files,
}

#[doc = "Original `bamSortByCoordinate` at STAR/source/bamSortByCoordinate.cpp:8. Args: P: Parameters, RAchunk: ReadAlignChunk, genome: Genome, solo: Solo"]
pub fn bamsortbycoordinate_l8_bamsortbycoordinate(
    p: &mut crate::parameters_chimeric::Parameters,
    ra_chunk: &[crate::read_align_chunk::ReadAlignChunk],
    genome: &crate::genome::Genome,
    temp_files_by_bin: &[Vec<Vec<u8>>],
) -> Result<crate::read_align_chunk::BamSortByCoordinateResult, String> {
    let mut output_bam = Vec::new();
    let mut result = bamsortbycoordinate_to_sink(
        p,
        ra_chunk,
        genome,
        BamSortBinSource::Memory(temp_files_by_bin),
        &mut output_bam,
    )?;
    result.output_bam = output_bam;
    Ok(result)
}

/// bamSortByCoordinate writing the sorted BAM (header, then bins in order:
/// bam_cat of the bin files) to `out`. Bins are loaded, sorted and written one
/// at a time, so memory is bounded by the largest bin (<= limitBAMsortRAM)
/// plus the output buffer.
pub fn bamsortbycoordinate_to_sink(
    p: &mut crate::parameters_chimeric::Parameters,
    ra_chunk: &[crate::read_align_chunk::ReadAlignChunk],
    genome: &crate::genome::Genome,
    source: BamSortBinSource<'_>,
    out: &mut dyn crate::in_out_streams::BamSink,
) -> Result<crate::read_align_chunk::BamSortByCoordinateResult, String> {
    let mut result = crate::read_align_chunk::BamSortByCoordinateResult::default();
    if !p.out_bam_coord {
        return Ok(result);
    }

    p.bam_sorting_log.push_str(&format!(
        "{} ..... started sorting BAM\n",
        timefunctions_l4_timemonthdaytime()
    ));
    let n_bins = p.out_bam_coord_nbins as usize;
    let n_threads = (p.run_thread_n.max(0) as usize).min(ra_chunk.len());
    let bin_stat = |ibin: usize, total_n: bool| -> u64 {
        ra_chunk[..n_threads]
            .iter()
            .map(|chunk| {
                let bam = &chunk.chunk_out_bam_coord;
                let v = if total_n {
                    &bam.bin_total_n
                } else {
                    &bam.bin_total_bytes
                };
                v.get(ibin).copied().unwrap_or(0)
            })
            .sum()
    };

    let mut max_mem = 0u64;
    for ibin in 0..n_bins.saturating_sub(1) {
        let bin_s = bin_stat(ibin, false) + 24 * bin_stat(ibin, true);
        if bin_s > max_mem {
            max_mem = bin_s;
        }
    }

    let unmapped_reads_n = if n_bins > 0 {
        bin_stat(n_bins - 1, true)
    } else {
        0
    };
    result.max_mem = max_mem;
    result.unmapped_reads_n = unmapped_reads_n;
    p.bam_sorting_log
        .push_str(&format!("Max memory needed for sorting = {}\n", max_mem));

    let header = bamfunctions_l77_outbamwriteheader(
        &p.sam_header_sorted_coord,
        &genome.chr_name_all,
        &genome.chr_length_all,
    );
    if max_mem > p.limit_bam_sort_ram {
        return Err(format!(
            "EXITING because of fatal ERROR: not enough memory for BAM sorting: \nSOLUTION: re-run STAR with at least --limitBAMsortRAM {}",
            max_mem + 1_000_000_000
        ));
    } else if max_mem == 0 && unmapped_reads_n == 0 {
        p.bam_sorting_log
            .push_str("WARNING: nothing to sort - no output alignments\n");
        out.bam_header(&header)?;
        return Ok(result);
    }

    // Upstream sorts the bins into files b<iBin> (unmapped bin first) on
    // outBAMsortingThreadNactual threads and bam_cat's them in bin order
    // keeping the first header. Here batches of up to that many mapped bins
    // are loaded and sorted in parallel (total memory binS+24*binN of the
    // batch < limitBAMsortRAM, as upstream's totalMem wait), then written in
    // bin order straight into the output, whose writer deflates in parallel:
    // same bytes as one bin at a time.
    out.bam_header(&header)?;
    let n_sort_threads = (p.out_bam_sorting_thread_nactual as usize).max(1);
    let p_ro: &crate::parameters_chimeric::Parameters = p;
    let load_bin = |ibin: usize, bin_s: u64| -> Result<Vec<u8>, String> {
        match &source {
            BamSortBinSource::Memory(files_by_bin) => {
                let files = files_by_bin.get(ibin).map(|v| v.as_slice()).unwrap_or(&[]);
                let mut bam_in = Vec::with_capacity(bin_s as usize);
                for it in 0..n_threads {
                    bam_in.extend_from_slice(files.get(it).map(|v| v.as_slice()).unwrap_or(&[]));
                }
                if bam_in.len() as u64 != bin_s {
                    return Err(format!(
                        "EXITING because of FATAL ERROR: number of bytes expected from the BAM bin does not agree with the actual size on disk: Expected bin size={} ; size on disk={} ; bin number={}\n",
                        bin_s,
                        bam_in.len(),
                        ibin
                    ));
                }
                Ok(bam_in)
            }
            BamSortBinSource::Files => {
                crate::bam_bin_sort_by_coordinate::bambinsortbycoordinate_load_files(
                    ibin as u32,
                    bin_s,
                    n_threads as u64,
                    &p_ro.out_bam_sort_tmp_dir,
                )
            }
        }
    };
    let load_and_sort = |(ibin, bin_n, bin_s): (usize, u64, u64)| -> Result<(Vec<u8>, Vec<[u64; 3]>), String> {
        let bam_in = load_bin(ibin, bin_s)?;
        let start_pos = crate::bam_bin_sort_by_coordinate::bambinsortbycoordinate_sort_index(
            ibin as u32,
            bin_n,
            &bam_in,
        )?;
        Ok((bam_in, start_pos))
    };

    let n_mapped_bins = n_bins.saturating_sub(1);
    let mut ibin = 0usize;
    while ibin < n_mapped_bins {
        // next batch: consecutive non-empty bins, at most n_sort_threads,
        // total memory below limitBAMsortRAM
        let mut batch: Vec<(usize, u64, u64)> = Vec::new();
        let mut batch_mem = 0u64;
        while ibin < n_mapped_bins && batch.len() < n_sort_threads {
            let bin_n = bin_stat(ibin, true);
            let bin_s = bin_stat(ibin, false);
            if bin_s == 0 {
                ibin += 1;
                continue;
            }
            let new_mem = bin_s + bin_n * 24;
            if batch.is_empty() {
                // STAR-DEVIATION: upstream waits forever when a single bin
                // needs exactly the limit.
                if new_mem >= p_ro.limit_bam_sort_ram {
                    return Err(format!(
                        "EXITING because of fatal ERROR: not enough memory for BAM sorting: \nSOLUTION: re-run STAR with at least --limitBAMsortRAM {}",
                        new_mem + 1_000_000_000
                    ));
                }
            } else if batch_mem + new_mem >= p_ro.limit_bam_sort_ram {
                break;
            }
            batch.push((ibin, bin_n, bin_s));
            batch_mem += new_mem;
            ibin += 1;
        }
        if batch.is_empty() {
            continue;
        }
        let sorted: Vec<Result<(Vec<u8>, Vec<[u64; 3]>), String>> = if batch.len() == 1 {
            vec![load_and_sort(batch[0])]
        } else {
            std::thread::scope(|scope| {
                let handles: Vec<_> = batch
                    .iter()
                    .map(|&bin| scope.spawn(move || load_and_sort(bin)))
                    .collect();
                handles
                    .into_iter()
                    .map(|h| {
                        h.join().unwrap_or_else(|_| {
                            Err("EXITING because of FATAL ERROR: BAM sorting thread failed"
                                .to_string())
                        })
                    })
                    .collect()
            })
        };
        for (&(bin, _, _), res) in batch.iter().zip(sorted) {
            let (bam_in, start_pos) = res?;
            crate::bam_bin_sort_by_coordinate::bambinsortbycoordinate_write_sorted(
                &bam_in, &start_pos, p_ro, out,
            )?;
            drop((bam_in, start_pos));
            for it in 0..n_threads {
                result.removed_files.push(
                    crate::bam_bin_sort_by_coordinate::bambinsortbycoordinate_file_name(
                        &p_ro.out_bam_sort_tmp_dir,
                        it as u64,
                        bin as u32,
                    ),
                );
            }
            result
                .bin_names
                .push(format!("{}/b{}", p_ro.out_bam_sort_tmp_dir, bin));
        }
    }

    // last bin: unmapped reads, merged from the thread streams
    if n_bins > 0 && bin_stat(n_bins - 1, false) > 0 {
        let ibin = n_bins - 1;
        let names = crate::bam_bin_sort_unmapped::bambinsortunmapped_file_names(
            ibin as u32,
            n_threads as u64,
            &p_ro.out_bam_sort_tmp_dir,
        );
        let mut readers: Vec<Box<dyn std::io::BufRead + '_>> = Vec::with_capacity(names.len());
        match &source {
            BamSortBinSource::Memory(files_by_bin) => {
                let files = files_by_bin.get(ibin).map(|v| v.as_slice()).unwrap_or(&[]);
                for it in 0..names.len() {
                    readers.push(Box::new(std::io::Cursor::new(
                        files.get(it).map(|v| v.as_slice()).unwrap_or(&[]),
                    )));
                }
            }
            BamSortBinSource::Files => {
                for name in &names {
                    // a missing BySJout file is empty (ifstream open fails,
                    // nothing is read)
                    match std::fs::File::open(name) {
                        Ok(file) => readers
                            .push(Box::new(std::io::BufReader::with_capacity(1 << 16, file))),
                        Err(_) => readers.push(Box::new(std::io::Cursor::new(&[][..]))),
                    }
                }
            }
        }
        crate::bam_bin_sort_unmapped::bambinsortunmapped_merge(&mut readers, &names, p_ro, out)?;
        drop(readers);
        if matches!(source, BamSortBinSource::Files) {
            for name in &names {
                let _ = std::fs::remove_file(name);
            }
        }
        result.removed_files.extend(names);
        result
            .bin_names
            .push(format!("{}/b{}", p_ro.out_bam_sort_tmp_dir, ibin));
    }

    Ok(result)
}

/// Move the per-thread in-memory bin streams out of the chunks, in the order
/// bamSortByCoordinate/BAMbinSort* expect: for each bin, one stream per
/// thread; for the last (unmapped) bin, each thread's stream followed by its
/// `<bin>.BySJout` stream. The chunks keep their bin counters.
pub fn bamsortbycoordinate_collect_temp_files(
    p: &crate::parameters_chimeric::Parameters,
    ra_chunks: &mut [crate::read_align_chunk::ReadAlignChunk],
) -> Vec<Vec<Vec<u8>>> {
    let n_bins = p.out_bam_coord_nbins as usize;
    let mut files = vec![Vec::new(); n_bins];
    for (ibin, bin_files) in files.iter_mut().enumerate() {
        for chunk in ra_chunks.iter_mut().take(p.run_thread_n.max(0) as usize) {
            let bam = &mut chunk.chunk_out_bam_coord;
            bin_files.push(
                bam.bin_streams
                    .get_mut(ibin)
                    .map(std::mem::take)
                    .unwrap_or_default(),
            );
            if ibin + 1 == n_bins {
                bin_files.push(std::mem::take(&mut bam.by_sjout_stream));
            }
        }
    }
    files
}
