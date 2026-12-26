#![allow(non_snake_case)]
#![allow(non_camel_case_types)]
#![allow(unused_imports)]

use crate::*;

/// Mapping-time state shared by all chunks and threads of one run.
///
/// Upstream STAR has a single `Parameters P` object that every thread
/// references, and a few routines write run-time state into it while mapping
/// (under a mutex). In star-rs, `mapChunk` works on a per-chunk clone of
/// `Parameters` (`p_one_read`), so such writes would be lost when the chunk
/// ends, and would never be seen by other threads.
///
/// Mechanism: `Parameters::shared_map_state` holds an `Arc` to this struct.
/// Cloning `Parameters` clones the `Arc`, so every clone made for a chunk or a
/// thread refers to the same state. Writers lock the relevant field, update it
/// and copy the result into their own `Parameters`; `mapChunk` calls
/// [`shared_map_state_apply`] right after cloning `p`, so state determined by
/// earlier chunks (or other threads) is visible before the first read is
/// mapped.
///
/// To add new shared state (e.g. STARsolo CB-name map / UMI length): add a
/// `Mutex<...>` field here, write it under the lock where upstream writes `P`,
/// and copy it into the `Parameters` clone in [`shared_map_state_apply`] (or
/// read it directly through the handle).
#[derive(Debug, Default)]
pub struct SharedMapState {
    /// `P.outBAMsortingBinStart` once determined by the first `coordBins`
    /// that saw mapped reads (BAMoutput.cpp:118-146, mutexBAMsortBins).
    /// `None` = not determined yet (upstream: `outBAMsortingBinStart[0]!=0`).
    pub bam_sorting_bin_start: std::sync::Mutex<Option<Vec<u64>>>,
}

/// Shared handle stored in `Parameters`. `Clone` shares the state; `Default`
/// creates fresh state; equality ignores it (it is run-time scratch state, not
/// configuration).
#[derive(Clone, Debug, Default)]
pub struct SharedMapStateHandle(pub std::sync::Arc<SharedMapState>);

impl PartialEq for SharedMapStateHandle {
    fn eq(&self, _other: &Self) -> bool {
        true
    }
}

impl SharedMapStateHandle {
    /// Fresh state not shared with any existing `Parameters` clone.
    pub fn reset(&mut self) {
        *self = Self::default();
    }
}

/// Which branch of `ReadAlign::writeSAM` (ReadAlign_outputAlignments.cpp:131)
/// produced a BAM request; decides which BAM outputs receive the record and
/// with which sort key.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum BamRequestKind {
    /// Mapped alignment: unsorted + coordinate (key iReadAll<<32|iTr<<8|iFrag).
    #[default]
    Mapped,
    /// outSAMunmapped Within KeepPairs: unmapped mate of a single-mate
    /// alignment, unsorted BAM only.
    KeepPairsMate,
    /// Unmapped mate of a single-end-aligned PE read: coordinate BAM, and
    /// unsorted BAM unless KeepPairs (which already wrote it).
    UnmappedMate,
    /// Completely unmapped read: unsorted, transcriptome (quant) and
    /// coordinate BAM.
    UnmappedRead,
}

fn lock_shared<T>(m: &std::sync::Mutex<T>) -> std::sync::MutexGuard<'_, T> {
    // A poisoned lock only means another thread panicked while holding it; the
    // data are plain values, so keep going.
    m.lock().unwrap_or_else(|e| e.into_inner())
}

/// Copy shared mapping-time state into a `Parameters` value (the coordinate
/// BAM sorting bins once they are determined).
pub fn shared_map_state_apply(p: &mut crate::parameters_chimeric::Parameters) {
    let bins = lock_shared(&p.shared_map_state.0.bam_sorting_bin_start).clone();
    if let Some(bins) = bins {
        p.out_bam_sorting_bin_start = bins;
    }
}

/// `coordBins` critical section (BAMoutput.cpp:122-146): if no thread has
/// determined the bin starts yet, compute them with `compute` (which returns
/// `None` when it has no data) and publish them. Returns the run-wide bin
/// starts if they are determined (by this call or earlier).
///
/// Multi-threaded mapping: upstream lets the first thread (in time) whose
/// buffer fills decide. star-rs makes the choice deterministic: before
/// deciding, a thread with data waits until no other thread can still reach
/// this point in an earlier chunk (input order), see
/// [`crate::map_threads_spawn::chunk_turn_wait`]. With one thread this is the
/// upstream behavior.
pub fn shared_bam_sorting_bins_determine<F>(
    p: &crate::parameters_chimeric::Parameters,
    has_data: bool,
    compute: F,
) -> Result<Option<Vec<u64>>, String>
where
    F: FnOnce(&crate::parameters_chimeric::Parameters) -> Result<Option<Vec<u64>>, String>,
{
    let handle = p.shared_map_state.clone();
    {
        let guard = lock_shared(&handle.0.bam_sorting_bin_start);
        if guard.is_some() || !has_data {
            return Ok(guard.clone());
        }
    }
    crate::map_threads_spawn::chunk_turn_wait();
    let mut guard = lock_shared(&handle.0.bam_sorting_bin_start);
    if guard.is_none() {
        if let Some(bins) = compute(p)? {
            *guard = Some(bins);
        }
    }
    Ok(guard.clone())
}

/// Unmapped / chimeric text kept in a chunk before it is flushed.
const STREAM_FLUSH_BYTES: usize = 8 << 20;

fn out_chim_sam(
    sinks: &crate::in_out_streams::OutputSinksHandle,
    result: &mut crate::read_align_chunk::ReadAlignChunkMapChunkResult,
    text: &str,
) -> Result<(), String> {
    if !text.is_empty() && !sinks.write_chim_sam(text.as_bytes())? {
        result.chimeric_sam_output.push_str(text);
    }
    Ok(())
}

fn out_chim_junction(
    sinks: &crate::in_out_streams::OutputSinksHandle,
    result: &mut crate::read_align_chunk::ReadAlignChunkMapChunkResult,
    text: &str,
) -> Result<(), String> {
    if !text.is_empty() && !sinks.write_chim_junction(text.as_bytes())? {
        result.chimeric_junction_output.push_str(text);
    }
    Ok(())
}

#[doc = "Original `ReadAlignChunk::mapChunk` at STAR/source/ReadAlignChunk_mapChunk.cpp:7. Args: "]
pub fn readalignchunk_mapchunk_l7_readalignchunk_mapchunk<F>(
    chunk: &mut crate::read_align_chunk::ReadAlignChunk,
    p: &crate::parameters_chimeric::Parameters,
    stats_all: &mut crate::stats::Stats,
    time_current: libc::time_t,
    one_read: F,
    real_context: Option<(
        &crate::genome::Genome,
        &mut crate::transcriptome::Transcriptome,
    )>,
) -> Result<crate::read_align_chunk::ReadAlignChunkMapChunkResult, String>
where
    F: FnMut(&mut crate::read_align::ReadAlign) -> i32,
{
    readalignchunk_mapchunk_mut(chunk, p, stats_all, time_current, one_read, real_context)
}

/// mapChunk on the run's (shared) `Parameters`, like upstream's single `P`:
/// mapping-time state written by the read path (coordinate-sorting bins,
/// BAM sorting log, solo UMI length) stays in `p`. No per-chunk copy of `p`
/// (a2-11/a4-3: the copy duplicated large read-only data such as the STARsolo
/// whitelist for every chunk).
pub fn readalignchunk_mapchunk_mut<F>(
    chunk: &mut crate::read_align_chunk::ReadAlignChunk,
    p: &crate::parameters_chimeric::Parameters,
    stats_all: &mut crate::stats::Stats,
    time_current: libc::time_t,
    one_read: F,
    real_context: Option<(
        &crate::genome::Genome,
        &mut crate::transcriptome::Transcriptome,
    )>,
) -> Result<crate::read_align_chunk::ReadAlignChunkMapChunkResult, String>
where
    F: FnMut(&mut crate::read_align::ReadAlign) -> i32,
{
    if !chunk.ra.clip_mates.is_empty()
        && !chunk.ra.clip_mates[0].is_empty()
        && !chunk.chunk_in.is_empty()
    {
        let ch_size = chunk
            .chunk_in_size_bytes_total
            .first()
            .copied()
            .unwrap_or(chunk.chunk_in[0].len() as u64);
        clipmate_clipchunk_l7_clipmate_clipchunk(
            &mut chunk.ra.clip_mates[0][0],
            &mut chunk.chunk_in[0],
            ch_size,
        )?;
    }

    // Move the input buffers out of `chunk` while it is mutably borrowed by the
    // mapping code (no aliasing, no unsafe), and put them back afterwards.
    let chunk_inputs = std::mem::take(&mut chunk.chunk_in);
    let mut real_read_inputs: Vec<std::io::Cursor<&[u8]>> = chunk_inputs
        .iter()
        .map(|input| std::io::Cursor::new(input.as_slice()))
        .collect();
    let mut read_streams: Vec<&mut dyn std::io::BufRead> = real_read_inputs
        .iter_mut()
        .map(|input| input as &mut dyn std::io::BufRead)
        .collect();
    let result = readalignchunk_mapchunk_with_read_streams_mut(
        chunk,
        p,
        stats_all,
        time_current,
        one_read,
        real_context,
        &mut read_streams,
    );
    drop(read_streams);
    drop(real_read_inputs);
    chunk.chunk_in = chunk_inputs;
    result
}

#[doc = "STAR direct API helper: map a chunk using caller-supplied FASTQ-like read streams instead of chunk_in buffers."]
pub fn readalignchunk_mapchunk_l7_readalignchunk_mapchunk_with_read_streams<F>(
    chunk: &mut crate::read_align_chunk::ReadAlignChunk,
    p: &crate::parameters_chimeric::Parameters,
    stats_all: &mut crate::stats::Stats,
    time_current: libc::time_t,
    one_read: F,
    real_context: Option<(
        &crate::genome::Genome,
        &mut crate::transcriptome::Transcriptome,
    )>,
    read_streams: &mut [&mut dyn std::io::BufRead],
) -> Result<crate::read_align_chunk::ReadAlignChunkMapChunkResult, String>
where
    F: FnMut(&mut crate::read_align::ReadAlign) -> i32,
{
    readalignchunk_mapchunk_with_read_streams_mut(
        chunk,
        p,
        stats_all,
        time_current,
        one_read,
        real_context,
        read_streams,
    )
}

/// [`readalignchunk_mapchunk_l7_readalignchunk_mapchunk_with_read_streams`] on
/// the run's `Parameters` (see [`readalignchunk_mapchunk_mut`]).
pub fn readalignchunk_mapchunk_with_read_streams_mut<F>(
    chunk: &mut crate::read_align_chunk::ReadAlignChunk,
    p: &crate::parameters_chimeric::Parameters,
    stats_all: &mut crate::stats::Stats,
    time_current: libc::time_t,
    one_read: F,
    real_context: Option<(
        &crate::genome::Genome,
        &mut crate::transcriptome::Transcriptome,
    )>,
    read_streams: &mut [&mut dyn std::io::BufRead],
) -> Result<crate::read_align_chunk::ReadAlignChunkMapChunkResult, String>
where
    F: FnMut(&mut crate::read_align::ReadAlign) -> i32,
{
    readalignchunk_mapchunk_with_next_read_mut(
        chunk,
        p,
        stats_all,
        time_current,
        one_read,
        real_context,
        |ra,
         p_one_read,
         map_gen,
         transcriptome,
         pe_merge_ra,
         wasp_ra,
         chunk_out_sj,
         chunk_out_sj1,
         chunk_out_filter_by_sjout_files,
         chunk_out_unmapped_reads_stream,
         out_sam_stream| {
            readalign_oneread_l8_readalign_oneread(
                ra,
                read_streams,
                p_one_read,
                map_gen,
                transcriptome,
                None,
                None,
                None,
                pe_merge_ra,
                wasp_ra,
                None,
                &[],
                chunk_out_sj,
                chunk_out_sj1,
                chunk_out_filter_by_sjout_files,
                chunk_out_unmapped_reads_stream,
                out_sam_stream,
                0.0,
                None,
            )
        },
    )
}

pub fn readalignchunk_mapchunk_l7_readalignchunk_mapchunk_with_next_read<F, N>(
    chunk: &mut crate::read_align_chunk::ReadAlignChunk,
    p: &crate::parameters_chimeric::Parameters,
    stats_all: &mut crate::stats::Stats,
    time_current: libc::time_t,
    one_read: F,
    real_context: Option<(
        &crate::genome::Genome,
        &mut crate::transcriptome::Transcriptome,
    )>,
    next_one_read: N,
) -> Result<crate::read_align_chunk::ReadAlignChunkMapChunkResult, String>
where
    F: FnMut(&mut crate::read_align::ReadAlign) -> i32,
    N: FnMut(
        &mut crate::read_align::ReadAlign,
        &crate::parameters_chimeric::Parameters,
        &crate::genome::Genome,
        &mut crate::transcriptome::Transcriptome,
        &mut crate::read_align::ReadAlign,
        &mut crate::read_align::ReadAlign,
        &mut crate::out_sj::OutSJ,
        &mut crate::out_sj::OutSJ,
        &mut [String],
        &mut [String],
        &mut String,
    ) -> Result<crate::quantifications::ReadAlignOneReadResult, String>,
{
    readalignchunk_mapchunk_with_next_read_mut(
        chunk,
        p,
        stats_all,
        time_current,
        one_read,
        real_context,
        next_one_read,
    )
}

/// Core of mapChunk, on the run's `Parameters` (see [`readalignchunk_mapchunk_mut`]).
pub fn readalignchunk_mapchunk_with_next_read_mut<F, N>(
    chunk: &mut crate::read_align_chunk::ReadAlignChunk,
    p: &crate::parameters_chimeric::Parameters,
    stats_all: &mut crate::stats::Stats,
    time_current: libc::time_t,
    mut one_read: F,
    mut real_context: Option<(
        &crate::genome::Genome,
        &mut crate::transcriptome::Transcriptome,
    )>,
    mut next_one_read: N,
) -> Result<crate::read_align_chunk::ReadAlignChunkMapChunkResult, String>
where
    F: FnMut(&mut crate::read_align::ReadAlign) -> i32,
    N: FnMut(
        &mut crate::read_align::ReadAlign,
        &crate::parameters_chimeric::Parameters,
        &crate::genome::Genome,
        &mut crate::transcriptome::Transcriptome,
        &mut crate::read_align::ReadAlign,
        &mut crate::read_align::ReadAlign,
        &mut crate::out_sj::OutSJ,
        &mut crate::out_sj::OutSJ,
        &mut [String],
        &mut [String],
        &mut String,
    ) -> Result<crate::quantifications::ReadAlignOneReadResult, String>,
{
    stats_l4_stats_resetn(&mut chunk.ra.stats_ra);

    // With the ordered committer the SAM output is already in input chunk
    // order, which is what the per-chunk files of PairedKeepInputOrder give.
    let paired_keep_input_order = p.out_sam_order == "PairedKeepInputOrder"
        && p.run_thread_n > 1
        && chunk.out_order.is_none();
    let mut result = crate::read_align_chunk::ReadAlignChunkMapChunkResult::default();
    if paired_keep_input_order {
        chunk.chunk_out_bam_file_name = format!(
            "{}/Aligned.tmp.sam.chunk{}",
            p.out_file_tmp, chunk.i_chunk_in
        );
        result.paired_keep_input_order_tmp_name = Some(chunk.chunk_out_bam_file_name.clone());
    }

    let mut read_status = 0;
    let mut pe_merge_ra = crate::read_align::ReadAlign::default();
    let mut wasp_ra = crate::read_align::ReadAlign::default();
    let mut chunk_out_unmapped_reads_stream = vec![String::new(); p.read_nends as usize];
    let sinks = chunk.out_sinks.clone();
    while read_status == 0 {
        chunk.ra.out_bam_bytes = 0;
        if let Some((map_gen, transcriptome)) = real_context.as_mut() {
            if chunk.chunk_out_filter_by_sjout_files.len() < p.read_nends as usize {
                chunk
                    .chunk_out_filter_by_sjout_files
                    .resize(p.read_nends as usize, String::new());
            }
            let mut out_sam_stream = String::new();
            let one_read_result = next_one_read(
                &mut chunk.ra,
                p,
                *map_gen,
                &mut **transcriptome,
                &mut pe_merge_ra,
                &mut wasp_ra,
                &mut chunk.chunk_out_sj,
                &mut chunk.chunk_out_sj1,
                &mut chunk.chunk_out_filter_by_sjout_files,
                &mut chunk_out_unmapped_reads_stream,
                &mut out_sam_stream,
            )?;
            if one_read_result.status == 0 {
                if let Some(chimeric_detection) = &one_read_result.pe_overlap.chimeric_detection {
                    if let Some(old_output) = &chimeric_detection.old_output {
                        out_chim_sam(&sinks, &mut result, &old_output.chim_sam)?;
                        out_chim_junction(&sinks, &mut result, &old_output.chim_junction)?;
                        for request in &old_output.bam_requests {
                            let chim_bam =
                                chimericalign_chimericbamoutput_l7_chimericalign_chimericbamoutput(
                                    &request.al1,
                                    &request.al2,
                                    &chunk.ra,
                                    map_gen,
                                    request.i_tr,
                                    request.chim_n,
                                    request.is_best_chim_align,
                                    p,
                                );
                            let chim_records = chimericalign_chimericbamoutput_records(
                                &chim_bam,
                                &map_gen.chr_name,
                                |bam_request| {
                                    readalign_alignbam_l47_readalign_alignbam(
                                        &mut chunk.ra,
                                        p,
                                        map_gen,
                                        &bam_request.transcript,
                                        bam_request.n_tr_out,
                                        bam_request.i_tr_out,
                                        bam_request.tr_chr_start,
                                        bam_request.mate_chr,
                                        bam_request.mate_start,
                                        bam_request.mate_strand,
                                        bam_request.align_type,
                                        bam_request.mate_map,
                                        &p.out_sam_attr_order,
                                    )
                                },
                            )?;
                            for record in &chim_records {
                                let bam_size = record.len() as u64;
                                if bam_size == 0 {
                                    continue;
                                }
                                if let Some(out_bam_unsorted) =
                                    chunk.chunk_out_bam_unsorted.as_mut()
                                {
                                    bamoutput_l52_bamoutput_unsortedonealign(
                                        out_bam_unsorted,
                                        record,
                                        bam_size,
                                        bam_size,
                                    )?;
                                }
                                if p.out_bam_coord {
                                    bamoutput_l77_bamoutput_coordonealign(
                                        &mut chunk.chunk_out_bam_coord,
                                        p,
                                        record,
                                        bam_size,
                                        chunk.ra.i_read_all << 32,
                                    )?;
                                }
                            }
                        }
                    }
                    if let Some(mult_output) = &chimeric_detection.mult_output {
                        out_chim_junction(&sinks, &mut result, &mult_output.chim_junction)?;
                        for chim_bam in &mult_output.bam_outputs {
                            let chim_records = chimericalign_chimericbamoutput_records(
                                &chim_bam,
                                &map_gen.chr_name,
                                |bam_request| {
                                    readalign_alignbam_l47_readalign_alignbam(
                                        &mut chunk.ra,
                                        p,
                                        map_gen,
                                        &bam_request.transcript,
                                        bam_request.n_tr_out,
                                        bam_request.i_tr_out,
                                        bam_request.tr_chr_start,
                                        bam_request.mate_chr,
                                        bam_request.mate_start,
                                        bam_request.mate_strand,
                                        bam_request.align_type,
                                        bam_request.mate_map,
                                        &p.out_sam_attr_order,
                                    )
                                },
                            )?;
                            for record in &chim_records {
                                let bam_size = record.len() as u64;
                                if bam_size == 0 {
                                    continue;
                                }
                                if let Some(out_bam_unsorted) =
                                    chunk.chunk_out_bam_unsorted.as_mut()
                                {
                                    bamoutput_l52_bamoutput_unsortedonealign(
                                        out_bam_unsorted,
                                        record,
                                        bam_size,
                                        bam_size,
                                    )?;
                                }
                                if p.out_bam_coord {
                                    bamoutput_l77_bamoutput_coordonealign(
                                        &mut chunk.chunk_out_bam_coord,
                                        p,
                                        record,
                                        bam_size,
                                        chunk.ra.i_read_all << 32,
                                    )?;
                                }
                            }
                        }
                    }
                }
                if let Some(chimeric_detection) = &one_read_result.chimeric_detection {
                    if let Some(old_output) = &chimeric_detection.old_output {
                        out_chim_sam(&sinks, &mut result, &old_output.chim_sam)?;
                        out_chim_junction(&sinks, &mut result, &old_output.chim_junction)?;
                        for request in &old_output.bam_requests {
                            let chim_bam =
                                chimericalign_chimericbamoutput_l7_chimericalign_chimericbamoutput(
                                    &request.al1,
                                    &request.al2,
                                    &chunk.ra,
                                    map_gen,
                                    request.i_tr,
                                    request.chim_n,
                                    request.is_best_chim_align,
                                    p,
                                );
                            let chim_records = chimericalign_chimericbamoutput_records(
                                &chim_bam,
                                &map_gen.chr_name,
                                |bam_request| {
                                    readalign_alignbam_l47_readalign_alignbam(
                                        &mut chunk.ra,
                                        p,
                                        map_gen,
                                        &bam_request.transcript,
                                        bam_request.n_tr_out,
                                        bam_request.i_tr_out,
                                        bam_request.tr_chr_start,
                                        bam_request.mate_chr,
                                        bam_request.mate_start,
                                        bam_request.mate_strand,
                                        bam_request.align_type,
                                        bam_request.mate_map,
                                        &p.out_sam_attr_order,
                                    )
                                },
                            )?;
                            for record in &chim_records {
                                let bam_size = record.len() as u64;
                                if bam_size == 0 {
                                    continue;
                                }
                                if let Some(out_bam_unsorted) =
                                    chunk.chunk_out_bam_unsorted.as_mut()
                                {
                                    bamoutput_l52_bamoutput_unsortedonealign(
                                        out_bam_unsorted,
                                        record,
                                        bam_size,
                                        bam_size,
                                    )?;
                                }
                                if p.out_bam_coord {
                                    bamoutput_l77_bamoutput_coordonealign(
                                        &mut chunk.chunk_out_bam_coord,
                                        p,
                                        record,
                                        bam_size,
                                        chunk.ra.i_read_all << 32,
                                    )?;
                                }
                            }
                        }
                    }
                    if let Some(mult_output) = &chimeric_detection.mult_output {
                        out_chim_junction(&sinks, &mut result, &mult_output.chim_junction)?;
                        for chim_bam in &mult_output.bam_outputs {
                            let chim_records = chimericalign_chimericbamoutput_records(
                                &chim_bam,
                                &map_gen.chr_name,
                                |bam_request| {
                                    readalign_alignbam_l47_readalign_alignbam(
                                        &mut chunk.ra,
                                        p,
                                        map_gen,
                                        &bam_request.transcript,
                                        bam_request.n_tr_out,
                                        bam_request.i_tr_out,
                                        bam_request.tr_chr_start,
                                        bam_request.mate_chr,
                                        bam_request.mate_start,
                                        bam_request.mate_strand,
                                        bam_request.align_type,
                                        bam_request.mate_map,
                                        &p.out_sam_attr_order,
                                    )
                                },
                            )?;
                            for record in &chim_records {
                                let bam_size = record.len() as u64;
                                if bam_size == 0 {
                                    continue;
                                }
                                if let Some(out_bam_unsorted) =
                                    chunk.chunk_out_bam_unsorted.as_mut()
                                {
                                    bamoutput_l52_bamoutput_unsortedonealign(
                                        out_bam_unsorted,
                                        record,
                                        bam_size,
                                        bam_size,
                                    )?;
                                }
                                if p.out_bam_coord {
                                    bamoutput_l77_bamoutput_coordonealign(
                                        &mut chunk.chunk_out_bam_coord,
                                        p,
                                        record,
                                        bam_size,
                                        chunk.ra.i_read_all << 32,
                                    )?;
                                }
                            }
                        }
                    }
                }
                if let Some(output_alignments) = &one_read_result.output_alignments {
                    for (i_request, request) in
                        output_alignments.write_sam.bam_requests.iter().enumerate()
                    {
                        let kind = output_alignments
                            .write_sam
                            .bam_request_kinds
                            .get(i_request)
                            .copied()
                            .unwrap_or_default();
                        let bam = crate::read_align_align_bam::readalign_alignbam_with_annot(
                            &mut chunk.ra,
                            p,
                            map_gen,
                            &request.transcript,
                            request.n_tr_out,
                            request.i_tr_out,
                            request.tr_chr_start,
                            request.mate_chr,
                            request.mate_start,
                            request.mate_strand,
                            request.align_type,
                            request.mate_map,
                            &p.out_sam_attr_order,
                            Some((&output_alignments.read_annot, &**transcriptome)),
                        )?;
                        let to_unsorted = match kind {
                            BamRequestKind::UnmappedMate => !p.out_sam_unmapped_keep_pairs,
                            _ => true,
                        };
                        let to_coord = kind != BamRequestKind::KeepPairsMate;
                        let to_quant = kind == BamRequestKind::UnmappedRead;
                        // Sort key for coordinate BAM (iRead argument of coordOneAlign)
                        let coord_key = if kind == BamRequestKind::Mapped {
                            (chunk.ra.i_read_all << 32)
                                | (request.i_tr_out << 8)
                                | request
                                    .transcript
                                    .exons
                                    .first()
                                    .map(|e| e[EX_IFRAG])
                                    .unwrap_or(0)
                        } else {
                            chunk.ra.i_read_all << 32
                        };
                        for iline in 0..bam.n_lines as usize {
                            let bam_size = bam.record_sizes[iline] as u64;
                            if bam_size == 0 {
                                continue;
                            }
                            if to_unsorted
                                && let Some(out_bam_unsorted) = chunk.chunk_out_bam_unsorted.as_mut()
                            {
                                bamoutput_l52_bamoutput_unsortedonealign(
                                    out_bam_unsorted,
                                    &bam.records[iline],
                                    bam_size,
                                    bam_size,
                                )?;
                            }
                            if to_quant
                                && let Some(out_bam_quant) = chunk.chunk_out_bam_quant.as_mut()
                            {
                                bamoutput_l52_bamoutput_unsortedonealign(
                                    out_bam_quant,
                                    &bam.records[iline],
                                    bam_size,
                                    bam_size,
                                )?;
                            }
                            if to_coord && p.out_bam_coord {
                                bamoutput_l77_bamoutput_coordonealign(
                                    &mut chunk.chunk_out_bam_coord,
                                    p,
                                    &bam.records[iline],
                                    bam_size,
                                    coord_key,
                                )?;
                            }
                            // wiggle output is computed from the sorted BAM after
                            // mapping (STAR.cpp signalFromBAM), not collected here
                        }
                    }
                    if let Some(quant_transcriptome) = &output_alignments.quant_transcriptome {
                        for request in &quant_transcriptome.bam_requests {
                            // a7-4: GX/GN/gx/gn/sF use the read annotation
                            // (quantTranscriptome runs after alignedAnnotation in
                            // ReadAlign_outputAlignments.cpp:42-56).
                            let bam = crate::read_align_align_bam::readalign_alignbam_transcriptomic(
                                &mut chunk.ra,
                                p,
                                map_gen,
                                &request.transcript,
                                request.n_align_t,
                                request.i_align_t,
                                &p.out_sam_attr_order_quant,
                                Some((&output_alignments.read_annot, &**transcriptome)),
                            )?;
                            for iline in 0..bam.n_lines as usize {
                                let bam_size = bam.record_sizes[iline] as u64;
                                if bam_size == 0 {
                                    continue;
                                }
                                if let Some(out_bam_quant) = chunk.chunk_out_bam_quant.as_mut() {
                                    bamoutput_l52_bamoutput_unsortedonealign(
                                        out_bam_quant,
                                        &bam.records[iline],
                                        bam_size,
                                        bam_size,
                                    )?;
                                }
                            }
                        }
                    }
                }
            }
            if !out_sam_stream.is_empty() {
                let bytes = out_sam_stream.as_bytes();
                let start = chunk.chunk_out_bam_total as usize;
                let end = start + bytes.len();
                if chunk.chunk_out_bam.len() < end {
                    chunk.chunk_out_bam.resize(end, 0);
                }
                chunk.chunk_out_bam[start..end].copy_from_slice(bytes);
                chunk.ra.out_bam_bytes = bytes.len() as u64;
            }
            read_status = one_read_result.status;
        } else {
            read_status = one_read(&mut chunk.ra);
        }

        if read_status == 0 {
            chunk.ra.i_read += 1;
            result.reads_processed += 1;
            chunk.chunk_out_bam_total += chunk.ra.out_bam_bytes;
        }

        if p.out_sam_bool {
            if chunk.chunk_out_bam_total > p.chunk_out_bam_size_bytes {
                return Err("EXITING because of fatal error: buffer size for SAM/BAM output is too small\nSolution: increase input parameter --limitOutSAMoneReadBytes\n".to_string());
            } else if chunk.chunk_out_bam_total + p.limit_out_sam_one_read_bytes
                > p.chunk_out_bam_size_bytes
                || (read_status == -1 && chunk.no_reads_left)
                // ordered output: every chunk hands its own SAM records over
                || (read_status == -1 && chunk.out_order.is_some())
            {
                let bytes = chunk.chunk_out_bam_total as usize;
                let out = &chunk.chunk_out_bam[..bytes.min(chunk.chunk_out_bam.len())];
                if let Some(order) = &chunk.out_order {
                    order.write_or_stage(
                        crate::map_threads_spawn::OrderedStream::Sam,
                        out,
                        &mut result.direct_sam_output,
                    )?;
                } else if paired_keep_input_order {
                    result.paired_keep_input_order_tmp.extend_from_slice(out);
                } else if !sinks.write_sam(out)? {
                    result.direct_sam_output.extend_from_slice(out);
                }
                chunk.chunk_out_bam_total = 0;
            }
        }

        // Unmapped.out.mate* / Chimeric.out.* text of a large chunk (BySJout
        // stage 2) goes to the output, or to the thread's file, as it grows
        // (upstream flushes these streams per buffer)
        if chunk_out_unmapped_reads_stream
            .iter()
            .any(|s| s.len() >= STREAM_FLUSH_BYTES)
            || result.chimeric_sam_output.len() >= STREAM_FLUSH_BYTES
            || result.chimeric_junction_output.len() >= STREAM_FLUSH_BYTES
        {
            let thread_files = chunk.i_thread > 0 && sinks.by_sjout_tmp_files();
            for (imate, unmapped) in chunk_out_unmapped_reads_stream.iter_mut().enumerate() {
                if unmapped.len() < STREAM_FLUSH_BYTES {
                    continue;
                }
                if sinks.write_unmapped(imate, unmapped.as_bytes())? {
                    unmapped.clear();
                } else if thread_files
                    && let Some(path) = chunk.chunk_out_unmapped_reads_paths.get(imate)
                {
                    crate::map_threads_spawn::append_thread_file(path, unmapped.as_bytes())?;
                    unmapped.clear();
                }
            }
            if thread_files {
                if result.chimeric_sam_output.len() >= STREAM_FLUSH_BYTES
                    && let Some(path) = &chunk.chunk_out_chim_sam_path
                {
                    crate::map_threads_spawn::append_thread_file(path, result.chimeric_sam_output.as_bytes())?;
                    result.chimeric_sam_output.clear();
                }
                if result.chimeric_junction_output.len() >= STREAM_FLUSH_BYTES
                    && let Some(path) = &chunk.chunk_out_chim_junction_path
                {
                    crate::map_threads_spawn::append_thread_file(
                        path,
                        result.chimeric_junction_output.as_bytes(),
                    )?;
                    result.chimeric_junction_output.clear();
                }
            }
        }

        // ordered output: hand the unsorted / quant BAM records over when the
        // BAM buffer overflowed (upstream writes them to the BGZF file under
        // a mutex), not only at the chunk end, so a large chunk (BySJout
        // stage 2) does not keep them all in memory (a2-1)
        if let Some(order) = &chunk.out_order {
            if let Some(out_bam_unsorted) = chunk.chunk_out_bam_unsorted.as_mut()
                && !out_bam_unsorted.bgzf_bam.is_empty()
            {
                order.write_or_stage(
                    crate::map_threads_spawn::OrderedStream::BamUnsorted,
                    &out_bam_unsorted.bgzf_bam,
                    &mut result.staged_bam_unsorted,
                )?;
                out_bam_unsorted.bgzf_bam.clear();
            }
            if let Some(out_bam_quant) = chunk.chunk_out_bam_quant.as_mut()
                && !out_bam_quant.bgzf_bam.is_empty()
            {
                order.write_or_stage(
                    crate::map_threads_spawn::OrderedStream::BamQuant,
                    &out_bam_quant.bgzf_bam,
                    &mut result.quant_bam_output,
                )?;
                out_bam_quant.bgzf_bam.clear();
            }
        }

        if p.out_sj {
            if chunk.chunk_out_sj.n > chunk.chunk_out_sj.n_store {
                return Err("EXITING because of fatal error: buffer size for SJ output is too small\nSolution: increase input parameter --limitOutSJoneRead\n".to_string());
            } else if chunk.chunk_out_sj.n + p.limit_out_sj_one_read > chunk.chunk_out_sj.n_store
                || (read_status == -1 && chunk.no_reads_left)
            {
                outsj_l36_outsj_collapsesj(&mut chunk.chunk_out_sj)?;
                if chunk.chunk_out_sj.n + 2 * p.limit_out_sj_one_read > chunk.chunk_out_sj.n_store {
                    outsj_l62_outsj_datasizeincrease(&mut chunk.chunk_out_sj);
                    result.log_main.push_str(&format!(
                        "Increased the size of chunkOutSJ to {}\n",
                        chunk.chunk_out_sj.n_store
                    ));
                }
            }
        }

        if p.out_filter_by_sjout_stage == 1 {
            // STAR tests chunkOutSJ1->N against chunkOutSJ->Nstore and grows
            // chunkOutSJ, so chunkOutSJ1 (fixed at limitOutSJcollapsed) can
            // overflow its array (upstream bug). Here sj1 is tested against and
            // grown by its own capacity; the collapsed result is the same.
            if chunk.chunk_out_sj1.n > chunk.chunk_out_sj1.n_store {
                return Err("EXITING because of fatal error: buffer size for SJ output is too small\nSolution: increase input parameter --limitOutSJoneRead\n".to_string());
            } else if chunk.chunk_out_sj1.n + p.limit_out_sj_one_read > chunk.chunk_out_sj1.n_store
                || (read_status == -1 && chunk.no_reads_left)
            {
                outsj_l36_outsj_collapsesj(&mut chunk.chunk_out_sj1)?;
                if chunk.chunk_out_sj1.n + 2 * p.limit_out_sj_one_read
                    > chunk.chunk_out_sj1.n_store
                {
                    outsj_l62_outsj_datasizeincrease(&mut chunk.chunk_out_sj1);
                    result.log_main.push_str(&format!(
                        "Increased the size of chunkOutSJ to {}\n",
                        chunk.chunk_out_sj1.n_store
                    ));
                }
            }
        }
    }

    if p.out_sam_bool && paired_keep_input_order {
        let bytes = chunk.chunk_out_bam_total as usize;
        let out = &chunk.chunk_out_bam[..bytes.min(chunk.chunk_out_bam.len())];
        result.paired_keep_input_order_tmp.extend_from_slice(out);
        chunk.chunk_out_bam_total = 0;
        result.paired_keep_input_order_final_name = Some(format!(
            "{}/Aligned.out.sam.chunk{}",
            p.out_file_tmp, chunk.i_chunk_in
        ));
        if let Some(parent) = std::path::Path::new(&chunk.chunk_out_bam_file_name).parent()
            && !parent.as_os_str().is_empty()
        {
            std::fs::create_dir_all(parent).map_err(|err| err.to_string())?;
        }
        std::fs::write(
            &chunk.chunk_out_bam_file_name,
            &result.paired_keep_input_order_tmp,
        )
        .map_err(|err| err.to_string())?;
        if let Some(final_name) = &result.paired_keep_input_order_final_name {
            std::fs::rename(&chunk.chunk_out_bam_file_name, final_name)
                .map_err(|err| err.to_string())?;
        }
    }
    if let Some(out_bam_unsorted) = chunk.chunk_out_bam_unsorted.as_mut() {
        bamoutput_l70_bamoutput_unsortedflush(out_bam_unsorted);
        if let Some(order) = &chunk.out_order {
            order.write_or_stage(
                crate::map_threads_spawn::OrderedStream::BamUnsorted,
                &out_bam_unsorted.bgzf_bam,
                &mut result.staged_bam_unsorted,
            )?;
            out_bam_unsorted.bgzf_bam.clear();
        } else if !out_bam_unsorted.bgzf_bam.is_empty()
            && sinks.write_bam_unsorted(&out_bam_unsorted.bgzf_bam)?
        {
            out_bam_unsorted.bgzf_bam.clear();
        }
    }
    if let Some(out_bam_quant) = chunk.chunk_out_bam_quant.as_mut() {
        bamoutput_l70_bamoutput_unsortedflush(out_bam_quant);
        if let Some(order) = &chunk.out_order {
            order.write_or_stage(
                crate::map_threads_spawn::OrderedStream::BamQuant,
                &out_bam_quant.bgzf_bam,
                &mut result.quant_bam_output,
            )?;
            out_bam_quant.bgzf_bam.clear();
        } else if !out_bam_quant.bgzf_bam.is_empty()
            && sinks.write_bam_quant(&out_bam_quant.bgzf_bam)?
        {
            out_bam_quant.bgzf_bam.clear();
        }
    }
    // BySJout stage 1: held-back reads go to the per-thread temp files
    // (upstream writes them there directly).
    if p.out_filter_by_sjout_stage == 1 && sinks.by_sjout_tmp_files() {
        for (imate, path) in chunk.chunk_out_filter_by_sjout_paths.iter().enumerate() {
            let Some(held) = chunk.chunk_out_filter_by_sjout_files.get_mut(imate) else {
                continue;
            };
            if held.is_empty() {
                continue;
            }
            std::fs::OpenOptions::new()
                .append(true)
                .create(true)
                .open(path)
                .and_then(|mut file| std::io::Write::write_all(&mut file, held.as_bytes()))
                .map_err(|err| {
                    crate::error_warning::fatal_error(
                        crate::error_warning::EXIT_CODE_FILE_WRITE,
                        format!(
                            "EXITING because of fatal OUTPUT error: could not write temporary file {}: {}\nSOLUTION: check that the disk is not full\n",
                            path, err
                        ),
                    )
                })?;
            held.clear();
        }
    }
    // Upstream calls coordFlush once per thread, after its last chunk
    // (ReadAlignChunk_processChunks.cpp:257-259), not after every chunk: an
    // early flush would force coordBins on a partial first bin. The last
    // mapChunk call of a thread is the one with noReadsLeft set.
    if p.out_bam_coord
        && chunk.no_reads_left
        && p.out_filter_by_sjout_stage != 1
        && chunk.ra.i_read > 0
    {
        bamoutput_l168_bamoutput_coordflush(&mut chunk.chunk_out_bam_coord, p)?;
    }
    // coordBins log lines (upstream writes them to Log.out directly).
    result
        .log_main
        .push_str(&std::mem::take(&mut chunk.chunk_out_bam_coord.log));
    result.log_main.push_str(&std::mem::take(&mut chunk.ra.log_main));
    if p.out_reads_unmapped == "Fastx" {
        for (imate, unmapped) in chunk_out_unmapped_reads_stream.iter_mut().enumerate() {
            if !unmapped.is_empty() && sinks.write_unmapped(imate, unmapped.as_bytes())? {
                unmapped.clear();
            }
        }
        result.unmapped_fastx_outputs = chunk_out_unmapped_reads_stream;
    }
    if chunk.out_order.is_none()
        && let Some(out_bam_quant) = chunk.chunk_out_bam_quant.as_mut()
    {
        // Hand over only what this chunk produced; the per-chunk outputs are
        // concatenated by the caller (empty when streamed).
        result.quant_bam_output = std::mem::take(&mut out_bam_quant.bgzf_bam);
    }

    stats_l21_stats_addstats(stats_all, &chunk.ra.stats_ra);
    // C++ Stats::progressReport uses time(NULL); `time_current` is the
    // mapping start time passed down by the callers
    let time_now = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|duration| duration.as_secs() as libc::time_t)
        .unwrap_or(0)
        .max(time_current);
    result.progress_report = stats_l73_stats_progressreport(stats_all, time_now);
    Ok(result)
}
