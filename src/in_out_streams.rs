#![allow(non_snake_case)]
#![allow(non_camel_case_types)]
#![allow(unused_imports)]

use crate::*;

#[doc = "Original class `InOutStreams` at STAR/source/InOutStreams.h:7."]
#[derive(Clone, Debug, Default, PartialEq)]
pub struct InOutStreams {
    pub log_stdout_attached: bool,
    pub out_sam_attached: bool,
    pub log_stdout_flushed: bool,
    pub out_sam_flushed: bool,
    pub log_stdout_file_flushed: bool,
    pub out_sam_file_flushed: bool,
    pub out_chim_sam_flushed: bool,
    pub out_chim_junction_flushed: bool,
    pub log_progress_flushed: bool,
    pub log_main_flushed: bool,
    pub log_final_flushed: bool,
    pub out_local_chains_flushed: bool,
    pub out_sam_file_closed: bool,
    pub out_chim_sam_closed: bool,
    pub out_chim_junction_closed: bool,
    pub log_progress_closed: bool,
    pub log_final_closed: bool,
    pub out_local_chains_closed: bool,
    pub out_unmapped_reads_open: [bool; 2],
    pub out_unmapped_reads_flushed: [bool; 2],
    pub out_unmapped_reads_closed: [bool; 2],
}

#[doc = "Original `InOutStreams::InOutStreams` at STAR/source/InOutStreams.cpp:4. Args: "]
pub fn inoutstreams_l4_inoutstreams_inoutstreams() -> crate::in_out_streams::InOutStreams {
    crate::in_out_streams::InOutStreams {
        log_stdout_attached: false,
        out_sam_attached: false,
        ..Default::default()
    }
}

#[doc = "Original `InOutStreams::~InOutStreams` at STAR/source/InOutStreams.cpp:11. Args: "]
pub fn inoutstreams_l11_inoutstreams_inoutstreams(
    streams: &mut crate::in_out_streams::InOutStreams,
) {
    if streams.log_stdout_attached {
        streams.log_stdout_flushed = true;
    }
    if streams.out_sam_attached {
        streams.out_sam_flushed = true;
    }

    streams.log_stdout_file_flushed = true;
    streams.out_sam_file_flushed = true;
    streams.out_chim_sam_flushed = true;
    streams.out_chim_junction_flushed = true;
    streams.log_progress_flushed = true;
    streams.log_main_flushed = true;
    streams.log_final_flushed = true;
    streams.out_local_chains_flushed = true;

    streams.out_sam_file_closed = true;
    streams.out_chim_sam_closed = true;
    streams.out_chim_junction_closed = true;
    streams.log_progress_closed = true;
    streams.log_final_closed = true;
    streams.out_local_chains_closed = true;

    for ii in 0..2 {
        if streams.out_unmapped_reads_open[ii] {
            streams.out_unmapped_reads_flushed[ii] = true;
            streams.out_unmapped_reads_closed[ii] = true;
            streams.out_unmapped_reads_open[ii] = false;
        }
    }
}

// ---------------------------------------------------------------------------
// Streaming output (STAR: InOutStreams' output files, written while mapping)
// ---------------------------------------------------------------------------

/// Where the run writes its alignment outputs.
///
/// `files`: output files (Aligned.out.sam/bam, Unmapped.out.mate*, Chimeric.*,
/// Aligned.toTranscriptome.out.bam, Aligned.sortedByCoord.out.bam, SJ.out.tab,
/// ReadsPerGene.out.tab) are created by the mapping run and written while
/// mapping, as upstream does; temporary data (coordinate-sorting bins,
/// BySJout held reads) goes to `_STARtmp`. `stdout`: the `--outStd` stream is
/// written to the process stdout while mapping (the binary). Without these
/// flags the outputs are accumulated in memory in the result (library
/// in-memory mode, decision P2).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct OutputMode {
    pub files: bool,
    pub stdout: bool,
}

impl OutputMode {
    pub const MEMORY: OutputMode = OutputMode {
        files: false,
        stdout: false,
    };

    /// True if an output whose `--outStd` value is `std_name` is streamed
    /// (to its file, or to stdout when `--outStd std_name`).
    pub fn streams(&self, out_std: &str, std_name: &str) -> bool {
        if out_std == std_name {
            self.stdout
        } else {
            self.files
        }
    }
}

/// Error string for a failed write to stdout that was closed by the reader:
/// the binary exits quietly with 141 (C++ is killed by SIGPIPE).
pub const STDOUT_BROKEN_PIPE_ERROR: &str = "\u{1}STAR_RS_STDOUT_BROKEN_PIPE\u{1}";

pub fn is_stdout_broken_pipe_error(err: &str) -> bool {
    err.contains(STDOUT_BROKEN_PIPE_ERROR)
}

/// One output stream: a buffered file or stdout.
pub struct OutStream {
    name: String,
    is_stdout: bool,
    writer: Box<dyn std::io::Write + Send>,
}

impl std::fmt::Debug for OutStream {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("OutStream").field("name", &self.name).finish()
    }
}

impl OutStream {
    /// Create (truncate) an output file.
    pub fn create_file(path: &str) -> Result<OutStream, String> {
        if let Some(parent) = std::path::Path::new(path).parent()
            && !parent.as_os_str().is_empty()
        {
            let _ = std::fs::create_dir_all(parent);
        }
        let file = std::fs::File::create(path).map_err(|err| {
            crate::error_warning::fatal_error(
                crate::error_warning::EXIT_CODE_FILE_OPEN,
                format!(
                    "EXITING because of fatal OUTPUT FILE error: could not create output file {}: {}\nSOLUTION: check that the path exists and you have write permission for this file. Also check \"ulimit -n\" and increase it to allow more open files.\n",
                    path, err
                ),
            )
        })?;
        Ok(OutStream {
            name: path.to_string(),
            is_stdout: false,
            writer: Box::new(std::io::BufWriter::with_capacity(1 << 17, file)),
        })
    }

    /// The process stdout.
    pub fn stdout() -> OutStream {
        OutStream {
            name: "stdout".to_string(),
            is_stdout: true,
            writer: Box::new(std::io::BufWriter::with_capacity(1 << 17, std::io::stdout())),
        }
    }

    fn error(&self, err: std::io::Error) -> String {
        if self.is_stdout && err.kind() == std::io::ErrorKind::BrokenPipe {
            return STDOUT_BROKEN_PIPE_ERROR.to_string();
        }
        crate::error_warning::fatal_error(
            crate::error_warning::EXIT_CODE_FILE_WRITE,
            format!(
                "EXITING because of fatal OUTPUT error: could not write to {}: {}\nSOLUTION: check that the disk is not full\n",
                self.name, err
            ),
        )
    }

    pub fn write_all(&mut self, data: &[u8]) -> Result<(), String> {
        if data.is_empty() {
            return Ok(());
        }
        self.writer.write_all(data).map_err(|err| self.error(err))
    }

    pub fn flush(&mut self) -> Result<(), String> {
        self.writer.flush().map_err(|err| self.error(err))
    }
}

/// Streaming BGZF writer with the block layout of
/// `bam_functions::bgzf_compress_bam` (decision B2): the header in its own
/// block(s), then records in full `BGZF_BLOCK_SIZE` blocks, a final partial
/// block and the empty EOF block on `finish`. Only one block of uncompressed
/// data is buffered, or, with `with_threads(n)` for n > 1, a batch of up to
/// `BGZF_PARALLEL_BLOCKS_PER_THREAD * n` full blocks that are deflated in
/// parallel (each block is compressed independently with the same function,
/// so the bytes are identical to the single-threaded writer).
#[derive(Debug)]
pub struct BgzfWriter {
    out: OutStream,
    level: u32,
    buf: Vec<u8>,
    block: Vec<u8>,
    threads: usize,
    pending: Vec<Vec<u8>>,
}

/// Full blocks per compression thread collected before a parallel batch.
pub const BGZF_PARALLEL_BLOCKS_PER_THREAD: usize = 4;

impl BgzfWriter {
    pub fn new(out: OutStream, out_bam_compression: i32) -> BgzfWriter {
        BgzfWriter {
            out,
            level: crate::bam_functions::bgzf_level_from_out_bam_compression(out_bam_compression),
            buf: Vec::with_capacity(crate::bam_functions::BGZF_BLOCK_SIZE),
            block: Vec::new(),
            threads: 1,
            pending: Vec::new(),
        }
    }

    /// Deflate full blocks on `threads` threads (htslib bgzf_mt analogue).
    pub fn with_threads(mut self, threads: usize) -> BgzfWriter {
        self.threads = threads.max(1);
        self
    }

    /// Create `path` and write the BAM `header` (outBAMwriteHeader + bgzf_flush).
    pub fn create_with_header(
        path: &str,
        out_bam_compression: i32,
        header: &[u8],
    ) -> Result<BgzfWriter, String> {
        let mut writer = BgzfWriter::new(OutStream::create_file(path)?, out_bam_compression);
        writer.write_header(header)?;
        Ok(writer)
    }

    /// Write `header` into its own block(s); must precede all records.
    pub fn write_header(&mut self, header: &[u8]) -> Result<(), String> {
        self.flush_partial()?;
        self.flush_pending()?;
        self.block.clear();
        crate::bam_functions::bgzf_write_segment(&mut self.block, header, self.level)?;
        let block = std::mem::take(&mut self.block);
        let res = self.out.write_all(&block);
        self.block = block;
        res
    }

    /// Append record bytes.
    pub fn write(&mut self, mut data: &[u8]) -> Result<(), String> {
        let block_size = crate::bam_functions::BGZF_BLOCK_SIZE;
        while !data.is_empty() {
            let take = (block_size - self.buf.len()).min(data.len());
            self.buf.extend_from_slice(&data[..take]);
            data = &data[take..];
            if self.buf.len() == block_size {
                if self.threads > 1 {
                    let full = std::mem::replace(&mut self.buf, Vec::with_capacity(block_size));
                    self.pending.push(full);
                    if self.pending.len() >= BGZF_PARALLEL_BLOCKS_PER_THREAD * self.threads {
                        self.flush_pending()?;
                    }
                } else {
                    self.flush_partial()?;
                }
            }
        }
        Ok(())
    }

    /// Compress the pending full blocks in parallel and write them in order.
    fn flush_pending(&mut self) -> Result<(), String> {
        if self.pending.is_empty() {
            return Ok(());
        }
        let pending = std::mem::take(&mut self.pending);
        let level = self.level;
        let n_threads = self.threads.min(pending.len()).max(1);
        let per_thread = pending.len().div_ceil(n_threads);
        let compressed: Vec<Result<Vec<u8>, String>> = std::thread::scope(|scope| {
            let handles: Vec<_> = pending
                .chunks(per_thread)
                .map(|group| {
                    scope.spawn(move || {
                        let mut out = Vec::with_capacity(group.len() * (1 << 15));
                        for raw in group {
                            crate::bam_functions::bgzf_write_segment(&mut out, raw, level)?;
                        }
                        Ok(out)
                    })
                })
                .collect();
            handles
                .into_iter()
                .map(|h| {
                    h.join().unwrap_or_else(|_| {
                        Err("EXITING because of FATAL ERROR: BGZF compression thread failed"
                            .to_string())
                    })
                })
                .collect()
        });
        for group in compressed {
            self.out.write_all(&group?)?;
        }
        Ok(())
    }

    fn flush_partial(&mut self) -> Result<(), String> {
        if self.buf.is_empty() {
            return Ok(());
        }
        if !self.pending.is_empty() {
            let partial = std::mem::take(&mut self.buf);
            self.pending.push(partial);
            self.buf = Vec::with_capacity(crate::bam_functions::BGZF_BLOCK_SIZE);
            return self.flush_pending();
        }
        self.block.clear();
        crate::bam_functions::bgzf_write_segment(&mut self.block, &self.buf, self.level)?;
        self.buf.clear();
        let block = std::mem::take(&mut self.block);
        let res = self.out.write_all(&block);
        self.block = block;
        res
    }

    /// Final partial block, EOF block, flush (bgzf_close).
    pub fn finish(mut self) -> Result<(), String> {
        self.flush_partial()?;
        self.flush_pending()?;
        self.block.clear();
        crate::bam_functions::bgzf_write_block(&mut self.block, &[], self.level)?;
        let block = std::mem::take(&mut self.block);
        self.out.write_all(&block)?;
        self.out.flush()
    }
}

/// Destination of a BAM stream: header first, then records.
pub trait BamSink {
    fn bam_header(&mut self, header: &[u8]) -> Result<(), String>;
    fn bam_records(&mut self, records: &[u8]) -> Result<(), String>;
}

impl BamSink for Vec<u8> {
    fn bam_header(&mut self, header: &[u8]) -> Result<(), String> {
        self.extend_from_slice(header);
        Ok(())
    }
    fn bam_records(&mut self, records: &[u8]) -> Result<(), String> {
        self.extend_from_slice(records);
        Ok(())
    }
}

impl BamSink for BgzfWriter {
    fn bam_header(&mut self, header: &[u8]) -> Result<(), String> {
        self.write_header(header)
    }
    fn bam_records(&mut self, records: &[u8]) -> Result<(), String> {
        self.write(records)
    }
}

/// Output streams shared by all chunks (and, later, threads) of a mapping
/// run. One mutex per stream like upstream's mutexOutSAM etc.; `None` in a
/// stream means "not streamed": the chunk keeps that output in memory in its
/// result (library in-memory mode).
///
/// Multi-threaded design note: an ordered writer would keep this struct, but
/// workers would hand per-chunk outputs (keyed by iChunkIn) to one writer that
/// emits chunk k after chunks 0..k-1; chunk outputs are already produced as
/// whole-chunk byte blocks by mapChunk, so only the hand-off changes.
#[derive(Debug, Default)]
pub struct OutputSinks {
    pub sam: std::sync::Mutex<Option<OutStream>>,
    pub bam_unsorted: std::sync::Mutex<Option<BgzfWriter>>,
    pub bam_quant: std::sync::Mutex<Option<BgzfWriter>>,
    pub chim_sam: std::sync::Mutex<Option<OutStream>>,
    pub chim_junction: std::sync::Mutex<Option<OutStream>>,
    pub unmapped: std::sync::Mutex<Vec<Option<OutStream>>>,
    /// BySJout stage-1 held reads go to the per-thread temp files.
    pub by_sjout_tmp_files: bool,
}

fn lock_sink<T>(m: &std::sync::Mutex<T>) -> std::sync::MutexGuard<'_, T> {
    m.lock().unwrap_or_else(|e| e.into_inner())
}

fn write_opt_stream(
    m: &std::sync::Mutex<Option<OutStream>>,
    data: &[u8],
) -> Result<bool, String> {
    match lock_sink(m).as_mut() {
        Some(out) => out.write_all(data).map(|()| true),
        None => Ok(false),
    }
}

fn write_opt_bgzf(m: &std::sync::Mutex<Option<BgzfWriter>>, data: &[u8]) -> Result<bool, String> {
    match lock_sink(m).as_mut() {
        Some(out) => out.write(data).map(|()| true),
        None => Ok(false),
    }
}

/// Handle to the run's [`OutputSinks`], stored in each `ReadAlignChunk`.
/// `Default` = no sinks (all outputs kept in memory); `Clone` shares the
/// sinks; equality ignores it (run-time plumbing, not data).
#[derive(Clone, Debug, Default)]
pub struct OutputSinksHandle(pub Option<std::sync::Arc<OutputSinks>>);

impl PartialEq for OutputSinksHandle {
    fn eq(&self, _other: &Self) -> bool {
        true
    }
}

impl OutputSinksHandle {
    pub fn new(sinks: OutputSinks) -> OutputSinksHandle {
        OutputSinksHandle(Some(std::sync::Arc::new(sinks)))
    }

    pub fn is_active(&self) -> bool {
        self.0.is_some()
    }

    pub fn by_sjout_tmp_files(&self) -> bool {
        self.0.as_ref().is_some_and(|s| s.by_sjout_tmp_files)
    }

    /// Write SAM text; false if SAM is not streamed.
    pub fn write_sam(&self, data: &[u8]) -> Result<bool, String> {
        match &self.0 {
            Some(s) => write_opt_stream(&s.sam, data),
            None => Ok(false),
        }
    }

    pub fn write_bam_unsorted(&self, data: &[u8]) -> Result<bool, String> {
        match &self.0 {
            Some(s) => write_opt_bgzf(&s.bam_unsorted, data),
            None => Ok(false),
        }
    }

    pub fn write_bam_quant(&self, data: &[u8]) -> Result<bool, String> {
        match &self.0 {
            Some(s) => write_opt_bgzf(&s.bam_quant, data),
            None => Ok(false),
        }
    }

    pub fn write_chim_sam(&self, data: &[u8]) -> Result<bool, String> {
        match &self.0 {
            Some(s) => write_opt_stream(&s.chim_sam, data),
            None => Ok(false),
        }
    }

    pub fn write_chim_junction(&self, data: &[u8]) -> Result<bool, String> {
        match &self.0 {
            Some(s) => write_opt_stream(&s.chim_junction, data),
            None => Ok(false),
        }
    }

    pub fn write_unmapped(&self, imate: usize, data: &[u8]) -> Result<bool, String> {
        match &self.0 {
            Some(s) => match lock_sink(&s.unmapped).get_mut(imate) {
                Some(Some(out)) => out.write_all(data).map(|()| true),
                _ => Ok(false),
            },
            None => Ok(false),
        }
    }

    /// Close the unsorted and quant BAM files (STAR.cpp closes them right
    /// after mapping).
    pub fn finish_mapping_bams(&self) -> Result<(), String> {
        if let Some(s) = &self.0 {
            if let Some(w) = lock_sink(&s.bam_unsorted).take() {
                w.finish()?;
            }
            if let Some(w) = lock_sink(&s.bam_quant).take() {
                w.finish()?;
            }
        }
        Ok(())
    }

    /// Flush and close all remaining streams (`delete P.inOut`).
    pub fn finish_all(&self) -> Result<(), String> {
        self.finish_mapping_bams()?;
        if let Some(s) = &self.0 {
            for m in [&s.sam, &s.chim_sam, &s.chim_junction] {
                if let Some(mut out) = lock_sink(m).take() {
                    out.flush()?;
                }
            }
            for out in lock_sink(&s.unmapped).iter_mut() {
                if let Some(mut out) = out.take() {
                    out.flush()?;
                }
            }
        }
        Ok(())
    }
}
