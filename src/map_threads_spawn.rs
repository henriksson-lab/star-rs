#![allow(non_snake_case)]
#![allow(non_camel_case_types)]
#![allow(unused_imports)]

use crate::*;

#[doc = "Original `mapThreadsSpawn` at STAR/source/mapThreadsSpawn.cpp:6. Args: P: Parameters, RAchunk: ReadAlignChunk"]
pub fn mapthreadsspawn_l6_mapthreadsspawn<F>(
    run_thread_n: i32,
    create_status: &[i32],
    join_status: &[i32],
    process_chunks_main: F,
) -> Result<String, String>
where
    F: FnMut() -> Result<String, String>,
{
    let mut log_main = String::new();
    mapthreadsspawn_into(run_thread_n, create_status, join_status, &mut log_main, process_chunks_main)?;
    Ok(log_main)
}

/// mapThreadsSpawn appending its Log.out lines to `log_main` as it goes, so
/// the "Created thread # N" lines are kept when mapping fails (upstream
/// streams them).
pub fn mapthreadsspawn_into<F>(
    run_thread_n: i32,
    create_status: &[i32],
    join_status: &[i32],
    log_main: &mut String,
    mut process_chunks_main: F,
) -> Result<(), String>
where
    F: FnMut() -> Result<String, String>,
{
    for ithread in 1..run_thread_n {
        let thread_status = create_status
            .get(ithread as usize)
            .copied()
            .unwrap_or_default();
        if thread_status > 0 {
            return Err(format!(
                "EXITING because of FATAL ERROR: phtread error while creating thread # {}, error code: {}",
                ithread, thread_status
            ));
        }
        log_main.push_str(&format!("Created thread # {}\n", ithread));
    }

    log_main.push_str(&process_chunks_main()?);

    for ithread in 1..run_thread_n {
        let thread_status = join_status
            .get(ithread as usize)
            .copied()
            .unwrap_or_default();
        if thread_status > 0 {
            return Err(format!(
                "EXITING because of FATAL ERROR: phtread error while joining thread # {}, error code: {}",
                ithread, thread_status
            ));
        }
        log_main.push_str(&format!("Joined thread # {}\n", ithread));
    }

    Ok(())
}

// ---------------------------------------------------------------------------
// Multi-threaded mapping (mapThreadsSpawn + processChunks with runThreadN>1)
// ---------------------------------------------------------------------------
//
// Upstream starts runThreadN-1 extra threads; each thread reads the next chunk
// from the shared input under mutexInRead, maps it with its own ReadAlignChunk
// and writes the outputs under per-stream mutexes in completion order. The
// chunk-to-thread assignment and the output order therefore depend on timing.
//
// star-rs picks one deterministic schedule that upstream can also produce:
// - the calling thread reads the input and hands chunk k to thread k % N
//   (static round robin) through a bounded channel (one chunk queued per
//   thread, so the input is never read far ahead);
// - thread t owns ReadAlignChunk t (its ReadAlign, multimapper RNG seeded
//   runRNGseed*(t+1), transcriptome copy, SJ collapsing, BAM sorting bins in
//   _STARtmp/BAMsort/<t>/, solo record files) and maps its chunks in order;
// - SAM / unsorted BAM / transcriptome BAM blocks, statistics and Log.out lines
//   of chunk k are emitted in chunk order by [`MapOutputCommitter`] (a chunk
//   writes straight through when all earlier chunks are done, otherwise it is
//   held until they are);
// - per-thread files that upstream concatenates when a thread finishes
//   (Chimeric.out.*, Unmapped.out.mate*) are concatenated in thread order;
// - run-wide decisions that upstream leaves to the first thread in time
//   (sorting bin starts, solo umiL) are taken by the first chunk in input
//   order ([`chunk_turn_wait`]); --soloCBtype String indices are assigned at
//   once and renumbered to first-seen input order after mapping
//   (`parameterssolo_sync_shared_state`).
// With N=1 everything runs on the calling thread exactly as before.

/// Logical clock of the mapping threads: `next[t]` is the smallest chunk
/// index that thread t may still be working on (u64::MAX when it is done).
#[derive(Debug)]
pub struct ChunkClock {
    next: std::sync::Mutex<Vec<u64>>,
    cv: std::sync::Condvar,
}

fn lock_ignore_poison<T>(m: &std::sync::Mutex<T>) -> std::sync::MutexGuard<'_, T> {
    m.lock().unwrap_or_else(|e| e.into_inner())
}

impl ChunkClock {
    /// Thread t starts at chunk `base + t`.
    pub fn new(n_threads: usize, base: u64) -> ChunkClock {
        ChunkClock {
            next: std::sync::Mutex::new((0..n_threads as u64).map(|t| base + t).collect()),
            cv: std::sync::Condvar::new(),
        }
    }

    /// Thread `t` will not work on chunks below `next` any more.
    pub fn advance(&self, t: usize, next: u64) {
        let mut g = lock_ignore_poison(&self.next);
        if let Some(v) = g.get_mut(t) {
            *v = next;
        }
        self.cv.notify_all();
    }

    /// Block until no other thread can still be working on a chunk before `k`.
    pub fn wait_turn(&self, t: usize, k: u64) {
        let mut g = lock_ignore_poison(&self.next);
        while g.iter().enumerate().any(|(i, &v)| i != t && v <= k) {
            g = self.cv.wait(g).unwrap_or_else(|e| e.into_inner());
        }
    }
}

thread_local! {
    static CHUNK_TURN: std::cell::RefCell<Option<(std::sync::Arc<ChunkClock>, usize, u64)>> =
        const { std::cell::RefCell::new(None) };
}

fn chunk_turn_set(turn: Option<(std::sync::Arc<ChunkClock>, usize, u64)>) {
    CHUNK_TURN.with(|c| *c.borrow_mut() = turn);
}

/// Called before a run-wide decision that upstream leaves to whichever thread
/// gets there first (BAM sorting bins, solo umiL): waits
/// until every chunk before the current one (input order) has been mapped or
/// has made the decision itself, so the decision is the one a single thread
/// would make. No-op outside multi-threaded mapping.
pub fn chunk_turn_wait() {
    CHUNK_TURN.with(|c| {
        if let Some((clock, t, k)) = c.borrow().as_ref() {
            clock.wait_turn(*t, *k);
        }
    });
}

/// Marks thread `t` done in the clock when dropped (also on errors and
/// panics), so that no other thread waits for it forever.
struct ClockDoneGuard<'a> {
    clock: &'a ChunkClock,
    t: usize,
}

impl Drop for ClockDoneGuard<'_> {
    fn drop(&mut self) {
        self.clock.advance(self.t, u64::MAX);
        chunk_turn_set(None);
    }
}

/// Output stream written in chunk order by [`MapOutputCommitter`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OrderedStream {
    Sam,
    BamUnsorted,
    BamQuant,
}

/// Everything chunk `seq` hands to the committer when it is mapped.
#[derive(Debug, Default)]
pub struct ChunkCommit {
    pub sam: Vec<u8>,
    pub bam_unsorted: Vec<u8>,
    pub bam_quant: Vec<u8>,
    /// statistics of the chunk (added to the run totals in chunk order)
    pub stats: Option<crate::stats::Stats>,
    pub log_main: String,
}

/// State of the committer, see [`MapOutputCommitter`].
#[derive(Debug, Default)]
pub struct CommitState {
    pub next_seq: u64,
    pending: std::collections::BTreeMap<u64, ChunkCommit>,
    pub stats_all: crate::stats::Stats,
    pub log_main: String,
    pub log_progress: String,
    /// outputs that are not streamed (library in-memory mode)
    pub mem_sam: Vec<u8>,
    pub mem_bam_unsorted: Vec<u8>,
    pub mem_bam_quant: Vec<u8>,
    pub time_current: libc::time_t,
    /// spill files of chunks that are not the next one: (seq, stream) -> path
    spilled: std::collections::BTreeMap<(u64, u8), String>,
}

/// A chunk that cannot be written yet keeps at most this many bytes of a
/// stream in memory; the rest goes to a spill file in `_STARtmp` (a2-1: the
/// BySJout stage 2 of threads 1.. waits for all of thread 0's stage 2).
pub const COMMIT_SPILL_BYTES: usize = 16 << 20;

fn stream_index(stream: OrderedStream) -> u8 {
    match stream {
        OrderedStream::Sam => 0,
        OrderedStream::BamUnsorted => 1,
        OrderedStream::BamQuant => 2,
    }
}

/// Ordered writer of the per-chunk outputs (bounded reorder window: the
/// reader never runs more than about two chunks per thread ahead).
#[derive(Debug)]
pub struct MapOutputCommitter {
    sinks: crate::in_out_streams::OutputSinksHandle,
    state: std::sync::Mutex<CommitState>,
    /// directory for spill files (`None`: staged data stays in memory)
    spill_dir: Option<String>,
    spill_bytes: usize,
}

impl MapOutputCommitter {
    pub fn new(
        sinks: crate::in_out_streams::OutputSinksHandle,
        stats_all: crate::stats::Stats,
        time_current: libc::time_t,
    ) -> MapOutputCommitter {
        MapOutputCommitter {
            sinks,
            state: std::sync::Mutex::new(CommitState {
                stats_all,
                time_current,
                ..Default::default()
            }),
            spill_dir: None,
            spill_bytes: COMMIT_SPILL_BYTES,
        }
    }

    /// Spill threshold (default [`COMMIT_SPILL_BYTES`]).
    pub fn with_spill_threshold(mut self, bytes: usize) -> MapOutputCommitter {
        self.spill_bytes = bytes.max(1);
        self
    }

    /// Spill staged outputs above [`COMMIT_SPILL_BYTES`] to files in `dir`.
    pub fn with_spill_dir(mut self, dir: Option<String>) -> MapOutputCommitter {
        self.spill_dir = dir.filter(|d| !d.is_empty());
        self
    }

    fn spill_path(&self, seq: u64, stream: OrderedStream) -> Option<String> {
        self.spill_dir.as_ref().map(|dir| {
            format!(
                "{}/commitSpill.{}.{}",
                dir.trim_end_matches('/'),
                seq,
                stream_index(stream)
            )
        })
    }

    /// Emit and remove the spill file of (seq, stream), if any.
    fn emit_spill(&self, st: &mut CommitState, seq: u64, stream: OrderedStream) -> Result<(), String> {
        let Some(path) = st.spilled.remove(&(seq, stream_index(stream))) else {
            return Ok(());
        };
        let read_err = |err: std::io::Error| {
            crate::error_warning::fatal_error(
                crate::error_warning::EXIT_CODE_FILE_OPEN,
                format!(
                    "EXITING because of FATAL ERROR: failed reading from temporary file: {}: {}\n",
                    path, err
                ),
            )
        };
        let mut file = std::fs::File::open(&path).map_err(read_err)?;
        let mut buf = vec![0u8; 1 << 20];
        loop {
            let n = std::io::Read::read(&mut file, &mut buf).map_err(read_err)?;
            if n == 0 {
                break;
            }
            self.emit(st, stream, &buf[..n])?;
        }
        drop(file);
        let _ = std::fs::remove_file(&path);
        Ok(())
    }

    fn emit(
        &self,
        st: &mut CommitState,
        stream: OrderedStream,
        data: &[u8],
    ) -> Result<(), String> {
        if data.is_empty() {
            return Ok(());
        }
        let (streamed, mem) = match stream {
            OrderedStream::Sam => (self.sinks.write_sam(data)?, &mut st.mem_sam),
            OrderedStream::BamUnsorted => {
                (self.sinks.write_bam_unsorted(data)?, &mut st.mem_bam_unsorted)
            }
            OrderedStream::BamQuant => (self.sinks.write_bam_quant(data)?, &mut st.mem_bam_quant),
        };
        if !streamed {
            mem.extend_from_slice(data);
        }
        Ok(())
    }

    /// Output block of chunk `seq`: written now if all earlier chunks are
    /// committed and nothing of this chunk is held, else appended to `staged`
    /// (committed with the chunk).
    pub fn write_or_stage(
        &self,
        seq: u64,
        stream: OrderedStream,
        data: &[u8],
        staged: &mut Vec<u8>,
    ) -> Result<(), String> {
        if data.is_empty() {
            return Ok(());
        }
        let mut st = lock_ignore_poison(&self.state);
        if st.next_seq == seq {
            // all earlier chunks are committed: write what this chunk staged
            // (spill file first, then memory), then the new data
            self.emit_spill(&mut st, seq, stream)?;
            if !staged.is_empty() {
                self.emit(&mut st, stream, staged)?;
                staged.clear();
            }
            return self.emit(&mut st, stream, data);
        }
        staged.extend_from_slice(data);
        if staged.len() < self.spill_bytes {
            return Ok(());
        }
        let Some(path) = self.spill_path(seq, stream) else {
            return Ok(());
        };
        // only this chunk's thread writes or commits `seq`, so the file can
        // be appended outside the lock
        st.spilled.insert((seq, stream_index(stream)), path.clone());
        drop(st);
        append_thread_file(&path, staged)?;
        staged.clear();
        Ok(())
    }

    /// Chunk `seq` is mapped: emit it and every following chunk that is ready.
    pub fn commit(&self, seq: u64, chunk: ChunkCommit) -> Result<(), String> {
        let mut st = lock_ignore_poison(&self.state);
        st.pending.insert(seq, chunk);
        loop {
            let next = st.next_seq;
            let Some(chunk) = st.pending.remove(&next) else {
                break;
            };
            self.emit_spill(&mut st, next, OrderedStream::Sam)?;
            self.emit(&mut st, OrderedStream::Sam, &chunk.sam)?;
            self.emit_spill(&mut st, next, OrderedStream::BamUnsorted)?;
            self.emit(&mut st, OrderedStream::BamUnsorted, &chunk.bam_unsorted)?;
            self.emit_spill(&mut st, next, OrderedStream::BamQuant)?;
            self.emit(&mut st, OrderedStream::BamQuant, &chunk.bam_quant)?;
            if let Some(stats) = &chunk.stats {
                stats_l21_stats_addstats(&mut st.stats_all, stats);
                // ReadAlignChunk_mapChunk.cpp: progress report after each chunk;
                // C++ Stats::progressReport uses time(NULL)
                let time_now = std::time::SystemTime::now()
                    .duration_since(std::time::UNIX_EPOCH)
                    .map(|duration| duration.as_secs() as libc::time_t)
                    .unwrap_or(0)
                    .max(st.time_current);
                if let Some(line) = stats_l73_stats_progressreport(&mut st.stats_all, time_now) {
                    st.log_progress.push_str(&line);
                }
            }
            st.log_main.push_str(&chunk.log_main);
            st.next_seq += 1;
        }
        Ok(())
    }

    /// Take the committer state (after all mapping threads finished).
    pub fn take_state(&self) -> CommitState {
        std::mem::take(&mut *lock_ignore_poison(&self.state))
    }

    /// Read access to the state.
    pub fn with_state<R>(&self, f: impl FnOnce(&mut CommitState) -> R) -> R {
        f(&mut lock_ignore_poison(&self.state))
    }
}

/// Handle in a ReadAlignChunk while it maps chunk `seq` for the committer.
#[derive(Clone)]
pub struct ChunkOrderHandle {
    pub committer: std::sync::Arc<MapOutputCommitter>,
    pub seq: u64,
}

impl std::fmt::Debug for ChunkOrderHandle {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("ChunkOrderHandle").field("seq", &self.seq).finish()
    }
}

impl PartialEq for ChunkOrderHandle {
    fn eq(&self, _other: &Self) -> bool {
        true
    }
}

impl ChunkOrderHandle {
    pub fn write_or_stage(
        &self,
        stream: OrderedStream,
        data: &[u8],
        staged: &mut Vec<u8>,
    ) -> Result<(), String> {
        self.committer.write_or_stage(self.seq, stream, data, staged)
    }
}

/// Shared inputs of a mapping run.
pub struct MapThreadsContext<'a> {
    pub p: &'a crate::parameters_chimeric::Parameters,
    pub genome: &'a crate::genome::Genome,
    /// copied for threads whose ReadAlignChunk has no own transcriptome copy
    pub transcriptome: &'a crate::transcriptome::Transcriptome,
    pub committer: &'a std::sync::Arc<MapOutputCommitter>,
    pub time_current: libc::time_t,
    /// Threads other than 0 append Chimeric.out.* / Unmapped.out.mate* to
    /// their `_STARtmp/*.thread<t>` files (concatenated afterwards by
    /// [`map_threads_cat_thread_files`]); thread 0 writes straight to the
    /// outputs.
    pub thread_tmp_files: bool,
}

/// Result of [`map_threads_process_chunks`].
#[derive(Debug, Default)]
pub struct MapThreadsOutcome {
    /// processChunks result of each thread (thread order)
    pub per_thread: Vec<crate::read_align_chunk::ReadAlignChunkProcessChunksResult>,
    /// reader counters after the input (C++ P.iReadAll, P.readFilesIndex)
    pub i_read_all: u64,
    pub read_files_index: u32,
    /// chunk sequence number after the last chunk of this phase
    pub next_seq: u64,
}

struct ChunkJob {
    seq: u64,
    chunk_in: Vec<Vec<u8>>,
    sizes: Vec<u64>,
    has_reads: bool,
    log: String,
}

pub(crate) fn append_thread_file(path: &str, data: &[u8]) -> Result<(), String> {
    if data.is_empty() {
        return Ok(());
    }
    std::fs::OpenOptions::new()
        .append(true)
        .create(true)
        .open(path)
        .and_then(|mut file| std::io::Write::write_all(&mut file, data))
        .map_err(|err| {
            crate::error_warning::fatal_error(
                crate::error_warning::EXIT_CODE_FILE_WRITE,
                format!(
                    "EXITING because of fatal OUTPUT error: could not write temporary file {}: {}\nSOLUTION: check that the disk is not full\n",
                    path, err
                ),
            )
        })
}

/// Map the chunk that is in `chunk` (sequence number `seq`) and commit its
/// outputs. `stage2`: BySJout stage 2 (the thread's held-back reads).
#[allow(clippy::too_many_arguments)]
fn map_threads_map_one(
    ctx: &MapThreadsContext<'_>,
    chunk: &mut crate::read_align_chunk::ReadAlignChunk,
    transcriptome: &mut crate::transcriptome::Transcriptome,
    seq: u64,
    mut log: String,
    stage2: bool,
    thread_result: &mut crate::read_align_chunk::ReadAlignChunkProcessChunksResult,
) -> Result<(), String> {
    let p = ctx.p;
    chunk.out_order = Some(ChunkOrderHandle {
        committer: ctx.committer.clone(),
        seq,
    });
    // statistics and progress are done by the committer, in chunk order
    let mut stats_scratch = crate::stats::Stats::default();
    let real_context = Some((ctx.genome, &mut *transcriptome));
    let map_result = if stage2 && chunk.out_sinks.by_sjout_tmp_files() {
        crate::read_align_chunk_process_chunks::readalignchunk_map_stage2_from_files(
            chunk,
            p,
            &mut stats_scratch,
            ctx.time_current,
            |_ra| -1,
            real_context,
        )
    } else {
        if stage2 {
            for imate in 0..p.read_nends as usize {
                let bytes = chunk
                    .chunk_out_filter_by_sjout_files
                    .get(imate)
                    .map(|s| s.as_bytes().to_vec())
                    .unwrap_or_default();
                if chunk.chunk_in.len() <= imate {
                    chunk.chunk_in.resize(imate + 1, Vec::new());
                }
                if chunk.chunk_in_size_bytes_total.len() <= imate {
                    chunk.chunk_in_size_bytes_total.resize(imate + 1, 0);
                }
                chunk.chunk_in[imate] = bytes;
                chunk.chunk_in_size_bytes_total[imate] = chunk.chunk_in[imate].len() as u64;
            }
        }
        crate::read_align_chunk_map_chunk::readalignchunk_mapchunk_mut(
            chunk,
            p,
            &mut stats_scratch,
            ctx.time_current,
            |_ra| -1,
            real_context,
        )
    };
    chunk.out_order = None;
    let mut map_result = map_result?;
    if ctx.thread_tmp_files && chunk.i_thread > 0 {
        if let Some(path) = &chunk.chunk_out_chim_sam_path {
            append_thread_file(path, map_result.chimeric_sam_output.as_bytes())?;
            map_result.chimeric_sam_output.clear();
        }
        if let Some(path) = &chunk.chunk_out_chim_junction_path {
            append_thread_file(path, map_result.chimeric_junction_output.as_bytes())?;
            map_result.chimeric_junction_output.clear();
        }
        for (imate, unmapped) in map_result.unmapped_fastx_outputs.iter_mut().enumerate() {
            if let Some(path) = chunk.chunk_out_unmapped_reads_paths.get(imate) {
                append_thread_file(path, unmapped.as_bytes())?;
                unmapped.clear();
            }
        }
    }
    log.push_str(&map_result.log_main);
    if chunk.no_reads_left {
        // last chunk of this thread
        crate::read_align_chunk_process_chunks::readalignchunk_processchunks_finish(
            chunk,
            p,
            thread_result,
        );
        log.push_str(&std::mem::take(&mut thread_result.log_main));
    }
    let commit = ChunkCommit {
        sam: std::mem::take(&mut map_result.direct_sam_output),
        bam_unsorted: std::mem::take(&mut map_result.staged_bam_unsorted),
        bam_quant: std::mem::take(&mut map_result.quant_bam_output),
        stats: Some(chunk.ra.stats_ra.clone()),
        log_main: log,
    };
    ctx.committer.commit(seq, commit)?;
    map_result.progress_report = None;
    thread_result.map_chunks.push(map_result);
    if !stage2 && !chunk.no_reads_left {
        thread_result.chunks_read += 1;
    }
    Ok(())
}

/// Map all chunks of one phase with `chunks.len()` threads.
///
/// `input`: the read streams (normal mapping, BySJout stage 1, 2-pass 1st
/// pass); `None`: BySJout stage 2, where each thread maps its own held-back
/// reads. Chunk sequence numbers start at `seq_base`.
pub fn map_threads_process_chunks<'r>(
    ctx: &MapThreadsContext<'_>,
    chunks: &mut [crate::read_align_chunk::ReadAlignChunk],
    input: Option<&mut Vec<Box<dyn std::io::BufRead + Send + 'r>>>,
    seq_base: u64,
) -> Result<MapThreadsOutcome, String> {
    let p = ctx.p;
    let n = chunks.len();
    let mut outcome = MapThreadsOutcome {
        per_thread: (0..n)
            .map(|_| crate::read_align_chunk::ReadAlignChunkProcessChunksResult::default())
            .collect(),
        i_read_all: p.i_read_all,
        read_files_index: p.read_files_index,
        next_seq: seq_base,
    };
    if n == 0 {
        return Ok(outcome);
    }
    // per-thread transcriptome (C++ chunkTr): the ReadAlignChunk's own copy
    let mut transcriptomes: Vec<(crate::transcriptome::Transcriptome, bool)> = chunks
        .iter_mut()
        .map(|chunk| match chunk.chunk_tr.take() {
            Some(tr) => (tr, true),
            None => (ctx.transcriptome.clone(), false),
        })
        .collect();
    let res = if n == 1 {
        // one thread: mapping runs on a thread with the mapping stack size
        // (the caller's stack may be small, e.g. a library caller's thread)
        std::thread::scope(|s| {
            let handle = spawn_mapping_thread(s, 0, seq_base, || {
                map_threads_run(ctx, chunks, &mut transcriptomes, input, seq_base, &mut outcome)
                    .map_err(|err| (seq_base, err))
            });
            join_mapping_thread(handle).map_err(|(_, err)| err)
        })
    } else {
        map_threads_run(ctx, chunks, &mut transcriptomes, input, seq_base, &mut outcome)
    };
    for (chunk, (tr, own)) in chunks.iter_mut().zip(transcriptomes) {
        if own {
            chunk.chunk_tr = Some(tr);
        }
    }
    res?;
    Ok(outcome)
}

fn map_threads_run<'r>(
    ctx: &MapThreadsContext<'_>,
    chunks: &mut [crate::read_align_chunk::ReadAlignChunk],
    transcriptomes: &mut [(crate::transcriptome::Transcriptome, bool)],
    input: Option<&mut Vec<Box<dyn std::io::BufRead + Send + 'r>>>,
    seq_base: u64,
    outcome: &mut MapThreadsOutcome,
) -> Result<(), String> {
    let p = ctx.p;
    let n = chunks.len();

    let Some(read_in) = input else {
        // BySJout stage 2: thread t maps its held-back reads as chunk seq_base+t
        outcome.next_seq = seq_base + n as u64;
        if n == 1 {
            chunks[0].no_reads_left = true;
            return map_threads_map_one(
                ctx,
                &mut chunks[0],
                &mut transcriptomes[0].0,
                seq_base,
                String::new(),
                true,
                &mut outcome.per_thread[0],
            );
        }
        let clock = std::sync::Arc::new(ChunkClock::new(n, seq_base));
        let results: Vec<Result<(), (u64, String)>> = std::thread::scope(|s| {
            let handles: Vec<_> = chunks
                .iter_mut()
                .zip(transcriptomes.iter_mut())
                .zip(outcome.per_thread.iter_mut())
                .enumerate()
                .map(|(t, ((chunk, (tr, _)), thread_result))| {
                    let clock = clock.clone();
                    spawn_mapping_thread(s, t, seq_base, move || {
                        let seq = seq_base + t as u64;
                        let _guard = ClockDoneGuard { clock: &clock, t };
                        chunk_turn_set(Some((clock.clone(), t, seq)));
                        chunk.no_reads_left = true;
                        map_threads_map_one(ctx, chunk, tr, seq, String::new(), true, thread_result)
                            .map_err(|err| (seq, err))
                    })
                })
                .collect();
            handles
                .into_iter()
                .map(join_mapping_thread)
                .collect()
        });
        return first_error(results.into_iter().filter_map(Result::err));
    };

    let mut reader = crate::read_align_chunk_process_chunks::ChunkReader::new(p, read_in);
    if n == 1 {
        // one thread: read and map on the same thread
        let chunk = &mut chunks[0];
        let mut seq = seq_base;
        loop {
            let mut log = String::new();
            let mut chunk_in = std::mem::take(&mut chunk.chunk_in);
            let mut sizes = std::mem::take(&mut chunk.chunk_in_size_bytes_total);
            let filled = reader.fill(p, read_in, &mut chunk_in, &mut sizes, chunk.i_thread, &mut log);
            chunk.chunk_in = chunk_in;
            chunk.chunk_in_size_bytes_total = sizes;
            outcome.i_read_all = reader.i_read_all;
            outcome.read_files_index = reader.read_files_index;
            let has_reads = filled?;
            chunk.no_reads_left = !has_reads;
            chunk.i_chunk_in = seq as u32;
            map_threads_map_one(
                ctx,
                chunk,
                &mut transcriptomes[0].0,
                seq,
                log,
                false,
                &mut outcome.per_thread[0],
            )?;
            seq += 1;
            if !has_reads {
                break;
            }
        }
        outcome.next_seq = seq;
        return Ok(());
    }

    let clock = std::sync::Arc::new(ChunkClock::new(n, seq_base));
    let (recycle_tx, recycle_rx) = std::sync::mpsc::channel::<(Vec<Vec<u8>>, Vec<u64>)>();
    let mut job_txs = Vec::with_capacity(n);
    let mut job_rxs = Vec::with_capacity(n);
    for _ in 0..n {
        let (tx, rx) = std::sync::mpsc::sync_channel::<ChunkJob>(1);
        job_txs.push(tx);
        job_rxs.push(rx);
    }
    let n_u64 = n as u64;
    let (reader_res, worker_results) = std::thread::scope(|s| {
        let handles: Vec<_> = chunks
            .iter_mut()
            .zip(transcriptomes.iter_mut())
            .zip(outcome.per_thread.iter_mut())
            .zip(job_rxs)
            .enumerate()
            .map(|(t, (((chunk, (tr, _)), thread_result), rx))| {
                let clock = clock.clone();
                let recycle_tx = recycle_tx.clone();
                spawn_mapping_thread(s, t, seq_base, move || -> Result<(), (u64, String)> {
                    let _guard = ClockDoneGuard { clock: &clock, t };
                    loop {
                        // the reader stopped (error elsewhere) if the channel closed
                        let Ok(job) = rx.recv() else {
                            return Ok(());
                        };
                        let seq = job.seq;
                        let old_in = std::mem::replace(&mut chunk.chunk_in, job.chunk_in);
                        let old_sizes =
                            std::mem::replace(&mut chunk.chunk_in_size_bytes_total, job.sizes);
                        let _ = recycle_tx.send((old_in, old_sizes));
                        chunk.no_reads_left = !job.has_reads;
                        chunk.i_chunk_in = seq as u32;
                        chunk_turn_set(Some((clock.clone(), t, seq)));
                        map_threads_map_one(ctx, chunk, tr, seq, job.log, false, thread_result)
                            .map_err(|err| (seq, err))?;
                        if !job.has_reads {
                            return Ok(());
                        }
                        clock.advance(t, seq + n_u64);
                    }
                })
            })
            .collect();
        drop(recycle_tx);

        // reader: chunk seq goes to thread (seq - seq_base) % n
        let mut reader_res: Result<(), (u64, String)> = Ok(());
        let mut seq = seq_base;
        let mut empties = 0usize;
        loop {
            let t = ((seq - seq_base) % n_u64) as usize;
            let (mut chunk_in, mut sizes) = recycle_rx.try_recv().unwrap_or_default();
            let mut log = String::new();
            let has_reads =
                match reader.fill(p, read_in, &mut chunk_in, &mut sizes, t as i32, &mut log) {
                    Ok(has_reads) => has_reads,
                    Err(err) => {
                        reader_res = Err((seq, err));
                        break;
                    }
                };
            let job = ChunkJob {
                seq,
                chunk_in,
                sizes,
                has_reads,
                log,
            };
            if job_txs[t].send(job).is_err() {
                // the thread failed; its error is reported
                break;
            }
            seq += 1;
            if !has_reads {
                empties += 1;
                if empties == n {
                    break;
                }
            }
        }
        // closing the channels stops threads that wait for input
        drop(job_txs);
        let worker_results: Vec<Result<(), (u64, String)>> = handles
            .into_iter()
            .map(join_mapping_thread)
            .collect();
        outcome.next_seq = seq;
        (reader_res, worker_results)
    });
    outcome.i_read_all = reader.i_read_all;
    outcome.read_files_index = reader.read_files_index;
    first_error(
        worker_results
            .into_iter()
            .filter_map(Result::err)
            .chain(reader_res.err()),
    )
}

/// The error of the earliest chunk (input order), so that the reported error
/// does not depend on thread timing.
fn first_error(errors: impl Iterator<Item = (u64, String)>) -> Result<(), String> {
    match errors.min_by_key(|(seq, _)| *seq) {
        Some((_, err)) => Err(err),
        None => Ok(()),
    }
}

/// After mapping: append the per-thread Chimeric.out.* and Unmapped.out.mate*
/// temp files of threads 1.. to the outputs, in thread order (upstream:
/// chunkFstreamCat when each thread completes). The files are emptied.
pub fn map_threads_cat_thread_files(
    chunks: &[crate::read_align_chunk::ReadAlignChunk],
    sinks: &crate::in_out_streams::OutputSinksHandle,
) -> Result<(), String> {
    let cat = |path: &str, write: &dyn Fn(&[u8]) -> Result<bool, String>| -> Result<(), String> {
        let Ok(file) = std::fs::File::open(path) else {
            return Ok(());
        };
        let mut reader = std::io::BufReader::with_capacity(1 << 20, file);
        loop {
            let buf = std::io::BufRead::fill_buf(&mut reader).map_err(|err| {
                crate::error_warning::fatal_error(
                    crate::error_warning::EXIT_CODE_FILE_OPEN,
                    format!(
                        "EXITING because of FATAL ERROR: could not read temporary file {}: {}\n",
                        path, err
                    ),
                )
            })?;
            if buf.is_empty() {
                break;
            }
            let len = buf.len();
            write(buf)?;
            std::io::BufRead::consume(&mut reader, len);
        }
        let _ = std::fs::File::create(path);
        Ok(())
    };
    for chunk in chunks.iter().skip(1) {
        if let Some(path) = &chunk.chunk_out_chim_sam_path {
            cat(path, &|data| sinks.write_chim_sam(data))?;
        }
        if let Some(path) = &chunk.chunk_out_chim_junction_path {
            cat(path, &|data| sinks.write_chim_junction(data))?;
        }
        for (imate, path) in chunk.chunk_out_unmapped_reads_paths.iter().enumerate() {
            cat(path, &|data| sinks.write_unmapped(imate, data))?;
        }
    }
    Ok(())
}

/// Stack of the mapping threads. The alignment stitching recursion
/// (stitchWindowAligns) is at most `--seedPerWindowNmax`+1 levels deep (51 by
/// default), ~32 KB/level in debug and ~12 KB/level in release builds, so the
/// 2 MiB default of spawned threads is too small for debug builds. 64 MiB
/// covers seedPerWindowNmax up to ~2000 (debug) / ~5000 (release) while
/// keeping reserved address space modest under `ulimit -v` / h_vmem limits.
/// Only touched pages are committed.
pub const MAP_THREAD_STACK_BYTES: usize = 64 << 20;

type MappingHandle<'scope> =
    Result<std::thread::ScopedJoinHandle<'scope, Result<(), (u64, String)>>, (u64, String)>;

/// Spawn mapping thread `t` (mapThreadsSpawn.cpp:8 pthread_create); a failure
/// is the upstream error, reported as the error of chunk `seq_base`.
fn spawn_mapping_thread<'scope, 'env, F>(
    s: &'scope std::thread::Scope<'scope, 'env>,
    t: usize,
    seq_base: u64,
    f: F,
) -> MappingHandle<'scope>
where
    F: FnOnce() -> Result<(), (u64, String)> + Send + 'scope,
{
    std::thread::Builder::new()
        .name(format!("star-map-{t}"))
        .stack_size(MAP_THREAD_STACK_BYTES)
        .spawn_scoped(s, f)
        .map_err(|err| {
            (
                seq_base,
                crate::error_warning::fatal_error(
                    1,
                    format!(
                        "EXITING because of FATAL ERROR: phtread error while creating thread # {}, error code: {}",
                        t,
                        err.raw_os_error().unwrap_or(-1)
                    ),
                ),
            )
        })
}

fn join_mapping_thread(handle: MappingHandle<'_>) -> Result<(), (u64, String)> {
    handle?
        .join()
        .unwrap_or_else(|panic| std::panic::resume_unwind(panic))
}
