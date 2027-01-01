# Decisions log

Choices made while auditing and fixing the translation that someone may want
to revisit. Newest at the bottom. Upstream = STAR 2.7.11b (`b1edc1208d91`).

## D1. Emulate STAR's genome padding virtually instead of storing it

STAR allocates 200 bytes of `GENOME_spacingChar` (5) before `G[0]` and after
the last base, and several routines read into it (suffix-array comparison,
sjdb insertion, transcriptome quantification, chimeric repeat scans). The Rust
`Genome::g` is unpadded. Rather than change the storage layout (66+ call
sites), out-of-range reads go through
`suffix_array_funs::genome_base_padded`, which returns 5. Same results as
upstream; costs one compare per base. Revisit if profiling shows it matters, in
which case store the genome padded with an offset.

## D2. `validateinput` cargo feature gates only hot-path checks

Policy for fixes: checks that run once per run, file, parameter, or record are
always on and turn would-be panics into STAR-style fatal errors. Only checks in
per-base or per-seed inner loops go behind `--features validateinput`. Without
the feature, malformed input that upstream also mishandles may give garbage or
a panic, but never undefined behavior.

## D3. Round 1 fix organization

Round-1 audit reports (7 parallel auditors) were split into five fix streams
with disjoint file ownership (core, io, bam, solo, params), each in its own
git worktree, merged back to main. Each stream's revisit-worthy decisions are
merged into this file below under "Round 1".

## Round 1 decisions

IDs are prefixed by fix stream (CORE, IO, B=bam, SOLO, params, M=merge).

## Round 1 — core stream

### CORE-D1 Random multimapper order: port std::mt19937 + libstdc++ uniform_real_distribution (F1)
- Context: `--outMultimapperOrder Random`, `--outSAMprimaryFlag`/multNmax random primary, and toTranscriptome primary pick all draw from `rngMultOrder` (std::mt19937, seeded `runRNGseed*(iChunk+1)`) through `rngUniformReal0to1` (std::uniform_real_distribution<double>(0,1)). Rust used fixed placeholder values.
- Choice: src/std_random.rs `Mt19937`; `uniform_real_0_1` = libstdc++ generate_canonical<double,53>: two 32-bit draws, (x1 + x2*2^32)/2^64, clamped to nextafter(1,0). Seed is `(runRNGseed as i32).wrapping_mul(iChunk+1) as u32` (C++ int product converted to the uint_fast32 seed). funPrimaryAlignMark takes the RNG by value (C++ passes `std::mt19937 rngMultOrder` by value, so the copy's draws are discarded - kept). quantTranscriptome draws one value from the member RNG per read when quantTranscriptomeSAMoutput is on (ReadAlign_outputAlignments.cpp), was hard-coded 0.0.
- Why: libstdc++ is the reference build (Linux static binary). libc++ (Mac binary) produces the same doubles except it does not clamp to <1 (only differs when the result would round to 1.0, probability ~2^-54), so the Mac binary can verify it. Verified SAM-identical to the Mac binary single-threaded (repeats, palindromic PE, Random +/- multNmax/AllBestScore/runRNGseed).
- Revisit: multi-threaded runs are not comparable with upstream anyway (chunk-to-thread assignment is nondeterministic upstream; Rust maps single-threaded, see IO-D3/R17).

### CORE-D2 Remove expand_collapsed_same_locus_paired_multimaps (F6)
- Context: function had no upstream counterpart (added in 12922c8 "stable but incomplete") and invented extra paired alignments.
- Choice: deleted. Experiments (3-locus repeat with overlapping mates; palindromic repeats; outFilterMultimapNmax 100; Random order variants; peOverlap) are SAM-identical to upstream without it, so no real divergence was being papered over in those cases.
- Revisit: if a SAM diff with collapsed paired multimappers shows up, look at stitchWindowAligns/multMapSelect window dedup, not at a post-hoc expansion.

### CORE-D3 trBest/trMult pointer identity emulated by index (F7)
- Context: C++ trMult[i] and trBest are pointers into trAll; writes through them (chr/str/roStr/roStart/cStart/primaryFlag) are visible everywhere, and `trMult[i]==trBest` is pointer identity. Rust holds copies.
- Choice: multMapSelect tracks the (iW,iTr) origin of each trMult entry, swaps it with the shuffle, returns the trMult index of trBest (`ReadAlign.tr_mult_best_index`), and mirrors the written fields back into tr_all and tr_best. transformGenome uses the index instead of struct equality. trBest is found by key-field match against window [0] entries, falling back to the first window whose [0] has maxScore.
- Revisit: if a consumer reads another field written through trMult pointers.

### CORE-D4 Upstream bugs kept for parity (no memory error): F9, F16, F17
- F9 WlastAnchor=-1 (uint) disables last-anchor marking; F16 lDel=nDel in peOverlapSEtoPE; F17 flagDirMap compares Shift+L with splitR[1] only.
- Choice: replicated. They change which seeds/alignments/stat values exist; fixing them changes output vs upstream on valid input. No UB involved.
- Revisit: if the project decides to fix upstream logic bugs deliberately (would need a flag).

### CORE-D5 Upstream memory bugs where star-rs does the intended thing
- F3 (exons[-1] when a mate has no exons): guarded, conversion fails like an empty mate. F4 (21st exon): checked before the write, conversion fails. F10/F11/F12/F13/F15: kept the existing bounded behavior. F14: transformGenome diploid dedup compares the real last exon (exons[nExons-1]) instead of the stale exons[nExons] slot. F22: i64 gaps instead of int truncation. G15: convertNucleotidesToNumbersRemoveControls writes compactly (r1[ir1]) - a control char inside a sequence line no longer shifts bases/leaves a stale byte. G16/G18/G19 kept. G17: memcmp past the buffer replaced by a bounded compare that treats bytes past the end as GENOME_spacingChar (5).
- Why: BRIEF rule 2. On valid input without these triggers output is identical.

### CORE-D6 Virtual genome padding for out-of-range genome reads in sjdbPrepare (G3)
- Context: C++ reads G[-1], G[-2], ... (the allocation has a padding prefix filled with GENOME_spacingChar) and past the end when junction flanks run off the genome; Rust panicked.
- Choice: all such reads go through `suffix_array_funs::genome_base_padded` (same rule as D1 on main); coordinate arithmetic wraps like C++ uint.
- Verified: GTF exon 1-50 with overhang 100: Genome/SA/SAindex/sjdbInfo/sjdbList byte-identical to upstream; SAM identical; on-the-fly insertion and twopassMode Basic identical.

### CORE-D7 Unsupported features fail fast (G4, G12, G13)
- G4 `--genomeFastaFiles` at the mapping step (extra sequences): Err "not supported in star-rs" (the port was broken: SA insertion never wired). 
- G12 `--genomeTransformType` != None at genomeGenerate, `--genomeTransformOutput` at mapping (transformed genome), genomeType SuperTranscriptome at mapping: Err "not supported in star-rs".
- G13 genomeLoad: NoSharedMemory unchanged. Remove and LoadAndExit: Err "not supported in star-rs: genomes are never loaded into shared memory" (Remove used to print a false "DONE"). LoadAndKeep/LoadAndRemove: load a private copy and add a WARNING to Log.out (results identical, only memory sharing differs).
- Revisit: implement shared memory (shared_memory.rs is an unused simulation) or genome transformation / insertSeqSA if users need them.

### CORE-D8 Load-time index validation (G9, G7, G18) - once per run
- chrName/chrLength/chrStart counts consistent, chrStart monotonic, nGenome >= chrStart[nChrReal]; Genome/SA sizes vs genomeFileSizes; truncated SA/SAindex; GstrandBit+3 <= 64; gChrBinNbits too large; gSAindexNbases >= 32 (generate and load). Errors use the "re-generate genome" style. genomeGenerate refuses an empty SA (all-N FASTA) - upstream aborts with bad_alloc (exit 134).
- PackedArray reads: the unchecked read_unaligned replaced by a bounds-checked slice copy (panic instead of UB on a corrupt index). assignAlignToWindow: get_unchecked replaced by indexing; the seedPerWindowNmax BUG panic is now Err.
- Why: D2 allows once-per-run checks; the bounds checks in PackedArray/assignAlignToWindow are per-seed but replace UB, which rule 4 forbids; their cost is one compare on an L1-resident length. Not put behind validateinput because then the default build could still be UB on corrupt input.
- Revisit: if profiling shows the PackedArray check matters, move it behind validateinput and rely on the load-time size validation (SA content itself is not validated).

### CORE-D9 Byte-based FASTA/GTF/sjdb reading (G11, G5)
- Files read as bytes and split on '\n' (C++ getline); names converted with from_utf8_lossy; in sequence lines bytes >= 0x80 are controls (C++ signed char < 32) and skipped. genomeScanFastaFiles sizes are u64. chrName.txt split on '\n' only ('\r' stays in the name, like C++).
- Revisit: lossy conversion changes non-UTF-8 chromosome names in output (U+FFFD) - upstream writes the raw bytes.

### CORE-D10 Genome/SA/SAindex read without gzip sniffing (G10)
- Plain std::fs::read in cli.rs. A gzipped index is now rejected (as upstream). tests/cli.rs `cli_align_reads_auto_detects_gzip_genome_index_files` encoded the old behavior; renamed to `..._rejects_gzip_...` and asserts the error.

### CORE-D11 GTF exons with start 0 or end < start skipped with a warning (G20)
- Upstream wraps uint and builds garbage junctions. star-rs skips the exon (like upstream's own end > chrLength rule) and logs a WARNING.

### CORE-D12 sjdbOverhang user detection by inputLevel (G14)
- Parameters::inputParameters now stores the sjdbOverhang inputLevel in `ParametersGenome.sjdb_overhang_input_level` (params-owned file, 1 field + 5 lines). genomeLoad: inputLevel==0 && genome value >0 -> take it; sjdbInfo && inputLevel>0 && differ -> fatal. genomeGenerate without annotations and explicit >0 --sjdbOverhang -> fatal (upstream message). Verified against the binary (messages identical; exit code is 1 in star-rs vs 104/105 upstream - general star-rs exit-code mapping, params stream).
- Note: Parameters built programmatically (not via inputParameters) have inputLevel 0, i.e. "default".

### CORE-D13 Lazy init of auxiliary ReadAlign objects (peOverlap, WASP)
- read_align_chunk_map_chunk.rs (bam stream) builds peMergeRA/waspRA as Default with empty buffers; peOverlap panicked (also the ROUND2 note "max_score_mate empty"). `readalign_ensure_aux_initialized` builds them on first use with the main RA's RNG seed. Verified peOverlap SAM-identical, incl. chimMultimapNmax>0 and old chimeric WithinBAM (no panic).

### CORE-D14 WASP remapping inline (F20)
- variationAdjust applied in place to alignsGenOut.alMult[0]; when no injected remap outcomes are present waspMap remaps inline (mapOneRead, multMapSelect, mappedFilter, transformGenome) instead of returning the previous read's stale type; a missing injected outcome is Err "BUG".
- Not verifiable end-to-end: Rust params never set wasp_yes and vA/vG/vW are not output (params/bam streams).

### CORE-D15 64-bit counters and coordinates (F2, F5, F21, G2, G5, G21, G22)
- Stats counters u64 (C++ uint). createExtendWindowsWithAlign a1 u64. maxMappableLength2strands: gSAsparseD>16 accepted (heap fallback), ind1 u64. winBinNbits rounding floor(log2(x)+0.5) restored (1e6 gap -> 18, C++ Log.out confirms). sjdbBuildIndex nGsj/offsets u64 (parameters_chimeric.rs n_gsj field widened). Genome::OpenStream sizes u64. genomeChrBinNbases u64.
- Not changed: `chr_length_all: Vec<u32>` (bam/SAM header code, chromosomes > 4 Gb) - bam stream.

### CORE-D16 Log.final.out formatting
- Section headers (UNIQUE/MULTI-MAPPING/UNMAPPED/CHIMERIC READS:) use width w1-1: C++ setw counts the embedded "\n". NaN printed as "-nan" (glibc x86_64; the Mac binary prints "nan"). Verified against the binary.

### CORE-D17 Build isolation
- Shared CARGO_TARGET_DIR: worktrees overwrite each other's star_rs artifacts (same package path hash). All builds/tests ran with RUSTFLAGS="--cfg star_rs_fix_core" (earlier "-Cmetadata=fixcore") via scratchpad/core_cargo.sh; the binary used for parity runs is copied to scratchpad/core_star_rs and checked for a marker string.

## Round 1 — io stream

### IO-D1. Read names / sequences must be UTF-8 / ASCII (R6, R14, R15)
- Context: STAR treats read files as bytes. star-rs carries read names, readNameExtra, sequences
  and qualities in `String`s through the whole output path (SAM text is a `String`, BAM name from
  `read_name: String`, unmapped/BySJout buffers are `String`s), owned by several streams.
- Choice: the chunker (processChunks) and readLoad now work on bytes, so no UTF-8 validation or
  lossy conversion happens while reading. readLoad then requires: read name token and
  readNameExtra valid UTF-8; sequence and quality ASCII. Violations give a clean fatal error
  ("... contains bytes that are not valid UTF-8, which star-rs does not support" / "... contains
  non-ASCII bytes ..."), never a panic and never silent mangling.
- Why: converting every output sink to `Vec<u8>` touches read_align_one_read, map_chunk, BAM,
  direct.rs, chimeric/unmapped outputs (other streams) — too large and conflict-prone for this round.
  Non-ASCII sequence/quality is invalid FASTQ; non-UTF-8 read names are rare (Latin-1 names).
- Divergence: STAR maps such reads (verified: Latin-1 byte in read name -> STAR maps 10/10,
  star-rs exits with the error above). Output-side `from_utf8(..).unwrap()` sites were replaced by
  lossy conversions as a second guard (unreachable via readLoad).
- Revisit: make `ReadAlign::read_name`, `read_name_extra`, and the SAM/unmapped/BySJout buffers
  `Vec<u8>`; then drop `readload_utf8`/`readload_ascii` in src/read_load.rs. With bytes, R15 (signed
  char clamp of qualities >=128 to 33 under --outQSconversionAdd) must also be ported.

### IO-D2. Mate files with different numbers of records are a fatal error (R12)
- Context: STAR stops at the first EOF of either mate stream; when mate 2 is shorter it reads out
  of bounds and then errors; when mate 2 is longer it silently ignores the extra mate-2 reads
  (verified: exit 0, 7 reads mapped).
- Choice: when mate 1 has a record but another mate stream is at EOF, or mate 1 ends while
  another mate stream still starts with '@'/'>', exit with STAR's own message "EXITING because of
  FATAL ERROR: read files are not consistent, reached the end of the one before the other one".
  Trailing blank lines in a mate file are not an error. Not applied to SAM input (one stream).
- Why: silently dropping reads is data loss; invalid input should fail loudly.
- Revisit: src/read_align_chunk_process_chunks.rs (`check_mates`, `MATES_INCONSISTENT_ERR`).

### IO-D3. --runThreadN: mapping stays single-threaded (R17)
- Context: upstream N-thread output is chunk-interleaved and nondeterministic; the reference is the
  single-thread order. star-rs maps only `ra_chunks[0]` on the calling thread.
- Choice: not implemented this round. Output is identical for every --runThreadN value.
- Why: a deterministic parallel design (reader hands chunks to N workers, outputs re-ordered by
  chunk index) needs: per-worker ReadAlign/transcriptome copies (map_chunk takes `&mut
  Transcriptome`), merging per-chunk SJ/BAM-coordinate-bin/solo state in chunk order, a fixed
  multimapper RNG seeding independent of thread count (STAR seeds per thread:
  runRNGseed*(iChunk+1), so even single-thread order would only match with N=1), and changes to
  read_align_chunk_map_chunk.rs / star.rs / solo, owned by other streams.
- Mitigation: per-thread chunk input buffers are now allocated on demand, so the N-1 unused
  ReadAlignChunk objects no longer each hold chunkInSizeBytesArray*readNends bytes.
- Revisit: map_threads_spawn.rs + star.rs mapping loop; give each worker its own chunk, collect
  `ReadAlignChunkMapChunkResult`s keyed by `i_chunk_in` and append in order.

### IO-D4. Read input streaming design (R7, F16, F17)
- `parameters_open_read_input_streams` (src/parameters_open_reads_files.rs) returns one
  `Box<dyn BufRead + Send>` per entry of readFilesNames:
  - no readFilesCommand, one file per mate: file opened directly; gzip detected by reading the
    first two bytes and chaining them back (no seek: FIFOs, `<(...)`, /dev/stdin work). Gzip
    auto-detection is a documented star-rs extension (README); STAR itself fails on .gz.
  - several files per mate, no command (STAR uses `cat`): built-in lazy concatenation with
    `FILE i` markers and per-file gzip detection; a missing final newline is added so the next
    `FILE` marker stays on its own line (STAR would glue it to the last line).
  - readFilesCommand: `<sysShell or /bin/sh> -c '<cmd>   "$1"' <shell> <file>`, once per file, stdout
    piped and streamed with the same `FILE i` markers and added newline (STAR-B053); the file name is
    an argument, so the shell does not interpret it (STAR-B118); stdin/stderr inherited; exit status ignored (as STAR); the child is killed and
    reaped when the stream is dropped (STAR's closeReadsFiles kills too). No FIFO / readsCommand
    file is created in _STARtmp; Log.out gets the script text but not the `ls -lL` listing.
- All files are checked for openability up front (STAR's `rftry`), with STAR's error text.

### IO-D5. FASTA line without trailing newline at EOF keeps its last base
- STAR's getline/gcount arithmetic drops the last character of a final FASTA sequence line that
  lacks '\n'. star-rs keeps it. (Only reachable for a single directly-read file; lists/commands
  add the newline.)

### IO-D6. O11: PE-merged old chimeric output uses seRA's junction values
- STAR passes the PE ReadAlign's chimJ0/chimJ1/chimMotif/chimRepeat0/1, never set for the read.
  star-rs passes seRA's (the detection ran on seRA; values are genomic coordinates). Old detection
  with peOverlap only allows --chimOutType WithinBAM, where these fields are not written, so no
  observable output changes today. Could not be checked with the binary because star-rs panics in
  the peOverlap path (see report: read_align.rs:238, core stream).

### IO-D7. O10: BySJout stage-1 SJ buffer
- STAR tests chunkOutSJ1->N against chunkOutSJ->Nstore and grows chunkOutSJ. star-rs tests sj1
  against its own capacity and grows sj1 (collapse results are identical; only collapse timing and
  the "Increased the size of chunkOutSJ" Log.out number can differ).

### IO-D8. O12: peOverlapChimericSEtoPE tie-breaker kept as in STAR
- `exons[jj][EX_R]` uses the mate index as exon index (intent unclear: maybe the junction exon of
  that mate). Kept as STAR (no memory error in Rust: fixed-size exon array). The shift loop that
  reads past nExons in STAR stays bounded in Rust.

### IO-D9. CR4 clipChunk on malformed chunks (R16)
- findChar is bounded; a missing '\n' ends the scan, and out-of-range clip offsets are skipped
  instead of returning a star-rs-specific error, so readLoad then reports the malformed read with
  STAR's "quality string length is not equal to sequence length" message, as STAR does.

### IO-D10. Single shared read-input opener (merge note)
- All read-file opening (direct file, comma-separated list, readFilesCommand) is in
  `crate::parameters_open_reads_files::parameters_open_read_input_streams(&p) -> Result<(Vec<ReadStream>, String /*Log.out text*/), String>`.
  star.rs's main mapping uses it; the params stream's copy of the old opening block in
  two_pass_run_pass1.rs (pass 1) should be replaced by a call to this function after merge, and its
  streams passed to `readalignchunk_processchunks_from_readers_l11_readalignchunk_processchunks`
  (which now takes `&mut Vec<Box<dyn BufRead + Send>>`). Pass 2 must open fresh streams (call again).

## Round 1 — bam stream

### B1. State shared across chunks/threads (F2): `SharedMapStateHandle`
- Context: upstream keeps run-wide state in the one shared `Parameters P` (e.g. `P.outBAMsortingBinStart`, decided by the first chunk/thread that fills its coord buffer, then used by every thread). star-rs clones `Parameters` per chunk/read (`p_one_read = p.clone()`), so writes were lost and each chunk computed its own bins.
- Choice: `read_align_chunk_map_chunk::SharedMapState` (Mutex fields) behind `SharedMapStateHandle(Arc<..>)`, stored in `Parameters::shared_map_state`. `Clone` shares the Arc (every clone of a run's Parameters sees the same state); `Default` makes a fresh one; `PartialEq` is always true; `reset()` gives a new state (called by parameter initialisation, so each run starts fresh). `shared_map_state_apply(&mut p_one_read)` copies already-decided shared values into the per-chunk clone; `shared_bam_sorting_bins_determine(p, compute)` decides once under the mutex.
- How to extend (solo: CB-name map, UMI length, ...): add a `Mutex<Option<T>>` field to `SharedMapState`, a determine-once helper like `shared_bam_sorting_bins_determine`, and copy it into the clone in `shared_map_state_apply`.
- Revisit: a typed "run context" separate from Parameters would be cleaner.

### B2. BAM bytes: identity of the decompressed stream, not the compressed bytes (F13)
- BGZF layout follows htslib (header flushed into its own block, data in 0xff00-byte blocks, EOF block); level from htslib `mode2level` on "w"+level (first digit: -1 -> 1, 10 -> 1, 0 -> 0).
- Compressed bytes differ from upstream because flate2 (miniz_oxide backend) is not zlib. All checks compare decompressed records/header. Revisit: switch flate2 to the zlib backend if byte identity of .bam files is required.

### B3. Sorted BAM in memory; no temporary bin files
- star-rs keeps sorting bins in memory (no `_STARtmp/BAMsort` files), so there is nothing to clean up with remove_dir_all in the BAM path; tmp-dir policy belongs to "params". With `limitBAMsortRAM` star-rs errors where upstream can wait forever (U-B10, F21).

### B4. bamRemoveDuplicates ordering
- Upstream qsorts the group by name, then pairs by coord/flag/CIGAR/seq, and keeps the first highest-AS pair among identical pairs. qsort is not stable and is platform dependent (glibc mergesort vs macOS), so for equal-AS identical pairs the chosen pair differs between upstream builds. star-rs uses a stable sort (= glibc's mergesort result). Verified identical to the macOS binary whenever the best AS is unique (cpp_parity test uses unique best scores).
- Names are compared as signed `char` (x86 upstream).
- Only NH==1 records (the ones compared) are validated; multimappers are only flagged, like upstream.

### B5. Read names > 254 characters (O9)
- BAM l_read_name is 8 bits; upstream writes a corrupt record. star-rs: Err "read name is too long for BAM output (maximum 254 characters)".

### B6. Attribute buffer
- Attributes are appended to a growable Vec (upstream: fixed `attrOutArray`, overflowable with long CB/UB/GN). Same bytes for valid input.

### B7. toTranscriptome primary flag / random order (deferred to core)
- Rust always marks the first projection as primary: `primary_pick_fraction` is 0.0 and there is no mt19937 `rngMultOrder` per chunk. Matches upstream for default `--quantTranscriptomeBan`/`--outMultimapperOrder Old_2.4`; differs with `--outMultimapperOrder Random` (needs core's RNG port).

### B8. WASP (F06)
- `--varVCFfile` is implemented (VCF loaded at genome load like STAR.cpp:142, vA/vG tags verified identical to upstream).
- `--waspOutputMode SAMtag`: upstream parameter checks (unknown mode exit, requires VCF, requires BAM) are ported; after them star-rs fails fast with "--waspOutputMode SAMtag (WASP re-mapping) is not supported in star-rs". Re-mapping needs a full second ReadAlign per read inside core's oneRead (wasp_remap_outcomes are never supplied). `--varVCFfile` + `--outTransformOutput` also fails fast (genOut genome not supported).

### B9. VCF parsing
- Lines are parsed one at a time. Upstream reads tokens across line ends, so a line without the sample column swallows the next line (U-B9); star-rs treats it as undefined genotype. Genotype alleles use C `atoi` like upstream ('.' -> 0), no separator check (upstream has none). Invalid POS / allele index beyond ALT list -> Err (upstream: stream failure / std::out_of_range abort).

### B10. outSJfilter* negative values (F09/F14)
- Parameters.cpp:722-727 maps negative minimums to INT32_MAX; ported in parameters.rs (minimal edit, params' file). Fewer than 4 values -> parameter error (upstream `.at()` abort). outputSJ compares as unsigned like upstream.

### B11. signalFromBAM bounds (F30)
- Reference ids outside the header and signal positions outside [0, chrLen) (crafted BAM, read1_5p at position 0) -> Err; upstream reads/writes out of bounds. Positions computed in u64 (upstream uint32 overflow for chromosomes >= 1.07 Gb when stranded).

## Round 1 — solo stream

### SOLO-D1 Shared solo state across features and chunks (S1, S4, S-01, S-02)
- Context: C++ shares `P.pSolo`, `readBarSum` and `readFeatAll` between features through pointers. The Rust translation cloned them per feature/chunk, so readBarSum was never set (every run panicked), readFeatAll was empty, and CB-string maps / complex umiL learned during mapping were lost.
- Choice: `Solo::processAndOutput` moves `readBarSum` into each SoloFeature for the duration of its processing, and moves each chunk's `readFeat[feature]` into `readFeatAll` (they are consumed by one feature only). Mapping-time state (`--soloCBtype String` map, complex umiL, and the BAM CB/UB tag table) lives in `ParametersSolo.shared: SoloSharedState(Arc<Mutex<SoloSharedInner>>)`. Per-chunk `Parameters` clones share the Arc, and `parameterssolo_sync_shared_state` copies the results into `p.p_solo` before Solo counting. read_align_chunk_map_chunk.rs was not touched for this.
- Why: it is local to solo files and independent of the general per-chunk clone mechanism (`shared_map_state` from the bam stream). The map is append-only, so first-seen indices stay global.
- Revisit: the same state could be moved into `SharedMapState`. That needs no change in behavior.

### SOLO-D2 Errors from counting propagate (S-03, S5)
- Choice: the count/quant closures return `Result<String,String>`, and star.rs propagates with `?`. Malformed temp records are `Err` with a "Malformed STARsolo ... record" message (they are internal files, so this indicates a bug, not user input).

### SOLO-D3 Double formatting = C++ ostream default (S-08)
- Choice: `solo_format_double` emulates `%g` with precision 6. NaN is printed as `-nan` (glibc x86-64: 0/0 gives the default NaN with the sign bit set), and infinities as `inf`/`-inf`. It is used for Summary.csv, UniqueAndMult matrices, transcriptEndDistanceDistribution.txt, the Transcript3p matrix and the Solo GiB log line.
- Revisit: positive NaNs (not produced by these formulas) would print `nan` in glibc.

### SOLO-D4 EmptyDrops_CR RNG = libstdc++ (S-10)
- Choice: `Mt19937` with seed `(19760110*(isim+1)) mod 2^32`. `LibstdcxxDiscreteDistribution` normalizes the weights by their sum, takes partial sums with the last one set to 1.0, and returns the `lower_bound` of `generate_canonical<double,53>`. That canonical value uses two draws, `(r1 + r2*2^32)/2^64` with the sum rounded to double, clamped to nextafter(1,0). With fewer than 2 weights it returns 0 without drawing (libstdc++ clears _M_prob).
- Why: Linux STAR built with libstdc++ is the reference. libc++ (Mac) would differ.
- Revisit: not verified against a Linux binary (none available offline). Unit tests check the mt19937 10000th value and the draw/lookup structure.

### SOLO-D5 S-15 sort
- Choice: the graph collapse sorts records by their first word with a stable `sort_by_key`. UMIs within a gene are distinct, so the order equals qsort's for any stability.

### SOLO-D6 S-12 SGT with < 5 points
- Choice: skip EmptyDrops_CR, log "only N distinct non-zero ambient gene counts, Simple Good-Turing estimation needs at least 5; no additional non-ambient cells will be detected", and keep the simple-filter cells. C++ behavior is undefined there (uninitialized PZero). The old Rust fallback (an invented estimator) was removed.

### SOLO-D7 Barcode window past the read end (S7, S8, S12)
- Choice: Simple/samTagOut CB/UMI extraction uses C++ `substr` semantics (clamped end). A start beyond the read length is a fatal error (C++ throws out_of_range). `--soloCBstart 0` / `--soloUMIstart 0` are fatal parameter errors. extractBarcode rejects pos[1] >= length instead of returning a truncated barcode (SOLO-U9).

### SOLO-D8 Things not emulated
- CellReads.stats row order: C++ iterates an unordered_map (hash order, libstdc++-specific). Rust uses BTreeMap (sorted by CB index). The content is the same, but the row order differs. Revisit if a byte-exact comparison is needed (that would require emulating std::hash<uint32> bucket order).
- Multimapper gene order inside a UMI's gene set (S-14): C++ iterates unordered_map, Rust iterates BTreeMap, so the norm summation order can differ in the last bit. The 1/norm multiplication was matched.
- S26 (non-ASCII barcode quality bytes): not fixed (invalid FASTQ only, low).
- S-24: indices are not widened to u64. Growth past 2^32 is a fatal error instead of wrapping.

### SOLO-D9 SmartSeq CellReads.stats
- With `--soloCellReadStats Standard`, SmartSeq now completes (S-19). Its CellReads.stats has only the header and the CBnotInPasslist row, because no per-cell flag counts are accumulated for SmartSeq in C++ either (countSmartSeq never calls countsAdd).

### SOLO-D10 Transcript info for --soloFeatures Gene (cli.rs, outside ownership)
- C++ Transcriptome.cpp:32 loads transcriptInfo/exonInfo for `quant.trSAM || quant.gene || quant.geneFull_Ex50pAS`. cli.rs passed only trSAM, so Gene counted nothing. This was fixed in cli.rs (one condition).

### SOLO-D11 BAM CB/UB tags (F12, S-04)
- After counting, Solo publishes the samAttrFeature readInfo (moved, not copied), cbWLstr and umiL as `SoloBamTags` in the shared state. bam_bin_sort_by_coordinate.rs and bam_bin_sort_unmapped.rs call `solo_bam_tags_add(&p.p_solo, record, iReadWord)` (a one-line call site each, owned by the bam stream). The unmapped sorter keeps each record's iRead word. Tag values follow SoloFeature_addBAMtags.cpp ("-" when undefined).

### SOLO-D12 Velocyto without Gene
- Fatal parameter error at processing time (C++ indexes featureInd[Gene] = -1, SOLO-U23).

## Round 1 — params stream

### P1. Exit codes carried in error strings
- Context: star-rs propagates fatal errors as `Err(String)` everywhere; C++ exits with 102/104/105/109/... (F14).
- Choice: `error_warning::fatal_error(code, msg)` prefixes a marker (`\u{1}STAR_EXIT_CODE=<code>\u{1}`) that `cli::report_fatal_error` strips. Unmarked errors are classified by matching the longest upstream `exitWithError` message literal (table generated from STAR/source, 192 entries) contained in the message; unmatched messages default to 102 (EXIT_CODE_PARAMETER, 141 of 190 upstream calls). `limitGenomeGenerateRAM=0` is an ordinary parameter error, exit 102 (C++: message only in Log.out, `exit(1)`; STAR-B014).
- Why: no signature churn across streams; messages copied verbatim from C++ get the right code automatically.
- Revisit: other streams can wrap their errors with `fatal_error(EXIT_CODE_..., msg)` where the message text differs from C++. A typed error enum would be cleaner long term. Library callers that compare error strings with `==` must strip the marker (`fatal_error_code_and_message`); no existing test does.

### P2. Library `run_cli` vs binary `run_cli_binary`
- Context: F02 (no output when argv[0]=="STAR"). Existing tests call `run_cli(["STAR", ...])` without `--outFileNamePrefix` and rely on it not writing into the crate directory.
- Choice: the binary (`main.rs`) always uses `run_cli_binary`, which writes Log.out/outputs/tmp dirs like upstream regardless of argv[0]. The library function `run_cli` keeps an explicit, documented in-memory mode for argv[0]=="STAR" with the default prefix "./" (no filesystem side effects at all, including no `_STARtmp`).
- Revisit: if the library API should always behave like the binary, convert the tests to use temp prefixes and drop the in-memory mode.

### P3. Never delete a directory star-rs did not create (F01)
- Choice: a user `--outTmpDir` must not exist (mkdir, exit 102 with the C++ message). The default `<prefix>_STARtmp/` and the STAR-reserved run dirs `<prefix>_STARpass1/`, `<prefix>_STARgenome/` are cleared and re-created like upstream (stale dirs from crashed runs would otherwise make every later run fail). At the end of a run `_STARtmp`/`--outTmpDir` is removed only if `Parameters::out_file_tmp_created` is set (new field, set only by `sysremovedir_prepare_tmp_dir`). `remove_dir_all` does not follow symlinks (like nftw FTW_PHYS).
- Audit of removals: `sys_remove_dir.rs` (only removal of directories; call sites: star.rs x3 now guarded, cli prepare for the three reserved names); `read_align_chunk.rs:218,294` remove chunk files `<outFileTmp>/Aligned.out.sam.chunkN` that the run writes into its own tmp dir; `genome_genome_generate.rs:594` removes `SA_N` chunk files it wrote into genomeDir. No other `remove_*` calls in src/.
- Revisit: if clearing a stale `<prefix>_STARtmp/` is considered too risky, replace it by an error.

### P4. Parameter tokenization (F10/F11/F25/F26, U06)
- Choice: values are parsed with an emulation of C++ `istringstream`: ASCII-only whitespace (C `isspace`); string values honour per-token double quotes; scalars read only the first value (trailing tokens/comments ignored); vectors read to the end of the line; `""` yields one empty string. Numeric tokens are strict: the whole token must be a number (C++ silently reads 0 / the numeric prefix, U06) -> exit 102 "invalid value of parameter X". Unsigned values follow libc++/libstdc++: "-N" wraps modulo 2^width, overflow saturates at the max.
- Log.out / `commandLineFull` (@PG CL) print values like C++ `printValues` (numbers re-printed, doubles as `%g`, strings quoted if they contain blanks, vector values each followed by three spaces).
- Numeric vectors with a trailing `// comment` in a parameters file are rejected (C++ would append a 0 value).

### P5. C++ `uint` parameters stored in narrower star-rs fields (F21)
- Choice: parse with C++ u64 semantics, then saturate into the existing Rust field width (u32 fields: alignIntronMax, alignMatesGapMax, outFilterMismatchNmax, seed*, win*, sjdbOverhang, ...). No Parameters field types were changed. `readQualityScoreBase` (C++ uint32) saturates into u8 (only compared against quality characters <= 255, so equivalent); the solo `qs_base` is no longer overwritten from it (C++ sets QSbase=33 in ParametersSolo). `outSAMflagOR/AND` use C++ uint16 semantics (70000 -> 65535, like upstream). `outBAMsortingThreadN` (C++ int) rejects negative values.
- Revisit: values between 2^32 and 2^64 behave as u32::MAX, which only matters for genomic spans > 4.29 Gb.

### P6. Non-UTF-8 command-line arguments (F12)
- Choice: fatal error 102 ("command-line argument is not valid UTF-8") instead of lossy conversion, because a lossy file name would fail later with a misleading "could not open" and a lossy RG line would silently change output.

### P7. --genomeLoad without shared memory (F13)
- star-rs has no shared memory. `Remove`: exit 105 with the upstream "Did not find the genome in memory" error (true for star-rs). `LoadAndExit`: load and check the genome, write Log.out (+ a WARNING that nothing is kept in RAM), exit 0 like upstream. `LoadAndKeep`/`LoadAndRemove`: run like NoSharedMemory with a Log.out warning (the Mac upstream binary also maps normally).

### P8. Log.out / stdout / stderr (F14/F15)
- Log.out is created right after the initial command-line scan (like C++); errors before that only go to stderr. On a later fatal error Log.out contains the parameter log (and the genome-loading log when available) followed by the exitWithError text; logs produced inside the main run before the error are not preserved (star-rs accumulates them in memory).
- stdout gets only what C++ writes to logStdOut (plus the --outStd stream); logs are no longer echoed to stderr. stdout is written after the run (star-rs does not stream progress lines). A closed stdout pipe ends the process quietly with status 141 (C++ is killed by SIGPIPE, which shells report as 141).

### P9. Two-pass pass 1 read input (F03)
- `two_pass_run_pass1.rs::twopass_open_read_inputs` is a copy of the 2nd-pass read-input setup in `star.rs` (region owned by stream io). When io changes that block (F16 FIFOs/stdin, F17 shell readFilesCommand streaming), the merge should apply the same change to the copy, or better make both call one helper.

### P10. F09 not done here
- The `<0 -> i32::MAX` conversion of outSJfilter*/alignSJstitchMismatchNmax (Parameters.cpp:684-691) belongs to stream bam (F09). Only the 4-value length validation (U05) was added in parameters.rs, right before where that conversion would go.

## Round 1 — merge stream

### M1. --genomeLoad without shared memory (reconciled params vs core streams)
star-rs has no System V shared memory. `Remove`: report upstream's own
"Did not find the genome in memory" (exit 105) — exactly what upstream does
when no genome is loaded, which is always the case here. `LoadAndExit`: load and
check the genome, exit 0 with a WARNING that nothing is kept in RAM (keeps
pipelines that pre-load genomes working; later LoadAndKeep runs load a private
copy). `LoadAndKeep`/`LoadAndRemove`: private copy + warning. Revisit if real
shared-memory support is added.

## D4. No runnable upstream reference for --quantMode / STARsolo on macOS

The vendored Mac binary hits upstream bug U01 (uninitialized
`transform.outQuant`) on every quant/solo run. A local rebuild of upstream with
U01 patched (clang++ `-arch x86_64`, libc++, OpenMP pragmas stubbed) builds but
reads zero input reads (cause not investigated; likely libc++ vs libstdc++
stream behavior). So solo/quant behavior is verified by reading the C++ source
and by hand-derived expected outputs in tests/fix_solo.rs. Revisit on Linux,
where the vendored static binary (built with libstdc++) can be patched/rebuilt
or `STAR_RS_ORIGINAL_STAR` can point at a working build.

## D5. `--soloCellFilter TopCells N` keeps N cells (upstream keeps N+1)

Upstream's off-by-one contradicts its own documentation ("only report top N
cells"); per the project goal of not replicating upstream bugs, star-rs keeps
N. Confirmed against the upstream binary with `--runMode soloCellFiltering`
(10 vs 11 cells for TopCells 10). See SOLO-U21. Revisit if exact upstream
parity on this option is required.

## D6. Open question for the maintainer: deterministic upstream logic quirks kept for parity

The project goal is not to replicate upstream bugs. Round 1 nevertheless kept
three deterministic, memory-safe upstream logic quirks in the aligner core
(CORE-D4: F9 last-anchor marking disabled by `WlastAnchor=-1`, F16
`lDel=nDel` in peOverlapSEtoPE, F17 `flagDirMap` comparison), because fixing
them changes which alignments STAR reports on valid input, and parity of
alignments with upstream is the main correctness check. Revisit: decide
whether to fix these (possibly behind an option) at the cost of SAM parity.

## Round 2 decisions

## Round 2 — output streaming / memory stream

### R2OUT-D1. Outputs stream to their files during mapping (a2-1, a6-2)
- Context: all outputs were kept in memory and written at the end, so memory grew with the read count.
- Choice: `OutputMode {files, stdout}` (in_out_streams.rs). In files mode `star_open_output_sinks` opens Aligned.out.sam / Aligned.out.bam / Aligned.sortedByCoord.out.bam / Aligned.toTranscriptome.out.bam / Chimeric.out.junction / Chimeric.out.sam / Unmapped.out.mate* when mapping starts (or stdout for the matching --outStd), like InOutStreams/Parameters init upstream. Each chunk flush writes to an `OutputSinksHandle`. `BgzfWriter` keeps the B2 block layout: the header gets its own block(s), then 0xff00-byte blocks, then EOF. A test checks it is byte-identical to `bgzf_compress_bam`. SJ.out.tab and ReadsPerGene.out.tab are written as soon as they are final.
- MEMORY mode (library `run_cli` with argv[0]=="STAR" and no file writes, P2) keeps the old in-memory result fields, so P2 is unchanged. In files mode the result fields for streamed outputs (sam contents, bgzf_bam, sorted output_bam, processed_bam_output, ...) are empty. Three tests in tests/cli.rs that asserted those in-memory fields during file-writing runs now check the files.
- Files are created at mapping start even when they end up empty. This matches upstream (for example, Aligned.out.sam exists with --outSAMmode None).
- Error exit codes: open failures use EXIT_CODE_FILE_OPEN, write failures use EXIT_CODE_FILE_WRITE, BrokenPipe on stdout gives exit 141 in the binary.
- Measured with `/usr/bin/time -l`, debug build, a6 genome. Format is before -> after peak RSS:
  - SAM: 20k reads 81->70 MB; 200k 240->136 MB; 600k 138 MB.
  - Unsorted BAM: 200k 209->146 MB; 600k 146 MB.
  - Sorted BAM: 200k 419->247 MB (upstream 245).
  - Memory is flat with read count for SAM and unsorted BAM.
- How to revisit: everything goes through `OutputSinks` in in_out_streams.rs.

### R2OUT-D2. Ordered multi-threaded writer design (not implemented)
- Mapping stays single-threaded (IO-D3). `OutputSinks` holds one `Mutex<Option<sink>>` per output, and every write is a whole chunk buffer. For an ordered multi-threaded writer, give each chunk a sequence number (iChunk). The writer then keeps a small reorder map seq -> buffers and writes buffers in sequence order when the next expected seq arrives. That gives the same output as single-threaded and the same layout as upstream's per-thread chunkOut buffers. Upstream itself does not order threads (it writes in mutex-acquisition order), so ordering by seq is stricter than upstream. The sorted-BAM bins already live per thread in `_STARtmp/BAMsort/<iThread>/` like upstream, and `bambinsortbycoordinate_load_files` reads all thread directories.

### R2OUT-D3. B3 revised: sorted-BAM bins on disk (a7-1)
- Context: B3 kept every bin in memory.
- Choice: in files mode each chunk's coordinate bins are appended to `_STARtmp/BAMsort/<thread>/<bin>` (plus `<bin>.BySJout` for unmapped-with-BySJout), as upstream does. After mapping, bins are loaded, sorted, compressed and written one at a time straight into the open BgzfWriter of Aligned.sortedByCoord.out.bam. Each bin file is deleted after it is read. Upstream processes bins in reverse order into b<i> files and then bam_cat. star-rs processes them in forward order (unmapped last) directly into the output, so the decompressed stream is identical (B2) and there is no extra copy. The --limitBAMsortRAM check and the error text are as before. "Max memory needed for sorting" and " ..... started sorting BAM" now go to Log.out, and the started line also goes to stdout (a7-6). Memory mode (P2, injected chunks) keeps in-memory bins. B4 is unchanged.
- SJ.out.tab is written before sorting, so it exists after a sort failure, like upstream (a7-7). Checked against the upstream binary.
- How to revisit: `BamSortBinSource` in bam_sort_by_coordinate.rs.

### R2OUT-D4. BySJout stage 1 held reads go to temp files
- Stage-1 held reads are appended at each chunk end to `_STARtmp/FilterBySJoutFiles.mate<i>.thread<t>` (chunkfstreamopen names). Stage 2 reads those files back through a BufReader (ReadAlignChunk_processChunks.cpp:245-251). The stage-2 stream is not re-clipped, because upstream does not clipChunk it either. Output matches the base binary on a run that holds 876 kB of reads per mate.

### R2OUT-D5. mapChunk on the shared Parameters (a4-3, a2-11)
- `readalignchunk_mapchunk*_mut` take `&mut Parameters`. The chunk loop and the BySJout stage-2 path call them on the run's single `p`, so there is no per-chunk `p.clone()`. The old `&Parameters` entry points still exist for the tests and clone once per call. SharedMapState semantics are kept: `shared_map_state_apply(p)` is still called per chunk.

### R2OUT-D6. Streaming inputAlignmentsFromBAM and bamRemoveDuplicates (a6-2, a7-2)
- The input BAM is inflated block by block (`BgzfBlockReader`), with the same validation messages. The mode check (wiggle / dedup / else "only works with ...") now runs before the BAM is read, as in Parameters.cpp:585-604. Three tests on malformed BAMs now pass `--bamRemoveDuplicatesType`, because without a mode upstream exits with the mode error before reading anything.
- Dedup uses `BamDedupStream`: records are held only until their group closes (chromosome change, or leftE > rightMax), then marked and written to Processed.out.bam. The upstream buffer limit is approximated: if the pending group bytes plus the next record exceed limitBAMsortRAM (16e9 when 0), star-rs gives the upstream "not enough memory for marking duplicates ... at least --limitBAMsortRAM <2*limit>" error. Upstream fails when one group fills its whole load buffer, so the boundary can differ by up to one record. The output equals the old whole-file implementation (checked on a 111k-record BAM and by a test).
- Pre-existing, not changed: on that BAM, 1884 of 111200 records differ from the macOS upstream binary in which pair of an identical group keeps the duplicate flag. This is a tie in funCompareCoordFlagCigarSeq resolved by the platform qsort (bamRemoveDuplicates.cpp:206-207). The base star-rs binary gives the same output as now.
- Deferred: the wiggle path (signalFromBAM) still collects its signal records in memory (O(n)).

### R2OUT-D7. Quant BAM: read annotation, compression, rB (a7-4, a7-5, a7-3)
- Aligned.toTranscriptome.out.bam records are built through `readalign_alignbam_transcriptomic` and get the read annotation (GX/GN/gx/gn/sF) like upstream alignBAM(..., readAnnot). They are compressed with --quantTranscriptomeBAMcompression (new field `quant_tr_sam_bam_compression`).
- rB with TranscriptomeSAM: upstream subtracts `genOut.chrStart[trOut.Chr]`, where Chr is a transcript index. That reads out of bounds when there are more transcripts than chromosomes (upstream bug R2OUT-U1), and star-rs panicked on it. star-rs uses chrStart 0 for transcriptomic records (the intended transcript coordinate) and wrapping arithmetic.

### R2OUT-D8. Other lows
- a2-12: the duplicated stats re-add after mapping was removed.
- Main-pass per-chunk Log.progress.out lines are emitted like the 1st pass (requested after the misc merge). The 60 s throttle of Stats::progressReport still applies, so short runs show none, like upstream.
- a7-9: docs B7 says star-rs "always marks the first projection as primary" (primary_pick_fraction 0.0, no rngMultOrder). That is out of date: read_align_output_alignments.rs:155-160 now draws `rng_mult_order.uniform_real_0_1()` whenever the quant BAM is requested, as upstream does. B7 should be rewritten by the docs owner.
- a7-8 (undetermined bins / binarySearch -1): deferred, not changed.
- Chimeric alignBAM annotation: not changed (deferred check).

## Round 2 — STARsolo stream

- R2SOLO-D1 (a4-1): pSolo is initialized before pClip, like Parameters.cpp (readNmates from solo). read_align.rs clip_mates guard now requires every clip vector to have >= readNmates entries (needed once clip vectors are sized by readNmates=1). Verified vs upstream binary (--soloFeatures SJ): CellRanger4, --clip3pNbases 5, 3-file layout with 2 clip values, --soloBarcodeMate 2: identical exit codes, Solo.out and SAM body.
- R2SOLO-D2 (a4-2): solo per-read records go to `_STARtmp/solo<Feature>_<iChunk>` (SoloRecordStream, buffered file, created lazily on first write as C++ opens it in the ctor; created even if empty is not replicated - only used files exist). redistributeReadsByCB writes `_STARtmp/solo<Feature>_redistr_<i>` likewise. Memory mode remains for in-process API use when no tmp dir is set (unit tests, iChunk<0). Files are removed with _STARtmp (--outTmpKeep None) like upstream.
- R2SOLO-D3 (a5-1..a5-3): solo outputs are written directly to disk at the C++ point of creation (with C++ ERROR_OUT ids for open failures). The legacy `files/symlinks/created_directories` fields of the result structs are kept for API compatibility but are always empty; cli.rs write loops are no-ops for solo. UniqueAndMult matrices are still assembled per matrix in a String as C++ does with ostringstream.
- R2SOLO-D4 (a5-8, ParametersSolo.cpp:277): Solo.out (dirname of outFileNames[0]) is created at parameter time with runDirPerm, single level, as C++; output subdirectories use createDirectory semantics with its Log.out line. A Parameters value of runDirPerm 0 (only in Default-constructed structs) is treated as 0700.
- R2SOLO-D5 (a2-4): the current read's barcode for Chimeric.out.junction is computed on a scratch SoloReadBarcode (stats not touched), so getCBandUMI in outputAlignments still updates statistics exactly once per read.
- R2SOLO-D6 (a5-7): SJ feature with no SJ list fails with the C++ message "SoloFeature_processRecords.cpp:30:processRecords: exiting because of *INPUT FILE* error: could not open input file <tmp>SJ.start_gap.tsv ..." exit 109 (binary-checked, message identical except prefix path).
- R2SOLO-D7 (a4-10): not applicable in star-rs: pass 1 sets soloType None, so getCBandUMI / CBtype strMap are never touched in pass 1. No change.
- R2SOLO-D8 (a4-9): shifts in the 1MM search are guarded (jj_max=0 when the shift >= 64, ii loop capped at 32) instead of a new parameter error, since C++ accepts these parameters (UB only at runtime).
- R2SOLO-D9 (a5-9): collapseUMIperCB sorts strided records through an index vector (stable, same order as before); per-CB records are moved instead of cloned.
- R2SOLO-D10 (a5-4): loadRawMatrix streams tokens (C++ istream >> semantics, comment lines skipped) into a Vec<[u32;3]>, capacity bounded by min(nTot, 2^24) so a huge header cannot force a huge allocation.

## Round 2 — load order, two-pass, logs stream

### Round 2 — r2misc stream

### R2M-D1 Transcriptome loaded after junction insertion and pass 1 (a6-1)
- Context: cli.rs loaded `<sjdbInsert.outDir>/geneInfo.tab` right after the genome, before sjdbInsertJunctions wrote it, so --quantMode/STARsolo with --sjdbGTFfile at mapping always exited 109 (or silently used stale tables from an earlier run).
- Choice: `cli::load_transcriptome_from_parameters` is called by `star_l58_main` after twopassRunPass1, like STAR.cpp:172-175. cli passes `None`; an injected transcriptome (tests) is still used as is. Pass 1 gets the injected one or none (C++ passes NULL).
- Revisit: if the output stream restructuring moves the main driver, keep this call after pass 1.

### R2M-D2 sjdbInsert.pass1 flag (a6-3)
- New field `Parameters::sjdb_insert_pass1` (C++ sjdbInsert.pass1). The pre-mapping insertion runs only for annotations given at mapping; --twopassMode Basic alone no longer re-inserts the genome's own junctions before pass 1. Log.out/stdout/Log.progress.out of a 2-pass run now match upstream line by line (except paths, version and the Mac-only "Sum of all" lines).
- direct.rs (not owned) still tests `sjdb_insert_yes`; it refuses two-pass, so the two are equal there.

### R2M-D3 No genome copy during junction insertion (a3-2)
- sjdbBuildIndex inserts into `map_gen.g` in place when given an empty buffer (sjdbInsertJunctions does so); a non-empty buffer still replaces the genome (unit tests). `SjdbBuildIndexResult::ind_array` removed (unused, ~2.4 GB for GENCODE); `gsj` is moved, not cloned.

### R2M-D4 Log.out / stdout / Log.progress.out fidelity (a6-4..a6-7, a3-4, a3-5)
- genomeLoad: verbatim "### <command>" line, the "~RE-DEFINED" lines (genomeParameters.txt scanned with scanAllLines at input level 3; an unknown key is now a fatal "unrecognized parameter name" error like upstream), asctime timestamps, OpenStream size lines, "Shared memory is not used ..." line. The "Sum of all Genome/SA/SAi bytes" lines are COMPILE_FOR_MAC only and are not written (Linux build behavior).
- "RAM after freeing genome index memory:" logged; double blank line after "RAM after mapping:" removed.
- genomeGenerate: Log.out is moved into --genomeDir like upstream (`Parameters::out_log_file_name`, C++ P.outLogFileName; on a later fatal error cli writes the error there); createDirectory line; FASTA chromosome list; "Writing N bytes into F ; empty space on disk = X bytes ... done" lines (statvfs via libc, one small unsafe block); SAindex/suffix-array/junction stdout lines; the too-large --genomeSAindexNbases warning with the full upstream text on stderr and Log.out.
- warningMessage-style warnings (GTF exon past chromosome end, invalid GTF exons, invalid sjdb file junctions, "Could not ls", Log.out move failure) go to stderr immediately and to Log.out via `error_warning::warning_message_stderr`.
- GTF "processing annotations"/"finished GTF processing" Log.out lines have the timestamp.
- Log.progress.out: final report uses the real time (no fabricated +60 s line); per-chunk progress uses the real time (read_align_chunk_map_chunk.rs, not owned, one line); pass-1 progress lines are written between "Started/Finished 1st pass mapping" like upstream. The main pass's per-chunk progress lines are still dropped (map_chunk results consumed in star.rs mapping loop, owned by outstream).
- "WARNING: --limitBAMsortRAM=0 ..." moved to the C++ position (after the sjdb insertion setup).
- inputAlignmentsFromBAM: no stdout header and no parameter-log lines after the C++ exit point (Parameters.cpp:582-606).
- Not done: "STAR compilation time"/"STAR git" lines (deliberately different); `ls -lL` listing of read files; the position of the "Input read files for mate" block (written when streams are opened in star.rs); "started sorting BAM"/"Max memory needed for sorting" (outstream).

### R2M-D5 Blank lines in read files (a2-5)
- See R2M-U2. Whitespace-only lines at the end of a file are skipped (also in the mate streams before the next FILE marker); a blank line followed by more reads in the same file is a fatal error (exit 104); a line starting with a space but with content is a fatal error. Revisit if users want blank lines inside a file to be skipped silently instead.

### R2M-D6 Sort tie order in GTF / sjdb processing (a3-7)
- Rust uses stable sorts where STAR uses qsort with comparators that look only at the first two words (GTF exon loci by (trID,start), junction loci by (start,end), sjdbPrepare). This equals glibc < 2.37 (merge sort, stable) builds; macOS qsort and glibc >= 2.37 (introsort) are not stable, so upstream itself is platform dependent for exact ties (same as U-B13 / B4). No code change.

### R2M-D7 SAM input header (a2-6, a2-7)
- `parameters_read_sam_header::parameters_read_input_sam_header` (moved from star.rs): no command and one file -> first file; several files without a command (C++ "cat   ") -> every file of mate 1, opened directly; --readFilesCommand -> `<sysShell> -c '<cmd>   "$1"' <shell> <file>` per file, stdout streamed until the first non-@ line, then the command is killed and reaped. No full decompression into memory.

### R2M-D8 Read files checked before the genome is loaded (a6-8)
- cli.rs stats (not opens: opening/closing a FIFO would discard data) every read file before genome loading, with the upstream messages/exit code; "Could not ls" warning on stderr and Log.out. Permission errors are still reported when the streams are opened. Like Parameters.cpp:827, the check runs only for --runMode alignReads without --genomeLoad Remove/LoadAndExit, and a one-line manifest checks the manifest's file (R2M-U3).

### R2M-D9 Other
- a3-3: --genomeType other than Full fails fast at genomeGenerate (R2M-U1).
- a3-6: invalid --sjdbFileChrStartEnd junctions skipped (R2M-U5); sjdbPrepare strand shift uses wrapping_add.
- a2-8: a manifest line with an empty read-group column (two tabs) is accepted like upstream ("@RG ID:"); manifest lines are split on '\n' only (C++ getline keeps '\r').
- a6-9: missing --readFilesManifest -> upstream ifstrOpen text, exit 109; BySJout+PairedKeepInputOrder check moved to the C++ position with the upstream SOLUTION text; pass-1 SJ.out.tab write errors -> ofstrOpen text, exit 109.
- a1-2: the "not enough space allocated for transcript" warning is written via a new `ReadAlign::log_main` buffer drained by mapChunk (read_align.rs and read_align_chunk_map_chunk.rs not owned, one line each). a1-3: the per-window transcript Vec is kept when a window yields no transcript.
- genomeGenerate: the limitGenomeGenerateRAM error no longer prints the exitWithError trailer twice.
- genome_genome_generate.rs suffix comparison: unsafe `read_unaligned`/`ptr.add` replaced by checked slice reads.

## Round 3 — multithreaded mapping

### R3THR-D1. Static round-robin schedule (a2-2; replaces IO-D3)
- Context: `--runThreadN N` only built N ReadAlignChunks; one thread mapped everything. Upstream threads take chunks under mutexInRead, so which thread maps which chunk depends on timing.
- Choice: the calling thread is the reader (`ChunkReader`, read_align_chunk_process_chunks.rs). It reads chunk `seq` and sends it to thread `(seq - base) % N` over a `sync_channel(1)`. Input buffers are recycled through an mpsc channel, so each thread holds at most 2 chunks (bounded queue). Thread t owns ReadAlignChunk t, which has its own RNG seeded `runRNGseed*(t+1)` (CORE-D1), its own transcriptome copy (chunkTr) and its own BAM sort bin directory `_STARtmp/BAMsort/<t>/`. Each thread gets exactly one empty final chunk, as upstream does. Workers use `std::thread::scope` with no `unsafe`. Mapping functions now take `&Parameters`, so all threads share one Parameters (see D7).
- N=1: reading and mapping run in a loop on one thread, so the output is byte-identical to the previous release (checked by cmp.py against a build of main on SE SAM, PE BAM unsorted+sorted+quant+unmapped, chimeric, BySJout, 2-pass, PairedKeepInputOrder, Random, solo x4, wiggle).
- Worker stack: 256 MiB reserved (`MAP_THREAD_STACK_BYTES`). stitchWindowAligns recurses deeply, and debug builds overflow the 2 MiB default. N=1 also runs on such a thread, because library callers (tests) may have small stacks.
- How to revisit: `map_threads_run` in map_threads_spawn.rs. Dynamic scheduling would only need a work queue in place of `% N`. Determinism would still hold for everything except Random multimapper order, but the RNG stream per thread would then depend on timing.

### R3THR-D2. Ordered committer: outputs in input chunk order
- Context: upstream writes each thread's chunk buffers in mutex-acquisition order, so output record order is nondeterministic with N>1.
- Choice: `MapOutputCommitter` holds a reorder window (BTreeMap seq -> staged buffers). When a chunk is the next expected seq and nothing is staged, it writes straight to the sinks with no copy. Otherwise its SAM, unsorted BAM and quant BAM are staged until the earlier chunks commit. The window is bounded because a thread blocks on its own channel and the reader stalls, so at most about 2N chunks are in flight. Per-chunk stats are added and `Log.progress.out` lines are written in chunk order at commit time. Per-chunk Log.out lines are appended in chunk order too.
- Chunking is the same as upstream (chunk size from --limitIObufferSize), so a small input that fits in one chunk is mapped by one thread, as upstream does.
- Effect: for every N, Aligned.out.sam/bam, toTranscriptome, SJ.out.tab, Log.final.out counts, ReadsPerGene, sorted BAM, Solo outputs and signal files are byte-identical to N=1. Random multimapper order is not, because it uses the per-thread RNG. This is stricter than upstream.
- Every chunk now flushes its SAM buffer at chunk end when the committer is active, so a chunk's records are never carried into the thread's next chunk.
- PairedKeepInputOrder: upstream writes per-chunk files and concatenates them in chunk order (N>1). The committer already gives chunk order, so the per-chunk files and chunkFilesCat are gone, for N=1 too, and the output is identical.
- How to revisit: `MapOutputCommitter::{write_or_stage, commit}`.

### R3THR-D3. Chimeric and Unmapped outputs: per-thread files, joined in thread order (upstream-like)
- Thread 0 writes Chimeric.out.junction / Chimeric.out.sam / Unmapped.out.mate* straight to the outputs. Threads t>=1 append to `_STARtmp/*.thread<t>` (chunkFstreamOpen names). After mapping, those files are appended in thread order and then removed (upstream: chunkFstreamCat as each thread completes, in completion order). So the record multiset matches N=1 and the file content is deterministic for a given N, but the line order differs from N=1. Tests compare these as sorted records.
- Why: this avoids staging large chimeric/unmapped buffers in the committer and matches the upstream file layout. Changing it would only need extra `OrderedStream` kinds.

### R3THR-D4. BySJout stage 2 per thread
- Stage 1 runs on all threads. Thread t holds its own reads in `_STARtmp/FilterBySJoutFiles.mate<i>.thread<t>`. Stage 2 runs on all threads at once, with thread t's held reads as chunk `next_seq + t`, committed in thread order (upstream: each thread re-maps its own file and writes in mutex order). SAM/BAM record order therefore differs from N=1 for the stage-2 reads only. It is deterministic for a given N, and the multiset, SJ.out.tab and stats are identical. The sorted BAM is identical.

### R3THR-D5. Run-wide decisions made by the first chunk in input order (`chunk_turn_wait`)
- Context: three things upstream decides in "whichever thread gets there first" order:
  - the BAM sorting bin boundaries (the first thread whose chunk fills its coord buffer, ReadAlignChunk_processChunks / BAMoutput::coordBins);
  - the solo UMI length for CB_UMI_Complex with undefined umiL;
  - the index of a new CB string with --soloCBtype String.
- Choice: `ChunkClock` is a logical clock. A thread-local `CHUNK_TURN` holds (clock, thread, seq). `chunk_turn_wait()` blocks until every chunk with a smaller seq has finished or reached its own wait point (threads advance when they move to their next chunk, and set MAX when done, including on error, via `ClockDoneGuard`). The decision is then rechecked under the lock. For umiL and CB strings the result is the one the N=1 run makes, so they do not depend on N. The sort bins are decided by the first chunk, in input order, whose thread's coordinate buffer is full. Because each thread's buffer holds only that thread's chunks, the bin loci (Log.out "BAM sorting: X mapped reads") are deterministic for a given N but differ between N values. The sorted BAM itself is identical for every N, since bins only partition the sort.
- Cost: with --soloCBtype String, a chunk that meets a new CB string waits for the earlier chunks. When new strings keep appearing this serializes mapping. Each bin decision happens once.
- Per-run mutable state moved off Parameters: the bins live in `BAMoutput.bin_start` (shared value in SharedMapState), the bin log is in `BAMoutput.log`, the solo umiL is cached in SoloReadBarcode / SoloSharedState, and `i_read_all` / `read_files_index` are owned by the reader and written back to `p` after mapping.

### R3THR-D6. Quantification merge
- Each thread counts into its own transcriptome copy. After mapping, `quants` are summed into the main transcriptome (STAR.cpp:258-263, sum into RAchunk[0]). This is now always done when GeneCounts is on (it used to be skipped for N=1). ReadsPerGene is identical for any N.

### R3THR-D7. `&Parameters` during mapping
- `readalignchunk_mapchunk*`, `read_align_one_read`, `output_alignments`, `getCBandUMI` and the BAM coord functions take `&Parameters`. The per-chunk `shared_map_state_apply(p)` copy into `p` is gone (the state is read from SharedMapState where it is needed). The old `mapthreadsspawn_l6` entry and the legacy process-chunks entry stay for the existing tests.

### R3THR-D8. 2-pass first pass is multi-threaded
- `twopass_run_pass1` maps with the same committer and threads (default sinks, no per-thread files). Pass-1 SJ.out.tab and stats are identical to N=1, and so is the final output.

### R3THR-D9. Wiggle output computed from the sorted BAM, streamed (a2 deferred item)
- Context: signal records were collected in memory during mapping, in mapping order, and fed to signalFromBAM. signalFromBAM starts a new chromosome block whenever the chromosome changes, so on unsorted input the bedGraph got repeated chromosome blocks and overlapping intervals. The base binary produced 203 overlapping intervals on the PE test. The memory also grew with the read count.
- Choice: as upstream (STAR.cpp:275-282), after sorting, signalFromBAM reads Aligned.sortedByCoord.out.bam back, twice with --outWigNorm RPM (once for the norm counts), and streams. Memory is one chromosome's signal array, and the signal files are written as they are produced. inputAlignmentsFromBAM wiggle mode streams the input BAM the same way and no longer holds its records. Library memory mode reads the in-memory sorted BAM. bedGraph output now matches the upstream binary byte for byte on the PE test, where before it did not.
- `--outStd BAM_SortedByCoordinate` together with `--outWigType`: upstream would read "-" (stdin). star-rs exits 102 before mapping with a PARAMETERS error.

### R3THR-D10. a4-5: CB whitelist open errors
- cli.rs pre-reads whitelist files without failing (and reads non-UTF-8 files lossily). A whitelist that cannot be opened is reported by ParametersSolo initialize with the ifstrOpen text: "ParametersSolo.cpp:310:initialize: exiting because of *INPUT FILE* error: could not open input file X\nSolution: ...\n          SOLUTION: check the path and permissions of the CB whitelist file: X", exit 109, or :375 for CB_UMI_Complex. Earlier solo checks run first. stderr matches upstream. Remaining difference: upstream's Log.out has the "ParametersSolo: --soloCellFilterType ..." line before the error, and star-rs drops the solo init log on error.
- The dead STARsolo / soloCellFiltering write loops in cli.rs are removed (solo writes to disk itself). The `files`/`symlinks`/`created_directories` fields are kept in the solo result structs (solo-owned files).

### R3THR-D11. Existing tests changed
- tests/cli.rs:
  - `star_main_align_reads_concatenates_paired_keep_input_order_chunks` was removed. It tested concatenating pre-existing `_STARtmp/Aligned.out.sam.chunk<i>` files, a mechanism replaced by the ordered committer (D2).
  - The PairedKeepInputOrder CLI test now expects one result per thread and no chunk files.
  - The BySJout CLI test expects stage-2 results merged into the thread's result.
- tests/misc_leaf.rs: the complex-barcode test checks `SoloReadBarcode.umi_l`, not `p.p_solo.umi_l`, because Parameters is read-only during mapping.
- tests/bam_functions.rs: the sort bins and the bin log are checked on `BAMoutput.bin_start` / `BAMoutput.log`.

### Timing (debug build, 100k PE 2x100 reads, 400 kb genome, --limitIObufferSize 4000000 50000000, BAM Unsorted+Sorted, GeneCounts; machine load avg 10-38 from other jobs)
- main (base): 355.9 s wall, 318 s user. N=1: 333.4 s wall, 332.6 s user (output identical to base). N=2: 174.3 s wall (1.9x). N=4: 101.9 s wall, 393 s user (3.3x).
- With the default --limitIObufferSize, an input of only one or two chunks gets no speedup, the same as upstream: it is one chunk per thread.

## Round 3 — performance / memory / logs stream

### R3PERF-D1. Parallel sorted-BAM bin sort and BGZF compression (a7-1)
- Context: upstream sorts the coordinate bins with `omp parallel for schedule(dynamic,1)` on `outBAMsortingThreadNactual` threads. A bin waits until `totalMem+binS+24*binN < limitBAMsortRAM` (bamSortByCoordinate.cpp:47-75). star-rs sorted them one by one.
- Choice:
  - `bamsortbycoordinate_to_sink` (bam_sort_by_coordinate.rs) takes the mapped bins in batches of up to `outBAMsortingThreadNactual` consecutive non-empty bins, as long as the batch's total `binS+24*binN` stays below `limitBAMsortRAM`.
  - Each bin in a batch is loaded and sorted on its own scoped thread (`bambinsortbycoordinate_sort_index`), then written in bin order (`bambinsortbycoordinate_write_sorted`). The unmapped bin is merged last, as before.
  - A single bin at or above the limit is still the upstream "not enough memory for BAM sorting" error (exit 102).
  - The output BGZF writer gets `with_threads(outBAMsortingThreadNactual)`. Full 0xff00-byte blocks are queued, 4 per thread, and deflated in parallel. Block boundaries and contents do not depend on the thread count, so the bytes are identical to the 1-thread writer.
- STAR-DEVIATION: a static batch of consecutive bins instead of upstream's dynamic schedule with a shared memory counter. Both keep the bins being sorted below limitBAMsortRAM. The output is identical; only the time-overlap pattern differs.
- Tests: tests/fix_r3perf.rs `parallel_bgzf_writer_gives_the_same_bytes_as_one_thread`, `sorted_bam_is_identical_for_any_sorting_thread_count`.
- How to revisit: the batch loop in `bamsortbycoordinate_to_sink`. A work queue could replace it, but memory would then need a shared counter.

### R3PERF-D2. In-place sjdb SA merge in one pre-sized buffer (a3-1, a3-3)
- Context: sjdbBuildIndex built the merged SA in a second PackedArray (`SAinsert`), which held old and new SA together. Peak memory on a 20 Mb genome with a GTF was 661 MB, against 484 MB for upstream.
- Choice:
  - genomeGenerate packs the SA into a Vec reserved with `try_reserve_exact(max(sa_insert.length_byte, sa_packed.length_byte))`. A failed reservation is EXIT_CODE_MEMORY_ALLOCATION.
  - At mapping (genome load) the SA file is read with `read_file_with_reserve`, which reserves room for the largest insert (passes*2*limitSjdbInsertNsj*sjdbLength*(GstrandBit+1)/8 + 16 bytes).
  - sjdb_build_index.rs merges back to front, in place: definebits for the new nSA, resize within capacity, write the trailing new entries, then for each old index (descending) write the old entry and then that index's new entries in reverse. `writePacked` only changes the target entry's bits, and a write position is never below an unread old entry, so the merge is safe. The function checks word length and lengths first, and it is an error if not every insert was placed (isj or isa2 non-zero at the end).
  - The genomeGenerate SA chunk sort uses `sort_unstable_by` (a3-3). Keys are distinct suffix positions, so the order is the same.
- Measured (`/usr/bin/time -l`, peak memory footprint, 20 Mb genome, --genomeSAindexNbases 11): with GTF 488 MB (upstream 484, before 661); without GTF 397 MB (upstream 473, before 585). Genome, SA, SAindex, sjdbInfo, sjdbList, exonGeTrInfo, geneInfo, transcriptInfo and chrStart are byte-identical to upstream's.

### R3PERF-D3. BySJout stage 2 and the committer: spill files and early hand-over (a2-1)
- Context: with N>1, a chunk that is not next in order was staged in memory until the earlier chunks committed. BySJout stage 2 re-maps all held reads of a thread as one chunk, so staged output could reach the size of the whole stage-2 output.
- Choice:
  - `MapOutputCommitter::with_spill_dir(Some(outFileTmp))` (only for file output and real runs). When a waiting chunk's staged bytes for one stream go above `COMMIT_SPILL_BYTES` (16 MiB), they are appended to `{tmp}/commitSpill.{seq}.{stream}` outside the lock.
  - At commit, and when the chunk becomes next, the spill file is copied to the sink in 1 MiB pieces and removed, then the staged bytes, then the new bytes. The order is the same as without spilling.
  - In the read loop (read_align_chunk_map_chunk.rs), unmapped and chimeric text is flushed every 8 MiB (`STREAM_FLUSH_BYTES`). With the committer, unsorted and quant BAM bytes are handed to `write_or_stage` whenever there are any, instead of at chunk end.
- Effect: output is identical (test `bysjout_with_threads_gives_the_same_output_as_before`, `committer_spills_waiting_chunks_and_keeps_chunk_order`). Memory for a waiting chunk is bounded by the spill threshold per stream.

### R3PERF-D4. GTF read as bytes, streamed; upstream check order (a3-2, a6-2, a3-4)
- `gtf_load` (gtf.rs) reads `--sjdbGTFfile` line by line with `read_until('\n')` from `open_bufread_auto_gzip`, strips '\r' as before, and converts each line lossily. A Latin-1 byte is no longer an open error. Two passes, as upstream (count, then load).
- genomeGenerate no longer reads the GTF before the FASTA scan. The FASTA error comes first, and a GTF error is written after the Log.out move into --genomeDir, as upstream.
- An open or read error is still "FATAL error, could not open file pGe.sjdbGTFfile=..." (exit 104).
- The genome FASTA files are streamed line by line too (genome_scan_fasta_files.rs, 1 MiB BufReader). getline semantics are kept: blank lines, '\r' as a control character, a last line without '\n'.

### R3PERF-D5. Logs kept on fatal errors (a3-5, a7-3, a2-4, a6-6 partly)
- `star_main_into` fills a caller-owned StarMainResult, so its log_main / log_stdout survive an Err. `run_cli_binary` writes the partial Log.out, the stdout timeline (with the "started STAR run" / "loading genome" header) and Log.progress.out before the fatal-error text.
- The committer's Log.out and Log.progress.out text is moved into the result when mapping fails. The BAM sort log is moved before the sort result is checked.
- An empty Log.progress.out is created for alignReads right after parameter parsing, as upstream.
- genomeGenerate logs are pushed into the result before its error is returned.
- Not done: a parameter-file error (an unknown name in --parametersFiles) still loses the Log.out header, because the parameter files are scanned before the logged parameter phase (cli.rs / parameters.rs). Deferred.

### R3PERF-D6. Exit codes and texts (a2-3, a6-4, a3-6, a6-5)
- A malformed read-ID line: `ReadAlignChunk_processChunks.cpp:204:processChunks EXITING because of FATAL ERROR in input reads: unknown file format: the read ID should start with @ or > ` with exit 104. The line is printed as C++ prints it (word1, a space, then the rest of the line with its leading separator, so two spaces).
- genomeParameters.txt is read first, lossily, with the genomeLoad error text (a3-6).
- `--genomeDir` naming an existing file in genomeGenerate: no extra `create_dir_all`. createDirectory logs, the Log.out move warning is printed, and the first output file fails with ofstrOpen's error and exit 109 (`Genome_genomeGenerate.cpp:419:writeChrInfo`, or `GTF_transcriptGeneSJ.cpp:47:transcriptGeneSJ` with a GTF). stderr matches upstream.
- The ofstrOpen SOLUTION text no longer quotes "ulimit -n". C++ `""ulimit -n""` is string-literal concatenation, so there are no quotes.
- bamRemoveDuplicates with a missing --inputBAMfile: the upstream text with "SOLUTION: check that file   X   exists ...", with no separator before SOLUTION, as upstream. The "reading from BAM, remove duplicates" lines come before the open.
- The --readFilesManifest file is read as bytes and converted lossily.
- STAR-DEVIATION: `--readFilesType SAM SE` with a non-SAM line keeps the clearer "wrong SAM line format for read # N" text, now with exit 104. Upstream reads the fields with `>>` across line ends and fails later with "short read sequence line" (104).

### R3PERF-D7. Exon-gene tables shared between per-thread transcriptomes (a7-4)
- `Transcriptome::ex_g` and `gene_full` are `Shared<T>` (an Arc with copy-on-write `DerefMut`). The per-thread clone shares them, as the C++ copy constructor shares pointers. Writes (only at load, or in tests) copy first, so clones stay independent. Quantification counters are still per thread.
- The remaining per-thread copy is the transcript tables used by quantAlign. Sharing those needs signature changes in read_align_output_alignments.rs and read_align_one_read.rs, which is not done.

### R3PERF-D8. Smaller items
- a7-5: the per-record `SignalFromBamRecord`s built in alignBAM, plus the `ReadAlignChunk.signal_records` field, were never read. They are removed. Signal output is streamed from the sorted BAM (R3THR-D9).
- a7-6: coordBins with an empty bin 0 and undetermined shared bins keeps `n_bins = 1`. The records stay in bin 0, and the next coordBins call decides the bins. coordFlush writes every bin, including the unmapped one.
- a5-2: Transcript3p EM iteration lines are collected and put into the stdout timeline right before " ..... finished Solo counting", where upstream's cout prints them.
- a5-3: Solo Log.out timestamps and memory lines are taken when each line is written. An empty time argument means "now" (`time_month_day_time_or_now`, `linux_proc_memory_or_now`).
- a5-4: "Finished on" in Log.final.out uses the time at the end of the run.
- a6-3: genomeGenerate without annotations keeps sjdbLength 201 (no reset to 0).
- tests/fix_r2misc.rs flake: `strip_time` also drops the speed field of progress lines. Speed M/hr depends on whether the run crossed a second boundary.

### R3THR-D2 corrected text (a7-2, a3-7, a1-2)
Replace the "Effect" item of R3THR-D2 with:
- Effect: for every N, Aligned.out.sam/bam, SJ.out.tab, Log.final.out counts, ReadsPerGene, sorted BAM, Solo outputs and signal files are byte-identical to N=1. There are three exceptions, all as in upstream:
  1. Random multimapper order (`--outMultimapperOrder Random`) uses the per-thread RNG.
  2. Aligned.toTranscriptome.out.bam differs across N only in the 0x100 primary flag of reads with more than one transcriptomic alignment. ReadAlign_quantTranscriptome.cpp:69 picks the primary with the per-thread rngMultOrder (seeded runRNGseed*(t+1)). With the flag masked, the files are identical. Making this N-invariant would need per-chunk seeding, which would break N=1 parity with upstream.
  3. When `--alignWindowsPerReadNmax` is reached, window state leaks across reads (upstream bug R3PERF-U1). Output then depends on which earlier reads the same thread mapped, so on N and chunking. star-rs matches upstream for the same chunk-to-thread assignment.
- This is still stricter than upstream: deterministic for a given N, and equal to upstream at N=1.

## Round 3 — STARsolo CB strings and whitelist memory stream

### R3SOLO-D1. --soloCBtype String: provisional indices, renumbered to first-seen input order (a4-1, a4-2; replaces the CB-string part of R3THR-D5)
- Context: R3THR-D5 made a chunk that met a new CB string wait (`chunk_turn_wait`) until all earlier chunks were mapped, so with new strings in every chunk mapping was near-serial (audit: 1.69 s -> 1.58 s for N=1 -> 3). C++ only takes strMtx around the map insert (and its indices then depend on thread timing).
- Choice: `SoloSharedState::cb_string_index(cb, position)` assigns the next provisional index under the mutex at once (no waiting) and keeps, per string, the minimum input position `solo_cb_string_position(stage, iRead)` = (BySJout stage 2 flag << 63) | iRead of all reads that looked it up. `SoloReadBarcode.i_read_all` carries the read's iRead (set in read_align_one_read.rs before the chimeric scratch barcode and in read_align_output_alignments.rs before getCBandUMI; the scratch copies it). `parameterssolo_sync_shared_state` sorts the strings by position, giving the order in which one thread meets them (stage 1 reads in input order, then the BySJout stage-2 reads in input order), sets `cb_type_str_map` to the final indices and `cb_type_str_perm` (provisional -> final). The permutation is applied where the type-2 CB index is read back: sumThreads re-keys `cbReadCountMap` (whitelist cb_wl / cb_wl_str / barcodes.tsv then follow), inputRecords maps the record's cb before the binary search into cb_wl (readInfo, hence BAM CB tags, follow). `chunk_turn_wait` remains only for umiL and the BAM sort bins.
- Result: Solo.out (also BySJout: a4-2 fixed), SJ, sorted BAM CB/UB tags identical to `--runThreadN 1` for N=1..4 and identical to the previous N=1 output (checked: SJ+BySJout, Gene/GeneFull/SJ/Velocyto + CB/UB sorted BAM + CellReadStats, BySJout+Gene+BAM, 2-pass, chimeric multimap junctions with CB/UMI columns + BySJout).
- Timing (debug, audit3/a4/d2 setup: 60k SAM reads, ~74 chunks, SJ feature, whitelist None): String N=1 2.02 s, N=3 before 1.73 s, after 0.74 s (2.7x; Sequence CB: 1.80 -> 0.73 s).
- Revisit: `parameterssolo_sync_shared_state`, `ParametersSolo::cb_type_final_index`. A new consumer of type-2 CB indices from solo records must apply `cb_type_final_index`.

### R3SOLO-D2. One copy of the CB whitelist (a5-1, a4-3)
- star.rs no longer keeps `result.parameters = p.clone()` for the whole run (filled by move on every return). cli.rs drops the whitelist file text after Parameters init. The run's Solo is built by `solo_l5_solo_solo_moving_whitelist`, which moves cb_wl / cb_wl_str / cb_v from p.p_solo into Solo.p_solo; processAndOutput moves them into its working ParametersSolo (Solo.p_solo keeps a whitelist-free copy, `ParametersSolo::clone_without_whitelist`) and back into p.p_solo at the end. The BAM CB/UB tag table takes cb_wl_str by move, so after counting p.p_solo.cb_wl_str is empty when CB/UB sorted-BAM tags are requested (nothing reads it there afterwards). Parameter-time clones of the whole ParametersSolo/Parameters (umiDedup / multiMappers init, pClip init in parameters.rs) are replaced by take-and-restore of the initialized field.
- Measured (debug, 1000 reads, N=3, 1M-entry whitelist vs 300-entry, peak RSS): SJ: before +325 MB, after +148 MB, upstream +122 MB. Gene+SJ+CB/UB sorted BAM: before +378 MB, after +163 MB (upstream cannot run Gene on macOS). Outputs unchanged (Solo.out and BAM records compared).
- Remaining: two_pass_run_pass1.rs clones the full Parameters into p1 and result.pass1_parameters (two whitelist copies in 2-pass runs; not my file). cb_wl_str is still Vec<String> (~56 B per 16-base barcode); a contiguous fixed-width buffer would go below C++.

### R3SOLO-D3. _STARtmp/SJ.start_gap.tsv (a4-4)
- star.rs writes `<outFileTmp>SJ.start_gap.tsv` right after SJ.out.tab (outputSJ.cpp:128), so `--outTmpKeep All` leaves it as upstream does (binary-checked: identical content). Write errors are ignored like the unchecked C++ ofstream. Solo still gets the rows in memory.

### R3SOLO-D4. statsOutput streamed (a5-5)
- Summary.csv, UMIperCellSorted.txt and CellReads.stats are written line by line through SoloOutFile (C++ order and ERROR_OUT ids). The in-memory `solofeature_statsoutput_l6_solofeature_statsoutput` (returns `SoloStatsOutput.files`) remains for library callers/tests and shares the code through a sink trait.

### R3SOLO-D5. Transcript3p zero guards kept (a5-6)
- Context: SoloFeature_quantTranscript.cpp:239 divides by denom1 and :287 by norm1 unconditionally; when they are 0 the result is NaN, which spreads through the cluster, and the NaN cluster is dropped from matrix.mtx (NaN > 0 is false).
- Choice: keep star-rs's guards (skip the EM update term when denom1 == 0, skip renormalisation when norm == 0), giving finite values. Reachable only when every transcript of a multi-transcript UMI has thOld == 0, or all transcripts of a cluster have factor/likelihood 0; not constructible with real data per audit a5. NaN cases from -inf log-probabilities already match C++.
- Revisit: drop the two `!= 0.0` guards in solo_feature_quant_transcript.rs for strict parity.

Note: R3SOLO-D1 supersedes the CB-string part of R3THR-D5, and the R3PERF decisions contain the corrected R3THR-D2 text (transcriptome BAM 0x100 flag and the alignWindowsPerReadNmax exception).

## Round 4 — core / BAM / genome stream

### R4CORE-D1. chimericDetectionOld: trMult identity by trAll origin (a1-1)
- Context: C++ compares the pointer `trChim1` with `trMult[0]` / `trMult[1]` (pointers into trAll) when nTr==2 > chimMainSegmentMultNmax. star-rs compared full Transcript copies against `read_align.tr_mult`, which the main path never fills, so every such chimera was dropped with --chimMainSegmentMultNmax 0/1.
- Choice: multMapSelect (`readalign_multmapselect_inner`) now records the (iW, iTr) origin of each trMult entry (`ReadAlign::tr_mult_origin`, swapped along with trMult), and chimericDetectionOld keeps (iW, iTr) of trChim1 and compares the indices. This is exactly the C++ pointer identity.
- Verified: 7 harness seeds x SE/PE x chimMainSegmentMultNmax 0/1 (Junctions SeparateSAMold), plus chimJSx / chimMS1wb (WithinBAM HardClip) / peOverlap+WithinBAM with nmax 1 on 6 seeds: Chimeric.out.junction/sam, Aligned.out.sam/bam, SJ.out.tab, Log.final.out identical to upstream N=1 and N-invariant (N=3).
- Revisit: if trBest identity (`*first == tr_best`, value equality) ever matters, the same origin indices could replace it.

### R4CORE-D2. BGZF EOF marker is the constant 28-byte block (a7-1)
- htslib bgzf_close deflates the empty block at the default level, so the marker never depends on --outBAMcompression / --quantTranscriptomeBAMcompression. star-rs now writes `bam_functions::BGZF_EOF` in both BgzfWriter::finish and bgzf_compress_bam.

### R4CORE-D3. Annotation / chr / sjdb tables read as bytes at mapping (a3-3)
- geneInfo.tab, transcriptInfo.tab, exonInfo.tab, exonGeTrInfo.tab, chrName/chrLength/chrStart.txt, sjdbInfo.txt, sjdbList.out.tab, the pass-1 SJ file, extraReferences.txt and --outSAMheaderCommentFile are read as bytes and converted lossily (`io_utils::read_to_string_lossy`, `read_to_string_auto_gzip` is now lossy too). Same revisit note as CORE-D9: non-UTF-8 names become U+FFFD in outputs (upstream writes the raw bytes).

### R4CORE-D4. sjdbBuildIndex: one preallocated indArray, unstable sort (a3-2)
- The SA search fills disjoint slices (nIndicesSJ1 per junction position) of one preallocated array (C++ indArray), skipped positions are marked and the array is compacted in place (order kept), then `sort_unstable_by`.
- Why identical: funCompareUintAndSuffixes orders by (SA index, suffix up to the spacer, position); positions are distinct, so it is a total order without ties and the sorted permutation is unique. Self comparison is mapped to Equal (C++ returns -1).
- Verified: audit4/a3 harness seeds 201-236 (genomeGenerate with/without GTF incl. chunked/limit runs; mapping with GTF insertion, sjdb files, 2-pass, Save All; N=1 and N=3): SA/SAindex/Genome/sjdb*/SAM/SJ identical to upstream; only the known Latin-1 (CORE-D9), R2M-U6 (sjdbPrepare qsort ties, seed 201 m201c) and error-path Aligned.out.sam differences.

### R4CORE-D5. GTF lines keep '\r' (a3-1)
- gtf_for_each_line splits on '\n' only, as getline; '\r' is whitespace for field parsing and stays in the echoed warning lines (stderr/Log.out). An unquoted last attribute value without ';' now keeps a trailing '\r' like upstream. Supersedes the "strips '\r'" sentence of R3PERF-D4. The GTF at the mapping step is now streamed from the file too (no whole-file read).

### R4CORE-D6. Transcript tables shared via Arc (a7-2)
- ge_id/ge_name/ge_biotype/tr_id/tr_s/tr_e/tr_e_max/tr_ex_n/tr_ex_i/tr_str/tr_gene/tr_len/ex_se/ex_len_cum are `Shared<Vec<..>>` (copy on write), like ex_g/gene_full (R3PERF-D7). Per-thread transcriptome copies no longer duplicate them. Struct-literal construction needs `.into()` (tests updated).

### R4CORE-D7. Logs kept on more fatal-error points (a2-1, a6-1, a3-4)
- `twopassrunpass1_into`, `sjdbinsertjunctions_into`, `genome_genomeload_into`, `load_genome_from_parameters_into` and `mapthreadsspawn_into` fill a caller-visible result as they go (star_main_into pattern); star.rs / cli.rs push the partial stdout / Log.out / Log.progress.out on error. The GTF loader at the mapping step writes into the sjdb result directly.
- The ReadAlignChunk "Opening the file: ..._STARtmp//<stream>.thread<N> ... ok" lines (chunkFstreamOpen) were never written to Log.out, also on success; they are now emitted right after chunk creation (pass 1 and main pass), before "Created thread # N", as upstream.
- Not done: the empty Aligned.out.sam that upstream leaves when it fails before mapping (pass 1, genome load, junction insertion) - cosmetic, star-rs opens its outputs after pass 1. "Thread #0 end of input stream" when the error is raised by the same read call (x30/x64) is still lost (it lives in the reader's per-chunk log).

### R4CORE-D8. 2-pass pass 1 parameters without the CB whitelist (a4-6)
- `p1` is cloned with the whitelist taken out of `p.p_solo` (and restored), and moved into `result.pass1_parameters` at the end instead of a second full clone.

### R4CORE-D9. DirectStarRun tmp dir (a6-3)
- DirectStarRun::new applies the P3 rules via `sysremovedir_prepare_tmp_dir` (default dir cleared and re-created; existing user --outTmpDir refused, exit-code 102 error). The parent of the default tmp dir (the output prefix directory) is still created for library callers. A guard removes the created dir when the run (or DirectStarContext) is finished or dropped.
- `parameters` are moved into the result in finish() (no clone in new); junction insertion uses `genome_sjdb_insert_snapshot` instead of a full genome clone.

## Round 4 — STARsolo stream

### R4SOLO-D1. No-whitelist CB lists: BAM tags use the samAttrFeature's list, Velocyto uses Gene's (a4-1, R4SOLO-U1)
- Context: without a whitelist C++ redefines the global CB list in every feature's sumThreads; the BAM CB tags and Velocyto then pair CB indices of one feature with another feature's list (upstream bug R4SOLO-U1).
- Choice (solo.rs `solo_l48_solo_processandoutput`, solo_feature_sum_threads.rs):
  - The feature whose list p_solo holds after the loop is Gene when Velocyto is requested (see below), else the last processed feature. If the samAttrFeature is not that feature, its `cb_wl_str` is cloned when it finishes and the BAM tag table takes that copy; otherwise the list is moved as before (no extra copy in the common cases `Gene`, `Gene SJ`, `Gene GeneFull`, `Gene Velocyto`).
  - Velocyto's sumThreads does not redefine cb_wl / cb_wl_str / readBarSum.cbReadCountExact: it keeps Gene's list (as with a whitelist, where all features share one list) and adds Velocyto's cbReadCountMap counts at Gene's CB indices (binary search in cb_wl). Velocyto CBs absent from Gene's list are dropped: their reads have readInfo.cb = -1 and were never counted anyway; nReadsMapped (only an allocation hint for Velocyto) then counts only reads of Gene CBs. If VelocytoSimple sits between Gene and Velocyto, Gene's cb_wl / cb_wl_str are cloned when Gene finishes and put back before Velocyto.
- Result: Velocyto/raw/barcodes.tsv = Gene/raw/barcodes.tsv; the Velocyto matrices equal those of a whitelist run with `--soloCBmatchWLtype Exact` and Gene's barcodes as whitelist (checked, also in tests/fix_r4solo.rs); every sorted-BAM CB tag equals CR (String and Sequence, `GeneFull Gene`, `Gene Velocyto`, `GeneFull Gene Velocyto`, `Gene GeneFull SJ Velocyto`, `Gene VelocytoSimple Velocyto`), N=1 = N=3. Whitelist runs and no-whitelist `Gene SJ` / `Gene GeneFull` are byte-identical to the pre-fix outputs (Solo.out and BAM records).
- Revisit: to reproduce C++ exactly, drop the Velocyto branch in sumThreads and the `keep_tag_list` / `keep_gene_list` stashes in processAndOutput (C++ then reads out of bounds in some cases; star-rs would write "-" or return the "outside allocated cells" error).

### R4SOLO-D2. Chimeric scratch barcode does not register CB strings (a4-2)
- `soloreadbarcode_current_for_chimeric_output` runs getCBandUMI with `register_cb_strings = false` (private `soloreadbarcode_getcbandumi_inner`): for --soloCBtype String it fills cb_seq / umi_seq (all Chimeric.out.junction needs) without `cb_string_index`, so only reads that reach outputAlignments define the first-seen order, as in C++. Solo.out for String + BySJout + chimeric junctions (audit4 d/chimstr) is now identical to upstream (except the documented nan/-nan), N=1 = N=3.

### R4SOLO-D3. CB string map: one copy, moved (a4-4; amends R3SOLO-D1)
- `ParametersSolo::cb_type_str_map: BTreeMap<String,u32>` is replaced by `cb_type_strs: Vec<String>` (final index -> string). `parameterssolo_sync_shared_state` moves the strings out of the shared HashMap (left empty; a second sync keeps the published list) instead of cloning them. `cb_type_strs` moves with the whitelist (`take_whitelist` / `restore_whitelist`), so `clone_without_whitelist` (Solo.p_solo copies) no longer copies it; sumThreads reads `cb_type_strs[cb]` directly (no per-feature `cbiter` copy; an unknown index is an error instead of a panic).
- Measured (audit4 mem2 setup, 320k distinct 30-char CR strings, SJ, N=2, debug): peak RSS 397 MB -> 328 MB (upstream 320 MB); gain over the 8k-read input +282 MB -> +214 MB (upstream +107 MB, but upstream's small-input baseline is 99 MB higher than star-rs's). Outputs unchanged.
- Revisit: R3SOLO-D1 text naming `cb_type_str_map` (ParametersSolo field) now means `cb_type_strs`. tests/fix_r3solo.rs `provisional_cb_string_indices_are_renumbered_by_first_position` was adapted to the new field (same order assertion).

### R4SOLO-D4. Small solo cleanups (a4-3, a4-5, a5-1)
- a4-3: `solo_l23_solo_solo` checks `--runMode soloCellFiltering` before copying p.p_solo, and returns a default result otherwise (the result kept in star.rs / direct.rs for the whole run no longer holds a whitelist copy); in soloCellFiltering mode the second clone is a move. No change in star.rs / direct.rs was needed.
- a4-5: CB_samTagOut's early return in processAndOutput moves the whitelist back into p.p_solo (result.parameters.p_solo has the whitelist after the run, as for other solo types).
- a5-1: "Velocyto counting: allocated arrays" takes the time when the line is written (processRecords passes "" instead of its start time).

## Round 5 stream

### R5-D1. C-locale whitespace everywhere upstream uses `>>` (a3-1)
- Context: `str::split_whitespace` / `char::is_whitespace` split on Unicode whitespace (U+00A0, U+2009, U+3000, U+0085...), C++ `>>` / `isspace` in the "C" locale only on space, \t, \n, \v, \f, \r. A NBSP in gene_name shifted ReadsPerGene gene IDs; U+2009 in transcript_id made TranscriptomeSAM exit 102.
- Choice: `io_utils::{is_c_space, is_c_space_byte, CWhitespace::split_c_whitespace}`; every `split_whitespace()` in src/ was replaced (transcriptome tables, sjdb files, GTF, chain, genome/sjdbInfo/genomeParameters loaders, solo readers/whitelists, variation, sam_headers, parameter values). gtf.rs attribute field: the 8 leading fields are skipped as `>>` tokens and the rest of the line is the attribute field (was `splitn(9, char::is_whitespace)`, which also mis-split on repeated separators). geneInfo.tab is read per line as Transcriptome.cpp:24-29 (missing fields stay empty instead of an error).
- Revisit: if a non-C locale behaviour is ever wanted (upstream never calls setlocale).

### R5-D2. Lossy chromosome-name collisions are fatal (a3-3)
- Context: CORE-D9 converts names lossily; `a\xe9` and `a\xe8` both became `a\u{FFFD}` and lookups silently used different chromosomes.
- Choice: `genome::check_lossy_chr_name_collisions` after the FASTA scan (genomeGenerate), and after reading chrName.txt (genome load, Genome::chrInfoLoad): duplicate names that contain U+FFFD -> exit 104 "EXITING because of FATAL INPUT ERROR: chromosome name ... identical to another chromosome name after the invalid bytes are replaced with U+FFFD". Exact duplicate valid names are left as upstream. chrInfoLoad now splits chrName.txt on '\n' only (getline; was `.lines()`, which dropped '\r').
- Revisit: keep names as bytes end to end (larger change across Genome/sjdb/GTF/SAM header).

### R5-D3. Duplicate --soloFeatures entries rejected (a4-2)
- Upstream accepts duplicates and writes broken output for the copies (see R5-U1). star-rs: exit 102 "EXITING because of fatal PARAMETERS error: --soloFeatures contains duplicate feature X in: ...".

### R5-D4. Direct API (a5-1, a5-2, a5-3)
- `DirectStarContext::finish_mapped_chunks`: `result.genome = None` (new accessors `DirectStarContext::genome()` / `parameters()`), `result.parameters` is a copy without the CB whitelist made once in `new`; the transcriptome clone shares its tables. No per-result genome copy.
- Tmp dir: the guard removes the created tmp dir only with `--outTmpKeep None` (STAR.cpp:297). The default `<prefix>_STARtmp/` is still cleared at start, as the CLI and upstream do (P3): several direct runs alive at once in one process need distinct `--outFileNamePrefix` or `--outTmpDir`, exactly like several STAR processes.
- `DirectStarRun::new` refuses every `--runMode` other than alignReads with a parameter error (soloCellFiltering, genomeGenerate, ... exit before mapping upstream), and loads the transcriptome after junction insertion when `quant_yes` (--quantMode, solo Gene*), as star.rs does.

### R5-D5. Empty Aligned.out.sam after fatal errors (ROUND5_NOTES, R4CORE-D7)
- cli.rs creates an empty `<prefix>Aligned.out.sam` (create_new, never truncates) when an alignReads run with `--outSAMtype SAM` and `--outStd Log` fails at the read-file check, genome load, or later in star_main (Parameters.cpp:672 opens it during parameter parsing). Verified against the upstream binary for a missing read file (exit 102) and a missing genome (exit 105). Upstream's header-only file after a pass-1 failure (twopbad) is approximated by an empty file.
- Not done: "Thread #0 end of input stream" when the same chunk-fill hits the read error; star-rs raises the error inside the fill, upstream only at mapping after the fill finished, so emulating it would require continuing the fill past the error. Log.out only.

## Round 6 (convergence check, no medium+ findings)

- R6-D1: the direct library API (`DirectStarRun`, `DirectStarContext`) now
  allocates gene-count tables in the transcriptome used for mapping and sums the
  per-worker counts in `finish_mapped_chunks`, so `--quantMode GeneCounts`
  through the library records counts (audit6 a2-1). An unsupported `--runMode`
  is refused before the tmp dir is touched (a2-4).
- Left open (low, revisit if wanted):
  - `genome_genome_out_load.rs` is exported but unused by the CLI and parses
    genomeParameters.txt as alternating key/value tokens; do not use it for
    upstream-built indexes (audit6 a1-1).
  - Errors raised during parameter parsing leave only Log.out; upstream also
    leaves an empty Aligned.out.sam/.bam, Log.progress.out and `_STARtmp/`
    (audit6 a1-2, a2-3). A stale Aligned.out.sam is not truncated (R5-D5).
  - extraReferences.txt lines lose a trailing `\r` (audit6 a1-3).
  - "Thread #0 end of input stream" Log.out line missing on read errors.
  - Log.out "Input read files for mate" block position and `ls -lL` listing.
  - `finish_mapped_chunks` clones the result template (incl. sjdb insertion
    GTF tables) once per call (audit6 a2-5).
