# Deviations from upstream STAR

- Format: 1
- Upstream: STAR 2.7.11b, commit b1edc1208d91a53bf40ebae8669f71d50b994851
- Audited: 2026-12-27, 6 rounds
- Not covered: unknown

Intended differences that are not due to upstream bugs; those are in [UPSTREAM_BUGS.md](UPSTREAM_BUGS.md), including
the deterministic output order with several threads (STAR-B104). Old IDs refer to
[docs/DECISIONS.md](docs/DECISIONS.md), which has the reasons and alternatives. The fields are explained in
`INSTR_BUGS.md`, which is shared by our translations and not part of this repo.

### STAR-D001: Gzip files are detected
- Reason: feature
- Output: none
- Upstream: needs `--readFilesCommand` for compressed reads, and does not read other compressed files
- Here: reads, GTF files and the text tables of a genome folder are decompressed if they start with the gzip magic
- Old ID: IO-D4, CORE-D10

Data from `--readFilesCommand` is not tested again. The large index files (Genome, SA, SAindex) must be uncompressed.

### STAR-D002: Read names must be UTF-8, and bases and qualities ASCII
- Reason: unsupported
- Output: content
- Upstream: treats reads as bytes and maps, for example, reads with a Latin-1 name
- Here: fatal error
- Old ID: IO-D1

### STAR-D003: Invalid UTF-8 in names of annotation and genome files is replaced
- Reason: unsupported
- Output: content
- Upstream: writes the raw bytes
- Here: invalid bytes become U+FFFD; an error if two chromosome names become identical
- Old ID: CORE-D9, R4CORE-D3, R5-D2

### STAR-D004: Command-line arguments must be UTF-8
- Reason: unsupported
- Output: content
- Upstream: accepts any bytes
- Here: fatal error, exit 102
- Old ID: P6

### STAR-D005: No shared-memory genomes
- Reason: unsupported
- Output: none
- Upstream: `--genomeLoad` can keep the genome in System V shared memory
- Here: `LoadAndKeep` and `LoadAndRemove` load a private copy with a warning, `LoadAndExit` loads, checks and exits 0 with a warning, `Remove` reports that no genome is in memory (exit 105)
- Old ID: CORE-D7 (G13), P7, M1

### STAR-D006: Unsupported genome and WASP features
- Reason: unsupported
- Output: content
- Upstream: supports `--genomeFastaFiles` at the mapping step, `--genomeTransformType`, `--genomeTransformOutput`, `--genomeType` other than Full, and `--waspOutputMode`
- Here: these exit with a "not supported in star-rs" error
- Old ID: CORE-D7 (G4, G12), B8, R2M-D9

### STAR-D007: Compressed bytes of BAM files differ
- Reason: portability
- Output: formatting
- Upstream: compresses with zlib
- Here: compresses with flate2 (miniz_oxide); block layout and decompressed content are the same
- Old ID: B2

### STAR-D008: CellReads.stats is sorted by barcode
- Reason: determinism
- Output: order
- Upstream: order of an `unordered_map`, which depends on the standard library
- Here: sorted by barcode index
- Old ID: SOLO-D8

### STAR-D009: Order of summation for multimapping UMIs
- Reason: determinism
- Output: numeric
- Upstream: sums over the genes of a UMI in the order of an `unordered_map`
- Here: sums in gene order, so the last bit can differ
- Old ID: SOLO-D8 (S-14)

### STAR-D010: The Linux build is the reference on all platforms
- Reason: portability
- Output: none
- Upstream: random numbers, `nan` or `-nan`, and some log lines depend on platform and standard library
- Here: follows libstdc++ and glibc on x86-64 everywhere
- Old ID: CORE-D1, CORE-D16, SOLO-D3, SOLO-D4, R2M-D4

The random draws of EmptyDrops_CR were not compared with a Linux binary. Output is `none` compared with Linux; it can
differ from STAR built on macOS.

### STAR-D011: Genome folder is checked when loaded
- Reason: safety
- Output: none
- Upstream: trusts the sizes and tables in the genome folder
- Here: inconsistent, truncated or damaged files give a "re-generate genome" error
- Old ID: CORE-D8

### STAR-D012: Extra checks with the feature `validateinput`
- Reason: safety
- Output: none
- Upstream: has no such checks
- Here: checks in per-base and per-seed loops only run if the feature is on; other checks are always on
- Old ID: D2

Without the feature, malformed input that upstream also mishandles may give garbage or a panic, but not undefined
behaviour.

### STAR-D013: Some options are limited to 32 bits
- Reason: precision
- Output: content
- Upstream: 64-bit options such as `alignIntronMax`, `alignMatesGapMax` and `sjdbOverhang`
- Here: values from 2^32 are treated as 2^32-1
- Old ID: P5

Only matters for genomic spans above 4.29 Gb.

### STAR-D014: Logs and leftover files differ
- Reason: portability
- Output: formatting
- Upstream: logs compilation time, git version and an `ls -lL` listing of read files, and leaves empty output files after some errors
- Here: these lines are missing, the "Input read files for mate" block is at another place, and fewer files are left after errors in the options
- Old ID: R2M-D4, R3PERF-D5, R4CORE-D7, R5-D5

After a failed first pass, Aligned.out.sam is empty instead of containing only a header. Extra references from
extraReferences.txt lose a trailing carriage return.

### STAR-D015: Read commands run without FIFO files
- Reason: portability
- Output: none
- Upstream: creates FIFO files and a script in the temporary folder, and `cat` for several files
- Here: reads the output of the command through a pipe, and joins several files itself
- Old ID: IO-D4

### STAR-D016: Closed standard output
- Reason: portability
- Output: none
- Upstream: killed by SIGPIPE
- Here: exits quietly with status 141, which shells also report for upstream
- Old ID: P8

### STAR-D017: Library calls with the program name `STAR` write no files
- Reason: api
- Output: none
- Upstream: has no library interface
- Here: `run_cli` keeps results in memory if the first argument is `STAR` and the output prefix is the default; the program itself always writes files
- Old ID: P2

### STAR-D018: BAM bins are sorted in fixed batches
- Reason: performance
- Output: none
- Upstream: threads take the next bin when enough of `--limitBAMsortRAM` is free
- Here: consecutive bins are sorted together as long as they fit in the limit
- Old ID: R3PERF-D1

### STAR-D019: Memory limit when marking duplicates is approximate
- Reason: performance
- Output: none
- Upstream: fails if one group of reads fills its load buffer
- Here: reads are streamed, and the limit at which the same error is given can differ by up to one record
- Old ID: R2OUT-D6

### STAR-D020: Clearer error for SAM input that is not SAM
- Reason: safety
- Output: none
- Upstream: reads fields across line ends and fails later with "short read sequence line", exit 104
- Here: "wrong SAM line format for read # N", exit 104
- Old ID: R3PERF-D6
