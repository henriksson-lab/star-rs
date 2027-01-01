# Bugs found in upstream STAR

- Format: 1
- Upstream: STAR 2.7.11b, commit b1edc1208d91a53bf40ebae8669f71d50b994851
- Audited: 2026-12-27, 6 rounds
- Not covered: unknown

Bugs in upstream STAR found while auditing this translation. star-rs does **not** reproduce these unless `Port`
says so. Choices with alternatives are in [docs/DECISIONS.md](docs/DECISIONS.md), and differences that are not
upstream bugs in [DEVIATIONS.md](DEVIATIONS.md). The fields are explained in `INSTR_BUGS.md`, which is shared by our
translations and not part of this repo. Old IDs are used in DECISIONS.md and in code comments; codes such as F9, G3
or "audit4 S15" are from internal audit notes. Line numbers
in Parameters.cpp that were off in the old list have been corrected.

`reproduced` means seen with the upstream binary; `read` means from reading the source. The binary used is the vendored
`STAR/bin/MacOSX_x86_64/STAR` (2.7.11b, run under Rosetta). It cannot run `--quantMode` or STARsolo because of
STAR-B001, so most bugs in those parts are from reading. `latest checked` is the version we audited: check the current
release before reporting anything to the STAR developers.

## Bugs

### STAR-B001: `transform.outQuant` is uninitialized, so quantification can look for a transformed genome
- Type: uninitialized
- Effect: rejects-valid
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: ParametersGenome.cpp:27 (`transform.outQuant` never reset)
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: U01

`pGe.transform.outQuant` is left uninitialized, so with the Mac binary every `--quantMode`/STARsolo run takes the "transformed genome" path with an empty `trInfoDir` and dies with `could not open input file /geneInfo.tab` (exit 109).

**Checked:** binary: `--quantMode GeneCounts` -> exit 109 "/geneInfo.tab".
**star-rs:** Fixed: `parameters_genome.rs` resets `out_quant=false`; quant runs work. A missing geneInfo.tab now gives the C++ ifstrOpen message/exit 109 with the real path.

**Duplicate.** Also listed as U01 (found again by another audit stream), at ParametersGenome.cpp:27 (`transform.outQuant` never initialized): Mac binary: every --quantMode/STARsolo run takes the transformed-genome path and dies at `/geneInfo.tab`. Recorded in params_upstream.md (U01). Checked: binary (exit 109). star-rs: fixed by params stream; solo runs work. All solo expectations here were derived from the C++ sources by hand.

### STAR-B002: `--readFilesManifest` with one file per mate opens the default `Read1`
- Type: logic
- Effect: rejects-valid
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: Parameters_readFilesInit.cpp + Parameters_openReadsFiles.cpp:7
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: U02, R2M-U3

With `--readFilesManifest` and one file per mate, `readFilesCommandString` stays "" and openReadsFiles opens `readFilesIn` (default `Read1`) instead of the manifest files.

**Checked:** binary: manifest with one line -> exit 102 "could not open readFilesIn=Read1".
**star-rs:** Fixed (pre-existing): manifest files are used; exit 0.

**Duplicate.** Also listed as R2M-U3 (found again by another audit stream), at Parameters_openReadsFiles.cpp:7-18 + Parameters_readFilesInit.cpp:142-146: A one-line `--readFilesManifest` (readFilesN=1, so readFilesCommandString is empty) opens the default `--readFilesIn` (`Read1`) instead of the manifest file. Checked: binary: one-line manifest -> "could not open readFilesIn=Read1", exit 102. star-rs: The manifest's file is read (stream opener and the new pre-genome read-file check use readFilesNames).

### STAR-B003: `--runDirPerm` error prints an uninitialized number
- Type: uninitialized
- Effect: cosmetic
- Trigger: invalid-option
- Input: option
- Severity: low
- Security: no
- Evidence: reproduced
- Location: Parameters.cpp:483-488
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: U03

The `--runDirPerm` error prints the uninitialized `runDirPerm` int instead of `runDirPermIn`.

**Checked:** binary: `--runDirPerm Foo` -> "--runDirPerm=33033".
**star-rs:** Fixed: prints the user value.

### STAR-B004: `--alignEndsProtrude` without a second word aborts
- Type: validation
- Effect: crash
- Trigger: invalid-option
- Input: option
- Severity: low
- Security: no
- Evidence: reproduced
- Location: Parameters.cpp:1084-1093
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: U04

`--alignEndsProtrude N` (N>0) without a 2nd word: `.at(1)` throws out_of_range -> abort (exit 134); `stoi("abc")` also aborts.

**Checked:** binary: `--alignEndsProtrude 10` -> exit 134.
**star-rs:** Clean fatal error, exit 102 ("--alignEndsProtrude 10 requires a second value"); non-numeric first word -> exit 102.

### STAR-B005: `outSJfilter*` options with fewer than four values abort
- Type: validation
- Effect: crash
- Trigger: invalid-option
- Input: option
- Severity: low
- Security: no
- Evidence: reproduced
- Location: Parameters.cpp:722-729
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: U05, U-B12

`outSJfilter*` / `alignSJstitchMismatchNmax` with fewer than 4 values: `.at(ii)` throws -> abort (exit 134).

**Checked:** binary: `--outSJfilterOverhangMin 30` -> exit 134.
**star-rs:** Clean fatal error at parameter time, exit 102 ("--X requires 4 values"). Previously star-rs panicked after mapping (output_sj.rs:96) or silently padded.

**Duplicate.** Also listed as U-B12 (found again by another audit stream), at Parameters.cpp:722-727: `.at(ii)` for ii<4 on outSJfilter* with fewer than 4 values: uncaught out_of_range abort. Checked: source (audit 6 U05). star-rs: parameter error.

### STAR-B006: Numeric options are read without error checks
- Type: validation
- Effect: wrong-result
- Trigger: invalid-option
- Input: option
- Severity: low
- Security: no
- Evidence: reproduced
- Location: ParameterInfo.h `inputOneValue`
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: U06

No error checking on `>>`: non-numeric -> 0 (`--runThreadN abc` = 0), `2x` -> 2, `1.5` -> 1, quoted numbers -> 0, numeric vectors stop at the first bad token and append 0.

**Checked:** binary (`--clip3pNbases abc` logged as 0; `--outSJfilterOverhangMin 30 12 12 12 abc` logged as `30 12 12 12 0`).
**star-rs:** Not replicated: every numeric token must be a valid number (exit 102 otherwise). Only the first token of a scalar is read (trailing tokens/comments ignored, like C++). Unsigned values keep the C++ wrap/saturate semantics (-1 -> max).

### STAR-B007: Small `--limitIObufferSize` wraps the input buffer size
- Type: integer
- Effect: memory-error
- Trigger: invalid-option
- Input: option
- Severity: low
- Security: no
- Evidence: reproduced
- Location: Parameters.cpp:1157-1159
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: U07

`chunkInSizeBytes = limitIObufferSize[0]/readNends - 2*(DEF_readSeqLengthMax+1) - 2*DEF_readNameLengthMax` wraps for small buffers; C++ then segfaults.

**Checked:** binary: `--limitIObufferSize 1000 1000` -> exit 139.
**star-rs:** Clean fatal error, exit 102 ("--limitIObufferSize input buffer is too small").

### STAR-B008: `--outStd BAM_Quant` overwrites the output prefix
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: Parameters.cpp:908-910
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: U08

With `--outStd BAM_Quant` C++ sets `outFileNamePrefix="-"` instead of `outQuantBAMfileName`, so the quant BAM name is empty and later output names start with "-".

**Checked:** source (binary cannot run quantMode, STAR-B001 (U01)).
**star-rs:** Fixed (pre-existing): the quant BAM is streamed to stdout, prefix unchanged.

### STAR-B009: `--runMode liftOver` processes only the first chain file
- Type: logic
- Effect: false-success
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: STAR.cpp:109-118
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: U09

`--runMode liftOver` calls `exit(0)` inside the loop over `--genomeChainFiles`, so only the first chain file is processed.

**Checked:** source.
**star-rs:** Fixed (pre-existing): all chain files are processed (GTFliftOver_N.gtf for each).

### STAR-B010: Malformed `extraReferences.txt` aborts
- Type: validation
- Effect: crash
- Trigger: malformed-file
- Input: database
- Severity: medium
- Security: no
- Evidence: read
- Location: samHeaders.cpp:47-49
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: U10

`stoll` on a malformed length in `<genomeDir>/extraReferences.txt` throws and aborts; a missing SN/LN field is `substr(3)` on a short string (throws).

**Checked:** source.
**star-rs:** extraReferences.txt is now read (F20); malformed lines give a clean fatal error (exit 105).

### STAR-B011: Empty `--readFilesManifest` indexes an empty vector
- Type: memory
- Effect: memory-read
- Trigger: malformed-file
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: Parameters_readFilesInit.cpp:135
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: U11

An empty `--readFilesManifest` indexes `readFilesNames[1][0]` of an empty vector (UB).

**Checked:** binary: empty manifest -> exit 139 (segfault).
**star-rs:** Clean fatal error, exit 102 ("could not open readFilesIn="). A dedicated "manifest has no entries" message would be nicer (readFilesInit is owned by stream io).

### STAR-B012: Signal array size and index overflow 32 bits for long chromosomes
- Type: integer
- Effect: memory-write
- Trigger: option
- Input: user
- Severity: medium
- Security: possible
- Evidence: read
- Location: signalFromBAM.cpp:118,160-200, signalFromBAM
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: U12

uint32 `sigN*chrLen` / `aG*sigN` overflow for chromosomes >= 1.07 Gb (stranded). The product is used both as the size of the signal array and as the index for writing to it. The old entry also named the missing bounds check for `read1_5p`; that is a separate cause, see STAR-B065 (U-B11).

**Checked:** source.
**star-rs:** Not changed by this stream (signal_from_bam.rs is outside params ownership; see audit F30).

The port uses u64 indices (recorded under STAR-B065 (U-B11) and as decision B11). The first audit stream had left it unchanged (audit F30).

### STAR-B013: `outBAMcoordNbins` wraps for huge or negative `--outBAMsortingThreadN`
- Type: integer
- Effect: resource-exhaustion
- Trigger: invalid-option
- Input: option
- Severity: low
- Security: no
- Evidence: reproduced
- Location: Parameters.cpp:653-654
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: U13

`outBAMcoordNbins=max((uint32)outBAMsortingThreadNactual*3, ...)` wraps for huge `--outBAMsortingThreadN`; a negative value (C++ `int`) also wraps; `new uint64[nbins]` may then allocate tens of GB.

**Checked:** binary: `--outBAMsortingThreadN 2000000000 --outSAMtype BAM SortedByCoordinate` -> exit 109 after trying to open 32761 bin files.
**star-rs:** Clean fatal error, exit 102 (checked multiply; negative values rejected); the bin array allocation uses `try_reserve` (exit 108 on failure).

### STAR-B014: `limitGenomeGenerateRAM=0` exits without a message on stderr
- Type: error-handling
- Effect: cosmetic
- Trigger: invalid-option
- Input: option
- Severity: low
- Security: no
- Evidence: read
- Location: Parameters.cpp:732-735
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: U14

`limitGenomeGenerateRAM=0` writes the error only to Log.out and calls `exit(1)` (no stderr, exit code 1 instead of 102).

**Checked:** source.
**star-rs:** Ordinary parameter error: message on stderr and in Log.out, exit 102.

### STAR-B015: Two-pass mode writes the input SAM header lines twice
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: Parameters_readSAMheader.cpp:8-16 (compare :37), called again through twoPassRunPass1.cpp:96
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: U15, R2M-U4

Without `--readFilesCommand`, the 2nd pass of `--twopassMode Basic` re-reads the input SAM header and appends the @PG/@CO lines to `samHeaderExtra` a second time (the command branch checks `twoPass.pass2`, this one does not).

**Checked:** source.
**star-rs:** Not replicated: the input header is collected once.

**Duplicate.** Also listed as R2M-U4 (found again by another audit stream), at Parameters_readSAMheader.cpp:8-16 vs :37 + twoPassRunPass1.cpp:96: With a single plain SAM input file (no readFilesCommand) and `--twopassMode Basic`, openReadsFiles is called again for the 2nd pass and the plain-file branch of readSAMheader has no `twoPass.pass2` guard, so all @CO/@RG/@PG input header lines appear twice in the output header. Checked: binary: inh.sam + twopassMode Basic -> "@CO hdr" twice. star-rs: Header lines are read once.

### STAR-B016: The last anchor of a window is never marked
- Type: logic
- Effect: wrong-result
- Trigger: default
- Input: user
- Severity: high
- Security: no
- Evidence: read
- Location: ReadAlign_stitchPieces.cpp:117, ReadAlign_assignAlignToWindow.cpp:128
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: reproduced
- Old ID: CORE-U1

WlastAnchor initialized to -1 (uint max), so last-anchor marking (WA_Anchor=2) never happens (F9).

**Checked:** source.
**star-rs:** Replicated (parity).

### STAR-B017: Merging windows to the right reads one element past the end
- Type: memory
- Effect: memory-read
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: possible
- Evidence: read
- Location: ReadAlign_createExtendWindowsWithAlign.cpp:49
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: CORE-U2

Right-merge scan reads wB[winBinN] (one past end) (F10).

**Checked:** source.
**star-rs:** bounded.

### STAR-B018: Seed table is written one row past its end before the limit check
- Type: memory
- Effect: memory-write
- Trigger: rare-valid-input
- Input: user
- Severity: high
- Security: possible
- Evidence: read
- Location: ReadAlign_storeAligns.cpp:40-51
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: CORE-U3

PC rows shifted (writes PC[nP]) before the seedPerReadNmax check (F11).

**Checked:** source.
**star-rs:** Checks first, same error.

### STAR-B019: Merging long overlapping mates overflows the read buffer
- Type: memory
- Effect: memory-write
- Trigger: option
- Input: user
- Severity: medium
- Security: possible
- Evidence: read
- Location: ReadAlign_peOverlapMergeMap.cpp:104
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: CORE-U4

Memmove into Read1[0] (651 bytes) overflows for long PE reads with mate2 protruding left (F12).

**Checked:** source.
**star-rs:** Buffer grown.

### STAR-B020: Seed search reads before the index table when a base is absent from the genome
- Type: memory
- Effect: memory-read
- Trigger: rare-valid-input
- Input: database
- Severity: medium
- Security: possible
- Evidence: read
- Location: ReadAlign_maxMappableLength2strands.cpp:41-53; ReadAlign_mapOneRead.cpp:65-78
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: CORE-U5

genomeSAindexStart[-1] when no 1-mer prefix; infinite loop when L==0 (F13).

**Checked:** source.
**star-rs:** Full SA search fallback; loop exits.

The two symptoms (read before the table, and a search that never advances) come from the same unhandled case: not even one base matches.

### STAR-B021: Comparison of diploid alignments reads the exon after the last one
- Type: memory
- Effect: memory-read
- Trigger: option
- Input: user
- Severity: medium
- Security: possible
- Evidence: read
- Location: ReadAlign_transformGenome.cpp:45
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: CORE-U6

Diploid dedup uses exons[nExons] (stale / OOB at 20 exons) (F14).

**Checked:** source.
**star-rs:** Uses exons[nExons-1].

### STAR-B022: Best alignment is swapped in the wrong window after mate merging
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: ReadAlign_peOverlapMergeMap.cpp:288
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: CORE-U7

swap(trAll[iW][iTr1],trAll[iW][0]) should use iW1 (F15).

**Checked:** source.
**star-rs:** Swaps in the current window.

### STAR-B023: Deletion length is set to the number of deletions
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: ReadAlign_peOverlapMergeMap.cpp:257
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: CORE-U8

lDel = t.nDel (F16).

**Checked:** source. Not intended: `lIns` on the next line is copied from `lIns`, and `lDel` is the "total genomic deletion length" (Transcript.h). It is only used for the deletion rate and length in Log.final.out, and for the NM tag of splice graph output; alignments do not depend on it.
**star-rs:** Copies `lDel` (test `transcript_pe_overlap_se_to_pe_splits_and_copies_metadata`).

### STAR-B024: Full-length check in the seed search ignores the start of the piece
- Type: logic
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: ReadAlign_mapOneRead.cpp:74
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: reproduced
- Old ID: CORE-U9

flagDirMap: Shift+L == splitR[1] should include splitR[0] (F17).

**Checked:** source.
**star-rs:** Replicated (parity).

### STAR-B025: A mate without exons causes a write before the junction arrays
- Type: memory
- Effect: memory-write
- Trigger: option
- Input: user
- Severity: medium
- Security: possible
- Evidence: read
- Location: ReadAlign_peOverlapMergeMap.cpp:225-229, Transcript::peOverlapSEtoPE
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: CORE-U10

When a mate gets no exons, the writes at index `nExons-1` go to index -1 (F3). The old entry wrote `exons[-1]`; in the source it is `canonSJ`, `sjAnnot`, `sjStr` and `shiftSJ`.

**Checked:** source.
**star-rs:** Conversion fails cleanly.

Split from CORE-U10, which also covered the 21st exon.

### STAR-B026: Splitting a merged alignment writes a 21st exon past the array
- Type: memory
- Effect: memory-write
- Trigger: option
- Input: user
- Severity: medium
- Security: possible
- Evidence: read
- Location: ReadAlign_peOverlapMergeMap.cpp:190-223, Transcript::peOverlapSEtoPE
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: CORE-U10

Writes exon 21 past `MAX_N_EXONS`; the limit is checked only after the exon has been written (F4).

**Checked:** source.
**star-rs:** Conversion fails cleanly.

Split from CORE-U10, which also covered mates without exons.

### STAR-B027: Gaps of 2^31 bases or more are truncated to `int`
- Type: integer
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: stitchAlignToTranscript.cpp:65-66
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: CORE-U11

int gGap/rGap truncate gaps >= 2^31 (F22).

**Checked:** source.
**star-rs:** i64.

### STAR-B028: Random choice of the primary alignment does not advance the generator
- Type: logic
- Effect: unknown
- Trigger: option
- Input: user
- Severity: unknown
- Security: no
- Evidence: read
- Location: ReadAlign_transformGenome / funPrimaryAlignMark
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: reproduced
- Old ID: CORE-U12

funPrimaryAlignMark takes std::mt19937 by value, so its draws do not advance the read's RNG (likely unintended).

**Checked:** source.
**star-rs:** Replicated (parity).

### STAR-B029: A control character inside a sequence line shifts the bases
- Type: logic
- Effect: wrong-result
- Trigger: malformed-file
- Input: database
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: SequenceFuns.cpp:170-193
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: CORE-U13

convertNucleotidesToNumbersRemoveControls writes R1[jj] (input index) but counts iR1: a control char inside a line shifts bases, leaves a stale byte, writes one past (G15).

**Checked:** binary (identical Genome when replicated).
**star-rs:** Compact write.

### STAR-B030: Genome without any usable base makes a huge allocation
- Type: validation
- Effect: crash
- Trigger: malformed-file
- Input: database
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: Genome_genomeGenerate.cpp (nSA==0)
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: CORE-U14

All-N/empty FASTA: SA.defineBits(...,0) -> huge allocation, abort (G7).

**Checked:** binary (exit 134).
**star-rs:** Clean error.

### STAR-B031: Chunk size of zero divides by zero for tiny genomes with many threads
- Type: validation
- Effect: crash
- Trigger: option
- Input: database
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: Genome_genomeGenerate.cpp:237-238
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: CORE-U15

saChunkSize can be 0 -> SIGFPE for tiny genomes with many threads (G8).

**Checked:** binary (exit 136).
**star-rs:** Guarded (pre-existing).

### STAR-B032: Junction insertion reads before the junction sequences at the end marker
- Type: memory
- Effect: memory-read
- Trigger: rare-valid-input
- Input: database
- Severity: medium
- Security: possible
- Evidence: read
- Location: sjdbBuildIndex.cpp:224-229
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: CORE-U16

The loop can step onto the end marker of the index array and then reads `Gsj-999` (G16).

**Checked:** source.
**star-rs:** Guarded (pre-existing).

Split from CORE-U16, which also covered the write at index -1.

### STAR-B033: Search for a previous prefix can end at index -1, which is then written
- Type: memory
- Effect: memory-write
- Trigger: unknown
- Input: database
- Severity: unknown
- Security: no
- Evidence: read
- Location: sjdbBuildIndex.cpp:264-276
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: CORE-U16

`SAi.writePacked(-1)` if no earlier prefix is present (G16).

**Checked:** source.
**star-rs:** Guarded (pre-existing).

Split from CORE-U16. From reading the loop, it ends at -1 only if none of the four one-base prefixes is in the genome; no input that does this is known, so the trigger is `unknown`.

### STAR-B034: Suffix comparison passes a length far beyond the buffer
- Type: memory
- Effect: memory-read
- Trigger: option
- Input: database
- Severity: medium
- Security: possible
- Evidence: read
- Location: insertSeqSA.cpp:111-113 / funCompareUintAndSuffixesMemcmp.cpp
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: CORE-U17

memcmp length gSuffixLengthMax/8 (~2.3e18) past the buffer (G17).

**Checked:** source.
**star-rs:** Bounded compare, padding = 5.

### STAR-B035: `gSAindexNbases` above 16 gives a wrong prefix index
- Type: integer
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: SuffixArrayFuns.cpp:362-391
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: CORE-U18

funCalcSAiFromSA with gSAindexNbases > 16: uint128 load reads zeros, negative shift (G18).

**Checked:** source.
**star-rs:** Per-byte (pre-existing); nbases >= 32 refused.

### STAR-B036: Empty list of conversion blocks is indexed at -1
- Type: memory
- Effect: memory-write
- Trigger: malformed-file
- Input: database
- Severity: high
- Security: possible
- Evidence: read
- Location: Genome_genomeOutLoad.cpp:57
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: CORE-U19

convBlocks[nconv-1] with nconv=0 (G19).

**Checked:** source.
**star-rs:** Guarded (dead code; transform output fails fast).

"Dead code" is about star-rs: output for a transformed genome is refused before this is reached. Upstream changes the element (`+=1`), so it writes and does not only read.

### STAR-B037: End and strand of a junction are uninitialized if columns are missing
- Type: uninitialized
- Effect: wrong-result
- Trigger: malformed-file
- Input: database
- Severity: medium
- Security: no
- Evidence: read
- Location: sjdbLoadFromStream.cpp:5-9
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: CORE-U20

u2/str1 uninitialized when extraction fails or strand column missing (G20).

**Checked:** source.
**star-rs:** Defaults 0 / '.' (pre-existing).

### STAR-B038: Chromosome names of 1000 characters or more end the reading of the list
- Type: error-handling
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: database
- Severity: medium
- Security: no
- Evidence: read
- Location: Genome.cpp:150-158
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: CORE-U21

chrName getline(…,1000) stops at names >= 1000 chars (G22).

**Checked:** source.
**star-rs:** Reads full names.

### STAR-B039: Junction flanks near genome ends read outside the sequence
- Type: memory
- Effect: memory-read
- Trigger: rare-valid-input
- Input: database
- Severity: medium
- Security: possible
- Evidence: reproduced
- Location: sjdbPrepare.cpp / Genome loadSJDB
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: CORE-U22

Junction flanks near genome ends read G[-k] / past end (padding region; defined only because of the padding allocation) (G3).

**Checked:** binary (byte-identical index with padding emulation).
**star-rs:** genome_base_padded.

The port gives the same bytes as upstream through `genome_base_padded`, without reading outside its buffer.

### STAR-B040: FASTQ header with a trailing space or CRLF misaligns the record
- Type: logic
- Effect: rejects-valid
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: ReadAlignChunk_processChunks.cpp:122-127
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: IO-U1

FASTQ header with one field plus trailing space, or CRLF: `peek()!='\n'` is true for ' '/'\r', so `>> field2` skips the newline and eats the sequence line; record misaligned, "wrong read ID line format" (R9).

**Checked:** binary (exit 104 on CRLF FASTQ).
**star-rs:** Header parsed per line; maps 10/10.

### STAR-B041: A FASTA line above 650 bases drops the rest of the input silently
- Type: error-handling
- Effect: false-success
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: ReadAlignChunk_processChunks.cpp:178
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: IO-U2

FASTA sequence line > DEF_readSeqLengthMax (650): getline sets failbit, rest of input silently dropped, exit 0 (R10).

**Checked:** binary (1 of 3 reads mapped).
**star-rs:** Whole line read; readLoad fatal "Lread>=...".

### STAR-B042: Failed or empty read of a FASTQ line is not detected
- Type: error-handling
- Effect: none
- Trigger: malformed-file
- Input: user
- Severity: low
- Security: no
- Evidence: read
- Location: ReadAlignChunk_processChunks.cpp:284-294
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: IO-U3

fastqReadOneLine: line > 50000 fails, next call has gcount 0 and reads/writes arrIn[-1]/[-2] (OOB); same at EOF of a truncated file (R10/R12).

**Checked:** source.
**star-rs:** read_until without limit; no OOB; readLoad reports malformed read.

Reading the code again during conversion: `arrIn` points into the chunk buffer, after the read name or the `+` line. Index -1 and -2 are therefore before the line but inside the buffer, and the newline is written over a newline. So no write outside an object is expected, unlike what "OOB" suggests; the malformed record is then rejected later.

### STAR-B043: A read of exactly 650 bases is rejected
- Type: logic
- Effect: rejects-valid
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: readLoad.cpp:31 vs :64
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: IO-U4

Quality getline limit is one smaller than the sequence limit: a read of exactly 650 bases fails with a misleading quality-length error (R11).

**Checked:** binary.
**star-rs:** accepted.

### STAR-B044: Mate files with different read counts are accepted
- Type: validation
- Effect: false-success
- Trigger: malformed-file
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: ReadAlignChunk_processChunks.cpp:22 + fastqReadOneLine
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: IO-U5

Mate files with different read counts: stops at first EOF of either stream with OOB access; extra mate-2 reads silently ignored (R12).

**Checked:** binary (shorter: error; longer: exit 0, reads dropped).
**star-rs:** Fatal "read files are not consistent" both ways (IO-D2).

### STAR-B045: Read name longer than 50000 characters overflows the name buffer
- Type: memory
- Effect: memory-write
- Trigger: malformed-file
- Input: user
- Severity: high
- Security: possible
- Evidence: read
- Location: readLoad.cpp:19
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: IO-U6

`line1str >> readName` into char[DEF_readNameLengthMax] without width: names > 50000 chars overflow the stack buffer before the length check (R13).

**Checked:** source.
**star-rs:** String + clean "read name is too long" error.

### STAR-B046: Last base is lost if a FASTA file does not end with a newline
- Type: logic
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: ReadAlignChunk_processChunks.cpp:181-183
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: IO-U7

Final FASTA line without '\n': gcount arithmetic drops the last base.

**Checked:** source.
**star-rs:** Last base kept (IO-D5).

### STAR-B047: Adapter clipping continues one record past the chunk
- Type: memory
- Effect: memory-write
- Trigger: option
- Input: user
- Severity: medium
- Security: possible
- Evidence: read
- Location: ClipMate_clipChunk.cpp:30,49 + findChar
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: IO-U8

After the last read the loop continues one record past the chunk end (chA1==chArr+chSize is not caught) and writes a clip byte at chArr[chSize+2]; findChar unbounded (R16).

**Checked:** source.
**star-rs:** `==` end check, bounded scan.

### STAR-B048: BySJout filtering checks and grows the wrong junction buffer
- Type: memory
- Effect: memory-write
- Trigger: option
- Input: user
- Severity: medium
- Security: possible
- Evidence: read
- Location: ReadAlignChunk_mapChunk.cpp:96-112
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: IO-U9

BySJout stage 1: chunkOutSJ1->N compared with chunkOutSJ->Nstore and chunkOutSJ grown instead; chunkOutSJ1 (fixed size) can overflow its heap array (O10).

**Checked:** source.
**star-rs:** sj1 checked/grown by its own capacity (IO-D7).

### STAR-B049: Chimeric output after mate merging uses junction values from another read
- Type: uninitialized
- Effect: none
- Trigger: option
- Input: user
- Severity: low
- Security: no
- Evidence: read
- Location: ReadAlign_chimericDetectionPEmerged.cpp:19-25
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: IO-U10

chimericDetectionOldOutput runs on the PE RA whose chimJ0/chimJ1/chimMotif/chimRepeat were never set for this read (stale values) (O11).

**Checked:** source.
**star-rs:** seRA's values passed (IO-D6).

Decision IO-D6: old detection with peOverlap only allows `--chimOutType WithinBAM`, where these fields are not written, so no output changes today.

### STAR-B050: Tie-breaker for chimeric segments uses the mate number as exon number
- Type: logic
- Effect: unknown
- Trigger: option
- Input: user
- Severity: unknown
- Security: no
- Evidence: read
- Location: ReadAlign_peOverlapMergeMap.cpp:338
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: reproduced
- Old ID: IO-U11

Tie-breaker uses `exons[jj]` with jj = mate index (O12).

**Checked:** source.
**star-rs:** Replicated (intent unclear, no memory error).

### STAR-B051: Shifting exons of a chimeric segment reads past the exon array
- Type: memory
- Effect: memory-read
- Trigger: option
- Input: user
- Severity: medium
- Security: possible
- Evidence: read
- Location: ReadAlign_peOverlapMergeMap.cpp:350-353
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: IO-U12

Shift loop reads exons[iex+segEx+1] for iex<nExons: past nExons, can exceed MAX_N_EXONS (O12).

**Checked:** source.
**star-rs:** Loop bounded.

### STAR-B052: Long SAM attributes overflow a 10000-byte buffer
- Type: memory
- Effect: memory-write
- Trigger: option
- Input: user
- Severity: medium
- Security: possible
- Evidence: read
- Location: ReadAlign_alignBAM.cpp:107,484-486
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: IO-U13

SAM-input attributes written into `char attrOutArray[10000]` without bound: stack overflow for > ~10 KB of attributes (O13).

**Checked:** source.
**star-rs:** Buffer grown on demand.

### STAR-B053: Missing final newline glues the next file marker to the last read
- Type: logic
- Effect: rejects-valid
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: Parameters_openReadsFiles.cpp (script)
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: IO-U14, R2M-U7

Multi-file input without trailing newline: `echo FILE i` output is glued to the last line of the previous file.

**Checked:** source.
**star-rs:** Newline inserted between files, with and without `--readFilesCommand`. The command is run once per file,
and star-rs writes the markers itself. STAR runs one script for all files; a command that changes the shell for the
following files (such as a counter in a variable, or `exit`) therefore acts on its own file only.

**Duplicate.** Also listed as R2M-U7 (found again by another audit stream), at docs: IO-U14: IO-U14 ("missing final newline glued to the FILE marker") is fixed only for the built-in multi-file reader; with `--readFilesCommand` the shell script `echo FILE i` still glues the marker to the last line (same as upstream: "quality string length is not equal..." exit 104). Checked: binary (audit2 a2-10). star-rs: Fixed here as well, see above.

### STAR-B054: Integer BAM tags outside 32 bits are truncated silently
- Type: integer
- Effect: wrong-result
- Trigger: unknown
- Input: user
- Severity: unknown
- Security: no
- Evidence: read
- Location: BAMfunctions.h:43-70 (bamAttrArrayWriteInt)
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: U-B1

Range check `!(x>=-2147483647)` inside the int32 branch is dead code; values beyond int32/uint32 are truncated silently.

**Checked:** source.
**star-rs:** Smallest-type selection identical; out-of-range -> Err.

### STAR-B055: Sort bins are set from an uninitialized value if no read mapped first
- Type: uninitialized
- Effect: none
- Trigger: option
- Input: user
- Severity: low
- Security: no
- Evidence: read
- Location: BAMoutput.cpp:118-165 (coordBins)
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: U-B2

With zero records in the first buffer, startPos array is uninitialised and bin boundaries are garbage.

**Checked:** source.
**star-rs:** No bins decided from empty input (F3); sorted output still correct.

Reading the code, all boundaries then get the same value, so the bins are uneven but the sorted output should still be correct.

### STAR-B056: CIGAR with only soft clips writes before the output array
- Type: integer
- Effect: memory-write
- Trigger: malformed-file
- Input: user
- Severity: high
- Security: possible
- Evidence: read
- Location: bamRemoveDuplicates.cpp:43-60 (funCigarExtendS)
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: U-B3

CIGAR consisting only of S (or S..S) underflows n1 and writes cout[-1]/cout[0xFFFFFFFE].

**Checked:** source.
**star-rs:** Err "CIGAR contains only soft-clipping".

### STAR-B057: Duplicate search compares bases outside of the record
- Type: memory
- Effect: memory-read
- Trigger: option
- Input: user
- Severity: medium
- Security: possible
- Evidence: read
- Location: bamRemoveDuplicates.cpp:90-110
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: U-B4

Sequence compare reads past the record (reverse strand `pa2[5]-mate2basesN` underflow, unequal lengths).

**Checked:** source.
**star-rs:** Bounded reads (out of range = 0), wrapping start.

### STAR-B058: CIGAR with more than 100 operations overflows a fixed array
- Type: memory
- Effect: memory-write
- Trigger: option
- Input: user
- Severity: medium
- Security: possible
- Evidence: read
- Location: bamRemoveDuplicates.cpp:45
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: U-B5

CIGAR copied into uint32 cigar[100] without length check.

**Checked:** source.
**star-rs:** Err for > 100 operations.

### STAR-B059: Projection to transcripts reads the exon after the last one
- Type: memory
- Effect: memory-read
- Trigger: option
- Input: user
- Severity: medium
- Security: possible
- Evidence: read
- Location: Transcriptome_quantAlign.cpp:40-60
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: U-B6

exSE1[2*ex1+2] read past the transcript's exons for the last exon.

**Checked:** source.
**star-rs:** Guarded (`ex1+1 < exN1`).

### STAR-B060: Block to the left of a transcript gives a wild exon index
- Type: integer
- Effect: memory-read
- Trigger: option
- Input: user
- Severity: medium
- Security: possible
- Evidence: read
- Location: Transcriptome_classifyAlign.cpp:93-130
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: U-B7

Block left of trS1 wraps; binarySearch1 returns -1 and exSE1[...] is a wild read.

**Checked:** source.
**star-rs:** Returns -1 (not consistent with transcript).

### STAR-B061: Read names above 254 characters give an invalid BAM file
- Type: integer
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: ReadAlign_alignBAM.cpp (l_read_name)
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: U-B8

Read names > 254 chars overflow the 8-bit l_read_name, corrupt BAM.

**Checked:** source.
**star-rs:** Err.

### STAR-B062: VCF fields are read across line ends
- Type: validation
- Effect: wrong-result
- Trigger: malformed-file
- Input: database
- Severity: medium
- Security: no
- Evidence: read
- Location: Variation.cpp:33-38 (scanVCF)
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: U-B9

Tokens are read across lines: a VCF without a sample column swallows the next line.

**Checked:** source.
**star-rs:** Per-line parsing, Err for bad allele index.

Split from U-B9, which also covered the allele number. star-rs parses each line by itself.

### STAR-B063: Allele number beyond the ALT list aborts
- Type: validation
- Effect: crash
- Trigger: malformed-file
- Input: database
- Severity: medium
- Security: no
- Evidence: read
- Location: Variation.cpp:53-64, scanVCF
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: U-B9

An allele index beyond ALT throws `out_of_range` (abort).

**Checked:** source.
**star-rs:** Per-line parsing, Err for bad allele index.

Split from U-B9. star-rs returns an error for a bad allele index.

### STAR-B064: BAM sorting waits forever for memory
- Type: resource
- Effect: hang
- Trigger: rare-valid-input
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: bamSortByCoordinate.cpp:61-69, bamSortByCoordinate
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: U-B10

Waiting for RAM that is never freed when a single bin exceeds limitBAMsortRAM (infinite wait).

**Checked:** source.
**star-rs:** n/a (in-memory sort).

Correction from reading the source during conversion: a bin larger than `limitBAMsortRAM` is refused beforehand (bamSortByCoordinate.cpp:26), so the endless wait needs a bin of exactly the limit. The remark "in-memory sort" is outdated; star-rs now sorts bins from disk and gives an error if a bin reaches the limit.

### STAR-B065: Signal calculation trusts reference numbers and positions in the BAM file
- Type: memory
- Effect: memory-write
- Trigger: malformed-file
- Input: user
- Severity: high
- Security: possible
- Evidence: read
- Location: signalFromBAM.cpp:20,83,116,160-200
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: U-B11

target_name/target_len indexed by unchecked tid; read1_5p no bounds check; `--aG` at 0; uint32 sigN*chrLen overflow.

**Checked:** source.
**star-rs:** Err for bad tid/position, u64 indices.

Positions are used to increment elements of the signal array, so this writes as well as reads. The 32-bit overflow is a separate cause, see STAR-B012 (U12).

### STAR-B066: Which duplicate pair is kept depends on the platform's `qsort`
- Type: portability
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: bamRemoveDuplicates.cpp:206-207, funCompareCoordFlagCigarSeq
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: U-B13, R2OUT-U2

Tie order of identical pairs with equal AS depends on platform qsort (glibc vs macOS give different kept pair).

**Checked:** binary (macOS) vs source.
**star-rs:** Stable sort (glibc-like).

**Duplicate.** Also listed as R2OUT-U2 (found again by another audit stream), at bamRemoveDuplicates.cpp:206-207: which pair of an identical duplicate group stays unmarked depends on the platform qsort tie order (funCompareCoordFlagCigarSeq ties). Checked: binary (1884/111200 records differ vs macOS binary). star-rs: deterministic order, unchanged from round 1.

### STAR-B067: Barcode correction flips the wrong base from position 16 on
- Type: integer
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: SoloReadBarcode_getCBandUMI.cpp:50-53, 69-71
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: SOLO-U1

`uint32 jj << (2*pos)` is UB for CB position >= 16: 1MM / N rescue flips the wrong base for cbL 17..31.

**Checked:** source. Audit note: audit4 S15.
**star-rs:** u64 shifts (correct); differs from C++ for cbL > 16.

### STAR-B068: Whitelist barcodes with N are kept as A
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: database
- Severity: medium
- Security: no
- Evidence: read
- Location: ParametersSolo.cpp:323, 378
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: SOLO-U2

`if (convertNuclStrToInt64(...))` treats posN=-1 as true: whitelist entries with N are kept (N->A) except an N at position 0.

**Checked:** source. Audit note: audit4 S16.
**star-rs:** Every whitelist entry containing N is dropped (intended).

### STAR-B069: SAM record without attributes causes an out-of-bounds write
- Type: integer
- Effect: memory-write
- Trigger: malformed-file
- Input: user
- Severity: high
- Security: possible
- Evidence: read
- Location: SoloReadBarcode_getCBandUMI.cpp:173-179
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: SOLO-U3

SAM record with no attributes: npos truncated to uint32 and an out-of-bounds write.

**Checked:** source. Audit note: audit4 S17.
**star-rs:** "could not find barcode sequence SAM attribute" fatal error.

### STAR-B070: Complex barcodes: UMI filters are built for length 0
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: SoloReadBarcode.cpp:16-21, ParametersSolo.cpp:300
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: SOLO-U4

CB_UMI_Complex: homopolymer UMIs and umiMaskLow built from umiL=0, so only poly-A UMIs are filtered and the 1MM graph collapse uses mask 0.

**Checked:** source. Audit note: audit4 S18.
**star-rs:** Built once the UMI length is known (first read, shared across chunks).

### STAR-B071: An exact barcode hides an earlier corrected one
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: SoloReadBarcode_getCBandUMI.cpp:382
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: SOLO-U5

EditDist_2 resets cbMatch for every barcode, so a later exact barcode hides an earlier corrected one (counted as exact).

**Checked:** source. Audit note: audit4 S19.
**star-rs:** cbMatch reset once before the loop, max kept.

### STAR-B072: Exact search in an empty list reads before it
- Type: memory
- Effect: memory-read
- Trigger: option
- Input: database
- Severity: medium
- Security: possible
- Evidence: read
- Location: serviceFuns.cpp:300
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: SOLO-U6

binarySearchExact reads X[N-1] for N=0.

**Checked:** source. Audit note: audit4 S20.
**star-rs:** guarded.

### STAR-B073: Complex UMIs above 16 bases collide silently
- Type: integer
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: SoloCommon.h:9, SoloReadFeature_inputRecords.cpp:54
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: SOLO-U7

CB_UMI_Complex has no umiL<=16 check; UMIs are packed into uint32 and silently collide.

**Checked:** source. Audit note: audit4 S21.
**star-rs:** Fatal "UMI length is too long" for complex UMIs > 16 bases (same message as --soloUMIlen).

### STAR-B074: Product of whitelist sizes wraps at 32 bits
- Type: integer
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: ParametersSolo.cpp:389
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: SOLO-U8

`cbWLsize *= totalSize` wraps for whitelist products > 2^32.

**Checked:** source. Audit note: audit4 S22.
**star-rs:** Fatal parameter error (checked_mul).

### STAR-B075: Barcode reaching the read end is accepted although truncated
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: SoloBarcode_extractBarcode.cpp, SoloBarcode::extractBarcode
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: SOLO-U9

Accepts pos[1]==seq.length() (off by one) and returns a truncated barcode.

**Checked:** source. Audit note: audit4 S8.
**star-rs:** Rejected (-11/-22 "no CB/UMI"), no truncated barcodes.

### STAR-B076: Gap in whitelist barcode lengths indexes an empty list
- Type: memory
- Effect: memory-read
- Trigger: option
- Input: database
- Severity: medium
- Security: possible
- Evidence: read
- Location: ParametersSolo.cpp:512-519, complexWLstrings
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: SOLO-U10

`if` instead of `while`: a gap in whitelist lengths indexes an empty bucket (OOB).

**Checked:** source. Audit note: audit4 S9.
**star-rs:** Empty buckets skipped.

### STAR-B077: SmartSeq without enough read groups reads past the barcode list
- Type: memory
- Effect: memory-read
- Trigger: invalid-option
- Input: option
- Severity: low
- Security: no
- Evidence: read
- Location: ParametersSolo.cpp
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: SOLO-U11

SmartSeq without enough --outSAMattrRGline: cbWLstr indexed past its end.

**Checked:** source. Audit note: audit4 S10.
**star-rs:** Fatal parameter error.

### STAR-B078: Multimapper matrices are garbled with two or more `--soloUMIdedup` types
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: SoloFeature_collapseUMIall.cpp:512-531
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: SOLO-U12

`countMatMult.i += s` inside the dedup loop: with >= 2 --soloUMIdedup types the multimapper matrices are garbled.

**Checked:** source; reproduced in Rust before the fix (duplicated-gene fixture). Audit note: audit5 S-17.
**star-rs:** One s-sized block per gene (intended).

### STAR-B079: Recount after a restart reads the wrong field
- Type: logic
- Effect: none
- Trigger: unknown
- Input: option
- Severity: low
- Security: no
- Evidence: read
- Location: SoloFeature_sumThreads.cpp:61-77
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: SOLO-U13

runRestart recount reads gene/cbMatch instead of the CB; -1 records write cbReadCount[2^64-1].

**Checked:** source (branch unreachable: runRestart.type is never set). Audit note: audit5 S-18.
**star-rs:** Parses the CB field per record layout.

The code is wrong but cannot be reached, hence the effect `none`.

### STAR-B080: SmartSeq with `--soloCellReadStats Standard` misreads its records
- Type: memory
- Effect: memory-read
- Trigger: option
- Input: user
- Severity: medium
- Security: possible
- Evidence: read
- Location: SoloFeature_redistributeReadsByCB.cpp:65-68, SoloFeature_countSmartSeq.cpp:64
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: SOLO-U14

SmartSeq + --soloCellReadStats Standard: records carry iRead/flag but are parsed without them, indCBwl[huge] OOB.

**Checked:** source; Rust panicked identically before the fix. Audit note: audit5 S-19.
**star-rs:** Layout from readIndexYes, -1 records skipped.

### STAR-B081: EmptyDrops candidate scan has no upper bound
- Type: memory
- Effect: memory-read
- Trigger: option
- Input: user
- Severity: medium
- Security: possible
- Evidence: read
- Location: SoloFeature_emptyDrops_CR.cpp:118-126
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: SOLO-U15

The candidate scan has no bound and reads past `indCount`.

**Checked:** source. Audit note: audit5 S-20.
**star-rs:** bounded; "number of candidate cells=0" logged.

Split from SOLO-U15, which also covered the wrap of `iCandLast`.

### STAR-B082: EmptyDrops candidate index wraps when there is no candidate
- Type: memory
- Effect: memory-read
- Trigger: unknown
- Input: user
- Severity: unknown
- Security: possible
- Evidence: read
- Location: SoloFeature_emptyDrops_CR.cpp:127-132
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: SOLO-U15

`iCandFirst=0` with no candidate wraps `iCandLast`, so the check for "no candidates" does not fire.

**Checked:** source. Audit note: audit5 S-20.
**star-rs:** bounded; "number of candidate cells=0" logged.

Split from SOLO-U15. Whether real data can give `iCandFirst=0` at this point was not established.

### STAR-B083: EM for multimapping UMIs divides by zero
- Type: numeric
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: SoloFeature_collapseUMIall.cpp:470
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: SOLO-U16

EM normalisation divides by zero -> NaN.

**Checked:** source. Audit note: audit5 S-21.
**star-rs:** UMI skipped.

### STAR-B084: Median of an empty list is read in cell filtering
- Type: memory
- Effect: memory-read
- Trigger: option
- Input: user
- Severity: medium
- Security: possible
- Evidence: read
- Location: SoloFeature_cellFiltering.cpp:123-125
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: SOLO-U17

Median of an empty vector.

**Checked:** source. Audit note: audit5 S-22.
**star-rs:** 0.

### STAR-B085: Maximum of an empty cluster list is read
- Type: memory
- Effect: memory-read
- Trigger: option
- Input: user
- Severity: medium
- Security: possible
- Evidence: read
- Location: SoloFeature_quantTranscript.cpp:328
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: SOLO-U18

`*max_element` of empty `clusterInd`.

**Checked:** source. Audit note: audit5 S-23.
**star-rs:** 0.

### STAR-B086: Ambient profile is undefined with fewer than five distinct counts
- Type: uninitialized
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: SimpleGoodTuring/sgt.h analyse() + SoloFeature_emptyDrops_CR.cpp:84-92
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: SOLO-U19

< 5 distinct ambient frequencies: analyse() returns false, PZero uninitialized, ambient profile undefined.

**Checked:** source. Audit note: audit5 S-12.
**star-rs:** EmptyDrops_CR skipped with a log line, simple filtering result kept.

### STAR-B087: Last cell of a loaded matrix is ignored
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: SoloFeature_loadRawMatrix.cpp:110-122
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: SOLO-U20

nCB starts at (uint32)-1 and ends as the last cell index, i.e. one less than the number of cells: the last cell of a loaded raw matrix never takes part in --runMode soloCellFiltering.

**Checked:** source.
**star-rs:** nCB = number of cells.

### STAR-B088: `TopCells N` keeps N+1 cells
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: SoloFeature_cellFiltering.cpp:50
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: SOLO-U21

TopCells N uses nUMIperCBsorted[min(nCB-1,N)] with >=, keeping N+1 cells (plus ties).

**Checked:** source.
**star-rs:** Keeps the top N cells (index N-1), as documented.

Decision D5: confirmed with the upstream binary in `--runMode soloCellFiltering` (11 cells for `TopCells 10`, 10 in star-rs). The old table said "source" only.

### STAR-B089: Gene and cell numbers in a loaded matrix are not checked
- Type: validation
- Effect: memory-write
- Trigger: malformed-file
- Input: user
- Severity: high
- Security: possible
- Evidence: read
- Location: SoloFeature_loadRawMatrix.cpp:70-80
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: SOLO-U22

0-based / out-of-range indices wrap and index out of bounds; NaN/huge counts UB.

**Checked:** source. Audit note: audit5 S-25.
**star-rs:** Fatal INPUT FILE error.

Later code writes `geneDetected[gene]` with the unchecked number (SoloFeature_cellFiltering.cpp:101), so this can write as well as read.

### STAR-B090: Velocyto without Gene uses feature index -1
- Type: memory
- Effect: memory-read
- Trigger: invalid-option
- Input: option
- Severity: low
- Security: no
- Evidence: read
- Location: SoloFeature_cellFiltering.cpp:20 / SoloFeature_processRecords (Velocyto)
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: SOLO-U23

--soloFeatures Velocyto without Gene indexes soloFeatAll[featureInd[Gene] = -1].

**Checked:** source.
**star-rs:** Fatal parameter error "Velocyto requires --soloFeatures Gene".

### STAR-B091: Count matrix indices wrap at 32 bits
- Type: integer
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: SoloFeature_countCBgeneUMI.cpp:15-16 (and uint32 indices)
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: SOLO-U24

countCellGeneUMIindex / countMatMult.i are uint32 and wrap for > ~2.1e9 entries.

**Checked:** source. Audit note: audit5 S-24.
**star-rs:** Checked growth, fatal error instead of wrapping (indices not widened).

### STAR-B092: Transcript of length 0 underflows an index
- Type: integer
- Effect: memory-read
- Trigger: malformed-file
- Input: database
- Severity: medium
- Security: possible
- Evidence: read
- Location: SoloFeature_quantTranscript.cpp:84
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: SOLO-U25

trLen-1 underflows for trLen=0.

**Checked:** source.
**star-rs:** Guarded (trLen > 0).

### STAR-B093: `rB` tag uses a transcript number to look up a chromosome
- Type: memory
- Effect: memory-read
- Trigger: option
- Input: user
- Severity: medium
- Security: possible
- Evidence: read
- Location: ReadAlign_alignBAM.cpp:335-343
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: R2OUT-U1

rB with --quantMode TranscriptomeSAM: `genOut.chrStart[trOut.Chr]` indexes chromosome starts with a transcript index (out of bounds when nTr > nChr; garbage values otherwise).

**Checked:** source (upstream mac binary cannot run --quantMode, STAR-B001 (U01)).
**star-rs:** Transcriptomic records use chrStart 0 (transcript coordinates), no panic.

### STAR-B094: Barcode read is counted as a mate in chimeric CIGARs
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: ReadAlign_outputTranscriptCIGARp.cpp:11
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: R2SOLO-U1 (a2-3)

`if (P.readFilesIn.size()>1) leftMate=trOut.Str;` counts the solo barcode read as a mate; for CB_UMI_Simple/Complex + `--chimOutType Junctions` (old chimeric detection) reverse-strand segments use readLengthOriginal[1] (barcode read length): wrapped soft clips (`...18446744073709551603S`) or wrong leading clips in Chimeric.out.junction.

**Checked:** source (upstream binary cannot run solo, STAR-B001 (U01)); star-rs debug panic reproduced before fix.
**star-rs:** Uses the read's mate count (P.readNmates): CIGARs equal the same reads mapped without solo (and equal upstream non-solo output, binary-checked); remaining subtractions in transcript_generate_cigar_p are wrapping (no panic).

### STAR-B095: Chimeric junctions get the barcode of the previous read
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: ReadAlign_oneRead.cpp:95-111 / ReadAlign_outputAlignments.cpp:48 / ChimericAlign_chimericJunctionOutput.cpp:21
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: R2SOLO-U2 (a2-4)

chimericDetection runs before getCBandUMI, so the CB/UMI columns of Chimeric.out.junction (chimMultimapNmax>0) print the previous read's barcode (empty for the first read).

**Checked:** source; star-rs reproduction (c1 got c0's CB).
**star-rs:** Barcode of the current read is extracted on a scratch SoloReadBarcode before chimeric detection (Barcodes.stats unchanged, test-checked).

### STAR-B096: `MultiGeneUMI_All` does not filter UMIs of unique genes
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: SoloFeature_collapseUMIall.cpp:79-90, :107
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: R2SOLO-U3 (a5-5)

`--soloUMIfiltering MultiGeneUMI_All` zeroes umiGeneMapCount but the exact-collapse filter tests only `MultiGeneUMI`, so multigene UMIs stay counted in every unique gene; contradicts parametersDefault:890 / CHANGES.md ("remove all UMIs that map to more than one gene").

**Checked:** source + star-rs run.
**star-rs:** Documented behaviour: filter applies for MultiGeneUMI or MultiGeneUMI_All, so such UMIs are removed from all genes.

### STAR-B097: Unknown barcodes in the cluster file are assigned to another cell
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: SoloFeature_quantTranscript.cpp:27-30
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: R2SOLO-U4 (a5-6)

Cluster-file CB lookup uses lower_bound and checks only `cb1ind < cbWL.size()`: an unknown CB is assigned to the next larger whitelist CB's cell; N-containing CBs (convertNuclStrToInt64 not -1) are also accepted.

**Checked:** source.
**star-rs:** CB accepted only when convertible and equal to the whitelist entry; otherwise the existing "cluster CB sequence not present in whitelist and is ignored" warning.

### STAR-B098: Distance distribution is NaN if no read was counted
- Type: numeric
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: SoloFeature_quantTranscript.cpp (transcriptEndDistanceDistribution)
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: R2SOLO-U5

Divides by the total unconditionally; with no counted reads output is -nan.

**Checked:** source.
**star-rs:** The distribution is 0 at every distance if nothing was counted. `matrix.mtx` is as in STAR: it has no
entries then, as abundances cannot be estimated without a distribution.

### STAR-B099: Minus-strand transcripts are read before the reverse strand exists
- Type: memory
- Effect: memory-read
- Trigger: option
- Input: database
- Severity: medium
- Security: possible
- Evidence: reproduced
- Location: GTF_superTranscript.cpp:11-103 called from Genome_genomeGenerate.cpp:160 (reverse strand filled only at :181)
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: not-applicable
- Old ID: R2M-U1

`--genomeType Transcriptome/SuperTranscriptome`: (super)transcript sequences of minus-strand transcripts are read from `G[2*nGenome-1-x]` before the reverse complement is written, i.e. from padding/uninitialized memory, and `numToCharConverter[5]` indexes past its 5-element array. transcriptSequences.fasta, Genome and SA contain garbage for those transcripts; exit 0.

**Checked:** binary (audit2 a3 st1/st2).
**star-rs:** genomeGenerate with --genomeType other than Full fails fast: "--genomeType X is not supported in star-rs" (mapping to SuperTranscriptome was already refused, CORE-D7). The fasta writer no longer indexes out of bounds.

`--genomeType` other than Full is not implemented in star-rs.

### STAR-B100: A blank line ends all input, also later files
- Type: logic
- Effect: false-success
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: ReadAlignChunk_processChunks.cpp:192-194
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: R2M-U2

A blank line (or a line starting with a space) at a record start is treated as the end of ALL input: with a trailing blank line in file 1 of a comma-separated list (built-in cat or --readFilesCommand), all later files are silently dropped, exit 0.

**Checked:** binary: `blank_end.fq,r.fq` -> 63 instead of 126 input reads.
**star-rs:** Whitespace-only lines at the end of a file are skipped and reading continues with the next file; a blank line followed by more reads in the same file is a fatal error (exit 104); a line starting with a space that has content is a fatal error. A trailing blank line of the last file logs the same two "end of input stream, nextChar=10" lines as upstream.

### STAR-B101: Junction with start 0 or end before start reads outside the genome
- Type: integer
- Effect: memory-read
- Trigger: malformed-file
- Input: database
- Severity: medium
- Security: possible
- Evidence: reproduced
- Location: sjdbPrepare.cpp:95-97 (via sjdbLoadFromFiles)
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: R2M-U5

A `--sjdbFileChrStartEnd` junction with start 0 (or end < start) wraps in uint arithmetic; on the - strand the shifted coordinate reads outside the genome.

**Checked:** binary: `chr1 0 100 -` -> segfault, exit 139 (audit2 a3-6).
**star-rs:** Such junctions are skipped with a "!!!!! WARNING: ... will skip this junction" (Log.out and stderr), like invalid GTF exons (CORE-D11).

### STAR-B102: Order of equal junctions and exons depends on the platform's `qsort`
- Type: portability
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: database
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: GTF_transcriptGeneSJ.cpp, sjdbPrepare.cpp (`qsort` with funCompareUint2)
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: R2M-U6

Sort ties (equal first two keys) are ordered by the platform qsort: glibc's (merge sort for these sizes) is stable, macOS's is not; glibc >= 2.37 qsort is introsort and no longer guaranteed stable either. Same-start exons of one transcript and same-coordinate junctions on opposite strands can therefore give platform-dependent transcriptInfo/sjdbList/Genome.

**Checked:** binary (macOS) vs source (audit2 a3-7, m3).
**star-rs:** Stable sort (matches glibc < 2.37 builds); see decision R2M-D6.

### STAR-B103: `--outStd BAM_SortedByCoordinate` with `--outWigType` reads standard input
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: Parameters.cpp:643, STAR.cpp:282
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: R3THR-U1

With `--outStd BAM_SortedByCoordinate`, outBAMfileCoordName is "-", and `--outWigType` then makes signalFromBAM open "-" (stdin) instead of the sorted BAM that went to stdout.

**Checked:** code-read.
**star-rs:** Exits 102 before mapping with a PARAMETERS error naming the two options.

### STAR-B104: Output order depends on thread timing
- Type: nondeterminism
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: ReadAlignChunk_processChunks.cpp (mutexInRead / chunkOutBAM writes), BAMoutput.cpp coordBins
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: R3THR-U2

With runThreadN>1 the record order of Aligned.out.sam/bam, the sorted-BAM bin boundaries and the solo CB String indices depend on thread timing (nondeterministic output).

**Checked:** code-read.
**star-rs:** deterministic: static round robin, outputs committed in chunk order, run-wide decisions made by the first chunk in input order (R3THR-D1/D2/D5).

### STAR-B105: Window data leaks between reads when the window limit is reached
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: ReadAlign_createExtendWindowsWithAlign.cpp:65-72, ReadAlign_stitchPieces.cpp:113-115
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: R3PERF-U1 (a1-2)

When a read reaches `--alignWindowsPerReadNmax`, `wB[aBin]=iWin=nW` is recorded before `nW` is capped. Later aligns in that bin go to window slot `alignWindowsPerReadNmax-1`, whose nWA/WA/WALrec/nWAP are never re-initialized, so they persist across reads. Mapping then depends on the earlier reads of the same thread (e.g. `--alignWindowsPerReadNmax 3`: r47 is unmapped after r44-r46 and maps as 7S19M4D74M alone). The comment says "do not record".

**Checked:** binary (audit a1, upstream N=1/N=3 vs star-rs N=1/N=3).

**star-rs:** The bin is reset before TOO_MANY_WINDOWS is returned, so a read no longer depends on earlier reads or on the number of threads (test `reads_at_the_window_limit_do_not_depend_on_earlier_reads`). Only reads that reach the limit (10,000 windows by default) can differ from upstream.

### STAR-B106: Missing `--inputBAMfile` dereferences a null pointer
- Type: error-handling
- Effect: crash
- Trigger: environment
- Input: local
- Severity: medium
- Security: no
- Evidence: read
- Location: signalFromBAM.cpp:13
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: R3PERF-U2 (a6-5)

`bgzf_open` result is not checked: `--runMode inputAlignmentsFromBAM --outWigType ...` with a missing --inputBAMfile dereferences NULL.

**Checked:** code-read.
**star-rs:** STAR-style "could not open --inputBAMfile" error, exit 102.

### STAR-B107: `--soloCBtype String` with FASTQ input reads an empty vector
- Type: validation
- Effect: memory-read
- Trigger: invalid-option
- Input: option
- Severity: low
- Security: no
- Evidence: reproduced
- Location: ParametersSolo.cpp:98-108, SoloReadBarcode_getCBandUMI.cpp:279
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: R3SOLO-U1

FASTQ input with `--soloCBtype String` is accepted at parameter time; getCBandUMI then reads `bStrings[0]` from an empty vector.

**Checked:** binary: segfault, rc=139 after "started mapping" (audit3 a4-5, d/fsc, d/fsr).
**star-rs:** Exits 102 before mapping: "EXITING because of fatal PARAMETERS error: --soloCBtype String requires --readFilesType SAM and two attributes ..." (parameters_solo.rs).

### STAR-B108: Transcript3p EM divides by zero
- Type: numeric
- Effect: wrong-result
- Trigger: unknown
- Input: user
- Severity: unknown
- Security: no
- Evidence: read
- Location: SoloFeature_quantTranscript.cpp:239, :287
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: R3SOLO-U2

Transcript3p EM divides by denom1 / norm1 without a zero check; 0/0 gives NaN that spreads through the cluster, which is then dropped from matrix.mtx.

**Checked:** source (audit3 a5-6; not reachable with real data).
**star-rs:** guarded: the zero terms are skipped, values stay finite (R3SOLO-D5).

### STAR-B109: FASTQ reads above 650 bases give a misleading error
- Type: error-handling
- Effect: cosmetic
- Trigger: rare-valid-input
- Input: user
- Severity: low
- Security: no
- Evidence: reproduced
- Location: readLoad.cpp:30-64
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: R4CORE-U1

FASTQ read longer than DEF_readSeqLengthMax=650: `getline(Seq, 651)` sets failbit, Lread=649, the quality getline then fails and upstream reports "quality string length is not equal to sequence length" with a truncated sequence (FASTQ counterpart of STAR-B041 (IO-U2)). Both exit 104.

**Checked:** binary (audit4 a2-2, o/E_long, N=1 and N=3).
**star-rs:** "Lread>=... while DEF_readSeqLengthMax=650" (the intended message), exit 104.

Both programs refuse the read; only the message is wrong.

### STAR-B110: EM progress lines are mixed into SAM or BAM output on stdout
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: SoloFeature_quantTranscript.cpp:273
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: R4CORE-U2

Transcript3p EM iteration lines are written with plain `cout`, not `P.inOut->logStdOut`, so with --outStd SAM / BAM_Unsorted / BAM_SortedByCoordinate they are interleaved into the SAM/BAM data stream on stdout and corrupt it.

**Checked:** source + run (audit4 a5-2).
**star-rs:** Lines go to the stdout log (Log.std.out when --outStd is not Log), the data stream stays clean.

### STAR-B111: Without a whitelist, barcode lists of different features are mixed up
- Type: logic
- Effect: memory-read
- Trigger: option
- Input: user
- Severity: medium
- Security: possible
- Evidence: read
- Location: SoloFeature_sumThreads.cpp:20-46, SoloFeature_addBAMtags.cpp:14, SoloFeature_countVelocyto.cpp:33-40, ParametersSolo.cpp:423, Solo.cpp:81-86, BAMbinSortByCoordinate.cpp:71
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: R4SOLO-U1 (a4-1)

With `--soloCBwhitelist None` (Sequence or String CB) every feature redefines the global `pSolo.cbWL/cbWLstr` from its own cbReadCountMap (features run in type order SJ, GeneFull*, Gene, VelocytoSimple, Velocyto). (1) Sorted-BAM CB tags look up `cbWLstr[readInfo.cb]`, where readInfo.cb indexes the samAttrFeature's (first listed feature's) list but cbWLstr is the last processed feature's list: wrong CB strings, and an index past the end of cbWLstr (UB) when the last list is shorter. Triggers e.g. `--soloFeatures GeneFull Gene`, `Gene Velocyto` with CB/UB in --outSAMattributes. (2) countVelocyto maps Gene's readInfo.cb through Velocyto's own `indCBwl` (built on Velocyto's list): the spliced/unspliced/ambiguous counts go to the wrong columns of Velocyto's barcodes.tsv, and indCBwl can be indexed past its end. With a whitelist all features share one list and both are correct.

**Checked:** source; run in star-rs before the fix (audit4 a4, feat_* cases: 6340/7901 sorted-BAM records with CB != CR for String `Gene Velocyto`, 6476/7901 for Sequence `GeneFull Gene`).
**star-rs:** Fixed (R4SOLO-D1): the BAM tags use the samAttrFeature's own list (kept when that feature finishes), Velocyto counts on Gene's list, so Velocyto/raw/barcodes.tsv equals Gene/raw/barcodes.tsv and the Velocyto matrices equal those of a run with an Exact whitelist of the same barcodes. Runs with a whitelist, and `Gene SJ` / `Gene GeneFull` without one, are byte-identical to before.

### STAR-B112: Duplicate `--soloFeatures` entries give empty or inconsistent matrices
- Type: validation
- Effect: wrong-result
- Trigger: invalid-option
- Input: option
- Severity: low
- Security: no
- Evidence: reproduced
- Location: ParametersSolo.cpp:210-236, SoloFeature_sumThreads.cpp:16
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: R5-U1

Duplicate `--soloFeatures` entries are accepted; all copies read `readFeat[featureInd[type]]` (the last index), so e.g. `SJ SJ` writes empty matrices and the copies' stats are inconsistent.

**Checked:** binary (SJ SJ, audit5/a4) + source.
**star-rs:** Parameter error, exit 102 (R5-D3).

### STAR-B113: VelocytoSimple writes 4294967295 features in the matrix header
- Type: integer
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: SoloFeature.cpp:25
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: R5-U2

VelocytoSimple sets uint32 `featuresNumber = -1`, so matrix.mtx headers print 4294967295.

**Checked:** source.
**star-rs:** Header has the number of genes, as for Gene and Velocyto, which is the number of lines in features.tsv.
With VelocytoSimple as the only feature no genes are loaded: features.tsv is empty and the header says 0 (see STAR-B114).

Split from R5-U2, which also covered `Trans.nGe`.

### STAR-B114: Gene count is uninitialized with VelocytoSimple as the only feature
- Type: uninitialized
- Effect: unknown
- Trigger: option
- Input: option
- Severity: unknown
- Security: no
- Evidence: read
- Location: SoloFeature.h:40; Transcriptome.cpp:19
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: R5-U2

With VelocytoSimple as the only feature, `Trans.nGe` is uninitialized when features.tsv is written.

**Checked:** source.
**star-rs:** No genes are loaded: features.tsv is empty, and the matrix header says 0 features.

Split from R5-U2.

### STAR-B115: A five-field GTF line silently ends lift-over output
- Type: error-handling
- Effect: false-success
- Trigger: malformed-file
- Input: database
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: Chain.cpp:58 (Chain::liftOverGTF), called from STAR.cpp:109-114
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: R6-U1

`--runMode liftOver`: a GTF line with exactly 5 fields puts the output ofstream into a fail state; that line's newline and every later lifted line are silently dropped, exit 0.

**Checked:** binary (audit6 a1 finding 4, a2-2; audit6/a2/lo).
**star-rs:** All lines are written (not replicated).

### STAR-B116: GTF exons with start 0 or end before start are used
- Type: validation
- Effect: wrong-result
- Trigger: malformed-file
- Input: database
- Severity: medium
- Security: no
- Evidence: read
- Location: GTF.cpp:82-90,154-155, GTF constructor
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: CORE-D11

The coordinates are not checked except against the chromosome end, so the unsigned arithmetic wraps and garbage junctions are built (G20).

**star-rs:** skips the exon with a warning in Log.out, like upstream's own rule for an end past the chromosome.

Also recorded as decision CORE-D11 in docs/DECISIONS.md. STAR-B101 is the same problem for `--sjdbFileChrStartEnd`, in other code.

### STAR-B117: A barcode start outside the read aborts
- Type: validation
- Effect: crash
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: SoloReadBarcode_getCBandUMI.cpp:255-258,313-316
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: SOLO-D7

`substr` is called without a check of the start. If the barcode or UMI starts beyond the end of the read, or with `--soloCBstart 0` or `--soloUMIstart 0`, C++ throws `out_of_range`, which is not caught (S7, S8, S12).

**star-rs:** a start beyond the read length is a fatal error with a message, and start 0 is a parameter error.

Also recorded as decision SOLO-D7 in docs/DECISIONS.md.

### STAR-B118: Read file names are passed to the shell without proper quoting
- Type: injection (CWE-78)
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: possible
- Evidence: read
- Location: Parameters_openReadsFiles.cpp:52,70, Parameters::openReadsFiles
- Upstream: found in b1edc1208d91; latest checked: b1edc1208d91 (2027-01-01); reported: unknown
- Port: fixed

With `--readFilesCommand`, each name from `--readFilesIn` is put without quotes into an `ls -lL` command run by `system`, and in double quotes into a shell script. The shell interprets special characters in both, so a name with spaces fails to be listed, and a name chosen by someone else could contain commands. The risk is greatest where file names come from users, such as a web service. Found by reading; not tested.

**star-rs:** runs no `ls`, and passes the name to the shell as an argument (`"$1"`), so that the command gets it literally.
The command itself is still shell code, as documented. Log.out shows the script as STAR writes it.

**Fix:** open the file without a shell, or pass the name as an argument to the script.
