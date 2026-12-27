# Bugs found in upstream STAR

Bugs in upstream STAR 2.7.11b (`b1edc1208d91`) found while auditing this
translation. star-rs does **not** reproduce these unless stated otherwise.
"Verified" means reproduced with the upstream binary; otherwise the entry is
from reading the source.

Do not report these to the STAR developers on behalf of this project without
checking them against the current upstream release first.

The Mac upstream binary used for verification is the vendored
`STAR/bin/MacOSX_x86_64/STAR` (2.7.11b, run under Rosetta).

## Found by the params stream (round 1)

Verified with `STAR/bin/MacOSX_x86_64/STAR` (2.7.11b) unless marked "source".

| ID | upstream file:line | bug | verified? (binary/source) | star-rs behavior |
|---|---|---|---|---|
| U01 | ParametersGenome.cpp:27 (`transform.outQuant` never reset) | `pGe.transform.outQuant` is left uninitialized, so with the Mac binary every `--quantMode`/STARsolo run takes the "transformed genome" path with an empty `trInfoDir` and dies with `could not open input file /geneInfo.tab` (exit 109). | binary: `--quantMode GeneCounts` -> exit 109 "/geneInfo.tab" | Fixed: `parameters_genome.rs` resets `out_quant=false`; quant runs work. A missing geneInfo.tab now gives the C++ ifstrOpen message/exit 109 with the real path. |
| U02 | Parameters_readFilesInit.cpp + Parameters_openReadsFiles.cpp:7 | With `--readFilesManifest` and one file per mate, `readFilesCommandString` stays "" and openReadsFiles opens `readFilesIn` (default `Read1`) instead of the manifest files. | binary: manifest with one line -> exit 102 "could not open readFilesIn=Read1" | Fixed (pre-existing): manifest files are used; exit 0. |
| U03 | Parameters.cpp:476 | The `--runDirPerm` error prints the uninitialized `runDirPerm` int instead of `runDirPermIn`. | binary: `--runDirPerm Foo` -> "--runDirPerm=33033" | Fixed: prints the user value. |
| U04 | Parameters.cpp:1094-1106 | `--alignEndsProtrude N` (N>0) without a 2nd word: `.at(1)` throws out_of_range -> abort (exit 134); `stoi("abc")` also aborts. | binary: `--alignEndsProtrude 10` -> exit 134 | Clean fatal error, exit 102 ("--alignEndsProtrude 10 requires a second value"); non-numeric first word -> exit 102. |
| U05 | Parameters.cpp:684-690 | `outSJfilter*` / `alignSJstitchMismatchNmax` with fewer than 4 values: `.at(ii)` throws -> abort (exit 134). | binary: `--outSJfilterOverhangMin 30` -> exit 134 | Clean fatal error at parameter time, exit 102 ("--X requires 4 values"). Previously star-rs panicked after mapping (output_sj.rs:96) or silently padded. |
| U06 | ParameterInfo.h `inputOneValue` | No error checking on `>>`: non-numeric -> 0 (`--runThreadN abc` = 0), `2x` -> 2, `1.5` -> 1, quoted numbers -> 0, numeric vectors stop at the first bad token and append 0. | binary (`--clip3pNbases abc` logged as 0; `--outSJfilterOverhangMin 30 12 12 12 abc` logged as `30 12 12 12 0`) | Not replicated: every numeric token must be a valid number (exit 102 otherwise). Only the first token of a scalar is read (trailing tokens/comments ignored, like C++). Unsigned values keep the C++ wrap/saturate semantics (-1 -> max). |
| U07 | Parameters.cpp:1157-1159 | `chunkInSizeBytes = limitIObufferSize[0]/readNends - 2*(DEF_readSeqLengthMax+1) - 2*DEF_readNameLengthMax` wraps for small buffers; C++ then segfaults. | binary: `--limitIObufferSize 1000 1000` -> exit 139 | Clean fatal error, exit 102 ("--limitIObufferSize input buffer is too small"). |
| U08 | Parameters.cpp:908-910 | With `--outStd BAM_Quant` C++ sets `outFileNamePrefix="-"` instead of `outQuantBAMfileName`, so the quant BAM name is empty and later output names start with "-". | source (binary cannot run quantMode, U01) | Fixed (pre-existing): the quant BAM is streamed to stdout, prefix unchanged. |
| U09 | STAR.cpp:109-118 | `--runMode liftOver` calls `exit(0)` inside the loop over `--genomeChainFiles`, so only the first chain file is processed. | source | Fixed (pre-existing): all chain files are processed (GTFliftOver_N.gtf for each). |
| U10 | samHeaders.cpp:47-49 | `stoll` on a malformed length in `<genomeDir>/extraReferences.txt` throws and aborts; a missing SN/LN field is `substr(3)` on a short string (throws). | source | extraReferences.txt is now read (F20); malformed lines give a clean fatal error (exit 105). |
| U11 | Parameters_readFilesInit.cpp:118 | An empty `--readFilesManifest` indexes `readFilesNames[1][0]` of an empty vector (UB). | binary: empty manifest -> exit 139 (segfault) | Clean fatal error, exit 102 ("could not open readFilesIn="). A dedicated "manifest has no entries" message would be nicer (readFilesInit is owned by stream io). |
| U12 | signalFromBAM.cpp:118,160-200 | uint32 `sigN*chrLen` / `aG*sigN` overflow for chromosomes >= 1.07 Gb (stranded), and no bounds check for `read1_5p`. | source | Not changed by this stream (signal_from_bam.rs is outside params ownership; see audit F30). |
| U13 | Parameters.cpp:631-634 | `outBAMcoordNbins=max((uint32)outBAMsortingThreadNactual*3, ...)` wraps for huge `--outBAMsortingThreadN`; a negative value (C++ `int`) also wraps; `new uint64[nbins]` may then allocate tens of GB. | binary: `--outBAMsortingThreadN 2000000000 --outSAMtype BAM SortedByCoordinate` -> exit 109 after trying to open 32761 bin files | Clean fatal error, exit 102 (checked multiply; negative values rejected); the bin array allocation uses `try_reserve` (exit 108 on failure). |
| U14 | Parameters.cpp:213-216 | `limitGenomeGenerateRAM=0` writes the error only to Log.out and calls `exit(1)` (no stderr, exit code 1 instead of 102). | source | Replicated (exit 1, message in Log.out only): harmless and documented behaviour. |
| U15 | Parameters_readSAMheader.cpp:8-16 | Without `--readFilesCommand`, the 2nd pass of `--twopassMode Basic` re-reads the input SAM header and appends the @PG/@CO lines to `samHeaderExtra` a second time (the command branch checks `twoPass.pass2`, this one does not). | source | Not replicated: the input header is collected once. |

## Found by the core stream (round 1)

| ID | upstream file:line | bug | verified? (binary/source) | star-rs behavior |
|---|---|---|---|---|
| CORE-U1 | ReadAlign_stitchPieces.cpp:117, ReadAlign_assignAlignToWindow.cpp:128 | WlastAnchor initialized to -1 (uint max), so last-anchor marking (WA_Anchor=2) never happens (F9) | source | replicated (parity) |
| CORE-U2 | ReadAlign_createExtendWindowsWithAlign.cpp:49 | right-merge scan reads wB[winBinN] (one past end) (F10) | source | bounded |
| CORE-U3 | ReadAlign_storeAligns.cpp:40-51 | PC rows shifted (writes PC[nP]) before the seedPerReadNmax check (F11) | source | checks first, same error |
| CORE-U4 | ReadAlign_peOverlapMergeMap.cpp:104 | memmove into Read1[0] (651 bytes) overflows for long PE reads with mate2 protruding left (F12) | source | buffer grown |
| CORE-U5 | ReadAlign_maxMappableLength2strands.cpp:41-53; ReadAlign_mapOneRead.cpp:65-78 | genomeSAindexStart[-1] when no 1-mer prefix; infinite loop when L==0 (F13) | source | full SA search fallback; loop exits |
| CORE-U6 | ReadAlign_transformGenome.cpp:45 | diploid dedup uses exons[nExons] (stale / OOB at 20 exons) (F14) | source | uses exons[nExons-1] |
| CORE-U7 | ReadAlign_peOverlapMergeMap.cpp:288 | swap(trAll[iW][iTr1],trAll[iW][0]) should use iW1 (F15) | source | swaps in the current window |
| CORE-U8 | ReadAlign_peOverlapMergeMap.cpp:257 | lDel = t.nDel (F16) | source | replicated (parity) |
| CORE-U9 | ReadAlign_mapOneRead.cpp:74 | flagDirMap: Shift+L == splitR[1] should include splitR[0] (F17) | source | replicated (parity) |
| CORE-U10 | Transcript_peOverlapSEtoPE (ReadAlign_peOverlapMergeMap.cpp) | writes exons[-1] when a mate gets no exons; writes exon 21 past MAX_N_EXONS (F3/F4) | source | conversion fails cleanly |
| CORE-U11 | stitchAlignToTranscript.cpp:65-66 | int gGap/rGap truncate gaps >= 2^31 (F22) | source | i64 |
| CORE-U12 | ReadAlign_transformGenome / funPrimaryAlignMark | funPrimaryAlignMark takes std::mt19937 by value, so its draws do not advance the read's RNG (likely unintended) | source | replicated (parity) |
| CORE-U13 | SequenceFuns.cpp:170-193 | convertNucleotidesToNumbersRemoveControls writes R1[jj] (input index) but counts iR1: a control char inside a line shifts bases, leaves a stale byte, writes one past (G15) | binary (identical Genome when replicated) | compact write |
| CORE-U14 | Genome_genomeGenerate.cpp (nSA==0) | all-N/empty FASTA: SA.defineBits(...,0) -> huge allocation, abort (G7) | binary (exit 134) | clean error |
| CORE-U15 | Genome_genomeGenerate.cpp:237-238 | saChunkSize can be 0 -> SIGFPE for tiny genomes with many threads (G8) | binary (exit 136) | guarded (pre-existing) |
| CORE-U16 | sjdbBuildIndex.cpp:224-229, 271-276 | reads Gsj-999 via the sentinel; SAi.writePacked(-1) (G16) | source | guarded (pre-existing) |
| CORE-U17 | insertSeqSA.cpp:111-113 / funCompareUintAndSuffixesMemcmp.cpp | memcmp length gSuffixLengthMax/8 (~2.3e18) past the buffer (G17) | source | bounded compare, padding = 5 |
| CORE-U18 | SuffixArrayFuns.cpp:362-391 | funCalcSAiFromSA with gSAindexNbases > 16: uint128 load reads zeros, negative shift (G18) | source | per-byte (pre-existing); nbases >= 32 refused |
| CORE-U19 | Genome_genomeOutLoad.cpp:57 | convBlocks[nconv-1] with nconv=0 (G19) | source | guarded (dead code; transform output fails fast) |
| CORE-U20 | sjdbLoadFromStream.cpp:5-9 | u2/str1 uninitialized when extraction fails or strand column missing (G20) | source | defaults 0 / '.' (pre-existing) |
| CORE-U21 | Genome.cpp:150-158 | chrName getline(…,1000) stops at names >= 1000 chars (G22) | source | reads full names |
| CORE-U22 | sjdbPrepare.cpp / Genome loadSJDB | junction flanks near genome ends read G[-k] / past end (padding region; defined only because of the padding allocation) (G3) | binary (byte-identical index with padding emulation) | genome_base_padded |

## Found by the io stream (round 1)

| ID | upstream file:line | bug | verified? (binary/source) | star-rs behavior |
|---|---|---|---|---|
| IO-U1 | ReadAlignChunk_processChunks.cpp:122-127 | FASTQ header with one field plus trailing space, or CRLF: `peek()!='\n'` is true for ' '/'\r', so `>> field2` skips the newline and eats the sequence line; record misaligned, "wrong read ID line format" (R9) | binary (exit 104 on CRLF FASTQ) | header parsed per line; maps 10/10 |
| IO-U2 | ReadAlignChunk_processChunks.cpp:178 | FASTA sequence line > DEF_readSeqLengthMax (650): getline sets failbit, rest of input silently dropped, exit 0 (R10) | binary (1 of 3 reads mapped) | whole line read; readLoad fatal "Lread>=..." |
| IO-U3 | ReadAlignChunk_processChunks.cpp:284-294 | fastqReadOneLine: line > 50000 fails, next call has gcount 0 and reads/writes arrIn[-1]/[-2] (OOB); same at EOF of a truncated file (R10/R12) | source | read_until without limit; no OOB; readLoad reports malformed read |
| IO-U4 | readLoad.cpp:31 vs :64 | quality getline limit is one smaller than the sequence limit: a read of exactly 650 bases fails with a misleading quality-length error (R11) | binary | accepted |
| IO-U5 | ReadAlignChunk_processChunks.cpp:22 + fastqReadOneLine | mate files with different read counts: stops at first EOF of either stream with OOB access; extra mate-2 reads silently ignored (R12) | binary (shorter: error; longer: exit 0, reads dropped) | fatal "read files are not consistent" both ways (IO-D2) |
| IO-U6 | readLoad.cpp:19 | `line1str >> readName` into char[DEF_readNameLengthMax] without width: names > 50000 chars overflow the stack buffer before the length check (R13) | source | String + clean "read name is too long" error |
| IO-U7 | ReadAlignChunk_processChunks.cpp:181-183 | final FASTA line without '\n': gcount arithmetic drops the last base | source | last base kept (IO-D5) |
| IO-U8 | ClipMate_clipChunk.cpp:30,49 + findChar | after the last read the loop continues one record past the chunk end (chA1==chArr+chSize is not caught) and writes a clip byte at chArr[chSize+2]; findChar unbounded (R16) | source | `==` end check, bounded scan |
| IO-U9 | ReadAlignChunk_mapChunk.cpp:96-112 | BySJout stage 1: chunkOutSJ1->N compared with chunkOutSJ->Nstore and chunkOutSJ grown instead; chunkOutSJ1 (fixed size) can overflow its heap array (O10) | source | sj1 checked/grown by its own capacity (IO-D7) |
| IO-U10 | ReadAlign_chimericDetectionPEmerged.cpp:19-25 | chimericDetectionOldOutput runs on the PE RA whose chimJ0/chimJ1/chimMotif/chimRepeat were never set for this read (stale values) (O11) | source | seRA's values passed (IO-D6) |
| IO-U11 | ReadAlign_peOverlapMergeMap.cpp:338 | tie-breaker uses `exons[jj]` with jj = mate index (O12) | source | replicated (intent unclear, no memory error) |
| IO-U12 | ReadAlign_peOverlapMergeMap.cpp:350-353 | shift loop reads exons[iex+segEx+1] for iex<nExons: past nExons, can exceed MAX_N_EXONS (O12) | source | loop bounded |
| IO-U13 | ReadAlign_alignBAM.cpp:107,484-486 | SAM-input attributes written into `char attrOutArray[10000]` without bound: stack overflow for > ~10 KB of attributes (O13) | source | buffer grown on demand |
| IO-U14 | Parameters_openReadsFiles.cpp (script) | multi-file input without trailing newline: `echo FILE i` output is glued to the last line of the previous file | source | newline inserted between files |

## Found by the bam stream (round 1)

| ID | upstream file:line | bug | verified? | star-rs behavior |
|---|---|---|---|---|
| U-B1 | BAMfunctions.h:43-70 (bamAttrArrayWriteInt) | range check `!(x>=-2147483647)` inside the int32 branch is dead code; values beyond int32/uint32 are truncated silently | source | smallest-type selection identical; out-of-range -> Err |
| U-B2 | BAMoutput.cpp:118-165 (coordBins) | with zero records in the first buffer, startPos array is uninitialised and bin boundaries are garbage | source | no bins decided from empty input (F3); sorted output still correct |
| U-B3 | bamRemoveDuplicates.cpp:43-60 (funCigarExtendS) | CIGAR consisting only of S (or S..S) underflows n1 and writes cout[-1]/cout[0xFFFFFFFE] | source | Err "CIGAR contains only soft-clipping" |
| U-B4 | bamRemoveDuplicates.cpp:90-110 | sequence compare reads past the record (reverse strand `pa2[5]-mate2basesN` underflow, unequal lengths) | source | bounded reads (out of range = 0), wrapping start |
| U-B5 | bamRemoveDuplicates.cpp:45 | CIGAR copied into uint32 cigar[100] without length check | source | Err for > 100 operations |
| U-B6 | Transcriptome_quantAlign.cpp:40-60 | exSE1[2*ex1+2] read past the transcript's exons for the last exon | source | guarded (`ex1+1 < exN1`) |
| U-B7 | Transcriptome_classifyAlign.cpp:93-130 | block left of trS1 wraps; binarySearch1 returns -1 and exSE1[...] is a wild read | source | returns -1 (not consistent with transcript) |
| U-B8 | ReadAlign_alignBAM.cpp (l_read_name) | read names > 254 chars overflow the 8-bit l_read_name, corrupt BAM | source | Err |
| U-B9 | Variation.cpp:33-38 (scanVCF) | tokens read across lines: VCF without sample column swallows the next line; allele index beyond ALT throws out_of_range (abort) | source | per-line parsing, Err for bad allele index |
| U-B10 | BAMbinSortByCoordinate / limitBAMsortRAM | waiting for RAM that is never freed when a single bin exceeds limitBAMsortRAM (infinite wait) | source | n/a (in-memory sort) |
| U-B11 | signalFromBAM.cpp:20,83,116,160-200 | target_name/target_len indexed by unchecked tid; read1_5p no bounds check; `--aG` at 0; uint32 sigN*chrLen overflow | source | Err for bad tid/position, u64 indices |
| U-B12 | Parameters.cpp:722-727 | `.at(ii)` for ii<4 on outSJfilter* with fewer than 4 values: uncaught out_of_range abort | source (audit 6 U05) | parameter error |
| U-B13 | bamRemoveDuplicates.cpp qsort | tie order of identical pairs with equal AS depends on platform qsort (glibc vs macOS give different kept pair) | binary (macOS) vs source | stable sort (glibc-like) |

## Found by the solo stream (round 1)

| ID | upstream file:line | bug | verified? (binary/source) | star-rs behavior |
|---|---|---|---|---|
| U01 | ParametersGenome.cpp:27 (`transform.outQuant` never initialized) | Mac binary: every --quantMode/STARsolo run takes the transformed-genome path and dies at `/geneInfo.tab`. Recorded in params_upstream.md (U01). | binary (exit 109) | fixed by params stream; solo runs work. All solo expectations here were derived from the C++ sources by hand. |
| SOLO-U1 | SoloReadBarcode_getCBandUMI.cpp:50-53, 69-71 (audit4 S15) | `uint32 jj << (2*pos)` is UB for CB position >= 16: 1MM / N rescue flips the wrong base for cbL 17..31 | source | u64 shifts (correct); differs from C++ for cbL > 16 |
| SOLO-U2 | ParametersSolo.cpp:323, 378 (audit4 S16) | `if (convertNuclStrToInt64(...))` treats posN=-1 as true: whitelist entries with N are kept (N->A) except an N at position 0 | source | every whitelist entry containing N is dropped (intended) |
| SOLO-U3 | SoloReadBarcode_getCBandUMI.cpp:173-179 (audit4 S17) | SAM record with no attributes: npos truncated to uint32 and an out-of-bounds write | source | "could not find barcode sequence SAM attribute" fatal error |
| SOLO-U4 | SoloReadBarcode.cpp:16-21, ParametersSolo.cpp:300 (audit4 S18) | CB_UMI_Complex: homopolymer UMIs and umiMaskLow built from umiL=0, so only poly-A UMIs are filtered and the 1MM graph collapse uses mask 0 | source | built once the UMI length is known (first read, shared across chunks) |
| SOLO-U5 | SoloReadBarcode_getCBandUMI.cpp:382 (audit4 S19) | EditDist_2 resets cbMatch for every barcode, so a later exact barcode hides an earlier corrected one (counted as exact) | source | cbMatch reset once before the loop, max kept |
| SOLO-U6 | serviceFuns.cpp:300 (audit4 S20) | binarySearchExact reads X[N-1] for N=0 | source | guarded |
| SOLO-U7 | SoloCommon.h:9, SoloReadFeature_inputRecords.cpp:54 (audit4 S21) | CB_UMI_Complex has no umiL<=16 check; UMIs are packed into uint32 and silently collide | source | fatal "UMI length is too long" for complex UMIs > 16 bases (same message as --soloUMIlen) |
| SOLO-U8 | ParametersSolo.cpp:389 (audit4 S22) | `cbWLsize *= totalSize` wraps for whitelist products > 2^32 | source | fatal parameter error (checked_mul) |
| SOLO-U9 | SoloBarcode extractBarcode (audit4 S8) | accepts pos[1]==seq.length() (off by one) and returns a truncated barcode | source | rejected (-11/-22 "no CB/UMI"), no truncated barcodes |
| SOLO-U10 | ParametersSolo.cpp complexWLstrings (audit4 S9) | `if` instead of `while`: a gap in whitelist lengths indexes an empty bucket (OOB) | source | empty buckets skipped |
| SOLO-U11 | ParametersSolo.cpp (audit4 S10) | SmartSeq without enough --outSAMattrRGline: cbWLstr indexed past its end | source | fatal parameter error |
| SOLO-U12 | SoloFeature_collapseUMIall.cpp:512-531 (audit5 S-17) | `countMatMult.i += s` inside the dedup loop: with >= 2 --soloUMIdedup types the multimapper matrices are garbled | source; reproduced in Rust before the fix (duplicated-gene fixture) | one s-sized block per gene (intended) |
| SOLO-U13 | SoloFeature_sumThreads.cpp:61-77 (audit5 S-18) | runRestart recount reads gene/cbMatch instead of the CB; -1 records write cbReadCount[2^64-1] | source (branch unreachable: runRestart.type is never set) | parses the CB field per record layout |
| SOLO-U14 | SoloFeature_redistributeReadsByCB.cpp:65-68, SoloFeature_countSmartSeq.cpp:64 (audit5 S-19) | SmartSeq + --soloCellReadStats Standard: records carry iRead/flag but are parsed without them, indCBwl[huge] OOB | source; Rust panicked identically before the fix | layout from readIndexYes, -1 records skipped |
| SOLO-U15 | SoloFeature_emptyDrops_CR.cpp:118-127 (audit5 S-20) | candidate scan has no bound (reads past indCount); iCandFirst=0 with no candidate wraps iCandLast | source | bounded; "number of candidate cells=0" logged |
| SOLO-U16 | SoloFeature_collapseUMIall.cpp:470 (audit5 S-21) | EM normalisation divides by zero -> NaN | source | UMI skipped |
| SOLO-U17 | SoloFeature_cellFiltering.cpp median (audit5 S-22) | median of an empty vector | source | 0 |
| SOLO-U18 | SoloFeature_quantTranscript.cpp:328 (audit5 S-23) | *max_element of empty clusterInd | source | 0 |
| SOLO-U19 | SimpleGoodTuring/sgt.h analyse() + SoloFeature_emptyDrops_CR.cpp:84-92 (audit5 S-12) | < 5 distinct ambient frequencies: analyse() returns false, PZero uninitialized, ambient profile undefined | source | EmptyDrops_CR skipped with a log line, simple filtering result kept |
| SOLO-U20 | SoloFeature_loadRawMatrix.cpp:110-122 | nCB starts at (uint32)-1 and ends as the last cell index, i.e. one less than the number of cells: the last cell of a loaded raw matrix never takes part in --runMode soloCellFiltering | source | nCB = number of cells |
| SOLO-U21 | SoloFeature_cellFiltering.cpp:50 | TopCells N uses nUMIperCBsorted[min(nCB-1,N)] with >=, keeping N+1 cells (plus ties) | source | keeps the top N cells (index N-1), as documented |
| SOLO-U22 | SoloFeature_loadRawMatrix.cpp:70-80 (audit5 S-25) | 0-based / out-of-range indices wrap and index out of bounds; NaN/huge counts UB | source | fatal INPUT FILE error |
| SOLO-U23 | SoloFeature_cellFiltering.cpp:20 / SoloFeature_processRecords (Velocyto) | --soloFeatures Velocyto without Gene indexes soloFeatAll[featureInd[Gene] = -1] | source | fatal parameter error "Velocyto requires --soloFeatures Gene" |
| SOLO-U24 | SoloFeature_countCBgeneUMI.cpp:15-16 (and uint32 indices, audit5 S-24) | countCellGeneUMIindex / countMatMult.i are uint32 and wrap for > ~2.1e9 entries | source | checked growth, fatal error instead of wrapping (indices not widened) |
| SOLO-U25 | SoloFeature_quantTranscript.cpp:84 | trLen-1 underflows for trLen=0 | source | guarded (trLen > 0) |

## Found by the output streaming / memory stream (round 2)

| ID | upstream file:line | bug | verified? (binary/source) | star-rs behavior |
|---|---|---|---|---|
| R2OUT-U1 | ReadAlign_alignBAM.cpp:335-343 | rB with --quantMode TranscriptomeSAM: `genOut.chrStart[trOut.Chr]` indexes chromosome starts with a transcript index (out of bounds when nTr > nChr; garbage values otherwise) | source (upstream mac binary cannot run --quantMode, U01) | transcriptomic records use chrStart 0 (transcript coordinates), no panic |
| R2OUT-U2 | bamRemoveDuplicates.cpp:206-207 | which pair of an identical duplicate group stays unmarked depends on the platform qsort tie order (funCompareCoordFlagCigarSeq ties) | binary (1884/111200 records differ vs macOS binary) | deterministic order, unchanged from round 1 |

## Found by the STARsolo stream (round 2)

| ID | upstream file:line | bug | verified? (binary/source) | star-rs behavior |
|---|---|---|---|---|
| R2SOLO-U1 (a2-3) | ReadAlign_outputTranscriptCIGARp.cpp:11 | `if (P.readFilesIn.size()>1) leftMate=trOut.Str;` counts the solo barcode read as a mate; for CB_UMI_Simple/Complex + `--chimOutType Junctions` (old chimeric detection) reverse-strand segments use readLengthOriginal[1] (barcode read length): wrapped soft clips (`...18446744073709551603S`) or wrong leading clips in Chimeric.out.junction | source (upstream binary cannot run solo, U01); star-rs debug panic reproduced before fix | uses the read's mate count (P.readNmates): CIGARs equal the same reads mapped without solo (and equal upstream non-solo output, binary-checked); remaining subtractions in transcript_generate_cigar_p are wrapping (no panic) |
| R2SOLO-U2 (a2-4) | ReadAlign_oneRead.cpp:95-111 / ReadAlign_outputAlignments.cpp:48 / ChimericAlign_chimericJunctionOutput.cpp:21 | chimericDetection runs before getCBandUMI, so the CB/UMI columns of Chimeric.out.junction (chimMultimapNmax>0) print the previous read's barcode (empty for the first read) | source; star-rs reproduction (c1 got c0's CB) | barcode of the current read is extracted on a scratch SoloReadBarcode before chimeric detection (Barcodes.stats unchanged, test-checked) |
| R2SOLO-U3 (a5-5) | SoloFeature_collapseUMIall.cpp:79-90, :107 | `--soloUMIfiltering MultiGeneUMI_All` zeroes umiGeneMapCount but the exact-collapse filter tests only `MultiGeneUMI`, so multigene UMIs stay counted in every unique gene; contradicts parametersDefault:890 / CHANGES.md ("remove all UMIs that map to more than one gene") | source + star-rs run | documented behaviour: filter applies for MultiGeneUMI or MultiGeneUMI_All, so such UMIs are removed from all genes |
| R2SOLO-U4 (a5-6) | SoloFeature_quantTranscript.cpp:27-30 | cluster-file CB lookup uses lower_bound and checks only `cb1ind < cbWL.size()`: an unknown CB is assigned to the next larger whitelist CB's cell; N-containing CBs (convertNuclStrToInt64 not -1) are also accepted | source | CB accepted only when convertible and equal to the whitelist entry; otherwise the existing "cluster CB sequence not present in whitelist and is ignored" warning |
| R2SOLO-U5 | SoloFeature_quantTranscript.cpp (transcriptEndDistanceDistribution) | divides by the total unconditionally; with no counted reads output is -nan | source | kept (parity): prints -nan like glibc/libc++ |

## Found by the load order, two-pass, logs stream (round 2)

### Found by the r2misc stream (round 2)

| ID | upstream file:line | bug | verified? (binary/source) | star-rs behavior |
|---|---|---|---|---|
| R2M-U1 | GTF_superTranscript.cpp:11-103 called from Genome_genomeGenerate.cpp:160 (reverse strand filled only at :181) | `--genomeType Transcriptome/SuperTranscriptome`: (super)transcript sequences of minus-strand transcripts are read from `G[2*nGenome-1-x]` before the reverse complement is written, i.e. from padding/uninitialized memory, and `numToCharConverter[5]` indexes past its 5-element array. transcriptSequences.fasta, Genome and SA contain garbage for those transcripts; exit 0. | binary (audit2 a3 st1/st2) | genomeGenerate with --genomeType other than Full fails fast: "--genomeType X is not supported in star-rs" (mapping to SuperTranscriptome was already refused, CORE-D7). The fasta writer no longer indexes out of bounds. |
| R2M-U2 | ReadAlignChunk_processChunks.cpp:192-194 | A blank line (or a line starting with a space) at a record start is treated as the end of ALL input: with a trailing blank line in file 1 of a comma-separated list (built-in cat or --readFilesCommand), all later files are silently dropped, exit 0. | binary: `blank_end.fq,r.fq` -> 63 instead of 126 input reads | Whitespace-only lines at the end of a file are skipped and reading continues with the next file; a blank line followed by more reads in the same file is a fatal error (exit 104); a line starting with a space that has content is a fatal error. A trailing blank line of the last file logs the same two "end of input stream, nextChar=10" lines as upstream. |
| R2M-U3 | Parameters_openReadsFiles.cpp:7-18 + Parameters_readFilesInit.cpp:142-146 | A one-line `--readFilesManifest` (readFilesN=1, so readFilesCommandString is empty) opens the default `--readFilesIn` (`Read1`) instead of the manifest file. | binary: one-line manifest -> "could not open readFilesIn=Read1", exit 102 | The manifest's file is read (stream opener and the new pre-genome read-file check use readFilesNames). |
| R2M-U4 | Parameters_readSAMheader.cpp:8-16 vs :37 + twoPassRunPass1.cpp:96 | With a single plain SAM input file (no readFilesCommand) and `--twopassMode Basic`, openReadsFiles is called again for the 2nd pass and the plain-file branch of readSAMheader has no `twoPass.pass2` guard, so all @CO/@RG/@PG input header lines appear twice in the output header. | binary: inh.sam + twopassMode Basic -> "@CO hdr" twice | Header lines are read once. |
| R2M-U5 | sjdbPrepare.cpp:95-97 (via sjdbLoadFromFiles) | A `--sjdbFileChrStartEnd` junction with start 0 (or end < start) wraps in uint arithmetic; on the - strand the shifted coordinate reads outside the genome. | binary: `chr1 0 100 -` -> segfault, exit 139 (audit2 a3-6) | Such junctions are skipped with a "!!!!! WARNING: ... will skip this junction" (Log.out and stderr), like invalid GTF exons (CORE-D11). |
| R2M-U6 | GTF_transcriptGeneSJ.cpp, sjdbPrepare.cpp (`qsort` with funCompareUint2) | Sort ties (equal first two keys) are ordered by the platform qsort: glibc's (merge sort for these sizes) is stable, macOS's is not; glibc >= 2.37 qsort is introsort and no longer guaranteed stable either. Same-start exons of one transcript and same-coordinate junctions on opposite strands can therefore give platform-dependent transcriptInfo/sjdbList/Genome. | binary (macOS) vs source (audit2 a3-7, m3) | Stable sort (matches glibc < 2.37 builds); see decision R2M-D6. |
| R2M-U7 | docs: IO-U14 | IO-U14 ("missing final newline glued to the FILE marker") is fixed only for the built-in multi-file reader; with `--readFilesCommand` the shell script `echo FILE i` still glues the marker to the last line (same as upstream: "quality string length is not equal..." exit 104). | binary (audit2 a2-10) | Unchanged (cannot be detected from the shell output); IO-U14 should read "built-in multi-file input only". |

## Found by the multithreading stream (round 3)

| ID | upstream file:line | bug | verified? | star-rs behavior |
|----|--------------------|-----|-----------|------------------|
| R3THR-U1 | Parameters.cpp:643, STAR.cpp:282 | With `--outStd BAM_SortedByCoordinate`, outBAMfileCoordName is "-", and `--outWigType` then makes signalFromBAM open "-" (stdin) instead of the sorted BAM that went to stdout | code-read | exits 102 before mapping with a PARAMETERS error naming the two options |
| R3THR-U2 | ReadAlignChunk_processChunks.cpp (mutexInRead / chunkOutBAM writes), BAMoutput.cpp coordBins | With runThreadN>1 the record order of Aligned.out.sam/bam, the sorted-BAM bin boundaries and the solo CB String indices depend on thread timing (nondeterministic output) | code-read | deterministic: static round robin, outputs committed in chunk order, run-wide decisions made by the first chunk in input order (R3THR-D1/D2/D5) |

## Found by the performance / memory / logs stream (round 3)

| ID | upstream file:line | bug | verified? | star-rs behavior |
|----|--------------------|-----|-----------|------------------|
| R3PERF-U1 (a1-2) | ReadAlign_createExtendWindowsWithAlign.cpp:65-72, ReadAlign_stitchPieces.cpp:113-115 | When a read reaches `--alignWindowsPerReadNmax`, `wB[aBin]=iWin=nW` is recorded before `nW` is capped. Later aligns in that bin go to window slot `alignWindowsPerReadNmax-1`, whose nWA/WA/WALrec/nWAP are never re-initialized, so they persist across reads. Mapping then depends on the earlier reads of the same thread (e.g. `--alignWindowsPerReadNmax 3`: r47 is unmapped after r44-r46 and maps as 7S19M4D74M alone). The comment says "do not record" | binary (audit a1, upstream N=1/N=3 vs star-rs N=1/N=3) | same as upstream: star-rs N=1 is byte-identical to upstream N=1, and N=3 with the same chunking gives upstream's N=3 output. Kept for parity; listed as an exception in the corrected R3THR-D2 text. Minimal fix if parity is traded: reset `win_bin[a_str][a_bin]` before returning TOO_MANY_WINDOWS |
| R3PERF-U2 (a6-5) | signalFromBAM.cpp:13 | `bgzf_open` result is not checked: `--runMode inputAlignmentsFromBAM --outWigType ...` with a missing --inputBAMfile dereferences NULL | code-read | STAR-style "could not open --inputBAMfile" error, exit 102 |

## Found by the STARsolo stream (round 3)

| ID | upstream file:line | bug | verified? (binary/source) | star-rs behavior |
|---|---|---|---|---|
| R3SOLO-U1 | ParametersSolo.cpp:98-108, SoloReadBarcode_getCBandUMI.cpp:279 | FASTQ input with `--soloCBtype String` is accepted at parameter time; getCBandUMI then reads `bStrings[0]` from an empty vector | binary: segfault, rc=139 after "started mapping" (audit3 a4-5, d/fsc, d/fsr) | exits 102 before mapping: "EXITING because of fatal PARAMETERS error: --soloCBtype String requires --readFilesType SAM and two attributes ..." (parameters_solo.rs) |
| R3SOLO-U2 | SoloFeature_quantTranscript.cpp:239, :287 | Transcript3p EM divides by denom1 / norm1 without a zero check; 0/0 gives NaN that spreads through the cluster, which is then dropped from matrix.mtx | source (audit3 a5-6; not reachable with real data) | guarded: the zero terms are skipped, values stay finite (R3SOLO-D5) |

## Found by the core / BAM / genome stream (round 4)

| ID | upstream file:line | bug | verified? (binary/source) | star-rs behavior |
|---|---|---|---|---|
| R4CORE-U1 | readLoad.cpp:30-64 | FASTQ read longer than DEF_readSeqLengthMax=650: `getline(Seq, 651)` sets failbit, Lread=649, the quality getline then fails and upstream reports "quality string length is not equal to sequence length" with a truncated sequence (FASTQ counterpart of IO-U2). Both exit 104. | binary (audit4 a2-2, o/E_long, N=1 and N=3) | "Lread>=... while DEF_readSeqLengthMax=650" (the intended message), exit 104 |
| R4CORE-U2 | SoloFeature_quantTranscript.cpp:273 | Transcript3p EM iteration lines are written with plain `cout`, not `P.inOut->logStdOut`, so with --outStd SAM / BAM_Unsorted / BAM_SortedByCoordinate they are interleaved into the SAM/BAM data stream on stdout and corrupt it. | source + run (audit4 a5-2) | lines go to the stdout log (Log.std.out when --outStd is not Log), the data stream stays clean |

## Found by the STARsolo stream (round 4)

| ID | upstream file:line | bug | verified? (binary/source) | star-rs behavior |
|---|---|---|---|---|
| R4SOLO-U1 (a4-1) | SoloFeature_sumThreads.cpp:20-46, SoloFeature_addBAMtags.cpp:14, SoloFeature_countVelocyto.cpp:33-40, ParametersSolo.cpp:423, Solo.cpp:81-86, BAMbinSortByCoordinate.cpp:71 | With `--soloCBwhitelist None` (Sequence or String CB) every feature redefines the global `pSolo.cbWL/cbWLstr` from its own cbReadCountMap (features run in type order SJ, GeneFull*, Gene, VelocytoSimple, Velocyto). (1) Sorted-BAM CB tags look up `cbWLstr[readInfo.cb]`, where readInfo.cb indexes the samAttrFeature's (first listed feature's) list but cbWLstr is the last processed feature's list: wrong CB strings, and an index past the end of cbWLstr (UB) when the last list is shorter. Triggers e.g. `--soloFeatures GeneFull Gene`, `Gene Velocyto` with CB/UB in --outSAMattributes. (2) countVelocyto maps Gene's readInfo.cb through Velocyto's own `indCBwl` (built on Velocyto's list): the spliced/unspliced/ambiguous counts go to the wrong columns of Velocyto's barcodes.tsv, and indCBwl can be indexed past its end. With a whitelist all features share one list and both are correct | source; run in star-rs before the fix (audit4 a4, feat_* cases: 6340/7901 sorted-BAM records with CB != CR for String `Gene Velocyto`, 6476/7901 for Sequence `GeneFull Gene`) | fixed (R4SOLO-D1): the BAM tags use the samAttrFeature's own list (kept when that feature finishes), Velocyto counts on Gene's list, so Velocyto/raw/barcodes.tsv equals Gene/raw/barcodes.tsv and the Velocyto matrices equal those of a run with an Exact whitelist of the same barcodes. Runs with a whitelist, and `Gene SJ` / `Gene GeneFull` without one, are byte-identical to before |

## Found in round 5

| ID | upstream file:line | bug | verified? (binary/source) | star-rs behavior |
|---|---|---|---|---|
| R5-U1 | ParametersSolo.cpp:210-236, SoloFeature_sumThreads.cpp:16 | duplicate `--soloFeatures` entries are accepted; all copies read `readFeat[featureInd[type]]` (the last index), so e.g. `SJ SJ` writes empty matrices and the copies' stats are inconsistent | binary (SJ SJ, audit5/a4) + source | parameter error, exit 102 (R5-D3) |
| R5-U2 | SoloFeature.cpp:25, SoloFeature.h:40 | VelocytoSimple sets uint32 `featuresNumber = -1`, so matrix.mtx headers print 4294967295 (and with VelocytoSimple as the only feature `Trans.nGe` is uninitialized when features.tsv is written) | source | header prints 4294967295 like upstream (not a memory bug, kept for parity); features.tsv empty |

## Found in round 6

| ID | upstream file:line | bug | verified? (binary/source) | star-rs behavior |
|---|---|---|---|---|
| R6-U1 | Chain.cpp:58 (Chain::liftOverGTF), called from STAR.cpp:109-114 | `--runMode liftOver`: a GTF line with exactly 5 fields puts the output ofstream into a fail state; that line's newline and every later lifted line are silently dropped, exit 0 | binary (audit6 a1 finding 4, a2-2; audit6/a2/lo) | all lines are written (not replicated) |
