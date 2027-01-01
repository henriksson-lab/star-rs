#![allow(non_snake_case)]
#![allow(non_camel_case_types)]
#![allow(unused_imports)]

use crate::*;

#[doc = "Original `exitWithError` at STAR/source/ErrorWarning.cpp:8. Args: messageOut: string, streamOut1: ostream, streamOut2: ostream, errorInt: int, P: Parameters"]
pub fn errorwarning_l8_exitwitherror(
    message_out: &str,
    stream_out1_good: bool,
    stream_out2_good: bool,
    error_int: i32,
    p: &crate::parameters_chimeric::Parameters,
    raw_time: libc::time_t,
) -> crate::out_sj::ExitWithErrorResult {
    let fatal_line = format!(
        "\n{}\n{} ...... FATAL ERROR, exiting\n",
        message_out,
        timefunctions_l14_timemonthdaytime(raw_time)
    );
    crate::out_sj::ExitWithErrorResult {
        stream_out1: if stream_out1_good {
            fatal_line.clone()
        } else {
            String::new()
        },
        stream_out2: if stream_out2_good {
            fatal_line
        } else {
            String::new()
        },
        error_int,
        thread_mutex_locked: p.run_thread_n > 1,
        in_out_deleted: true,
    }
}

#[doc = "Original `warningMessage` at STAR/source/ErrorWarning.cpp:25. Args: messageOut: string, streamOut1: ostream, streamOut2: ostream, P: Parameters"]
pub fn errorwarning_l25_warningmessage(message_out: &str) -> String {
    format!("!!!!! WARNING: {}\n", message_out)
}

/// `warningMessage(msg, logMain, std::cerr, P)`: writes the warning to stderr
/// now and returns the same text for Log.out.
pub fn warning_message_stderr(message_out: &str) -> String {
    use std::io::Write;
    let text = errorwarning_l25_warningmessage(message_out);
    let mut stderr = std::io::stderr().lock();
    let _ = stderr.write_all(text.as_bytes());
    let _ = stderr.flush();
    text
}

// ---------------------------------------------------------------------------
// Exit codes (STAR/source/IncludeDefine.h:149-160) and fatal-error plumbing.
//
// Most of star-rs propagates fatal errors as `Err(String)` carrying the C++
// `exitWithError` message. To reproduce upstream exit codes without changing
// every signature, an error string may carry an explicit code marker created
// with [`fatal_error`]; unmarked errors are classified by matching the message
// against the literal message prefixes of upstream `exitWithError` calls
// (table generated from STAR/source). Unmatched messages default to
// EXIT_CODE_PARAMETER, the code of the large majority of upstream errors.
// ---------------------------------------------------------------------------

// EXIT_CODE_INPUT_FILES/GENOME_FILES/SHM/MEMORY_ALLOCATION live in include_define.rs
pub use crate::include_define::{
    EXIT_CODE_GENOME_FILES, EXIT_CODE_INPUT_FILES, EXIT_CODE_MEMORY_ALLOCATION, EXIT_CODE_SHM,
};
pub const EXIT_CODE_BUG: i32 = 101;
pub const EXIT_CODE_PARAMETER: i32 = 102;
pub const EXIT_CODE_RUNTIME: i32 = 103;
pub const EXIT_CODE_GENOME_LOADING_WAITED_TOO_LONG: i32 = 107;
pub const EXIT_CODE_FILE_OPEN: i32 = 109;
pub const EXIT_CODE_FILE_WRITE: i32 = 110;
pub const EXIT_CODE_INCONSISTENT_DATA: i32 = 111;
pub const EXIT_CODE_FIFO: i32 = 112;

const FATAL_MARK_START: &str = "\u{1}STAR_EXIT_CODE=";
const FATAL_MARK_END: char = '\u{1}';

/// Build a fatal error string that carries an explicit exit code.
pub fn fatal_error(code: i32, message: impl AsRef<str>) -> String {
    format!(
        "{}{}{}{}",
        FATAL_MARK_START,
        code,
        FATAL_MARK_END,
        message.as_ref()
    )
}

/// Fatal error that is written only to Log.out (not stderr) before
/// `exit(code)`. No longer used here: upstream does this for
/// limitGenomeGenerateRAM=0, which is reported normally in star-rs.
pub fn fatal_error_log_only(code: i32, message: impl AsRef<str>) -> String {
    format!(
        "{}{}{}{}{}",
        FATAL_MARK_START,
        code,
        FATAL_LOG_ONLY,
        FATAL_MARK_END,
        message.as_ref()
    )
}

const FATAL_LOG_ONLY: &str = ";log-only";

/// (exit code, message, log_only) of an error string.
pub fn fatal_error_parts(err: &str) -> (i32, String, bool) {
    let log_only = err
        .find(FATAL_MARK_START)
        .map(|start| {
            let after = &err[start + FATAL_MARK_START.len()..];
            after
                .find(FATAL_MARK_END)
                .is_some_and(|end| after[..end].ends_with(FATAL_LOG_ONLY))
        })
        .unwrap_or(false);
    let (code, message) = fatal_error_code_and_message(err);
    (code, message, log_only)
}

/// Split an error string into (exit code, message without marker).
pub fn fatal_error_code_and_message(err: &str) -> (i32, String) {
    if let Some(start) = err.find(FATAL_MARK_START) {
        let after = &err[start + FATAL_MARK_START.len()..];
        if let Some(end) = after.find(FATAL_MARK_END) {
            let code_text = after[..end].trim_end_matches(FATAL_LOG_ONLY);
            if let Ok(code) = code_text.parse::<i32>() {
                let mut message = String::with_capacity(err.len());
                message.push_str(&err[..start]);
                message.push_str(&after[end + FATAL_MARK_END.len_utf8()..]);
                // nested markers (re-wrapped errors): strip them as well
                let (_, message) = fatal_error_code_and_message(&message);
                return (code, message);
            }
        }
    }
    (classify_error_message(err), err.to_string())
}

/// Exit code of an unmarked error message, from upstream message literals.
pub fn classify_error_message(message: &str) -> i32 {
    let mut best: Option<(usize, i32)> = None;
    for (literal, code) in UPSTREAM_ERROR_MESSAGE_CODES {
        if literal.len() > best.map(|b| b.0).unwrap_or(0) && message.contains(literal) {
            best = Some((literal.len(), *code));
        }
    }
    best.map(|b| b.1).unwrap_or(EXIT_CODE_PARAMETER)
}

/// Text written by C++ `exitWithError` to each stream:
/// "\n" + message + "\n" + time + " ...... FATAL ERROR, exiting\n".
pub fn exit_with_error_text(message: &str, raw_time: libc::time_t) -> String {
    format!(
        "\n{}\n{} ...... FATAL ERROR, exiting\n",
        message,
        timefunctions_l14_timemonthdaytime(raw_time)
    )
}

/// (first literal of the upstream error message, exit code), generated from
/// the `exitWithError(...)` calls in STAR/source.
static UPSTREAM_ERROR_MESSAGE_CODES: &[(&str, i32)] = &[
    (" EXITING because of FATAL ERROR in input BAM file: the consecutive lines in paired-end BAM have different read IDs:\n", 104),
    (" EXITING because of FATAL ERROR in input BAM file: the consecutive lines in paired-end BAM have wrong mate FLAG bits:\n", 104),
    (" EXITING because of FATAL ERROR in input reads: wrong read ID line format: the read ID lines should start with @ or > \n", 104),
    (": exiting because of *INPUT FILE* error: could not open input file ", 109),
    (": exiting because of *OUTPUT FILE* error: could not create input/output file ", 109),
    (": exiting because of *OUTPUT FILE* error: could not create output file ", 109),
    (": exiting because of *OUTPUT FILE* error: could not write the output file ", 110),
    ("BUG: DEFAULT parameter value not defined: ", 102),
    ("BUG: iA>=P.seedPerWindowNmax in stitchPieces, exiting", 101),
    ("BUG: in ReadAlign::maxMappableLength2strands", 101),
    ("BUG: maxScore!=trBest->maxScore in multMapSelect", 101),
    ("BUG: next index is smaller than previous, EXITING\n", 104),
    ("EXITING because of FATAL BUG: integer out of range for BAM conversion: ", 101),
    ("EXITING because of FATAL BUG: unknown/unimplemented SAM/BAM atrribute (tag): ", 102),
    ("EXITING because of FATAL ERROR in INPUT parameters: --soloCBwhitelist contains more than one file which is not allowed with --soloType CB_UMI_Simple \n", 104),
    ("EXITING because of FATAL ERROR in INPUT parameters: --soloCBwhitelist is not defined\n", 104),
    ("EXITING because of FATAL ERROR in input CB whitelist file: ", 104),
    ("EXITING because of FATAL ERROR in input read file: could not find barcode qualities SAM attribute ", 104),
    ("EXITING because of FATAL ERROR in input read file: could not find barcode sequence SAM attribute ", 104),
    ("EXITING because of FATAL ERROR in input read file: the total length of barcode qualities is ", 104),
    ("EXITING because of FATAL ERROR in input read file: the total length of barcode sequence is ", 104),
    ("EXITING because of FATAL ERROR in reads input: Lread of the pair = ", 104),
    ("EXITING because of FATAL ERROR in reads input: Lread>=", 104),
    ("EXITING because of FATAL ERROR in reads input: quality string length is not equal to sequence length\n", 104),
    ("EXITING because of FATAL ERROR in reads input: read name is too long:", 104),
    ("EXITING because of FATAL ERROR in reads input: short read sequence line: ", 104),
    ("EXITING because of FATAL ERROR: CB whitelist file ", 104),
    ("EXITING because of FATAL ERROR: Genome version: ", 105),
    ("EXITING because of FATAL ERROR: cannot insert junctions on the fly because of strand GstrandBit problem\n", 105),
    ("EXITING because of FATAL ERROR: cannot insert sequence on the fly because of strand GstrandBit problem\n", 105),
    ("EXITING because of FATAL ERROR: could not create output file ", 104),
    ("EXITING because of FATAL ERROR: could not create output file: ", 102),
    ("EXITING because of FATAL ERROR: could not open genome file ", 105),
    ("EXITING because of FATAL ERROR: could not open genome file: ", 105),
    ("EXITING because of FATAL ERROR: old Genome is INCOMPATIBLE with on the fly junction insertion\n", 105),
    ("EXITING because of FATAL ERROR: read files are not consistent, reached the end of the one before the other one\n", 104),
    ("EXITING because of FATAL ERROR: read no value for the versionGenome parameter from genomeParameters.txt file\n", 105),
    ("EXITING because of FATAL ERROR: the SA file size did not match what we found in shared memory", 111),
    ("EXITING because of FATAL ERROR: waited too long for the other job to finish loading the genome", 107),
    ("EXITING because of FATAL GENOME INDEX FILE error: transcriptInfo.tab is corrupt, or is incompatible with the current STAR version\n", 105),
    ("EXITING because of FATAL INPUT ERROR: --genomeLoad=", 102),
    ("EXITING because of FATAL INPUT ERROR: --limitIObufferSize=", 102),
    ("EXITING because of FATAL INPUT ERROR: --outSAMattributes contains CR/CY/UR/UY/CB/UB tags which are not allowed for --soloType ", 102),
    ("EXITING because of FATAL INPUT ERROR: --outSAMattributes contains RG tag, but --outSAMattrRGline is not set\n", 102),
    ("EXITING because of FATAL INPUT ERROR: --outSAMfilter KeepOnlyAddedReferences OR KeepAllAddedReferences options can only be used if references are added on-the-fly with --genomeFastaFiles", 102),
    ("EXITING because of FATAL INPUT ERROR: --readFilesType SAM requires specifying SE or PE reads", 102),
    ("EXITING because of FATAL INPUT ERROR: --waspOutputMode option requires VCF file: ", 102),
    ("EXITING because of FATAL INPUT ERROR: --waspOutputMode requires output to BAM file\n", 102),
    ("EXITING because of FATAL INPUT ERROR: outTransformOutput is set, but the genome ", 108),
    ("EXITING because of FATAL INPUT ERROR: the first word of a line from --outSAMattrRGline=", 102),
    ("EXITING because of FATAL INPUT ERROR: unknown/unimplemented --waspOutputMode option: ", 102),
    ("EXITING because of FATAL INPUT ERROR: unknown/unimplemented SAM atrribute (tag): ", 102),
    ("EXITING because of FATAL INPUT ERROR: unknown/unimplemented value for --alignEndsType: ", 102),
    ("EXITING because of FATAL INPUT ERROR: unknown/unimplemented value for --chimOutType: ", 102),
    ("EXITING because of FATAL INPUT ERROR: unknown/unimplemented value for --outMultimapperOrder: ", 102),
    ("EXITING because of FATAL INPUT ERROR: unknown/unimplemented value for --outSAMfilter: ", 102),
    ("EXITING because of FATAL INPUT ERROR: unknown/unimplemented value for --readFilesType: ", 102),
    ("EXITING because of FATAL INPUT ERROR: unrecognized option in --outWigStrand=", 102),
    ("EXITING because of FATAL INPUT ERROR: unrecognized option in --outWigType=", 102),
    ("EXITING because of FATAL INPUT ERROR: unrecognized option in --runDirPerm=", 102),
    ("EXITING because of FATAL INPUT ERROR: unrecognized second option in --outWigType=", 102),
    ("EXITING because of FATAL INPUT FILE ERROR: could not find any SNPs in VCF file: ", 104),
    ("EXITING because of FATAL INPUT FILE error: readFileManifest file ", 104),
    ("EXITING because of FATAL INPUT PARAMETER ERROR: for generating genome with annotations (--sjdbFileChrStartEnd or --sjdbGTFfile options)\n", 104),
    ("EXITING because of FATAL INPUT PARAMETER ERROR: when generating genome without annotations (--sjdbFileChrStartEnd or --sjdbGTFfile options)\n", 104),
    ("EXITING because of FATAL INPUT error: unrecognized value of --outFilterIntronMotifs=", 104),
    ("EXITING because of FATAL PARAMETER ERROR: limitGenomeGenerateRAM=", 104),
    ("EXITING because of FATAL PARAMETER ERROR: unrecognized option in --outTransformOutput = ", 102),
    ("EXITING because of FATAL PARAMETER ERROR: unrecognized option in --outTransformType = ", 102),
    ("EXITING because of FATAL PARAMETER error: outStd=", 102),
    ("EXITING because of FATAL error, could not open file ", 104),
    ("EXITING because of FATAL error, the sjdb chromosome ", 104),
    ("EXITING because of FATAL error: too many pieces pere read\n", 103),
    ("EXITING because of FATAL error: unknown/unimplemented SAM atrribute (tag): ", 102),
    ("EXITING because of FATAL input ERROR: --limitIObufferSize requires 2 numbers since 2.7.9a.\n", 102),
    ("EXITING because of FATAL input ERROR: --outFilterType BySJout requires --outSJtype Standard\n", 102),
    ("EXITING because of FATAL input ERROR: out of range value for outSAMmapqUnique=", 102),
    ("EXITING because of FATAL input ERROR: unknown value of parameter outFilterType: ", 102),
    ("EXITING because of FATAL input ERROR: unrecognized option in --outSJtype   ", 102),
    ("EXITING because of FATAL parameter error: --genomeType=", 102),
    ("EXITING because of FATAL problem while generating the suffix array\n", 104),
    ("EXITING because of INPUT ERROR: could not open genomeFastaFile: ", 104),
    ("EXITING because of INPUT ERROR: could not read from genomeFastaFile: ", 104),
    ("EXITING because of INPUT ERROR: the file format of the genomeFastaFile: ", 104),
    ("EXITING because of fatal ERROR: SAM tag AS is missing from a read, but it's required for deduplication. \n", 102),
    ("EXITING because of fatal ERROR: SAM tag NH is missing from a read, but it's required for deduplication. \n", 102),
    ("EXITING because of fatal ERROR: could not make pass1 directory: ", 102),
    ("EXITING because of fatal ERROR: could not make run-time genome directory directory: ", 102),
    ("EXITING because of fatal ERROR: could not make temporary directory: ", 102),
    ("EXITING because of fatal ERROR: could not open --inputBAMfile ", 102),
    ("EXITING because of fatal ERROR: could not open output bam file: ", 102),
    ("EXITING because of fatal ERROR: could not open temporary bam file: ", 102),
    ("EXITING because of fatal ERROR: not enough memory for BAM sorting: \n", 102),
    ("EXITING because of fatal ERROR: not enough memory for marking duplicates \n", 102),
    ("EXITING because of fatal INPUT ERROR: at the moment --runMode inputFromBAM only works with --outWigType bedGraph OR --bamRemoveDuplicatesType Identical", 102),
    ("EXITING because of fatal INPUT error: unrecognized option in --quantMode=", 102),
    ("EXITING because of fatal INPUT error: unrecognized option in outSAMstrandField=", 102),
    ("EXITING because of fatal INPUT file error: chain file contains chromosome (scaffold) not present in the genome ", 104),
    ("EXITING because of fatal OUTPUT FILE error: could not create Solo output directory", 102),
    ("EXITING because of fatal OUTPUT FILE error: could not create output directory: ", 102),
    ("EXITING because of fatal OUTPUT FILE error: could not sym-link ", 102),
    ("EXITING because of fatal PARAMETER error: --clip", 102),
    ("EXITING because of fatal PARAMETER error: --clipAdapterType = ", 102),
    ("EXITING because of fatal PARAMETER error: --clipAdapterType CellRanger4 uses fixed sequences for 3' polyA adapters.", 102),
    ("EXITING because of fatal PARAMETER error: --outSAMattributes contains ", 102),
    ("EXITING because of fatal PARAMETER error: --outSAMattributes contains vA and/or vG tag(s), but --varVCFfile is not set\n", 102),
    ("EXITING because of fatal PARAMETER error: --outSAMattributes contains vW tag, but --waspOutputMode is not set\n", 102),
    ("EXITING because of fatal PARAMETER error: --outSAMtype SAM can cannot be combined with ", 102),
    ("EXITING because of fatal PARAMETER error: generating signal with --outWigType requires sorted BAM\n", 102),
    ("EXITING because of fatal PARAMETER error: missing BAM option\n", 102),
    ("EXITING because of fatal PARAMETER error: number of barcodes in --soloCBposition : ", 104),
    ("EXITING because of fatal PARAMETER error: when using --clipAdapterType CellRanger4, only 5' adapter for the 1st mate can be specified.", 102),
    ("EXITING because of fatal PARAMETERS error: --chimMultimapNmax 0 (default old chimeric detection) and --peOverlapNbasesMin > 0 (merging ovelrapping mates) presently only works with --chimOutType WithinBAM\n", 102),
    ("EXITING because of fatal PARAMETERS error: --chimMultimapNmax > 0 (new chimeric detection) presently only works with --chimOutType Junctions/WithinBAM\n", 102),
    ("EXITING because of fatal PARAMETERS error: --chimOutType WithinBAM requires BAM output\n", 102),
    ("EXITING because of fatal PARAMETERS error: --readFilesType SAM SE/PE cannot be used with --soloType SmartSeq\n", 102),
    ("EXITING because of fatal PARAMETERS error: --readFilesType SAM SE/PE requires --soloInputSAMattrBarcodeSeq.\n", 102),
    ("EXITING because of fatal PARAMETERS error: --soloBarcodeMate ", 102),
    ("EXITING because of fatal PARAMETERS error: --soloCBmatchWLtype ", 102),
    ("EXITING because of fatal PARAMETERS error: --soloCBtype String cannot be used with passlist\n", 102),
    ("EXITING because of fatal PARAMETERS error: --soloInputSAMattrBarcodeQual attributes have to be two-letter strings.\n", 102),
    ("EXITING because of fatal PARAMETERS error: --soloInputSAMattrBarcodeSeq attributes have to be two-letter strings.\n", 102),
    ("EXITING because of fatal PARAMETERS error: --soloType (except SmartSeq) with --soloBarcodeMate 0 (default) require 2 reads or 3 reads, where the last read is the barcode read.\n", 102),
    ("EXITING because of fatal PARAMETERS error: --soloUMIdedup = ", 102),
    ("EXITING because of fatal PARAMETERS error: --soloUMIfiltering MultiGeneUMI_CR only works with --soloUMIdedup 1MM_CR", 102),
    ("EXITING because of fatal PARAMETERS error: --twopass1readsN = 0 in the 2-pass mode\n", 102),
    ("EXITING because of fatal PARAMETERS error: --twopass1readsN is defined, but --twoPassMode is not defined\n", 102),
    ("EXITING because of fatal PARAMETERS error: 2-pass mapping option  can only be used with --runMode alignReads\n", 102),
    ("EXITING because of fatal PARAMETERS error: 2-pass method is not compatible with --genomeLoad ", 102),
    ("EXITING because of fatal PARAMETERS error: CB and/or UB attributes in --outSAMattributes can only be output in the sorted BAM file.\n", 102),
    ("EXITING because of fatal PARAMETERS error: CB and/or UB attributes in --outSAMattributes require --soloFeatures Gene OR/AND GeneFull OR/AND GeneFull_Ex50pAS.\n", 102),
    ("EXITING because of fatal PARAMETERS error: CB length is too long: --soloCBlen=", 102),
    ("EXITING because of fatal PARAMETERS error: UB attribute (corrected UMI) in --outSAMattributes cannot be used with --soloType CB_samTagOut \n", 102),
    ("EXITING because of fatal PARAMETERS error: UMI length is too long: --soloUMIlen=", 102),
    ("EXITING because of fatal PARAMETERS error: limitBAMsortRAM=0 (default) cannot be used with --genomeLoad=", 102),
    ("EXITING because of fatal PARAMETERS error: multimapping options do not work for --soloType ", 102),
    ("EXITING because of fatal PARAMETERS error: on the fly junction insertion and 2-pass mappng cannot be used with shared memory genome \n", 102),
    ("EXITING because of fatal PARAMETERS error: pGe.sjdbOverhang <=0 while junctions are inserted on the fly with --sjdbFileChrStartEnd or/and --sjdbGTFfile\n", 102),
    ("EXITING because of fatal PARAMETERS error: present --sjdbOverhang=", 105),
    ("EXITING because of fatal PARAMETERS error: unrecognized option for --outSAMunmapped=", 102),
    ("EXITING because of fatal PARAMETERS error: unrecognized option in --alignSoftClipAtReferenceEnds   ", 102),
    ("EXITING because of fatal PARAMETERS error: unrecognized option in --soloCBmatchWLtype ", 102),
    ("EXITING because of fatal PARAMETERS error: unrecognized option in --soloCBtype=", 102),
    ("EXITING because of fatal PARAMETERS error: unrecognized option in --soloCellFilterType=", 102),
    ("EXITING because of fatal PARAMETERS error: unrecognized option in --soloCellReadStats", 102),
    ("EXITING because of fatal PARAMETERS error: unrecognized option in --soloStrand=", 102),
    ("EXITING because of fatal PARAMETERS error: unrecognized option in --soloType=", 102),
    ("EXITING because of fatal PARAMETERS error: unrecognized option in --soloUMIfiltering=", 102),
    ("EXITING because of fatal PARAMETERS error: unrecognized option in of --alignEndsProtrude=", 102),
    ("EXITING because of fatal PARAMETERS error: unrecognized option in of --alignInsertionFlush=", 102),
    ("EXITING because of fatal PARAMETERS error: unrecognized option in of --bamRemoveDuplicatesType=", 102),
    ("EXITING because of fatal PARAMETERS error: unrecognized option(s) in --soloFeatures ", 102),
    ("EXITING because of fatal PARAMETERS error: unrecognized value of --chimFilter=", 102),
    ("EXITING because of fatal PARAMETERS error: unrecognized value of --readNameSeparator=", 102),
    ("EXITING because of fatal PARAMETERS error: unrecognized value of --twopassMode=", 102),
    ("EXITING because of fatal PARAMETERS error: unrecognzied option --soloMultiMappers = ", 102),
    ("EXITING because of fatal PARAMETERS error: unrecognzied option --soloUMIdedup = ", 102),
    ("EXITING because of fatal error: buffer size for SAM/BAM output is too small\n", 104),
    ("EXITING because of fatal error: buffer size for SJ output is too small\n", 104),
    ("EXITING because of fatal input ERROR: could not open readFilesIn=", 102),
    ("EXITING because of fatal input ERROR: could not open user-defined parameters file ", 102),
    ("EXITING because of fatal input ERROR: the version parameter ", 102),
    ("EXITING because of fatal input ERROR: unknown value for the first word of outSAMtype: ", 102),
    ("EXITING because of fatal input ERROR: unknown value for the word ", 102),
    ("EXITING because of fatal parameter ERROR: unrecognized option in --outWigNorm=", 102),
    ("EXITING: Did not find the genome in memory, did not remove any genomes from shared memory\n", 105),
    ("EXITING: FATAL INPUT ERROR: duplicate parameter \"", 102),
    ("EXITING: FATAL INPUT ERROR: empty value for parameter \"", 102),
    ("EXITING: FATAL INPUT ERROR: parameter \"", 102),
    ("EXITING: FATAL INPUT ERROR: unrecognized parameter name \"", 102),
    ("EXITING: Fatal ERROR: number of alignments exceeds MAX_N_MULTMAP, increase it and re-compile STAR", 102),
    ("EXITING: because of fatal EXECUTION error: Failed vforking readFilesCommand\n", 102),
    ("EXITING: because of fatal INPUT ERROR: number of input files for mate", 102),
    ("EXITING: because of fatal INPUT ERROR: number of input read files: ", 102),
    ("EXITING: because of fatal INPUT file error: could not open read file: ", 102),
    ("EXITING: because of fatal input ERROR: number of read mates files > 2: ", 102),
    ("EXITING: fatal error trying to allocate genome arrays, exception thrown: ", 108),
    ("EXITING: fatal input ERROR: --outFilterType=BySJout is not presently compatible with --outSAMorder=PairedKeepInputOrder\n", 102),
    ("EXITING: fatal input ERROR: --outSAMorder=PairedKeepInputOrder is presently only compatible with SAM output, i.e. default --outSMAtype SAM\n", 102),
    ("EXITING: fatal input ERROR: runThreadN must be >0, user-defined runThreadN=", 102),
    ("Exiting because of *FATAL ERROR*: could not create FIFO file ", 112),
    ("Exiting because of fatal INPUT FILE error: no counts detected in ", 102),
    ("Exiting because of fatal INPUT FILE error: number of features in ", 102),
    ("FATAL INPUT error, could not open input file pGe.sjdbFileChrStartEnd=", 104),
    ("FATAL INPUT error, could not open input file with junctions from the 1st pass=", 104),
    ("FATAL error, could not open file pGe.sjdbGTFfile=", 104),
    ("Fatal INPUT FILE error, no ", 104),
    ("Fatal INPUT FILE error, no valid ", 104),
    ("Fatal LIMIT error: the number of junctions to be inserted on the fly =", 104),
    ("GTF contains chromosome ", 104),
    ("ParametersSolo: using hardcoded filtering parameters for --soloCellFilterType CellRanger2.2", 102),
    ("Unknown reads file format: header line does not start with @ or > : ", 104),
];
