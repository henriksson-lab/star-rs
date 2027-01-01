//! Regression tests for the parameters / CLI / driver fixes (stream "params").
//!
//! All tests use absolute paths in private temporary directories. Tests that
//! need the current directory hold `CWD_LOCK`.

use star_rs::cli::{args_from_os, run_cli, run_cli_binary};
use star_rs::error_warning::{
    classify_error_message, exit_with_error_text, fatal_error, fatal_error_code_and_message,
    fatal_error_parts,
};
use star_rs::parameter_info::{
    format_cpp_double, format_parameter_value, parameter_value_tokens, parse_cpp_int,
    parse_cpp_u16, parse_cpp_uint, ParType,
};
use std::path::{Path, PathBuf};
use std::sync::Mutex;

static CWD_LOCK: Mutex<()> = Mutex::new(());

fn temp_dir(label: &str) -> PathBuf {
    let unique = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap()
        .as_nanos();
    let dir = std::env::temp_dir().join(format!(
        "star_rs_fix_params_{label}_{}_{unique}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

fn s(x: &str) -> String {
    x.to_string()
}

fn p(path: &Path) -> String {
    path.to_str().unwrap().to_string()
}

/// Deterministic pseudo-random genome with a GT..AG intron at [1030,1500).
fn spliced_genome() -> Vec<u8> {
    let mut state: u64 = 12345;
    let mut g: Vec<u8> = (0..6000)
        .map(|_| {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            b"ACGT"[(state >> 33) as usize % 4]
        })
        .collect();
    g[1030] = b'G';
    g[1031] = b'T';
    g[1498] = b'A';
    g[1499] = b'G';
    g
}

/// Genome directory + spliced reads (exon1 = [.., 1030), exon2 = [1500, ..)).
fn make_genome(dir: &Path) -> (PathBuf, PathBuf) {
    let g = spliced_genome();
    let fasta = dir.join("g.fa");
    let mut fa = String::from(">chr1\n");
    for line in g.chunks(60) {
        fa.push_str(std::str::from_utf8(line).unwrap());
        fa.push('\n');
    }
    std::fs::write(&fasta, fa).unwrap();
    let mut fq = String::new();
    for i in 0..20 {
        let left = 15 + i; // overhang on exon1
        let right = 60 - left;
        let mut seq = Vec::new();
        seq.extend_from_slice(&g[1030 - left..1030]);
        seq.extend_from_slice(&g[1500..1500 + right]);
        fq.push_str(&format!(
            "@r{i}\n{}\n+\n{}\n",
            String::from_utf8(seq).unwrap(),
            "I".repeat(60)
        ));
    }
    let reads = dir.join("r.fq");
    std::fs::write(&reads, fq).unwrap();
    let gdir = dir.join("gdir");
    std::fs::create_dir_all(&gdir).unwrap();
    let out = run_cli(&[
        s("STAR"),
        s("--runMode"),
        s("genomeGenerate"),
        s("--genomeDir"),
        p(&gdir),
        s("--genomeFastaFiles"),
        p(&fasta),
        s("--genomeSAindexNbases"),
        s("5"),
        s("--outFileNamePrefix"),
        p(&dir.join("gen_")),
    ])
    .unwrap();
    assert_eq!(out.exit_code, 0);
    (gdir, reads)
}

fn align_args(gdir: &Path, reads: &str, prefix: &Path) -> Vec<String> {
    vec![
        s("star-rs"),
        s("--genomeDir"),
        p(gdir),
        s("--readFilesIn"),
        s(reads),
        s("--outFileNamePrefix"),
        p(prefix),
    ]
}

// ---------------------------------------------------------------- F01

#[test]
fn f01_existing_out_tmp_dir_is_refused_and_preserved() {
    let dir = temp_dir("f01");
    let (gdir, reads) = make_genome(&dir);
    let tmp = dir.join("mytmp");
    std::fs::create_dir_all(&tmp).unwrap();
    std::fs::write(tmp.join("important.txt"), "keep").unwrap();
    let mut args = align_args(&gdir, &p(&reads), &dir.join("out_"));
    args.extend([s("--outTmpDir"), p(&tmp)]);
    let code = run_cli_binary(&args);
    assert_eq!(code, 102);
    assert_eq!(
        std::fs::read_to_string(tmp.join("important.txt")).unwrap(),
        "keep"
    );
    let log = std::fs::read_to_string(dir.join("out_Log.out")).unwrap();
    assert!(log.contains("could not make temporary directory"));
    assert!(log.contains("FATAL ERROR, exiting"));
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn f01_new_out_tmp_dir_is_created_and_removed() {
    let dir = temp_dir("f01b");
    let (gdir, reads) = make_genome(&dir);
    let tmp = dir.join("newtmp");
    let mut args = align_args(&gdir, &p(&reads), &dir.join("out_"));
    args.extend([s("--outTmpDir"), p(&tmp)]);
    assert_eq!(run_cli_binary(&args), 0);
    assert!(!tmp.exists());
    assert!(dir.join("out_Aligned.out.sam").exists());
    // --outTmpKeep All keeps it
    let mut args = align_args(&gdir, &p(&reads), &dir.join("out2_"));
    args.extend([s("--outTmpDir"), p(&tmp), s("--outTmpKeep"), s("All")]);
    assert_eq!(run_cli_binary(&args), 0);
    assert!(tmp.is_dir());
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn f01_star_main_never_removes_tmp_dir_it_did_not_create() {
    let dir = temp_dir("f01c");
    let keep = dir.join("keep");
    std::fs::create_dir_all(&keep).unwrap();
    std::fs::write(keep.join("x"), "x").unwrap();
    let p1 = star_rs::Parameters {
        out_file_tmp: p(&keep),
        out_file_tmp_created: false,
        ..Default::default()
    };
    assert!(!star_rs::sysremovedir_remove_created_tmp(&p1));
    assert!(keep.join("x").exists());
    std::fs::remove_dir_all(dir).unwrap();
}

// ---------------------------------------------------------------- F02

#[test]
fn f02_binary_writes_outputs_with_argv0_star_and_default_prefix() {
    let _guard = CWD_LOCK.lock().unwrap_or_else(|e| e.into_inner());
    let dir = temp_dir("f02");
    let (gdir, reads) = make_genome(&dir);
    let run_dir = dir.join("run");
    std::fs::create_dir_all(&run_dir).unwrap();
    let old = std::env::current_dir().unwrap();
    std::env::set_current_dir(&run_dir).unwrap();
    let code = run_cli_binary(&[
        s("STAR"),
        s("--genomeDir"),
        p(&gdir),
        s("--readFilesIn"),
        p(&reads),
    ]);
    std::env::set_current_dir(old).unwrap();
    assert_eq!(code, 0);
    for f in ["Log.out", "Log.final.out", "Log.progress.out", "Aligned.out.sam", "SJ.out.tab"] {
        assert!(run_dir.join(f).exists(), "{f} missing");
    }
    assert!(!run_dir.join("_STARtmp").exists());
    let log = std::fs::read_to_string(run_dir.join("Log.out")).unwrap();
    assert!(log.starts_with("STAR version=2.7.11b\n"));
    assert!(log.contains("##### Final effective command line:"));
    std::fs::remove_dir_all(dir).unwrap();
}

// ---------------------------------------------------------------- F03

#[test]
fn f03_twopass_basic_maps_pass1_and_inserts_junctions() {
    let dir = temp_dir("f03");
    let (gdir, reads) = make_genome(&dir);
    let prefix = dir.join("tp_");
    let mut args = align_args(&gdir, &p(&reads), &prefix);
    args.extend([s("--twopassMode"), s("Basic")]);
    let result = run_cli(&args).unwrap();
    assert_eq!(result.exit_code, 0);
    let sj1 = std::fs::read_to_string(dir.join("tp__STARpass1/SJ.out.tab")).unwrap();
    assert_eq!(sj1.lines().count(), 1, "pass-1 SJ.out.tab: {sj1}");
    assert!(sj1.starts_with("chr1\t1031\t1500\t1\t1\t0\t20\t"));
    let pass1_final = std::fs::read_to_string(dir.join("tp__STARpass1/Log.final.out")).unwrap();
    assert!(pass1_final.contains("Number of input reads |\t20"));
    let log = std::fs::read_to_string(dir.join("tp_Log.out")).unwrap();
    assert!(log.contains("SJ.out.tab: 1 total junctions"));
    assert!(result.log_stdout.contains("..... started 1st pass mapping"));
    assert!(result.log_stdout.contains("..... inserting junctions into the genome indices"));
    // pass 2: the junction is now annotated (column 6 == 1)
    let sj2 = std::fs::read_to_string(dir.join("tp_SJ.out.tab")).unwrap();
    assert!(sj2.starts_with("chr1\t1031\t1500\t1\t1\t1\t"), "{sj2}");

    // --twopass1readsN limits pass 1
    let prefix = dir.join("tp2_");
    let mut args = align_args(&gdir, &p(&reads), &prefix);
    args.extend([s("--twopassMode"), s("Basic"), s("--twopass1readsN"), s("5")]);
    assert_eq!(run_cli(&args).unwrap().exit_code, 0);
    let pass1_final =
        std::fs::read_to_string(dir.join("tp2__STARpass1/Log.final.out")).unwrap();
    assert!(pass1_final.contains("Number of input reads |\t5"));
    std::fs::remove_dir_all(dir).unwrap();
}

// ---------------------------------------------------------------- F05

#[test]
fn f05_version_prints_version_and_exits_zero() {
    let result = run_cli(&[s("STAR"), s("--runThreadN"), s("2"), s("--version")]).unwrap();
    assert_eq!(result.exit_code, 0);
    assert_eq!(result.usage, "2.7.11b\n");
}

// ---------------------------------------------------------------- F07/F08/U04/U05

fn param_error(extra: &[&str]) -> (i32, String) {
    let mut args = vec![s("STAR"), s("--genomeDir"), s("/nonexistent_star_rs_genome")];
    args.extend(extra.iter().map(|x| s(x)));
    let err = run_cli(&args).unwrap_err();
    fatal_error_code_and_message(&err)
}

#[test]
fn f07_run_thread_n_must_be_positive() {
    for v in ["0", "-1"] {
        let (code, msg) = param_error(&["--runThreadN", v]);
        assert_eq!(code, 102);
        assert!(msg.contains(&format!("runThreadN must be >0, user-defined runThreadN={v}")));
    }
}

#[test]
fn f08_missing_upstream_fatal_checks() {
    let cases: &[(&[&str], &str)] = &[
        (&["--versionGenome", "2.7.4a"], "the version parameter versionGenome cannot be re-defined"),
        (&["--outWigType", "bedGraph"], "generating signal with --outWigType requires sorted BAM"),
        (&["--alignSoftClipAtReferenceEnds", "Maybe"], "unrecognized option in --alignSoftClipAtReferenceEnds   Maybe"),
        (&["--outMultimapperOrder", "SortedByCoordinate"], "unknown/unimplemented value for --outMultimapperOrder: SortedByCoordinate"),
        (&["--sjdbFileChrStartEnd", "x.tab", "--sjdbOverhang", "0"], "pGe.sjdbOverhang <=0 while junctions are inserted"),
        (&["--sjdbFileChrStartEnd", "x.tab", "--genomeLoad", "LoadAndKeep"], "on the fly junction insertion and 2-pass mappng cannot be used with shared memory genome"),
        (&["--readFilesIn", "a", "b", "c"], "number of read mates files > 2: 3"),
        (&["--alignEndsProtrude", "10"], "--alignEndsProtrude 10 requires a second value"),
        (&["--outSJfilterOverhangMin", "30"], "--outSJfilterOverhangMin requires 4 values"),
        (&["--alignSJstitchMismatchNmax", "0"], "--alignSJstitchMismatchNmax requires 4 values"),
        (&["--outSAMtype", "BAM", "Foo"], "unknown value for the word 2 of outSAMtype: Foo"),
        (&["--soloCBtype", "Foo"], "unrecognized option in --soloCBtype=Foo"),
        (&["--limitIObufferSize", "1000", "1000"], "--limitIObufferSize input buffer is too small"),
        (&["--outBAMsortingThreadN", "-1"], "--outBAMsortingThreadN=-1 is negative"),
    ];
    for (extra, expected) in cases {
        let (code, msg) = param_error(extra);
        assert_eq!(code, 102, "{extra:?}: {msg}");
        assert!(msg.contains(expected), "{extra:?}: {msg}");
    }
}

#[test]
fn f08_shared_memory_bam_sort_overflow_is_clean() {
    let (code, msg) = param_error(&[
        "--outBAMsortingThreadN",
        "2000000000",
        "--outSAMtype",
        "BAM",
        "SortedByCoordinate",
    ]);
    assert_eq!(code, 102);
    assert!(msg.contains("is too large"));
}

// ---------------------------------------------------------------- F10/F11/F25/F26

#[test]
fn f10_vector_values_keep_per_token_quotes() {
    assert_eq!(
        parameter_value_tokens("\"a b.fq\" \"c d.fq\"", true, ParType::Str),
        vec!["a b.fq", "c d.fq"]
    );
    assert_eq!(parameter_value_tokens("\"a b.fq\"", true, ParType::Str), vec!["a b.fq"]);
    assert_eq!(parameter_value_tokens("\"\"", true, ParType::Str), vec![""]);
    assert_eq!(parameter_value_tokens("x \"y", true, ParType::Str), vec!["x", "y"]);
    // scalars: first value only, the rest of the line is ignored
    assert_eq!(parameter_value_tokens("2 3", false, ParType::Int), vec!["2"]);
    assert_eq!(parameter_value_tokens("\"a b\" c", false, ParType::Str), vec!["a b"]);
    assert_eq!(parameter_value_tokens("1    // one thread", false, ParType::Int), vec!["1"]);
}

#[test]
fn f10_read_file_names_with_spaces_map() {
    let dir = temp_dir("f10");
    let (gdir, reads) = make_genome(&dir);
    let spaced = dir.join("sp a.fq");
    std::fs::copy(&reads, &spaced).unwrap();
    let result = run_cli(&align_args(&gdir, &p(&spaced), &dir.join("o_"))).unwrap();
    assert_eq!(result.exit_code, 0);
    assert!(result.log_final_out.contains("Number of input reads |\t20"));
    // the @PG CL / commandLineFull re-quotes it like C++ printValues
    assert!(result
        .parameters
        .command_line_full
        .contains(&format!("--readFilesIn \"{}\"   ", p(&spaced))));
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn f11_scalar_trailing_tokens_and_parameter_file_comments() {
    let dir = temp_dir("f11");
    let (gdir, reads) = make_genome(&dir);
    let pf = dir.join("pars.txt");
    std::fs::write(&pf, "runThreadN 1    // one thread\noutSAMstrandField intronMotif junk\n")
        .unwrap();
    let mut args = align_args(&gdir, &p(&reads), &dir.join("o_"));
    args.extend([s("--parametersFiles"), p(&pf), s("--outSAMmapqUnique"), s("60"), s("61")]);
    let result = run_cli(&args).unwrap();
    assert_eq!(result.exit_code, 0);
    assert_eq!(result.parameters.run_thread_n, 1);
    assert_eq!(result.parameters.out_sam_strand_field_type, 1);
    assert_eq!(result.parameters.out_sam_mapq_unique, 60);
    // the C++ error for an unreadable parameters file
    let mut args = align_args(&gdir, &p(&reads), &dir.join("o2_"));
    args.extend([s("--parametersFiles"), p(&dir.join("missing.txt"))]);
    let (code, msg) = fatal_error_code_and_message(&run_cli(&args).unwrap_err());
    assert_eq!(code, 102);
    assert!(msg.starts_with("EXITING because of fatal input ERROR: could not open user-defined parameters file"));
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn f25_empty_quoted_vector_values_do_not_panic() {
    let (code, msg) = param_error(&["--clip3pNbases", "\"\""]);
    assert_eq!(code, 102);
    assert!(msg.contains("clip3pNbases"));
    let (code, msg) = param_error(&["--clipAdapterType", "\"\""]);
    assert_eq!(code, 102);
    assert!(msg.contains("clipAdapterType"));
}

#[test]
fn f26_ascii_whitespace_only() {
    // U+00A0 is not whitespace for C++ streams
    assert_eq!(
        parameter_value_tokens("a\u{a0}b c", true, ParType::Str),
        vec!["a\u{a0}b", "c"]
    );
}

// ---------------------------------------------------------------- F12

#[test]
fn f12_non_utf8_argument_is_a_clean_error() {
    #[cfg(unix)]
    {
        use std::os::unix::ffi::OsStringExt;
        let args = vec![
            std::ffi::OsString::from("star-rs"),
            std::ffi::OsString::from_vec(vec![0xff, 0xfe]),
        ];
        let err = args_from_os(args).unwrap_err();
        let (code, msg) = fatal_error_code_and_message(&err);
        assert_eq!(code, 102);
        assert!(msg.contains("not valid UTF-8"));
    }
    assert_eq!(
        args_from_os(vec![std::ffi::OsString::from("a")]).unwrap(),
        vec!["a"]
    );
}

// ---------------------------------------------------------------- F13

#[test]
fn f13_genome_load_remove_and_load_and_exit() {
    let dir = temp_dir("f13");
    let (gdir, _reads) = make_genome(&dir);
    let args = vec![
        s("star-rs"),
        s("--genomeDir"),
        p(&gdir),
        s("--genomeLoad"),
        s("Remove"),
        s("--outFileNamePrefix"),
        p(&dir.join("rm_")),
    ];
    let (code, msg) = fatal_error_code_and_message(&run_cli(&args).unwrap_err());
    assert_eq!(code, 105);
    assert!(msg.contains("Did not find the genome in memory"));

    let args = vec![
        s("star-rs"),
        s("--genomeDir"),
        p(&gdir),
        s("--genomeLoad"),
        s("LoadAndExit"),
        s("--outFileNamePrefix"),
        p(&dir.join("le_")),
    ];
    let result = run_cli(&args).unwrap();
    assert_eq!(result.exit_code, 0);
    assert!(result.log_stdout.contains("..... loading genome"));
    let log = std::fs::read_to_string(dir.join("le_Log.out")).unwrap();
    assert!(log.contains("LoadAndExit: completed"));
    assert!(!dir.join("le_Aligned.out.sam").exists());
    std::fs::remove_dir_all(dir).unwrap();
}

// ---------------------------------------------------------------- F14

#[test]
fn f14_exit_codes_and_error_text() {
    assert_eq!(
        fatal_error_code_and_message(&fatal_error(104, "msg\n")),
        (104, "msg\n".to_string())
    );
    assert_eq!(
        classify_error_message(
            "EXITING because of FATAL ERROR: could not open genome file /x/chrName.txt\n"
        ),
        105
    );
    assert_eq!(
        classify_error_message(
            "EXITING because of FATAL ERROR in reads input: quality string length is not equal to sequence length\n@r\n"
        ),
        104
    );
    assert_eq!(classify_error_message("some unknown star-rs message"), 102);
    let text = exit_with_error_text("EXITING: x\nSOLUTION: y\n", 0);
    assert!(text.starts_with("\nEXITING: x\nSOLUTION: y\n\n"));
    assert!(text.ends_with(" ...... FATAL ERROR, exiting\n"));
    // limitGenomeGenerateRAM=0 is an ordinary parameter error, also on stderr (STAR-B014;
    // upstream: exit(1) with the message only in Log.out)
    let (code, msg) = param_error(&["--limitGenomeGenerateRAM", "0"]);
    assert_eq!(code, 102);
    assert!(msg.contains("limitGenomeGenerateRAM=0"));
    let err = run_cli(&[
        s("STAR"),
        s("--genomeDir"),
        s("/x"),
        s("--limitGenomeGenerateRAM"),
        s("0"),
    ])
    .unwrap_err();
    assert!(!fatal_error_parts(&err).2);
}

#[test]
fn f14_log_out_is_written_on_parameter_error() {
    let dir = temp_dir("f14");
    let code = run_cli_binary(&[
        s("star-rs"),
        s("--outFileNamePrefix"),
        p(&dir.join("sub/o_")),
        s("--runThreadN"),
        s("0"),
    ]);
    assert_eq!(code, 102);
    let log = std::fs::read_to_string(dir.join("sub/o_Log.out")).unwrap();
    assert!(log.starts_with("STAR version=2.7.11b\n"));
    assert!(log.contains("##### Final user re-defined parameters"));
    assert!(log.contains("runThreadN must be >0"));
    assert!(log.ends_with(" ...... FATAL ERROR, exiting\n"));
    // errors in the initial command-line scan happen before Log.out exists
    let code = run_cli_binary(&[
        s("star-rs"),
        s("--outFileNamePrefix"),
        p(&dir.join("o2_")),
        s("--noSuchParameter"),
        s("1"),
    ]);
    assert_eq!(code, 102);
    assert!(!dir.join("o2_Log.out").exists());
    std::fs::remove_dir_all(dir).unwrap();
}

// ---------------------------------------------------------------- F15

#[test]
fn f15_logs_are_not_echoed_to_stdout_or_stderr() {
    let dir = temp_dir("f15");
    let (gdir, reads) = make_genome(&dir);
    let result = run_cli(&align_args(&gdir, &p(&reads), &dir.join("o_"))).unwrap();
    // stdout gets only the short progress lines, like C++ logStdOut
    assert!(!result.log_stdout.contains("Number of input reads"));
    assert!(!result.log_stdout.contains("##### Command Line"));
    std::fs::remove_dir_all(dir).unwrap();
}

// ---------------------------------------------------------------- F21

#[test]
fn f21_cpp_unsigned_parsing() {
    assert_eq!(parse_cpp_uint("x", "-1").unwrap(), u64::MAX);
    assert_eq!(parse_cpp_uint("x", "5000000000").unwrap(), 5_000_000_000);
    assert_eq!(parse_cpp_uint("x", "99999999999999999999999").unwrap(), u64::MAX);
    assert!(parse_cpp_uint("x", "abc").is_err());
    assert!(parse_cpp_uint("x", "2x").is_err());
    assert_eq!(parse_cpp_u16("x", "70000").unwrap(), 65535);
    assert_eq!(parse_cpp_u16("x", "-1").unwrap(), 65535);
    assert_eq!(parse_cpp_int("x", "-7").unwrap(), -7);
    assert_eq!(parse_cpp_int("x", "99999999999").unwrap(), i32::MAX);
    assert_eq!(format_cpp_double(0.66), "0.66");
    assert_eq!(format_cpp_double(1e-5), "1e-05");
    assert_eq!(format_cpp_double(-0.25), "-0.25");
    assert_eq!(format_cpp_double(1000000.0), "1e+06");
    assert_eq!(format_cpp_double(10.0), "10");
    assert_eq!(format_parameter_value("readFilesIn", "a  b"), "a   b   ");
    assert_eq!(format_parameter_value("outFilterMismatchNmax", "-1"), "18446744073709551615");
}

#[test]
fn f21_large_and_negative_unsigned_values_are_accepted() {
    let dir = temp_dir("f21");
    let (gdir, reads) = make_genome(&dir);
    let mut args = align_args(&gdir, &p(&reads), &dir.join("o_"));
    args.extend([
        s("--alignIntronMax"),
        s("5000000000"),
        s("--outFilterMismatchNmax"),
        s("-1"),
        s("--outSAMflagOR"),
        s("70000"),
        s("--readQualityScoreBase"),
        s("200"),
    ]);
    let result = run_cli(&args).unwrap();
    assert_eq!(result.exit_code, 0);
    assert_eq!(result.parameters.align_intron_max, u32::MAX);
    assert_eq!(result.parameters.out_filter_mismatch_nmax, u32::MAX);
    assert_eq!(result.parameters.out_sam_flag_or, 65535);
    std::fs::remove_dir_all(dir).unwrap();
}

// ---------------------------------------------------------------- F22

#[test]
fn f22_quant_transcriptome_bam_compression_threshold() {
    let mut p1 = star_rs::Parameters::default();
    let args = vec![
        s("STAR"),
        s("--quantMode"),
        s("TranscriptomeSAM"),
        s("--quantTranscriptomeBAMcompression"),
        s("-3"),
        s("--quantTranscriptomeSAMoutput"),
        s("Unknown"),
    ];
    star_rs::parameters_l310_parameters_inputparameters(
        &mut p1,
        &args,
        star_rs::cli::PARAMETERS_DEFAULT,
        &[],
        None,
        &[],
    )
    .unwrap();
    assert!(p1.quant_tr_sam_yes);
    assert!(!p1.quant_tr_sam_bam_yes);
    assert!(!p1.quant_tr_sam_indel && !p1.quant_tr_sam_soft_clip && !p1.quant_tr_sam_single_end);
}
