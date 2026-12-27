use crate::io_utils::CWhitespace;
use std::collections::BTreeSet;
use std::io::Write;
use std::path::Path;

use crate::{
    genome_l15_genome_genome,
    star_l58_main,
    transcriptome_l7_transcriptome_transcriptome, transcriptome_l156_transcriptome_quantsoutput,
};
use crate::{Parameters, StarMainResult, Transcriptome};

pub const PARAMETERS_DEFAULT: &str = include_str!("parametersDefault");

fn bgzf_compress_bam_bytes(bam: &[u8], compression_level: i32) -> Result<Vec<u8>, String> {
    crate::bam_functions::bgzf_compress_bam(bam, compression_level)
}

/// Command-line arguments (lossy UTF-8 conversion; kept for library users).
pub fn cli_args() -> Vec<String> {
    std::env::args_os()
        .map(|arg| arg.to_string_lossy().into_owned())
        .collect()
}

/// Command-line arguments as UTF-8 strings. star-rs handles parameter values
/// and paths as UTF-8, so a non-UTF-8 argument is a fatal parameter error
/// (instead of the panic of `std::env::args`).
pub fn cli_args_os() -> Result<Vec<String>, String> {
    args_from_os(std::env::args_os())
}

/// Convert OS arguments to UTF-8 strings (see [`cli_args_os`]).
pub fn args_from_os(
    args_os: impl IntoIterator<Item = std::ffi::OsString>,
) -> Result<Vec<String>, String> {
    let mut args = Vec::new();
    for arg in args_os {
        match arg.into_string() {
            Ok(arg) => args.push(arg),
            Err(arg) => {
                return Err(crate::error_warning::fatal_error(
                    crate::error_warning::EXIT_CODE_PARAMETER,
                    format!(
                        "EXITING because of FATAL INPUT ERROR: command-line argument is not valid UTF-8: {}\nSOLUTION: star-rs requires UTF-8 parameter values and file names; rename the file or use a symbolic link with a UTF-8 name\n",
                        arg.to_string_lossy()
                    ),
                ));
            }
        }
    }
    Ok(args)
}

/// State shared between the CLI driver and its error handler.
#[derive(Clone, Debug, Default)]
pub struct CliContext {
    /// Log.out path, once it has been created (C++ creates it right after
    /// scanning the initial command-line parameters).
    pub log_out_path: Option<String>,
    /// Log.out text accumulated before the main run (parameters, genome),
    /// plus, after a fatal error in the run, what the run had logged.
    pub log_main: String,
    /// stdout timeline upstream would already have printed when a fatal
    /// error occurs (it streams it); the binary prints it before the error.
    /// Empty when the stdout log goes to Log.std.out (--outStd not Log).
    pub log_stdout: String,
}

/// Library entry point. Runs STAR in-process and returns the result.
///
/// Library callers that use argv[0] == "STAR" and the default
/// `--outFileNamePrefix ./` get an in-memory run without filesystem side
/// effects (no Log.out, outputs or temporary directories in the current
/// directory). The `star-rs` binary always uses [`run_cli_binary`], which
/// behaves like upstream STAR regardless of argv[0].
pub fn run_cli(args: &[String]) -> Result<StarMainResult, String> {
    run_cli_impl(args, false, &mut CliContext::default())
}

/// Output mode of a CLI run: file-writing runs stream their outputs to the
/// files while mapping; the binary also streams the --outStd output to
/// stdout. Library runs keep the --outStd output in the result (printed by
/// `print_result`), and the in-memory library mode (P2) keeps everything.
fn cli_output_mode(binary: bool, write_files: bool) -> crate::in_out_streams::OutputMode {
    crate::in_out_streams::OutputMode {
        files: write_files,
        stdout: binary && write_files,
    }
}

/// Entry point of the `star-rs` binary: runs STAR, writes stdout/stderr like
/// upstream and returns the process exit code.
pub fn run_cli_binary(args: &[String]) -> i32 {
    let mut ctx = CliContext::default();
    match run_cli_impl(args, true, &mut ctx) {
        Ok(result) => match print_result_stdout_mode(&result, cli_output_mode(true, true)) {
            Ok(()) => result.exit_code,
            // C++ is killed by SIGPIPE when the reader of --outStd closes the
            // pipe; report the conventional 128+SIGPIPE status quietly.
            Err(err) if err.kind() == std::io::ErrorKind::BrokenPipe => 141,
            Err(err) => {
                report_fatal_error(
                    &ctx,
                    &crate::error_warning::fatal_error(
                        crate::error_warning::EXIT_CODE_FILE_WRITE,
                        format!("EXITING because of fatal OUTPUT error: could not write to stdout: {}\n", err),
                    ),
                )
            }
        },
        // the reader of the --outStd stream closed the pipe while mapping
        Err(err) if crate::in_out_streams::is_stdout_broken_pipe_error(&err) => 141,
        Err(err) => {
            // C++ streams the stdout timeline: what it had printed before
            // the error is kept (a3-5, a7-3)
            if !ctx.log_stdout.is_empty() {
                let mut stdout = std::io::stdout().lock();
                let _ = stdout.write_all(ctx.log_stdout.as_bytes());
                let _ = stdout.flush();
            }
            report_fatal_error(&ctx, &err)
        }
    }
}

/// stdout header written by STAR.cpp:77-79 after the parameters are read.
fn stdout_run_header(command_line: &str, raw_time: libc::time_t) -> String {
    format!(
        "\t{}\n\tSTAR version: {}   compiled: {}\n{} ..... started STAR run\n",
        command_line,
        "2.7.11b",
        "COMPILATION_TIME_PLACE",
        crate::timefunctions_l14_timemonthdaytime(raw_time)
    )
}

/// Keep the logs of a run that failed: `stdout` is the stdout timeline so
/// far, `progress` the Log.progress.out text. With --outStd other than Log
/// the stdout log is the file Log.std.out (written here); Log.progress.out
/// is written for mapping runs (upstream opens it in Parameters).
fn keep_logs_on_error(
    ctx: &mut CliContext,
    write_files: bool,
    prefix: &str,
    out_std: &str,
    stdout: String,
    progress: Option<&str>,
) {
    if write_files && !prefix.is_empty() && prefix != "-" {
        if let Some(progress) = progress
            && !progress.is_empty()
        {
            let _ = std::fs::write(format!("{}Log.progress.out", prefix), progress);
        }
        if out_std != "Log" {
            if !stdout.is_empty() {
                let _ = std::fs::write(format!("{}Log.std.out", prefix), &stdout);
            }
            ctx.log_stdout.clear();
            return;
        }
    }
    ctx.log_stdout = if out_std == "Log" { stdout } else { String::new() };
}

/// Create the empty Aligned.out.sam upstream leaves after a fatal error (it
/// is opened at parameter parsing); an existing file is not touched.
fn leave_empty_sam(path: Option<&str>) {
    if let Some(path) = path {
        let _ = std::fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(path);
    }
}

/// Print a fatal error like C++ `exitWithError` (stderr and Log.out) and
/// return its exit code.
pub fn report_fatal_error(ctx: &CliContext, err: &str) -> i32 {
    let (code, message, log_only) = crate::error_warning::fatal_error_parts(err);
    let raw_time = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|duration| duration.as_secs() as libc::time_t)
        .unwrap_or(0);
    let text = if log_only {
        message.clone()
    } else {
        crate::error_warning::exit_with_error_text(&message, raw_time)
    };
    if !log_only {
        let mut stderr = std::io::stderr().lock();
        let _ = stderr.write_all(text.as_bytes());
        let _ = stderr.flush();
    }
    if let Some(path) = &ctx.log_out_path {
        let mut contents = ctx.log_main.clone();
        contents.push_str(&text);
        let _ = std::fs::write(path, contents);
    }
    code
}

fn now_raw_time() -> libc::time_t {
    std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|duration| duration.as_secs() as libc::time_t)
        .unwrap_or(0)
}

/// C++ `createDirectory(outFileNamePrefix, ...)` (streamFuns.cpp:10): create
/// the directory part of the prefix and its parents.
fn create_prefix_directory(prefix: &str) -> Result<(), String> {
    let dir_path = match prefix.rfind('/') {
        Some(pos) => &prefix[..=pos],
        None => return Ok(()),
    };
    if Path::new(dir_path).is_dir() {
        return Ok(());
    }
    std::fs::create_dir_all(dir_path).map_err(|err| {
        crate::error_warning::fatal_error(
            crate::error_warning::EXIT_CODE_PARAMETER,
            format!(
                "EXITING because of fatal OUTPUT FILE error: could not create output directory: {} for --outFileNamePrefix {}\n ERROR: {}\nSOLUTION: check the path and permissions.\n",
                dir_path.trim_end_matches('/'),
                prefix,
                err
            ),
        )
    })
}

fn read_parameter_files(names: &[String]) -> Result<Vec<(String, String)>, String> {
    let mut files = Vec::new();
    if names.first().map(String::as_str).unwrap_or("-") == "-" {
        return Ok(files);
    }
    for file_name in names {
        let contents = std::fs::read(file_name).map_err(|_| {
            crate::error_warning::fatal_error(
                crate::error_warning::EXIT_CODE_PARAMETER,
                format!(
                    "EXITING because of fatal input ERROR: could not open user-defined parameters file {}\n",
                    file_name
                ),
            )
        })?;
        files.push((
            file_name.clone(),
            String::from_utf8_lossy(&contents).into_owned(),
        ));
    }
    Ok(files)
}

fn run_cli_impl(
    args: &[String],
    binary: bool,
    ctx: &mut CliContext,
) -> Result<StarMainResult, String> {
    if args.len() <= 1 || (args.len() == 2 && (args[1] == "-h" || args[1] == "--help")) {
        return star_l58_main(
            args,
            Parameters::default(),
            PARAMETERS_DEFAULT.as_bytes(),
            None,
            None,
            None,
            None,
            &BTreeSet::new(),
            &[],
            &[],
        );
    }
    // Parameters.cpp:339-342: --version anywhere prints the version, exit 0
    if args.iter().skip(1).any(|arg| arg == "--version") {
        return Ok(StarMainResult {
            usage: "2.7.11b\n".to_string(),
            exit_code: 0,
            ..Default::default()
        });
    }

    let initial = crate::parameters_initial_scan(args, PARAMETERS_DEFAULT)?;
    let initial_prefix = crate::parameters_scanned_values(&initial, "outFileNamePrefix")
        .into_iter()
        .next()
        .unwrap_or_default();
    let write_files = binary
        || !(args.first().map(String::as_str) == Some("STAR") && initial_prefix == "./");
    if write_files {
        create_prefix_directory(&initial_prefix)?;
        let log_path = format!("{}Log.out", initial_prefix);
        std::fs::write(&log_path, "").map_err(|_| {
            crate::error_warning::fatal_error(
                crate::error_warning::EXIT_CODE_PARAMETER,
                format!(
                    "EXITING because of FATAL ERROR: could not create output file: {}\nSOLUTION: check if the path {} exists and you have permissions to write there\n",
                    log_path, initial_prefix
                ),
            )
        })?;
        ctx.log_out_path = Some(log_path);
    }

    let parameter_files =
        read_parameter_files(&crate::parameters_scanned_values(&initial, "parametersFiles"))?;
    let all_sources =
        crate::parameters_scan_all_sources(args, PARAMETERS_DEFAULT, &parameter_files)?;
    let manifest_name = crate::parameters_scanned_values(&all_sources, "readFilesManifest")
        .into_iter()
        .next()
        .unwrap_or_else(|| "-".to_string());
    let manifest_contents = if manifest_name == "-" {
        None
    } else {
        // ifstrOpen in Parameters_readFilesInit.cpp:98
        // bytes, converted lossily: a non-UTF-8 byte is not an open error (a6-5)
        Some(std::fs::read(&manifest_name).map(|b| String::from_utf8_lossy(&b).into_owned()).map_err(|_| {
            crate::error_warning::fatal_error(
                crate::error_warning::EXIT_CODE_FILE_OPEN,
                format!(
                    "Parameters_readFilesInit.cpp:98:readFilesInit: exiting because of *INPUT FILE* error: could not open input file {}\nSolution: check that the file exists and you have read permission for this file\n          SOLUTION: check the path and permissions for readFilesManifest = {}\n",
                    manifest_name, manifest_name
                ),
            )
        })?)
    };
    // CB whitelists are only read when STARsolo is used (C++ ignores them
    // otherwise).
    let solo_type = crate::parameters_scanned_values(&all_sources, "soloType")
        .into_iter()
        .next()
        .unwrap_or_else(|| "None".to_string());
    let mut whitelist_names = if solo_type == "None" {
        Vec::new()
    } else {
        crate::parameters_scanned_values(&all_sources, "soloCBwhitelist")
    };
    whitelist_names.sort();
    whitelist_names.dedup();
    let mut whitelist_contents = Vec::new();
    for file_name in whitelist_names {
        if file_name != "-" && file_name != "None" {
            // a file that cannot be read is reported by ParametersSolo
            // initialize (ifstrOpen, after the other solo parameter checks)
            if let Ok(bytes) = std::fs::read(&file_name) {
                let contents = String::from_utf8_lossy(&bytes).into_owned();
                whitelist_contents.push((file_name, contents));
            }
        }
    }

    let mut parameters = Parameters::default();
    let mut log_on_error = String::new();
    let scan_state = match crate::parameters_inputparameters_logged(
        &mut parameters,
        args,
        PARAMETERS_DEFAULT,
        &parameter_files,
        manifest_contents.as_deref(),
        &whitelist_contents,
        &mut log_on_error,
    ) {
        Ok(state) => state,
        Err(err) => {
            ctx.log_main = log_on_error;
            return Err(err);
        }
    };
    // the parsed whitelist lives in parameters.p_solo; do not keep the file text for the run
    drop(whitelist_contents);
    ctx.log_main = scan_state.log_main.clone();
    if let Some(path) = &ctx.log_out_path {
        parameters.out_log_file_name = path.clone();
    }

    let run_mode = parameters
        .run_mode_in
        .first()
        .cloned()
        .unwrap_or_else(|| "alignReads".to_string());
    let align_reads_mode = run_mode == "alignReads" || run_mode.is_empty();
    let out_prefix = parameters.out_file_name_prefix.clone();
    let out_std = parameters.out_std.clone();
    // Parameters.cpp:660-673 opens <prefix>Aligned.out.sam while parsing the
    // parameters, so a later fatal error leaves an empty file behind.
    let empty_sam_on_error = (write_files
        && align_reads_mode
        && !out_prefix.is_empty()
        && out_prefix != "-"
        && out_std != "SAM"
        && parameters.out_sam_type.first().map(String::as_str) == Some("SAM"))
    .then(|| format!("{}Aligned.out.sam", out_prefix));

    // Parameters.cpp:584: Log.progress.out is created for mapping runs
    if write_files && align_reads_mode && !out_prefix.is_empty() && out_prefix != "-" {
        let _ = std::fs::write(format!("{}Log.progress.out", out_prefix), "");
    }

    if write_files {
        prepare_run_directories(&mut parameters, &scan_state, align_reads_mode)?;
    }

    // C++ opens the read files in Parameters::inputParameters, i.e. before
    // the genome is loaded (a6-8). Only stat them here: opening and closing a
    // FIFO would discard data.
    if align_reads_mode && parameters.run_restart_type != 1 {
        check_read_files_exist(&parameters, &mut ctx.log_main)
            .inspect_err(|_| leave_empty_sam(empty_sam_on_error.as_deref()))?;
    }

    let mut genome_load_stdout = String::new();
    let genome = if align_reads_mode {
        let mut load = crate::parameters_chimeric::GenomeLoadResult::default();
        let genome = match load_genome_from_parameters_into(&mut parameters, &mut load) {
            Ok(genome) => genome,
            Err(err) => {
                // STAR.cpp:77-79 header, then what Genome::genomeLoad has
                // already written to stdout and Log.out (a3-4)
                let raw_time = now_raw_time();
                let load_stdout = if load.log_stdout.is_empty() {
                    format!("{} ..... loading genome\n", crate::timefunctions_l14_timemonthdaytime(raw_time))
                } else {
                    std::mem::take(&mut load.log_stdout)
                };
                let stdout = format!("{}{}", stdout_run_header(&parameters.command_line, raw_time), load_stdout);
                ctx.log_main.push_str(&load.log_main);
                keep_logs_on_error(ctx, write_files, &out_prefix, &out_std, stdout, None);
                leave_empty_sam(empty_sam_on_error.as_deref());
                return Err(err);
            }
        };
        ctx.log_main.push_str(&load.log_main);
        genome_load_stdout = load.log_stdout.clone();
        if load.removed_shared_memory {
            // star-rs never keeps genomes in shared memory, so there is never
            // a genome to remove (Genome_genomeLoad.cpp:190-194).
            return Err(crate::error_warning::fatal_error(
                crate::error_warning::EXIT_CODE_GENOME_FILES,
                "EXITING: Did not find the genome in memory, did not remove any genomes from shared memory\n",
            ));
        }
        if load.load_and_exit {
            let raw_time = now_raw_time();
            let mut result = StarMainResult {
                exit_code: 0,
                ..Default::default()
            };
            result.log_stdout = format!(
                "\t{}\n\tSTAR version: {}   compiled: {}\n{} ..... started STAR run\n{}",
                parameters.command_line,
                "2.7.11b",
                "COMPILATION_TIME_PLACE",
                crate::timefunctions_l14_timemonthdaytime(raw_time),
                genome_load_stdout
            );
            result.log_main = std::mem::take(&mut ctx.log_main);
            result.log_main.push_str("WARNING: star-rs does not support shared memory: the genome was loaded and checked, but it is not kept in RAM\n");
            result.parameters = parameters;
            if write_files {
                write_log_out(&result)?;
            }
            return Ok(result);
        }
        if parameters.p_ge.g_load == "LoadAndKeep" || parameters.p_ge.g_load == "LoadAndRemove" {
            ctx.log_main.push_str(&format!(
                "WARNING: star-rs does not support shared memory: --genomeLoad {} is treated as NoSharedMemory\n",
                parameters.p_ge.g_load
            ));
        }
        Some(genome)
    } else {
        None
    };

    let existing_read_files = existing_read_files_from_args(args, Some(&parameters));

    // genomeGenerate moves Log.out into --genomeDir (Genome_genomeGenerate.cpp:103-111);
    // a later fatal error is then written there
    let moved_log_path = (run_mode == "genomeGenerate")
        .then(|| format!("{}Log.out", parameters.p_ge.g_dir));
    let output_mode = cli_output_mode(binary, write_files);
    let mut result = StarMainResult::default();
    let run = crate::star::star_main_into(
        args,
        parameters,
        PARAMETERS_DEFAULT.as_bytes(),
        genome,
        // The transcriptome is loaded inside star_l58_main after junction
        // insertion and the 1st pass (STAR.cpp:172-175), see
        // `load_transcriptome_from_parameters`.
        None,
        None,
        None,
        &existing_read_files,
        &[],
        &[],
        output_mode,
        &mut result,
    );
    if let Err(err) = run {
        if let (Some(old), Some(moved)) = (&ctx.log_out_path, &moved_log_path)
            && !Path::new(old).exists()
            && Path::new(moved).exists()
        {
            ctx.log_out_path = Some(moved.clone());
        }
        // what upstream had already written to Log.out / stdout /
        // Log.progress.out before the error (a3-5, a7-3, a2-4, a6-6)
        ctx.log_main.push_str(&result.log_main);
        let mut stdout = std::mem::take(&mut result.log_stdout);
        insert_genome_load_stdout(&mut stdout, &genome_load_stdout);
        let progress = align_reads_mode.then_some(result.log_progress.as_str());
        keep_logs_on_error(ctx, write_files, &out_prefix, &out_std, stdout, progress);
        leave_empty_sam(empty_sam_on_error.as_deref());
        return Err(err);
    }

    // Log.out: parameter and genome-loading log, then the run log
    let mut log_main = ctx.log_main.clone();
    log_main.push_str(&result.log_main);
    result.log_main = log_main;
    insert_genome_load_stdout(&mut result.log_stdout, &genome_load_stdout);

    if write_files {
        write_log_out(&result)?;
        if result.exit_code == 0 {
            write_result_files(&result, output_mode)?;
        }
    }

    Ok(result)
}

/// The genome-loading stdout lines follow "..... started STAR run".
fn insert_genome_load_stdout(log_stdout: &mut String, genome_load_stdout: &str) {
    if !genome_load_stdout.is_empty() {
        let marker = " ..... started STAR run\n";
        if let Some(pos) = log_stdout.find(marker) {
            log_stdout.insert_str(pos + marker.len(), genome_load_stdout);
        }
    }
}

/// Missing read files give the upstream error before any genome I/O
/// (Parameters_openReadsFiles.cpp:14-18, 52-62).
fn check_read_files_exist(parameters: &Parameters, log_main: &mut String) -> Result<(), String> {
    // Parameters.cpp:827: reads are opened only for alignReads without
    // --genomeLoad Remove/LoadAndExit
    if parameters.run_mode_in.first().map(String::as_str) != Some("alignReads")
        || parameters.p_ge.g_load == "Remove"
        || parameters.p_ge.g_load == "LoadAndExit"
    {
        return Ok(());
    }
    if parameters.read_files_command_string.is_empty() {
        // same file names as the stream opener (parameters_open_read_input_streams);
        // a one-line --readFilesManifest uses its file, not readFilesIn
        // (upstream opens the default readFilesIn "Read1" there, see UPSTREAM_BUGS)
        let n_streams = if parameters.read_files_names.is_empty() {
            parameters.read_files_in.len()
        } else {
            parameters.read_files_names.len()
        };
        for ii in 0..n_streams {
            let rf_name = parameters
                .read_files_names
                .get(ii)
                .and_then(|v| v.first())
                .cloned()
                .unwrap_or_else(|| {
                    format!(
                        "{}{}",
                        parameters.read_files_prefix_final,
                        parameters.read_files_in.get(ii).cloned().unwrap_or_default()
                    )
                });
            if std::fs::metadata(&rf_name).is_err() {
                return Err(crate::error_warning::fatal_error(
                    crate::error_warning::EXIT_CODE_PARAMETER,
                    format!(
                        "EXITING because of fatal input ERROR: could not open readFilesIn={}\n",
                        rf_name
                    ),
                ));
            }
        }
        return Ok(());
    }
    for files in &parameters.read_files_names {
        for file_name in files.iter().take(parameters.read_files_n as usize) {
            if std::fs::metadata(file_name).is_err() {
                log_main.push_str(&crate::error_warning::warning_message_stderr(&format!(
                    " Could not ls {}",
                    file_name
                )));
                return Err(crate::error_warning::fatal_error(
                    crate::error_warning::EXIT_CODE_PARAMETER,
                    format!(
                        "EXITING: because of fatal INPUT file error: could not open read file: {}\nSOLUTION: check that this file exists and has read permision.\n",
                        file_name
                    ),
                ));
            }
        }
    }
    Ok(())
}

/// Transcriptome for --quantMode / STARsolo (C++ `new Transcriptome(P)`,
/// STAR.cpp:172-175). Must be called after on-the-fly junction insertion and
/// the 2-pass 1st pass, which write the annotation tables to
/// `sjdbInsert.outDir` when --sjdbGTFfile is given at the mapping step.
pub fn load_transcriptome_from_parameters(parameters: &Parameters) -> Result<Transcriptome, String> {
    let tr_info_dir = if parameters.p_ge.sjdb_gtf_file == "-" {
        parameters.p_ge.g_dir.clone()
    } else {
        parameters.sjdb_insert_out_dir.clone()
    };
    let gene_info_path = format!("{}/geneInfo.tab", tr_info_dir);
    let gene_info = crate::io_utils::read_to_string_lossy(&gene_info_path).map_err(|_| {
        crate::error_warning::fatal_error(
            crate::error_warning::EXIT_CODE_FILE_OPEN,
            format!(
                "Transcriptome.cpp:18:Transcriptome: exiting because of *INPUT FILE* error: could not open input file {}\nSolution: check that the file exists and you have read permission for this file\n          SOLUTION: utilize --sjdbGTFfile /path/to/annotations.gtf option at the genome generation step or mapping step\n",
                gene_info_path
            ),
        )
    })?;
    let transcript_info =
        crate::io_utils::read_to_string_lossy(Path::new(&tr_info_dir).join("transcriptInfo.tab")).ok();
    let exon_info = crate::io_utils::read_to_string_lossy(Path::new(&tr_info_dir).join("exonInfo.tab")).ok();
    let exon_ge_tr_info =
        crate::io_utils::read_to_string_lossy(Path::new(&tr_info_dir).join("exonGeTrInfo.tab")).ok();
    let (mut transcriptome, _, _log) = transcriptome_l7_transcriptome_transcriptome(
        parameters.quant_yes,
        parameters.p_ge.transform.out_quant,
        &parameters.p_ge.sjdb_gtf_file,
        &parameters.p_ge.g_dir,
        &parameters.sjdb_insert_out_dir,
        &parameters.p_ge.g_dir,
        // C++ Transcriptome.cpp:32 loads transcript/exon info for trSAM, gene and Ex50pAS
        parameters.quant_tr_sam_yes
            || parameters.quant_gene_yes
            || parameters.quant_gene_full_ex50p_as_yes,
        parameters.quant_ge_count_yes || parameters.quant_gene_yes,
        parameters.quant_gene_full_yes
            || parameters.quant_gene_full_exon_over_intron_yes
            || parameters.quant_gene_full_ex50p_as_yes,
        &gene_info,
        transcript_info.as_deref(),
        exon_info.as_deref(),
        exon_ge_tr_info.as_deref(),
    )?;
    if parameters.quant_ge_count_yes {
        crate::transcriptome_l150_transcriptome_quantsallocate(
            &mut transcriptome,
            true,
        );
    }
    Ok(transcriptome)
}

/// Temporary and run-time directories, created during parameter processing in
/// C++ (Parameters.cpp:483-497, 638-639, 788-795, 1008-1016).
fn prepare_run_directories(
    p: &mut Parameters,
    scan_state: &crate::parameter_info::ParametersScanState,
    align_reads_mode: bool,
) -> Result<(), String> {
    let user_tmp_dir = crate::parameters_scanned_values(scan_state, "outTmpDir")
        .first()
        .is_some_and(|dir| dir != "-");
    crate::sysremovedir_prepare_tmp_dir(p, user_tmp_dir)?;
    if align_reads_mode && p.out_bam_coord && !p.out_bam_sort_tmp_dir.is_empty() {
        let _ = crate::create_dir_with_perm(&p.out_bam_sort_tmp_dir, p.run_dir_perm);
    }
    if p.two_pass_yes && !p.two_pass_dir.is_empty() {
        crate::sysremovedir_recreate_star_dir(&p.two_pass_dir, p.run_dir_perm, "pass1 directory")?;
    }
    if align_reads_mode && p.sjdb_insert_yes && !p.sjdb_insert_out_dir.is_empty() {
        crate::sysremovedir_recreate_star_dir(
            &p.sjdb_insert_out_dir,
            p.run_dir_perm,
            "run-time genome directory directory",
        )?;
    }
    Ok(())
}

fn write_log_out(result: &StarMainResult) -> Result<(), String> {
    let prefix = &result.parameters.out_file_name_prefix;
    if prefix.is_empty() || prefix == "-" {
        return Ok(());
    }
    let path = if result.parameters.out_log_file_name.is_empty() {
        format!("{}Log.out", prefix)
    } else {
        result.parameters.out_log_file_name.clone()
    };
    std::fs::write(&path, &result.log_main).map_err(|e| {
        crate::error_warning::fatal_error(
            crate::error_warning::EXIT_CODE_FILE_WRITE,
            format!("EXITING because of fatal OUTPUT error: could not write {}: {}\n", path, e),
        )
    })
}

fn write_result_files(
    result: &StarMainResult,
    mode: crate::in_out_streams::OutputMode,
) -> Result<(), String> {
    if result.parameters.out_file_name_prefix.is_empty() {
        return Ok(());
    }
    let prefix = &result.parameters.out_file_name_prefix;
    // Mapping outputs written while mapping (star_l58_main_with_output).
    let mapping_run = result
        .parameters
        .run_mode_in
        .first()
        .is_none_or(|mode| mode == "alignReads" || mode.is_empty());
    let streamed = mode.files && mapping_run;
    if !result.log_progress.is_empty() {
        let path = format!("{}Log.progress.out", prefix);
        if let Some(parent) = Path::new(&path).parent()
            && !parent.as_os_str().is_empty()
        {
            std::fs::create_dir_all(parent).map_err(|e| e.to_string())?;
        }
        std::fs::write(path, &result.log_progress).map_err(|e| e.to_string())?;
    }
    if result.parameters.out_std != "Log" && !result.log_stdout.is_empty() {
        let path = format!("{}Log.std.out", prefix);
        if let Some(parent) = Path::new(&path).parent()
            && !parent.as_os_str().is_empty()
        {
            std::fs::create_dir_all(parent).map_err(|e| e.to_string())?;
        }
        std::fs::write(path, &result.log_stdout).map_err(|e| e.to_string())?;
    }
    if !result.log_final_out.is_empty() {
        let path = format!("{}Log.final.out", prefix);
        if let Some(parent) = Path::new(&path).parent()
            && !parent.as_os_str().is_empty()
        {
            std::fs::create_dir_all(parent).map_err(|e| e.to_string())?;
        }
        std::fs::write(path, &result.log_final_out).map_err(|e| e.to_string())?;
    }
    // STARsolo outputs (and soloCellFiltering outputs) are written to disk
    // while they are computed, as upstream does: nothing to write here.
    if !streamed
        && result.parameters.out_sam_bool
        && result.parameters.out_std != "SAM"
        && !result.parameters.out_sam_contents.is_empty()
    {
        let path = format!("{}Aligned.out.sam", prefix);
        if let Some(parent) = Path::new(&path).parent()
            && !parent.as_os_str().is_empty()
        {
            std::fs::create_dir_all(parent).map_err(|e| e.to_string())?;
        }
        std::fs::write(path, &result.parameters.out_sam_contents).map_err(|e| e.to_string())?;
    }
    if !streamed && result.parameters.out_bam_unsorted && result.parameters.out_std != "BAM_Unsorted" {
        let path = format!("{}Aligned.out.bam", prefix);
        if let Some(parent) = Path::new(&path).parent()
            && !parent.as_os_str().is_empty()
        {
            std::fs::create_dir_all(parent).map_err(|e| e.to_string())?;
        }
        let mut bam = result.parameters.out_bam_unsorted_header.clone();
        for chunk in &result.read_chunks {
            if let Some(out_bam) = &chunk.chunk_out_bam_unsorted {
                bam.extend_from_slice(&out_bam.bgzf_bam);
            }
        }
        std::fs::write(
            path,
            bgzf_compress_bam_bytes(&bam, result.parameters.out_bam_compression)?,
        )
        .map_err(|e| e.to_string())?;
    }
    if !streamed
        && result.parameters.out_bam_coord
        && result.parameters.out_std != "BAM_SortedByCoordinate"
        && let Some(bam_sort) = &result.bam_sort
        && !bam_sort.output_bam.is_empty()
    {
        let path = format!("{}Aligned.sortedByCoord.out.bam", prefix);
        if let Some(parent) = Path::new(&path).parent()
            && !parent.as_os_str().is_empty()
        {
            std::fs::create_dir_all(parent).map_err(|e| e.to_string())?;
        }
        std::fs::write(
            path,
            bgzf_compress_bam_bytes(
                &bam_sort.output_bam,
                result.parameters.out_bam_compression,
            )?,
        )
        .map_err(|e| e.to_string())?;
    }
    if !streamed && result.parameters.quant_tr_sam_bam_yes && result.parameters.out_std != "BAM_Quant" {
        let path = format!("{}Aligned.toTranscriptome.out.bam", prefix);
        if let Some(parent) = Path::new(&path).parent()
            && !parent.as_os_str().is_empty()
        {
            std::fs::create_dir_all(parent).map_err(|e| e.to_string())?;
        }
        let mut bam = result.parameters.out_quant_bam_header.clone();
        for process_chunk in &result.process_chunks {
            for map_chunk in &process_chunk.map_chunks {
                bam.extend_from_slice(&map_chunk.quant_bam_output);
            }
        }
        std::fs::write(
            path,
            bgzf_compress_bam_bytes(&bam, result.parameters.quant_tr_sam_bam_compression)?,
        )
        .map_err(|e| e.to_string())?;
    }
    if !streamed && result.parameters.p_ch.out_chim_sam_opened {
        let path = format!("{}Chimeric.out.sam", prefix);
        if let Some(parent) = Path::new(&path).parent()
            && !parent.as_os_str().is_empty()
        {
            std::fs::create_dir_all(parent).map_err(|e| e.to_string())?;
        }
        std::fs::write(path, &result.parameters.p_ch.out_chim_sam_contents)
            .map_err(|e| e.to_string())?;
    }
    if !streamed && result.parameters.p_ch.out_chim_junction_opened {
        let path = format!("{}Chimeric.out.junction", prefix);
        if let Some(parent) = Path::new(&path).parent()
            && !parent.as_os_str().is_empty()
        {
            std::fs::create_dir_all(parent).map_err(|e| e.to_string())?;
        }
        std::fs::write(path, &result.parameters.p_ch.out_chim_junction_contents)
            .map_err(|e| e.to_string())?;
    }
    if !streamed && let Some(output_sj) = &result.output_sj {
        let path = format!("{}SJ.out.tab", prefix);
        if let Some(parent) = Path::new(&path).parent()
            && !parent.as_os_str().is_empty()
        {
            std::fs::create_dir_all(parent).map_err(|e| e.to_string())?;
        }
        std::fs::write(path, &output_sj.sj_out_tab).map_err(|e| e.to_string())?;
    }
    if !streamed && result.parameters.out_reads_unmapped == "Fastx" {
        for imate in 0..result.parameters.read_nends as usize {
            let path = format!("{}Unmapped.out.mate{}", prefix, imate + 1);
            if let Some(parent) = Path::new(&path).parent()
                && !parent.as_os_str().is_empty()
            {
                std::fs::create_dir_all(parent).map_err(|e| e.to_string())?;
            }
            let mut contents = String::new();
            for process_chunk in &result.process_chunks {
                for map_chunk in &process_chunk.map_chunks {
                    if let Some(unmapped) = map_chunk.unmapped_fastx_outputs.get(imate) {
                        contents.push_str(unmapped);
                    }
                }
            }
            std::fs::write(path, contents).map_err(|e| e.to_string())?;
        }
    }
    if let Some(signal) = &result.signal {
        for (path, contents) in &signal.files {
            if let Some(parent) = Path::new(path).parent()
                && !parent.as_os_str().is_empty()
            {
                std::fs::create_dir_all(parent).map_err(|e| e.to_string())?;
            }
            std::fs::write(path, contents).map_err(|e| e.to_string())?;
        }
    }
    if !result.processed_bam_output.is_empty() {
        let path = format!("{}Processed.out.bam", prefix);
        if let Some(parent) = Path::new(&path).parent()
            && !parent.as_os_str().is_empty()
        {
            std::fs::create_dir_all(parent).map_err(|e| e.to_string())?;
        }
        std::fs::write(
            path,
            bgzf_compress_bam_bytes(
                &result.processed_bam_output,
                result.parameters.out_bam_compression,
            )?,
        )
        .map_err(|e| e.to_string())?;
    }
    if !streamed
        && result.parameters.quant_ge_count_yes
        && let Some(transcriptome) = &result.transcriptome
    {
        transcriptome_l156_transcriptome_quantsoutput(
            transcriptome,
            &format!("{}ReadsPerGene.out.tab", prefix),
            &result.stats_all,
        )?;
    }
    Ok(())
}

/// Write the stdout part of a result (usage, --outStd stream or the stdout
/// log) without panicking on a closed pipe.
pub fn print_result_stdout(result: &StarMainResult) -> std::io::Result<()> {
    print_result_stdout_mode(result, crate::in_out_streams::OutputMode::MEMORY)
}

/// [`print_result_stdout`] for a run made with output `mode`: when the
/// --outStd stream was written to stdout while mapping, only the usage text
/// is left to print (the stdout log went to Log.std.out).
pub fn print_result_stdout_mode(
    result: &StarMainResult,
    mode: crate::in_out_streams::OutputMode,
) -> std::io::Result<()> {
    let stdout = std::io::stdout();
    let mut out = std::io::BufWriter::new(stdout.lock());
    if !result.usage.is_empty() {
        out.write_all(result.usage.as_bytes())?;
    }
    let p = &result.parameters;
    if mode.stdout && p.out_std != "Log" {
        // written while mapping
    } else if p.out_std == "SAM" && !p.out_sam_contents.is_empty() {
        out.write_all(p.out_sam_contents.as_bytes())?;
    } else if p.out_std == "BAM_Unsorted" && p.out_bam_unsorted {
        let mut bam = p.out_bam_unsorted_header.clone();
        for chunk in &result.read_chunks {
            if let Some(out_bam) = &chunk.chunk_out_bam_unsorted {
                bam.extend_from_slice(&out_bam.bgzf_bam);
            }
        }
        let bam = bgzf_compress_bam_bytes(&bam, p.out_bam_compression)
            .map_err(std::io::Error::other)?;
        out.write_all(&bam)?;
    } else if p.out_std == "BAM_SortedByCoordinate"
        && let Some(bam_sort) = &result.bam_sort
    {
        let bam = bgzf_compress_bam_bytes(&bam_sort.output_bam, p.out_bam_compression)
            .map_err(std::io::Error::other)?;
        out.write_all(&bam)?;
    } else if p.out_std == "BAM_Quant" && p.quant_tr_sam_bam_yes {
        let mut bam = p.out_quant_bam_header.clone();
        for process_chunk in &result.process_chunks {
            for map_chunk in &process_chunk.map_chunks {
                bam.extend_from_slice(&map_chunk.quant_bam_output);
            }
        }
        let bam = bgzf_compress_bam_bytes(&bam, p.quant_tr_sam_bam_compression)
            .map_err(std::io::Error::other)?;
        out.write_all(&bam)?;
    } else if !result.log_stdout.is_empty() {
        out.write_all(result.log_stdout.as_bytes())?;
    }
    out.flush()
}

/// Print the stdout part of a result (kept for library users; errors such
/// as a closed pipe are ignored). Logs are written to files, not stderr.
pub fn print_result(result: &StarMainResult) {
    let _ = print_result_stdout(result);
}

/// Read the user-defined parameter files named by --parametersFiles (an
/// initial command-line parameter), parsed with C++ stream semantics.
pub fn parameter_files_from_args(args: &[String]) -> Result<Vec<(String, String)>, String> {
    let initial = crate::parameters_initial_scan(args, PARAMETERS_DEFAULT)?;
    read_parameter_files(&crate::parameters_scanned_values(&initial, "parametersFiles"))
}

pub fn existing_read_files_from_args(
    args: &[String],
    parameters: Option<&Parameters>,
) -> BTreeSet<String> {
    let mut files = BTreeSet::new();
    if let Some(parameters) = parameters {
        for names in &parameters.read_files_names {
            for file_name in names {
                if !file_name.is_empty() && file_name != "-" {
                    files.insert(file_name.clone());
                }
            }
        }
        if !files.is_empty() {
            return files;
        }

        let prefix = &parameters.read_files_prefix_final;
        for file_name in &parameters.read_files_in {
            for split_name in file_name.split(',') {
                if !split_name.is_empty() && split_name != "-" {
                    files.insert(format!("{}{}", prefix, split_name));
                }
            }
        }
        if !files.is_empty() {
            return files;
        }
    }

    let mut ii = 1;
    while ii < args.len() {
        let arg = &args[ii];
        if arg == "--readFilesIn" {
            ii += 1;
            while ii < args.len() && !args[ii].starts_with("--") {
                for file_name in args[ii].split_c_whitespace() {
                    files.insert(file_name.to_string());
                }
                ii += 1;
            }
            continue;
        } else if let Some(value) = arg.strip_prefix("--readFilesIn=") {
            for file_name in value.split_c_whitespace() {
                files.insert(file_name.to_string());
            }
        }
        ii += 1;
    }
    files
}

pub fn load_genome_from_parameters(
    parameters: &mut Parameters,
) -> Result<crate::Genome, String> {
    load_genome_from_parameters_with_result(parameters).map(|(genome, _)| genome)
}

/// Extra SA bytes reserved at genome load for on-the-fly junction insertion
/// (Genome_genomeLoad.cpp:254-268: 2*limitSjdbInsertNsj*sjdbLength indices
/// per insertion pass). GstrandBit and sjdbOverhang come from
/// genomeParameters.txt when present (as genomeLoad resolves them).
fn sa_insert_reserve_bytes(parameters: &Parameters, genome_parameters: &str, n_genome: u64) -> u64 {
    if !parameters.sjdb_insert_yes {
        return 0;
    }
    let mut gstrand_bit = 0u64;
    let mut overhang_genome = 0u64;
    for line in genome_parameters.lines() {
        let mut words = line.split_c_whitespace();
        match (words.next(), words.next(), words.next()) {
            (Some("###"), Some("GstrandBit"), Some(v)) => gstrand_bit = v.parse().unwrap_or(0),
            (Some("sjdbOverhang"), Some(v), _) => overhang_genome = v.parse().unwrap_or(0),
            _ => {}
        }
    }
    if gstrand_bit == 0 {
        gstrand_bit = if n_genome == 0 { 32 } else { ((n_genome as f64).log2().floor() as u64 + 1).max(32) };
    }
    let overhang = if parameters.p_ge.sjdb_overhang_input_level > 0 || overhang_genome == 0 {
        parameters.p_ge.sjdb_overhang as u64
    } else {
        overhang_genome
    };
    let sjdb_length = if overhang == 0 { 0 } else { overhang * 2 + 1 };
    let passes = parameters.sjdb_insert_pass1 as u64 + parameters.two_pass_yes as u64;
    let extra = passes
        .saturating_mul(2)
        .saturating_mul(parameters.limit_sjdb_insert_nsj as u64)
        .saturating_mul(sjdb_length);
    extra.saturating_mul(gstrand_bit + 1) / 8 + 16
}

/// Read a whole file into a Vec with `reserve` bytes of spare capacity.
fn read_file_with_reserve(path: &Path, reserve: u64) -> std::io::Result<Vec<u8>> {
    let mut file = std::fs::File::open(path)?;
    let len = file.metadata().map(|m| m.len()).unwrap_or(0);
    let mut buf = Vec::new();
    let want = len.saturating_add(reserve);
    if usize::try_from(want).is_err() || buf.try_reserve_exact(want as usize).is_err() {
        buf.try_reserve_exact(len as usize)
            .map_err(|_| std::io::Error::from(std::io::ErrorKind::OutOfMemory))?;
    }
    std::io::Read::read_to_end(&mut file, &mut buf)?;
    Ok(buf)
}

/// Load the genome and return the genome-loading result (logs and the
/// --genomeLoad Remove / LoadAndExit flags).
pub fn load_genome_from_parameters_with_result(
    parameters: &mut Parameters,
) -> Result<(crate::Genome, crate::parameters_chimeric::GenomeLoadResult), String> {
    let mut load = crate::parameters_chimeric::GenomeLoadResult::default();
    let genome = load_genome_from_parameters_into(parameters, &mut load)?;
    Ok((genome, load))
}

/// Load the genome filling `load` as it goes: on error, `load.log_main` and
/// `load.log_stdout` hold what Genome::genomeLoad has already written.
pub fn load_genome_from_parameters_into(
    parameters: &mut Parameters,
    load: &mut crate::parameters_chimeric::GenomeLoadResult,
) -> Result<crate::Genome, String> {
    let mut genome = genome_l15_genome_genome(parameters.p_ge.clone());
    let genome_dir = Path::new(&parameters.p_ge.g_dir);
    // Genome_genomeLoad.cpp opens genomeParameters.txt first (a3-6)
    let genome_parameters =
        crate::io_utils::read_bytes_auto_gzip(genome_dir.join("genomeParameters.txt"))
            .map(|b| String::from_utf8_lossy(&b).into_owned())
            .map_err(|_| {
                format!(
                    "EXITING because of FATAL ERROR: could not open genome file {}/genomeParameters.txt\nSOLUTION: check that the path to genome files, specified in --genomeDir is correct and the files are present, and have user read permsissions\n",
                    parameters.p_ge.g_dir
                )
            })?;
    let genome_parameters = Some(genome_parameters);
    let chr_name =
        crate::io_utils::read_to_string_auto_gzip(genome_dir.join("chrName.txt")).map_err(
            |_| {
                format!(
                    "EXITING because of FATAL ERROR: could not open genome file {}/chrName.txt\nSOLUTION: check that the path to genome files, specified in --genomeDir is correct and the files are present, and have user read permsissions\n",
                    parameters.p_ge.g_dir
                )
            },
        )?;
    let chr_length = crate::io_utils::read_to_string_auto_gzip(genome_dir.join("chrLength.txt"))
        .map_err(|_| {
            format!(
                "EXITING because of FATAL error, could not open file {}/chrLength.txt\nSOLUTION: re-generate genome files with STAR --runMode genomeGenerate\n",
                parameters.p_ge.g_dir
            )
        })?;
    let chr_start = crate::io_utils::read_to_string_auto_gzip(genome_dir.join("chrStart.txt"))
        .map_err(|_| {
            format!(
                "EXITING because of FATAL error, could not open file {}/chrStart.txt\nSOLUTION: re-generate genome files with STAR --runMode genomeGenerate\n",
                parameters.p_ge.g_dir
            )
        })?;
    let genome_contents = std::fs::read(genome_dir.join("Genome")) // binary: no gzip sniffing (SA bytes can start with 1f 8b)
        .map_err(|_| {
            format!(
                "EXITING because of FATAL error, could not open file {}/Genome\nSOLUTION: re-generate genome files with STAR --runMode genomeGenerate\n",
                parameters.p_ge.g_dir
            )
        })?;
    // Genome_genomeLoad.cpp:259-281: with junction insertion at the mapping
    // step the SA is read into a buffer with room for the inserted indices,
    // so sjdbBuildIndex merges in place (a3-1).
    let sa_reserve = sa_insert_reserve_bytes(
        parameters,
        genome_parameters.as_deref().unwrap_or(""),
        genome_contents.len() as u64,
    );
    let sa = read_file_with_reserve(&genome_dir.join("SA"), sa_reserve).map_err(|_| {
        format!(
            "EXITING because of FATAL error, could not open file {}/SA\nSOLUTION: re-generate genome files with STAR --runMode genomeGenerate\n",
            parameters.p_ge.g_dir
        )
    })?;
    let sa_index = std::fs::read(genome_dir.join("SAindex")).map_err(|_| {
        format!(
            "EXITING because of FATAL error, could not open file {}/SAindex\nSOLUTION: re-generate genome files with STAR --runMode genomeGenerate\n",
            parameters.p_ge.g_dir
        )
    })?;
    let sjdb_info =
        crate::io_utils::read_to_string_auto_gzip(genome_dir.join("sjdbInfo.txt")).ok();
    let raw_time = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|duration| duration.as_secs() as libc::time_t)
        .unwrap_or(0);
    crate::genome_genome_load::genome_genomeload_into(
        &mut genome,
        parameters,
        genome_parameters.as_deref(),
        &chr_name,
        &chr_length,
        &chr_start,
        genome_contents,
        sa,
        sa_index,
        sjdb_info.as_deref(),
        raw_time,
        load,
    )?;
    Ok(genome)
}
