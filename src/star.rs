#![allow(non_snake_case)]
#![allow(non_camel_case_types)]
#![allow(unused_imports)]

use crate::*;

#[doc = "Original `usage` at STAR/source/STAR.cpp:36. Args: usageType: int"]
pub fn star_l36_usage(
    usage_type: i32,
    star_version: &str,
    compilation_time_place: &str,
    parameters_default: &[u8],
) -> String {
    let mut out = String::new();
    out.push_str("Usage: STAR  [options]... --genomeDir /path/to/genome/index/   --readFilesIn R1.fq R2.fq\n");
    out.push_str("Spliced Transcripts Alignment to a Reference (c) Alexander Dobin, 2009-2022\n\n");
    out.push_str("STAR version=");
    out.push_str(star_version);
    out.push('\n');
    out.push_str("STAR compilation time,server,dir=");
    out.push_str(compilation_time_place);
    out.push('\n');
    out.push_str("For more details see:\n");
    out.push_str("<https://github.com/alexdobin/STAR>\n");
    out.push_str("<https://github.com/alexdobin/STAR/blob/master/doc/STARmanual.pdf>\n");

    if usage_type == 0 {
        out.push_str("\nTo list all parameters, run STAR --help\n");
    } else if usage_type == 1 {
        out.push_str(&String::from_utf8_lossy(parameters_default));
    }

    out
}

#[doc = "Original `main` at STAR/source/STAR.cpp:58. Args: argInN: int, argIn: char"]
pub fn star_l58_main(
    arg_in: &[String],
    p: crate::parameters_chimeric::Parameters,
    parameters_default: &[u8],
    genome_main_in: Option<crate::genome::Genome>,
    transcriptome_main_in: Option<crate::transcriptome::Transcriptome>,
    pass1_chunks_in: Option<Vec<crate::read_align_chunk::ReadAlignChunk>>,
    map_chunks_in: Option<Vec<crate::read_align_chunk::ReadAlignChunk>>,
    existing_read_files: &std::collections::BTreeSet<String>,
    temp_files_by_bam_bin: &[Vec<Vec<u8>>],
    signal_records: &[crate::parameters_chimeric::SignalFromBamRecord],
) -> Result<crate::parameters_chimeric::StarMainResult, String> {
    star_l58_main_with_output(
        arg_in,
        p,
        parameters_default,
        genome_main_in,
        transcriptome_main_in,
        pass1_chunks_in,
        map_chunks_in,
        existing_read_files,
        temp_files_by_bam_bin,
        signal_records,
        crate::in_out_streams::OutputMode::MEMORY,
    )
}

/// `star_l58_main` with an explicit output mode: with `output.files` the
/// alignment outputs are written to their files while mapping (upstream's
/// InOutStreams) instead of being returned in the result.
#[allow(clippy::too_many_arguments)]
pub fn star_l58_main_with_output(
    arg_in: &[String],
    p: crate::parameters_chimeric::Parameters,
    parameters_default: &[u8],
    genome_main_in: Option<crate::genome::Genome>,
    transcriptome_main_in: Option<crate::transcriptome::Transcriptome>,
    pass1_chunks_in: Option<Vec<crate::read_align_chunk::ReadAlignChunk>>,
    map_chunks_in: Option<Vec<crate::read_align_chunk::ReadAlignChunk>>,
    existing_read_files: &std::collections::BTreeSet<String>,
    temp_files_by_bam_bin: &[Vec<Vec<u8>>],
    signal_records: &[crate::parameters_chimeric::SignalFromBamRecord],
    output: crate::in_out_streams::OutputMode,
) -> Result<crate::parameters_chimeric::StarMainResult, String> {
    // result.parameters is filled with `p` (moved) on every return: a clone kept for the whole run
    // would hold a second copy of e.g. the CB whitelist (a5-1)
    let mut result = crate::parameters_chimeric::StarMainResult::default();
    star_main_into(
        arg_in,
        p,
        parameters_default,
        genome_main_in,
        transcriptome_main_in,
        pass1_chunks_in,
        map_chunks_in,
        existing_read_files,
        temp_files_by_bam_bin,
        signal_records,
        output,
        &mut result,
    )?;
    Ok(result)
}

/// STAR main filling `result` as it goes. On error, `result.log_main`,
/// `log_stdout` and `log_progress` hold what upstream would already have
/// written to Log.out, stdout and Log.progress.out (it streams them), so the
/// caller can write them before the error message.
#[allow(clippy::too_many_arguments)]
pub fn star_main_into(
    arg_in: &[String],
    mut p: crate::parameters_chimeric::Parameters,
    parameters_default: &[u8],
    genome_main_in: Option<crate::genome::Genome>,
    transcriptome_main_in: Option<crate::transcriptome::Transcriptome>,
    pass1_chunks_in: Option<Vec<crate::read_align_chunk::ReadAlignChunk>>,
    map_chunks_in: Option<Vec<crate::read_align_chunk::ReadAlignChunk>>,
    existing_read_files: &std::collections::BTreeSet<String>,
    temp_files_by_bam_bin: &[Vec<Vec<u8>>],
    signal_records: &[crate::parameters_chimeric::SignalFromBamRecord],
    output: crate::in_out_streams::OutputMode,
    result: &mut crate::parameters_chimeric::StarMainResult,
) -> Result<(), String> {

    if arg_in.len() <= 1 {
        result.usage = star_l36_usage(0, "2.7.11b", "COMPILATION_TIME_PLACE", parameters_default);
        result.exit_code = 0;
        result.parameters = p;
        return Ok(());
    }
    if arg_in.len() == 2 && (arg_in[1] == "-h" || arg_in[1] == "--help") {
        result.usage = star_l36_usage(1, "2.7.11b", "COMPILATION_TIME_PLACE", parameters_default);
        result.exit_code = 0;
        result.parameters = p;
        return Ok(());
    }

    let raw_time_start = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|duration| duration.as_secs() as libc::time_t)
        .unwrap_or(0);
    let run_mode = p
        .run_mode_in
        .first()
        .map(|s| s.as_str())
        .unwrap_or("alignReads")
        .to_string();

    // STAR.cpp:77-79; inputAlignmentsFromBAM exits inside
    // Parameters::inputParameters before this header (a6-5)
    if run_mode != "inputAlignmentsFromBAM" {
        result
            .log_stdout
            .push_str(&format!("\t{}\n", p.command_line));
        result.log_stdout.push_str(&format!(
            "\tSTAR version: {}   compiled: {}\n",
            "2.7.11b", "COMPILATION_TIME_PLACE"
        ));
        result.log_stdout.push_str(&format!(
            "{} ..... started STAR run\n",
            timefunctions_l14_timemonthdaytime(raw_time_start)
        ));
    }

    if run_mode == "genomeGenerate" {
        // The GTF is read (streamed, as bytes) by GTF::GTF inside
        // genomeGenerate, after the FASTA scan and the Log.out move, as in
        // C++ (a3-2, a3-4, a6-2).
        let mut genome_main = genome_l15_genome_genome(p.p_ge.clone());
        let mut gen_out = crate::parameters_chimeric::GenomeGenerateResult::default();
        let generated =
            crate::genome_genome_generate::genome_genomegenerate_into(&mut genome_main, &mut p, None, &mut gen_out);
        result.log_main.push_str(&gen_out.log_main);
        result.log_stdout.push_str(&gen_out.log_stdout);
        // Log.out may have been moved into --genomeDir
        result.parameters.out_log_file_name = p.out_log_file_name.clone();
        generated?;
        result.genome_generate.push(gen_out);

        if p.p_ge.transform.type_ > 0 {
            p.p_ge.transform.type_ = 0;
            p.p_ge.transform.type_string = "None".to_string();
            p.p_ge.transform.vcf_file = "-".to_string();
            p.p_ge.g_dir.push_str("/OriginalGenome/");
            let mut genome_orig = genome_l15_genome_genome(p.p_ge.clone());
            let mut gen_orig = crate::parameters_chimeric::GenomeGenerateResult::default();
            let generated = crate::genome_genome_generate::genome_genomegenerate_into(
                &mut genome_orig,
                &mut p,
                None,
                &mut gen_orig,
            );
            result.log_main.push_str(&gen_orig.log_main);
            result.log_stdout.push_str(&gen_orig.log_stdout);
            generated?;
            result.genome_generate.push(gen_orig);
        }

        if sysremovedir_remove_created_tmp(&p) {
            result.removed_tmp = true;
        }
        result
            .log_main
            .push_str("DONE: Genome generation, EXITING\n");
        result.exit_code = 0;
        result.parameters = p;
        result.genome = Some(genome_main);
        return Ok(());
    } else if run_mode == "liftOver" {
        for (ii, chain_file) in p.p_ge.g_chain_files.iter().enumerate() {
            let chain = chain_l5_chain_chain(chain_file)?;
            let out_file_name = format!("{}GTFliftOver_{}.gtf", p.out_file_name_prefix, ii + 1);
            if let Some(parent) = std::path::Path::new(&out_file_name).parent()
                && !parent.as_os_str().is_empty()
            {
                std::fs::create_dir_all(parent).map_err(|err| err.to_string())?;
            }
            chain_l58_chain_liftovergtf(&chain, &p.p_ge.sjdb_gtf_file, &out_file_name)?;
        }
        result
            .log_main
            .push_str("DONE: lift-over of GTF file, EXITING\n");
        result.exit_code = 0;
        result.parameters = p;
        return Ok(());
    } else if run_mode == "inputAlignmentsFromBAM" {
        let bam_file_name = p.input_bam_file.clone();
        // STAR.cpp: only wiggle output or duplicate removal are supported; the
        // BAM is not read otherwise.
        if !p.out_wig_flags.yes && p.bam_remove_duplicates_type == "-" {
            return Err("EXITING because of fatal INPUT ERROR: at the moment --runMode inputFromBAM only works with --outWigType bedGraph OR --bamRemoveDuplicatesType Identical\n".to_string());
        }
        let bam_err = {
            let bam_file_name = bam_file_name.clone();
            move |what: &str| -> String {
                format!(
                    "EXITING because of fatal ERROR: {} --inputBAMfile {}\n",
                    what, bam_file_name
                )
            }
        };
        // The BAM is streamed (decompressed block by block), never loaded
        // whole: memory is bounded by one dedup group (upstream: bgzf_read into
        // a limitBAMsortRAM buffer).
        let dedup_mode = !p.out_wig_flags.yes;
        if dedup_mode {
            // STAR.cpp prints these before bamRemoveDuplicates opens the BAM
            result.log_stdout.push_str(&format!(
                "{} ..... reading from BAM, remove duplicates, output BAM\n",
                timefunctions_l4_timemonthdaytime()
            ));
            result.log_main.push_str(&format!(
                "{} ..... reading from BAM, remove duplicates, output BAM\n",
                timefunctions_l4_timemonthdaytime()
            ));
        }
        let mut bam_in = crate::bam_functions::open_input_bam_stream(&bam_file_name).map_err(|err| {
            if !dedup_mode {
                return err;
            }
            // bamRemoveDuplicates.cpp:122-123 (no separator before SOLUTION)
            crate::error_warning::fatal_error(
                crate::error_warning::EXIT_CODE_PARAMETER,
                format!(
                    "EXITING because of fatal ERROR: could not open --inputBAMfile {0}SOLUTION: check that file   {0}   exists and has proper read permissions.",
                    bam_file_name
                ),
            )
        })?;
        let header = crate::signal_from_bam::bam_read_header(&mut *bam_in, &bam_err)?;
        let header_bytes = header.bytes;
        let target_names = header.names;
        let target_lens = header.lens;

        let processed_name = format!("{}Processed.out.bam", p.out_file_name_prefix);
        let mut processed_out: Option<crate::in_out_streams::BgzfWriter> = None;
        if dedup_mode {
            if output.files {
                processed_out = Some(crate::in_out_streams::BgzfWriter::create_with_header(
                    &processed_name,
                    p.out_bam_compression,
                    &header_bytes,
                )?);
            } else {
                result.processed_bam_output.extend_from_slice(&header_bytes);
            }
        }
        let bam_length_max = if p.limit_bam_sort_ram == 0 {
            16_000_000_000
        } else {
            p.limit_bam_sort_ram
        };
        let mut dedup = crate::bam_remove_duplicates::BamDedupStream::new(
            p.bam_remove_duplicates_mate2bases_n,
            p.bam_remove_duplicates_mark_multi,
            bam_length_max,
        );
        let emit_ready = |dedup: &mut crate::bam_remove_duplicates::BamDedupStream,
                              processed_out: &mut Option<crate::in_out_streams::BgzfWriter>,
                              processed_mem: &mut Vec<u8>|
         -> Result<(), String> {
            for (record_words, record_len) in dedup.take_ready() {
                let mut record_bytes = Vec::with_capacity(record_words.len() * 4);
                for word in &record_words {
                    record_bytes.extend_from_slice(&word.to_ne_bytes());
                }
                match processed_out.as_mut() {
                    Some(out) => out.write(&record_bytes[..record_len])?,
                    None => processed_mem.extend_from_slice(&record_bytes[..record_len]),
                }
            }
            Ok(())
        };

        let mut record = Vec::<u8>::new();
        if dedup_mode {
            while crate::signal_from_bam::bam_read_record(&mut *bam_in, &mut record, &bam_err)? {
                // same record checks as the wiggle path
                crate::signal_from_bam::bam_record_signal_info(&record, &bam_err)?;
                let record_len = record.len();
                let words = record_len.div_ceil(4);
                let mut record_words = vec![0u32; words];
                for iw in 0..words {
                    let start = iw * 4;
                    let end = (start + 4).min(record_len);
                    let mut word = [0u8; 4];
                    word[..end - start].copy_from_slice(&record[start..end]);
                    record_words[iw] = u32::from_ne_bytes(word);
                }
                dedup.push(record_words, record_len)?;
                emit_ready(&mut dedup, &mut processed_out, &mut result.processed_bam_output)?;
            }
        }
        drop(bam_in);

        if p.out_wig_flags.yes {
            result.log_stdout.push_str(&format!(
                "{} ..... reading from BAM, output wiggle\n",
                timefunctions_l4_timemonthdaytime()
            ));
            result.log_main.push_str(&format!(
                "{} ..... reading from BAM, output wiggle\n",
                timefunctions_l4_timemonthdaytime()
            ));
            // signalFromBAM reads the BAM itself (twice with RPM normalization),
            // streamed
            let open_name = bam_file_name.clone();
            let mut source = crate::signal_from_bam::BamStreamSignalSource {
                open: move || crate::bam_functions::open_input_bam_stream(&open_name),
                bam_err: Box::new(bam_err.clone()),
            };
            result.signal = Some(crate::signal_from_bam::signalfrombam_stream(
                &format!("{}Signal", p.out_file_name_prefix),
                &p,
                &target_names,
                &target_lens,
                &mut source,
                output.files,
            )?);
            result.log_stdout.push_str(&format!(
                "{} ..... done\n",
                timefunctions_l4_timemonthdaytime()
            ));
            result.log_main.push_str(&format!(
                "{} ..... done\n",
                timefunctions_l4_timemonthdaytime()
            ));
        } else {
            dedup.finish()?;
            emit_ready(&mut dedup, &mut processed_out, &mut result.processed_bam_output)?;
            if let Some(out) = processed_out.take() {
                out.finish()?;
            }
            result.log_stdout.push_str(&format!(
                "{} ..... done\n",
                timefunctions_l4_timemonthdaytime()
            ));
            result.log_main.push_str(&format!(
                "{} ..... done\n",
                timefunctions_l4_timemonthdaytime()
            ));
        }

        if sysremovedir_remove_created_tmp(&p) {
            result.removed_tmp = true;
        }
        result.exit_code = 0;
        result.parameters = p;
        return Ok(());
    } else if run_mode == "soloCellFiltering" {
        let transcriptome_main = transcriptome_main_in.unwrap_or_default();
        let current_dir = std::env::current_dir()
            .map(|path| path.to_string_lossy().to_string())
            .unwrap_or_else(|_| ".".to_string());
        // a5-2/a5-4: the matrix is parsed while streaming, features.tsv is copied to the output
        let solo_result = solo_l23_solo_solo(&p, &transcriptome_main, &current_dir)?;
        result.log_stdout.push_str(&solo_result.log_stdout);
        result.log_main.push_str(&solo_result.log_main);
        result.solo_cell_filtering = Some(solo_result);
        result.exit_code = 0;
        result.parameters = p;
        result.transcriptome = Some(transcriptome_main);
        return Ok(());
    } else if run_mode != "alignReads" && run_mode != "soloCellFiltering" {
        result.log_main.push_str(&format!(
            "EXITING because of INPUT ERROR: unknown value of input parameter runMode={}\n",
            run_mode
        ));
        result.exit_code = 1;
        result.parameters = p;
        return Ok(());
    }

    // C++ transcriptomeMain is NULL until after the 1st pass (STAR.cpp:132-175)
    let transcriptome_placeholder = crate::transcriptome::Transcriptome::default();
    let mut genome_main = if let Some(genome_main) = genome_main_in {
        genome_main
    } else {
        crate::cli::load_genome_from_parameters(&mut p)?
    };
    if p.var_yes {
        // genomeMain.Var = new Variation(P, chrStart, chrNameIndex, P.var.yes)
        let (var, log_main, log_stdout) = crate::variation::variation_load_from_parameters(
            &p,
            &genome_main.chr_start,
            &genome_main.chr_name_index,
        )?;
        genome_main.var = var;
        result.log_main.push_str(&log_main);
        result.log_stdout.push_str(&log_stdout);
    }

    let solo_cell_filter = solo_l23_solo_solo(&p, &transcriptome_placeholder, ".")?;
    result.log_stdout.push_str(&solo_cell_filter.log_stdout);
    result.log_main.push_str(&solo_cell_filter.log_main);
    if solo_cell_filter.exited {
        result.exit_code = 0;
        result.parameters = p;
        result.genome = Some(genome_main);
        return Ok(());
    }

    let mut sjdb_loci = crate::sjdb_class::SjdbClass::default();
    // STAR.cpp:147: insert before mapping only for annotations given at the
    // mapping step (sjdbInsert.pass1), not for 2-pass alone (a6-3)
    if p.sjdb_insert_pass1 {
        let genome_main1 = genome_sjdb_insert_snapshot(&genome_main);
        let mut sjdb = crate::parameters_chimeric::SjdbInsertJunctionsResult::default();
        // the partial log is kept on error (upstream streams it)
        let inserted = crate::sjdb_insert_junctions::sjdbinsertjunctions_into(
            &mut p,
            &mut genome_main,
            &genome_main1,
            &mut sjdb_loci,
            &mut sjdb,
        );
        drop(genome_main1);
        result.log_main.push_str(&sjdb.log_main);
        result
            .log_stdout
            .push_str(&sjdb_insert_stdout_lines(&sjdb));
        inserted?;
        result.sjdb_insert = Some(sjdb);
    }

    result
        .log_progress
        .push_str(&stats_l62_stats_progressreportheader());

    let mut two_pass = crate::parameters_chimeric::TwoPassRunPass1Result::default();
    // the pass-1 logs are kept on error (upstream streams them)
    let pass1 = crate::two_pass_run_pass1::twopassrunpass1_into(
        &mut p,
        &mut genome_main,
        transcriptome_main_in.as_ref(),
        &mut sjdb_loci,
        pass1_chunks_in,
        existing_read_files,
        &mut two_pass,
    );
    result.log_progress.push_str(&two_pass.log_progress);
    result.log_stdout.push_str(&two_pass.log_stdout);
    result.log_main.push_str(&two_pass.log_main);
    pass1?;
    if two_pass.sjdb_insert.is_some() || !two_pass.log_progress.is_empty() {
        result.two_pass = Some(two_pass);
    }

    // STAR.cpp:172-175: load the transcriptome only now, after junction
    // insertion and the 1st pass wrote the annotation tables (a6-1)
    let mut transcriptome_main = match transcriptome_main_in {
        Some(transcriptome) => transcriptome,
        None if p.quant_yes => crate::cli::load_transcriptome_from_parameters(&p)?,
        None => crate::transcriptome::Transcriptome::default(),
    };

    let mut stats_all = crate::stats::Stats::default();
    stats_l4_stats_resetn(&mut stats_all);
    let raw_time_map = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|duration| duration.as_secs() as libc::time_t)
        .unwrap_or(0);
    stats_all.time_start = raw_time_start;
    stats_all.time_start_map = raw_time_map;
    stats_all.time_last_report = raw_time_map;
    result.log_stdout.push_str(&format!(
        "{} ..... started mapping\n",
        timefunctions_l14_timemonthdaytime(raw_time_map)
    ));

    if p.quant_tr_sam_yes && transcriptome_main.tr_id.is_empty() {
        transcriptome_main = crate::transcriptome::Transcriptome::default();
    }
    if p.out_sam_type.is_empty() {
        p.out_sam_type.push("None".to_string());
    }
    let sam_header_comment_txt = if p.out_sam_header_comment_file != "-" {
        crate::io_utils::read_to_string_lossy(&p.out_sam_header_comment_file).unwrap_or_default()
    } else {
        String::new()
    };
    // samHeaders.cpp:35-53: extra references listed in genomeDir
    let extra_references_txt = star_read_extra_references(&p.p_ge.g_dir)?;
    // Parameters_openReadsFiles.cpp:106-108: @PG/@CO/@RG/... header lines of
    // input SAM reads are copied to the output header
    if p.read_files_type_n == 10 && p.sam_header_extra.is_empty() {
        p.sam_header_extra =
            crate::parameters_read_sam_header::parameters_read_input_sam_header(&p)?;
    }
    samheaders_l5_samheaders(
        &mut p,
        &mut genome_main,
        &transcriptome_main,
        &extra_references_txt,
        &sam_header_comment_txt,
    );
    let sam_header_for_chim = p.sam_header.clone();
    let mut p_ch = std::mem::take(&mut p.p_ch);
    parameterschimeric_initialize_l6_parameterschimeric_initialize(
        &mut p_ch,
        &mut p,
        &sam_header_for_chim,
    )?;
    p.p_ch = p_ch;

    let map_chunks_injected = map_chunks_in.is_some();
    let mut ra_chunks = if let Some(chunks) = map_chunks_in {
        chunks
    } else {
        let mut chunks = Vec::with_capacity(p.run_thread_n.max(0) as usize);
        for ii in 0..p.run_thread_n {
            let mut chunk = readalignchunk_l5_readalignchunk_readalignchunk(
                &p,
                &genome_main,
                Some(&transcriptome_main),
                ii,
            )?;
            // ReadAlignChunk.cpp:116 chunkFstreamOpen "Opening the file" lines
            result.log_main.push_str(&std::mem::take(&mut chunk.log_main));
            chunks.push(chunk);
        }
        chunks
    };

    // Upstream computes the wiggle output from Aligned.sortedByCoord.out.bam;
    // with --outStd BAM_SortedByCoordinate that BAM goes to stdout and
    // upstream reads "-" (stdin) instead (upstream bug). Fail before mapping.
    if p.out_wig_flags.yes && p.out_std == "BAM_SortedByCoordinate" && output.files {
        return Err(crate::error_warning::fatal_error(
            crate::error_warning::EXIT_CODE_PARAMETER,
            "EXITING because of fatal PARAMETERS error: --outWigType requires the file Aligned.sortedByCoord.out.bam, which is not written with --outStd BAM_SortedByCoordinate\nSOLUTION: do not use --outStd BAM_SortedByCoordinate together with --outWigType\n".to_string(),
        ));
    }

    // Output streams (InOutStreams): opened before mapping and written while
    // mapping when the run writes files; otherwise outputs stay in memory.
    let (out_sinks, mut coord_out_stream) = star_open_output_sinks(&mut p, output)?;
    let bam_bins_on_disk = output.files && p.out_bam_coord && !map_chunks_injected;
    // Thread 0 writes Chimeric.out.* / Unmapped.out.mate* straight to the
    // outputs; threads 1.. append to their _STARtmp/*.thread<t> files, which
    // are concatenated after mapping (upstream chunkFstreamCat). BySJout
    // stage-1 reads go to the per-thread temp files for every thread.
    let thread_sinks = if output.files {
        crate::in_out_streams::OutputSinksHandle::new(crate::in_out_streams::OutputSinks {
            by_sjout_tmp_files: true,
            ..Default::default()
        })
    } else {
        crate::in_out_streams::OutputSinksHandle::default()
    };
    if !map_chunks_injected {
        for (ithread, chunk) in ra_chunks.iter_mut().enumerate() {
            chunk.out_sinks = if ithread == 0 {
                out_sinks.clone()
            } else {
                thread_sinks.clone()
            };
            if bam_bins_on_disk {
                crate::bam_output::bamoutput_open_bin_files(
                    &mut chunk.chunk_out_bam_coord,
                    p.run_dir_perm,
                )?;
            }
        }
    }

    // SAM / unsorted BAM / transcriptome BAM blocks, statistics and Log.out
    // lines are emitted in input chunk order by the committer, for any
    // --runThreadN (map_threads_spawn.rs).
    let committer = std::sync::Arc::new(
        crate::map_threads_spawn::MapOutputCommitter::new(
            out_sinks.clone(),
            std::mem::take(&mut stats_all),
            raw_time_map,
        )
        .with_spill_dir((output.files && !map_chunks_injected).then(|| p.out_file_tmp.clone())),
    );
    let mut process_results = Vec::<crate::read_align_chunk::ReadAlignChunkProcessChunksResult>::new();
    let mut next_seq = 0u64;

    if p.run_restart_type != 1 {
        // Streaming read input (STAR: Parameters::openReadsFiles): files are
        // read chunk by chunk; readFilesCommand output is streamed from a pipe.
        let mut input_readers = if map_chunks_injected {
            None
        } else {
            let (streams, open_log) =
                crate::parameters_open_reads_files::parameters_open_read_input_streams(&p)?;
            result.log_main.push_str(&open_log);
            Some(streams)
        };
        let mut reader_counters = None;
        crate::map_threads_spawn::mapthreadsspawn_into(
            p.run_thread_n,
            &vec![0; p.run_thread_n.max(0) as usize],
            &vec![0; p.run_thread_n.max(0) as usize],
            &mut result.log_main,
            || {
                if map_chunks_injected || ra_chunks.is_empty() {
                    return Ok(String::new());
                }
                let Some(readers) = input_readers.as_mut() else {
                    return Ok(String::new());
                };
                let ctx = crate::map_threads_spawn::MapThreadsContext {
                    p: &p,
                    genome: &genome_main,
                    transcriptome: &transcriptome_main,
                    committer: &committer,
                    time_current: raw_time_map,
                    thread_tmp_files: output.files,
                };
                let outcome = crate::map_threads_spawn::map_threads_process_chunks(
                    &ctx,
                    &mut ra_chunks,
                    Some(readers),
                    0,
                )?;
                reader_counters = Some((outcome.i_read_all, outcome.read_files_index));
                next_seq = outcome.next_seq;
                process_results = outcome.per_thread;
                Ok(committer.with_state(|st| std::mem::take(&mut st.log_main)))
            },
        )
        .inspect_err(|_| {
            // keep the Log.out / Log.progress.out lines of the chunks
            // committed before the error (upstream streams them)
            committer.with_state(|st| {
                result.log_main.push_str(&std::mem::take(&mut st.log_main));
                result.log_progress.push_str(&std::mem::take(&mut st.log_progress));
            });
        })?;
        if let Some((i_read_all, read_files_index)) = reader_counters {
            p.i_read_all = i_read_all;
            p.read_files_index = read_files_index;
        }
        result
            .log_progress
            .push_str(&committer.with_state(|st| std::mem::take(&mut st.log_progress)));
    }

    if p.out_filter_by_sjout_stage == 1 {
        result
            .log_main
            .push_str("Completed stage 1 mapping of outFilterBySJout mapping\n");
        let sj1 = outputsj_l20_outputsj(&ra_chunks, &mut p, &genome_main)?;
        result.log_main.push_str(&sj1.log_main);
        p.read_files_index = u32::MAX;
        p.out_filter_by_sjout_stage = 2;
        if p.out_bam_coord {
            for chunk in &mut ra_chunks {
                bamoutput_l179_bamoutput_coordunmappedpreparebysjout(
                    &mut chunk.chunk_out_bam_coord,
                    &p,
                )?;
            }
        }
        let mut stage2_results = Vec::new();
        crate::map_threads_spawn::mapthreadsspawn_into(
            p.run_thread_n,
            &vec![0; p.run_thread_n.max(0) as usize],
            &vec![0; p.run_thread_n.max(0) as usize],
            &mut result.log_main,
            || {
                if map_chunks_injected || ra_chunks.is_empty() {
                    return Ok(String::new());
                }
                let ctx = crate::map_threads_spawn::MapThreadsContext {
                    p: &p,
                    genome: &genome_main,
                    transcriptome: &transcriptome_main,
                    committer: &committer,
                    time_current: raw_time_map,
                    thread_tmp_files: output.files,
                };
                let outcome = crate::map_threads_spawn::map_threads_process_chunks(
                    &ctx,
                    &mut ra_chunks,
                    None,
                    next_seq,
                )?;
                stage2_results = outcome.per_thread;
                Ok(committer.with_state(|st| std::mem::take(&mut st.log_main)))
            },
        )
        .inspect_err(|_| {
            // keep the Log.out / Log.progress.out lines of the chunks
            // committed before the error (upstream streams them)
            committer.with_state(|st| {
                result.log_main.push_str(&std::mem::take(&mut st.log_main));
                result.log_progress.push_str(&std::mem::take(&mut st.log_progress));
            });
        })?;
        result
            .log_progress
            .push_str(&committer.with_state(|st| std::mem::take(&mut st.log_progress)));
        // a thread's outputs of both stages belong together (per-thread files)
        for (ithread, stage2) in stage2_results.into_iter().enumerate() {
            match process_results.get_mut(ithread) {
                Some(stage1) => {
                    stage1.map_chunks.extend(stage2.map_chunks);
                    stage1.flushed_bam_unsorted |= stage2.flushed_bam_unsorted;
                    stage1.flushed_bam_coord |= stage2.flushed_bam_coord;
                    stage1.flushed_bam_quant |= stage2.flushed_bam_quant;
                    if stage2.chim_sam_cat_path.is_some() {
                        stage1.chim_sam_cat_path = stage2.chim_sam_cat_path;
                    }
                    if stage2.chim_junction_cat_path.is_some() {
                        stage1.chim_junction_cat_path = stage2.chim_junction_cat_path;
                    }
                    if !stage2.unmapped_fastx_cat_paths.is_empty() {
                        stage1.unmapped_fastx_cat_paths = stage2.unmapped_fastx_cat_paths;
                    }
                }
                None => process_results.push(stage2),
            }
        }
    }

    // per-thread Chimeric.out.* / Unmapped.out.mate* files, in thread order
    if output.files && !map_chunks_injected {
        crate::map_threads_spawn::map_threads_cat_thread_files(&ra_chunks, &out_sinks)?;
    }
    {
        let st = committer.take_state();
        stats_all = st.stats_all;
        result.log_main.push_str(&st.log_main);
        result.log_progress.push_str(&st.log_progress);
        // library in-memory mode: outputs that were not streamed
        if !st.mem_sam.is_empty() {
            match String::from_utf8(st.mem_sam) {
                Ok(text) => p.out_sam_contents.push_str(&text),
                Err(e) => p
                    .out_sam_contents
                    .push_str(&String::from_utf8_lossy(e.as_bytes())),
            }
        }
        if !st.mem_bam_unsorted.is_empty()
            && let Some(out_bam) = ra_chunks
                .first_mut()
                .and_then(|chunk| chunk.chunk_out_bam_unsorted.as_mut())
        {
            out_bam.bgzf_bam = st.mem_bam_unsorted;
        }
        if !st.mem_bam_quant.is_empty()
            && let Some(map_chunk) = process_results
                .first_mut()
                .and_then(|process| process.map_chunks.first_mut())
        {
            map_chunk.quant_bam_output = st.mem_bam_quant;
        }
    }
    result.process_chunks.append(&mut process_results);

    // STAR.cpp:221-232: close the unsorted and transcriptome BAM files
    out_sinks.finish_mapping_bams()?;

    if p.out_bam_coord && p.limit_bam_sort_ram == 0 {
        p.limit_bam_sort_ram = genome_main.n_genome
            + genome_main.sa_packed.length_byte
            + genome_main.sai_packed.length_byte;
    }
    let raw_time_finish_map = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|duration| duration.as_secs() as libc::time_t)
        .unwrap_or(0);
    stats_all.time_finish_map = raw_time_finish_map;
    result.log_stdout.push_str(&format!(
        "{} ..... finished mapping\n",
        timefunctions_l14_timemonthdaytime(raw_time_finish_map)
    ));
    result.log_main.push_str(&format!(
        "{} ..... finished mapping\nRAM after mapping:\n{}",
        timefunctions_l14_timemonthdaytime(raw_time_finish_map),
        systemfunctions_l6_linuxprocmemory()
    ));

    if genome_l33_genome_freememory(&mut genome_main) {
        // Genome.cpp:42
        result.log_main.push_str(&format!(
            "RAM after freeing genome index memory:\n{}",
            systemfunctions_l6_linuxprocmemory()
        ));
    }

    if p.run_restart_type != 1 && p.out_sj {
        let sj = outputsj_l20_outputsj(&ra_chunks, &mut p, &genome_main)?;
        result.log_main.push_str(&sj.log_main);
        if output.files {
            // written now, like upstream (it exists even if BAM sorting fails)
            let path = format!("{}SJ.out.tab", p.out_file_name_prefix);
            let mut out = crate::in_out_streams::OutStream::create_file(&path)?;
            out.write_all(sj.sj_out_tab.as_bytes())?;
            out.flush()?;
            // outputSJ.cpp:128 also writes _STARtmp/SJ.start_gap.tsv (read back by the solo SJ
            // feature; star-rs passes the rows in memory). Kept with --outTmpKeep All (a4-4);
            // like the unchecked C++ ofstream, a failure to write it is not an error.
            if !p.out_file_tmp.is_empty() {
                let _ = std::fs::write(
                    format!("{}SJ.start_gap.tsv", p.out_file_tmp),
                    sj.sj_start_gap_tsv.as_bytes(),
                );
            }
        }
        result.output_sj = Some(sj);
    }

    // C++ ParametersSolo is a single shared object: state discovered while mapping (complex-barcode
    // UMI length, --soloCBtype String barcode map) lives in solo-owned shared structures; publish it
    // into the global parameters before post-mapping solo processing.
    parameterssolo_sync_shared_state(&mut p.p_solo);
    let mut solo_main = solo_l5_solo_solo_moving_whitelist(&mut p, &transcriptome_main);
    if solo_main.p_solo.solo_type != SOLO_TYPE_NONE {
        let current_dir = std::env::current_dir()
            .map(|dir| dir.to_string_lossy().into_owned())
            .unwrap_or_else(|_| ".".to_string());
        let quant_stdout = std::cell::RefCell::new(String::new());
        let time_counting_start = timefunctions_l4_timemonthdaytime();
        // a5-3: empty times / memory = taken when each line is written
        let solo_process = solo_l48_solo_processandoutput(
            &mut solo_main,
            &mut p,
            &transcriptome_main,
            &mut ra_chunks,
            &stats_all,
            &current_dir,
            &[],
            &time_counting_start,
            "",
            "",
            "",
            "",
            "",
            "",
            "",
            "",
            |_, solo_feature, count_p, count_p_solo| {
                let raw_time_solo = std::time::SystemTime::now()
                    .duration_since(std::time::UNIX_EPOCH)
                    .map(|duration| duration.as_secs() as libc::time_t)
                    .unwrap_or(raw_time_finish_map);
                solofeature_countcbgeneumi_l7_solofeature_countcbgeneumi(
                    solo_feature,
                    count_p,
                    count_p_solo,
                    raw_time_solo,
                )
            },
            |_, solo_feature, quant_p, quant_p_solo| {
                let quant_cluster_contents = if quant_p_solo.cluster_cb_file != "-" {
                    let mut contents = String::new();
                    std::io::Read::read_to_string(
                        &mut streamfuns_l124_ifstropen(
                            &quant_p_solo.cluster_cb_file,
                            "SoloFeature_quantTranscript.cpp:22:quantTranscript",
                            &format!(
                                "SOLUTION: check the path and permissions of the cluster CB file: {}",
                                quant_p_solo.cluster_cb_file
                            ),
                        )?,
                        &mut contents,
                    )
                    .map_err(|err| {
                        format!(
                            "EXITING because of fatal INPUT FILE error: could not read {}: {err}",
                            quant_p_solo.cluster_cb_file
                        )
                    })?;
                    contents
                } else {
                    String::new()
                };
                // a5-3: empty = time taken as each line is written
                let quant = solofeature_quanttranscript_l12_solofeature_quanttranscript(
                    solo_feature,
                    quant_p_solo,
                    &transcriptome_main,
                    quant_p.run_thread_n,
                    &quant_cluster_contents,
                    "",
                    "",
                    "",
                )?;
                // a5-1: C++ writes transcriptEndDistanceDistribution.txt, matrix.mtx and
                // features.tsv, and prints the EM iterations to cout
                for (path, contents) in &quant.files {
                    crate::solo_common::solo_write_file(
                        path,
                        contents.as_bytes(),
                        crate::solo_common::solo_output_error_id(path),
                    )?;
                }
                // a5-2: the EM iteration lines belong to the stdout timeline,
                // between "started" and "finished Solo counting"
                quant_stdout.borrow_mut().push_str(&quant.stdout);
                Ok(quant.log_main)
            },
        )?;
        let quant_stdout = quant_stdout.into_inner();
        let mut solo_stdout = solo_process.log_stdout.clone();
        if !quant_stdout.is_empty() {
            let marker = " ..... finished Solo counting\n";
            let at = solo_stdout
                .find(marker)
                .map(|pos| solo_stdout[..pos].rfind('\n').map(|nl| nl + 1).unwrap_or(0))
                .unwrap_or(solo_stdout.len());
            solo_stdout.insert_str(at, &quant_stdout);
        }
        result.log_stdout.push_str(&solo_stdout);
        result.log_main.push_str(&solo_process.log_main);
        result.solo_process_and_output = Some(solo_process);
    }

    if p.quant_ge_count_yes {
        // STAR.cpp:258-263: sum the per-thread gene counts (chunkTr quants)
        let mut summed = None;
        if let Some(first_tr) = ra_chunks.first().and_then(|chunk| chunk.chunk_tr.as_ref()) {
            let mut quants = first_tr.quants.clone();
            for chunk in ra_chunks
                .iter()
                .skip(1)
                .take(p.run_thread_n.max(0).saturating_sub(1) as usize)
            {
                if let Some(chunk_tr) = &chunk.chunk_tr {
                    quantifications_l25_quantifications_addquants(&mut quants, &chunk_tr.quants);
                }
            }
            summed = Some(quants);
        }
        if let Some(quants) = summed {
            transcriptome_main.quants = quants;
        }
    }
    if p.quant_ge_count_yes && output.files {
        // STAR.cpp:258-265: ReadsPerGene.out.tab before BAM sorting
        transcriptome_l156_transcriptome_quantsoutput(
            &transcriptome_main,
            &format!("{}ReadsPerGene.out.tab", p.out_file_name_prefix),
            &stats_all,
        )?;
    }

    // PairedKeepInputOrder (runThreadN>1): the committer already wrote the SAM
    // records in input chunk order, which is what upstream's per-chunk files
    // (chunkFilesCat) produce.

    let chunk_bam_bin_files =
        if temp_files_by_bam_bin.is_empty() && p.out_bam_coord && !bam_bins_on_disk {
            crate::bam_sort_by_coordinate::bamsortbycoordinate_collect_temp_files(
                &p,
                &mut ra_chunks,
            )
        } else {
            Vec::new()
        };
    let bin_source = if bam_bins_on_disk {
        crate::bam_sort_by_coordinate::BamSortBinSource::Files
    } else if temp_files_by_bam_bin.is_empty() {
        crate::bam_sort_by_coordinate::BamSortBinSource::Memory(&chunk_bam_bin_files)
    } else {
        crate::bam_sort_by_coordinate::BamSortBinSource::Memory(temp_files_by_bam_bin)
    };
    let bam_sort = match coord_out_stream.take() {
        Some(stream) => {
            // bamSortByCoordinate.cpp:46: outBAMsortingThreadNactual threads
            // sort and compress the bins
            let mut writer = crate::in_out_streams::BgzfWriter::new(stream, p.out_bam_compression)
                .with_threads(p.out_bam_sorting_thread_nactual.max(1) as usize);
            crate::bam_sort_by_coordinate::bamsortbycoordinate_to_sink(
                &mut p,
                &ra_chunks,
                &genome_main,
                bin_source,
                &mut writer,
            )
            .and_then(|sort| writer.finish().map(|()| sort))
        }
        None => {
            let mut output_bam = Vec::new();
            crate::bam_sort_by_coordinate::bamsortbycoordinate_to_sink(
                &mut p,
                &ra_chunks,
                &genome_main,
                bin_source,
                &mut output_bam,
            )
            .map(|mut sort| {
                sort.output_bam = output_bam;
                sort
            })
        }
    };
    drop(chunk_bam_bin_files);
    // bamSortByCoordinate.cpp:10-11,26,32: sorting log lines (stdout gets the
    // "started sorting BAM" line); kept on a sorting error too (a7-3)
    let sort_log = std::mem::take(&mut p.bam_sorting_log);
    for line in sort_log.lines() {
        if line.ends_with(" ..... started sorting BAM") {
            result.log_stdout.push_str(line);
            result.log_stdout.push('\n');
        }
    }
    result.log_main.push_str(&sort_log);
    let bam_sort = bam_sort?;
    if p.out_bam_coord {
        result.bam_sort = Some(bam_sort);
    }

    if p.out_wig_flags.yes {
        result.log_stdout.push_str(&format!(
            "{} ..... started wiggle output\n",
            timefunctions_l4_timemonthdaytime()
        ));
        result.log_main.push_str(&format!(
            "{} ..... started wiggle output\n",
            timefunctions_l4_timemonthdaytime()
        ));
        // STAR.cpp:275-282: signalFromBAM reads Aligned.sortedByCoord.out.bam
        // (streamed; sorted order, so the result does not depend on how the
        // reads were mapped)
        let sig_name = format!("{}Signal", p.out_file_name_prefix);
        let signal = if !signal_records.is_empty() {
            signalfrombam_l5_signalfrombam(
                &sig_name,
                &p,
                &genome_main.chr_name_all,
                &genome_main.chr_length_all,
                signal_records,
            )?
        } else if output.files && p.out_std != "BAM_SortedByCoordinate" {
            let path = format!("{}Aligned.sortedByCoord.out.bam", p.out_file_name_prefix);
            let bam_err = {
                let path = path.clone();
                move |what: &str| -> String {
                    format!("EXITING because of fatal ERROR: {} {}\n", what, path)
                }
            };
            let mut bam_in = crate::bam_functions::open_input_bam_stream(&path)?;
            let header = crate::signal_from_bam::bam_read_header(&mut *bam_in, &bam_err)?;
            drop(bam_in);
            let mut source = crate::signal_from_bam::BamStreamSignalSource {
                open: move || crate::bam_functions::open_input_bam_stream(&path),
                bam_err: Box::new(bam_err),
            };
            crate::signal_from_bam::signalfrombam_stream(
                &sig_name,
                &p,
                &header.names,
                &header.lens,
                &mut source,
                true,
            )?
        } else {
            // library in-memory mode: the uncompressed sorted BAM is in the result
            let bam_err = |what: &str| -> String {
                format!("EXITING because of fatal ERROR: {} the sorted BAM\n", what)
            };
            let sorted = result
                .bam_sort
                .as_ref()
                .map(|sort| sort.output_bam.as_slice())
                .unwrap_or(&[]);
            let mut records = Vec::new();
            let mut names = genome_main.chr_name_all.clone();
            let mut lens = genome_main.chr_length_all.iter().map(|len| *len as u32).collect::<Vec<_>>();
            if !sorted.is_empty() {
                let mut reader: &[u8] = sorted;
                let header = crate::signal_from_bam::bam_read_header(&mut reader, &bam_err)?;
                names = header.names;
                lens = header.lens;
                let mut record = Vec::new();
                while crate::signal_from_bam::bam_read_record(&mut reader, &mut record, &bam_err)? {
                    records.push(crate::signal_from_bam::bam_record_signal_info(&record, &bam_err)?);
                }
            }
            let mut source = records.as_slice();
            crate::signal_from_bam::signalfrombam_stream(
                &sig_name,
                &p,
                &names,
                &lens,
                &mut source,
                output.files,
            )?
        };
        result.signal = Some(signal);
    }

    if p.p_ch.out_chim_sam_opened {
        for process_chunk in &result.process_chunks {
            for map_chunk in &process_chunk.map_chunks {
                p.p_ch
                    .out_chim_sam_contents
                    .push_str(&map_chunk.chimeric_sam_output);
            }
        }
    }

    if p.p_ch.out_chim_junction_opened {
        for process_chunk in &result.process_chunks {
            for map_chunk in &process_chunk.map_chunks {
                p.p_ch
                    .out_chim_junction_contents
                    .push_str(&map_chunk.chimeric_junction_output);
            }
        }
        let stats_lines = stats_l147_stats_writelines(
            &stats_all,
            &p.p_ch.out_junction_format,
            "#",
            &format!("2.7.11b   {}", p.command_line),
        );
        if !out_sinks.write_chim_junction(stats_lines.as_bytes())? {
            p.p_ch.out_chim_junction_contents.push_str(&stats_lines);
        }
    }

    // STAR.cpp:287: final progress report with the current time (a6-7)
    let raw_time_progress = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|duration| duration.as_secs() as libc::time_t)
        .unwrap_or(raw_time_finish_map);
    if let Some(progress) = stats_l73_stats_progressreport(&mut stats_all, raw_time_progress)
    {
        result.log_progress.push_str(&progress);
    }
    result.log_progress.push_str("ALL DONE!\n");
    // Stats.cpp:101: reportFinal takes the current time (after solo, BAM
    // sorting and wiggle output), also used for "Mapping speed" (a5-4)
    let raw_time_final = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|duration| duration.as_secs() as libc::time_t)
        .unwrap_or(raw_time_progress);
    result.log_final_out = stats_l99_stats_reportfinal(&mut stats_all, raw_time_final);
    result.log_stdout.push_str(&format!(
        "{} ..... finished successfully\n",
        timefunctions_l14_timemonthdaytime(stats_all.time_finish)
    ));
    result.log_main.push_str("ALL DONE!\n");

    if p.out_tmp_keep == "None" && sysremovedir_remove_created_tmp(&p) {
        result.removed_tmp = true;
    }
    result.killed_read_command_pids =
        parameters_closereadsfiles_l5_parameters_closereadsfiles(&mut p);
    // delete P.inOut: flush and close the output files
    out_sinks.finish_all()?;
    result.exit_code = 0;
    result.parameters = p;
    result.genome = Some(genome_main);
    result.transcriptome = Some(transcriptome_main);
    result.stats_all = stats_all;
    result.read_chunks = ra_chunks;
    Ok(())
}

/// Open the run's output streams (Parameters.cpp:600-680, 905-915 and
/// ParametersChimeric_initialize.cpp open them in upstream) for `output`, write
/// their headers, and return the handle shared by the mapping chunks plus the
/// coordinate-sorted BAM destination (written by bamSortByCoordinate).
/// Headers that are streamed are removed from `p` (they are written).
fn star_open_output_sinks(
    p: &mut crate::parameters_chimeric::Parameters,
    output: crate::in_out_streams::OutputMode,
) -> Result<
    (
        crate::in_out_streams::OutputSinksHandle,
        Option<crate::in_out_streams::OutStream>,
    ),
    String,
> {
    use crate::in_out_streams::{BgzfWriter, OutStream, OutputSinks, OutputSinksHandle};
    if !output.files && !output.stdout {
        return Ok((OutputSinksHandle::default(), None));
    }
    let prefix = p.out_file_name_prefix.clone();
    let open = |std_name: &str, file_name: &str| -> Result<OutStream, String> {
        if p.out_std == std_name {
            Ok(OutStream::stdout())
        } else {
            OutStream::create_file(&format!("{}{}", prefix, file_name))
        }
    };
    let mut sinks = OutputSinks {
        by_sjout_tmp_files: output.files,
        ..Default::default()
    };
    if p.out_bam_unsorted && output.streams(&p.out_std, "BAM_Unsorted") {
        let mut writer = BgzfWriter::new(open("BAM_Unsorted", "Aligned.out.bam")?, p.out_bam_compression);
        writer.write_header(&p.out_bam_unsorted_header)?;
        sinks.bam_unsorted = std::sync::Mutex::new(Some(writer));
    }
    let coord = if p.out_bam_coord && output.streams(&p.out_std, "BAM_SortedByCoordinate") {
        Some(open("BAM_SortedByCoordinate", "Aligned.sortedByCoord.out.bam")?)
    } else {
        None
    };
    if p.out_sam_bool && output.streams(&p.out_std, "SAM") {
        let mut out = open("SAM", "Aligned.out.sam")?;
        out.write_all(p.out_sam_contents.as_bytes())?;
        p.out_sam_contents.clear();
        sinks.sam = std::sync::Mutex::new(Some(out));
    }
    if p.quant_tr_sam_bam_yes && output.streams(&p.out_std, "BAM_Quant") {
        // a7-5: --quantTranscriptomeBAMcompression (Parameters.cpp:913)
        let mut writer = BgzfWriter::new(
            open("BAM_Quant", "Aligned.toTranscriptome.out.bam")?,
            p.quant_tr_sam_bam_compression,
        );
        writer.write_header(&p.out_quant_bam_header)?;
        sinks.bam_quant = std::sync::Mutex::new(Some(writer));
    }
    if output.files {
        if p.p_ch.out_chim_sam_opened {
            let mut out = OutStream::create_file(&format!("{}Chimeric.out.sam", prefix))?;
            out.write_all(p.p_ch.out_chim_sam_contents.as_bytes())?;
            p.p_ch.out_chim_sam_contents.clear();
            sinks.chim_sam = std::sync::Mutex::new(Some(out));
        }
        if p.p_ch.out_chim_junction_opened {
            let mut out = OutStream::create_file(&format!("{}Chimeric.out.junction", prefix))?;
            out.write_all(p.p_ch.out_chim_junction_contents.as_bytes())?;
            p.p_ch.out_chim_junction_contents.clear();
            sinks.chim_junction = std::sync::Mutex::new(Some(out));
        }
        if p.out_reads_unmapped == "Fastx" {
            let mut unmapped = Vec::new();
            for imate in 0..p.read_nends as usize {
                unmapped.push(Some(OutStream::create_file(&format!(
                    "{}Unmapped.out.mate{}",
                    prefix,
                    imate + 1
                ))?));
            }
            sinks.unmapped = std::sync::Mutex::new(unmapped);
        }
    }
    Ok((OutputSinksHandle::new(sinks), coord))
}

/// Lines of the junction-insertion log that C++ also writes to stdout
/// (GTF.cpp:21, sjdbBuildIndex.cpp:28).
pub fn sjdb_insert_stdout_lines(
    sjdb: &crate::parameters_chimeric::SjdbInsertJunctionsResult,
) -> String {
    let mut out = Vec::<&str>::new();
    for line in sjdb
        .log_main
        .lines()
        .chain(sjdb.sjdb_build_index.log_main.lines())
    {
        if (line.ends_with(" ..... processing annotations GTF")
            || line.ends_with(" ..... inserting junctions into the genome indices"))
            && !out.contains(&line)
        {
            out.push(line);
        }
    }
    let mut text = String::new();
    for line in out {
        if line.starts_with(' ') {
            // gtf.rs logs this line without the time stamp
            text.push_str(&timefunctions_l4_timemonthdaytime());
        }
        text.push_str(line);
        text.push('\n');
    }
    text
}

/// Contents of `<genomeDir>/extraReferences.txt` (empty if absent). Lines are
/// validated here because upstream `stoll` aborts on a malformed length
/// (upstream bug U10).
fn star_read_extra_references(g_dir: &str) -> Result<String, String> {
    let path = format!("{}/extraReferences.txt", g_dir);
    let Ok(contents) = crate::io_utils::read_to_string_lossy(&path) else {
        return Ok(String::new());
    };
    for line in contents.lines() {
        let mut fields = line.split(crate::parameter_info::cpp_is_space).filter(|f| !f.is_empty());
        if fields.next().is_none() {
            continue;
        }
        let name_ok = fields.next().is_some_and(|f| f.len() > 3);
        let length_ok = fields
            .next()
            .and_then(|f| f.get(3..))
            .is_some_and(|f| f.parse::<u64>().is_ok());
        if !name_ok || !length_ok {
            return Err(crate::error_warning::fatal_error(
                crate::error_warning::EXIT_CODE_GENOME_FILES,
                format!(
                    "EXITING because of FATAL ERROR: malformed line in {}: {}\nSOLUTION: each line has to be an @SQ header line: @SQ SN:name LN:length\n",
                    path, line
                ),
            ));
        }
    }
    Ok(contents)
}
