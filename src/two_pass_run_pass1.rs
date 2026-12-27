#![allow(non_snake_case)]
#![allow(non_camel_case_types)]
#![allow(unused_imports)]

use crate::*;

#[doc = "Original `twoPassRunPass1` at STAR/source/twoPassRunPass1.cpp:9. Args: P: Parameters, genomeMain: Genome, transcriptomeMain: Transcriptome, sjdbLoci: SjdbClass"]
pub fn twopassrunpass1_l9_twopassrunpass1(
    p: &mut crate::parameters_chimeric::Parameters,
    genome_main: &mut crate::genome::Genome,
    transcriptome_main: Option<&crate::transcriptome::Transcriptome>,
    sjdb_loci: &mut crate::sjdb_class::SjdbClass,
    pass1_chunks_in: Option<Vec<crate::read_align_chunk::ReadAlignChunk>>,
    existing_read_files: &std::collections::BTreeSet<String>,
) -> Result<crate::parameters_chimeric::TwoPassRunPass1Result, String> {
    let mut result = crate::parameters_chimeric::TwoPassRunPass1Result::default();
    twopassrunpass1_into(
        p,
        genome_main,
        transcriptome_main,
        sjdb_loci,
        pass1_chunks_in,
        existing_read_files,
        &mut result,
    )?;
    Ok(result)
}

/// twoPassRunPass1 filling `result` as it goes: on error, `result.log_main`,
/// `log_stdout` and `log_progress` hold what upstream has already written to
/// Log.out, stdout and Log.progress.out (it streams them).
pub fn twopassrunpass1_into(
    p: &mut crate::parameters_chimeric::Parameters,
    genome_main: &mut crate::genome::Genome,
    transcriptome_main: Option<&crate::transcriptome::Transcriptome>,
    sjdb_loci: &mut crate::sjdb_class::SjdbClass,
    pass1_chunks_in: Option<Vec<crate::read_align_chunk::ReadAlignChunk>>,
    existing_read_files: &std::collections::BTreeSet<String>,
    result: &mut crate::parameters_chimeric::TwoPassRunPass1Result,
) -> Result<(), String> {
    if !p.two_pass_yes {
        return Ok(());
    }

    let genome_main1 = genome_sjdb_insert_snapshot(genome_main);
    // C++ makes a local copy P1 (freed at the end); the 1st pass has no solo,
    // so the CB whitelist is not copied (a4-6).
    let whitelist = p.p_solo.take_whitelist();
    let mut p1 = p.clone();
    p.p_solo.restore_whitelist(whitelist);
    if p1.out_sam_type.is_empty() {
        p1.out_sam_type.push("None".to_string());
    } else {
        p1.out_sam_type[0] = "None".to_string();
    }
    p1.out_sam_bool = false;
    p1.out_bam_unsorted = false;
    p1.out_bam_coord = false;
    p1.p_ch.segment_min = 0;
    p1.quant_yes = false;
    p1.quant_tr_sam_yes = false;
    p1.quant_tr_sam_bam_yes = false;
    p1.quant_gene_full_yes = false;
    p1.quant_ge_count_yes = false;
    p1.quant_gene_yes = false;
    p1.out_sam_unmapped_within = false;
    p1.out_filter_by_sjout_stage = 0;
    p1.out_reads_unmapped = "None".to_string();
    p1.out_file_name_prefix = p.two_pass_dir.clone();
    if p.two_pass_pass1reads_n > 0 {
        p1.read_map_number = std::cmp::min(p.two_pass_pass1reads_n, p.read_map_number);
    }
    p1.wasp_output_mode = "None".to_string();
    p1.wasp_yes = false;
    p1.wasp_sam_tag = false;
    p1.p_solo.type_str = "None".to_string();
    p1.p_solo.solo_type = 0;
    p1.p_ge.transform.out_yes = false;
    p1.p_ge.transform.out_quant = false;
    p1.p_ge.transform.out_sam = false;
    p1.p_ge.transform.out_sj = false;

    let mut stats_all = crate::stats::Stats::default();
    stats_l4_stats_resetn(&mut stats_all);
    let raw_time_start = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|duration| duration.as_secs() as libc::time_t)
        .unwrap_or(0);
    stats_all.time_start = raw_time_start;
    stats_all.time_start_map = raw_time_start;
    result.log_progress.push_str(&format!(
        "{}\tStarted 1st pass mapping\n",
        timefunctions_l14_timemonthdaytime(raw_time_start)
    ));
    result.log_stdout.push_str(&format!(
        "{} ..... started 1st pass mapping\n",
        timefunctions_l14_timemonthdaytime(raw_time_start)
    ));

    let conv_yes = genome_main.genome_out.conv_yes;
    genome_main.genome_out.conv_yes = false;

    let pass1_chunks_in_given = pass1_chunks_in.is_some();
    let mut pass1_chunks = if let Some(chunks) = pass1_chunks_in {
        chunks
    } else {
        let mut chunks = Vec::with_capacity(p1.run_thread_n.max(0) as usize);
        for ii in 0..p1.run_thread_n {
            let mut chunk =
                readalignchunk_l5_readalignchunk_readalignchunk(&p1, genome_main, transcriptome_main, ii)?;
            // ReadAlignChunk.cpp:116 chunkFstreamOpen "Opening the file" lines
            result.log_main.push_str(&std::mem::take(&mut chunk.log_main));
            chunks.push(chunk);
        }
        chunks
    };

    // Pass-1 mapping (twoPassRunPass1.cpp:74-79): map up to twopass1readsN
    // reads with the pass-1 parameters; only the junctions are collected.
    let mapping_injected = pass1_chunks_in_given;
    // C++ passes no transcriptome to the 1st pass; threads without their own
    // copy use this one
    let transcriptome_pass1 = transcriptome_main.cloned().unwrap_or_default();
    p1.i_read_all = 0;
    let committer = std::sync::Arc::new(crate::map_threads_spawn::MapOutputCommitter::new(
        crate::in_out_streams::OutputSinksHandle::default(),
        std::mem::take(&mut stats_all),
        raw_time_start,
    ));
    let mut mapped = false;
    crate::map_threads_spawn::mapthreadsspawn_into(
            p1.run_thread_n,
            &vec![0; p1.run_thread_n.max(0) as usize],
            &vec![0; p1.run_thread_n.max(0) as usize],
            &mut result.log_main,
            || {
                if mapping_injected || pass1_chunks.is_empty() {
                    return Ok(String::new());
                }
                // Same streaming read input as the 2nd pass (star.rs).
                let (mut readers, _open_log) =
                    crate::parameters_open_reads_files::parameters_open_read_input_streams(&p1)?;
                let ctx = crate::map_threads_spawn::MapThreadsContext {
                    p: &p1,
                    genome: &*genome_main,
                    transcriptome: &transcriptome_pass1,
                    committer: &committer,
                    time_current: raw_time_start,
                    thread_tmp_files: false,
                };
                crate::map_threads_spawn::map_threads_process_chunks(
                    &ctx,
                    &mut pass1_chunks,
                    Some(&mut readers),
                    0,
                )?;
                mapped = true;
                Ok(committer.with_state(|st| std::mem::take(&mut st.log_main)))
            },
        )
        .inspect_err(|_| {
            // keep the Log.out / Log.progress.out lines of the pass-1 chunks
            // committed before the error (upstream streams them)
            committer.with_state(|st| {
                result.log_main.push_str(&std::mem::take(&mut st.log_main));
                result.log_progress.push_str(&std::mem::take(&mut st.log_progress));
            });
        })?;
    // Stats::progressReport lines of the 1st pass (ReadAlignChunk_mapChunk.cpp:126)
    let st = committer.take_state();
    stats_all = st.stats_all;
    if mapped {
        result.log_progress.push_str(&st.log_progress);
    }
    let output_sj = outputsj_l20_outputsj(&pass1_chunks, &mut p1, genome_main)?;
    result.log_main.push_str(&output_sj.log_main);

    genome_main.genome_out.conv_yes = conv_yes;

    let raw_time_finish = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|duration| duration.as_secs() as libc::time_t)
        .unwrap_or(0);
    result.log_progress.push_str(&format!(
        "{}\tFinished 1st pass mapping\n",
        timefunctions_l14_timemonthdaytime(raw_time_finish)
    ));
    result.log_stdout.push_str(&format!(
        "{} ..... finished 1st pass mapping\n",
        timefunctions_l14_timemonthdaytime(raw_time_finish)
    ));
    stats_all.time_finish_map = raw_time_finish;
    result.log_final_out = stats_l99_stats_reportfinal(&mut stats_all, raw_time_finish);

    let output_file_error = |file_name: &str| {
        // ofstrOpen (streamFuns.cpp:91)
        crate::error_warning::fatal_error(
            crate::error_warning::EXIT_CODE_FILE_OPEN,
            format!(
                "outputSJ: exiting because of *OUTPUT FILE* error: could not create output file {}\nSOLUTION: check that the path exists and you have write permission for this file. Also check ulimit -n and increase it to allow more open files.\n",
                file_name
            ),
        )
    };
    std::fs::create_dir_all(&p.two_pass_dir).map_err(|_| output_file_error(&p.two_pass_dir))?;
    let _ = std::fs::write(
        format!("{}/Log.final.out", p.two_pass_dir),
        &result.log_final_out,
    );
    p.two_pass_pass2 = true;
    p.two_pass_pass1sj_file = format!("{}/SJ.out.tab", p.two_pass_dir);
    std::fs::write(&p.two_pass_pass1sj_file, &output_sj.sj_out_tab)
        .map_err(|_| output_file_error(&p.two_pass_pass1sj_file))?;
    result.pass1_sj_file = p.two_pass_pass1sj_file.clone();

    let mut sjdb_insert = crate::parameters_chimeric::SjdbInsertJunctionsResult::default();
    let inserted = crate::sjdb_insert_junctions::sjdbinsertjunctions_into(
        p,
        genome_main,
        &genome_main1,
        sjdb_loci,
        &mut sjdb_insert,
    );
    result.log_main.push_str(&sjdb_insert.log_main);
    result
        .log_stdout
        .push_str(&crate::star::sjdb_insert_stdout_lines(&sjdb_insert));
    inserted?;

    result.killed_read_command_pids = parameters_closereadsfiles_l5_parameters_closereadsfiles(p);
    result.reopened_reads =
        parameters_openreadsfiles_l5_parameters_openreadsfiles(p, existing_read_files)?;
    result.log_main.push_str(&result.reopened_reads.log_main);

    result.pass1_parameters = p1;
    result.pass1_chunks = std::mem::take(&mut pass1_chunks);
    result.output_sj = output_sj;
    result.sjdb_insert = Some(sjdb_insert);
    Ok(())
}

