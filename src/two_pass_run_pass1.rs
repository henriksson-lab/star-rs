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
    if !p.two_pass_yes {
        return Ok(result);
    }

    let genome_main1 = genome_sjdb_insert_snapshot(genome_main);
    let mut p1 = p.clone();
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
    result.pass1_parameters = p1.clone();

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
            chunks.push(readalignchunk_l5_readalignchunk_readalignchunk(
                &p1,
                genome_main,
                transcriptome_main,
                ii,
            )?);
        }
        chunks
    };

    // Pass-1 mapping (twoPassRunPass1.cpp:74-79): map up to twopass1readsN
    // reads with the pass-1 parameters; only the junctions are collected.
    let mapping_injected = pass1_chunks_in_given;
    let mut transcriptome_pass1 = transcriptome_main.cloned().unwrap_or_default();
    let mut thread_chunks = crate::thread_control::ThreadControl::default();
    p1.i_read_all = 0;
    let mut process_result =
        Option::<crate::read_align_chunk::ReadAlignChunkProcessChunksResult>::None;
    result
        .log_main
        .push_str(&mapthreadsspawn_l6_mapthreadsspawn(
            p1.run_thread_n,
            &vec![0; p1.run_thread_n.max(0) as usize],
            &vec![0; p1.run_thread_n.max(0) as usize],
            || {
                if mapping_injected || pass1_chunks.is_empty() {
                    return Ok(String::new());
                }
                let process = match twopass_open_read_inputs(&p1)? {
                    TwoPassReadInputs::Readers(mut readers) => {
                        readalignchunk_processchunks_from_readers_l11_readalignchunk_processchunks(
                            &mut pass1_chunks[0],
                            &mut p1,
                            &mut thread_chunks,
                            &mut stats_all,
                            raw_time_start,
                            &mut readers,
                            |_ra| -1,
                            Some((&*genome_main, &mut transcriptome_pass1)),
                        )?
                    }
                    TwoPassReadInputs::Mates(input_mates) => {
                        readalignchunk_processchunks_l11_readalignchunk_processchunks(
                            &mut pass1_chunks[0],
                            &mut p1,
                            &mut thread_chunks,
                            &mut stats_all,
                            raw_time_start,
                            &input_mates,
                            |_ra| -1,
                            Some((&*genome_main, &mut transcriptome_pass1)),
                        )?
                    }
                };
                let log_main = process.log_main.clone();
                process_result = Some(process);
                Ok(log_main)
            },
        )?);
    if process_result.is_some()
        && let Some(chunk) = pass1_chunks.first()
    {
        stats_all.read_n += chunk.ra.stats_ra.read_n;
        stats_all.read_bases += chunk.ra.stats_ra.read_bases;
        stats_all.mapped_reads_u += chunk.ra.stats_ra.mapped_reads_u;
        stats_all.mapped_reads_m += chunk.ra.stats_ra.mapped_reads_m;
        stats_all.unmapped_mismatch += chunk.ra.stats_ra.unmapped_mismatch;
        stats_all.unmapped_short += chunk.ra.stats_ra.unmapped_short;
        stats_all.unmapped_other += chunk.ra.stats_ra.unmapped_other;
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

    std::fs::create_dir_all(&p.two_pass_dir).map_err(|e| e.to_string())?;
    let _ = std::fs::write(
        format!("{}/Log.final.out", p.two_pass_dir),
        &result.log_final_out,
    );
    p.two_pass_pass2 = true;
    p.two_pass_pass1sj_file = format!("{}/SJ.out.tab", p.two_pass_dir);
    std::fs::write(&p.two_pass_pass1sj_file, &output_sj.sj_out_tab).map_err(|e| e.to_string())?;
    result.pass1_sj_file = p.two_pass_pass1sj_file.clone();

    let sjdb_insert =
        sjdbinsertjunctions_l11_sjdbinsertjunctions(p, genome_main, &genome_main1, sjdb_loci)?;
    result.log_main.push_str(&sjdb_insert.log_main);
    result
        .log_stdout
        .push_str(&crate::star::sjdb_insert_stdout_lines(&sjdb_insert));

    result.killed_read_command_pids = parameters_closereadsfiles_l5_parameters_closereadsfiles(p);
    result.reopened_reads =
        parameters_openreadsfiles_l5_parameters_openreadsfiles(p, existing_read_files)?;
    result.log_main.push_str(&result.reopened_reads.log_main);

    result.pass1_chunks = std::mem::take(&mut pass1_chunks);
    result.output_sj = output_sj;
    result.sjdb_insert = Some(sjdb_insert);
    Ok(result)
}

enum TwoPassReadInputs {
    Readers(Vec<Box<dyn std::io::BufRead>>),
    Mates(Vec<String>),
}

/// Open the read inputs for the 1st pass. This mirrors the read-input setup of
/// the 2nd pass in star.rs (`star_l58_main`); keep the two in sync.
fn twopass_open_read_inputs(
    p: &crate::parameters_chimeric::Parameters,
) -> Result<TwoPassReadInputs, String> {
    if !p.read_files_command_string.is_empty() {
        let mut input_mates = vec![String::new(); p.read_nends as usize];
        for imate in 0..p.read_nends as usize {
            for ifile in 0..p.read_files_n as usize {
                let file_name = p
                    .read_files_names
                    .get(imate)
                    .and_then(|v| v.get(ifile))
                    .ok_or_else(|| {
                        "EXITING: because of fatal INPUT file error: could not open read file: \nSOLUTION: check that this file exists and has read permision.\n".to_string()
                    })?;
                input_mates[imate].push_str(&format!("FILE {}\n", ifile));
                let plain_cat = p.read_files_command.first().map(|s| s.as_str()) == Some("-")
                    && p.read_files_command_string.trim() == "cat";
                let contents = if plain_cat || p.read_files_command.is_empty() {
                    crate::io_utils::read_to_string_auto_gzip(file_name).map_err(|_| {
                        format!(
                            "EXITING: because of fatal INPUT file error: could not open read file: {}\nSOLUTION: check that this file exists and has read permision.\n",
                            file_name
                        )
                    })?
                } else {
                    let command_words = &p.read_files_command;
                    let output = std::process::Command::new(&command_words[0])
                        .args(&command_words[1..])
                        .arg(file_name)
                        .output()
                        .map_err(|e| {
                            format!(
                                "EXITING: because of fatal EXECUTION error: failed to execute readFilesCommand {} for {}\n{}\n",
                                command_words.join(" "),
                                file_name,
                                e
                            )
                        })?;
                    String::from_utf8_lossy(&output.stdout).into_owned()
                };
                input_mates[imate].push_str(&contents);
                if !contents.ends_with('\n') {
                    input_mates[imate].push('\n');
                }
            }
        }
        Ok(TwoPassReadInputs::Mates(input_mates))
    } else {
        let mut input_readers = Vec::new();
        for imate in 0..p.read_nends as usize {
            let rf_name = p
                .read_files_names
                .get(imate)
                .and_then(|v| v.first())
                .cloned()
                .unwrap_or_else(|| {
                    format!(
                        "{}{}",
                        p.read_files_prefix_final,
                        p.read_files_in.get(imate).cloned().unwrap_or_default()
                    )
                });
            input_readers.push(crate::io_utils::open_bufread_auto_gzip(&rf_name).map_err(|_| {
                format!(
                    "EXITING because of fatal input ERROR: could not open readFilesIn={}\n",
                    rf_name
                )
            })?);
        }
        Ok(TwoPassReadInputs::Readers(input_readers))
    }
}
