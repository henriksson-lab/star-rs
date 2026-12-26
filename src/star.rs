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
) -> Result<crate::parameters_chimeric::StarMainResult, String> {
    let mut result = crate::parameters_chimeric::StarMainResult {
        parameters: p.clone(),
        ..Default::default()
    };

    if arg_in.len() <= 1 {
        result.usage = star_l36_usage(0, "2.7.11b", "COMPILATION_TIME_PLACE", parameters_default);
        result.exit_code = 0;
        return Ok(result);
    }
    if arg_in.len() == 2 && (arg_in[1] == "-h" || arg_in[1] == "--help") {
        result.usage = star_l36_usage(1, "2.7.11b", "COMPILATION_TIME_PLACE", parameters_default);
        result.exit_code = 0;
        return Ok(result);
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

    if run_mode == "genomeGenerate" {
        let gtf_contents = if p.p_ge.sjdb_gtf_file != "-" && p.p_ge.sjdb_overhang > 0 {
            Some(
                crate::io_utils::read_to_string_auto_gzip(&p.p_ge.sjdb_gtf_file).map_err(|_| {
                    format!(
                        "FATAL error, could not open file pGe.sjdbGTFfile={}\n",
                        p.p_ge.sjdb_gtf_file
                    )
                })?,
            )
        } else {
            None
        };
        let mut genome_main = genome_l15_genome_genome(p.p_ge.clone());
        let gen_out = genome_genomegenerate_l98_genome_genomegenerate(
            &mut genome_main,
            &mut p,
            gtf_contents.as_deref(),
        )?;
        result.log_main.push_str(&gen_out.log_main);
        result.log_stdout.push_str(&gen_out.log_stdout);
        result.genome_generate.push(gen_out);

        if p.p_ge.transform.type_ > 0 {
            p.p_ge.transform.type_ = 0;
            p.p_ge.transform.type_string = "None".to_string();
            p.p_ge.transform.vcf_file = "-".to_string();
            p.p_ge.g_dir.push_str("/OriginalGenome/");
            let mut genome_orig = genome_l15_genome_genome(p.p_ge.clone());
            let gen_orig = genome_genomegenerate_l98_genome_genomegenerate(
                &mut genome_orig,
                &mut p,
                gtf_contents.as_deref(),
            )?;
            result.log_main.push_str(&gen_orig.log_main);
            result.log_stdout.push_str(&gen_orig.log_stdout);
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
        return Ok(result);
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
        return Ok(result);
    } else if run_mode == "inputAlignmentsFromBAM" {
        let bam_file_name = p.input_bam_file.clone();
        // STAR.cpp: only wiggle output or duplicate removal are supported; the
        // BAM is not read otherwise.
        if !p.out_wig_flags.yes && p.bam_remove_duplicates_type == "-" {
            return Err("EXITING because of fatal INPUT ERROR: at the moment --runMode inputFromBAM only works with --outWigType bedGraph OR --bamRemoveDuplicatesType Identical\n".to_string());
        }
        let bam_err = |what: &str| -> String {
            format!(
                "EXITING because of fatal ERROR: {} --inputBAMfile {}\n",
                what, bam_file_name
            )
        };
        // The BAM is streamed (decompressed block by block), never loaded
        // whole: memory is bounded by one dedup group (upstream: bgzf_read into
        // a limitBAMsortRAM buffer).
        let mut bam_in = crate::bam_functions::open_input_bam_stream(&bam_file_name)?;
        // Read exactly buf.len() bytes; Ok(false) on a clean EOF before the
        // first byte, Err(what) on a short read.
        let read_bytes = |reader: &mut dyn std::io::Read,
                          buf: &mut [u8],
                          short: &str|
         -> Result<bool, String> {
            let mut got = 0usize;
            while got < buf.len() {
                match reader.read(&mut buf[got..]) {
                    Ok(0) => break,
                    Ok(n) => got += n,
                    Err(err) if err.kind() == std::io::ErrorKind::Interrupted => {}
                    Err(err) => {
                        let msg = err.to_string();
                        return Err(if msg.starts_with("EXITING") {
                            msg
                        } else {
                            bam_err("could not read BAM header from")
                        });
                    }
                }
            }
            if got == 0 && !buf.is_empty() {
                return Ok(false);
            }
            if got < buf.len() {
                return Err(bam_err(short));
            }
            Ok(true)
        };

        let mut header_bytes = vec![0u8; 12];
        if !read_bytes(&mut *bam_in, &mut header_bytes[..8], "could not read BAM header from")?
            || &header_bytes[0..4] != b"BAM\x01"
        {
            return Err(bam_err("could not read BAM header from"));
        }
        let header_len_i32 = i32::from_ne_bytes(header_bytes[4..8].try_into().unwrap());
        if header_len_i32 < 0 {
            return Err(bam_err("malformed BAM header in"));
        }
        let header_len = header_len_i32 as usize;
        header_bytes.resize(8 + header_len + 4, 0);
        if !read_bytes(&mut *bam_in, &mut header_bytes[8..], "truncated BAM header in")? {
            return Err(bam_err("truncated BAM header in"));
        }
        let ref_n = i32::from_ne_bytes(header_bytes[8 + header_len..].try_into().unwrap());
        if ref_n < 0 {
            return Err(bam_err("malformed BAM reference header in"));
        }
        let mut target_names = Vec::<String>::new();
        let mut target_lens = Vec::<u32>::new();
        for _ in 0..ref_n {
            let mut len4 = [0u8; 4];
            if !read_bytes(&mut *bam_in, &mut len4, "truncated BAM reference header in")? {
                return Err(bam_err("truncated BAM reference header in"));
            }
            let name_len_i32 = i32::from_ne_bytes(len4);
            if name_len_i32 <= 0 {
                return Err(bam_err("malformed BAM reference header in"));
            }
            let name_len = name_len_i32 as usize;
            let mut name_and_len = vec![0u8; name_len + 4];
            if !read_bytes(&mut *bam_in, &mut name_and_len, "truncated BAM reference header in")? {
                return Err(bam_err("truncated BAM reference header in"));
            }
            header_bytes.extend_from_slice(&len4);
            header_bytes.extend_from_slice(&name_and_len);
            let name_bytes = &name_and_len[..name_len];
            let name_end = name_bytes
                .iter()
                .position(|byte| *byte == 0)
                .unwrap_or(name_bytes.len());
            target_names.push(String::from_utf8_lossy(&name_bytes[..name_end]).to_string());
            target_lens.push(u32::from_ne_bytes(
                name_and_len[name_len..].try_into().unwrap(),
            ));
        }

        let dedup_mode = !p.out_wig_flags.yes;
        let processed_name = format!("{}Processed.out.bam", p.out_file_name_prefix);
        let mut processed_out: Option<crate::in_out_streams::BgzfWriter> = None;
        if dedup_mode {
            result.log_stdout.push_str(&format!(
                "{} ..... reading from BAM, remove duplicates, output BAM\n",
                timefunctions_l4_timemonthdaytime()
            ));
            result.log_main.push_str(&format!(
                "{} ..... reading from BAM, remove duplicates, output BAM\n",
                timefunctions_l4_timemonthdaytime()
            ));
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

        let mut signal_records = Vec::<crate::parameters_chimeric::SignalFromBamRecord>::new();
        let mut record = Vec::<u8>::new();
        loop {
            let mut len4 = [0u8; 4];
            if !read_bytes(&mut *bam_in, &mut len4, "truncated BAM record in")? {
                break;
            }
            let block_len = i32::from_ne_bytes(len4);
            if block_len < 32 {
                return Err(bam_err("malformed BAM record in"));
            }
            let record_len = 4usize
                .checked_add(block_len as usize)
                .ok_or_else(|| bam_err("malformed BAM record in"))?;
            record.clear();
            record.extend_from_slice(&len4);
            record.resize(record_len, 0);
            if !read_bytes(&mut *bam_in, &mut record[4..], "truncated BAM record in")? {
                return Err(bam_err("truncated BAM record in"));
            }
            let record = &record[..];
            let mut bam1 = crate::bam_output::Bam1::default();
            if bamfunctions_l30_bam_read1_fromarray(record, &mut bam1) < 0 {
                return Err(bam_err("malformed BAM record in"));
            }
            let cigar_start = 4usize
                .checked_add(32)
                .and_then(|v| v.checked_add(bam1.core.l_qname as usize))
                .ok_or_else(|| {
                    bam_err("malformed BAM record in")
                })?;
            let cigar_bytes = (bam1.core.n_cigar as usize).checked_mul(4).ok_or_else(|| {
                bam_err("malformed BAM record in")
            })?;
            let seq_start = cigar_start.checked_add(cigar_bytes).ok_or_else(|| {
                bam_err("malformed BAM record in")
            })?;
            let seq_bytes = (bam1.core.l_qseq as usize).div_ceil(2);
            let qual_start = seq_start.checked_add(seq_bytes).ok_or_else(|| {
                bam_err("malformed BAM record in")
            })?;
            let aux_start = qual_start
                .checked_add(bam1.core.l_qseq.max(0) as usize)
                .ok_or_else(|| {
                    bam_err("malformed BAM record in")
                })?;
            if aux_start > record.len() {
                return Err(bam_err("malformed BAM record in"));
            }
            let mut cigar = Vec::<u32>::new();
            for ic in 0..bam1.core.n_cigar as usize {
                let start = cigar_start + ic * 4;
                if start + 4 <= record.len() {
                    cigar.push(u32::from_ne_bytes(
                        record[start..start + 4].try_into().unwrap(),
                    ));
                }
            }
            let mut nh = None;
            let mut aux_pos = aux_start;
            while aux_pos + 3 <= record.len() {
                let tag0 = record[aux_pos];
                let tag1 = record[aux_pos + 1];
                let type_ = record[aux_pos + 2];
                aux_pos += 3;
                match type_ {
                    b'c' | b'C' | b'A' => {
                        if aux_pos + 1 > record.len() {
                            break;
                        }
                        let value = record[aux_pos] as u32;
                        if tag0 == b'N' && tag1 == b'H' {
                            nh = Some(value);
                        }
                        aux_pos += 1;
                    }
                    b's' | b'S' => {
                        if aux_pos + 2 > record.len() {
                            break;
                        }
                        let value =
                            u16::from_ne_bytes(record[aux_pos..aux_pos + 2].try_into().unwrap())
                                as u32;
                        if tag0 == b'N' && tag1 == b'H' {
                            nh = Some(value);
                        }
                        aux_pos += 2;
                    }
                    b'i' | b'I' => {
                        if aux_pos + 4 > record.len() {
                            break;
                        }
                        let value =
                            u32::from_ne_bytes(record[aux_pos..aux_pos + 4].try_into().unwrap());
                        if tag0 == b'N' && tag1 == b'H' {
                            nh = Some(value);
                        }
                        aux_pos += 4;
                    }
                    b'f' => {
                        if aux_pos + 4 > record.len() {
                            break;
                        }
                        aux_pos += 4;
                    }
                    b'Z' | b'H' => {
                        while aux_pos < record.len() && record[aux_pos] != 0 {
                            aux_pos += 1;
                        }
                        aux_pos += usize::from(aux_pos < record.len());
                    }
                    _ => break,
                }
            }
            if !dedup_mode {
                signal_records.push(crate::parameters_chimeric::SignalFromBamRecord {
                    tid: bam1.core.tid,
                    pos: bam1.core.pos.max(0) as u32,
                    flag: bam1.core.flag as u16,
                    cigar,
                    nh,
                });
                continue;
            }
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

        if p.out_wig_flags.yes {
            result.log_stdout.push_str(&format!(
                "{} ..... reading from BAM, output wiggle\n",
                timefunctions_l4_timemonthdaytime()
            ));
            result.log_main.push_str(&format!(
                "{} ..... reading from BAM, output wiggle\n",
                timefunctions_l4_timemonthdaytime()
            ));
            result.signal = Some(signalfrombam_l5_signalfrombam(
                &format!("{}Signal", p.out_file_name_prefix),
                &p,
                &target_names,
                &target_lens,
                &signal_records,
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
        return Ok(result);
    } else if run_mode == "soloCellFiltering" {
        let input_prefix = p.run_mode_in.get(1).cloned().unwrap_or_default();
        let input_prefix = format!("{}/", input_prefix);
        let matrix_file = format!(
            "{}{}",
            input_prefix,
            p.p_solo
                .out_file_names
                .get(3)
                .cloned()
                .unwrap_or_else(|| "matrix.mtx".to_string())
        );
        let barcodes_file = format!(
            "{}{}",
            input_prefix,
            p.p_solo
                .out_file_names
                .get(2)
                .cloned()
                .unwrap_or_else(|| "barcodes.tsv".to_string())
        );
        let features_file = format!(
            "{}{}",
            input_prefix,
            p.p_solo
                .out_file_names
                .get(1)
                .cloned()
                .unwrap_or_else(|| "features.tsv".to_string())
        );
        let matrix_contents = std::fs::read_to_string(&matrix_file).map_err(|err| {
            format!(
                "EXITING because of fatal INPUT FILE error: could not open {}\n{}",
                matrix_file, err
            )
        })?;
        let barcodes_contents = std::fs::read_to_string(&barcodes_file).map_err(|err| {
            format!(
                "EXITING because of fatal INPUT FILE error: could not open {}\n{}",
                barcodes_file, err
            )
        })?;
        let features_contents = std::fs::read_to_string(&features_file).map_err(|err| {
            format!(
                "EXITING because of fatal INPUT FILE error: could not open {}\n{}",
                features_file, err
            )
        })?;
        let transcriptome_main = transcriptome_main_in.unwrap_or_default();
        let current_dir = std::env::current_dir()
            .map(|path| path.to_string_lossy().to_string())
            .unwrap_or_else(|_| ".".to_string());
        let solo_result = solo_l23_solo_solo(
            &p,
            &transcriptome_main,
            &matrix_contents,
            &barcodes_contents,
            &features_contents,
            &current_dir,
        )?;
        result.log_stdout.push_str(&solo_result.log_stdout);
        result.log_main.push_str(&solo_result.log_main);
        result.solo_cell_filtering = Some(solo_result);
        result.exit_code = 0;
        result.parameters = p;
        result.transcriptome = Some(transcriptome_main);
        return Ok(result);
    } else if run_mode != "alignReads" && run_mode != "soloCellFiltering" {
        result.log_main.push_str(&format!(
            "EXITING because of INPUT ERROR: unknown value of input parameter runMode={}\n",
            run_mode
        ));
        result.exit_code = 1;
        result.parameters = p;
        return Ok(result);
    }

    let mut transcriptome_main = transcriptome_main_in.unwrap_or_default();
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

    let solo_cell_filter = solo_l23_solo_solo(&p, &transcriptome_main, "", "", "", ".")?;
    result.log_stdout.push_str(&solo_cell_filter.log_stdout);
    result.log_main.push_str(&solo_cell_filter.log_main);
    if solo_cell_filter.exited {
        result.exit_code = 0;
        result.parameters = p;
        result.genome = Some(genome_main);
        return Ok(result);
    }

    let mut sjdb_loci = crate::sjdb_class::SjdbClass::default();
    if p.sjdb_insert_yes {
        let genome_main1 = genome_sjdb_insert_snapshot(&genome_main);
        let sjdb = sjdbinsertjunctions_l11_sjdbinsertjunctions(
            &mut p,
            &mut genome_main,
            &genome_main1,
            &mut sjdb_loci,
        )?;
        result.log_main.push_str(&sjdb.log_main);
        result
            .log_stdout
            .push_str(&sjdb_insert_stdout_lines(&sjdb));
        result.sjdb_insert = Some(sjdb);
    }

    result
        .log_progress
        .push_str(&stats_l62_stats_progressreportheader());

    let two_pass = twopassrunpass1_l9_twopassrunpass1(
        &mut p,
        &mut genome_main,
        Some(&transcriptome_main),
        &mut sjdb_loci,
        pass1_chunks_in,
        existing_read_files,
    )?;
    result.log_progress.push_str(&two_pass.log_progress);
    result.log_stdout.push_str(&two_pass.log_stdout);
    result.log_main.push_str(&two_pass.log_main);
    if two_pass.sjdb_insert.is_some() || !two_pass.log_progress.is_empty() {
        result.two_pass = Some(two_pass);
    }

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
        std::fs::read_to_string(&p.out_sam_header_comment_file).unwrap_or_default()
    } else {
        String::new()
    };
    // samHeaders.cpp:35-53: extra references listed in genomeDir
    let extra_references_txt = star_read_extra_references(&p.p_ge.g_dir)?;
    // Parameters_openReadsFiles.cpp:106-108: @PG/@CO/@RG/... header lines of
    // input SAM reads are copied to the output header
    if p.read_files_type_n == 10 && p.sam_header_extra.is_empty() {
        p.sam_header_extra = star_read_input_sam_header(&p)?;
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
            chunks.push(readalignchunk_l5_readalignchunk_readalignchunk(
                &p,
                &genome_main,
                Some(&transcriptome_main),
                ii,
            )?);
        }
        chunks
    };

    // Output streams (InOutStreams): opened before mapping and written while
    // mapping when the run writes files; otherwise outputs stay in memory.
    let (out_sinks, mut coord_out_stream) = star_open_output_sinks(&mut p, output)?;
    let bam_bins_on_disk = output.files && p.out_bam_coord && !map_chunks_injected;
    if !map_chunks_injected {
        for chunk in ra_chunks.iter_mut() {
            chunk.out_sinks = out_sinks.clone();
            if bam_bins_on_disk {
                crate::bam_output::bamoutput_open_bin_files(
                    &mut chunk.chunk_out_bam_coord,
                    p.run_dir_perm,
                )?;
            }
        }
    }

    let mut collected_signal_records = Vec::<crate::parameters_chimeric::SignalFromBamRecord>::new();
    let mut thread_chunks = crate::thread_control::ThreadControl::default();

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
        let mut process_chunks_result =
            Option::<crate::read_align_chunk::ReadAlignChunkProcessChunksResult>::None;
        result
            .log_main
            .push_str(&mapthreadsspawn_l6_mapthreadsspawn(
                p.run_thread_n,
                &vec![0; p.run_thread_n.max(0) as usize],
                &vec![0; p.run_thread_n.max(0) as usize],
                || {
                    if map_chunks_injected || ra_chunks.is_empty() {
                        return Ok(String::new());
                    }
                    let Some(readers) = input_readers.as_mut() else {
                        return Ok(String::new());
                    };
                    let process =
                        readalignchunk_processchunks_from_readers_l11_readalignchunk_processchunks(
                            &mut ra_chunks[0],
                            &mut p,
                            &mut thread_chunks,
                            &mut stats_all,
                            raw_time_map,
                            readers,
                            |_ra| -1,
                            Some((&genome_main, &mut transcriptome_main)),
                        )?;
                    let log_main = process.log_main.clone();
                    process_chunks_result = Some(process);
                    Ok(log_main)
                },
            )?);
        if let Some(mut process) = process_chunks_result {
            if p.out_sam_bool {
                // move (not copy) the SAM text: keeps one copy in memory
                for map_chunk in &mut process.map_chunks {
                    let sam = std::mem::take(&mut map_chunk.direct_sam_output);
                    match String::from_utf8(sam) {
                        Ok(text) if p.out_sam_contents.is_empty() => p.out_sam_contents = text,
                        Ok(text) => p.out_sam_contents.push_str(&text),
                        Err(e) => p
                            .out_sam_contents
                            .push_str(&String::from_utf8_lossy(e.as_bytes())),
                    }
                }
            }
            for map_chunk in &mut process.map_chunks {
                collected_signal_records.append(&mut map_chunk.signal_records);
            }
            // (a2-12) mapChunk already added each chunk's stats to stats_all.
            result.process_chunks.push(process);
        }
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
        result
            .log_main
            .push_str(&mapthreadsspawn_l6_mapthreadsspawn(
                p.run_thread_n,
                &vec![0; p.run_thread_n.max(0) as usize],
                &vec![0; p.run_thread_n.max(0) as usize],
                || {
                    if map_chunks_injected || ra_chunks.is_empty() {
                        return Ok(String::new());
                    }
                    let process = readalignchunk_processchunks_l11_readalignchunk_processchunks(
                        &mut ra_chunks[0],
                        &mut p,
                        &mut thread_chunks,
                        &mut stats_all,
                        raw_time_map,
                        &[],
                        |_ra| -1,
                        Some((&genome_main, &mut transcriptome_main)),
                    )?;
                    let mut process = process;
                    let log_main = process.log_main.clone();
                    if p.out_sam_bool {
                        for map_chunk in &mut process.map_chunks {
                            let sam = std::mem::take(&mut map_chunk.direct_sam_output);
                            p.out_sam_contents.push_str(&String::from_utf8_lossy(&sam));
                        }
                    }
                    for map_chunk in &mut process.map_chunks {
                        collected_signal_records.append(&mut map_chunk.signal_records);
                    }
                    result.process_chunks.push(process);
                    Ok(log_main)
                },
            )?);
    }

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
        "{} ..... finished mapping\nRAM after mapping:\n{}\n",
        timefunctions_l14_timemonthdaytime(raw_time_finish_map),
        systemfunctions_l6_linuxprocmemory()
    ));

    genome_l33_genome_freememory(&mut genome_main);

    if p.run_restart_type != 1 && p.out_sj {
        let sj = outputsj_l20_outputsj(&ra_chunks, &mut p, &genome_main)?;
        result.log_main.push_str(&sj.log_main);
        if output.files {
            // written now, like upstream (it exists even if BAM sorting fails)
            let path = format!("{}SJ.out.tab", p.out_file_name_prefix);
            let mut out = crate::in_out_streams::OutStream::create_file(&path)?;
            out.write_all(sj.sj_out_tab.as_bytes())?;
            out.flush()?;
        }
        result.output_sj = Some(sj);
    }

    // C++ ParametersSolo is a single shared object: state discovered while mapping (complex-barcode
    // UMI length, --soloCBtype String barcode map) lives in solo-owned shared structures; publish it
    // into the global parameters before post-mapping solo processing.
    parameterssolo_sync_shared_state(&mut p.p_solo);
    let mut solo_main = solo_l5_solo_solo(&p, &transcriptome_main);
    if solo_main.p_solo.solo_type != SOLO_TYPE_NONE {
        let current_dir = std::env::current_dir()
            .map(|dir| dir.to_string_lossy().into_owned())
            .unwrap_or_else(|_| ".".to_string());
        let time_counting_start = timefunctions_l4_timemonthdaytime();
        let time_now = timefunctions_l4_timemonthdaytime();
        let linux_proc_memory = systemfunctions_l6_linuxprocmemory();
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
            &time_now,
            &time_now,
            &time_now,
            &time_now,
            &time_now,
            &time_now,
            &linux_proc_memory,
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
                let time_quant = timefunctions_l4_timemonthdaytime();
                let quant = solofeature_quanttranscript_l12_solofeature_quanttranscript(
                    solo_feature,
                    quant_p_solo,
                    &transcriptome_main,
                    quant_p.run_thread_n,
                    &quant_cluster_contents,
                    &time_quant,
                    &time_quant,
                    &time_quant,
                );
                Ok(quant.log_main)
            },
        )?;
        result.log_stdout.push_str(&solo_process.log_stdout);
        result.log_main.push_str(&solo_process.log_main);
        result.solo_process_and_output = Some(solo_process);
    }

    if p.quant_ge_count_yes && map_chunks_injected {
        let mut summed_transcriptome = None;
        if !ra_chunks.is_empty() {
            let (first_chunk, rest_chunks) = ra_chunks.split_at_mut(1);
            if let Some(first_chunk_tr) = first_chunk[0].chunk_tr.as_mut() {
                for chunk in rest_chunks
                    .iter()
                    .take(p.run_thread_n.max(0).saturating_sub(1) as usize)
                {
                    if let Some(chunk_tr) = &chunk.chunk_tr {
                        quantifications_l25_quantifications_addquants(
                            &mut first_chunk_tr.quants,
                            &chunk_tr.quants,
                        );
                    }
                }
                summed_transcriptome = Some(first_chunk_tr.clone());
            }
        }
        if let Some(first_chunk_tr) = summed_transcriptome {
            transcriptome_main = first_chunk_tr;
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

    if p.run_thread_n > 1 && p.out_sam_order == "PairedKeepInputOrder" {
        let mut chunk_cat = Vec::new();
        let mut i_c = 0_u32;
        readalignchunk_l151_readalignchunk_chunkfilescat(
            &mut chunk_cat,
            &format!("{}/Aligned.out.sam.chunk", p.out_file_tmp),
            &mut i_c,
        )
        .map_err(|err| err.to_string())?;
        if !out_sinks.write_sam(&chunk_cat)? {
            p.out_sam_contents
                .push_str(&String::from_utf8_lossy(&chunk_cat));
        }
    }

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
            let mut writer = crate::in_out_streams::BgzfWriter::new(stream, p.out_bam_compression);
            let sort = crate::bam_sort_by_coordinate::bamsortbycoordinate_to_sink(
                &mut p,
                &ra_chunks,
                &genome_main,
                bin_source,
                &mut writer,
            )?;
            writer.finish()?;
            sort
        }
        None => {
            let mut output_bam = Vec::new();
            let mut sort = crate::bam_sort_by_coordinate::bamsortbycoordinate_to_sink(
                &mut p,
                &ra_chunks,
                &genome_main,
                bin_source,
                &mut output_bam,
            )?;
            sort.output_bam = output_bam;
            sort
        }
    };
    drop(chunk_bam_bin_files);
    // bamSortByCoordinate.cpp:10-11,26,32: sorting log lines (stdout gets the
    // "started sorting BAM" line)
    let sort_log = std::mem::take(&mut p.bam_sorting_log);
    for line in sort_log.lines() {
        if line.ends_with(" ..... started sorting BAM") {
            result.log_stdout.push_str(line);
            result.log_stdout.push('\n');
        }
    }
    result.log_main.push_str(&sort_log);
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
        let signal = signalfrombam_l5_signalfrombam(
            &format!("{}Signal", p.out_file_name_prefix),
            &p,
            &genome_main.chr_name_all,
            &genome_main.chr_length_all,
            if signal_records.is_empty() {
                &collected_signal_records
            } else {
                signal_records
            },
        )?;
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

    if let Some(progress) = stats_l73_stats_progressreport(&mut stats_all, raw_time_finish_map + 60)
    {
        result.log_progress.push_str(&progress);
    }
    result.log_progress.push_str("ALL DONE!\n");
    result.log_final_out = stats_l99_stats_reportfinal(&mut stats_all, raw_time_finish_map);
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
    Ok(result)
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
    let Ok(contents) = std::fs::read_to_string(&path) else {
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

/// Header lines (except @HD/@SQ) of the input SAM read files
/// (Parameters_readSAMheader.cpp).
fn star_read_input_sam_header(
    p: &crate::parameters_chimeric::Parameters,
) -> Result<String, String> {
    let mut extra = String::new();
    let Some(files) = p.read_files_names.first() else {
        return Ok(extra);
    };
    let mut add_header = |text: &str| {
        for line in text.lines() {
            if !line.starts_with('@') {
                break;
            }
            if line.get(1..3) != Some("HD") && line.get(1..3) != Some("SQ") {
                extra.push_str(line);
                extra.push('\n');
            }
        }
    };
    let plain = p.read_files_command_string.is_empty()
        || (p.read_files_command.first().map(String::as_str) == Some("-"));
    if plain {
        // C++ reads the header of the first input stream only
        if let Some(file_name) = files.first() {
            let mut reader = crate::io_utils::open_bufread_auto_gzip(file_name).map_err(|_| {
                format!(
                    "EXITING because of fatal input ERROR: could not open readFilesIn={}\n",
                    file_name
                )
            })?;
            let mut header = String::new();
            loop {
                let buf = std::io::BufRead::fill_buf(&mut reader).map_err(|e| e.to_string())?;
                if buf.first() != Some(&b'@') {
                    break;
                }
                let mut line = Vec::new();
                std::io::BufRead::read_until(&mut reader, b'\n', &mut line)
                    .map_err(|e| e.to_string())?;
                header.push_str(&String::from_utf8_lossy(&line));
            }
            add_header(&header);
        }
    } else {
        for file_name in files {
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
            add_header(&String::from_utf8_lossy(&output.stdout));
        }
    }
    Ok(extra)
}
