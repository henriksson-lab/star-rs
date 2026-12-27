#![allow(non_snake_case)]
#![allow(non_camel_case_types)]
#![allow(unused_imports)]

use crate::*;

#[doc = "Original `funCompareSuffixes` at STAR/source/Genome_genomeGenerate.cpp:29. Args: a: void, b: void"]
pub fn genome_genomegenerate_l29_funcomparesuffixes(
    a: u64,
    b: u64,
    global_g: &[u8],
    global_l: u64,
) -> i32 {
    let mut jj = 0u64;
    while jj < global_l {
        let start_a = (a - 7 - jj * 8) as usize;
        let start_b = (b - 7 - jj * 8) as usize;
        let va = u64::from_ne_bytes(global_g[start_a..start_a + 8].try_into().unwrap());
        let vb = u64::from_ne_bytes(global_g[start_b..start_b + 8].try_into().unwrap());
        let has5_va = ((va ^ 0x0505_0505_0505_0505u64).wrapping_sub(0x0101_0101_0101_0101u64)
            & !(va ^ 0x0505_0505_0505_0505u64)
            & 0x8080_8080_8080_8080u64)
            != 0;
        let has5_vb = ((vb ^ 0x0505_0505_0505_0505u64).wrapping_sub(0x0101_0101_0101_0101u64)
            & !(vb ^ 0x0505_0505_0505_0505u64)
            & 0x8080_8080_8080_8080u64)
            != 0;

        if has5_va && has5_vb {
            let va1 = va.to_ne_bytes();
            let vb1 = vb.to_ne_bytes();
            for ii in (0..8).rev() {
                if va1[ii] > vb1[ii] {
                    return 1;
                } else if va1[ii] < vb1[ii] {
                    return -1;
                } else if va1[ii] == 5 {
                    if a > b {
                        return -1;
                    } else {
                        return 1;
                    }
                }
            }
        } else if va > vb {
            return 1;
        } else if va < vb {
            return -1;
        }
        jj += 1;
    }

    if a > b { -1 } else { 1 }
}

#[doc = "Original `funG2strLocus` at STAR/source/Genome_genomeGenerate.cpp:91. Args: SAstr: uint, N: uint, GstrandBit: char, GstrandMask: uint"]
pub fn genome_genomegenerate_l91_fung2strlocus(
    mut sastr: u32,
    n: u32,
    gstrand_bit: u8,
    gstrand_mask: u32,
) -> u32 {
    let strand_g = (sastr >> gstrand_bit) == 0;
    sastr &= gstrand_mask;
    if !strand_g {
        sastr += n;
    }
    sastr
}

pub fn compare_suffix_positions_star_wordwise(
    g: &[u8],
    a: usize,
    b: usize,
    global_l: usize,
) -> std::cmp::Ordering {
    if a == b {
        return std::cmp::Ordering::Equal;
    }

    for jj in 0..global_l {
        let offset = jj * std::mem::size_of::<u64>();
        let Some(start_a) = a.checked_sub(7 + offset) else {
            return compare_suffix_positions_star_bytewise(g, a, b, offset);
        };
        let Some(start_b) = b.checked_sub(7 + offset) else {
            return compare_suffix_positions_star_bytewise(g, a, b, offset);
        };
        if start_a + 8 > g.len() || start_b + 8 > g.len() {
            return compare_suffix_positions_star_bytewise(g, a, b, offset);
        }

        // STAR casts `(globalG - 7) + suffix_index - 8*jj` to an
        // unsigned-long-long pointer. Suffix positions are byte offsets, so
        // unaligned reads are expected.
        let va = u64::from_ne_bytes(g[start_a..start_a + 8].try_into().unwrap_or([0; 8]));
        let vb = u64::from_ne_bytes(g[start_b..start_b + 8].try_into().unwrap_or([0; 8]));
        if has_genome_spacing_byte(va) && has_genome_spacing_byte(vb) {
            let va_bytes = va.to_ne_bytes();
            let vb_bytes = vb.to_ne_bytes();
            for ii in (0..8).rev() {
                if va_bytes[ii] != vb_bytes[ii] {
                    return va_bytes[ii].cmp(&vb_bytes[ii]);
                }
                if va_bytes[ii] == GENOME_SPACING_CHAR {
                    return b.cmp(&a);
                }
            }
        } else if va != vb {
            return va.cmp(&vb);
        }
    }

    b.cmp(&a)
}

pub fn compare_suffix_positions_star_bytewise(
    g: &[u8],
    a: usize,
    b: usize,
    start_offset: usize,
) -> std::cmp::Ordering {
    let mut offset = start_offset;
    loop {
        let ba = if let Some(pos) = a.checked_sub(offset) {
            if pos < g.len() {
                g[pos]
            } else {
                GENOME_SPACING_CHAR
            }
        } else {
            GENOME_SPACING_CHAR
        };
        let bb = if let Some(pos) = b.checked_sub(offset) {
            if pos < g.len() {
                g[pos]
            } else {
                GENOME_SPACING_CHAR
            }
        } else {
            GENOME_SPACING_CHAR
        };
        if ba != bb {
            return ba.cmp(&bb);
        }
        if ba == GENOME_SPACING_CHAR {
            return b.cmp(&a);
        }
        offset += 1;
    }
}

pub fn has_genome_spacing_byte(v: u64) -> bool {
    let x = v ^ 0x0505_0505_0505_0505u64;
    ((x.wrapping_sub(0x0101_0101_0101_0101u64)) & !x & 0x8080_8080_8080_8080u64) != 0
}

#[doc = "Original `Genome::genomeGenerate` at STAR/source/Genome_genomeGenerate.cpp:98. Args: "]
pub fn genome_genomegenerate_l98_genome_genomegenerate(
    genome: &mut crate::genome::Genome,
    p: &mut crate::parameters_chimeric::Parameters,
    gtf_contents: Option<&str>,
) -> Result<crate::parameters_chimeric::GenomeGenerateResult, String> {
    let mut result = crate::parameters_chimeric::GenomeGenerateResult::default();
    genome_genomegenerate_into(genome, p, gtf_contents, &mut result)?;
    Ok(result)
}

/// Genome::genomeGenerate filling `result` as it goes: on error, `result`
/// keeps the Log.out / stdout lines written so far (C++ streams them before
/// exitWithError). With `gtf_contents` None the GTF file is streamed from
/// --sjdbGTFfile when it is read (GTF.cpp, after the FASTA scan).
pub fn genome_genomegenerate_into(
    genome: &mut crate::genome::Genome,
    p: &mut crate::parameters_chimeric::Parameters,
    gtf_contents: Option<&str>,
    result: &mut crate::parameters_chimeric::GenomeGenerateResult,
) -> Result<(), String> {
    use std::io::Write;

    result.log_main.push_str(&streamfuns_l10_createdirectory(
        &genome.p_ge.g_dir,
        p.run_dir_perm,
        "--genomeDir",
    )?);
    // createDirectory made the directory; an existing file there fails later
    // at the first output file, like upstream (a6-5)
    // Genome_genomeGenerate.cpp:103-111: move Log.out into the genome directory
    if !p.out_log_file_name.is_empty() {
        let log_file_name = format!("{}Log.out", genome.p_ge.g_dir);
        if std::fs::rename(&p.out_log_file_name, &log_file_name).is_err() {
            result.log_main.push_str(&crate::error_warning::warning_message_stderr(&format!(
                "Could not move Log.out file from {} into {}. Will keep {}\n",
                p.out_log_file_name, log_file_name, p.out_log_file_name
            )));
        } else {
            p.out_log_file_name = log_file_name;
        }
    }

    if genome.sjdb_overhang == 0
        && (genome
            .p_ge
            .sjdb_file_chr_start_end
            .first()
            .map(|s| s.as_str())
            != Some("-")
            || genome.p_ge.sjdb_gtf_file != "-")
    {
        return Err("EXITING because of FATAL INPUT PARAMETER ERROR: for generating genome with annotations (--sjdbFileChrStartEnd or --sjdbGTFfile options)\nyou need to specify >0 --sjdbOverhang\nSOLUTION: re-run genome generation specifying non-zero --sjdbOverhang, which ideally should be equal to OneMateLength-1, or could be chosen generically as ~100\n".to_string());
    }
    if genome
        .p_ge
        .sjdb_file_chr_start_end
        .first()
        .map(|s| s.as_str())
        == Some("-")
        && genome.p_ge.sjdb_gtf_file == "-"
    {
        if genome.p_ge.sjdb_overhang_input_level > 0 && genome.sjdb_overhang > 0 {
            return Err("EXITING because of FATAL INPUT PARAMETER ERROR: when generating genome without annotations (--sjdbFileChrStartEnd or --sjdbGTFfile options)\ndo not specify >0 --sjdbOverhang\nSOLUTION: re-run genome generation without --sjdbOverhang option\n".to_string());
        }
        // Genome_genomeGenerate.cpp:128 resets only sjdbOverhang: sjdbLength
        // keeps the default overhang's 201 for the GstrandBit estimate ("in
        // case it will be requested at the mapping stage", a6-3)
        genome.sjdb_overhang = 0;
    }

    if p.p_ge.g_type_string != "Full" {
        // GTF::superTranscript builds the (super)transcript sequences of
        // minus-strand transcripts from the reverse strand before it is filled
        // (upstream writes garbage, see UPSTREAM_BUGS); mapping to a
        // SuperTranscriptome genome is not ported either (CORE-D7).
        return Err(format!(
            "EXITING because of FATAL INPUT ERROR: --genomeType {} is not supported in star-rs\nSOLUTION: use --genomeType Full\n",
            p.p_ge.g_type_string
        ));
    }

    let raw_time = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|duration| duration.as_secs() as libc::time_t)
        .unwrap_or(0);
    let start_msg = format!(
        "{} ... starting to generate Genome files\n",
        timefunctions_l14_timemonthdaytime(raw_time)
    );
    result.log_main.push_str(&start_msg);
    result.log_stdout.push_str(&start_msg);

    if genome.p_ge.g_saindex_nbases >= 32 {
        // 4^gSAindexNbases prefixes: overflows 64-bit arithmetic (and RAM).
        return Err(format!(
            "EXITING because of FATAL INPUT ERROR: --genomeSAindexNbases={} is too large\nSOLUTION: use --genomeSAindexNbases <= 18 (default 14)\n",
            genome.p_ge.g_saindex_nbases
        ));
    }
    genome.genome_chr_bin_nbases = 1_u64.checked_shl(genome.p_ge.g_chr_bin_nbits).unwrap_or(0);
    if genome.genome_chr_bin_nbases == 0 {
        // C++ 1LLU<<gChrBinNbits is undefined for >=64.
        return Err(format!(
            "EXITING because of FATAL INPUT ERROR: --genomeChrBinNbits={} is too large\nSOLUTION: use --genomeChrBinNbits < 64 (default 18)\n",
            genome.p_ge.g_chr_bin_nbits
        ));
    }

    genome.chr_name.clear();
    genome.chr_start.clear();
    genome.chr_length.clear();
    genome.chr_name_index.clear();
    let n_genome_scan = crate::genome_scan_fasta_files::genome_scan_fasta_files_logged(
        p,
        &mut [],
        false,
        genome,
        &mut result.log_main,
    )?;
    let raw_time_alloc = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|duration| duration.as_secs() as libc::time_t)
        .unwrap_or(0);
    let (_n_g1_alloc, mut g_alloc, _g_offset): (u64, Vec<u8>, usize) =
        genome_l219_genome_genomesequenceallocate(n_genome_scan, p, raw_time_alloc)
            .map_err(|e| {
                // keep only the message: the caller adds the exitWithError framing
                let body = e.stream_out2.trim_start_matches('\n').trim_end_matches('\n');
                let message = match body.rfind('\n') {
                    Some(pos) => &body[..pos + 1],
                    None => body,
                };
                crate::error_warning::fatal_error(e.error_int, message.trim_end_matches('\n').to_string() + "\n")
            })?;
    genomescanfastafiles_l5_genomescanfastafiles(p, g_alloc.as_mut_slice(), true, genome)?;
    genome.n_genome = n_genome_scan;
    genome.g = g_alloc;

    result.n_genome_true = genome.chr_length.iter().sum();
    result.log_main.push_str(&format!(
        "Genome sequence total length = {}\n",
        result.n_genome_true
    ));
    result
        .log_main
        .push_str(&format!("Genome size with padding = {}\n", genome.n_genome));

    let mut sjdb_loci = crate::sjdb_class::SjdbClass::default();
    let genome_dir = genome.p_ge.g_dir.clone();
    let log_len_before_gtf = result.log_main.len();
    let gtf_path = genome.p_ge.sjdb_gtf_file.clone();
    let gtf_source = match gtf_contents {
        Some(contents) => crate::gtf::GtfSource::Contents(contents),
        None => crate::gtf::GtfSource::File(&gtf_path),
    };
    let gtf_loaded = crate::gtf::gtf_load(genome, p, &genome_dir, gtf_source, &mut result.log_main);
    // GTF.cpp:21: also on stdout
    let gtf_log = result.log_main[log_len_before_gtf..].to_string();
    for line in gtf_log.lines() {
        if line.ends_with(" ..... processing annotations GTF") {
            result.log_stdout.push_str(line);
            result.log_stdout.push('\n');
        }
    }
    let mut main_gtf = gtf_loaded?;

    if genome.p_ge.transform.type_ != 0 {
        // C++ Genome::transformGenome reads --genomeTransformVCF here, writes the
        // transformed genome and transformGenomeBlocks.tsv. Not ported.
        return Err(format!(
            "EXITING because of FATAL INPUT ERROR: --genomeTransformType {} is not supported in star-rs\nSOLUTION: use the default --genomeTransformType None\n",
            genome.p_ge.transform.type_string
        ));
    }
    let transform_out =
        genome_transformgenome_l33_genome_transformgenome(genome, &mut main_gtf, "");
    result.log_main.push_str(&transform_out.log_main);

    let super_out = gtf_supertranscript_l9_gtf_supertranscript(&mut main_gtf, genome, p);
    if !super_out.log_main.is_empty()
        || !super_out.transcript_sequences_fasta.is_empty()
        || !super_out.super_transcript_sequences_fasta.is_empty()
    {
        result.log_main.push_str(&super_out.log_main);
        result.super_transcriptome = Some(super_out);
    }

    genome_l209_genome_chrbinfill(genome);
    let gtf_tg_out = gtf_transcriptgenesj_l23_gtf_transcriptgenesj(
        &mut main_gtf,
        genome,
        &mut sjdb_loci,
        &genome_dir,
        &mut result.log_main,
    );
    if main_gtf.gtf_yes {
        // an existing non-directory is reported by the first ofstrOpen below
        let _ = std::fs::create_dir_all(&genome_dir);
        // C++ open order (GTF_transcriptGeneSJ.cpp:47, 55, 86, 88, 160)
        for (name, contents, error_id) in [
            (
                "exonGeTrInfo.tab",
                gtf_tg_out.exon_ge_tr_info_tab.as_str(),
                "GTF_transcriptGeneSJ.cpp:47:transcriptGeneSJ",
            ),
            (
                "geneInfo.tab",
                gtf_tg_out.gene_info_tab.as_str(),
                "GTF_transcriptGeneSJ.cpp:55:transcriptGeneSJ",
            ),
            (
                "transcriptInfo.tab",
                gtf_tg_out.transcript_info_tab.as_str(),
                "GTF_transcriptGeneSJ.cpp:86:transcriptGeneSJ",
            ),
            (
                "exonInfo.tab",
                gtf_tg_out.exon_info_tab.as_str(),
                "GTF_transcriptGeneSJ.cpp:88:transcriptGeneSJ",
            ),
            (
                "sjdbList.fromGTF.out.tab",
                gtf_tg_out.sjdb_list_from_gtf_out_tab.as_str(),
                "GTF_transcriptGeneSJ.cpp:160:transcriptGeneSJ",
            ),
        ] {
            let path = format!("{}/{}", genome_dir, name);
            write_whole_file(&path, contents.as_bytes(), error_id)?;
            result.files_written.push(path);
        }
    }
    if main_gtf.gtf_yes || !gtf_tg_out.sjdb_list_from_gtf_out_tab.is_empty() {
        result.gtf = Some(gtf_tg_out);
    }
    result
        .log_main
        .push_str(&sjdbloadfromfiles_l6_sjdbloadfromfiles(p, &mut sjdb_loci)?);

    if result.n_genome_true > 0
        && genome.p_ge.g_saindex_nbases as f64 > (result.n_genome_true as f64).log2() / 2.0 - 1.0
    {
        // Genome_genomeGenerate.cpp:166-172: warningMessage (Log.out and stderr)
        let n_genome_true_log2 = (result.n_genome_true as f64).log2();
        result.log_main.push_str(&crate::error_warning::warning_message_stderr(&format!(
            "--genomeSAindexNbases {} is too large for the genome size={}, which may cause seg-fault at the mapping step. Re-run genome generation with recommended --genomeSAindexNbases {}",
            genome.p_ge.g_saindex_nbases,
            result.n_genome_true,
            (n_genome_true_log2 / 2.0 - 1.0) as i32
        )));
    }

    genome_genomegenerate_l417_genome_writechrinfo(genome, &genome.p_ge.g_dir)?;
    result.files_written.extend(
        [
            "chrName.txt",
            "chrStart.txt",
            "chrLength.txt",
            "chrNameLength.txt",
        ]
        .iter()
        .map(|name| format!("{}/{}", genome.p_ge.g_dir, name)),
    );

    let n_genome = genome.n_genome as usize;
    if genome.g.len() < 2 * n_genome {
        genome.g.resize(2 * n_genome, GENOME_SPACING_CHAR);
    }
    for ii in 0..n_genome {
        genome.g[2 * n_genome - 1 - ii] = if genome.g[ii] < 4 {
            3 - genome.g[ii]
        } else {
            genome.g[ii]
        };
    }

    let sparse_d = std::cmp::max(1, genome.p_ge.g_sasparse_d) as usize;
    let g_len = 2 * n_genome;
    for ii in 0..n_genome {
        genome.g.swap(ii, g_len - 1 - ii);
    }
    // STAR's funCompareSuffixes packs the 4-byte prefix as nibbles:
    // p1 = (G[ii]<<12) + (G[ii-1]<<8) + (G[ii-2]<<4) + G[ii-3].
    // Base-5 packing (an earlier translation bug) made chunk order disagree
    // with the suffix comparator, which then trips the monotonicity check in
    // genomeSAindexChunk.
    let sa_prefix = |ii: usize| -> usize {
        let mut prefix = 0usize;
        for offset in 0..4 {
            let b = ii
                .checked_sub(offset)
                .and_then(|pos| genome.g.get(pos))
                .copied()
                .unwrap_or(GENOME_SPACING_CHAR);
            prefix = (prefix << 4) | (b as usize & 0xF);
        }
        prefix
    };
    let ind_pref_n = 1usize << 16;
    let mut ind_pref_count = vec![0usize; ind_pref_n];
    let mut n_sa_usize = 0usize;
    for ii in (0..g_len).step_by(sparse_d) {
        if genome.g[ii] < 4 {
            ind_pref_count[sa_prefix(ii)] += 1;
            n_sa_usize += 1;
        }
    }
    genome.n_sa = n_sa_usize as u64;
    if genome.n_sa == 0 {
        // C++ goes on with nSA=0 and aborts in SA.defineBits (bad_alloc).
        return Err("EXITING because of FATAL INPUT ERROR: the genome sequence contains no A/C/G/T bases, the suffix array would be empty\nSOLUTION: check the --genomeFastaFiles\n".to_string());
    }

    let total_with_sj =
        genome.n_genome + p.limit_sjdb_insert_nsj as u64 * genome.sjdb_length as u64;
    let mut gstrand_bit = if total_with_sj > 0 {
        (total_with_sj as f64).log2().floor() as u32 + 1
    } else {
        1
    };
    if gstrand_bit < 32 {
        gstrand_bit = 32;
    }
    genome.gstrand_bit = gstrand_bit;
    genome.gstrand_mask = if genome.gstrand_bit >= 64 {
        u64::MAX
    } else {
        !(1_u64 << genome.gstrand_bit)
    };
    result.log_main.push_str(&format!(
        "Estimated genome size with padding and SJs: total=genome+SJ={} = {} + {}\n",
        total_with_sj,
        genome.n_genome,
        p.limit_sjdb_insert_nsj as u64 * genome.sjdb_length as u64
    ));
    result
        .log_main
        .push_str(&format!("GstrandBit={}\n", genome.gstrand_bit));

    packedarray_l8_packedarray_definebits(
        &mut genome.sa_packed,
        genome.gstrand_bit as u64 + 1,
        genome.n_sa as u64,
    );
    let sa_pass1_len = if p.sjdb_insert_yes {
        genome.n_sa
            + 2 * genome.sjdb_length as u64
                * std::cmp::min(sjdb_loci.chr.len() as u64, p.limit_sjdb_insert_nsj as u64)
    } else {
        genome.n_sa
    };
    packedarray_l8_packedarray_definebits(
        &mut genome.sa_insert,
        genome.gstrand_bit as u64 + 1,
        sa_pass1_len,
    );
    result
        .log_main
        .push_str(&format!("Number of SA indices: {}\n", genome.n_sa));

    let raw_time_sort = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|duration| duration.as_secs() as libc::time_t)
        .unwrap_or(0);
    let sort_msg = format!(
        "{} ... starting to sort Suffix Array. This may take a long time...\n",
        timefunctions_l14_timemonthdaytime(raw_time_sort)
    );
    result.log_main.push_str(&sort_msg);
    result.log_stdout.push_str(&sort_msg);

    let sa_chunk_size_from_ram = p
        .limit_genome_generate_ram
        .saturating_sub(genome.g.len() as u64)
        / 8
        / std::cmp::max(1, p.run_thread_n as u64);
    let mut sa_chunk_size = (sa_chunk_size_from_ram * 6 / 10) as usize;
    if p.run_thread_n > 1 && genome.n_sa > 0 {
        sa_chunk_size = std::cmp::min(
            sa_chunk_size,
            genome.n_sa as usize / (p.run_thread_n as usize - 1),
        );
    }
    if sa_chunk_size == 0 {
        sa_chunk_size = std::cmp::max(1, genome.n_sa as usize);
    }

    let mut ind_pref_start = Vec::<usize>::new();
    let mut ind_pref_chunk_count = Vec::<usize>::new();
    ind_pref_start.push(0);
    let mut chunk_size1 = ind_pref_count[0];
    for (ii, count) in ind_pref_count.iter().enumerate().skip(1) {
        chunk_size1 += *count;
        if chunk_size1 > sa_chunk_size {
            ind_pref_start.push(ii);
            ind_pref_chunk_count.push(chunk_size1 - *count);
            chunk_size1 = *count;
        }
    }
    ind_pref_start.push(ind_pref_n);
    ind_pref_chunk_count.push(chunk_size1);
    let sa_chunk_n = ind_pref_chunk_count.len();
    result.log_main.push_str(&format!(
        "Number of chunks: {};   chunks size limit: {} bytes\n",
        sa_chunk_n,
        sa_chunk_size * 8
    ));

    let raw_time_chunks = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|duration| duration.as_secs() as libc::time_t)
        .unwrap_or(0);
    let chunks_msg = format!(
        "{} ... sorting Suffix Array chunks and saving them to disk...\n",
        timefunctions_l14_timemonthdaytime(raw_time_chunks)
    );
    result.log_main.push_str(&chunks_msg);
    result.log_stdout.push_str(&chunks_msg);

    // C++: globalL = pGe.gSuffixLengthMax/sizeof(uint); the default -1 (uint
    // max) means unlimited, i.e. compare up to the end of the genome.
    let global_l = if genome.p_ge.g_suffix_length_max == u32::MAX {
        g_len / std::mem::size_of::<u64>() + 2
    } else {
        genome.p_ge.g_suffix_length_max as usize / std::mem::size_of::<u64>()
    };

    // Parallelize SA chunk collection + sort + write. Each chunk is
    // independent: it reads the genome immutably and writes to its own
    // SA_<i_chunk> file. STAR's C++ uses OpenMP across chunks for the same
    // reason. We honor --runThreadN by building a scoped Rayon pool.
    let g_bytes: &[u8] = &genome.g;
    let n_genome_val = genome.n_genome;
    let g_dir = genome.p_ge.g_dir.clone();
    let ind_pref_start_ref = &ind_pref_start;
    let ind_pref_chunk_count_ref = &ind_pref_chunk_count;
    let n_threads = std::cmp::max(1, p.run_thread_n as usize);

    let sort_one_chunk = |i_chunk: usize| -> Result<String, String> {
        let pref_start = ind_pref_start_ref[i_chunk];
        let pref_end = ind_pref_start_ref[i_chunk + 1];
        let mut sa_chunk = Vec::<u64>::with_capacity(ind_pref_chunk_count_ref[i_chunk]);
        for ii in (0..g_len).step_by(sparse_d) {
            if g_bytes[ii] < 4 {
                let mut prefix = 0usize;
                for offset in 0..4 {
                    let b = ii
                        .checked_sub(offset)
                        .and_then(|pos| g_bytes.get(pos))
                        .copied()
                        .unwrap_or(GENOME_SPACING_CHAR);
                    prefix = (prefix << 4) | (b as usize & 0xF);
                }
                if prefix >= pref_start && prefix < pref_end {
                    sa_chunk.push(ii as u64);
                }
            }
        }
        if sa_chunk.len() != ind_pref_chunk_count_ref[i_chunk] {
            return Err(format!(
                "EXITING because of FATAL problem while generating the suffix array\nChunk {i_chunk} contains {} indices, expected {}\n",
                sa_chunk.len(),
                ind_pref_chunk_count_ref[i_chunk]
            ));
        }
        // in place like qsort (Genome_genomeGenerate.cpp:279; the *6/10 chunk
        // headroom assumes no scratch buffer). Keys are distinct positions and
        // the comparison is Equal only for a == b, so the order is the same as
        // with a stable sort (a3-3).
        sa_chunk.sort_unstable_by(|a, b| {
            compare_suffix_positions_star_wordwise(g_bytes, *a as usize, *b as usize, global_l)
        });
        let chunk_file_name = format!("{}/SA_{}", g_dir, i_chunk);
        let mut chunk_file = streamfuns_l91_ofstropen(&chunk_file_name, "ERROR_OUT")?;
        // fstreamWriteBig log line for the whole chunk (written in pieces here)
        let chunk_log = format!(
            "Writing {} bytes into {} ; empty space on disk = {} bytes ... done\n",
            sa_chunk.len() * std::mem::size_of::<u64>(),
            chunk_file_name,
            disk_free_bytes(&chunk_file_name)
        );
        let mut chunk_bytes = Vec::<u8>::with_capacity(
            std::cmp::min(sa_chunk.len(), 1 << 20) * std::mem::size_of::<u64>(),
        );
        for sa_pos in sa_chunk {
            let sa_in = 2 * n_genome_val - 1 - sa_pos;
            chunk_bytes.extend_from_slice(&sa_in.to_ne_bytes());
            if chunk_bytes.len() >= (1 << 20) * std::mem::size_of::<u64>() {
                streamfuns_l51_fstreamwritebig(
                    &mut chunk_file,
                    &chunk_bytes,
                    chunk_bytes.len() as u64,
                )
                .map_err(|e| e.to_string())?;
                chunk_bytes.clear();
            }
        }
        if !chunk_bytes.is_empty() {
            streamfuns_l51_fstreamwritebig(&mut chunk_file, &chunk_bytes, chunk_bytes.len() as u64)
                .map_err(|e| e.to_string())?;
        }
        Ok(chunk_log)
    };

    let chunk_logs: Vec<String> = if n_threads <= 1 || sa_chunk_n <= 1 {
        (0..sa_chunk_n)
            .map(sort_one_chunk)
            .collect::<Result<Vec<_>, String>>()?
    } else {
        use rayon::iter::IntoParallelIterator;
        use rayon::iter::ParallelIterator;
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(n_threads)
            .build()
            .map_err(|e| e.to_string())?;
        pool.install(|| {
            (0..sa_chunk_n)
                .into_par_iter()
                .map(sort_one_chunk)
                .collect::<Result<Vec<_>, String>>()
        })?
    };
    for chunk_log in chunk_logs {
        result.log_main.push_str(&chunk_log);
    }

    let raw_time_pack = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|duration| duration.as_secs() as libc::time_t)
        .unwrap_or(0);
    let pack_msg = format!(
        "{} ... loading chunks from disk, packing SA...\n",
        timefunctions_l14_timemonthdaytime(raw_time_pack)
    );
    result.log_main.push_str(&pack_msg);
    result.log_stdout.push_str(&pack_msg);

    // Genome_genomeGenerate.cpp:297-298: SApass1 is allocated with room for
    // the junction insertion; the SA is packed into it. Here the SA Vec gets
    // the SApass1 capacity, so sjdbBuildIndex merges in place (a3-1).
    let sa_capacity = std::cmp::max(genome.sa_insert.length_byte, genome.sa_packed.length_byte) as usize;
    let mut sa_bytes = Vec::new();
    sa_bytes.try_reserve_exact(sa_capacity).map_err(|_| {
        crate::error_warning::fatal_error(
            crate::error_warning::EXIT_CODE_MEMORY_ALLOCATION,
            format!(
                "EXITING because of FATAL ERROR: could not allocate {} bytes for the suffix array\nSOLUTION: check that enough RAM is available\n",
                sa_capacity
            ),
        )
    })?;
    sa_bytes.resize(genome.sa_packed.length_byte as usize, 0);
    genome.sa_packed.char_array = sa_bytes;
    genome.sa_packed.array_allocated = true;
    let n2bit = 1_u64 << genome.gstrand_bit;
    genome.sa.clear();
    let mut packed_ind = 0u64;
    let mut read_buffer = vec![0u8; (1 << 20) * std::mem::size_of::<u64>()];
    for i_chunk in 0..sa_chunk_n {
        let chunk_file_name = format!("{}/SA_{}", genome.p_ge.g_dir, i_chunk);
        let mut chunk_file = std::fs::File::open(&chunk_file_name).map_err(|e| e.to_string())?;
        let mut leftover = 0usize;
        loop {
            let n_more = std::io::Read::read(&mut chunk_file, &mut read_buffer[leftover..])
                .map_err(|e| e.to_string())?;
            if n_more == 0 {
                if leftover != 0 {
                    return Err(format!(
                        "EXITING because of FATAL problem while generating the suffix array\nChunk {i_chunk} has a partial suffix-array record\n"
                    ));
                }
                break;
            }
            let avail = leftover + n_more;
            let usable = avail - (avail % std::mem::size_of::<u64>());
            for bytes in read_buffer[..usable].chunks_exact(std::mem::size_of::<u64>()) {
                let sa_in = u64::from_ne_bytes(bytes.try_into().unwrap());
                let packed = if sa_in < genome.n_genome {
                    sa_in
                } else {
                    (sa_in - genome.n_genome) | n2bit
                };
                packedarray_l17_packedarray_writepacked(&mut genome.sa_packed, packed_ind, packed);
                packed_ind += 1;
            }
            leftover = avail - usable;
            if leftover != 0 {
                read_buffer.copy_within(usable..avail, 0);
            }
        }
        let _ = std::fs::remove_file(&chunk_file_name);
    }
    if packed_ind != genome.n_sa as u64 {
        return Err(format!(
            "EXITING because of FATAL problem while generating the suffix array\nThe number of indices read from chunks = {packed_ind} is not equal to expected nSA={}\nSOLUTION: try to re-run suffix array generation, if it still does not work, report this problem to the author\n",
            genome.n_sa
        ));
    }
    genome.n_sa_byte = genome.sa_packed.length_byte;
    for ii in 0..n_genome {
        genome.g.swap(ii, g_len - 1 - ii);
    }

    let raw_time_done = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|duration| duration.as_secs() as libc::time_t)
        .unwrap_or(0);
    let done_msg = format!(
        "{} ... finished generating suffix array\n",
        timefunctions_l14_timemonthdaytime(raw_time_done)
    );
    result.log_main.push_str(&done_msg);
    result.log_stdout.push_str(&done_msg);

    // genomeSAindex.cpp:42-43, 98-99
    let sai_msg = format!(
        "{} ... generating Suffix Array index\n",
        timefunctions_l4_timemonthdaytime()
    );
    result.log_main.push_str(&sai_msg);
    result.log_stdout.push_str(&sai_msg);
    let _ = genomesaindex_from_packed(genome)?;
    let sai_msg = format!(
        "{} ... completed Suffix Array index\n",
        timefunctions_l4_timemonthdaytime()
    );
    result.log_main.push_str(&sai_msg);
    result.log_stdout.push_str(&sai_msg);

    genome.sjdb_n = 0;
    if p.sjdb_insert_yes {
        p.sjdb_insert_out_dir = genome.p_ge.g_dir.clone();
        p.two_pass_pass2 = false;
        let genome1 = genome_sjdb_insert_snapshot(genome);
        let sjdb_out =
            sjdbinsertjunctions_l11_sjdbinsertjunctions(p, genome, &genome1, &mut sjdb_loci)?;
        result.log_main.push_str(&sjdb_out.log_main);
        result
            .log_stdout
            .push_str(&crate::star::sjdb_insert_stdout_lines(&sjdb_out));
        result.sjdb_insert = Some(sjdb_out);
    }

    genome.p_ge.g_file_sizes.clear();
    genome.p_ge.g_file_sizes.push(genome.n_genome);
    genome.p_ge.g_file_sizes.push(genome.sa_packed.length_byte);

    let genome_parameters = format!("{}/genomeParameters.txt", genome.p_ge.g_dir);
    genomeparameterswrite_l4_genomeparameterswrite(&genome_parameters, p, "ERROR_OUT", genome)?;
    result.files_written.push(genome_parameters);

    let raw_time_write = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|duration| duration.as_secs() as libc::time_t)
        .unwrap_or(0);
    let write_msg = format!(
        "{} ... writing Genome to disk ...\n",
        timefunctions_l14_timemonthdaytime(raw_time_write)
    );
    result.log_main.push_str(&write_msg);
    result.log_stdout.push_str(&write_msg);
    genome_write_genome_sequence_logged(genome, &genome.p_ge.g_dir, &mut result.log_main)?;
    result
        .files_written
        .push(format!("{}/Genome", genome.p_ge.g_dir));

    result.log_main.push_str(&format!(
        "SA size in bytes: {}\n",
        genome.sa_packed.length_byte
    ));
    let sa_msg = format!(
        "{} ... writing Suffix Array to disk ...\n",
        timefunctions_l4_timemonthdaytime()
    );
    result.log_main.push_str(&sa_msg);
    result.log_stdout.push_str(&sa_msg);
    let sa_file = format!("{}/SA", genome.p_ge.g_dir);
    let mut sa_out = streamfuns_l91_ofstropen(&sa_file, "ERROR_OUT")?;
    fstream_write_big_logged(
        &mut sa_out,
        &genome.sa_packed.char_array[..(genome.sa_packed.length_byte as usize)
            .min(genome.sa_packed.char_array.len())],
        &sa_file,
        &mut result.log_main,
    )?;
    result.files_written.push(sa_file);

    let sai_msg = format!(
        "{} ... writing SAindex to disk\n",
        timefunctions_l4_timemonthdaytime()
    );
    result.log_main.push_str(&sai_msg);
    result.log_stdout.push_str(&sai_msg);
    let sa_index_file = format!("{}/SAindex", genome.p_ge.g_dir);
    let mut sai_out = streamfuns_l91_ofstropen(&sa_index_file, "ERROR_OUT")?;
    fstream_write_big_logged(
        &mut sai_out,
        &(genome.p_ge.g_saindex_nbases as u64).to_ne_bytes(),
        &sa_index_file,
        &mut result.log_main,
    )?;
    let mut sai_start_bytes = Vec::with_capacity((genome.p_ge.g_saindex_nbases as usize + 1) * 8);
    for value in genome
        .genome_sa_index_start
        .iter()
        .take(genome.p_ge.g_saindex_nbases as usize + 1)
    {
        sai_start_bytes.extend_from_slice(&(*value as u64).to_ne_bytes());
    }
    fstream_write_big_logged(&mut sai_out, &sai_start_bytes, &sa_index_file, &mut result.log_main)?;
    fstream_write_big_logged(
        &mut sai_out,
        &genome.sai_packed.char_array[..(genome.sai_packed.length_byte as usize)
            .min(genome.sai_packed.char_array.len())],
        &sa_index_file,
        &mut result.log_main,
    )?;
    result.files_written.push(sa_index_file);

    let raw_time_finish = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|duration| duration.as_secs() as libc::time_t)
        .unwrap_or(0);
    let finish_msg = format!(
        "{} ..... finished successfully\n",
        timefunctions_l14_timemonthdaytime(raw_time_finish)
    );
    result.log_main.push_str(&finish_msg);
    result.log_stdout.push_str(&finish_msg);
    Ok(())
}

#[doc = "Original `Genome::writeChrInfo` at STAR/source/Genome_genomeGenerate.cpp:417. Args: dirOut: string"]
pub fn genome_genomegenerate_l417_genome_writechrinfo(
    genome: &crate::genome::Genome,
    dir_out: &str,
) -> Result<(), String> {
    let mut chr_n = String::new();
    let mut chr_s = String::new();
    let mut chr_l = String::new();
    let mut chr_nl = String::new();

    for ii in 0..genome.n_chr_real as usize {
        chr_n.push_str(&genome.chr_name[ii]);
        chr_n.push('\n');
        chr_s.push_str(&format!("{}\n", genome.chr_start[ii]));
        chr_l.push_str(&format!("{}\n", genome.chr_length[ii]));
        chr_nl.push_str(&format!(
            "{}\t{}\n",
            genome.chr_name[ii], genome.chr_length[ii]
        ));
    }
    chr_s.push_str(&format!(
        "{}\n",
        genome.chr_start[genome.n_chr_real as usize]
    ));

    // ofstrOpen errors (Genome_genomeGenerate.cpp:419-422), exit 109
    for (name, contents, line) in [
        ("chrName.txt", chr_n, 419),
        ("chrStart.txt", chr_s, 420),
        ("chrLength.txt", chr_l, 421),
        ("chrNameLength.txt", chr_nl, 422),
    ] {
        write_whole_file(
            &format!("{}/{}", dir_out, name),
            contents.as_bytes(),
            &format!("Genome_genomeGenerate.cpp:{line}:writeChrInfo"),
        )?;
    }
    Ok(())
}

/// Create `path` with ofstrOpen's error (exit 109), then write `contents`.
fn write_whole_file(path: &str, contents: &[u8], error_id: &str) -> Result<(), String> {
    use std::io::Write as _;
    let mut file = crate::stream_funs::streamfuns_l91_ofstropen(path, error_id)?;
    file.write_all(contents).map_err(|err| {
        crate::error_warning::fatal_error(
            crate::error_warning::EXIT_CODE_FILE_OPEN,
            format!(
                "EXITING because of fatal OUTPUT FILE error: could not write output file {path}: {err}\nSOLUTION: check that the disk is not full and you have write permission for this file.\n"
            ),
        )
    })
}

#[doc = "Original `Genome::writeGenomeSequence` at STAR/source/Genome_genomeGenerate.cpp:433. Args: dirOut: string"]
pub fn genome_genomegenerate_l433_genome_writegenomesequence(
    genome: &crate::genome::Genome,
    dir_out: &str,
) -> Result<(), String> {
    std::fs::write(
        format!("{}/Genome", dir_out),
        &genome.g[..genome.n_genome as usize],
    )
    .map_err(|err| err.to_string())
}

/// `Genome::writeGenomeSequence` with the `fstreamWriteBig` Log.out line.
pub fn genome_write_genome_sequence_logged(
    genome: &crate::genome::Genome,
    dir_out: &str,
    log_main: &mut String,
) -> Result<(), String> {
    let file_name = format!("{}/Genome", dir_out);
    let mut out = streamfuns_l91_ofstropen(&file_name, "ERROR_OUT")?;
    fstream_write_big_logged(
        &mut out,
        &genome.g[..genome.n_genome as usize],
        &file_name,
        log_main,
    )
}

/// C++ `fstreamWriteBig` (streamFuns.cpp:51) including its Log.out line
/// "Writing N bytes into F ; empty space on disk = X bytes ... done".
pub fn fstream_write_big_logged<W: std::io::Write>(
    stream: &mut W,
    data: &[u8],
    file_name: &str,
    log_main: &mut String,
) -> Result<(), String> {
    log_main.push_str(&format!(
        "Writing {} bytes into {} ; empty space on disk = {} bytes ...",
        data.len(),
        file_name,
        disk_free_bytes(file_name)
    ));
    streamfuns_l51_fstreamwritebig(stream, data, data.len() as u64)
        .and_then(|()| stream.flush())
        .map_err(|err| {
            crate::error_warning::fatal_error(
                crate::error_warning::EXIT_CODE_FILE_WRITE,
                format!(
                    "ERROR_OUT: exiting because of *OUTPUT FILE* error: could not write the output file {}\n{}\nFile size full = {} bytes\nSolution: check that you have enough space on the disk\nEmpty space on disk = {} bytes\n",
                    file_name,
                    err,
                    data.len(),
                    disk_free_bytes(file_name)
                ),
            )
        })?;
    log_main.push_str(" done\n");
    Ok(())
}

/// statvfs f_bavail*f_bsize of the file system holding `path` (0 if unknown).
#[cfg(unix)]
pub fn disk_free_bytes(path: &str) -> u64 {
    let Ok(c_path) = std::ffi::CString::new(path) else {
        return 0;
    };
    let mut buf = std::mem::MaybeUninit::<libc::statvfs>::zeroed();
    // SAFETY: c_path is a valid NUL-terminated string and buf points to a
    // properly sized statvfs struct; it is only read if the call succeeds.
    let rc = unsafe { libc::statvfs(c_path.as_ptr(), buf.as_mut_ptr()) };
    if rc != 0 {
        return 0;
    }
    // SAFETY: statvfs returned 0, so it filled the struct.
    let buf = unsafe { buf.assume_init() };
    (buf.f_bavail as u64).wrapping_mul(buf.f_bsize as u64)
}

#[cfg(not(unix))]
pub fn disk_free_bytes(_path: &str) -> u64 {
    0
}
