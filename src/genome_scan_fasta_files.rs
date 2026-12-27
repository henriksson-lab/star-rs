#![allow(non_snake_case)]
#![allow(non_camel_case_types)]
#![allow(unused_imports)]

use crate::*;

#[doc = "Original `genomeScanFastaFiles` at STAR/source/genomeScanFastaFiles.cpp:5. Args: P: Parameters, G: char, flagRun: bool, mapGen: Genome"]
pub fn genomescanfastafiles_l5_genomescanfastafiles(
    p: &crate::parameters_chimeric::Parameters,
    g: &mut [u8],
    flag_run: bool,
    map_gen: &mut crate::genome::Genome,
) -> Result<u64, String> {
    genome_scan_fasta_files_logged(p, g, flag_run, map_gen, &mut String::new())
}

/// `genomeScanFastaFiles` with its Log.out lines (chromosome list and
/// "Chromosome sequence lengths").
pub fn genome_scan_fasta_files_logged(
    _p: &crate::parameters_chimeric::Parameters,
    g: &mut [u8],
    flag_run: bool,
    map_gen: &mut crate::genome::Genome,
    log_main: &mut String,
) -> Result<u64, String> {
    let mut n: u64 = 0;
    if !flag_run && !map_gen.chr_length.is_empty() {
        map_gen.chr_start.pop();
        n = map_gen.chr_start.last().copied().unwrap_or(0)
            + map_gen.chr_length.last().copied().unwrap_or(0);
        map_gen.chr_length.pop();
    }

    for fasta_file in map_gen.p_ge.g_fasta_files.clone() {
        // Bytes, not UTF-8: C++ accepts arbitrary bytes. Streamed line by
        // line (a3-4): the file is not held in memory.
        use std::io::BufRead as _;
        let file = std::fs::File::open(&fasta_file).map_err(|_| {
            format!(
                "EXITING because of INPUT ERROR: could not open genomeFastaFile: {}\n",
                fasta_file
            )
        })?;
        let read_err = || {
            format!(
                "EXITING because of INPUT ERROR: could not read from genomeFastaFile: {}\n",
                fasta_file
            )
        };
        let mut reader = std::io::BufReader::with_capacity(1 << 20, file);
        let first = *reader
            .fill_buf()
            .map_err(|_| read_err())?
            .first()
            .ok_or_else(read_err)?;
        if first != b'>' {
            return Err(format!(
                "EXITING because of INPUT ERROR: the file format of the genomeFastaFile: {} is not fasta: the first character is '{}' ({}), not '>'.\n Solution: check formatting of the fasta file. Make sure the file is uncompressed (unzipped).\n",
                fasta_file, first as char, first as i8
            ));
        }

        // C++ getline: split on '\n' only (a trailing '\r' is a control char).
        let mut line_buf: Vec<u8> = Vec::new();
        loop {
            line_buf.clear();
            if reader.read_until(b'\n', &mut line_buf).map_err(|_| read_err())? == 0 {
                break;
            }
            if line_buf.last() == Some(&b'\n') {
                line_buf.pop();
            }
            let line: &[u8] = &line_buf;
            if line.first() == Some(&b'>') {
                if !flag_run {
                    // istringstream: ignore '>', then `>> chrName1` (whitespace-delimited).
                    let chr_name = String::from_utf8_lossy(&line[1..])
                        .split(|c: char| c.is_ascii_whitespace() || c == '\u{0b}' || c == '\u{0c}')
                        .find(|t| !t.is_empty())
                        .unwrap_or("")
                        .to_string();
                    map_gen.chr_name.push(chr_name);
                }

                if !flag_run && !map_gen.chr_start.is_empty() {
                    let last_start = *map_gen.chr_start.last().unwrap();
                    map_gen.chr_length.push(n - last_start);
                }

                if n > 0 {
                    n = ((n + 1) / map_gen.genome_chr_bin_nbases + 1)
                        * map_gen.genome_chr_bin_nbases;
                }

                if !flag_run {
                    map_gen.chr_start.push(n);
                    log_main.push_str(&format!(
                        "{} : chr # {}  \"{}\" chrStart: {}\n",
                        fasta_file,
                        map_gen.chr_start.len() - 1,
                        map_gen.chr_name.last().map(String::as_str).unwrap_or(""),
                        n
                    ));
                }
            } else if flag_run {
                let Some(dst) = g.get_mut(n as usize..) else {
                    return Err(format!(
                        "EXITING because of INPUT ERROR: genomeFastaFile {} changed while it was being read\n",
                        fasta_file
                    ));
                };
                let wrote = sequencefuns_l170_convertnucleotidestonumbersremovecontrols(
                    line,
                    dst,
                    line.len() as u64,
                );
                n += wrote;
            } else {
                // C++ `int(char)>=32` with signed char: bytes >= 0x80 are skipped.
                for &b in line {
                    if (32..128).contains(&b) {
                        n += 1;
                    }
                }
            }
        }
    }

    if !flag_run {
        let last_start = *map_gen.chr_start.last().unwrap_or(&0);
        map_gen.chr_length.push(n - last_start);
    }

    n = ((n + 1) / map_gen.genome_chr_bin_nbases + 1) * map_gen.genome_chr_bin_nbases;

    if !flag_run {
        map_gen.n_chr_real = map_gen.chr_start.len() as u32;
        map_gen.chr_start.push(n);
        log_main.push_str("Chromosome sequence lengths: \n");
        for ii in 0..map_gen.n_chr_real as usize {
            map_gen
                .chr_name_index
                .insert(map_gen.chr_name[ii].clone(), ii as u64);
            log_main.push_str(&format!(
                "{}\t{}\n",
                map_gen.chr_name.get(ii).map(String::as_str).unwrap_or(""),
                map_gen.chr_length.get(ii).copied().unwrap_or(0)
            ));
        }
    }

    if !flag_run {
        crate::genome::check_lossy_chr_name_collisions(&map_gen.chr_name).map_err(|e| {
            crate::error_warning::fatal_error(crate::error_warning::EXIT_CODE_INPUT_FILES, e)
        })?;
    }
    Ok(n)
}
