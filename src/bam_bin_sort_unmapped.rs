#![allow(non_snake_case)]
#![allow(non_camel_case_types)]
#![allow(unused_imports)]

use crate::*;

/// Read one temporary-bin record (`block_size`, record, 8-byte iRead) from
/// `reader`. Ok(None) at a clean end of the stream.
fn read_bin_record(
    reader: &mut dyn std::io::BufRead,
    name: &str,
) -> Result<Option<(Vec<u8>, u32, u64)>, String> {
    let truncated =
        || format!("EXITING because of FATAL ERROR: truncated temporary bam file: {}", name);
    let malformed =
        || format!("EXITING because of FATAL ERROR: malformed temporary bam file: {}", name);
    let read_error = |err: std::io::Error| {
        format!(
            "EXITING because of FATAL ERROR: failed reading from temporary file: {}: {}",
            name, err
        )
    };
    let mut size = [0u8; 4];
    let mut got = 0usize;
    while got < 4 {
        match reader.read(&mut size[got..]) {
            Ok(0) => break,
            Ok(n) => got += n,
            Err(err) if err.kind() == std::io::ErrorKind::Interrupted => {}
            Err(err) => return Err(read_error(err)),
        }
    }
    if got == 0 {
        return Ok(None);
    }
    if got < 4 {
        return Err(truncated());
    }
    let block_len = u32::from_le_bytes(size);
    let bam_size = block_len.checked_add(4).ok_or_else(malformed)?;
    // star-rs writes these files itself; a record cannot exceed the chunk
    // output buffer, so a huge size means a corrupted file.
    if bam_size > 1 << 30 {
        return Err(malformed());
    }
    let mut record = vec![0u8; bam_size as usize + 8];
    record[..4].copy_from_slice(&size);
    std::io::Read::read_exact(reader, &mut record[4..]).map_err(|err| {
        if err.kind() == std::io::ErrorKind::UnexpectedEof {
            truncated()
        } else {
            read_error(err)
        }
    })?;
    let i_read = u64::from_le_bytes(record[bam_size as usize..].try_into().unwrap());
    record.truncate(bam_size as usize);
    Ok(Some((record, bam_size, i_read)))
}

/// Temporary file names of the unmapped bin, in BAMbinSortUnmapped order:
/// each thread's bin file followed by its BySJout file.
pub fn bambinsortunmapped_file_names(i_bin: u32, n_threads: u64, dir_bamsort: &str) -> Vec<String> {
    let mut bam_in_file = Vec::new();
    for it in 0..n_threads {
        bam_in_file.push(format!("{}{}/{}", dir_bamsort, it, i_bin));
        bam_in_file.push(format!("{}{}/{}.BySJout", dir_bamsort, it, i_bin));
    }
    bam_in_file
}

/// Merge of the unmapped-bin streams by read order (BAMbinSortUnmapped.cpp),
/// streaming: one record per input stream in memory. Records (with solo tags)
/// go to `out`; the header is the caller's.
pub fn bambinsortunmapped_merge(
    readers: &mut [Box<dyn std::io::BufRead + '_>],
    bam_in_file: &[String],
    p: &crate::parameters_chimeric::Parameters,
    out: &mut dyn crate::in_out_streams::BamSink,
) -> Result<(), String> {
    let n_files = readers.len().min(bam_in_file.len());
    let mut current_records: Vec<Option<(Vec<u8>, u32, u64)>> = vec![None; n_files];
    let mut start_pos = std::collections::BTreeMap::<u64, usize>::new();

    for it in 0..n_files {
        if let Some((record, bam_size, i_read)) =
            read_bin_record(&mut *readers[it], &bam_in_file[it])?
        {
            current_records[it] = Some((record, bam_size, i_read));
            start_pos.insert(i_read >> 32, it);
        }
    }

    while !start_pos.is_empty() {
        let (start_key, it) = {
            let (key, value) = start_pos.iter().next().unwrap();
            (*key, *value)
        };
        let start_next = start_pos
            .range((
                std::ops::Bound::Excluded(start_key),
                std::ops::Bound::Unbounded,
            ))
            .next()
            .map(|(key, _)| *key)
            .unwrap_or(u64::MAX);

        loop {
            let Some((record, bam_size, i_read)) = current_records[it].take() else {
                return Err(format!(
                    "EXITING because of FATAL ERROR: malformed temporary bam file: {}",
                    bam_in_file[it]
                ));
            };
            match crate::solo_bam_tags_add(&p.p_solo, &record[..bam_size as usize], i_read) {
                Some(tagged) => out.bam_records(&tagged)?,
                None => out.bam_records(&record[..bam_size as usize])?,
            }

            match read_bin_record(&mut *readers[it], &bam_in_file[it])? {
                Some((record, bam_size, i_read)) => {
                    current_records[it] = Some((record, bam_size, i_read));
                    let i_read_top = i_read >> 32;
                    if i_read_top > start_next {
                        start_pos.insert(i_read_top, it);
                        break;
                    }
                }
                None => break,
            }
        }

        start_pos.remove(&start_key);
    }
    Ok(())
}

#[doc = "Original `BAMbinSortUnmapped` at STAR/source/BAMbinSortUnmapped.cpp:5. Args: iBin: uint32, nThreads: uint, dirBAMsort: string, P: Parameters, genome: Genome, solo: Solo"]
pub fn bambinsortunmapped_l5_bambinsortunmapped(
    i_bin: u32,
    n_threads: u64,
    dir_bamsort: &str,
    p: &crate::parameters_chimeric::Parameters,
    genome: &crate::genome::Genome,
    temp_files: &[Vec<u8>],
) -> Result<(Vec<u8>, Vec<String>), String> {
    let bam_in_file = bambinsortunmapped_file_names(i_bin, n_threads, dir_bamsort);
    let mut readers: Vec<Box<dyn std::io::BufRead + '_>> = (0..bam_in_file.len())
        .map(|it| {
            Box::new(std::io::Cursor::new(
                temp_files.get(it).map(|v| v.as_slice()).unwrap_or(&[]),
            )) as Box<dyn std::io::BufRead + '_>
        })
        .collect();

    // Upstream writes a BAM header into every temporary bin file; bam_cat
    // keeps only the first one when concatenating (bamSortByCoordinate).
    let mut bgzf_bin = bamfunctions_l77_outbamwriteheader(
        &p.sam_header_sorted_coord,
        &genome.chr_name_all,
        &genome.chr_length_all,
    );
    bambinsortunmapped_merge(&mut readers, &bam_in_file, p, &mut bgzf_bin)?;
    Ok((bgzf_bin, bam_in_file))
}
