#![allow(non_snake_case)]
#![allow(non_camel_case_types)]
#![allow(unused_imports)]

use crate::*;

#[doc = "Original `ReadAlignChunk::processChunks` at STAR/source/ReadAlignChunk_processChunks.cpp:11. Args: "]
pub fn readalignchunk_processchunks_l11_readalignchunk_processchunks<F>(
    chunk: &mut crate::read_align_chunk::ReadAlignChunk,
    p: &mut crate::parameters_chimeric::Parameters,
    thread_chunks: &mut crate::thread_control::ThreadControl,
    stats_all: &mut crate::stats::Stats,
    time_current: libc::time_t,
    input_mates: &[String],
    one_read: F,
    real_context: Option<(
        &crate::genome::Genome,
        &mut crate::transcriptome::Transcriptome,
    )>,
) -> Result<crate::read_align_chunk::ReadAlignChunkProcessChunksResult, String>
where
    F: FnMut(&mut crate::read_align::ReadAlign) -> i32,
{
    use std::io::BufRead;

    let mut read_in: Vec<Box<dyn BufRead + Send + '_>> = input_mates
        .iter()
        .map(|s| Box::new(std::io::Cursor::new(s.as_bytes())) as Box<dyn BufRead + Send + '_>)
        .collect();
    readalignchunk_processchunks_from_readers_l11_readalignchunk_processchunks(
        chunk,
        p,
        thread_chunks,
        stats_all,
        time_current,
        &mut read_in,
        one_read,
        real_context,
    )
}

/// C/C++ `isspace` in the "C" locale (what `istream >>` skips).
#[inline]
fn is_cspace(byte: u8) -> bool {
    matches!(byte, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r')
}

/// Byte ranges of the whitespace-separated tokens of `line` (as `>>` splits).
fn token_ranges(line: &[u8]) -> Vec<(usize, usize)> {
    let mut out = Vec::new();
    let mut ii = 0;
    while ii < line.len() {
        while ii < line.len() && is_cspace(line[ii]) {
            ii += 1;
        }
        if ii >= line.len() {
            break;
        }
        let start = ii;
        while ii < line.len() && !is_cspace(line[ii]) {
            ii += 1;
        }
        out.push((start, ii));
    }
    out
}

fn strip_newline(line: &mut Vec<u8>) {
    if line.last() == Some(&b'\n') {
        line.pop();
    }
}

fn io_err(e: std::io::Error) -> String {
    let msg = e.to_string();
    if msg.starts_with("EXITING") {
        msg
    } else {
        format!(
            "EXITING because of FATAL ERROR in input reads: could not read input read file: {}\n",
            msg
        )
    }
}

const MATES_INCONSISTENT_ERR: &str = "EXITING because of FATAL ERROR: read files are not consistent, reached the end of the one before the other one\nSOLUTION: Check you your input files: they may be corrupted\n";

/// First byte available in `reader`, or None at EOF.
/// Consume lines that consist only of whitespace (a2-5). A line that starts
/// with whitespace but has other content is an error.
fn skip_blank_lines<R: std::io::BufRead + ?Sized>(reader: &mut R) -> Result<(), String> {
    loop {
        match peek_byte(reader)? {
            Some(b'\n') => reader.consume(1),
            Some(b' ' | b'\t' | b'\r') => {
                let mut line = Vec::new();
                reader.read_until(b'\n', &mut line).map_err(io_err)?;
                if line.iter().any(|&b| !b.is_ascii_whitespace()) {
                    return Err(crate::error_warning::fatal_error(
                        crate::error_warning::EXIT_CODE_INPUT_FILES,
                        format!(
                            "EXITING because of FATAL ERROR in input reads: a line starts with a space:\n{}\nSOLUTION: verify and correct the input read files\n",
                            String::from_utf8_lossy(&line).trim_end()
                        ),
                    ));
                }
            }
            _ => return Ok(()),
        }
    }
}

fn peek_byte<R: std::io::BufRead + ?Sized>(reader: &mut R) -> Result<Option<u8>, String> {
    Ok(reader.fill_buf().map_err(io_err)?.first().copied())
}

/// Chunk-filling state of the read input (C++: the shared input streams and
/// `P.iReadAll` / `P.readFilesIndex`, read by one thread at a time under
/// `mutexInRead`). Owned by whoever reads the input, so that mapping threads
/// can share `&Parameters`.
#[derive(Debug, Default)]
pub struct ChunkReader {
    /// C++ `P.iReadAll`
    pub i_read_all: u64,
    /// C++ `P.readFilesIndex`
    pub read_files_index: u32,
    new_file: bool,
    eof_logged: bool,
    /// nextChar of a blank line at the very end of the input (a2-5)
    blank_at_eof: Option<u8>,
    check_mates: bool,
    n_real_streams: usize,
    line: Vec<u8>,
}

impl ChunkReader {
    /// Reader state for `read_in` (padded to readNends streams), starting from
    /// the read counters in `p`.
    pub fn new<'r>(
        p: &crate::parameters_chimeric::Parameters,
        read_in: &mut Vec<Box<dyn std::io::BufRead + Send + 'r>>,
    ) -> ChunkReader {
        let n_real_streams = read_in.len();
        if read_in.len() < p.read_nends as usize {
            read_in.resize_with(p.read_nends as usize, || {
                Box::new(std::io::Cursor::new(&[][..])) as Box<dyn std::io::BufRead + Send + 'r>
            });
        }
        ChunkReader {
            i_read_all: p.i_read_all,
            read_files_index: p.read_files_index,
            // Mate streams are checked for consistent record counts (FASTQ/FASTA
            // with one stream per mate). STAR stops at the first EOF of either
            // stream and reads out of bounds; star-rs reports a clean error.
            check_mates: p.read_files_type_n != 10 && n_real_streams >= p.read_nends as usize,
            n_real_streams,
            ..Default::default()
        }
    }

    /// Fill one chunk (ReadAlignChunk_processChunks.cpp:20-219) into
    /// `chunk_in` / `sizes`, logging as thread `i_thread`, and terminate it
    /// with the extra empty line. Returns false if the chunk is empty (no
    /// reads left).
    pub fn fill(
        &mut self,
        p: &crate::parameters_chimeric::Parameters,
        read_in: &mut [Box<dyn std::io::BufRead + Send + '_>],
        chunk_in: &mut Vec<Vec<u8>>,
        sizes: &mut Vec<u64>,
        i_thread: i32,
        log: &mut String,
    ) -> Result<bool, String> {
        let read_nends = p.read_nends as usize;
        if chunk_in.len() < read_nends {
            chunk_in.resize(read_nends, Vec::new());
        }
        if sizes.len() < read_nends {
            sizes.resize(read_nends, 0);
        }
        for imate in 0..read_nends {
            chunk_in[imate].clear();
            sizes[imate] = 0;
        }
        let mut line = std::mem::take(&mut self.line);
        loop {
            let next_char = match peek_byte(&mut *read_in[0])? {
                None if self.blank_at_eof.is_some() => {
                    // STAR stops at the blank line and logs it each time
                    log.push_str(&format!(
                        "Thread #{} end of input stream, nextChar={}\n",
                        i_thread,
                        self.blank_at_eof.unwrap_or(b'\n') as i8
                    ));
                    break;
                }
                None => {
                    // STAR: peek() at EOF returns -1 and logs once; afterwards
                    // the stream is !good() and the read loop is skipped.
                    if !self.eof_logged {
                        self.eof_logged = true;
                        log.push_str(&format!(
                            "Thread #{} end of input stream, nextChar=-1\n",
                            i_thread
                        ));
                    }
                    if self.check_mates && p.out_filter_by_sjout_stage != 2 {
                        for imate in 1..p.read_nends as usize {
                            if matches!(peek_byte(&mut *read_in[imate])?, Some(b'@' | b'>')) {
                                return Err(MATES_INCONSISTENT_ERR.to_string());
                            }
                        }
                    }
                    break;
                }
                Some(byte) => byte,
            };
            let chunk_limit = p.chunk_in_size_bytes.max(1);
            if sizes[0] >= chunk_limit
                || sizes
                    [1usize.min(sizes.len() - 1)]
                    >= chunk_limit
            {
                break;
            }
            if self.i_read_all == p.read_map_number {
                break;
            } else if p.read_files_type_n == 10 && p.out_filter_by_sjout_stage != 2 {
                if next_char == b'@' {
                    readalignchunk_processchunks_skipline(&mut *read_in[0]).map_err(io_err)?;
                    continue;
                }

                line.clear();
                if read_in[0].read_until(b'\n', &mut line).map_err(io_err)? == 0 {
                    break;
                }
                strip_newline(&mut line);
                let toks = token_ranges(&line);
                if toks.is_empty() {
                    // blank line: `>>` in STAR skips it
                    continue;
                }
                if &line[toks[0].0..toks[0].1] == b"FILE" {
                    self.new_file = true;
                    if let Some(&(a, b)) = toks.get(1) {
                        if let Some(v) = std::str::from_utf8(&line[a..b])
                            .ok()
                            .and_then(|v| v.parse::<u32>().ok())
                        {
                            self.read_files_index = v;
                        }
                    }
                } else {
                    self.i_read_all += 1;
                    let mut lines = vec![std::mem::take(&mut line)];
                    for _ in 1..p.read_nmates {
                        let mut mate_line = Vec::new();
                        read_in[0]
                            .read_until(b'\n', &mut mate_line)
                            .map_err(io_err)?;
                        strip_newline(&mut mate_line);
                        lines.push(mate_line);
                    }

                    let mut first_name: Vec<u8> = Vec::new();
                    let mut first_flag = 0u64;
                    let mut imate1 = 0usize;
                    for (imate, sam_line) in lines.iter().enumerate() {
                        let toks = token_ranges(sam_line);
                        if toks.len() < 11 {
                            // STAR-DEVIATION: C++ reads the fields with `>>`
                            // across line ends and fails later in readLoad
                            // ("short read sequence line", exit 104); same exit
                            // code here, clearer text (a6-5)
                            return Err(crate::error_warning::fatal_error(
                                crate::error_warning::EXIT_CODE_INPUT_FILES,
                                format!(
                                    "EXITING because of FATAL ERROR in input reads: wrong SAM line format for read # {}\n",
                                    self.i_read_all
                                ),
                            ));
                        }
                        let field = |k: usize| &sam_line[toks[k].0..toks[k].1];
                        let str1 = field(0);
                        let flag1 = std::str::from_utf8(field(1))
                            .ok()
                            .and_then(|v| v.parse::<u64>().ok())
                            .ok_or_else(|| {
                                format!(
                                    "EXITING because of FATAL ERROR in input BAM file: could not parse FLAG for read {}\n",
                                    String::from_utf8_lossy(str1)
                                )
                            })?;
                        if imate == 0 {
                            first_name = str1.to_vec();
                            first_flag = flag1;
                        } else {
                            if first_name != str1 {
                                return Err(format!(
                                    "EXITING because of FATAL ERROR in input BAM file: the consecutive lines in paired-end BAM have different read IDs:\n{}   vs   {}\n\n SOLUTION: fix BAM file formatting. Paired-end reads should be always consecutive lines, with exactly 2 lines per paired-end read",
                                    String::from_utf8_lossy(&first_name),
                                    String::from_utf8_lossy(str1)
                                ));
                            }
                            if !(((first_flag & 0x40) != 0 && (flag1 & 0x80) != 0)
                                || ((flag1 & 0x40) != 0 && (first_flag & 0x80) != 0))
                            {
                                return Err(format!(
                                    "EXITING because of FATAL ERROR in input BAM file: the consecutive lines in paired-end BAM have wrong mate FLAG bits:\n{}   {}   vs   {}   {}\n\n SOLUTION: fix BAM file formatting. Paired-end reads should be always consecutive lines, with exactly 2 lines per paired-end read. Mate1 should have 0x40 bit set in the FLAG, Mate2 should have 0x80 bit set in the FLAG",
                                    String::from_utf8_lossy(&first_name),
                                    first_flag,
                                    String::from_utf8_lossy(str1),
                                    flag1
                                ));
                            }
                        }
                        let pass_filter_illumina = if (flag1 & 0x800) != 0 { 'Y' } else { 'N' };
                        if imate == 1 {
                            imate1 = 1 - imate1;
                        } else if p.read_nmates == 2 && (flag1 & 0x80) != 0 {
                            imate1 = 1;
                        } else {
                            imate1 = 0;
                        }
                        let out = &mut chunk_in[imate1];
                        out.push(b'@');
                        if p.out_sam_read_id == "Number" {
                            out.extend_from_slice(self.i_read_all.to_string().as_bytes());
                        } else {
                            out.extend_from_slice(str1);
                        }
                        out.extend_from_slice(
                            format!(
                                " {} {} {}",
                                self.i_read_all, pass_filter_illumina, self.read_files_index as i32
                            )
                            .as_bytes(),
                        );
                        let seq_raw = field(9);
                        let qual_raw = field(10);
                        // rest of the SAM line after QUAL, verbatim (STAR: getline)
                        let attrs = &sam_line[toks[10].1..];
                        out.extend_from_slice(attrs);
                        out.push(b'\n');
                        if (flag1 & 0x10) != 0 {
                            let start = out.len();
                            out.resize(start + seq_raw.len(), 0);
                            sequencefuns_l16_revcomplementnucleotides(
                                seq_raw,
                                &mut out[start..],
                                seq_raw.len() as u64,
                            );
                            out.extend_from_slice(b"\n+\n");
                            out.extend(qual_raw.iter().rev());
                        } else {
                            out.extend_from_slice(seq_raw);
                            out.extend_from_slice(b"\n+\n");
                            out.extend_from_slice(qual_raw);
                        }
                        out.push(b'\n');
                        sizes[imate1] =
                            chunk_in[imate1].len() as u64;
                    }
                }
            } else if next_char == b'@' {
                self.i_read_all += 1;
                if self.check_mates {
                    for imate in 1..p.read_nends as usize {
                        if peek_byte(&mut *read_in[imate])?.is_none() {
                            return Err(MATES_INCONSISTENT_ERR.to_string());
                        }
                    }
                }
                if p.out_filter_by_sjout_stage != 2 {
                    line.clear();
                    read_in[0].read_until(b'\n', &mut line).map_err(io_err)?;
                    strip_newline(&mut line);
                    let toks = token_ranges(&line);
                    let mut read_id: Vec<u8> = toks
                        .first()
                        .map(|&(a, b)| line[a..b].to_vec())
                        .unwrap_or_default();
                    readalignchunk_processchunks_removestringendcontrol_bytes(&mut read_id);
                    if p.out_sam_read_id_number {
                        read_id = format!("@{}", self.i_read_all).into_bytes();
                    }
                    let mut pass_filter_illumina = 'N';
                    if let Some(&(a, b)) = toks.get(1) {
                        let bytes = &line[a..b];
                        if bytes.len() >= 4
                            && bytes[1] == b':'
                            && bytes[2] == b'Y'
                            && bytes[3] == b':'
                        {
                            pass_filter_illumina = 'Y';
                        }
                    }
                    read_id.extend_from_slice(
                        format!(
                            " {} {} {}",
                            self.i_read_all, pass_filter_illumina, self.read_files_index as i32
                        )
                        .as_bytes(),
                    );
                    for imate in 1..p.read_nends as usize {
                        readalignchunk_processchunks_skipline(&mut *read_in[imate])
                            .map_err(io_err)?;
                    }
                    for imate in 0..p.read_nends as usize {
                        chunk_in[imate].extend_from_slice(&read_id);
                        chunk_in[imate].push(b'\n');
                    }
                }
                for imate in 0..p.read_nends as usize {
                    if p.out_filter_by_sjout_stage == 2 {
                        readalignchunk_processchunks_fastqreadonelineappend(
                            &mut *read_in[imate],
                            &mut chunk_in[imate],
                        )
                        .map_err(io_err)?;
                    }
                    readalignchunk_processchunks_fastqreadonelineappend(
                        &mut *read_in[imate],
                        &mut chunk_in[imate],
                    )
                    .map_err(io_err)?;
                    readalignchunk_processchunks_skipline(&mut *read_in[imate])
                        .map_err(io_err)?;
                    chunk_in[imate].extend_from_slice(b"+\n");
                    readalignchunk_processchunks_fastqreadonelineappend(
                        &mut *read_in[imate],
                        &mut chunk_in[imate],
                    )
                    .map_err(io_err)?;
                    sizes[imate] = chunk_in[imate].len() as u64;
                }
            } else if next_char == b'>' {
                self.i_read_all += 1;
                if self.check_mates {
                    for imate in 1..p.read_nends as usize {
                        if peek_byte(&mut *read_in[imate])?.is_none() {
                            return Err(MATES_INCONSISTENT_ERR.to_string());
                        }
                    }
                }
                for imate in 0..p.read_nends as usize {
                    if p.out_filter_by_sjout_stage != 2 {
                        line.clear();
                        read_in[imate]
                            .read_until(b'\n', &mut line)
                            .map_err(io_err)?;
                        strip_newline(&mut line);
                        let out = &mut chunk_in[imate];
                        if p.out_sam_read_id == "Number" {
                            out.extend_from_slice(format!(">{}", self.i_read_all).as_bytes());
                        } else if let Some(&(a, b)) = token_ranges(&line).first() {
                            out.extend_from_slice(&line[a..b]);
                        }
                        out.extend_from_slice(
                            format!(
                                " {} {} {} \n",
                                self.i_read_all, 'N', self.read_files_index as i32
                            )
                            .as_bytes(),
                        );
                    }
                    // multi-line FASTA is converted to a single line
                    loop {
                        match peek_byte(&mut *read_in[imate])? {
                            None | Some(b'@' | b'>' | b' ' | b'\n') => break,
                            Some(_) => {}
                        }
                        let out = &mut chunk_in[imate];
                        read_in[imate].read_until(b'\n', out).map_err(io_err)?;
                        if out.last() == Some(&b'\n') {
                            out.pop();
                        }
                        // remove one control char at the end if present (STAR)
                        if out.last().is_some_and(|&byte| byte < 33) {
                            out.pop();
                        }
                    }
                    chunk_in[imate].push(b'\n');
                    sizes[imate] = chunk_in[imate].len() as u64;
                }
            } else if next_char == b' ' || next_char == b'\n' {
                // STAR treats a blank line (or a line starting with a
                // space) as the end of all input and silently drops the
                // rest, including later files of a comma-separated list
                // (upstream bug). star-rs: blank lines at the end of a file
                // are skipped; reads after a blank line within a file are
                // a fatal error.
                skip_blank_lines(&mut *read_in[0])?;
                match peek_byte(&mut *read_in[0])? {
                    None => {
                        log.push_str(&format!(
                            "Thread #{} end of input stream, nextChar={}\n",
                            i_thread, next_char as i8
                        ));
                        self.blank_at_eof = Some(next_char);
                        break;
                    }
                    Some(b'@' | b'>') => {
                        return Err(crate::error_warning::fatal_error(
                            crate::error_warning::EXIT_CODE_INPUT_FILES,
                            format!(
                                "EXITING because of FATAL ERROR in input reads: blank line in the read file(s) before read # {}\nSOLUTION: remove blank lines from the read files\n",
                                self.i_read_all + 1
                            ),
                        ));
                    }
                    // next file marker ("FILE n") or a malformed line,
                    // handled by the next iteration
                    Some(_) => continue,
                }
            } else {
                line.clear();
                read_in[0].read_until(b'\n', &mut line).map_err(io_err)?;
                strip_newline(&mut line);
                let toks = token_ranges(&line);
                let word1: &[u8] = toks.first().map(|&(a, b)| &line[a..b]).unwrap_or(b"");
                if word1 == b"FILE" {
                    self.new_file = true;
                    if let Some(&(a, b)) = toks.get(1) {
                        if let Some(v) = std::str::from_utf8(&line[a..b])
                            .ok()
                            .and_then(|v| v.parse::<u32>().ok())
                        {
                            self.read_files_index = v;
                        }
                    }
                } else {
                    let rest_start = toks.first().map(|&(_, b)| b).unwrap_or(0);
                    // getline after `>> word1` keeps the separator: C++ prints
                    // word1 + " " + " rest" (checked with the binary)
                    let rest = &line[rest_start..];
                    // ERROR_OUT prefix and EXIT_CODE_INPUT_FILES (a2-3, a6-4)
                    return Err(crate::error_warning::fatal_error(
                        crate::error_warning::EXIT_CODE_INPUT_FILES,
                        format!(
                            "ReadAlignChunk_processChunks.cpp:204:processChunks EXITING because of FATAL ERROR in input reads: wrong read ID line format: the read ID lines should start with @ or > \nOffending line for read # {}\n{} {}\nSOLUTION: verify and correct the input read files\n",
                            self.i_read_all + 1,
                            String::from_utf8_lossy(word1),
                            String::from_utf8_lossy(rest)
                        ),
                    ));
                }
            }

            if self.new_file {
                log
                    .push_str(&format!("Starting to map file # {}\n", self.read_files_index));
                for imate in 0..p.read_files_names.len() {
                    let file_name = p.read_files_names[imate]
                        .get(self.read_files_index as usize)
                        .cloned()
                        .unwrap_or_default();
                    log.push_str(&format!("mate {}:   {}\n", imate + 1, file_name));
                    if imate > 0 && imate < self.n_real_streams {
                        // blank lines at the end of the previous file (a2-5)
                        if p.read_files_type_n != 10 {
                            skip_blank_lines(&mut *read_in[imate])?;
                        }
                        readalignchunk_processchunks_skipline(&mut *read_in[imate])
                            .map_err(io_err)?;
                    }
                }
                self.new_file = false;
            }
        }

        self.line = line;
        let has_reads = sizes.first().copied().unwrap_or_default() != 0;
        for imate in 0..read_nends {
            chunk_in[imate].push(b'\n');
            sizes[imate] = chunk_in[imate].len() as u64 - 1;
        }
        Ok(has_reads)
    }
}

pub fn readalignchunk_processchunks_from_readers_l11_readalignchunk_processchunks<F>(
    chunk: &mut crate::read_align_chunk::ReadAlignChunk,
    p: &mut crate::parameters_chimeric::Parameters,
    thread_chunks: &mut crate::thread_control::ThreadControl,
    stats_all: &mut crate::stats::Stats,
    time_current: libc::time_t,
    read_in: &mut Vec<Box<dyn std::io::BufRead + Send + '_>>,
    mut one_read: F,
    mut real_context: Option<(
        &crate::genome::Genome,
        &mut crate::transcriptome::Transcriptome,
    )>,
) -> Result<crate::read_align_chunk::ReadAlignChunkProcessChunksResult, String>
where
    F: FnMut(&mut crate::read_align::ReadAlign) -> i32,
{
    let mut result = crate::read_align_chunk::ReadAlignChunkProcessChunksResult::default();
    chunk.no_reads_left = false;
    let mut reader = ChunkReader::new(p, read_in);
    if chunk.chunk_in.len() < p.read_nends as usize {
        chunk.chunk_in.resize(p.read_nends as usize, Vec::new());
    }
    if chunk.chunk_in_size_bytes_total.len() < p.read_nends as usize {
        chunk
            .chunk_in_size_bytes_total
            .resize(p.read_nends as usize, 0);
    }
    let retain_chunk_inputs = real_context.is_none();
    while !chunk.no_reads_left {
        let mut stage2_stream_result = None;
        if p.out_filter_by_sjout_stage < 2 {
            let has_reads = reader.fill(
                p,
                read_in,
                &mut chunk.chunk_in,
                &mut chunk.chunk_in_size_bytes_total,
                chunk.i_thread,
                &mut result.log_main,
            )?;
            p.i_read_all = reader.i_read_all;
            p.read_files_index = reader.read_files_index;
            chunk.no_reads_left = !has_reads;
            chunk.i_chunk_in = thread_chunks.chunk_in_n;
            thread_chunks.chunk_in_n += 1;
            if has_reads {
                result.chunks_read += 1;
            }
        } else if chunk.out_sinks.by_sjout_tmp_files() {
            chunk.no_reads_left = true;
            let map_result = readalignchunk_map_stage2_from_files(
                chunk,
                p,
                stats_all,
                time_current,
                &mut one_read,
                match real_context.as_mut() {
                    Some((map_gen, transcriptome)) => Some((*map_gen, &mut **transcriptome)),
                    None => None,
                },
            )?;
            stage2_stream_result = Some(map_result);
        } else {
            chunk.no_reads_left = true;
            for imate in 0..p.read_nends as usize {
                let bytes = chunk
                    .chunk_out_filter_by_sjout_files
                    .get(imate)
                    .map(|s| s.as_bytes().to_vec())
                    .unwrap_or_default();
                chunk.chunk_in[imate] = bytes;
                chunk.chunk_in_size_bytes_total[imate] = chunk.chunk_in[imate].len() as u64;
            }
        }

        let map_result = match stage2_stream_result.take() {
            Some(map_result) => map_result,
            None => {
                if retain_chunk_inputs {
                    result.chunk_inputs.push(chunk.chunk_in.clone());
                }
                crate::read_align_chunk_map_chunk::readalignchunk_mapchunk_mut(
                    chunk,
                    p,
                    stats_all,
                    time_current,
                    &mut one_read,
                    match real_context.as_mut() {
                        Some((map_gen, transcriptome)) => Some((*map_gen, &mut **transcriptome)),
                        None => None,
                    },
                )?
            }
        };
        result.log_main.push_str(&map_result.log_main);
        result.map_chunks.push(map_result);

        if chunk.i_thread == 0 && p.run_thread_n > 1 && p.out_sam_order == "PairedKeepInputOrder" {
            result
                .paired_keep_input_order_cat_after_chunks
                .push(thread_chunks.chunk_out_n);
        }
    }

    readalignchunk_processchunks_finish(chunk, p, &mut result);
    chunk.log_main.push_str(&result.log_main);
    Ok(result)
}

/// BySJout stage 2 from the per-thread temp files of stage 1
/// (ReadAlignChunk_processChunks.cpp:245-251): the held-back reads are mapped
/// as one chunk, streamed from the files.
pub fn readalignchunk_map_stage2_from_files<F>(
    chunk: &mut crate::read_align_chunk::ReadAlignChunk,
    p: &crate::parameters_chimeric::Parameters,
    stats_all: &mut crate::stats::Stats,
    time_current: libc::time_t,
    one_read: F,
    real_context: Option<(
        &crate::genome::Genome,
        &mut crate::transcriptome::Transcriptome,
    )>,
) -> Result<crate::read_align_chunk::ReadAlignChunkMapChunkResult, String>
where
    F: FnMut(&mut crate::read_align::ReadAlign) -> i32,
{
    let mut files = Vec::with_capacity(p.read_nends as usize);
    for imate in 0..p.read_nends as usize {
        let path = chunk
            .chunk_out_filter_by_sjout_paths
            .get(imate)
            .cloned()
            .unwrap_or_default();
        let file = std::fs::File::open(&path).map_err(|err| {
            crate::error_warning::fatal_error(
                crate::error_warning::EXIT_CODE_FILE_OPEN,
                format!(
                    "EXITING because of FATAL ERROR: could not open temporary file {}: {}\n",
                    path, err
                ),
            )
        })?;
        files.push(std::io::BufReader::with_capacity(1 << 16, file));
    }
    let mut read_streams: Vec<&mut dyn std::io::BufRead> = files
        .iter_mut()
        .map(|file| file as &mut dyn std::io::BufRead)
        .collect();
    crate::read_align_chunk_map_chunk::readalignchunk_mapchunk_with_read_streams_mut(
        chunk,
        p,
        stats_all,
        time_current,
        one_read,
        real_context,
        &mut read_streams,
    )
}

/// End of a thread's processChunks (ReadAlignChunk_processChunks.cpp:257-276):
/// which per-thread outputs were flushed, and the "Completed" log line.
pub fn readalignchunk_processchunks_finish(
    chunk: &crate::read_align_chunk::ReadAlignChunk,
    p: &crate::parameters_chimeric::Parameters,
    result: &mut crate::read_align_chunk::ReadAlignChunkProcessChunksResult,
) {
    if p.out_filter_by_sjout_stage != 1 && chunk.ra.i_read > 0 {
        if p.out_bam_unsorted {
            result.flushed_bam_unsorted = true;
        }
        if p.out_bam_coord {
            result.flushed_bam_coord = true;
        }
        if chunk.chunk_out_bam_quant.is_some() {
            result.flushed_bam_quant = true;
        }
        if p.p_ch.segment_min > 0 {
            result.chim_sam_cat_path = chunk.chunk_out_chim_sam_path.clone();
            result.chim_junction_cat_path = chunk.chunk_out_chim_junction_path.clone();
        }
        if p.out_reads_unmapped == "Fastx" {
            result.unmapped_fastx_cat_paths = chunk.chunk_out_unmapped_reads_paths.clone();
        }
    }
    result
        .log_main
        .push_str(&format!("Completed: thread #{}\n", chunk.i_thread));
}

#[doc = "Original `fastqReadOneLine` at STAR/source/ReadAlignChunk_processChunks.cpp:284. Args: streamIn: ifstream, arrIn: char"]
pub fn readalignchunk_processchunks_l284_fastqreadoneline<R: std::io::BufRead>(
    stream_in: &mut R,
    arr_in: &mut Vec<u8>,
) -> std::io::Result<u64> {
    arr_in.clear();
    readalignchunk_processchunks_fastqreadonelineappend(stream_in, arr_in)
}

pub fn readalignchunk_processchunks_fastqreadonelineappend<R: std::io::BufRead + ?Sized>(
    stream_in: &mut R,
    arr_in: &mut Vec<u8>,
) -> std::io::Result<u64> {
    let start = arr_in.len();
    if stream_in.read_until(b'\n', arr_in)? == 0 {
        return Ok(0);
    }

    if arr_in.last() == Some(&b'\n') {
        arr_in.pop();
    }
    if arr_in.last().is_some_and(|&byte| byte < 33) {
        arr_in.pop();
    }
    arr_in.push(b'\n');

    Ok((arr_in.len() - start) as u64)
}

pub fn readalignchunk_processchunks_skipline<R: std::io::BufRead + ?Sized>(
    stream_in: &mut R,
) -> std::io::Result<()> {
    loop {
        let (consume, done) = {
            let buf = stream_in.fill_buf()?;
            if buf.is_empty() {
                return Ok(());
            }
            match buf.iter().position(|&byte| byte == b'\n') {
                Some(pos) => (pos + 1, true),
                None => (buf.len(), false),
            }
        };
        stream_in.consume(consume);
        if done {
            return Ok(());
        }
    }
}

pub fn readalignchunk_processchunks_removestringendcontrol_bytes(str_: &mut Vec<u8>) {
    if str_.last().is_some_and(|&byte| byte < 33) {
        str_.pop();
    }
}

#[doc = "Original `removeStringEndControl` at STAR/source/ReadAlignChunk_processChunks.cpp:298. Args: str: string"]
pub fn readalignchunk_processchunks_l298_removestringendcontrol(str_: &mut String) {
    if str_.as_bytes().last().is_some_and(|&byte| byte < 33) {
        str_.pop();
    }
}
