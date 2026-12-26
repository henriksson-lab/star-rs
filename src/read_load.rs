#![allow(non_snake_case)]
#![allow(non_camel_case_types)]
#![allow(unused_imports)]

use crate::*;

#[doc = "Original `readLoad` at STAR/source/readLoad.cpp:4. Args: readInStream: istream, P: Parameters, Lread: uint, LreadOriginal: uint, readName: char, Seq: char, SeqNum: char, Qual: char, clipOneMate: vector<ClipMate>, iReadAll: uint, readFilesIndex: uint32, readFilter: char, readNameExtra: string"]
pub fn readload_l4_readload<R: std::io::BufRead + ?Sized>(
    read_in_stream: &mut R,
    p: &crate::parameters_chimeric::Parameters,
    l_read: &mut u64,
    l_read_original: &mut u64,
    read_name: &mut String,
    seq: &mut String,
    seq_num: &mut Vec<u8>,
    qual: &mut String,
    clip_one_mate: &mut [crate::clip_mate::ClipMate],
    i_read_all: &mut u64,
    read_files_index: &mut u32,
    read_filter: &mut u8,
    read_name_extra: &mut String,
) -> Result<i32, String> {
    let first = match read_in_stream.fill_buf().map_err(|e| e.to_string())? {
        [] => return Ok(-1),
        buf => buf[0],
    };
    if first != b'@' && first != b'>' {
        return Ok(-1);
    }

    // Read files are byte streams (STAR uses char arrays). Lines are read as
    // bytes; read names / extra fields must be UTF-8 and sequence / quality
    // ASCII, since star-rs carries them in String-based output paths. Invalid
    // bytes give a clean fatal error instead of a panic or silent mangling.
    let mut line1 = Vec::<u8>::new();
    read_in_stream
        .read_until(b'\n', &mut line1)
        .map_err(|e| e.to_string())?;
    if line1.last() == Some(&b'\n') {
        line1.pop();
    }
    let toks = readload_token_ranges(&line1);

    read_name.clear();
    if let Some(&(a, b)) = toks.first() {
        read_name.push_str(readload_utf8(&line1[a..b], &line1, "read name")?);
    }
    if read_name.len() >= DEF_READ_NAME_LENGTH_MAX - 1 {
        return Err(format!(
            "EXITING because of FATAL ERROR in reads input: read name is too long:0\nRead Name={}\nDEF_readNameLengthMax={}\nSOLUTION: increase DEF_readNameLengthMax in IncludeDefine.h and re-compile STAR\n",
            read_name, DEF_READ_NAME_LENGTH_MAX
        ));
    }
    if let Some(&(a, b)) = toks.get(1) {
        if let Some(parsed) = std::str::from_utf8(&line1[a..b])
            .ok()
            .and_then(|v| v.parse::<u64>().ok())
        {
            *i_read_all = parsed;
        }
    }
    if let Some(&(a, _)) = toks.get(2) {
        *read_filter = line1[a];
    }
    if let Some(&(a, b)) = toks.get(3) {
        let field = std::str::from_utf8(&line1[a..b]).unwrap_or("");
        if let Ok(parsed) = field.parse::<u32>() {
            *read_files_index = parsed;
        } else if let Ok(parsed) = field.parse::<i32>() {
            *read_files_index = parsed as u32;
        }
    }
    // STAR: `line1str >> std::ws; getline(line1str, readNameExtra)`: the rest
    // of the line verbatim (tabs of SAM attributes preserved).
    read_name_extra.clear();
    if let Some(&(a, _)) = toks.get(4) {
        read_name_extra.push_str(readload_utf8(&line1[a..], &line1, "read name")?);
    }

    let mut seq_bytes = Vec::<u8>::new();
    read_in_stream
        .read_until(b'\n', &mut seq_bytes)
        .map_err(|e| e.to_string())?;
    if seq_bytes.last() == Some(&b'\n') {
        seq_bytes.pop();
    }
    readload_ascii(&seq_bytes, read_name, "sequence")?;
    seq.clear();
    seq.push_str(std::str::from_utf8(&seq_bytes).unwrap_or_default());
    *l_read = seq.len() as u64;

    if *l_read < 1 {
        return Err(format!(
            "EXITING because of FATAL ERROR in reads input: short read sequence line: {}\nRead Name={}\nRead Sequence=\"{}\"\nDEF_readNameLengthMax={}\nDEF_readSeqLengthMax={}\n",
            *l_read, read_name, seq, DEF_READ_NAME_LENGTH_MAX, DEF_READ_SEQ_LENGTH_MAX
        ));
    }
    if *l_read as usize > DEF_READ_SEQ_LENGTH_MAX {
        return Err(format!(
            "EXITING because of FATAL ERROR in reads input: Lread>={}   while DEF_readSeqLengthMax={}\nRead Name={}\nSOLUTION: increase DEF_readSeqLengthMax in IncludeDefine.h and re-compile STAR\n",
            *l_read, DEF_READ_SEQ_LENGTH_MAX, read_name
        ));
    }

    *l_read_original = *l_read;
    seq_num.clear();
    seq_num.resize(*l_read as usize, 0);
    sequencefuns_l131_convertnucleotidestonumbers(seq.as_bytes(), seq_num, *l_read as u64);

    let mut read_file_type = 0;
    if read_name.as_bytes().first() == Some(&b'@') {
        read_file_type = 2;
        let mut plus_line = Vec::<u8>::new();
        read_in_stream
            .read_until(b'\n', &mut plus_line)
            .map_err(|e| e.to_string())?;
        if let Some(byte) = plus_line.first() {
            clip_one_mate[0].clipped_info = *byte;
        }
    }

    clipmate_clip_l5_clipmate_clip(&mut clip_one_mate[0], l_read, seq_num);
    clipmate_clip_l5_clipmate_clip(&mut clip_one_mate[1], l_read, seq_num);

    if read_name.as_bytes().first() == Some(&b'@') {
        let mut qual_bytes = Vec::<u8>::new();
        read_in_stream
            .read_until(b'\n', &mut qual_bytes)
            .map_err(|e| e.to_string())?;
        if qual_bytes.last() == Some(&b'\n') {
            qual_bytes.pop();
        }
        readload_ascii(&qual_bytes, read_name, "quality string")?;
        qual.clear();
        qual.push_str(std::str::from_utf8(&qual_bytes).unwrap_or_default());
        if qual.len() as u64 != *l_read_original {
            return Err(format!(
                "EXITING because of FATAL ERROR in reads input: quality string length is not equal to sequence length\n{}\n{}\n{}\nSOLUTION: fix your fastq file\n",
                read_name, seq, qual
            ));
        }
        if p.out_qs_conversion_add != 0 {
            // qualities are ASCII here (checked above), so `u8 as i32` equals
            // STAR's signed `int(char)`; the clamp keeps the result ASCII.
            let qual_bytes: Vec<u8> = qual
                .bytes()
                .take(*l_read_original as usize)
                .map(|q| (q as i32 + p.out_qs_conversion_add).clamp(33, 126) as u8)
                .collect();
            qual.clear();
            qual.extend(qual_bytes.into_iter().map(char::from));
        }
    } else if read_name.as_bytes().first() == Some(&b'>') {
        read_file_type = 1;
        qual.clear();
        qual.extend(std::iter::repeat('A').take(*l_read_original as usize));
    } else {
        return Err(format!(
            "Unknown reads file format: header line does not start with @ or > : {}\n",
            read_name
        ));
    }

    for sep in &p.read_name_separator_char {
        if let Some(pos) = read_name.find(*sep) {
            read_name.truncate(pos);
        }
    }

    Ok(read_file_type)
}

fn readload_token_ranges(line: &[u8]) -> Vec<(usize, usize)> {
    let is_space = |b: u8| matches!(b, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r');
    let mut out = Vec::new();
    let mut ii = 0;
    while ii < line.len() {
        while ii < line.len() && is_space(line[ii]) {
            ii += 1;
        }
        if ii >= line.len() {
            break;
        }
        let start = ii;
        while ii < line.len() && !is_space(line[ii]) {
            ii += 1;
        }
        out.push((start, ii));
    }
    out
}

fn readload_utf8<'a>(bytes: &'a [u8], line: &[u8], what: &str) -> Result<&'a str, String> {
    std::str::from_utf8(bytes).map_err(|_| {
        format!(
            "EXITING because of FATAL ERROR in reads input: {} contains bytes that are not valid UTF-8, which star-rs does not support\nRead line={}\nSOLUTION: fix the read names in the input read files\n",
            what,
            String::from_utf8_lossy(line)
        )
    })
}

fn readload_ascii(bytes: &[u8], read_name: &str, what: &str) -> Result<(), String> {
    if bytes.is_ascii() {
        Ok(())
    } else {
        Err(format!(
            "EXITING because of FATAL ERROR in reads input: read {} contains non-ASCII bytes, which star-rs does not support\nRead Name={}\nRead {}={}\nSOLUTION: fix your fastq file\n",
            what,
            read_name,
            what,
            String::from_utf8_lossy(bytes)
        ))
    }
}
