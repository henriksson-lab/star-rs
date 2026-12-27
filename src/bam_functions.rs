#![allow(non_snake_case)]
#![allow(non_camel_case_types)]
#![allow(unused_imports)]

use crate::*;

#[doc = "Original `bam_cigarString` at STAR/source/BAMfunctions.cpp:5. Args: b: bam1_t"]
pub fn bamfunctions_l5_bam_cigarstring(cigar: &[u32], n_cigar: i32) -> String {
    let mut cigar_string = String::new();
    if n_cigar > 0 {
        for cigar_op in cigar.iter().take(n_cigar as usize) {
            cigar_string.push_str(&(cigar_op >> 4).to_string());
            cigar_string.push(match cigar_op & 0xf {
                0 => 'M',
                1 => 'I',
                2 => 'D',
                3 => 'N',
                4 => 'S',
                5 => 'H',
                6 => 'P',
                7 => '=',
                8 => 'X',
                9 => 'B',
                _ => '?',
            });
        }
    }
    cigar_string
}

#[doc = "Original `bam_read1_fromArray` at STAR/source/BAMfunctions.cpp:30. Args: bamChar: char, b: bam1_t"]
pub fn bamfunctions_l30_bam_read1_fromarray(
    bam_char: &[u8],
    b: &mut crate::bam_output::Bam1,
) -> i32 {
    if bam_char.len() < 36 {
        return -4;
    }
    let block_len = i32::from_ne_bytes(bam_char[0..4].try_into().unwrap());
    if block_len < 32 {
        return -4;
    }
    let record_len = match (block_len as usize).checked_add(4) {
        Some(len) => len,
        None => return -4,
    };
    if record_len > bam_char.len() {
        return -4;
    }
    let mut x = [0u32; 8];
    for ii in 0..8 {
        let start = 4 + ii * 4;
        x[ii] = u32::from_ne_bytes(bam_char[start..start + 4].try_into().unwrap());
    }

    b.core.tid = x[0] as i32;
    b.core.pos = x[1] as i32;
    b.core.bin = x[2] >> 16;
    b.core.qual = (x[2] >> 8) & 0xff;
    b.core.l_qname = x[2] & 0xff;
    b.core.flag = x[3] >> 16;
    b.core.n_cigar = x[3] & 0xffff;
    b.core.l_qseq = x[4] as i32;
    b.core.mtid = x[5] as i32;
    b.core.mpos = x[6] as i32;
    b.core.isize = x[7] as i32;
    b.l_data = block_len - 32;
    if b.l_data < 0 || b.core.l_qseq < 0 {
        return -4;
    }
    if 36usize
        .checked_add(b.l_data as usize)
        .is_none_or(|len| len > bam_char.len())
    {
        return -4;
    }

    if b.m_data < b.l_data {
        b.m_data = b.l_data;
        if b.m_data > 0 {
            b.m_data = (b.m_data as u32).next_power_of_two() as i32;
        }
    }
    b.data_offset = 4 * 9;

    4 + block_len
}

#[doc = "Original `outBAMwriteHeader` at STAR/source/BAMfunctions.cpp:77. Args: fp: BGZF, samh: string, chrn: vector <string>, chrl: vector <uint>"]
pub fn bamfunctions_l77_outbamwriteheader(samh: &str, chrn: &[String], chrl: &[u32]) -> Vec<u8> {
    let mut out = Vec::new();
    out.extend_from_slice(b"BAM\x01");
    let hlen = samh.len() as i32;
    out.extend_from_slice(&hlen.to_ne_bytes());
    out.extend_from_slice(samh.as_bytes());
    let nchr = chrn.len() as i32;
    out.extend_from_slice(&nchr.to_ne_bytes());
    for ii in 0..chrn.len() {
        let rlen = chrn[ii].len() as i32 + 1;
        let slen = chrl[ii] as i32;
        out.extend_from_slice(&rlen.to_ne_bytes());
        out.extend_from_slice(chrn[ii].as_bytes());
        out.push(0);
        out.extend_from_slice(&slen.to_ne_bytes());
    }
    out
}

#[doc = "Original `reg2bin` at STAR/source/BAMfunctions.cpp:95. Args: beg: int, end: int"]
pub fn bamfunctions_l95_reg2bin(beg: i32, mut end: i32) -> i32 {
    end -= 1;
    if beg >> 14 == end >> 14 {
        return ((1 << 15) - 1) / 7 + (beg >> 14);
    }
    if beg >> 17 == end >> 17 {
        return ((1 << 12) - 1) / 7 + (beg >> 17);
    }
    if beg >> 20 == end >> 20 {
        return ((1 << 9) - 1) / 7 + (beg >> 20);
    }
    if beg >> 23 == end >> 23 {
        return ((1 << 6) - 1) / 7 + (beg >> 23);
    }
    if beg >> 26 == end >> 26 {
        return 1 + (beg >> 26);
    }
    0
}

#[doc = "Original `bamAttrArrayWrite` at STAR/source/BAMfunctions.cpp:106. Args: attr: int32, tagName: char, attrArray: char"]
pub fn bamfunctions_l106_bamattrarraywrite(
    attr: i32,
    tag_name: &[u8],
    attr_array: &mut [u8],
) -> i32 {
    attr_array[0] = tag_name[0];
    attr_array[1] = tag_name[1];
    attr_array[2] = b'i';
    attr_array[3..7].copy_from_slice(&attr.to_ne_bytes());
    7
}

#[doc = "Original `bamAttrArrayWrite` at STAR/source/BAMfunctions.cpp:112. Args: attr: float, tagName: char, attrArray: char"]
pub fn bamfunctions_l112_bamattrarraywrite(
    attr: f32,
    tag_name: &[u8],
    attr_array: &mut [u8],
) -> i32 {
    attr_array[0] = tag_name[0];
    attr_array[1] = tag_name[1];
    attr_array[2] = b'f';
    attr_array[3..7].copy_from_slice(&attr.to_ne_bytes());
    7
}

#[doc = "Original `bamAttrArrayWrite` at STAR/source/BAMfunctions.cpp:118. Args: attr: char, tagName: char, attrArray: char"]
pub fn bamfunctions_l118_bamattrarraywrite(
    attr: u8,
    tag_name: &[u8],
    attr_array: &mut [u8],
) -> i32 {
    attr_array[0] = tag_name[0];
    attr_array[1] = tag_name[1];
    attr_array[2] = b'A';
    attr_array[3] = attr;
    4
}

#[doc = "Original `bamAttrArrayWrite` at STAR/source/BAMfunctions.cpp:124. Args: attr: string, tagName: char, attrArray: char"]
pub fn bamfunctions_l124_bamattrarraywrite(
    attr: &str,
    tag_name: &[u8],
    attr_array: &mut [u8],
) -> i32 {
    attr_array[0] = tag_name[0];
    attr_array[1] = tag_name[1];
    attr_array[2] = b'Z';
    attr_array[3..3 + attr.len()].copy_from_slice(attr.as_bytes());
    attr_array[3 + attr.len()] = 0;
    (3 + attr.len() + 1) as i32
}

#[doc = "Original `bamAttrArrayWrite` at STAR/source/BAMfunctions.cpp:130. Args: attr: vector<char>, tagName: char, attrArray: char"]
pub fn bamfunctions_l130_bamattrarraywrite(
    attr: &[u8],
    tag_name: &[u8],
    attr_array: &mut [u8],
) -> i32 {
    attr_array[0] = tag_name[0];
    attr_array[1] = tag_name[1];
    attr_array[2] = b'B';
    attr_array[3] = b'c';
    attr_array[4..8].copy_from_slice(&(attr.len() as i32).to_ne_bytes());
    attr_array[8..8 + attr.len()].copy_from_slice(attr);
    (8 + attr.len()) as i32
}

#[doc = "Original `bamAttrArrayWrite` at STAR/source/BAMfunctions.cpp:138. Args: attr: vector<int32>, tagName: char, attrArray: char"]
pub fn bamfunctions_l138_bamattrarraywrite(
    attr: &[i32],
    tag_name: &[u8],
    attr_array: &mut [u8],
) -> i32 {
    attr_array[0] = tag_name[0];
    attr_array[1] = tag_name[1];
    attr_array[2] = b'B';
    attr_array[3] = b'i';
    attr_array[4..8].copy_from_slice(&(attr.len() as i32).to_ne_bytes());
    for (i, value) in attr.iter().enumerate() {
        attr_array[8 + i * 4..12 + i * 4].copy_from_slice(&value.to_ne_bytes());
    }
    (8 + 4 * attr.len()) as i32
}

#[doc = "Original `bamAttrArrayWriteSAMtags` at STAR/source/BAMfunctions.cpp:147. Args: attrStr: string, attrArray: char, P: Parameters"]
pub fn bamfunctions_l147_bamattrarraywritesamtags(
    attr_str: &str,
    attr_array: &mut [u8],
    sam_attr_keep_all: bool,
    sam_attr_keep: &[u16],
) -> Result<i32, String> {
    let mut nattr = 0usize;
    for attr1 in attr_str.split('\t') {
        if attr1.is_empty() {
            continue;
        }

        let attr_bytes = attr1.as_bytes();
        if attr_bytes.len() < 5 || attr_bytes[2] != b':' || attr_bytes[4] != b':' {
            return Err(format!(
                "EXITING because of FATAL ERROR: malformed SAM attribute: {}\n",
                attr1
            ));
        }
        let tagn = u16::from_ne_bytes([attr_bytes[0], attr_bytes[1]]);
        if !sam_attr_keep_all && !sam_attr_keep.contains(&tagn) {
            continue;
        }

        match attr_bytes[3] {
            b'i' => {
                let a1 = attr1[5..].parse::<i32>().map_err(|_| {
                    format!(
                        "EXITING because of FATAL ERROR: malformed SAM integer attribute: {}\n",
                        attr1
                    )
                })?;
                nattr +=
                    bamfunctions_l106_bamattrarraywrite(a1, attr_bytes, &mut attr_array[nattr..])
                        as usize;
            }
            b'A' => {
                if attr_bytes.len() < 6 {
                    return Err(format!(
                        "EXITING because of FATAL ERROR: malformed SAM character attribute: {}\n",
                        attr1
                    ));
                }
                let a1 = attr_bytes[5];
                nattr +=
                    bamfunctions_l118_bamattrarraywrite(a1, attr_bytes, &mut attr_array[nattr..])
                        as usize;
            }
            b'Z' => {
                nattr += bamfunctions_l124_bamattrarraywrite(
                    &attr1[5..],
                    attr_bytes,
                    &mut attr_array[nattr..],
                ) as usize;
            }
            b'f' => {
                let a1 = attr1[5..].parse::<f32>().map_err(|_| {
                    format!(
                        "EXITING because of FATAL ERROR: malformed SAM float attribute: {}\n",
                        attr1
                    )
                })?;
                nattr +=
                    bamfunctions_l112_bamattrarraywrite(a1, attr_bytes, &mut attr_array[nattr..])
                        as usize;
            }
            _ => {}
        }
    }

    Ok(nattr as i32)
}

// ---------------------------------------------------------------------------
// Growable attribute writers. Same byte layout as the fixed-buffer writers
// above (and as STAR's bamAttrArrayWrite*), but append to a Vec so that large
// attribute sets (e.g. tags kept from SAM input) cannot overflow a buffer.

#[doc = "Original `bamAttrArrayWriteInt` template at STAR/source/BAMfunctions.h:44. Picks the smallest BAM integer type (c/C/s/S/i/I) for the value, like samtools."]
pub fn bam_attr_push_int(out: &mut Vec<u8>, x: i64, tag_name: &[u8]) -> Result<(), String> {
    out.push(tag_name[0]);
    out.push(tag_name[1]);
    if x < 0 {
        if x >= -127 {
            out.push(b'c');
            out.push(x as i8 as u8);
        } else if x >= -32767 {
            out.push(b's');
            out.extend_from_slice(&(x as i16).to_le_bytes());
        } else if x >= -2147483647 {
            out.push(b'i');
            out.extend_from_slice(&(x as i32).to_le_bytes());
        } else {
            // STAR-DEVIATION: upstream's range check sits after an early
            // `return` in the macro (dead code) and truncates silently; we
            // raise the error upstream evidently intended.
            return Err(format!(
                "EXITING because of FATAL BUG: integer out of range for BAM conversion: {}\nSOLUTION: contact Alex Dobin at dobin@cshl.edu\n",
                x
            ));
        }
    } else if x <= 255 {
        out.push(b'C');
        out.push(x as u8);
    } else if x <= 65535 {
        out.push(b'S');
        out.extend_from_slice(&(x as u16).to_le_bytes());
    } else if x <= 4294967295 {
        out.push(b'I');
        out.extend_from_slice(&(x as u32).to_le_bytes());
    } else {
        return Err(format!(
            "EXITING because of FATAL BUG: integer out of range for BAM conversion: {}\nSOLUTION: contact Alex Dobin at dobin@cshl.edu\n",
            x
        ));
    }
    Ok(())
}

#[doc = "Growable version of `bamAttrArrayWrite(int32)` (BAMfunctions.cpp:106): always type 'i'."]
pub fn bam_attr_push_i32(out: &mut Vec<u8>, x: i32, tag_name: &[u8]) {
    out.extend_from_slice(&[tag_name[0], tag_name[1], b'i']);
    out.extend_from_slice(&x.to_le_bytes());
}

#[doc = "Growable version of `bamAttrArrayWrite(float)` (BAMfunctions.cpp:112)."]
pub fn bam_attr_push_f32(out: &mut Vec<u8>, x: f32, tag_name: &[u8]) {
    out.extend_from_slice(&[tag_name[0], tag_name[1], b'f']);
    out.extend_from_slice(&x.to_le_bytes());
}

#[doc = "Growable version of `bamAttrArrayWrite(char)` (BAMfunctions.cpp:118)."]
pub fn bam_attr_push_char(out: &mut Vec<u8>, x: u8, tag_name: &[u8]) {
    out.extend_from_slice(&[tag_name[0], tag_name[1], b'A', x]);
}

#[doc = "Growable version of `bamAttrArrayWrite(string)` (BAMfunctions.cpp:124)."]
pub fn bam_attr_push_str(out: &mut Vec<u8>, x: &[u8], tag_name: &[u8]) {
    out.extend_from_slice(&[tag_name[0], tag_name[1], b'Z']);
    out.extend_from_slice(x);
    out.push(0);
}

#[doc = "Growable version of `bamAttrArrayWrite(vector<char>)` (BAMfunctions.cpp:130)."]
pub fn bam_attr_push_bc(out: &mut Vec<u8>, x: &[u8], tag_name: &[u8]) {
    out.extend_from_slice(&[tag_name[0], tag_name[1], b'B', b'c']);
    out.extend_from_slice(&(x.len() as i32).to_le_bytes());
    out.extend_from_slice(x);
}

#[doc = "Growable version of `bamAttrArrayWrite(vector<int32>)` (BAMfunctions.cpp:138)."]
pub fn bam_attr_push_bi(out: &mut Vec<u8>, x: &[i32], tag_name: &[u8]) {
    out.extend_from_slice(&[tag_name[0], tag_name[1], b'B', b'i']);
    out.extend_from_slice(&(x.len() as i32).to_le_bytes());
    for v in x {
        out.extend_from_slice(&v.to_le_bytes());
    }
}

#[doc = "Growable version of `bamAttrArrayWriteSAMtags` (BAMfunctions.cpp:147)."]
pub fn bam_attr_push_sam_tags(
    out: &mut Vec<u8>,
    attr_str: &str,
    sam_attr_keep_all: bool,
    sam_attr_keep: &[u16],
) -> Result<(), String> {
    let mut tmp = vec![0u8; attr_str.len() * 2 + 16];
    let n = bamfunctions_l147_bamattrarraywritesamtags(
        attr_str,
        &mut tmp,
        sam_attr_keep_all,
        sam_attr_keep,
    )?;
    out.extend_from_slice(&tmp[..n as usize]);
    Ok(())
}

// ---------------------------------------------------------------------------
// BGZF output (htslib bgzf_write/bgzf_flush/bgzf_close semantics).

/// htslib BGZF_BLOCK_SIZE: uncompressed bytes per BGZF block.
pub const BGZF_BLOCK_SIZE: usize = 0xff00;

/// zlib level used by htslib for STAR's `bgzf_open(..., "w"+to_string(outBAMcompression))`.
///
/// htslib `mode2level` takes the first decimal digit in the mode string, so
/// "w-1" (the default) gives level 1, "w10" gives level 1, "w0" level 0, and
/// "w-5" level 5. (`bgzf_write_init` maps negative levels to
/// Z_DEFAULT_COMPRESSION, which cannot happen here since a digit always exists.)
pub fn bgzf_level_from_out_bam_compression(out_bam_compression: i32) -> u32 {
    out_bam_compression
        .to_string()
        .bytes()
        .find(u8::is_ascii_digit)
        .map(|d| (d - b'0') as u32)
        .unwrap_or(6)
}

/// Length of the BAM header (magic, text, references) at the start of `bam`,
/// or 0 if `bam` does not start with a complete BAM header.
pub fn bam_header_len(bam: &[u8]) -> usize {
    let rd = |p: usize| -> Option<i32> {
        bam.get(p..p + 4)
            .map(|b| i32::from_le_bytes(b.try_into().unwrap()))
    };
    if bam.len() < 12 || &bam[0..4] != b"BAM\x01" {
        return 0;
    }
    let Some(l_text) = rd(4).filter(|v| *v >= 0) else {
        return 0;
    };
    let mut p = 8usize + l_text as usize;
    let Some(n_ref) = rd(p).filter(|v| *v >= 0) else {
        return 0;
    };
    p += 4;
    for _ in 0..n_ref {
        let Some(l_name) = rd(p).filter(|v| *v >= 0) else {
            return 0;
        };
        p += 4 + l_name as usize + 4;
        if p > bam.len() {
            return 0;
        }
    }
    p
}

/// The standard 28-byte BGZF end-of-file marker. htslib's bgzf_close sets
/// `compress_level = -1` before deflating the empty block, so the marker is the
/// same whatever `--outBAMcompression` is (also level 0); htslib's
/// bgzf_check_EOF compares these bytes exactly.
pub const BGZF_EOF: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43, 0x02,
    0x00, 0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
];

pub fn bgzf_write_block(out: &mut Vec<u8>, payload: &[u8], level: u32) -> Result<(), String> {
    use std::io::Write;
    let mut encoder =
        flate2::write::DeflateEncoder::new(Vec::new(), flate2::Compression::new(level));
    encoder.write_all(payload).map_err(|e| e.to_string())?;
    let compressed = encoder.finish().map_err(|e| e.to_string())?;
    let block_size = 18 + compressed.len() + 8;
    if block_size > 65_536 {
        return Err("BGZF block exceeds 64KB".to_string());
    }
    out.extend_from_slice(&[0x1f, 0x8b, 8, 4, 0, 0, 0, 0, 0, 255]);
    out.extend_from_slice(&6u16.to_le_bytes());
    out.extend_from_slice(b"BC");
    out.extend_from_slice(&2u16.to_le_bytes());
    out.extend_from_slice(&((block_size - 1) as u16).to_le_bytes());
    out.extend_from_slice(&compressed);
    out.extend_from_slice(&crc32fast::hash(payload).to_le_bytes());
    out.extend_from_slice(&(payload.len() as u32).to_le_bytes());
    Ok(())
}

/// Write `data` as BGZF blocks of at most BGZF_BLOCK_SIZE bytes (a final
/// partial block = bgzf_flush).
pub fn bgzf_write_segment(out: &mut Vec<u8>, data: &[u8], level: u32) -> Result<(), String> {
    let mut start = 0usize;
    while start < data.len() {
        let mut end = (start + BGZF_BLOCK_SIZE).min(data.len());
        loop {
            let before = out.len();
            match bgzf_write_block(out, &data[start..end], level) {
                Ok(()) => break,
                Err(_) if end > start + 1 => {
                    // cannot happen with zlib-compatible deflate (htslib
                    // asserts compressBound(BGZF_BLOCK_SIZE) fits), keep safe
                    out.truncate(before);
                    end = start + (end - start) / 2;
                }
                Err(err) => return Err(err),
            }
        }
        start = end;
    }
    Ok(())
}

/// BGZF-compress a complete BAM byte stream the way STAR writes it with
/// htslib: the header (outBAMwriteHeader ends with bgzf_flush) goes into its
/// own block(s), records follow in full BGZF_BLOCK_SIZE blocks, and
/// bgzf_close appends the empty EOF block. The compression level follows
/// `--outBAMcompression` via htslib's mode2level.
pub fn bgzf_compress_bam(bam: &[u8], out_bam_compression: i32) -> Result<Vec<u8>, String> {
    let level = bgzf_level_from_out_bam_compression(out_bam_compression);
    let header_len = bam_header_len(bam);
    let mut out = Vec::with_capacity(bam.len() / 3 + 64);
    bgzf_write_segment(&mut out, &bam[..header_len], level)?;
    bgzf_write_segment(&mut out, &bam[header_len..], level)?;
    out.extend_from_slice(&BGZF_EOF);
    Ok(out)
}

/// Decompressing reader over a BGZF file, one block at a time (the
/// inputAlignmentsFromBAM input; upstream: bgzf_read). Malformed blocks give
/// an `io::Error` whose message is the fatal error text.
pub struct BgzfBlockReader<R: std::io::Read> {
    inner: R,
    file_name: String,
    block: Vec<u8>,
    compressed: Vec<u8>,
    pos: usize,
    eof: bool,
}

impl<R: std::io::Read> BgzfBlockReader<R> {
    pub fn new(inner: R, file_name: &str) -> BgzfBlockReader<R> {
        BgzfBlockReader {
            inner,
            file_name: file_name.to_string(),
            block: Vec::new(),
            compressed: Vec::new(),
            pos: 0,
            eof: false,
        }
    }

    fn fail(&self, what: &str) -> std::io::Error {
        std::io::Error::other(format!(
            "EXITING because of fatal ERROR: {} --inputBAMfile {}\n",
            what, self.file_name
        ))
    }

    /// Read up to `buf.len()` bytes; returns the number read (short at EOF).
    fn read_full(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        let mut got = 0usize;
        while got < buf.len() {
            match self.inner.read(&mut buf[got..]) {
                Ok(0) => break,
                Ok(n) => got += n,
                Err(err) if err.kind() == std::io::ErrorKind::Interrupted => {}
                Err(err) => return Err(err),
            }
        }
        Ok(got)
    }

    /// Load and inflate the next block; false at the end of the file.
    fn next_block(&mut self) -> std::io::Result<bool> {
        let mut head = [0u8; 12];
        let got = self.read_full(&mut head)?;
        if got == 0 {
            return Ok(false);
        }
        if got < 12 || head[0] != 0x1f || head[1] != 0x8b || head[2] != 8 || head[3] & 4 == 0 {
            return Err(self.fail("could not read BAM header from"));
        }
        let flags = head[3];
        let xlen = u16::from_le_bytes([head[10], head[11]]) as usize;
        let mut extra = vec![0u8; xlen];
        if self.read_full(&mut extra)? < xlen {
            return Err(self.fail("truncated BAM header in"));
        }
        let mut bsize = None;
        let mut extra_pos = 0usize;
        while extra_pos + 4 <= xlen {
            let slen = u16::from_le_bytes([extra[extra_pos + 2], extra[extra_pos + 3]]) as usize;
            let si = (extra[extra_pos], extra[extra_pos + 1]);
            extra_pos += 4;
            if extra_pos + slen > xlen {
                return Err(self.fail("truncated BAM header in"));
            }
            if si == (b'B', b'C') && slen == 2 {
                bsize = Some(u16::from_le_bytes([extra[extra_pos], extra[extra_pos + 1]]) as usize);
            }
            extra_pos += slen;
        }
        let Some(bsize) = bsize else {
            return Err(self.fail("could not read BAM header from"));
        };
        let block_size = bsize + 1;
        if block_size < 26 || block_size < 12 + xlen + 8 {
            return Err(self.fail("truncated BAM record in"));
        }
        let rest = block_size - 12 - xlen;
        self.compressed.resize(rest, 0);
        let mut compressed = std::mem::take(&mut self.compressed);
        let got = self.read_full(&mut compressed)?;
        if got < rest {
            self.compressed = compressed;
            return Err(self.fail("truncated BAM record in"));
        }
        let data_end = rest - 8;
        let mut start = 0usize;
        for flag in [8u8, 16u8] {
            if flags & flag != 0 {
                while start < data_end && compressed[start] != 0 {
                    start += 1;
                }
                start += usize::from(start < data_end);
            }
        }
        if flags & 2 != 0 {
            start += 2;
        }
        if start > data_end {
            self.compressed = compressed;
            return Err(self.fail("malformed BAM record in"));
        }
        self.block.clear();
        self.pos = 0;
        let res = std::io::Read::read_to_end(
            &mut flate2::read::DeflateDecoder::new(&compressed[start..data_end]),
            &mut self.block,
        );
        self.compressed = compressed;
        if res.is_err() {
            return Err(self.fail("could not read BAM header from"));
        }
        Ok(true)
    }
}

impl<R: std::io::Read> std::io::Read for BgzfBlockReader<R> {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }
        while self.pos >= self.block.len() {
            if self.eof || !self.next_block()? {
                self.eof = true;
                return Ok(0);
            }
        }
        let n = (self.block.len() - self.pos).min(buf.len());
        buf[..n].copy_from_slice(&self.block[self.pos..self.pos + n]);
        self.pos += n;
        Ok(n)
    }
}

/// Open the --inputBAMfile as a decompressed BAM byte stream: BGZF/gzip
/// (detected by magic bytes) is inflated block by block, anything else is
/// read as is (an uncompressed BAM). The caller validates the BAM magic.
pub fn open_input_bam_stream(file_name: &str) -> Result<Box<dyn std::io::Read>, String> {
    let open_err = || {
        format!(
            "EXITING because of fatal ERROR: could not open --inputBAMfile {}\n",
            file_name
        )
    };
    let mut file = std::fs::File::open(file_name).map_err(|_| open_err())?;
    let mut magic = [0u8; 2];
    let mut got = 0usize;
    while got < 2 {
        match std::io::Read::read(&mut file, &mut magic[got..]) {
            Ok(0) => break,
            Ok(n) => got += n,
            Err(err) if err.kind() == std::io::ErrorKind::Interrupted => {}
            Err(_) => return Err(open_err()),
        }
    }
    let joined = std::io::Read::chain(std::io::Cursor::new(magic[..got].to_vec()), file);
    let buffered = std::io::BufReader::with_capacity(1 << 16, joined);
    if got == 2 && magic == [0x1f, 0x8b] {
        Ok(Box::new(BgzfBlockReader::new(buffered, file_name)))
    } else {
        Ok(Box::new(buffered))
    }
}
