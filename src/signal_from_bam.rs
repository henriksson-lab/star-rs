#![allow(non_snake_case)]
#![allow(non_camel_case_types)]
#![allow(unused_imports)]

use crate::*;

/// Output of signalFromBAM: the files themselves (written while computing,
/// like upstream's ofstreams) or the in-memory `files` map of the result.
enum SigOut {
    File(String, std::io::BufWriter<std::fs::File>),
    Mem(String),
}

impl SigOut {
    fn push(&mut self, text: &str) -> Result<(), String> {
        match self {
            SigOut::Mem(out) => {
                out.push_str(text);
                Ok(())
            }
            SigOut::File(name, out) => std::io::Write::write_all(out, text.as_bytes())
                .map_err(|err| sig_write_error(name, err)),
        }
    }
}

fn sig_write_error(name: &str, err: std::io::Error) -> String {
    crate::error_warning::fatal_error(
        crate::error_warning::EXIT_CODE_FILE_WRITE,
        format!(
            "EXITING because of fatal OUTPUT error: could not write to {}: {}\nSOLUTION: check that the disk is not full\n",
            name, err
        ),
    )
}

/// Source of the BAM records for signalFromBAM; `for_each` is called once
/// per pass over the BAM (two passes with --outWigNorm RPM, like upstream
/// which opens the file twice).
pub trait SignalRecordSource {
    fn for_each(
        &mut self,
        f: &mut dyn FnMut(&crate::parameters_chimeric::SignalFromBamRecord) -> Result<(), String>,
    ) -> Result<(), String>;
}

impl SignalRecordSource for &[crate::parameters_chimeric::SignalFromBamRecord] {
    fn for_each(
        &mut self,
        f: &mut dyn FnMut(&crate::parameters_chimeric::SignalFromBamRecord) -> Result<(), String>,
    ) -> Result<(), String> {
        for rec in self.iter() {
            f(rec)?;
        }
        Ok(())
    }
}

/// Records of an uncompressed BAM stream (header skipped) opened by `open`.
pub struct BamStreamSignalSource<F>
where
    F: FnMut() -> Result<Box<dyn std::io::Read>, String>,
{
    pub open: F,
    /// error text for malformed input: `bam_err(what)`
    pub bam_err: Box<dyn Fn(&str) -> String>,
}

impl<F> SignalRecordSource for BamStreamSignalSource<F>
where
    F: FnMut() -> Result<Box<dyn std::io::Read>, String>,
{
    fn for_each(
        &mut self,
        f: &mut dyn FnMut(&crate::parameters_chimeric::SignalFromBamRecord) -> Result<(), String>,
    ) -> Result<(), String> {
        let mut reader = (self.open)()?;
        bam_read_header(&mut *reader, &*self.bam_err)?;
        let mut record = Vec::new();
        while bam_read_record(&mut *reader, &mut record, &*self.bam_err)? {
            let rec = bam_record_signal_info(&record, &*self.bam_err)?;
            f(&rec)?;
        }
        Ok(())
    }
}

/// BAM header: raw bytes (magic .. references) and the reference names/lengths.
#[derive(Clone, Debug, Default)]
pub struct BamHeaderInfo {
    pub bytes: Vec<u8>,
    pub names: Vec<String>,
    pub lens: Vec<u32>,
}

/// Read exactly `buf.len()` bytes; Ok(false) on a clean EOF before the first
/// byte, Err(bam_err(short)) on a short read.
pub fn bam_read_exact(
    reader: &mut dyn std::io::Read,
    buf: &mut [u8],
    short: &str,
    bam_err: &dyn Fn(&str) -> String,
) -> Result<bool, String> {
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
}

/// Read and check the BAM header (bam_hdr_read).
pub fn bam_read_header(
    reader: &mut dyn std::io::Read,
    bam_err: &dyn Fn(&str) -> String,
) -> Result<BamHeaderInfo, String> {
    let mut header_bytes = vec![0u8; 12];
    if !bam_read_exact(reader, &mut header_bytes[..8], "could not read BAM header from", bam_err)?
        || &header_bytes[0..4] != b"BAM\x01"
    {
        return Err(bam_err("could not read BAM header from"));
    }
    let header_len_i32 = i32::from_le_bytes(header_bytes[4..8].try_into().unwrap());
    if header_len_i32 < 0 {
        return Err(bam_err("malformed BAM header in"));
    }
    let header_len = header_len_i32 as usize;
    header_bytes.resize(8 + header_len + 4, 0);
    if !bam_read_exact(reader, &mut header_bytes[8..], "truncated BAM header in", bam_err)? {
        return Err(bam_err("truncated BAM header in"));
    }
    let ref_n = i32::from_le_bytes(header_bytes[8 + header_len..].try_into().unwrap());
    if ref_n < 0 {
        return Err(bam_err("malformed BAM reference header in"));
    }
    let mut names = Vec::<String>::new();
    let mut lens = Vec::<u32>::new();
    for _ in 0..ref_n {
        let mut len4 = [0u8; 4];
        if !bam_read_exact(reader, &mut len4, "truncated BAM reference header in", bam_err)? {
            return Err(bam_err("truncated BAM reference header in"));
        }
        let name_len_i32 = i32::from_le_bytes(len4);
        if name_len_i32 <= 0 {
            return Err(bam_err("malformed BAM reference header in"));
        }
        let name_len = name_len_i32 as usize;
        let mut name_and_len = vec![0u8; name_len + 4];
        if !bam_read_exact(reader, &mut name_and_len, "truncated BAM reference header in", bam_err)? {
            return Err(bam_err("truncated BAM reference header in"));
        }
        header_bytes.extend_from_slice(&len4);
        header_bytes.extend_from_slice(&name_and_len);
        let name_bytes = &name_and_len[..name_len];
        let name_end = name_bytes
            .iter()
            .position(|byte| *byte == 0)
            .unwrap_or(name_bytes.len());
        names.push(String::from_utf8_lossy(&name_bytes[..name_end]).to_string());
        lens.push(u32::from_le_bytes(name_and_len[name_len..].try_into().unwrap()));
    }
    Ok(BamHeaderInfo {
        bytes: header_bytes,
        names,
        lens,
    })
}

/// Next BAM record (with its block_size prefix) into `record`; Ok(false) at EOF.
pub fn bam_read_record(
    reader: &mut dyn std::io::Read,
    record: &mut Vec<u8>,
    bam_err: &dyn Fn(&str) -> String,
) -> Result<bool, String> {
    let mut len4 = [0u8; 4];
    if !bam_read_exact(reader, &mut len4, "truncated BAM record in", bam_err)? {
        return Ok(false);
    }
    let block_len = i32::from_le_bytes(len4);
    if block_len < 32 {
        return Err(bam_err("malformed BAM record in"));
    }
    let record_len = 4usize
        .checked_add(block_len as usize)
        .ok_or_else(|| bam_err("malformed BAM record in"))?;
    record.clear();
    record.extend_from_slice(&len4);
    record.resize(record_len, 0);
    if !bam_read_exact(reader, &mut record[4..], "truncated BAM record in", bam_err)? {
        return Err(bam_err("truncated BAM record in"));
    }
    Ok(true)
}

/// Check a BAM record and extract what signalFromBAM uses (tid, pos, flag,
/// CIGAR, NH).
pub fn bam_record_signal_info(
    record: &[u8],
    bam_err: &dyn Fn(&str) -> String,
) -> Result<crate::parameters_chimeric::SignalFromBamRecord, String> {
    let mut bam1 = crate::bam_output::Bam1::default();
    if bamfunctions_l30_bam_read1_fromarray(record, &mut bam1) < 0 {
        return Err(bam_err("malformed BAM record in"));
    }
    let malformed = || bam_err("malformed BAM record in");
    let cigar_start = 4usize
        .checked_add(32)
        .and_then(|v| v.checked_add(bam1.core.l_qname as usize))
        .ok_or_else(malformed)?;
    let cigar_bytes = (bam1.core.n_cigar as usize)
        .checked_mul(4)
        .ok_or_else(malformed)?;
    let seq_start = cigar_start.checked_add(cigar_bytes).ok_or_else(malformed)?;
    let seq_bytes = (bam1.core.l_qseq as usize).div_ceil(2);
    let qual_start = seq_start.checked_add(seq_bytes).ok_or_else(malformed)?;
    let aux_start = qual_start
        .checked_add(bam1.core.l_qseq.max(0) as usize)
        .ok_or_else(malformed)?;
    if aux_start > record.len() {
        return Err(malformed());
    }
    let mut cigar = Vec::<u32>::with_capacity(bam1.core.n_cigar as usize);
    for ic in 0..bam1.core.n_cigar as usize {
        let start = cigar_start + ic * 4;
        if start + 4 <= record.len() {
            cigar.push(u32::from_le_bytes(record[start..start + 4].try_into().unwrap()));
        }
    }
    let mut nh = None;
    let mut aux_pos = aux_start;
    while aux_pos + 3 <= record.len() {
        let tag0 = record[aux_pos];
        let tag1 = record[aux_pos + 1];
        let type_ = record[aux_pos + 2];
        aux_pos += 3;
        let is_nh = tag0 == b'N' && tag1 == b'H';
        match type_ {
            b'c' | b'C' | b'A' => {
                if aux_pos + 1 > record.len() {
                    break;
                }
                if is_nh {
                    nh = Some(record[aux_pos] as u32);
                }
                aux_pos += 1;
            }
            b's' | b'S' => {
                if aux_pos + 2 > record.len() {
                    break;
                }
                if is_nh {
                    nh = Some(u16::from_le_bytes(record[aux_pos..aux_pos + 2].try_into().unwrap()) as u32);
                }
                aux_pos += 2;
            }
            b'i' | b'I' => {
                if aux_pos + 4 > record.len() {
                    break;
                }
                if is_nh {
                    nh = Some(u32::from_le_bytes(record[aux_pos..aux_pos + 4].try_into().unwrap()));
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
    Ok(crate::parameters_chimeric::SignalFromBamRecord {
        tid: bam1.core.tid,
        pos: bam1.core.pos.max(0) as u32,
        flag: bam1.core.flag as u16,
        cigar,
        nh,
    })
}

#[doc = "Original `signalFromBAM` at STAR/source/signalFromBAM.cpp:5. Args: bamFileName: string, sigFileName: string, P: Parameters"]
pub fn signalfrombam_l5_signalfrombam(
    sig_file_name: &str,
    p: &crate::parameters_chimeric::Parameters,
    target_names: &[String],
    target_lens: &[u32],
    records: &[crate::parameters_chimeric::SignalFromBamRecord],
) -> Result<crate::parameters_chimeric::SignalFromBamResult, String> {
    let mut source = records;
    signalfrombam_stream(sig_file_name, p, target_names, target_lens, &mut source, false)
}

/// signalFromBAM over a record source (streamed: memory is one chromosome's
/// signal array). `to_files`: write the signal files directly (the result's
/// `files` map stays empty); otherwise return their contents in `files`.
pub fn signalfrombam_stream(
    sig_file_name: &str,
    p: &crate::parameters_chimeric::Parameters,
    target_names: &[String],
    target_lens: &[u32],
    source: &mut dyn SignalRecordSource,
    to_files: bool,
) -> Result<crate::parameters_chimeric::SignalFromBamResult, String> {
    // STAR-DEVIATION: upstream indexes target_name/target_len and the signal
    // array without checks (UB for a malformed BAM); here a reference id
    // outside the header or a position outside the chromosome is an error.
    let target_name = |tid: i32| -> Result<&String, String> {
        usize::try_from(tid)
            .ok()
            .and_then(|t| target_names.get(t))
            .ok_or_else(|| {
                format!(
                    "EXITING because of fatal INPUT FILE error: BAM record reference id {tid} is not in the BAM header ({} references)\n",
                    target_names.len()
                )
            })
    };
    let mut n_mult = 0.0_f64;
    let mut n_uniq = 0.0_f64;
    let prefix = if p.out_wig_references_prefix.is_empty() {
        "-"
    } else {
        p.out_wig_references_prefix.as_str()
    };

    if p.out_wig_flags.norm == 1 {
        source.for_each(&mut |rec| {
            if rec.tid < 0 {
                return Ok(());
            }
            if prefix != "-" && !target_name(rec.tid)?.starts_with(prefix) {
                return Ok(());
            }
            if let Some(nh) = rec.nh {
                if nh == 1 {
                    n_uniq += 1.0;
                } else if nh > 1 {
                    n_mult += 1.0 / nh as f64;
                }
            }
            Ok(())
        })?;
    }

    let sig_n = if p.out_wig_flags.strand { 4 } else { 2 };
    let mut sig_out_file_names = Vec::with_capacity(sig_n as usize);
    sig_out_file_names.push(format!("{sig_file_name}.Unique.str1.out"));
    sig_out_file_names.push(format!("{sig_file_name}.UniqueMultiple.str1.out"));
    if p.out_wig_flags.strand {
        sig_out_file_names.push(format!("{sig_file_name}.Unique.str2.out"));
        sig_out_file_names.push(format!("{sig_file_name}.UniqueMultiple.str2.out"));
    }
    for name in &mut sig_out_file_names {
        name.push_str(if p.out_wig_flags.format == 0 {
            ".bg"
        } else {
            ".wig"
        });
    }

    let mut norm_factor = vec![1.0_f64; sig_n as usize];
    if p.out_wig_flags.norm == 1 {
        norm_factor[0] = 1.0e6 / n_uniq;
        norm_factor[1] = 1.0e6 / (n_uniq + n_mult);
    }
    if p.out_wig_flags.strand {
        norm_factor[2] = norm_factor[0];
        norm_factor[3] = norm_factor[1];
    }

    let mut outs = Vec::<SigOut>::with_capacity(sig_out_file_names.len());
    for name in &sig_out_file_names {
        if to_files {
            let file = std::fs::File::create(name).map_err(|err| {
                crate::error_warning::fatal_error(
                    crate::error_warning::EXIT_CODE_FILE_OPEN,
                    format!(
                        "EXITING because of fatal OUTPUT FILE error: could not create output file {}: {}\nSOLUTION: check that the path exists and you have write permission for this file.\n",
                        name, err
                    ),
                )
            })?;
            outs.push(SigOut::File(name.clone(), std::io::BufWriter::with_capacity(1 << 16, file)));
        } else {
            outs.push(SigOut::Mem(String::new()));
        }
    }

    let mut i_chr = -999_i32;
    let mut sig_all = Vec::<f64>::new();
    let mut chr_len = 0_u64;
    let sig_n_us = sig_n as usize;
    let past_end = || {
        "BUG: alignment extends past chromosome in signalFromBAM.cpp\n".to_string()
    };
    // sigAll[aG*sigN+off+2*iStrand] with aG checked against chrLen
    let sig_index = |a_g: u64, off: usize, i_strand: u32, chr_len: u64| -> Result<usize, String> {
        if a_g >= chr_len {
            return Err(past_end());
        }
        Ok(a_g as usize * sig_n_us + off + 2 * i_strand as usize)
    };

    let mut step = |rec_opt: Option<&crate::parameters_chimeric::SignalFromBamRecord>| -> Result<(), String> {
        let bam_bytes_negative = rec_opt.is_none();
        let rec_tid = rec_opt.map(|rec| rec.tid).unwrap_or(i_chr);
        if rec_tid != i_chr || bam_bytes_negative {
            if i_chr != -999 {
                let chr_name = target_name(i_chr)?;
                for is in 0..sig_n as usize {
                    let out = &mut outs[is];
                    if p.out_wig_flags.format == 1 {
                        out.push(&format!("variableStep chrom={chr_name}\n"))?;
                    }
                    let mut prev_sig = 0.0_f64;
                    for ig in 0..chr_len as usize {
                        let new_sig = sig_all[sig_n as usize * ig + is];
                        if p.out_wig_flags.format == 0 {
                            if new_sig != prev_sig {
                                if prev_sig != 0.0 {
                                    if p.out_wig_flags.norm == 1 {
                                        out.push(&format!(
                                            "{}\t{:.5}\n",
                                            ig,
                                            prev_sig * norm_factor[is]
                                        ))?;
                                    } else {
                                        // C++ default ostream format (6 significant digits)
                                        out.push(&format!(
                                            "{}\t{}\n",
                                            ig,
                                            crate::parameter_info::format_cpp_double(
                                                prev_sig * norm_factor[is]
                                            )
                                        ))?;
                                    }
                                }
                                if new_sig != 0.0 {
                                    out.push(&format!("{chr_name}\t{ig}\t"))?;
                                }
                                prev_sig = new_sig;
                            }
                        } else if p.out_wig_flags.format == 1 && new_sig != 0.0 {
                            if p.out_wig_flags.norm == 1 {
                                out.push(&format!(
                                    "{}\t{:.5}\n",
                                    ig + 1,
                                    new_sig * norm_factor[is]
                                ))?;
                            } else {
                                out.push(&format!(
                                    "{}\t{}\n",
                                    ig + 1,
                                    crate::parameter_info::format_cpp_double(
                                        new_sig * norm_factor[is]
                                    )
                                ))?;
                            }
                        }
                    }
                }
            }
            if bam_bytes_negative {
                return Ok(());
            }

            let Some(rec) = rec_opt else { return Ok(()) };
            i_chr = rec.tid;
            if i_chr == -1 || (prefix != "-" && !target_name(rec.tid)?.starts_with(prefix)) {
                i_chr = -999;
                return Ok(());
            }
            target_name(rec.tid)?;
            let target_len = target_lens.get(rec.tid as usize).copied().ok_or_else(|| {
                format!(
                    "EXITING because of fatal INPUT FILE error: BAM record reference id {} has no length in the BAM header\n",
                    rec.tid
                )
            })?;
            chr_len = target_len as u64 + 1;
            sig_all = vec![0.0; sig_n_us * chr_len as usize];
        }

        let Some(rec) = rec_opt else { return Ok(()) };
        if (rec.flag & 0x400) > 0 {
            return Ok(());
        }
        let a_nh = rec.nh.unwrap_or(1);
        if a_nh == 0 {
            return Ok(());
        }
        let mut a_g = rec.pos as u64;
        let mut i_strand = 0_u32;
        if p.out_wig_flags.strand {
            i_strand = u32::from(((rec.flag & 0x10) > 0) == ((rec.flag & 0x80) == 0));
        }

        if p.out_wig_flags.type_ == 1 {
            if (rec.flag & 0x80) > 0 {
                return Ok(());
            }
            if i_strand == 0 {
                if a_nh == 1 {
                    sig_all[sig_index(a_g, 0, i_strand, chr_len)?] += 1.0;
                }
                sig_all[sig_index(a_g, 1, i_strand, chr_len)?] += 1.0 / a_nh as f64;
                return Ok(());
            }
        }

        for &cig in &rec.cigar {
            let cig_op = cig & 0xf;
            let cig_l = cig >> 4;
            match cig_op {
                BAM_CIGAR_D | BAM_CIGAR_N => {
                    a_g += cig_l as u64;
                }
                BAM_CIGAR_M => {
                    if p.out_wig_flags.type_ == 0
                        || (p.out_wig_flags.type_ == 2 && (rec.flag & 0x80) > 0)
                    {
                        for _ in 0..cig_l {
                            if a_nh == 1 {
                                sig_all[sig_index(a_g, 0, i_strand, chr_len)?] += 1.0;
                            }
                            sig_all[sig_index(a_g, 1, i_strand, chr_len)?] += 1.0 / a_nh as f64;
                            a_g += 1;
                        }
                    } else {
                        a_g += cig_l as u64;
                    }
                }
                _ => {}
            }
        }
        if p.out_wig_flags.type_ == 1 {
            // a_g == 0 (no M/D/N operations at position 0): upstream writes
            // sigAll[-sigN..]; checked here
            a_g = a_g.checked_sub(1).ok_or_else(past_end)?;
            if a_nh == 1 {
                sig_all[sig_index(a_g, 0, i_strand, chr_len)?] += 1.0;
            }
            sig_all[sig_index(a_g, 1, i_strand, chr_len)?] += 1.0 / a_nh as f64;
        }
        Ok(())
    };
    source.for_each(&mut |rec| step(Some(rec)))?;
    step(None)?;

    let mut files = std::collections::BTreeMap::<String, String>::new();
    for (name, out) in sig_out_file_names.iter().zip(outs) {
        match out {
            SigOut::Mem(text) => {
                files.insert(name.clone(), text);
            }
            SigOut::File(name, mut out) => {
                std::io::Write::flush(&mut out).map_err(|err| sig_write_error(&name, err))?;
            }
        }
    }
    Ok(crate::parameters_chimeric::SignalFromBamResult {
        files,
        n_unique: n_uniq,
        n_multiple: n_mult,
    })
}
