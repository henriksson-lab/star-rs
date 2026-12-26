#![allow(non_snake_case)]
#![allow(non_camel_case_types)]
#![allow(unused_imports)]

use crate::*;

#[doc = "Original `signalFromBAM` at STAR/source/signalFromBAM.cpp:5. Args: bamFileName: string, sigFileName: string, P: Parameters"]
pub fn signalfrombam_l5_signalfrombam(
    sig_file_name: &str,
    p: &crate::parameters_chimeric::Parameters,
    target_names: &[String],
    target_lens: &[u32],
    records: &[crate::parameters_chimeric::SignalFromBamRecord],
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
        for rec in records {
            if rec.tid < 0 {
                continue;
            }
            if prefix != "-" && !target_name(rec.tid)?.starts_with(prefix) {
                continue;
            }
            if let Some(nh) = rec.nh {
                if nh == 1 {
                    n_uniq += 1.0;
                } else if nh > 1 {
                    n_mult += 1.0 / nh as f64;
                }
            }
        }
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

    let mut files = std::collections::BTreeMap::<String, String>::new();
    for name in &sig_out_file_names {
        files.insert(name.clone(), String::new());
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

    for rec_opt in records.iter().map(Some).chain(std::iter::once(None)) {
        let bam_bytes_negative = rec_opt.is_none();
        let rec_tid = rec_opt.map(|rec| rec.tid).unwrap_or(i_chr);
        if rec_tid != i_chr || bam_bytes_negative {
            if i_chr != -999 {
                let chr_name = target_name(i_chr)?;
                for is in 0..sig_n as usize {
                    let Some(out) = files.get_mut(&sig_out_file_names[is]) else {
                        continue;
                    };
                    if p.out_wig_flags.format == 1 {
                        out.push_str(&format!("variableStep chrom={chr_name}\n"));
                    }
                    let mut prev_sig = 0.0_f64;
                    for ig in 0..chr_len as usize {
                        let new_sig = sig_all[sig_n as usize * ig + is];
                        if p.out_wig_flags.format == 0 {
                            if new_sig != prev_sig {
                                if prev_sig != 0.0 {
                                    if p.out_wig_flags.norm == 1 {
                                        out.push_str(&format!(
                                            "{}\t{:.5}\n",
                                            ig,
                                            prev_sig * norm_factor[is]
                                        ));
                                    } else {
                                        out.push_str(&format!(
                                            "{}\t{}\n",
                                            ig,
                                            prev_sig * norm_factor[is]
                                        ));
                                    }
                                }
                                if new_sig != 0.0 {
                                    out.push_str(&format!("{chr_name}\t{ig}\t"));
                                }
                                prev_sig = new_sig;
                            }
                        } else if p.out_wig_flags.format == 1 && new_sig != 0.0 {
                            if p.out_wig_flags.norm == 1 {
                                out.push_str(&format!(
                                    "{}\t{:.5}\n",
                                    ig + 1,
                                    new_sig * norm_factor[is]
                                ));
                            } else {
                                out.push_str(&format!(
                                    "{}\t{}\n",
                                    ig + 1,
                                    new_sig * norm_factor[is]
                                ));
                            }
                        }
                    }
                }
            }
            if bam_bytes_negative {
                break;
            }

            let Some(rec) = rec_opt else { break };
            i_chr = rec.tid;
            if i_chr == -1 || (prefix != "-" && !target_name(rec.tid)?.starts_with(prefix)) {
                i_chr = -999;
                continue;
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

        let Some(rec) = rec_opt else { break };
        if (rec.flag & 0x400) > 0 {
            continue;
        }
        let a_nh = rec.nh.unwrap_or(1);
        if a_nh == 0 {
            continue;
        }
        let mut a_g = rec.pos as u64;
        let mut i_strand = 0_u32;
        if p.out_wig_flags.strand {
            i_strand = u32::from(((rec.flag & 0x10) > 0) == ((rec.flag & 0x80) == 0));
        }

        if p.out_wig_flags.type_ == 1 {
            if (rec.flag & 0x80) > 0 {
                continue;
            }
            if i_strand == 0 {
                if a_nh == 1 {
                    sig_all[sig_index(a_g, 0, i_strand, chr_len)?] += 1.0;
                }
                sig_all[sig_index(a_g, 1, i_strand, chr_len)?] += 1.0 / a_nh as f64;
                continue;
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
    }

    Ok(crate::parameters_chimeric::SignalFromBamResult {
        files,
        n_unique: n_uniq,
        n_multiple: n_mult,
    })
}
