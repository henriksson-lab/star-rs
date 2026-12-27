#![allow(non_snake_case)]
#![allow(non_camel_case_types)]
#![allow(unused_imports)]
use crate::io_utils::CWhitespace;

use crate::*;

#[doc = "Original class `SNP` at STAR/source/Variation.h:15."]
#[derive(Clone, Debug, Default, PartialEq)]
pub struct SNP {
    pub n: u32,
    pub loci: Vec<u64>,
    pub loci_v: Vec<u64>,
    pub nt: Vec<[u8; 3]>,
}

#[doc = "Original class `Variation` at STAR/source/Variation.h:30."]
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Variation {
    pub yes: bool,
    pub snp: SNP,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct VariantInfo {
    pub pos: u64,
    pub len: i32,
    pub seq: [String; 2],
}

#[doc = "Original `Variation::Variation` at STAR/source/Variation.cpp:8. Args: Pin: Parameters, chrStartIn: vector <uint>, chrNameIndexIn: map <string,uint>, yesVar: bool"]
pub fn variation_l8_variation_variation(yes_var: bool) -> crate::variation::Variation {
    crate::variation::Variation {
        yes: yes_var,
        ..Default::default()
    }
}

/// C `atoi` on the bytes starting at `s`: optional whitespace and sign, then
/// decimal digits; 0 when no digits.
fn c_atoi(s: &[u8]) -> i64 {
    let mut i = 0;
    while i < s.len() && (s[i] == b' ' || (b'\t'..=b'\r').contains(&s[i])) {
        i += 1;
    }
    let mut neg = false;
    if i < s.len() && (s[i] == b'+' || s[i] == b'-') {
        neg = s[i] == b'-';
        i += 1;
    }
    let mut v: i64 = 0;
    while i < s.len() && s[i].is_ascii_digit() {
        v = v.saturating_mul(10).saturating_add((s[i] - b'0') as i64);
        i += 1;
    }
    if neg {
        -v
    } else {
        v
    }
}

/// `splitString` (serviceFuns.cpp:167): std::getline pieces, i.e. no
/// trailing empty piece; returns the pieces and the maximum piece length.
fn split_string_getline(s: &str, delim: char) -> (Vec<&str>, usize) {
    let mut elems: Vec<&str> = s.split(delim).collect();
    if s.is_empty() || s.ends_with(delim) {
        elems.pop();
    }
    let max_l = elems.iter().map(|e| e.len()).max().unwrap_or(0);
    (elems, max_l)
}

#[doc = "Original `scanVCF` at STAR/source/Variation.cpp:23. Args: vcf: ifstream, P: Parameters, snp: SNP, chrStart: vector <uint>, chrNameIndex: map <string,uint>"]
pub fn variation_l23_scanvcf(
    vcf: &str,
    snp: &mut crate::variation::SNP,
    chr_start: &[u64],
    chr_name_index: &std::collections::BTreeMap<String, u64>,
    hetero_only: bool,
) -> Result<u32, String> {
    let mut log = String::new();
    variation_scanvcf_with_log(vcf, "-", snp, chr_start, chr_name_index, hetero_only, &mut log)
}

/// `scanVCF` with the Log.out warnings written to `log_main`.
///
/// Lines are parsed one at a time. Upstream reads whitespace-separated
/// tokens across line ends, so a data line without the 10th (sample) column
/// takes the next line's first token as its genotype and swallows that line;
/// here such a line has an empty genotype ("undefined genotype", skipped).
pub fn variation_scanvcf_with_log(
    vcf: &str,
    vcf_file_name: &str,
    snp: &mut crate::variation::SNP,
    chr_start: &[u64],
    chr_name_index: &std::collections::BTreeMap<String, u64>,
    hetero_only: bool,
    log_main: &mut String,
) -> Result<u32, String> {
    snp.n = 0;
    snp.loci_v.clear();
    snp.nt.clear();
    let mut n_homoz = 0u32;

    let mut nlines = 0u64;
    for (line_no0, line) in vcf.lines().enumerate() {
        let line_no = line_no0 + 1;
        let mut fields = line.split_c_whitespace();
        let Some(chr) = fields.next() else {
            // upstream skips whitespace (empty lines) without counting a line
            continue;
        };
        nlines += 1;
        if chr.starts_with('#') {
            continue;
        }

        let pos = fields
            .next()
            .ok_or_else(|| format!("Malformed VCF line {line_no}: missing POS field"))?
            .parse::<u64>()
            .map_err(|_| format!("Malformed VCF line {line_no}: invalid POS field"))?;
        let _id = fields
            .next()
            .ok_or_else(|| format!("Malformed VCF line {line_no}: missing ID field"))?;
        let ref_ = fields
            .next()
            .ok_or_else(|| format!("Malformed VCF line {line_no}: missing REF field"))?;
        let alt = fields
            .next()
            .ok_or_else(|| format!("Malformed VCF line {line_no}: missing ALT field"))?;
        // QUAL FILTER INFO FORMAT and the sample column are optional here
        let _qual = fields.next();
        let _filter = fields.next();
        let _info = fields.next();
        let _format = fields.next();
        let sample = fields.next().unwrap_or("").as_bytes();

        let (mut alt_v, max_alt_len) = split_string_getline(alt, ',');
        if !(ref_.len() == 1 && max_alt_len == 1) {
            continue;
        }
        alt_v.insert(0, ref_);
        let ref0 = ref_.as_bytes()[0];
        let allele = |s: &[u8]| -> Result<u8, String> {
            let ia = c_atoi(s);
            let a = usize::try_from(ia)
                .ok()
                .and_then(|ia| alt_v.get(ia))
                .ok_or_else(|| {
                    format!(
                        "EXITING because of FATAL INPUT FILE ERROR: genotype allele index is outside REF/ALT alleles in VCF file {vcf_file_name} line {line_no}\nSOLUTION: check formatting of the VCF file\n"
                    )
                })?;
            a.as_bytes().first().copied().ok_or_else(|| {
                format!(
                    "EXITING because of FATAL INPUT FILE ERROR: empty ALT allele in VCF file {vcf_file_name} line {line_no}\nSOLUTION: check formatting of the VCF file\n"
                )
            })
        };

        let Some(&chr_index) = chr_name_index.get(chr) else {
            log_main.push_str(&format!(
                "WARNING: while processing varVCFfile file={vcf_file_name}: chromosome '{chr}' not found in Genome fasta file\n"
            ));
            continue;
        };
        if sample.len() < 3 {
            continue; // undefined genotype
        } else if sample.len() > 3 && sample[3] != b':' {
            log_main.push_str(&format!(
                "WARNING: while processing varVCFfile file={vcf_file_name}: more than 2 alleles per sample for line number {nlines}\n"
            ));
            continue;
        } else if sample[0] == b'0' && sample[2] == b'0' {
            continue;
        }
        let a0 = allele(sample)?;
        let a1 = allele(&sample[2..])?;
        if a0 == ref0 && a1 == ref0 {
            continue;
        } else if hetero_only && sample[0] == sample[2] {
            n_homoz += 1;
            continue;
        }

        let nt1 = [
            sequencefuns_l195_convertnt01234(ref0),
            sequencefuns_l195_convertnt01234(a0),
            sequencefuns_l195_convertnt01234(a1),
        ];
        if nt1[0] < 4 && nt1[1] < 4 && nt1[2] < 4 {
            let Some(chr_start_value) = chr_start.get(chr_index as usize) else {
                return Err(format!(
                    "Malformed VCF line {line_no}: chromosome index is outside chrStart"
                ));
            };
            // upstream: pos-1+chrStart in uint arithmetic
            snp.loci_v
                .push(pos.wrapping_sub(1).wrapping_add(*chr_start_value));
            snp.nt.push(nt1);
            snp.n += 1;
        }
    }

    if n_homoz > 0 {
        log_main.push_str(&format!(
            "WARNING: while processing varVCFfile file={vcf_file_name}: found {n_homoz} homozygous SNPs, they will NOT be used.\n"
        ));
    }

    Ok(n_homoz)
}

#[doc = "Original `Variation::loadVCF` at STAR/source/Variation.cpp:81. Args: fileIn: string"]
pub fn variation_l81_variation_loadvcf(
    variation: &mut crate::variation::Variation,
    vcf: &str,
    chr_start: &[u64],
    chr_name_index: &std::collections::BTreeMap<String, u64>,
    hetero_only: bool,
) -> Result<u32, String> {
    let mut log = String::new();
    variation_loadvcf_with_log(variation, vcf, "-", chr_start, chr_name_index, hetero_only, &mut log)
}

/// `Variation::loadVCF` after the file has been read, with the Log.out lines
/// written to `log_main` (the time-stamped lines are written by the caller).
pub fn variation_loadvcf_with_log(
    variation: &mut crate::variation::Variation,
    vcf: &str,
    vcf_file_name: &str,
    chr_start: &[u64],
    chr_name_index: &std::collections::BTreeMap<String, u64>,
    hetero_only: bool,
    log_main: &mut String,
) -> Result<u32, String> {
    let n_homoz = variation_scanvcf_with_log(
        vcf,
        vcf_file_name,
        &mut variation.snp,
        chr_start,
        chr_name_index,
        hetero_only,
        log_main,
    )?;

    variation.snp.loci = std::mem::take(&mut variation.snp.loci_v);

    log_main.push_str(&format!(
        "{} ..... Loaded VCF data, found {} SNPs\n",
        timefunctions_l4_timemonthdaytime(),
        variation.snp.n
    ));
    if variation.snp.n == 0 {
        return Err(format!(
            "EXITING because of FATAL INPUT FILE ERROR: could not find any SNPs in VCF file: {vcf_file_name}\nSOLUTION: check formatting of the VCF file; unzip VCF file or use process substitution.\n"
        ));
    }

    // qsort by locus (funCompareUint1); ties keep input order here
    let nt1 = variation.snp.nt.clone();
    let mut s1: Vec<(u64, usize)> = (0..variation.snp.n as usize)
        .map(|ii| (variation.snp.loci[ii], ii))
        .collect();
    s1.sort_by_key(|value| value.0);
    for (ii, value) in s1.iter().enumerate() {
        variation.snp.loci[ii] = value.0;
        variation.snp.nt[ii] = nt1[value.1];
    }
    log_main.push_str(&format!(
        "{} ..... Finished sorting VCF data\n",
        timefunctions_l4_timemonthdaytime()
    ));

    Ok(n_homoz)
}

/// `Variation::Variation` (Variation.cpp:8) with yesVar: reads and loads
/// `p.var_vcf_file`. Returns the variation and the Log.out / stdout text.
pub fn variation_load_from_parameters(
    p: &crate::parameters_chimeric::Parameters,
    chr_start: &[u64],
    chr_name_index: &std::collections::BTreeMap<String, u64>,
) -> Result<(crate::variation::Variation, String, String), String> {
    let mut variation = variation_l8_variation_variation(true);
    let line = format!(
        "{} ..... loading variations VCF\n",
        timefunctions_l4_timemonthdaytime()
    );
    let mut log_main = line.clone();
    let log_stdout = line;
    let file_in = p.var_vcf_file.as_str();
    let vcf = std::fs::read(file_in).map_err(|_| {
        format!(
            "ERROR_OUT: exiting because of *INPUT FILE* error: could not open input file {file_in}\nSolution: check that the file exists and you have read permission for this file\n          SOLUTION: check the path and permissions of the VCF file: {file_in}\n"
        )
    })?;
    let vcf = String::from_utf8_lossy(&vcf);
    variation_loadvcf_with_log(
        &mut variation,
        &vcf,
        file_in,
        chr_start,
        chr_name_index,
        p.var_hetero_only,
        &mut log_main,
    )?;
    Ok((variation, log_main, log_stdout))
}

/// Variation and WASP parameter checks (Parameters.cpp:854-887).
///
/// STAR-DEVIATION: WASP re-mapping (--waspOutputMode SAMtag) is not
/// implemented in star-rs; after the upstream checks pass it fails fast.
pub fn variation_wasp_parameters(p: &mut crate::parameters_chimeric::Parameters) -> Result<(), String> {
    p.var_yes = p.var_vcf_file != "-" && !p.var_vcf_file.is_empty();
    p.wasp_yes = false;
    p.wasp_sam_tag = false;
    match p.wasp_output_mode.as_str() {
        "SAMtag" => {
            p.wasp_yes = true;
            p.wasp_sam_tag = true;
            p.var_hetero_only = true;
        }
        "None" => {}
        _ => {
            return Err(format!(
                "EXITING because of FATAL INPUT ERROR: unknown/unimplemented --waspOutputMode option: {}\nSOLUTION: re-run STAR with allowed --waspOutputMode options: None or SAMtag\n",
                p.wasp_output_mode
            ))
        }
    }
    if p.wasp_yes && !p.var_yes {
        return Err(format!(
            "EXITING because of FATAL INPUT ERROR: --waspOutputMode option requires VCF file: {}\nSOLUTION: re-run STAR with --waspOutputMode ... and --varVCFfile /path/to/file.vcf\n",
            p.wasp_output_mode
        ));
    }
    if p.wasp_yes && p.out_sam_type.first().map(|s| s.as_str()) != Some("BAM") {
        return Err("EXITING because of FATAL INPUT ERROR: --waspOutputMode requires output to BAM file\nSOLUTION: re-run STAR with --waspOutputMode ... and --outSAMtype BAM ... \n".to_string());
    }
    if p.wasp_yes {
        return Err("EXITING because of FATAL INPUT ERROR: --waspOutputMode SAMtag (WASP re-mapping) is not supported in star-rs\nSOLUTION: re-run without --waspOutputMode, or use the original STAR for WASP filtering\n".to_string());
    }
    if p.var_yes && p.p_ge.transform.out_yes {
        return Err("EXITING because of FATAL INPUT ERROR: --varVCFfile together with --outTransformOutput is not supported in star-rs\nSOLUTION: re-run without one of these options, or use the original STAR\n".to_string());
    }
    Ok(())
}

#[doc = "Original `SNP::snpOnBlocks` at STAR/source/Variation.cpp:124. Args: blockStart: uint, blockL: uint, blockShift: int, snpV: vector<vector<array<int,2>>>"]
pub fn variation_l124_snp_snponblocks(
    snp: &crate::variation::SNP,
    block_start: u64,
    block_l: u64,
    block_shift: i32,
    snp_v: &mut Vec<Vec<[i32; 2]>>,
) {
    let mut isnp = servicefuns_l266_binarysearch1b(block_start, &snp.loci, snp.n as i32);
    while isnp >= 0 && (isnp as u32) < snp.n && snp.loci[isnp as usize] < block_start.wrapping_add(block_l) {
        for ii in 0..2 {
            if snp.nt[isnp as usize][ii + 1] != snp.nt[isnp as usize][0] {
                let snp1 = [
                    (snp.loci[isnp as usize].wrapping_sub(block_start) as i32).wrapping_add(block_shift),
                    snp.nt[isnp as usize][ii + 1] as i32,
                ];
                snp_v[ii].push(snp1);
            }
        }
        isnp += 1;
    }
}

#[doc = "Original `Variation::sjdbSnp` at STAR/source/Variation.cpp:139. Args: sjStart: uint, sjEnd: uint, sjdbOverhang1: uint"]
pub fn variation_l139_variation_sjdbsnp(
    variation: &crate::variation::Variation,
    sj_start: u64,
    sj_end: u64,
    sjdb_overhang1: u64,
) -> Vec<Vec<[i32; 2]>> {
    let mut snp_v = vec![Vec::new(), Vec::new()];

    if !variation.yes {
        return vec![Vec::new()];
    }

    variation_l124_snp_snponblocks(
        &variation.snp,
        sj_start.wrapping_sub(sjdb_overhang1),
        sjdb_overhang1,
        0,
        &mut snp_v,
    );
    variation_l124_snp_snponblocks(
        &variation.snp,
        sj_end.wrapping_add(1),
        sjdb_overhang1,
        sjdb_overhang1 as i32,
        &mut snp_v,
    );

    if (snp_v[0].is_empty() && snp_v[1].is_empty()) || snp_v[0] == snp_v[1] {
        snp_v.pop();
    }

    snp_v
}
