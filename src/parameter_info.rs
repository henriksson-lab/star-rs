#![allow(non_snake_case)]
#![allow(non_camel_case_types)]
#![allow(unused_imports)]

use crate::*;

#[doc = "Original class `ParameterInfoBase` at STAR/source/ParameterInfo.h:4."]
#[derive(Clone, Debug, Default, PartialEq)]
pub struct ParameterInfoBase {}

#[doc = "Original class `ParameterInfoScalar` at STAR/source/ParameterInfo.h:58."]
#[derive(Clone, Debug, Default, PartialEq)]
pub struct ParameterInfoScalar {}

#[doc = "Original class `ParameterInfoVector` at STAR/source/ParameterInfo.h:83."]
#[derive(Clone, Debug, Default, PartialEq)]
pub struct ParameterInfoVector {}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct ParameterScanEntry {
    pub name_string: String,
    pub input_level_allowed: i32,
    pub input_level: i32,
    pub value_line: String,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct ParametersScanState {
    pub par_array: Vec<ParameterScanEntry>,
    pub parameter_input_name: Vec<String>,
    pub log_main: String,
}

// ---------------------------------------------------------------------------
// C++ istringstream value semantics (ParameterInfo.h inputOneValue / printValues)
// ---------------------------------------------------------------------------

/// Element type of a parameter, as declared in the C++ `parArray`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ParType {
    /// `string`
    Str,
    /// `int`, `int32`, `intScore`
    Int,
    /// `uint` (unsigned long long) and `uint64`
    Uint,
    /// `uint32`
    U32,
    /// `uint16`
    U16,
    /// `double`
    F64,
}

/// (is_vector, element type) of a parameter, from STAR/source/Parameters.cpp.
pub fn parameter_type(name: &str) -> Option<(bool, ParType)> {
    PARAMETER_TYPES
        .iter()
        .find(|(n, _, _)| *n == name)
        .map(|(_, v, t)| (*v, *t))
}

/// C/C++ `isspace` in the "C" locale.
pub fn cpp_is_space(c: char) -> bool {
    matches!(c, ' ' | '\t' | '\n' | '\x0b' | '\x0c' | '\r')
}

/// Minimal `istringstream` emulation over one parameter value line.
pub struct ValueStream<'a> {
    s: &'a str,
    pos: usize,
}

impl<'a> ValueStream<'a> {
    pub fn new(s: &'a str) -> Self {
        Self { s, pos: 0 }
    }

    /// `streamIn >> ws`; returns false when the end of the line is reached.
    pub fn skip_ws(&mut self) -> bool {
        let rest = &self.s[self.pos..];
        let skipped = rest.len() - rest.trim_start_matches(cpp_is_space).len();
        self.pos += skipped;
        self.pos < self.s.len()
    }

    /// `streamIn >> token` for a plain whitespace-delimited token.
    pub fn raw_token(&mut self) -> Option<&'a str> {
        if !self.skip_ws() {
            return None;
        }
        let rest = &self.s[self.pos..];
        let len = rest.find(cpp_is_space).unwrap_or(rest.len());
        self.pos += len;
        Some(&rest[..len])
    }

    /// `inputOneValue<string>`: a quoted string (up to the closing `"`) or a
    /// plain token. Returns "" at the end of the line, like C++.
    pub fn string_value(&mut self) -> String {
        if !self.skip_ws() {
            return String::new();
        }
        let rest = &self.s[self.pos..];
        if let Some(quoted) = rest.strip_prefix('"') {
            match quoted.find('"') {
                Some(end) => {
                    self.pos += 1 + end + 1;
                    quoted[..end].to_string()
                }
                None => {
                    self.pos = self.s.len();
                    quoted.to_string()
                }
            }
        } else {
            self.raw_token().unwrap_or("").to_string()
        }
    }
}

/// Tokens of a parameter value line, following C++ `inputValues`:
/// scalars read exactly one value (the rest of the line is ignored, so trailing
/// comments are allowed); vectors read values until the end of the line.
/// String values honour per-token double quotes; numeric values are returned
/// as raw tokens (parse them with the `parse_cpp_*` helpers).
pub fn parameter_value_tokens(value_line: &str, is_vector: bool, par_type: ParType) -> Vec<String> {
    let mut stream = ValueStream::new(value_line);
    let mut out = Vec::new();
    loop {
        let value = if par_type == ParType::Str {
            stream.string_value()
        } else {
            stream.raw_token().unwrap_or("").to_string()
        };
        out.push(value);
        if !is_vector || !stream.skip_ws() {
            break;
        }
    }
    out
}

fn parse_cpp_unsigned(token: &str, max: u64) -> Option<u64> {
    // libc++/libstdc++ num_get for unsigned types: optional sign, digits;
    // out-of-range values saturate to max; a leading '-' negates modulo 2^N.
    let (negative, digits) = match token.as_bytes().first() {
        Some(b'-') => (true, &token[1..]),
        Some(b'+') => (false, &token[1..]),
        _ => (false, token),
    };
    if digits.is_empty() || !digits.bytes().all(|b| b.is_ascii_digit()) {
        return None;
    }
    let mut value: u128 = 0;
    for b in digits.bytes() {
        value = value.saturating_mul(10).saturating_add((b - b'0') as u128);
    }
    if value > max as u128 {
        return Some(max);
    }
    let value = value as u64;
    Some(if negative {
        value.wrapping_neg() & max
    } else {
        value
    })
}

/// Parse a C++ `uint` (unsigned long long) value: "-1" wraps to 2^64-1,
/// overflow saturates. Non-numeric tokens are rejected (C++ would silently
/// read 0, upstream bug U06).
pub fn parse_cpp_uint(name: &str, token: &str) -> Result<u64, String> {
    parse_cpp_unsigned(token, u64::MAX).ok_or_else(|| invalid_value(name, token))
}

/// Parse a C++ `uint32` value (wrap/saturate like the C++ stream).
pub fn parse_cpp_u32(name: &str, token: &str) -> Result<u32, String> {
    parse_cpp_unsigned(token, u32::MAX as u64)
        .map(|v| v as u32)
        .ok_or_else(|| invalid_value(name, token))
}

/// Parse a C++ `uint16` value (wrap/saturate like the C++ stream).
pub fn parse_cpp_u16(name: &str, token: &str) -> Result<u16, String> {
    parse_cpp_unsigned(token, u16::MAX as u64)
        .map(|v| v as u16)
        .ok_or_else(|| invalid_value(name, token))
}

/// Parse a C++ `int` value; out-of-range values saturate like the C++ stream.
pub fn parse_cpp_int(name: &str, token: &str) -> Result<i32, String> {
    let digits = token.strip_prefix(['-', '+']).unwrap_or(token);
    if digits.is_empty() || !digits.bytes().all(|b| b.is_ascii_digit()) {
        return Err(invalid_value(name, token));
    }
    match token.parse::<i64>() {
        Ok(v) => Ok(v.clamp(i32::MIN as i64, i32::MAX as i64) as i32),
        Err(_) => Ok(if token.starts_with('-') { i32::MIN } else { i32::MAX }),
    }
}

/// Parse a C++ `double` value.
pub fn parse_cpp_f64(name: &str, token: &str) -> Result<f64, String> {
    token.parse::<f64>().map_err(|_| invalid_value(name, token))
}

/// Saturating conversion of a C++ `uint` value into a narrower star-rs field.
pub fn saturate_u32(value: u64) -> u32 {
    u32::try_from(value).unwrap_or(u32::MAX)
}

fn invalid_value(name: &str, token: &str) -> String {
    crate::error_warning::fatal_error(
        crate::error_warning::EXIT_CODE_PARAMETER,
        format!(
            "EXITING because of fatal PARAMETERS error: invalid value of parameter {}: \"{}\"\nSOLUTION: specify a valid numeric value for --{}\n",
            name, token, name
        ),
    )
}

/// C++ `ostream << double` with default flags (`%g`, precision 6).
pub fn format_cpp_double(value: f64) -> String {
    if value.is_nan() {
        return if value.is_sign_negative() { "-nan" } else { "nan" }.to_string();
    }
    if value.is_infinite() {
        return if value < 0.0 { "-inf" } else { "inf" }.to_string();
    }
    if value == 0.0 {
        return if value.is_sign_negative() { "-0" } else { "0" }.to_string();
    }
    let sci = format!("{:.5e}", value);
    let (mantissa, exp) = sci.split_once('e').unwrap_or((sci.as_str(), "0"));
    let exp: i32 = exp.parse().unwrap_or(0);
    let strip = |s: &str| -> String {
        if s.contains('.') {
            s.trim_end_matches('0').trim_end_matches('.').to_string()
        } else {
            s.to_string()
        }
    };
    if !(-4..6).contains(&exp) {
        format!(
            "{}e{}{:02}",
            strip(mantissa),
            if exp < 0 { '-' } else { '+' },
            exp.abs()
        )
    } else {
        strip(&format!("{:.*}", (5 - exp).max(0) as usize, value))
    }
}

/// C++ `printValues` of a parameter, from its raw value line.
pub fn format_parameter_value(name: &str, value_line: &str) -> String {
    let Some((is_vector, par_type)) = parameter_type(name) else {
        return value_line.to_string();
    };
    let tokens = parameter_value_tokens(value_line, is_vector, par_type);
    let mut out = String::new();
    for token in &tokens {
        let one = match par_type {
            ParType::Str => {
                if token.contains([' ', '\t']) {
                    format!("\"{}\"", token)
                } else {
                    token.clone()
                }
            }
            ParType::Int => parse_cpp_int(name, token)
                .map(|v| v.to_string())
                .unwrap_or_else(|_| token.clone()),
            ParType::Uint => parse_cpp_uint(name, token)
                .map(|v| v.to_string())
                .unwrap_or_else(|_| token.clone()),
            ParType::U32 => parse_cpp_u32(name, token)
                .map(|v| v.to_string())
                .unwrap_or_else(|_| token.clone()),
            ParType::U16 => parse_cpp_u16(name, token)
                .map(|v| v.to_string())
                .unwrap_or_else(|_| token.clone()),
            ParType::F64 => parse_cpp_f64(name, token)
                .map(format_cpp_double)
                .unwrap_or_else(|_| token.clone()),
        };
        out.push_str(&one);
        if is_vector {
            out.push_str("   ");
        }
    }
    out
}

static PARAMETER_TYPES: &[(&str, bool, ParType)] = &[
    ("versionGenome", false, ParType::Str),
    ("parametersFiles", true, ParType::Str),
    ("sysShell", false, ParType::Str),
    ("runMode", true, ParType::Str),
    ("runThreadN", false, ParType::Int),
    ("runDirPerm", false, ParType::Str),
    ("runRNGseed", false, ParType::Int),
    ("genomeType", false, ParType::Str),
    ("genomeDir", false, ParType::Str),
    ("genomeLoad", false, ParType::Str),
    ("genomeFastaFiles", true, ParType::Str),
    ("genomeChainFiles", true, ParType::Str),
    ("genomeSAindexNbases", false, ParType::Uint),
    ("genomeChrBinNbits", false, ParType::Uint),
    ("genomeSAsparseD", false, ParType::Uint),
    ("genomeSuffixLengthMax", false, ParType::Uint),
    ("genomeFileSizes", true, ParType::Uint),
    ("genomeConsensusFile", false, ParType::Str),
    ("genomeTransformType", false, ParType::Str),
    ("genomeTransformVCF", false, ParType::Str),
    ("genomeTransformOutput", true, ParType::Str),
    ("genomeChrSetMitochondrial", true, ParType::Str),
    ("readFilesType", true, ParType::Str),
    ("readFilesIn", true, ParType::Str),
    ("readFilesPrefix", false, ParType::Str),
    ("readFilesCommand", true, ParType::Str),
    ("readMatesLengthsIn", false, ParType::Str),
    ("readMapNumber", false, ParType::Uint),
    ("readNameSeparator", true, ParType::Str),
    ("readQualityScoreBase", false, ParType::U32),
    ("readFilesManifest", true, ParType::Str),
    ("readFilesSAMattrKeep", true, ParType::Str),
    ("readStrand", false, ParType::Str),
    ("inputBAMfile", false, ParType::Str),
    ("bamRemoveDuplicatesType", false, ParType::Str),
    ("bamRemoveDuplicatesMate2basesN", false, ParType::Uint),
    ("limitGenomeGenerateRAM", false, ParType::Uint),
    ("limitIObufferSize", true, ParType::Uint),
    ("limitOutSAMoneReadBytes", false, ParType::Uint),
    ("limitOutSJcollapsed", false, ParType::Uint),
    ("limitOutSJoneRead", false, ParType::Uint),
    ("limitBAMsortRAM", false, ParType::Uint),
    ("limitSjdbInsertNsj", false, ParType::Uint),
    ("limitNreadsSoft", false, ParType::Uint),
    ("outFileNamePrefix", false, ParType::Str),
    ("outTmpDir", false, ParType::Str),
    ("outTmpKeep", false, ParType::Str),
    ("outStd", false, ParType::Str),
    ("outReadsUnmapped", false, ParType::Str),
    ("outQSconversionAdd", false, ParType::Int),
    ("outMultimapperOrder", false, ParType::Str),
    ("outSAMtype", true, ParType::Str),
    ("outSAMmode", false, ParType::Str),
    ("outSAMstrandField", false, ParType::Str),
    ("outSAMattributes", true, ParType::Str),
    ("outSAMunmapped", true, ParType::Str),
    ("outSAMorder", false, ParType::Str),
    ("outSAMprimaryFlag", false, ParType::Str),
    ("outSAMreadID", false, ParType::Str),
    ("outSAMmapqUnique", false, ParType::Int),
    ("outSAMflagOR", false, ParType::U16),
    ("outSAMflagAND", false, ParType::U16),
    ("outSAMattrRGline", true, ParType::Str),
    ("outSAMheaderHD", true, ParType::Str),
    ("outSAMheaderPG", true, ParType::Str),
    ("outSAMheaderCommentFile", false, ParType::Str),
    ("outBAMcompression", false, ParType::Int),
    ("outBAMsortingThreadN", false, ParType::Int),
    ("outBAMsortingBinsN", false, ParType::U32),
    ("outSAMfilter", true, ParType::Str),
    ("outSAMmultNmax", false, ParType::Uint),
    ("outSAMattrIHstart", false, ParType::Uint),
    ("outSAMtlen", false, ParType::Int),
    ("outSJtype", true, ParType::Str),
    ("outSJfilterReads", false, ParType::Str),
    ("outSJfilterCountUniqueMin", true, ParType::Int),
    ("outSJfilterCountTotalMin", true, ParType::Int),
    ("outSJfilterOverhangMin", true, ParType::Int),
    ("outSJfilterDistToOtherSJmin", true, ParType::Int),
    ("outSJfilterIntronMaxVsReadN", true, ParType::Int),
    ("outWigType", true, ParType::Str),
    ("outWigStrand", true, ParType::Str),
    ("outWigReferencesPrefix", false, ParType::Str),
    ("outWigNorm", true, ParType::Str),
    ("outFilterType", false, ParType::Str),
    ("outFilterMultimapNmax", false, ParType::Uint),
    ("outFilterMultimapScoreRange", false, ParType::Int),
    ("outFilterScoreMin", false, ParType::Int),
    ("outFilterScoreMinOverLread", false, ParType::F64),
    ("outFilterMatchNmin", false, ParType::Uint),
    ("outFilterMatchNminOverLread", false, ParType::F64),
    ("outFilterMismatchNmax", false, ParType::Uint),
    ("outFilterMismatchNoverLmax", false, ParType::F64),
    ("outFilterMismatchNoverReadLmax", false, ParType::F64),
    ("outFilterIntronMotifs", false, ParType::Str),
    ("outFilterIntronStrands", false, ParType::Str),
    ("clipAdapterType", true, ParType::Str),
    ("clip5pNbases", true, ParType::U32),
    ("clip3pNbases", true, ParType::U32),
    ("clip5pAfterAdapterNbases", true, ParType::U32),
    ("clip3pAfterAdapterNbases", true, ParType::U32),
    ("clip5pAdapterSeq", true, ParType::Str),
    ("clip3pAdapterSeq", true, ParType::Str),
    ("clip5pAdapterMMp", true, ParType::F64),
    ("clip3pAdapterMMp", true, ParType::F64),
    ("winBinNbits", false, ParType::Uint),
    ("winAnchorDistNbins", false, ParType::Uint),
    ("winFlankNbins", false, ParType::Uint),
    ("winAnchorMultimapNmax", false, ParType::Uint),
    ("winReadCoverageRelativeMin", false, ParType::F64),
    ("winReadCoverageBasesMin", false, ParType::Uint),
    ("scoreGap", false, ParType::Int),
    ("scoreGapNoncan", false, ParType::Int),
    ("scoreGapGCAG", false, ParType::Int),
    ("scoreGapATAC", false, ParType::Int),
    ("scoreStitchSJshift", false, ParType::Int),
    ("scoreGenomicLengthLog2scale", false, ParType::F64),
    ("scoreDelBase", false, ParType::Int),
    ("scoreDelOpen", false, ParType::Int),
    ("scoreInsOpen", false, ParType::Int),
    ("scoreInsBase", false, ParType::Int),
    ("seedSearchLmax", false, ParType::Uint),
    ("seedSearchStartLmax", false, ParType::Uint),
    ("seedSearchStartLmaxOverLread", false, ParType::F64),
    ("seedPerReadNmax", false, ParType::Uint),
    ("seedPerWindowNmax", false, ParType::Uint),
    ("seedNoneLociPerWindow", false, ParType::Uint),
    ("seedMultimapNmax", false, ParType::Uint),
    ("seedSplitMin", false, ParType::Uint),
    ("seedMapMin", false, ParType::Uint),
    ("alignIntronMin", false, ParType::Uint),
    ("alignIntronMax", false, ParType::Uint),
    ("alignMatesGapMax", false, ParType::Uint),
    ("alignTranscriptsPerReadNmax", false, ParType::Uint),
    ("alignSJoverhangMin", false, ParType::Uint),
    ("alignSJDBoverhangMin", false, ParType::Uint),
    ("alignSJstitchMismatchNmax", true, ParType::Int),
    ("alignSplicedMateMapLmin", false, ParType::Uint),
    ("alignSplicedMateMapLminOverLmate", false, ParType::F64),
    ("alignWindowsPerReadNmax", false, ParType::Uint),
    ("alignTranscriptsPerWindowNmax", false, ParType::Uint),
    ("alignEndsType", false, ParType::Str),
    ("alignSoftClipAtReferenceEnds", false, ParType::Str),
    ("alignEndsProtrude", true, ParType::Str),
    ("alignInsertionFlush", false, ParType::Str),
    ("peOverlapNbasesMin", false, ParType::Uint),
    ("peOverlapMMp", false, ParType::F64),
    ("chimSegmentMin", false, ParType::Uint),
    ("chimScoreMin", false, ParType::Int),
    ("chimScoreDropMax", false, ParType::Int),
    ("chimScoreSeparation", false, ParType::Int),
    ("chimScoreJunctionNonGTAG", false, ParType::Int),
    ("chimMainSegmentMultNmax", false, ParType::Uint),
    ("chimJunctionOverhangMin", false, ParType::Uint),
    ("chimOutType", true, ParType::Str),
    ("chimFilter", true, ParType::Str),
    ("chimSegmentReadGapMax", false, ParType::Uint),
    ("chimMultimapNmax", false, ParType::Uint),
    ("chimMultimapScoreRange", false, ParType::Uint),
    ("chimNonchimScoreDropMin", false, ParType::Uint),
    ("chimOutJunctionFormat", true, ParType::Int),
    ("sjdbFileChrStartEnd", true, ParType::Str),
    ("sjdbGTFfile", false, ParType::Str),
    ("sjdbGTFchrPrefix", false, ParType::Str),
    ("sjdbGTFfeatureExon", false, ParType::Str),
    ("sjdbGTFtagExonParentTranscript", false, ParType::Str),
    ("sjdbGTFtagExonParentGene", false, ParType::Str),
    ("sjdbGTFtagExonParentGeneName", true, ParType::Str),
    ("sjdbGTFtagExonParentGeneType", true, ParType::Str),
    ("sjdbOverhang", false, ParType::Uint),
    ("sjdbScore", false, ParType::Int),
    ("sjdbInsertSave", false, ParType::Str),
    ("varVCFfile", false, ParType::Str),
    ("waspOutputMode", false, ParType::Str),
    ("quantMode", true, ParType::Str),
    ("quantTranscriptomeBAMcompression", false, ParType::Int),
    ("quantTranscriptomeSAMoutput", false, ParType::Str),
    ("twopass1readsN", false, ParType::Uint),
    ("twopassMode", false, ParType::Str),
    ("soloType", false, ParType::Str),
    ("soloCBstart", false, ParType::U32),
    ("soloUMIstart", false, ParType::U32),
    ("soloCBlen", false, ParType::U32),
    ("soloUMIlen", false, ParType::U32),
    ("soloBarcodeReadLength", false, ParType::U32),
    ("soloBarcodeMate", false, ParType::U32),
    ("soloCBwhitelist", true, ParType::Str),
    ("soloStrand", false, ParType::Str),
    ("soloOutFileNames", true, ParType::Str),
    ("soloFeatures", true, ParType::Str),
    ("soloUMIdedup", true, ParType::Str),
    ("soloAdapterSequence", false, ParType::Str),
    ("soloAdapterMismatchesNmax", false, ParType::U32),
    ("soloCBmatchWLtype", false, ParType::Str),
    ("soloCBposition", true, ParType::Str),
    ("soloUMIposition", false, ParType::Str),
    ("soloCellFilter", true, ParType::Str),
    ("soloUMIfiltering", true, ParType::Str),
    ("soloMultiMappers", true, ParType::Str),
    ("soloClusterCBfile", false, ParType::Str),
    ("soloOutFormatFeaturesGeneField3", false, ParType::Str),
    ("soloInputSAMattrBarcodeSeq", true, ParType::Str),
    ("soloInputSAMattrBarcodeQual", true, ParType::Str),
    ("soloCellReadStats", false, ParType::Str),
    ("soloCBtype", false, ParType::Str),
];
