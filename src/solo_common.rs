#![allow(non_snake_case)]
#![allow(non_camel_case_types)]
#![allow(unused_imports)]

use crate::*;

#[doc = "Original class `SoloReadFlagClass` at STAR/source/SoloCommon.h:26."]
#[derive(Clone, Debug, Default, PartialEq)]
pub struct SoloReadFlagClass {
    pub flag: u32,
    pub flag_counts:
        std::collections::BTreeMap<u64, [u64; crate::include_define::SOLO_READ_FLAG_N_BITS]>,
    pub flag_counts_no_cb: [u64; crate::include_define::SOLO_READ_FLAG_N_BITS],
}

/// Format a double like C++ `std::ostream << double` with the default flags and precision 6
/// (printf `%g`): 6 significant digits, trailing zeros removed, scientific notation for exponents
/// < -4 or >= 6 with a two-digit exponent. NaN is printed as glibc does on x86-64 for NaNs
/// produced by arithmetic (`-nan`, the default NaN has the sign bit set there); infinities as
/// `inf` / `-inf`.
pub fn solo_format_double(x: f64) -> String {
    const PRECISION: i32 = 6;
    if x.is_nan() {
        return "-nan".to_string();
    }
    if x.is_infinite() {
        return if x > 0.0 { "inf" } else { "-inf" }.to_string();
    }
    if x == 0.0 {
        return if x.is_sign_negative() { "-0" } else { "0" }.to_string();
    }
    // exponent after rounding to PRECISION significant digits
    let sci = format!("{:.*e}", (PRECISION - 1) as usize, x);
    let (mantissa, exp) = sci.split_once('e').unwrap_or((sci.as_str(), "0"));
    let exp: i32 = exp.parse().unwrap_or(0);
    fn strip_zeros(s: &str) -> &str {
        if s.contains('.') {
            s.trim_end_matches('0').trim_end_matches('.')
        } else {
            s
        }
    }
    if (-4..PRECISION).contains(&exp) {
        let fixed = format!("{:.*}", (PRECISION - 1 - exp) as usize, x);
        strip_zeros(&fixed).to_string()
    } else {
        format!(
            "{}e{}{:02}",
            strip_zeros(mantissa),
            if exp < 0 { '-' } else { '+' },
            exp.abs()
        )
    }
}

/// C++ `SoloFeatureTypes::Names`, indexed by feature type.
pub const SOLO_FEATURE_TYPE_NAMES: [&str; 8] = [
    "SJ",
    "Transcript3p",
    "GeneFull",
    "GeneFull_ExonOverIntron",
    "GeneFull_Ex50pAS",
    "Gene",
    "VelocytoSimple",
    "Velocyto",
];

/// STARsolo temporary record stream (C++ `fstream *streamReads` on
/// `_STARtmp/solo<Feature>_<chunk>`, and the `_redistr_` files).
///
/// Records are written to the temporary file through a buffered writer; the file is created on
/// the first write. Without a path (no temporary directory, unit tests) the records are kept in
/// memory. Write errors are sticky and reported by [`SoloRecordStream::finish`] /
/// [`SoloRecordStream::reader`].
#[derive(Default)]
pub struct SoloRecordStream {
    path: Option<String>,
    writer: Option<std::io::BufWriter<std::fs::File>>,
    file_created: bool,
    mem: Vec<u8>,
    error: Option<String>,
}

impl SoloRecordStream {
    /// A stream backed by the temporary file `path` (None: in memory).
    pub fn new(path: Option<String>) -> Self {
        Self {
            path,
            ..Default::default()
        }
    }

    pub fn path(&self) -> Option<&str> {
        self.path.as_deref()
    }

    pub fn write_bytes(&mut self, bytes: &[u8]) {
        if self.error.is_some() {
            return;
        }
        let Some(path) = self.path.as_ref() else {
            self.mem.extend_from_slice(bytes);
            return;
        };
        if self.writer.is_none() {
            let opened = std::fs::OpenOptions::new()
                .write(true)
                .create(true)
                .truncate(!self.file_created)
                .append(self.file_created)
                .open(path);
            match opened {
                Ok(file) => {
                    self.file_created = true;
                    self.writer = Some(std::io::BufWriter::with_capacity(1 << 16, file));
                }
                Err(err) => {
                    let _ = err;
                    self.error = Some(format!(
                        "{}: exiting because of *OUTPUT FILE* error: could not create input/output file {path}\nSolution: check that the path exists and you have write permission for this file\n",
                        if path.contains("_redistr_") {
                            "SoloFeature_redistributeReadsByCB.cpp:48:redistributeReadsByCB"
                        } else {
                            "SoloReadFeature.cpp:22:SoloReadFeature"
                        }
                    ));
                    return;
                }
            }
        }
        if let Some(writer) = self.writer.as_mut()
            && let Err(err) = std::io::Write::write_all(writer, bytes)
        {
            self.error = Some(format!(
                "EXITING because of fatal OUTPUT FILE error: could not write STARsolo temporary file {path}: {err}\n"
            ));
        }
    }

    pub fn push_str(&mut self, s: &str) {
        self.write_bytes(s.as_bytes());
    }

    pub fn push(&mut self, c: char) {
        let mut buf = [0u8; 4];
        self.write_bytes(c.encode_utf8(&mut buf).as_bytes());
    }

    /// Flush and close the temporary file (end of writing); returns any write error.
    pub fn finish(&mut self) -> Result<(), String> {
        if let Some(mut writer) = self.writer.take()
            && self.error.is_none()
            && let Err(err) = std::io::Write::flush(&mut writer)
        {
            self.error = Some(format!(
                "EXITING because of fatal OUTPUT FILE error: could not write STARsolo temporary file {}: {err}\n",
                self.path.as_deref().unwrap_or("")
            ));
        }
        match &self.error {
            Some(err) => Err(err.clone()),
            None => Ok(()),
        }
    }

    /// Read the records back from the start (C++ `seekg(0)`). [`Self::finish`] must have been
    /// called after the last write.
    pub fn reader(&self) -> Result<SoloRecordReader<'_>, String> {
        if let Some(err) = &self.error {
            return Err(err.clone());
        }
        if self.writer.is_some() {
            return Err(format!(
                "STARsolo internal error: temporary file {} read before writing was finished",
                self.path.as_deref().unwrap_or("")
            ));
        }
        let inner: Box<dyn std::io::BufRead + '_> = match (&self.path, self.file_created) {
            (Some(path), true) => {
                let file = std::fs::File::open(path).map_err(|err| {
                    format!(
                        "EXITING because of fatal INPUT FILE error: could not open STARsolo temporary file {path}: {err}\n"
                    )
                })?;
                Box::new(std::io::BufReader::with_capacity(1 << 16, file))
            }
            (Some(_), false) => Box::new(std::io::empty()),
            (None, _) => Box::new(self.mem.as_slice()),
        };
        Ok(SoloRecordReader {
            inner,
            path: self.path.clone().unwrap_or_default(),
        })
    }

    /// Remove the temporary file and release memory.
    pub fn clear(&mut self) {
        self.writer = None;
        if let Some(path) = &self.path
            && self.file_created
        {
            let _ = std::fs::remove_file(path);
        }
        self.file_created = false;
        self.mem = Vec::new();
    }
}

impl std::fmt::Write for SoloRecordStream {
    fn write_str(&mut self, s: &str) -> std::fmt::Result {
        self.push_str(s);
        Ok(())
    }
}

impl Clone for SoloRecordStream {
    /// Clones the in-memory records and the path; an open temporary-file writer is not shared
    /// (the clone appends to the same file only after the original finished writing).
    fn clone(&self) -> Self {
        Self {
            path: self.path.clone(),
            writer: None,
            file_created: self.file_created,
            mem: self.mem.clone(),
            error: self.error.clone(),
        }
    }
}

impl PartialEq for SoloRecordStream {
    fn eq(&self, other: &Self) -> bool {
        self.path == other.path && self.mem == other.mem && self.error == other.error
    }
}

impl std::fmt::Debug for SoloRecordStream {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("SoloRecordStream")
            .field("path", &self.path)
            .field("file_created", &self.file_created)
            .field("mem_len", &self.mem.len())
            .field("error", &self.error)
            .finish()
    }
}

/// Line reader over a [`SoloRecordStream`].
pub struct SoloRecordReader<'a> {
    inner: Box<dyn std::io::BufRead + 'a>,
    path: String,
}

impl SoloRecordReader<'_> {
    /// Read the next line into `line` (without the trailing newline). Returns false at the end.
    pub fn next_line(&mut self, line: &mut String) -> Result<bool, String> {
        line.clear();
        let n = self.inner.read_line(line).map_err(|err| {
            format!(
                "EXITING because of fatal INPUT FILE error: could not read STARsolo temporary file {}: {err}\n",
                self.path
            )
        })?;
        if n == 0 {
            return Ok(false);
        }
        if line.ends_with('\n') {
            line.pop();
        }
        Ok(true)
    }
}

/// Output file for STARsolo results (C++ `ofstrOpen(..., ERROR_OUT, P)` + `<<`).
pub struct SoloOutFile {
    writer: std::io::BufWriter<std::fs::File>,
    path: String,
}

impl SoloOutFile {
    /// `error_id`: the C++ ERROR_OUT location (file:line:function) of the ofstrOpen call.
    pub fn create(path: &str, error_id: &str) -> Result<Self, String> {
        let file = crate::stream_funs::streamfuns_l91_ofstropen(path, error_id)?;
        Ok(Self {
            writer: std::io::BufWriter::with_capacity(1 << 16, file),
            path: path.to_string(),
        })
    }

    fn io_err(&self, err: std::io::Error) -> String {
        format!(
            "EXITING because of fatal OUTPUT FILE error: could not write {}: {err}\nSOLUTION: check the path, permissions and free disk space\n",
            self.path
        )
    }

    pub fn write_str(&mut self, s: &str) -> Result<(), String> {
        std::io::Write::write_all(&mut self.writer, s.as_bytes()).map_err(|e| self.io_err(e))
    }

    pub fn write_bytes(&mut self, b: &[u8]) -> Result<(), String> {
        std::io::Write::write_all(&mut self.writer, b).map_err(|e| self.io_err(e))
    }

    pub fn write_fmt_args(&mut self, args: std::fmt::Arguments<'_>) -> Result<(), String> {
        std::io::Write::write_fmt(&mut self.writer, args).map_err(|e| self.io_err(e))
    }

    pub fn writer(&mut self) -> &mut std::io::BufWriter<std::fs::File> {
        &mut self.writer
    }

    pub fn close(mut self) -> Result<(), String> {
        std::io::Write::flush(&mut self.writer).map_err(|e| self.io_err(e))
    }
}

/// Write a whole STARsolo output file.
pub fn solo_write_file(path: &str, contents: &[u8], error_id: &str) -> Result<(), String> {
    let mut out = SoloOutFile::create(path, error_id)?;
    out.write_bytes(contents)?;
    out.close()
}

/// C++ `mkdir(dir, P.runDirPerm)` ignoring EEXIST (SoloFeature_processRecords.cpp:21).
pub fn solo_mkdir(dir: &str, run_dir_perm: u32) -> Result<(), String> {
    // run_dir_perm is 0 only for directly constructed Parameters (unit tests)
    let run_dir_perm = if run_dir_perm == 0 { 0o700 } else { run_dir_perm };
    let mut builder = std::fs::DirBuilder::new();
    #[cfg(unix)]
    {
        use std::os::unix::fs::DirBuilderExt;
        builder.mode(run_dir_perm);
    }
    #[cfg(not(unix))]
    let _ = run_dir_perm;
    match builder.create(dir) {
        Ok(()) => Ok(()),
        Err(err) if err.kind() == std::io::ErrorKind::AlreadyExists => Ok(()),
        Err(_) => Err(format!(
            "EXITING because of fatal OUTPUT FILE error: could not create Solo output directory{dir}\nSOLUTION: check the path and permisssions"
        )),
    }
}

impl From<String> for SoloRecordStream {
    /// In-memory stream holding `records`.
    fn from(records: String) -> Self {
        Self {
            mem: records.into_bytes(),
            ..Default::default()
        }
    }
}

impl From<&str> for SoloRecordStream {
    fn from(records: &str) -> Self {
        Self::from(records.to_string())
    }
}

impl PartialEq<str> for SoloRecordStream {
    /// Compares the in-memory records (file-backed streams compare unequal).
    fn eq(&self, other: &str) -> bool {
        self.path.is_none() && self.mem == other.as_bytes()
    }
}

impl PartialEq<&str> for SoloRecordStream {
    fn eq(&self, other: &&str) -> bool {
        *self == **other
    }
}

impl PartialEq<String> for SoloRecordStream {
    fn eq(&self, other: &String) -> bool {
        *self == *other.as_str()
    }
}

/// C++ ERROR_OUT location of the ofstrOpen call that writes the STARsolo statistics / Transcript3p
/// file `path` (for error messages).
pub fn solo_output_error_id(path: &str) -> &'static str {
    if path.ends_with("Summary.csv") {
        "SoloFeature_statsOutput.cpp:8:statsOutput"
    } else if path.ends_with("UMIperCellSorted.txt") {
        "SoloFeature_statsOutput.cpp:75:statsOutput"
    } else if path.ends_with("CellReads.stats") {
        "SoloFeature_statsOutput.cpp:89:statsOutput"
    } else if path.ends_with("transcriptEndDistanceDistribution.txt") {
        "SoloFeature_quantTranscript.cpp:73:quantTranscript"
    } else if path.ends_with("/features.tsv") && path.contains("Transcript3p") {
        "SoloFeature_quantTranscript.cpp:320:quantTranscript"
    } else {
        "SoloFeature_quantTranscript.cpp:301:quantTranscript"
    }
}
