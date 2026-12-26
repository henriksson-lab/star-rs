#![allow(non_snake_case)]
#![allow(non_camel_case_types)]
#![allow(unused_imports)]

use crate::*;

/// Whitespace token reader over a buffered stream (C++ `istream >> value`), without
/// materializing the file or its tokens.
struct SoloTokenReader<R: std::io::BufRead> {
    inner: R,
    token: Vec<u8>,
    file_name: String,
}

impl<R: std::io::BufRead> SoloTokenReader<R> {
    fn io_err(file_name: &str, err: std::io::Error) -> String {
        format!("EXITING because of fatal INPUT FILE error: could not read {file_name}: {err}\n")
    }

    /// C++ `while (peek()=='%') ignore(max, '\n')`
    fn skip_comment_lines(&mut self) -> Result<(), String> {
        loop {
            let buf = self
                .inner
                .fill_buf()
                .map_err(|e| Self::io_err(&self.file_name, e))?;
            if buf.first() != Some(&b'%') {
                return Ok(());
            }
            let mut skipped = Vec::new();
            std::io::BufRead::read_until(&mut self.inner, b'\n', &mut skipped)
                .map_err(|e| Self::io_err(&self.file_name, e))?;
        }
    }

    /// Next whitespace-delimited token, None at end of input.
    fn next_token(&mut self) -> Result<Option<&str>, String> {
        self.token.clear();
        loop {
            let buf = match self.inner.fill_buf() {
                Ok(buf) => buf,
                Err(e) => return Err(Self::io_err(&self.file_name, e)),
            };
            if buf.is_empty() {
                break;
            }
            let mut used = 0usize;
            let mut done = false;
            for &b in buf {
                if b.is_ascii_whitespace() {
                    if !self.token.is_empty() {
                        done = true;
                        break;
                    }
                } else {
                    self.token.push(b);
                }
                used += 1;
            }
            self.inner.consume(used);
            if done {
                break;
            }
        }
        if self.token.is_empty() {
            return Ok(None);
        }
        match std::str::from_utf8(&self.token) {
            Ok(token) => Ok(Some(token)),
            Err(_) => Err(format!(
                "Exiting because of fatal INPUT FILE error: non-text token in {}\nSOLUTION: check the formatting of the matrix file.\n",
                self.file_name
            )),
        }
    }

    fn parse_next<T: std::str::FromStr>(&mut self, what: &str) -> Result<T, String> {
        let file_name = self.file_name.clone();
        let token = self.next_token()?.ok_or_else(|| {
            format!(
                "Exiting because of fatal INPUT FILE error: missing {what} in {file_name}\nSOLUTION: check the formatting of the matrix file.\n"
            )
        })?;
        token.parse::<T>().map_err(|_| {
            format!(
                "Exiting because of fatal INPUT FILE error: invalid {what} {token} in {file_name}\nSOLUTION: check the formatting of the matrix file.\n"
            )
        })
    }
}

#[doc = "Original `SoloFeature::loadRawMatrix` at STAR/source/SoloFeature_loadRawMatrix.cpp:7. Args: "]
/// Opens `<runModeIn[1]>/` matrix, barcodes and features files, loads the matrix and barcodes,
/// and copies features.tsv into the output prefix. Returns the Log.out lines.
pub fn solofeature_loadrawmatrix_l7_solofeature_loadrawmatrix(
    solo_feature: &mut crate::solo_feature::SoloFeature,
    p: &crate::parameters_chimeric::Parameters,
    p_solo: &mut crate::parameters_solo::ParametersSolo,
) -> Result<String, String> {
    if p.run_mode_in.len() < 3 {
        return Err("Exiting because of fatal PARAMETER error: --runMode soloCellFiltering should contain paths to count matrix input directorry and output prefix.\nSOLUTION: re-run with --runMode soloCellFiltering </path/to/raw/count/dir/> </path/to/output/prefix>\n".to_string());
    }
    if p_solo.out_file_names.len() < 4 {
        return Err("EXITING because of fatal PARAMETERS error: --soloOutFileNames has to contain 4 values\n".to_string());
    }
    let input_prefix = format!("{}/", p.run_mode_in[1]);
    let matrix_file_name = format!("{}{}", input_prefix, p_solo.out_file_names[3]);
    let matrix = streamfuns_l124_ifstropen(
        &matrix_file_name,
        "SoloFeature_loadRawMatrix.cpp:23:loadRawMatrix",
        &format!("SOLUTION: check path and permission for the matrix file{matrix_file_name}"),
    )?;
    let barcodes_file_name = format!("{}{}", input_prefix, p_solo.out_file_names[2]);
    let mut log_main = String::new();
    {
        let matrix = std::io::BufReader::with_capacity(1 << 16, matrix);
        // barcodes are opened after the matrix is loaded (C++ order of errors)
        let barcodes_open = || {
            streamfuns_l124_ifstropen(
                &barcodes_file_name,
                "SoloFeature_loadRawMatrix.cpp:126:loadRawMatrix",
                "SOLUTION: check the path and permissions of the barcodes file",
            )
            .map(std::io::BufReader::new)
        };
        solofeature_loadrawmatrix_from_readers(
            solo_feature,
            p,
            p_solo,
            matrix,
            &matrix_file_name,
            barcodes_open,
        )?;
    }

    // copy features
    let features_in_name = format!("{}{}", input_prefix, p_solo.out_file_names[1]);
    let mut infeat = streamfuns_l124_ifstropen(
        &features_in_name,
        "SoloFeature_loadRawMatrix.cpp:133:loadRawMatrix",
        "SOLUTION: check the path and permissions of the features file",
    )?;
    let run_dir_perm = if p.run_dir_perm == 0 { 0o700 } else { p.run_dir_perm };
    log_main.push_str(&streamfuns_l10_createdirectory(
        &solo_feature.output_prefix_filtered,
        run_dir_perm,
        "Solo output directory",
    )?);
    let features_out_name = format!(
        "{}{}",
        solo_feature.output_prefix_filtered, p_solo.out_file_names[1]
    );
    let mut outfeat = crate::solo_common::SoloOutFile::create(
        &features_out_name,
        "SoloFeature_loadRawMatrix.cpp:135:loadRawMatrix",
    )?;
    std::io::copy(&mut infeat, outfeat.writer()).map_err(|err| {
        format!(
            "EXITING because of fatal OUTPUT FILE error: could not copy {features_in_name} to {features_out_name}: {err}\n"
        )
    })?;
    outfeat.close()?;
    Ok(log_main)
}

/// Matrix and barcode loading part of `SoloFeature::loadRawMatrix`, streaming from readers.
pub fn solofeature_loadrawmatrix_from_readers<M, B, FB>(
    solo_feature: &mut crate::solo_feature::SoloFeature,
    p: &crate::parameters_chimeric::Parameters,
    p_solo: &mut crate::parameters_solo::ParametersSolo,
    matrix: M,
    matrix_file_name: &str,
    barcodes_open: FB,
) -> Result<(), String>
where
    M: std::io::BufRead,
    B: std::io::BufRead,
    FB: FnOnce() -> Result<B, String>,
{
    if p.run_mode_in.len() < 3 {
        return Err("Exiting because of fatal PARAMETER error: --runMode soloCellFiltering should contain paths to count matrix input directorry and output prefix.\nSOLUTION: re-run with --runMode soloCellFiltering </path/to/raw/count/dir/> </path/to/output/prefix>\n".to_string());
    }
    solo_feature.output_prefix = p.run_mode_in[2].clone();
    solo_feature.output_prefix_filtered = solo_feature.output_prefix.clone();

    let mut it = SoloTokenReader {
        inner: matrix,
        token: Vec::new(),
        file_name: matrix_file_name.to_string(),
    };
    it.skip_comment_lines()?;
    solo_feature.features_number = it.parse_next::<i64>("feature count")?;
    let n_cb1 = it.parse_next::<u32>("barcode count")?;
    let n_tot = it.parse_next::<u64>("entry count")?;

    if n_tot == 0 {
        return Err(format!(
            "Exiting because of fatal INPUT FILE error: no counts detected in {}\nSOLUTION: check the formatting of the matrix file.\n",
            matrix_file_name
        ));
    }

    solo_feature.count_mat_stride = 3;
    let stride = solo_feature.count_mat_stride as usize;
    // entries are parsed straight into (gene, cell, count) triples; the header count only
    // sizes the initial allocation (bounded, so a corrupt header cannot exhaust memory)
    let mut entries: Vec<[u32; 3]> = Vec::with_capacity(n_tot.min(1 << 24) as usize);

    for _ii in 0..n_tot {
        let ii = _ii as usize;
        let gene = it.parse_next::<u32>("gene entry")?;
        let cell = it.parse_next::<u32>("cell entry")?;
        let count1 = it.parse_next::<f64>("count entry")?;

        // S-25: MatrixMarket indices are 1-based and bounded by the header
        if gene == 0 || gene as i64 > solo_feature.features_number {
            return Err(format!(
                "Exiting because of fatal INPUT FILE error: gene index {} in entry {} is outside 1..{} in {}\nSOLUTION: check the formatting of the matrix file.\n",
                gene, ii + 1, solo_feature.features_number, matrix_file_name
            ));
        }
        if cell == 0 || cell > n_cb1 {
            return Err(format!(
                "Exiting because of fatal INPUT FILE error: cell index {} in entry {} is outside 1..{} in {}\nSOLUTION: check the formatting of the matrix file.\n",
                cell, ii + 1, n_cb1, matrix_file_name
            ));
        }
        if !(count1 >= 0.0 && count1 < u32::MAX as f64) {
            return Err(format!(
                "Exiting because of fatal INPUT FILE error: invalid count {} in entry {} in {}\nSOLUTION: check the formatting of the matrix file.\n",
                count1, ii + 1, matrix_file_name
            ));
        }
        entries.push([gene - 1, cell - 1, count1.round() as u32]);
    }

    entries.sort_by(|a, b| a[1].cmp(&b[1]).then(a[0].cmp(&b[0])));
    solo_feature.count_cell_gene_umi = entries.into_iter().flatten().collect();

    solo_feature.n_cb = 0;
    let mut ci_prev = u32::MAX;
    for ii in 0..n_tot as usize {
        let ci1 = solo_feature.count_cell_gene_umi[ii * stride + 1];
        if ci1 != ci_prev {
            ci_prev = ci1;
            solo_feature.n_cb += 1;
        }
    }

    solo_feature.ind_cb.resize(solo_feature.n_cb as usize, 0);
    solo_feature
        .count_cell_gene_umi_index
        .resize(solo_feature.n_cb as usize, 0);
    solo_feature
        .n_umi_per_cb
        .resize(solo_feature.n_cb as usize, 0);
    solo_feature
        .n_gene_per_cb
        .resize(solo_feature.n_cb as usize, 0);
    solo_feature
        .n_read_per_cb
        .resize(solo_feature.n_cb as usize, 0);

    solo_feature.n_cb = u32::MAX;
    ci_prev = u32::MAX;
    for ii in 0..n_tot as usize {
        let ci1 = solo_feature.count_cell_gene_umi[ii * stride + 1];
        if ci1 != ci_prev {
            ci_prev = ci1;
            solo_feature.n_cb = solo_feature.n_cb.wrapping_add(1);
            solo_feature.ind_cb[solo_feature.n_cb as usize] = ci1;
            solo_feature.count_cell_gene_umi_index[solo_feature.n_cb as usize] =
                (ii * stride) as u32;
        }
        let cb = solo_feature.n_cb as usize;
        solo_feature.n_gene_per_cb[cb] += 1;
        solo_feature.n_umi_per_cb[cb] += solo_feature.count_cell_gene_umi[ii * stride + 2];
        solo_feature.count_cell_gene_umi[ii * stride + 1] =
            solo_feature.count_cell_gene_umi[ii * stride + 2];
    }

    // C++ leaves nCB at the index of the last cell (one less than the number of cells), so the
    // last cell never takes part in filtering; star-rs uses the number of cells.
    solo_feature.n_cb = solo_feature.n_cb.wrapping_add(1);

    // load barcodes: C++ resizes cbWLstr to nCB1 and getline()s each (empty past EOF)
    let mut barcodes = barcodes_open()?;
    p_solo.cb_wl_str = Vec::with_capacity(n_cb1 as usize);
    let mut line = String::new();
    for _ in 0..n_cb1 {
        line.clear();
        let n = barcodes.read_line(&mut line).map_err(|err| {
            format!("EXITING because of fatal INPUT FILE error: could not read barcodes file: {err}\n")
        })?;
        if n > 0 && line.ends_with('\n') {
            line.pop();
        }
        p_solo.cb_wl_str.push(line.clone());
    }

    Ok(())
}
