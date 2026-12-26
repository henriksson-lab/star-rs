#![allow(non_snake_case)]
#![allow(non_camel_case_types)]
#![allow(unused_imports)]

use crate::*;

#[doc = "Original `sjdbLoadFromFiles` at STAR/source/sjdbLoadFromFiles.cpp:6. Args: P: Parameters, sjdbLoci: SjdbClass"]
pub fn sjdbloadfromfiles_l6_sjdbloadfromfiles(
    p: &crate::parameters_chimeric::Parameters,
    sjdb_loci: &mut crate::sjdb_class::SjdbClass,
) -> Result<String, String> {
    let mut log_main = String::new();

    if p.p_ge.sjdb_file_chr_start_end.first().map(|v| v.as_str()) != Some("-") {
        for file_name in &p.p_ge.sjdb_file_chr_start_end {
            // Bytes, converted lossily: C++ accepts arbitrary bytes.
            let contents = std::fs::read(file_name)
                .map(|b| String::from_utf8_lossy(&b).into_owned())
                .map_err(|_| {
                format!(
                    "FATAL INPUT error, could not open input file pGe.sjdbFileChrStartEnd={}\n",
                    file_name
                )
            })?;

            let mut loaded = crate::sjdb_class::SjdbClass::default();
            sjdbloadfromstream_l2_sjdbloadfromstream(&contents, &mut loaded);
            for ii in 0..loaded.chr.len() {
                // C++ keeps such junctions; uint arithmetic then wraps and
                // sjdbPrepare reads outside the genome (segfault for start 0
                // on the - strand). Skip them, like invalid GTF exons (CORE-D11).
                if loaded.start[ii] == 0 || loaded.end[ii] < loaded.start[ii] {
                    log_main.push_str(&crate::error_warning::warning_message_stderr(&format!(
                        "while processing pGe.sjdbFileChrStartEnd={}: junction {} {} {} {} does not have valid 1-based coordinates (start>=1, end>=start), will skip this junction\n",
                        file_name, loaded.chr[ii], loaded.start[ii], loaded.end[ii], loaded.str_[ii]
                    )));
                    continue;
                }
                sjdb_loci.chr.push(std::mem::take(&mut loaded.chr[ii]));
                sjdb_loci.start.push(loaded.start[ii]);
                sjdb_loci.end.push(loaded.end[ii]);
                sjdb_loci.str_.push(loaded.str_[ii]);
            }
            sjdb_loci.priority.resize(sjdb_loci.chr.len(), 10);

            let raw_time = std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .map(|duration| duration.as_secs() as libc::time_t)
                .unwrap_or(0);
            log_main.push_str(&format!(
                "{}   Loaded database junctions from the pGe.sjdbFileChrStartEnd file(s), total number of junctions:{}\n\n",
                timefunctions_l14_timemonthdaytime(raw_time),
                sjdb_loci.chr.len()
            ));
        }
    }

    Ok(log_main)
}
