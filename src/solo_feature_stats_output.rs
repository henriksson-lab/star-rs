#![allow(non_snake_case)]
#![allow(non_camel_case_types)]
#![allow(unused_imports)]

use crate::*;

/// Destination of the statsOutput files: in memory (`SoloStatsOutput`, library API) or streamed
/// to disk (a5-5: CellReads.stats has one row per observed CB, millions on 10x data).
trait SoloStatsSink {
    /// Starts the next file (C++ ofstrOpen); the previous one is finished.
    fn open(&mut self, path: &str) -> Result<(), String>;
    fn write(&mut self, s: &str) -> Result<(), String>;
    fn finish(&mut self) -> Result<(), String>;
}

#[derive(Default)]
struct SoloStatsMemory {
    files: std::collections::BTreeMap<String, String>,
    current: Option<String>,
}

impl SoloStatsSink for SoloStatsMemory {
    fn open(&mut self, path: &str) -> Result<(), String> {
        self.files.entry(path.to_string()).or_default();
        self.current = Some(path.to_string());
        Ok(())
    }
    fn write(&mut self, s: &str) -> Result<(), String> {
        if let Some(path) = &self.current
            && let Some(contents) = self.files.get_mut(path)
        {
            contents.push_str(s);
        }
        Ok(())
    }
    fn finish(&mut self) -> Result<(), String> {
        self.current = None;
        Ok(())
    }
}

#[derive(Default)]
struct SoloStatsDisk {
    current: Option<crate::solo_common::SoloOutFile>,
}

impl SoloStatsSink for SoloStatsDisk {
    fn open(&mut self, path: &str) -> Result<(), String> {
        self.finish()?;
        self.current = Some(crate::solo_common::SoloOutFile::create(
            path,
            crate::solo_common::solo_output_error_id(path),
        )?);
        Ok(())
    }
    fn write(&mut self, s: &str) -> Result<(), String> {
        match self.current.as_mut() {
            Some(out) => out.write_str(s),
            None => Ok(()),
        }
    }
    fn finish(&mut self) -> Result<(), String> {
        match self.current.take() {
            Some(out) => out.close(),
            None => Ok(()),
        }
    }
}

#[doc = "Original `SoloFeature::statsOutput` at STAR/source/SoloFeature_statsOutput.cpp:6. Args: "]
pub fn solofeature_statsoutput_l6_solofeature_statsoutput(
    solo_feature: &crate::solo_feature::SoloFeature,
    p: &crate::parameters_chimeric::Parameters,
    p_solo: &crate::parameters_solo::ParametersSolo,
    g_stats_all: &crate::stats::Stats,
    ra_chunks: &[crate::read_align::ReadAlign],
) -> crate::solo_filtered_cells::SoloStatsOutput {
    let mut sink = SoloStatsMemory::default();
    // the memory sink never fails
    let _ = stats_output_to(solo_feature, p, p_solo, g_stats_all, ra_chunks, &mut sink);
    crate::solo_filtered_cells::SoloStatsOutput { files: sink.files }
}

/// `SoloFeature::statsOutput` writing Summary.csv, UMIperCellSorted.txt and CellReads.stats
/// straight to their files, as C++ does.
pub fn solofeature_statsoutput_write_files(
    solo_feature: &crate::solo_feature::SoloFeature,
    p: &crate::parameters_chimeric::Parameters,
    p_solo: &crate::parameters_solo::ParametersSolo,
    g_stats_all: &crate::stats::Stats,
    ra_chunks: &[crate::read_align::ReadAlign],
) -> Result<(), String> {
    let mut sink = SoloStatsDisk::default();
    stats_output_to(solo_feature, p, p_solo, g_stats_all, ra_chunks, &mut sink)
}

fn stats_output_to(
    solo_feature: &crate::solo_feature::SoloFeature,
    p: &crate::parameters_chimeric::Parameters,
    p_solo: &crate::parameters_solo::ParametersSolo,
    g_stats_all: &crate::stats::Stats,
    ra_chunks: &[crate::read_align::ReadAlign],
    sink: &mut dyn SoloStatsSink,
) -> Result<(), String> {
    use std::fmt::Write;

    let default_bar_sum = SoloReadBarcode::default();
    let default_feat_sum = SoloReadFeature::default();
    let read_bar_sum = solo_feature.read_bar_sum.as_ref().unwrap_or(&default_bar_sum);
    let read_feat_sum = solo_feature
        .read_feat_sum
        .as_ref()
        .unwrap_or(&default_feat_sum);
    let fmt = solo_format_double;

    let mut summary = String::new();
    writeln!(summary, "Number of Reads,{}", g_stats_all.read_n).unwrap();
    writeln!(
        summary,
        "Reads With Valid Barcodes,{}",
        fmt(1.0_f64
            - (read_bar_sum.stats.v.iter().take(9).sum::<u64>()
                + read_feat_sum
                    .stats
                    .v
                    .get(SOLO_READ_FEATURE_STAT_NO_TOO_MANY_WL_MATCHES)
                    .copied()
                    .unwrap_or(0)
                + read_feat_sum
                    .stats
                    .v
                    .get(SOLO_READ_FEATURE_STAT_NO_MM_TO_WL_WITHOUT_EXACT)
                    .copied()
                    .unwrap_or(0)) as f64
                / g_stats_all.read_n as f64)
    )
    .unwrap();
    writeln!(
        summary,
        "Sequencing Saturation,{}",
        fmt(1.0_f64
            - read_feat_sum
                .stats
                .v
                .get(SOLO_READ_FEATURE_STAT_YES_UMIS)
                .copied()
                .unwrap_or(0) as f64
                / read_feat_sum
                    .stats
                    .v
                    .get(SOLO_READ_FEATURE_STAT_YES_SUB_WL_MATCH_UNIQUE_FEATURE)
                    .copied()
                    .unwrap_or(0) as f64)
    )
    .unwrap();

    if p_solo.solo_type != SOLO_TYPE_SMART_SEQ {
        let mut q30 = 0_u64;
        let mut ntot = 0_u64;
        for ix in 0..256_usize {
            let n = read_bar_sum.qual_hist.get(ix).copied().unwrap_or(0);
            ntot += n;
            if ix >= p.read_quality_score_base as usize + 30 {
                q30 += n;
            }
        }
        writeln!(summary, "Q30 Bases in CB+UMI,{}", fmt(q30 as f64 / ntot as f64)).unwrap();
    }

    {
        let mut q30 = 0_u64;
        let mut ntot = 0_u64;
        for chunk in ra_chunks.iter().take(p.run_thread_n as usize) {
            for imate in 0..p.read_nmates as usize {
                for ix in 0..256_usize {
                    let n = chunk
                        .qual_hist
                        .get(imate)
                        .and_then(|mate_hist| mate_hist.get(ix))
                        .copied()
                        .unwrap_or(0);
                    ntot += n;
                    if ix >= p.read_quality_score_base as usize + 30 {
                        q30 += n;
                    }
                }
            }
        }
        writeln!(
            summary,
            "Q30 Bases in RNA read,{}",
            fmt(q30 as f64 / ntot as f64)
        )
        .unwrap();
    }

    writeln!(
        summary,
        "Reads Mapped to Genome: Unique+Multiple,{}",
        fmt((g_stats_all.mapped_reads_u + g_stats_all.mapped_reads_m) as f64
            / g_stats_all.read_n as f64)
    )
    .unwrap();
    writeln!(
        summary,
        "Reads Mapped to Genome: Unique,{}",
        fmt(g_stats_all.mapped_reads_u as f64 / g_stats_all.read_n as f64)
    )
    .unwrap();

    let feature_names = [
        "SJ",
        "Transcript3p",
        "GeneFull",
        "GeneFull_ExonOverIntron",
        "GeneFull_Ex50pAS",
        "Gene",
        "VelocytoSimple",
        "Velocyto",
    ];
    let mapfeat = feature_names[solo_feature.feature_type as usize];
    write!(
        summary,
        "Reads Mapped to {}: Unique+Multiple {},",
        mapfeat, mapfeat
    )
    .unwrap();
    if p_solo.multi_map.yes_multi {
        writeln!(
            summary,
            "{}",
            fmt(read_feat_sum
                .stats
                .v
                .get(SOLO_READ_FEATURE_STAT_YES_WL_MATCH)
                .copied()
                .unwrap_or(0) as f64
                / g_stats_all.read_n as f64)
        )
        .unwrap();
    } else {
        summary.push_str("NoMulti\n");
    }

    writeln!(
        summary,
        "Reads Mapped to {}: Unique {},{}",
        mapfeat,
        mapfeat,
        fmt(read_feat_sum
            .stats
            .v
            .get(SOLO_READ_FEATURE_STAT_YES_SUB_WL_MATCH_UNIQUE_FEATURE)
            .copied()
            .unwrap_or(0) as f64
            / g_stats_all.read_n as f64)
    )
    .unwrap();

    let mut umi_per_cell_sorted = false;
    if p_solo
        .cell_filter
        .type_
        .first()
        .map(|x| x.as_str())
        .unwrap_or("None")
        != "None"
        && (solo_feature.feature_type == SOLO_FEATURE_GENE
            || solo_feature.feature_type == SOLO_FEATURE_GENE_FULL
            || solo_feature.feature_type == SOLO_FEATURE_GENE_FULL_EXON_OVER_INTRON
            || solo_feature.feature_type == SOLO_FEATURE_GENE_FULL_EX50P_AS)
    {
        writeln!(
            summary,
            "Estimated Number of Cells,{}",
            solo_feature.filtered_cells.n_cells
        )
        .unwrap();
        writeln!(
            summary,
            "Unique Reads in Cells Mapped to {},{}",
            mapfeat, solo_feature.filtered_cells.n_read_in_cells_unique
        )
        .unwrap();
        writeln!(
            summary,
            "Fraction of Unique Reads in Cells,{}",
            fmt(solo_feature.filtered_cells.n_read_in_cells_unique as f64
                / read_feat_sum
                    .stats
                    .v
                    .get(SOLO_READ_FEATURE_STAT_YES_SUB_WL_MATCH_UNIQUE_FEATURE)
                    .copied()
                    .unwrap_or(0) as f64)
        )
        .unwrap();
        writeln!(
            summary,
            "Mean Reads per Cell,{}",
            solo_feature.filtered_cells.mean_read_per_cell_unique
        )
        .unwrap();
        writeln!(
            summary,
            "Median Reads per Cell,{}",
            solo_feature.filtered_cells.median_read_per_cell_unique
        )
        .unwrap();
        writeln!(
            summary,
            "UMIs in Cells,{}",
            solo_feature.filtered_cells.n_umi_in_cells
        )
        .unwrap();
        writeln!(
            summary,
            "Mean UMI per Cell,{}",
            solo_feature.filtered_cells.mean_umi_per_cell
        )
        .unwrap();
        writeln!(
            summary,
            "Median UMI per Cell,{}",
            solo_feature.filtered_cells.median_umi_per_cell
        )
        .unwrap();
        writeln!(
            summary,
            "Mean {} per Cell,{}",
            mapfeat, solo_feature.filtered_cells.mean_gene_per_cell
        )
        .unwrap();
        writeln!(
            summary,
            "Median {} per Cell,{}",
            mapfeat, solo_feature.filtered_cells.median_gene_per_cell
        )
        .unwrap();
        writeln!(
            summary,
            "Total {} Detected,{}",
            mapfeat, solo_feature.filtered_cells.n_gene_detected
        )
        .unwrap();

        umi_per_cell_sorted = true;
    }
    // Summary.csv is complete here (a few lines)
    sink.open(&format!("{}Summary.csv", solo_feature.output_prefix))?;
    sink.write(&summary)?;
    sink.finish()?;
    drop(summary);

    let mut line = String::new();
    if umi_per_cell_sorted {
        sink.open(&format!("{}UMIperCellSorted.txt", solo_feature.output_prefix))?;
        for n in &solo_feature.n_umi_per_cb_sorted {
            if *n == 0 {
                break;
            }
            line.clear();
            writeln!(line, "{n}").unwrap();
            sink.write(&line)?;
        }
        sink.finish()?;
    }

    if p_solo
        .read_stats_yes
        .get(solo_feature.feature_type as usize)
        .copied()
        .unwrap_or(false)
    {
        let stat_names = [
            "cbMatch",
            "cbPerfect",
            "cbMMunique",
            "cbMMmultiple",
            "genomeU",
            "genomeM",
            "featureU",
            "featureM",
            "exonic",
            "intronic",
            "exonicAS",
            "intronicAS",
            "mito",
            "countedU",
            "countedM",
        ];
        sink.open(&format!("{}CellReads.stats", solo_feature.output_prefix))?;
        let mut cell_reads_stats = String::new();
        cell_reads_stats.push_str("CB");
        for sn in stat_names {
            write!(cell_reads_stats, "\t{sn}").unwrap();
        }
        cell_reads_stats.push_str("\tnUMIunique\tnGenesUnique\tnUMImulti\tnGenesMulti\n");

        cell_reads_stats.push_str("CBnotInPasslist");
        for cc in solo_feature.read_flag_counts.flag_counts_no_cb {
            write!(cell_reads_stats, "\t{cc}").unwrap();
        }
        cell_reads_stats.push_str("\t0\t0\t0\t0\n");
        sink.write(&cell_reads_stats)?;

        for (cb, counts) in &solo_feature.read_flag_counts.flag_counts {
            cell_reads_stats.clear();
            cell_reads_stats.push_str(&p_solo.cb_wl_str[*cb as usize]);
            for cc in counts.iter().take(SOLO_READ_FLAG_N_BITS) {
                write!(cell_reads_stats, "\t{cc}").unwrap();
            }

            let ind = solo_feature
                .ind_cb_wl
                .get(*cb as usize)
                .copied()
                .unwrap_or(u32::MAX);
            if ind == u32::MAX {
                cell_reads_stats.push_str("\t0\t0\t0\t0");
            } else {
                let ind = ind as usize;
                write!(
                    cell_reads_stats,
                    "\t{}\t{}",
                    solo_feature.n_umi_per_cb[ind], solo_feature.n_gene_per_cb[ind]
                )
                .unwrap();
                if solo_feature.n_umi_per_cb_multi.is_empty() {
                    cell_reads_stats.push_str("\t0\t0");
                } else {
                    write!(
                        cell_reads_stats,
                        "\t{}\t{}",
                        fmt(solo_feature.n_umi_per_cb_multi[ind]),
                        solo_feature.n_gene_per_cb_multi[ind]
                    )
                    .unwrap();
                }
            }
            cell_reads_stats.push('\n');
            sink.write(&cell_reads_stats)?;
        }
        sink.finish()?;
    }

    Ok(())
}
