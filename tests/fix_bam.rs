//! Regression tests for the BAM / transcriptome / SJ / variation fixes.

use star_rs::cli::run_cli;
use star_rs::*;
use std::io::Read;
use std::path::{Path, PathBuf};

fn temp_dir(label: &str) -> PathBuf {
    let unique = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap()
        .as_nanos();
    let d = std::env::temp_dir().join(format!(
        "star_rs_fix_bam_{label}_{}_{}",
        std::process::id(),
        unique
    ));
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn inflate(path: &Path) -> Vec<u8> {
    let compressed = std::fs::read(path).unwrap();
    let mut raw = Vec::new();
    flate2::read::MultiGzDecoder::new(&compressed[..])
        .read_to_end(&mut raw)
        .unwrap();
    raw
}

/// BAM records (without header) of a decompressed BAM stream.
fn bam_records(raw: &[u8]) -> Vec<Vec<u8>> {
    let rd = |o: usize| u32::from_le_bytes(raw[o..o + 4].try_into().unwrap()) as usize;
    let mut o = 8 + rd(4);
    let n_ref = rd(o);
    o += 4;
    for _ in 0..n_ref {
        o += 4 + rd(o) + 4;
    }
    let mut out = Vec::new();
    while o < raw.len() {
        let n = rd(o) + 4;
        out.push(raw[o..o + n].to_vec());
        o += n;
    }
    out
}

/// Splits a BGZF file into its blocks' decompressed payloads.
fn bgzf_blocks(data: &[u8]) -> Vec<Vec<u8>> {
    let mut blocks = Vec::new();
    let mut o = 0;
    while o < data.len() {
        let bsize = u16::from_le_bytes([data[o + 16], data[o + 17]]) as usize + 1;
        let mut payload = Vec::new();
        flate2::read::GzDecoder::new(&data[o..o + bsize])
            .read_to_end(&mut payload)
            .unwrap();
        blocks.push(payload);
        o += bsize;
    }
    blocks
}

// ---------------------------------------------------------------- attributes

#[test]
fn bam_attr_int_uses_smallest_type_like_bam_attr_array_write_int() {
    let cases: [(i64, u8, usize); 10] = [
        (1, b'C', 1),
        (255, b'C', 1),
        (-1, b'c', 1),
        (-127, b'c', 1),
        (-128, b's', 2), // upstream uses x >= -127 for int8
        (-32768, b'i', 4),
        (300, b'S', 2),
        (-300, b's', 2),
        (70000, b'I', 4),
        (-70000, b'i', 4),
    ];
    for (x, ty, size) in cases {
        let mut out = Vec::new();
        bam_attr_push_int(&mut out, x, b"NH").unwrap();
        assert_eq!(&out[..2], b"NH");
        assert_eq!(out[2], ty, "type for {x}");
        assert_eq!(out.len(), 3 + size, "size for {x}");
    }
    let mut out = Vec::new();
    bam_attr_push_int(&mut out, 1 << 40, b"NH").unwrap_err();
}

// ---------------------------------------------------------------- BGZF

#[test]
fn bgzf_level_follows_htslib_mode_string() {
    assert_eq!(bgzf_level_from_out_bam_compression(-1), 1);
    assert_eq!(bgzf_level_from_out_bam_compression(10), 1);
    assert_eq!(bgzf_level_from_out_bam_compression(0), 0);
    assert_eq!(bgzf_level_from_out_bam_compression(1), 1);
    assert_eq!(bgzf_level_from_out_bam_compression(9), 9);
}

#[test]
fn bgzf_header_in_own_block_data_in_0xff00_blocks_and_eof() {
    let header = bamfunctions_l77_outbamwriteheader("@HD\tVN:1.4\n", &["chr1".to_string()], &[1000]);
    assert_eq!(bam_header_len(&header), header.len());
    let mut bam = header.clone();
    let data: Vec<u8> = (0..200_000u32).map(|i| (i * 7 % 251) as u8).collect();
    bam.extend_from_slice(&data);
    for level in [-1, 0, 1, 6, 10] {
        let out = bgzf_compress_bam(&bam, level).unwrap();
        let blocks = bgzf_blocks(&out);
        assert_eq!(blocks[0], header);
        assert!(blocks.last().unwrap().is_empty(), "EOF block");
        let data_blocks = &blocks[1..blocks.len() - 1];
        assert!(data_blocks[..data_blocks.len() - 1]
            .iter()
            .all(|b| b.len() == 0xff00));
        assert_eq!(data_blocks.concat(), data);
    }
}

// ---------------------------------------------------------------- bamRemoveDuplicates

/// BAM record as u32 words (as STAR keeps them in memory).
fn dedup_record(chr: i32, pos: u32, flag: u32, cigar: &[u32], mpos: u32, name: &[u8], nh: u8, as_: u8) -> Vec<u32> {
    let mut b = Vec::new();
    let l_seq = 4u32;
    b.extend_from_slice(&0u32.to_le_bytes()); // block_size, set below
    b.extend_from_slice(&chr.to_le_bytes());
    b.extend_from_slice(&pos.to_le_bytes());
    b.extend_from_slice(&((name.len() as u32 + 1) | (255 << 8)).to_le_bytes());
    b.extend_from_slice(&((flag << 16) | cigar.len() as u32).to_le_bytes());
    b.extend_from_slice(&l_seq.to_le_bytes());
    b.extend_from_slice(&chr.to_le_bytes());
    b.extend_from_slice(&mpos.to_le_bytes());
    b.extend_from_slice(&0u32.to_le_bytes());
    b.extend_from_slice(name);
    b.push(0);
    for c in cigar {
        b.extend_from_slice(&c.to_le_bytes());
    }
    b.extend_from_slice(&[0x12, 0x48]);
    b.extend_from_slice(&[30; 4]);
    b.extend_from_slice(b"NHC");
    b.push(nh);
    b.extend_from_slice(b"ASC");
    b.push(as_);
    let block_size = (b.len() - 4) as u32;
    b[0..4].copy_from_slice(&block_size.to_le_bytes());
    while b.len() % 4 != 0 {
        b.push(0);
    }
    b.chunks(4)
        .map(|c| u32::from_le_bytes(c.try_into().unwrap()))
        .collect()
}

fn flag(rec: &[u32]) -> u32 {
    rec[4] >> 16
}

#[test]
fn bam_remove_duplicates_soft_clip_only_cigar_is_an_error_not_a_panic() {
    let s_only = [(4u32 << 4) | 4];
    let mut recs = vec![
        dedup_record(0, 100, 99, &s_only, 300, b"a", 1, 4),
        dedup_record(0, 300, 147, &s_only, 100, b"a", 1, 4),
    ];
    let err = bamremoveduplicates_l114_bamremoveduplicates(&mut recs, 0, false).unwrap_err();
    assert!(err.contains("only soft-clipping"), "{err}");
}

#[test]
fn bam_remove_duplicates_does_not_validate_multimappers() {
    // multimappers are only flagged, never compared: no CIGAR needed
    let mut recs = vec![
        dedup_record(0, 100, 99, &[], 300, b"m", 2, 4),
        dedup_record(0, 300, 147, &[], 100, b"m", 2, 4),
    ];
    bamremoveduplicates_l114_bamremoveduplicates(&mut recs, 0, true).unwrap();
    assert!(recs.iter().all(|r| flag(r) & 0x400 != 0));
    let mut recs = vec![
        dedup_record(0, 100, 99, &[], 300, b"m", 2, 4),
        dedup_record(0, 300, 147, &[], 100, b"m", 2, 4),
    ];
    bamremoveduplicates_l114_bamremoveduplicates(&mut recs, 0, false).unwrap();
    assert!(recs.iter().all(|r| flag(r) & 0x400 == 0));
}

#[test]
fn bam_remove_duplicates_groups_by_chromosome_and_keeps_best_pair() {
    let m4 = [4u32 << 4];
    // coordinate-sorted: chr0 pairs a (AS 3), b (AS 4); chr1 pair c
    let mut recs = vec![
        dedup_record(0, 100, 99, &m4, 300, b"a", 1, 3),
        dedup_record(0, 100, 99, &m4, 300, b"b", 1, 4),
        dedup_record(0, 300, 147, &m4, 100, b"a", 1, 3),
        dedup_record(0, 300, 147, &m4, 100, b"b", 1, 4),
        dedup_record(1, 100, 99, &m4, 300, b"c", 1, 3),
        dedup_record(1, 300, 147, &m4, 100, b"c", 1, 3),
    ];
    bamremoveduplicates_l114_bamremoveduplicates(&mut recs, 0, false).unwrap();
    let dup: Vec<bool> = recs.iter().map(|r| flag(r) & 0x400 != 0).collect();
    assert_eq!(dup, vec![true, false, true, false, false, false]);
}

// ---------------------------------------------------------------- transcriptome

#[test]
fn align_to_transcript_min_overlap_left_of_transcript_returns_minus_one() {
    let mut a = Transcript::default();
    a.n_exons = 1;
    a.exons[0][EX_G] = 50;
    a.exons[0][EX_L] = 100;
    let ex_se = [0u32, 99];
    assert_eq!(
        transcriptome_classifyalign_l93_aligntotranscriptminoverlap(&a, 100, &ex_se, 1, 0),
        -1
    );
}

// ---------------------------------------------------------------- variation

#[test]
fn scan_vcf_follows_upstream_genotype_parsing() {
    let mut chr_index = std::collections::BTreeMap::new();
    chr_index.insert("chr1".to_string(), 0u64);
    let vcf = "\
chr1\t11\t.\tA\tC\t.\t.\t.\tGT\t./1
chr1\t12\t.\tA\tC\t.\t.\t.\tGT\t1x0
chr1\t13\t.\tA\tC\t.\t.\t.\tGT
chr1\t14\t.\tA\tC\t.\t.\t.\tGT\t0/1
chrZ\t15\t.\tA\tC\t.\t.\t.\tGT\t0/1
chr1\t16\t.\tA\tC\t.\t.\t.\tGT\t0/1/1
";
    let mut snp = SNP::default();
    let mut log = String::new();
    let n_homoz =
        variation_scanvcf_with_log(vcf, "v.vcf", &mut snp, &[1000], &chr_index, false, &mut log)
            .unwrap();
    assert_eq!(n_homoz, 0);
    // '.' is allele 0 (atoi); any separator character is accepted; a line
    // without a sample column is an undefined genotype and does not swallow
    // the next line
    assert_eq!(snp.loci_v, vec![1010, 1011, 1013]);
    assert!(log.contains("chromosome 'chrZ' not found in Genome fasta file"));
    assert!(log.contains("more than 2 alleles per sample for line number 6"));
}

#[test]
fn wasp_parameters_follow_upstream_checks_and_fail_fast() {
    let mut p = Parameters {
        var_vcf_file: "-".to_string(),
        wasp_output_mode: "Bad".to_string(),
        ..Default::default()
    };
    assert!(variation_wasp_parameters(&mut p)
        .unwrap_err()
        .contains("unknown/unimplemented --waspOutputMode option: Bad"));
    p.wasp_output_mode = "SAMtag".to_string();
    assert!(variation_wasp_parameters(&mut p)
        .unwrap_err()
        .contains("requires VCF file"));
    p.var_vcf_file = "x.vcf".to_string();
    p.out_sam_type = vec!["SAM".to_string()];
    assert!(variation_wasp_parameters(&mut p)
        .unwrap_err()
        .contains("requires output to BAM file"));
    p.out_sam_type = vec!["BAM".to_string(), "Unsorted".to_string()];
    assert!(variation_wasp_parameters(&mut p)
        .unwrap_err()
        .contains("not supported in star-rs"));
    p.wasp_output_mode = "None".to_string();
    variation_wasp_parameters(&mut p).unwrap();
    assert!(p.var_yes && !p.wasp_yes);
}

// ---------------------------------------------------------------- end to end

struct Fixture {
    dir: PathBuf,
    genome: PathBuf,
    chr1: String,
}

fn rc(s: &str) -> String {
    s.bytes()
        .rev()
        .map(|b| match b {
            b'A' => 'T',
            b'C' => 'G',
            b'G' => 'C',
            _ => 'A',
        })
        .collect()
}

fn fixture(label: &str, gtf: &str) -> Fixture {
    let dir = temp_dir(label);
    let mut state: u64 = 0x9e37_79b9_7f4a_7c15;
    let mut seq = |n: usize| -> String {
        (0..n)
            .map(|_| {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                b"ACGT"[(state % 4) as usize] as char
            })
            .collect()
    };
    let chr1 = seq(6000);
    let chr2 = seq(6000);
    std::fs::write(dir.join("g.fa"), format!(">chr1\n{chr1}\n>chr2\n{chr2}\n")).unwrap();
    std::fs::write(dir.join("a.gtf"), gtf).unwrap();
    let genome = dir.join("genome");
    std::fs::create_dir_all(&genome).unwrap();
    let s = |p: &Path| p.to_string_lossy().to_string();
    let mut args = vec![
        "STAR",
        "--runMode",
        "genomeGenerate",
        "--genomeSAindexNbases",
        "6",
    ]
    .into_iter()
    .map(String::from)
    .collect::<Vec<_>>();
    args.extend([
        "--genomeDir".to_string(),
        s(&genome),
        "--genomeFastaFiles".to_string(),
        s(&dir.join("g.fa")),
        "--outFileNamePrefix".to_string(),
        format!("{}/", s(&genome)),
    ]);
    if !gtf.is_empty() {
        args.extend([
            "--sjdbGTFfile".to_string(),
            s(&dir.join("a.gtf")),
            "--sjdbOverhang".to_string(),
            "49".to_string(),
        ]);
    }
    run_cli(&args).unwrap();
    Fixture { dir, genome, chr1 }
}

fn align(f: &Fixture, out: &str, reads: &[&Path], extra: &[&str]) -> Result<PathBuf, String> {
    let prefix = f.dir.join(out);
    std::fs::create_dir_all(&prefix).unwrap();
    let mut args = vec![
        "STAR".to_string(),
        "--genomeDir".to_string(),
        f.genome.to_string_lossy().to_string(),
        "--outFileNamePrefix".to_string(),
        format!("{}/", prefix.to_string_lossy()),
        "--readFilesIn".to_string(),
    ];
    args.extend(reads.iter().map(|r| r.to_string_lossy().to_string()));
    args.extend(extra.iter().map(|s| s.to_string()));
    run_cli(&args)?;
    Ok(prefix)
}

fn write_fq(path: &Path, reads: &[(String, String)]) {
    let mut s = String::new();
    for (name, seq) in reads {
        s.push_str(&format!("@{name}\n{seq}\n+\n{}\n", "I".repeat(seq.len())));
    }
    std::fs::write(path, s).unwrap();
}

#[test]
fn sorted_bam_with_only_unmapped_reads_has_one_header_and_no_panic() {
    let f = fixture("unmapped", "");
    let reads: Vec<(String, String)> = (0..20)
        .map(|i| (format!("u{i}"), "ACGT".repeat(5) + &"T".repeat(30)))
        .collect();
    let fq = f.dir.join("u.fq");
    write_fq(&fq, &reads);
    let out = align(
        &f,
        "u",
        &[&fq],
        &["--outSAMtype", "BAM", "SortedByCoordinate", "--outSAMunmapped", "Within"],
    )
    .unwrap();
    let raw = inflate(&out.join("Aligned.sortedByCoord.out.bam"));
    assert_eq!(raw.windows(4).filter(|w| w == b"BAM\x01").count(), 1);
    assert_eq!(bam_records(&raw).len(), 20);
    std::fs::remove_dir_all(&f.dir).unwrap();
}

#[test]
fn sorted_bam_multi_chunk_single_header_and_sorted_records() {
    let f = fixture("multichunk", "");
    let mut r1 = Vec::new();
    let mut r2 = Vec::new();
    for i in 0..4000usize {
        let s = (i * 13) % 5500;
        r1.push((format!("p{i}"), f.chr1[s..s + 50].to_string()));
        r2.push((format!("p{i}"), rc(&f.chr1[s + 250..s + 300])));
    }
    let fq1 = f.dir.join("m1.fq");
    let fq2 = f.dir.join("m2.fq");
    write_fq(&fq1, &r1);
    write_fq(&fq2, &r2);
    let out = align(
        &f,
        "m",
        &[&fq1, &fq2],
        &[
            "--outSAMtype",
            "BAM",
            "Unsorted",
            "SortedByCoordinate",
            "--outBAMsortingBinsN",
            "4",
            "--limitIObufferSize",
            "220000",
            "220000",
        ],
    )
    .unwrap();
    let raw = inflate(&out.join("Aligned.sortedByCoord.out.bam"));
    assert_eq!(raw.windows(4).filter(|w| w == b"BAM\x01").count(), 1);
    let recs = bam_records(&raw);
    assert_eq!(recs.len(), 8000);
    let key = |r: &Vec<u8>| {
        (
            i32::from_le_bytes(r[4..8].try_into().unwrap()) as u32,
            i32::from_le_bytes(r[8..12].try_into().unwrap()),
        )
    };
    assert!(recs.windows(2).all(|w| key(&w[0]) <= key(&w[1])));
    // NH is written with the smallest integer type, as upstream
    assert!(recs.iter().all(|r| r.windows(4).any(|w| w == b"NHC\x01")));
    let unsorted = bam_records(&inflate(&out.join("Aligned.out.bam")));
    assert_eq!(unsorted.len(), 8000);
    std::fs::remove_dir_all(&f.dir).unwrap();
}

#[test]
fn read_name_longer_than_bam_limit_is_an_error() {
    let f = fixture("longname", "");
    let fq = f.dir.join("l.fq");
    write_fq(&fq, &[("n".repeat(300), f.chr1[100..150].to_string())]);
    let err = align(&f, "l", &[&fq], &["--outSAMtype", "BAM", "Unsorted"]).unwrap_err();
    assert!(err.contains("read name is too long for BAM output"), "{err}");
    std::fs::remove_dir_all(&f.dir).unwrap();
}

#[test]
fn sj_out_filters_with_negative_minimums_disable_output_like_upstream() {
    let gtf = "";
    let f = fixture("sjfilter", gtf);
    // reads spanning a GT/AG-free novel junction would be filtered by motif;
    // build reads that splice chr1[1000..1025] + chr1[2000..2025] repeatedly
    let mut reads = Vec::new();
    for i in 0..20usize {
        let a = 1000 - i;
        let seq = format!("{}{}", &f.chr1[a..1025], &f.chr1[2000..2025 + i]);
        reads.push((format!("s{i}"), seq));
    }
    let fq = f.dir.join("s.fq");
    write_fq(&fq, &reads);
    let base = align(&f, "base", &[&fq], &["--outSJfilterOverhangMin", "5", "5", "5", "5"]).unwrap();
    let neg = align(
        &f,
        "neg",
        &[&fq],
        &[
            "--outSJfilterOverhangMin",
            "-1",
            "-1",
            "-1",
            "-1",
        ],
    )
    .unwrap();
    let base_sj = std::fs::read_to_string(base.join("SJ.out.tab")).unwrap();
    let neg_sj = std::fs::read_to_string(neg.join("SJ.out.tab")).unwrap();
    // with -1 (= UINT_MAX as unsigned) no junction passes the overhang filter
    assert!(neg_sj.is_empty(), "{neg_sj}");
    assert!(!base_sj.is_empty(), "the junction passes with non-negative minimums");
    let err = align(&f, "short", &[&fq], &["--outSJfilterCountUniqueMin", "1", "1"]).unwrap_err();
    assert!(err.contains("requires 4 values"), "{err}");
    std::fs::remove_dir_all(&f.dir).unwrap();
}

#[test]
fn transcriptome_bam_contains_projections_of_all_genomic_alignments() {
    // the same 50-base sequence on chr1 and chr2, each inside a transcript
    let f = fixture("trdup", "");
    let dir = f.dir.clone();
    let mut state: u64 = 12345;
    let mut seq = |n: usize| -> String {
        (0..n)
            .map(|_| {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                b"ACGT"[(state % 4) as usize] as char
            })
            .collect()
    };
    let shared = seq(200);
    let chr1 = format!("{}{}{}", seq(1000), shared, seq(1000));
    let chr2 = format!("{}{}{}", seq(1500), shared, seq(1000));
    std::fs::write(dir.join("d.fa"), format!(">chr1\n{chr1}\n>chr2\n{chr2}\n")).unwrap();
    std::fs::write(
        dir.join("d.gtf"),
        "chr1\tt\texon\t901\t1300\t.\t+\t.\tgene_id \"GA\"; transcript_id \"TA\";\n\
         chr2\tt\texon\t1401\t1800\t.\t+\t.\tgene_id \"GB\"; transcript_id \"TB\";\n",
    )
    .unwrap();
    let genome = dir.join("dgenome");
    std::fs::create_dir_all(&genome).unwrap();
    let s = |p: &Path| p.to_string_lossy().to_string();
    run_cli(&[
        "STAR".to_string(),
        "--runMode".to_string(),
        "genomeGenerate".to_string(),
        "--genomeSAindexNbases".to_string(),
        "6".to_string(),
        "--genomeDir".to_string(),
        s(&genome),
        "--genomeFastaFiles".to_string(),
        s(&dir.join("d.fa")),
        "--sjdbGTFfile".to_string(),
        s(&dir.join("d.gtf")),
        "--sjdbOverhang".to_string(),
        "49".to_string(),
        "--outFileNamePrefix".to_string(),
        format!("{}/", s(&genome)),
    ])
    .unwrap();
    let fq = dir.join("t.fq");
    write_fq(&fq, &[("t1".to_string(), shared[50..100].to_string())]);
    let prefix = dir.join("tq");
    std::fs::create_dir_all(&prefix).unwrap();
    run_cli(&[
        "STAR".to_string(),
        "--genomeDir".to_string(),
        s(&genome),
        "--readFilesIn".to_string(),
        s(&fq),
        "--quantMode".to_string(),
        "TranscriptomeSAM".to_string(),
        "--outFileNamePrefix".to_string(),
        format!("{}/", s(&prefix)),
    ])
    .unwrap();
    let recs = bam_records(&inflate(&prefix.join("Aligned.toTranscriptome.out.bam")));
    assert_eq!(recs.len(), 2, "one projection per genomic alignment");
    let tids: Vec<i32> = recs
        .iter()
        .map(|r| i32::from_le_bytes(r[4..8].try_into().unwrap()))
        .collect();
    assert_ne!(tids[0], tids[1]);
    std::fs::remove_dir_all(&dir).unwrap();
}

// ---------------------------------------------------------------- signalFromBAM (F30)

#[test]
fn signal_from_bam_rejects_bad_reference_ids_and_positions_without_panic() {
    use star_rs::parameters_chimeric::{OutWigFlags, SignalFromBamRecord};
    let p = Parameters {
        out_wig_flags: OutWigFlags {
            yes: true,
            strand: true,
            type_: 1,
            format: 0,
            norm: 1,
        },
        out_wig_references_prefix: "-".to_string(),
        ..Default::default()
    };
    let names = vec!["chr1".to_string()];
    let lens = vec![100u32];
    let rec = |tid: i32, pos: u32, flag: u16, cigar: Vec<u32>| SignalFromBamRecord {
        tid,
        pos,
        flag,
        cigar,
        nh: Some(1),
    };
    // reference id outside the header
    let err = signalfrombam_l5_signalfrombam("s", &p, &names, &lens, &[rec(3, 10, 0, vec![10 << 4])])
        .unwrap_err();
    assert!(err.contains("reference id 3"), "{err}");
    // read1_5p on the reverse strand with no reference-consuming operation at
    // position 0: upstream writes before the signal array
    let err = signalfrombam_l5_signalfrombam(
        "s",
        &p,
        &names,
        &lens,
        &[rec(0, 0, 0x10, vec![(10 << 4) | 4])],
    )
    .unwrap_err();
    assert!(err.contains("extends past chromosome"), "{err}");
    // read1_5p forward strand past the chromosome end
    let err = signalfrombam_l5_signalfrombam("s", &p, &names, &lens, &[rec(0, 500, 0, vec![10 << 4])])
        .unwrap_err();
    assert!(err.contains("extends past chromosome"), "{err}");
    // valid record works
    let ok = signalfrombam_l5_signalfrombam("s", &p, &names, &lens, &[rec(0, 10, 0, vec![10 << 4])])
        .unwrap();
    assert_eq!(ok.n_unique, 1.0);
}
