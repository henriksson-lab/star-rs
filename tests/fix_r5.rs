//! Round-5 fix stream: C-locale whitespace in table readers, liftOver bytes,
//! lossy chromosome-name collisions, --sjdbInsertSave All Log.out lines,
//! solo header / duplicate features, direct API copies / tmp dir /
//! transcriptome, empty Aligned.out.sam on fatal errors.
#![allow(dead_code)]

use star_rs::cli::run_cli;
use std::path::{Path, PathBuf};

fn temp_dir(label: &str) -> PathBuf {
    let unique = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap()
        .as_nanos();
    let d = std::env::temp_dir().join(format!(
        "star_rs_fix_r5_{label}_{}_{}",
        std::process::id(),
        unique
    ));
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn s(p: &Path) -> String {
    p.to_string_lossy().to_string()
}

fn args(v: &[&str]) -> Vec<String> {
    std::iter::once("STAR")
        .chain(v.iter().copied())
        .map(str::to_string)
        .collect()
}

fn run_binary(args: &[&str]) -> Option<(i32, String, String)> {
    let bin = option_env!("CARGO_BIN_EXE_star-rs")?;
    let out = std::process::Command::new(bin).args(args).output().unwrap();
    Some((
        out.status.code().unwrap_or(-1),
        String::from_utf8_lossy(&out.stdout).into_owned(),
        String::from_utf8_lossy(&out.stderr).into_owned(),
    ))
}

struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }
    fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }
    fn seq(&mut self, n: usize) -> String {
        (0..n).map(|_| b"ACGT"[self.below(4)] as char).collect()
    }
}

fn chromosomes() -> Vec<String> {
    let mut rng = Rng(0x2545_f491_4f6c_dd1d);
    (0..2).map(|_| rng.seq(5_000)).collect()
}

/// Two 5 kb chromosomes, genome generated with the given GTF (bytes).
fn genome_with_gtf(label: &str, gtf: Option<&[u8]>) -> (PathBuf, PathBuf, Vec<String>) {
    let dir = temp_dir(label);
    let chrs = chromosomes();
    let mut fa = String::new();
    for (c, chr) in chrs.iter().enumerate() {
        fa.push_str(&format!(">chr{}\n{}\n", c + 1, chr));
    }
    std::fs::write(dir.join("g.fa"), fa).unwrap();
    let genome = dir.join("genome");
    std::fs::create_dir_all(&genome).unwrap();
    let mut a = args(&[
        "--runMode",
        "genomeGenerate",
        "--genomeSAindexNbases",
        "5",
        "--genomeDir",
        &s(&genome),
        "--genomeFastaFiles",
        &s(&dir.join("g.fa")),
        "--outFileNamePrefix",
        &format!("{}/", s(&genome)),
    ]);
    if let Some(g) = gtf {
        std::fs::write(dir.join("a.gtf"), g).unwrap();
        a.extend(args(&["--sjdbGTFfile", &s(&dir.join("a.gtf")), "--sjdbOverhang", "49"])[1..].iter().cloned());
    }
    run_cli(&a).unwrap();
    (dir, genome, chrs)
}

/// Reads from the two genes of `gene_gtf` (chr1 1001-1200 and 3001-3200).
fn gene_reads(chrs: &[String]) -> String {
    let mut fq = String::new();
    for i in 0..40 {
        let p = if i % 2 == 0 { 1000 + i * 2 } else { 3000 + i * 2 };
        fq.push_str(&format!("@r{i}\n{}\n+\n{}\n", &chrs[0][p..p + 60], "I".repeat(60)));
    }
    fq
}

fn gene_gtf(g1_name: &str, t2_id: &str) -> String {
    format!(
        "chr1\tt\texon\t1001\t1200\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"{g1_name}\"; gene_biotype \"protein_coding\";\n\
         chr1\tt\texon\t3001\t3200\t.\t+\t.\tgene_id \"G2\"; transcript_id \"{t2_id}\"; gene_name \"N2\"; gene_biotype \"protein_coding\";\n"
    )
}

// ---------------------------------------------------------------------------
// a3-1: geneInfo.tab / transcriptInfo.tab are split on C isspace only (as C++
// `>>`), so U+00A0 in gene_name and U+2009 in transcript_id stay in the name.

#[test]
fn c_whitespace_splitter_matches_cpp_streams() {
    use star_rs::io_utils::CWhitespace;
    let v: Vec<&str> = "a\u{a0}b c\x0bd\x0ce\r\nf\u{2009}g\u{3000}h\u{85}i"
        .split_c_whitespace()
        .collect();
    assert_eq!(v, ["a\u{a0}b", "c", "d", "e", "f\u{2009}g\u{3000}h\u{85}i"]);
}

#[test]
fn unicode_spaces_in_gene_and_transcript_names_do_not_shift_tables() {
    let gtf = gene_gtf("N\u{a0}xG", "T\u{2009}2");
    let (dir, genome, chrs) = genome_with_gtf("ws", Some(gtf.as_bytes()));
    std::fs::write(dir.join("r.fq"), gene_reads(&chrs)).unwrap();
    let out = dir.join("m");
    std::fs::create_dir_all(&out).unwrap();
    let res = run_cli(&args(&[
        "--genomeDir",
        &s(&genome),
        "--readFilesIn",
        &s(&dir.join("r.fq")),
        "--outFileNamePrefix",
        &format!("{}/", s(&out)),
        "--quantMode",
        "GeneCounts",
        "TranscriptomeSAM",
    ]))
    .unwrap();
    assert_eq!(res.exit_code, 0);
    let rpg = std::fs::read_to_string(out.join("ReadsPerGene.out.tab")).unwrap();
    let ids: Vec<&str> = rpg.lines().skip(4).map(|l| l.split('\t').next().unwrap()).collect();
    assert_eq!(ids, ["G1", "G2"], "{rpg}");
    let counts: Vec<&str> = rpg.lines().skip(4).map(|l| l.split('\t').nth(1).unwrap()).collect();
    assert_eq!(counts, ["20", "20"], "{rpg}");
    assert!(out.join("Aligned.toTranscriptome.out.bam").is_file());
}

// ---------------------------------------------------------------------------
// a2-1: liftOver copies GTF bytes unchanged ('\r' kept, no U+FFFD).

#[test]
fn liftover_keeps_crlf_and_non_utf8_bytes() {
    let dir = temp_dir("liftover");
    std::fs::write(
        dir.join("c.chain"),
        "chain 1000 chrA 10000 + 0 10000 chrB 10000 + 0 10000 1\n10000\n\n",
    )
    .unwrap();
    let mut gtf: Vec<u8> = Vec::new();
    gtf.extend_from_slice(b"chrA\tt\texon\t101\t200\t.\t+\t.\tgene_id \"G\xe91\";\r\n");
    gtf.extend_from_slice(b"chrA\tt\texon\t20001\t20100\t.\t+\t.\tgene_id \"G\xe92\";\r\n");
    std::fs::write(dir.join("a.gtf"), &gtf).unwrap();
    let out = dir.join("o");
    std::fs::create_dir_all(&out).unwrap();
    let res = run_cli(&args(&[
        "--runMode",
        "liftOver",
        "--genomeDir",
        &s(&out),
        "--genomeChainFiles",
        &s(&dir.join("c.chain")),
        "--sjdbGTFfile",
        &s(&dir.join("a.gtf")),
        "--outFileNamePrefix",
        &format!("{}/", s(&out)),
    ]))
    .unwrap();
    assert_eq!(res.exit_code, 0);
    let lifted = std::fs::read(out.join("GTFliftOver_1.gtf")).unwrap();
    assert_eq!(
        lifted,
        b"chrB\tt\texon\t101\t200\t.\t+\t.\tgene_id \"G\xe91\";\r\n".to_vec(),
        "{}",
        String::from_utf8_lossy(&lifted)
    );
    let unlifted = std::fs::read(out.join("GTFliftOver_1.gtf.unlifted")).unwrap();
    assert_eq!(
        unlifted,
        b"chrA\tt\texon\t20001\t20100\t.\t+\t.\tgene_id \"G\xe92\";\r\n".to_vec()
    );
}

// ---------------------------------------------------------------------------
// a3-3: chromosome names that become identical after lossy UTF-8 conversion.

#[test]
fn lossy_chromosome_name_collision_is_fatal() {
    let dir = temp_dir("chrcoll");
    let chrs = chromosomes();
    let mut fa: Vec<u8> = Vec::new();
    fa.extend_from_slice(b">a\xe9\n");
    fa.extend_from_slice(chrs[0].as_bytes());
    fa.extend_from_slice(b"\n>a\xe8\n");
    fa.extend_from_slice(chrs[1].as_bytes());
    fa.push(b'\n');
    std::fs::write(dir.join("g.fa"), fa).unwrap();
    let genome = dir.join("genome");
    std::fs::create_dir_all(&genome).unwrap();
    let err = run_cli(&args(&[
        "--runMode",
        "genomeGenerate",
        "--genomeSAindexNbases",
        "5",
        "--genomeDir",
        &s(&genome),
        "--genomeFastaFiles",
        &s(&dir.join("g.fa")),
        "--outFileNamePrefix",
        &format!("{}/", s(&genome)),
    ]))
    .err()
    .expect("colliding chromosome names must be refused");
    assert!(err.contains("identical to another chromosome name"), "{err}");

    // distinct invalid names are fine
    let mut fa: Vec<u8> = Vec::new();
    fa.extend_from_slice(b">a\xe9\n");
    fa.extend_from_slice(chrs[0].as_bytes());
    fa.extend_from_slice(b"\n>b\xe8\n");
    fa.extend_from_slice(chrs[1].as_bytes());
    fa.push(b'\n');
    std::fs::write(dir.join("g.fa"), fa).unwrap();
    run_cli(&args(&[
        "--runMode",
        "genomeGenerate",
        "--genomeSAindexNbases",
        "5",
        "--genomeDir",
        &s(&genome),
        "--genomeFastaFiles",
        &s(&dir.join("g.fa")),
        "--outFileNamePrefix",
        &format!("{}/", s(&genome)),
    ]))
    .unwrap();
}

// ---------------------------------------------------------------------------
// a3-2: --sjdbInsertSave All logs the fstreamWriteBig lines.

#[test]
fn sjdb_insert_save_all_logs_writing_lines() {
    let (dir, genome, chrs) = genome_with_gtf("savelog", None);
    let gtf = "chr1\tt\texon\t1001\t1200\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
               chr1\tt\texon\t1601\t1900\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n";
    std::fs::write(dir.join("m.gtf"), gtf).unwrap();
    std::fs::write(dir.join("r.fq"), gene_reads(&chrs)).unwrap();
    let out = dir.join("m");
    std::fs::create_dir_all(&out).unwrap();
    let res = run_cli(&args(&[
        "--genomeDir",
        &s(&genome),
        "--readFilesIn",
        &s(&dir.join("r.fq")),
        "--outFileNamePrefix",
        &format!("{}/", s(&out)),
        "--sjdbGTFfile",
        &s(&dir.join("m.gtf")),
        "--sjdbOverhang",
        "49",
        "--sjdbInsertSave",
        "All",
    ]))
    .unwrap();
    assert_eq!(res.exit_code, 0);
    let log = std::fs::read_to_string(out.join("Log.out")).unwrap();
    let lines: Vec<&str> = log.lines().filter(|l| l.starts_with("Writing ")).collect();
    assert_eq!(lines.len(), 5, "{log}");
    for (line, file) in lines.iter().zip(["Genome", "SA", "SAindex", "SAindex", "SAindex"]) {
        assert!(line.contains(&format!("_STARgenome//{file} ; empty space on disk = ")), "{line}");
        assert!(line.ends_with(" bytes ... done"), "{line}");
    }
    assert!(lines[2].starts_with("Writing 8 bytes into "), "{}", lines[2]);
    let sa_len = std::fs::metadata(out.join("_STARgenome/SA")).unwrap().len();
    assert!(lines[1].starts_with(&format!("Writing {sa_len} bytes into ")), "{}", lines[1]);
}

// ---------------------------------------------------------------------------
// ROUND5_NOTES: empty Aligned.out.sam left after a fatal error (upstream opens
// it while parsing the parameters).

#[test]
fn fatal_error_leaves_empty_aligned_sam() {
    let (dir, genome, _) = genome_with_gtf("emptysam", None);
    let out = dir.join("m");
    std::fs::create_dir_all(&out).unwrap();
    let Some((code, _, _)) = run_binary(&[
        "--genomeDir",
        &s(&genome),
        "--readFilesIn",
        &s(&dir.join("missing.fq")),
        "--outFileNamePrefix",
        &format!("{}/", s(&out)),
    ]) else {
        return;
    };
    assert_ne!(code, 0);
    assert_eq!(std::fs::metadata(out.join("Aligned.out.sam")).unwrap().len(), 0);

    // genome load error
    let out2 = dir.join("m2");
    std::fs::create_dir_all(&out2).unwrap();
    std::fs::write(dir.join("r.fq"), "@r\nACGT\n+\nIIII\n").unwrap();
    let (code, _, _) = run_binary(&[
        "--genomeDir",
        &s(&dir.join("nogenome")),
        "--readFilesIn",
        &s(&dir.join("r.fq")),
        "--outFileNamePrefix",
        &format!("{}/", s(&out2)),
    ])
    .unwrap();
    assert_ne!(code, 0);
    assert_eq!(std::fs::metadata(out2.join("Aligned.out.sam")).unwrap().len(), 0);

    // BAM output: no SAM file
    let out3 = dir.join("m3");
    std::fs::create_dir_all(&out3).unwrap();
    let (code, _, _) = run_binary(&[
        "--genomeDir",
        &s(&dir.join("nogenome")),
        "--readFilesIn",
        &s(&dir.join("r.fq")),
        "--outFileNamePrefix",
        &format!("{}/", s(&out3)),
        "--outSAMtype",
        "BAM",
        "Unsorted",
    ])
    .unwrap();
    assert_ne!(code, 0);
    assert!(!out3.join("Aligned.out.sam").exists());
}

// ---------------------------------------------------------------------------
// a4-2: duplicate --soloFeatures entries are a parameter error.
// a4-1: VelocytoSimple matrix.mtx header prints featuresNumber as uint32.

fn solo_inputs(dir: &Path, chrs: &[String]) -> (PathBuf, PathBuf, PathBuf) {
    let mut rng = Rng(0x9e37_79b9_7f4a_7c15);
    let wl: Vec<String> = (0..4).map(|_| rng.seq(16)).collect();
    let (mut cdna, mut bc) = (String::new(), String::new());
    for i in 0..40 {
        let p = if i % 2 == 0 { 1000 + i * 2 } else { 3000 + i * 2 };
        cdna.push_str(&format!("@r{i}\n{}\n+\n{}\n", &chrs[0][p..p + 60], "I".repeat(60)));
        bc.push_str(&format!("@r{i}\n{}{}\n+\n{}\n", wl[i % 4], rng.seq(10), "I".repeat(26)));
    }
    std::fs::write(dir.join("cdna.fq"), cdna).unwrap();
    std::fs::write(dir.join("bc.fq"), bc).unwrap();
    std::fs::write(dir.join("wl.txt"), wl.join("\n") + "\n").unwrap();
    (dir.join("cdna.fq"), dir.join("bc.fq"), dir.join("wl.txt"))
}

#[test]
fn duplicate_solo_features_are_refused() {
    let (dir, genome, chrs) = genome_with_gtf("solodup", Some(gene_gtf("N1", "T2").as_bytes()));
    let (cdna, bc, wl) = solo_inputs(&dir, &chrs);
    let out = dir.join("m");
    std::fs::create_dir_all(&out).unwrap();
    let Some((code, _, stderr)) = run_binary(&[
        "--genomeDir",
        &s(&genome),
        "--readFilesIn",
        &s(&cdna),
        &s(&bc),
        "--outFileNamePrefix",
        &format!("{}/", s(&out)),
        "--soloType",
        "CB_UMI_Simple",
        "--soloCBwhitelist",
        &s(&wl),
        "--soloFeatures",
        "SJ",
        "Gene",
        "SJ",
    ]) else {
        return;
    };
    assert_eq!(code, 102, "{stderr}");
    assert!(stderr.contains("EXITING because of fatal PARAMETERS error: --soloFeatures contains duplicate feature SJ"), "{stderr}");
}

#[test]
fn velocyto_simple_matrix_header_has_the_number_of_genes() {
    let (dir, genome, chrs) = genome_with_gtf("vsimple", Some(gene_gtf("N1", "T2").as_bytes()));
    let (cdna, bc, wl) = solo_inputs(&dir, &chrs);
    let out = dir.join("m");
    std::fs::create_dir_all(&out).unwrap();
    let res = run_cli(&args(&[
        "--genomeDir",
        &s(&genome),
        "--readFilesIn",
        &s(&cdna),
        &s(&bc),
        "--outFileNamePrefix",
        &format!("{}/", s(&out)),
        "--soloType",
        "CB_UMI_Simple",
        "--soloCBwhitelist",
        &s(&wl),
        "--soloUMIlen",
        "10",
        "--soloFeatures",
        "Gene",
        "VelocytoSimple",
    ]))
    .unwrap();
    assert_eq!(res.exit_code, 0);
    let mtx = std::fs::read_to_string(out.join("Solo.out/VelocytoSimple/raw/matrix.mtx")).unwrap();
    let header = mtx.lines().find(|l| !l.starts_with('%')).unwrap();
    // upstream prints 4294967295 (STAR-B113)
    let features =
        std::fs::read_to_string(out.join("Solo.out/VelocytoSimple/raw/features.tsv")).unwrap();
    assert!(features.lines().count() > 0);
    assert_eq!(header, format!("{} 4 0", features.lines().count()), "{mtx}");
    let gene = std::fs::read_to_string(out.join("Solo.out/Gene/raw/matrix.mtx")).unwrap();
    assert!(gene.lines().any(|l| l.starts_with("2 4 ")), "{gene}");
}

// ---------------------------------------------------------------------------
// a5-1 / a5-2 / a5-3: direct API.

fn direct_args(genome: &Path, prefix: &str, extra: &[&str]) -> Vec<String> {
    let mut a = args(&["--genomeDir", &s(genome), "--readFilesIn", "in-memory.fq", "--outFileNamePrefix", prefix]);
    a.extend(extra.iter().map(|x| x.to_string()));
    a
}

#[test]
fn direct_context_results_do_not_copy_the_genome() {
    use star_rs::direct::{DirectStarContext, OwnedStarReadChunk, OwnedStarReadPair};
    let (dir, genome, chrs) = genome_with_gtf("ctxcopy", None);
    let prefix = format!("{}/c/", s(&dir));
    let ctx = DirectStarContext::new(&direct_args(&genome, &prefix, &[])).unwrap();
    let worker = ctx.make_worker(0).unwrap();
    let chunk = OwnedStarReadChunk {
        chunk_index: 0,
        reads: vec![OwnedStarReadPair {
            name: "r1".to_string(),
            r1: chrs[0][100..180].as_bytes().to_vec(),
            q1: vec![b'I'; 80],
            ..Default::default()
        }],
    };
    let mapped = ctx.map_read_chunk(worker, chunk).unwrap();
    let result = ctx.finish_mapped_chunks(vec![mapped]);
    assert_eq!(result.stats_all.mapped_reads_u, 1);
    assert!(result.genome.is_none());
    assert!(ctx.genome().n_genome > 0);
    assert_eq!(result.parameters.out_file_name_prefix, prefix);
}

#[test]
fn direct_run_honours_out_tmp_keep_all() {
    use star_rs::direct::DirectStarRun;
    let (dir, genome, _) = genome_with_gtf("tmpkeep", None);
    let prefix = format!("{}/k/", s(&dir));
    let run = DirectStarRun::new(&direct_args(&genome, &prefix, &["--outTmpKeep", "All"])).unwrap();
    let tmp = dir.join("k/_STARtmp");
    assert!(tmp.is_dir());
    let _ = run.finish();
    assert!(tmp.is_dir(), "--outTmpKeep All must keep the tmp dir");
}

#[test]
fn direct_run_loads_the_transcriptome_for_quant_mode() {
    use star_rs::direct::{DirectReadPair, DirectStarRun};
    let (dir, genome, chrs) = genome_with_gtf("dquant", Some(gene_gtf("N1", "T2").as_bytes()));
    let prefix = format!("{}/q/", s(&dir));
    let mut run =
        DirectStarRun::new(&direct_args(&genome, &prefix, &["--quantMode", "GeneCounts"])).unwrap();
    run.clear_chunk_input();
    let q = "I".repeat(60);
    for i in 0..10 {
        let p = 1000 + i * 5;
        run.append_read_pair(&DirectReadPair {
            name: "r",
            r1: chrs[0][p..p + 60].as_bytes(),
            q1: q.as_bytes(),
            r2: b"",
            q2: b"",
        });
    }
    run.finalize_and_map_chunk().unwrap();
    let result = run.finish();
    let tr = result.transcriptome.as_ref().unwrap();
    assert_eq!(tr.n_ge, 2);
    assert_eq!(tr.ge_id.as_slice(), ["G1".to_string(), "G2".to_string()]);
    // gene counts are recorded (audit6 a2-1): all 10 reads are counted
    // somewhere (a gene, N_noFeature, N_ambiguous or N_multimapping)
    let gc = &tr.quants.gene_counts;
    assert_eq!(gc.n_ge, 2);
    let total: u64 = gc.c_multi
        + gc.c_ambig[0]
        + gc.c_none[0]
        + gc.g_count[0].iter().sum::<u64>();
    assert_eq!(total, 10, "{gc:?}");

    let err = DirectStarRun::new(&direct_args(&genome, &prefix, &["--runMode", "soloCellFiltering"]))
        .err()
        .expect("soloCellFiltering is not a direct mapping run");
    assert!(err.contains("not supported by the direct"), "{err}");
}
