//! Round-4 "core" stream: chimericDetectionOld multimapper identity test,
//! BGZF EOF marker at compression level 0, annotation tables read as bytes,
//! logs kept on fatal errors, DirectStarRun tmp-dir handling.
#![allow(dead_code)]

use star_rs::cli::run_cli;
use std::path::{Path, PathBuf};

fn temp_dir(label: &str) -> PathBuf {
    let unique = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap()
        .as_nanos();
    let d = std::env::temp_dir().join(format!(
        "star_rs_fix_r4core_{label}_{}_{}",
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

fn original_star() -> Option<PathBuf> {
    let p = std::env::var("STAR_RS_ORIGINAL_STAR").ok()?;
    let p = PathBuf::from(p);
    p.is_file().then_some(p)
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

/// Two random 5 kb chromosomes; returns (dir, genome dir, chromosome sequences).
fn small_genome(label: &str, gtf: Option<&str>) -> (PathBuf, PathBuf, Vec<String>) {
    let dir = temp_dir(label);
    let mut rng = Rng(0x2545_f491_4f6c_dd1d);
    let chrs: Vec<String> = (0..2).map(|_| rng.seq(5_000)).collect();
    let mut fa = String::new();
    for (c, chr) in chrs.iter().enumerate() {
        fa.push_str(&format!(">chr{}\n{}\n", c + 1, chr));
    }
    std::fs::write(dir.join("g.fa"), fa).unwrap();
    let genome = dir.join("genome");
    std::fs::create_dir_all(&genome).unwrap();
    let mut a = vec![
        "--runMode".to_string(),
        "genomeGenerate".to_string(),
        "--genomeSAindexNbases".to_string(),
        "5".to_string(),
        "--genomeDir".to_string(),
        s(&genome),
        "--genomeFastaFiles".to_string(),
        s(&dir.join("g.fa")),
        "--outFileNamePrefix".to_string(),
        format!("{}/", s(&genome)),
    ];
    if let Some(g) = gtf {
        std::fs::write(dir.join("a.gtf"), g).unwrap();
        a.extend([
            "--sjdbGTFfile".to_string(),
            s(&dir.join("a.gtf")),
            "--sjdbOverhang".to_string(),
            "49".to_string(),
        ]);
    }
    let mut full = vec!["STAR".to_string()];
    full.extend(a);
    run_cli(&full).unwrap();
    (dir, genome, chrs)
}

fn fastq(reads: &[(String, String)]) -> String {
    reads
        .iter()
        .map(|(n, r)| format!("@{n}\n{r}\n+\n{}\n", "I".repeat(r.len())))
        .collect()
}

fn junction_body(path: &Path) -> Vec<String> {
    std::fs::read_to_string(path)
        .unwrap_or_default()
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(str::to_string)
        .collect()
}

// ---------------------------------------------------------------------------
// a1-1: --chimMainSegmentMultNmax 0/1 with a read that has exactly two
// alignments (both chimeric segments score the same, so nTr==2 and the
// second segment is trMult[0] or trMult[1]). C++ keeps the chimera.

#[test]
fn chim_main_segment_mult_nmax_keeps_two_alignment_chimera() {
    let (dir, genome, chrs) = small_genome("chimms", None);
    let chim = format!("{}{}", &chrs[0][1000..1050], &chrs[1][3000..3050]);
    let mut reads = vec![("chim1".to_string(), chim)];
    reads.push(("lin1".to_string(), chrs[0][2000..2100].to_string()));
    reads.push(("lin2".to_string(), chrs[1][500..600].to_string()));
    std::fs::write(dir.join("r.fq"), fastq(&reads)).unwrap();

    for nmax in ["0", "1", "10"] {
        let out = dir.join(format!("o{nmax}"));
        std::fs::create_dir_all(&out).unwrap();
        let common = [
            "--genomeDir",
            &s(&genome),
            "--readFilesIn",
            &s(&dir.join("r.fq")),
            "--chimSegmentMin",
            "10",
            "--chimOutType",
            "Junctions",
            "--chimMainSegmentMultNmax",
            nmax,
        ];
        let mut a = args(&common);
        a.extend(["--outFileNamePrefix".to_string(), format!("{}/", s(&out))]);
        run_cli(&a).unwrap();
        let body = junction_body(&out.join("Chimeric.out.junction"));
        assert_eq!(body.len(), 1, "nmax={nmax}: {body:?}");
        let f: Vec<&str> = body[0].split('\t').collect();
        assert_eq!(&f[..3], &["chr1", "1051", "+"], "nmax={nmax}: {body:?}");
        assert_eq!(&f[3..6], &["chr2", "3000", "+"], "nmax={nmax}: {body:?}");
        assert_eq!(f[9], "chim1");

        if let Some(star) = original_star() {
            let outc = dir.join(format!("c{nmax}"));
            std::fs::create_dir_all(&outc).unwrap();
            let st = std::process::Command::new(star)
                .args(common)
                .arg("--outFileNamePrefix")
                .arg(format!("{}/", s(&outc)))
                .output()
                .unwrap();
            assert!(st.status.success());
            assert_eq!(
                junction_body(&outc.join("Chimeric.out.junction")),
                body,
                "nmax={nmax} differs from upstream"
            );
        }
    }
}

// ---------------------------------------------------------------------------
// a7-1: BAM files written at compression level 0 must still end with the
// standard 28-byte BGZF EOF marker (htslib bgzf_close deflates the empty
// block at the default level).

const BGZF_EOF: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43, 0x02,
    0x00, 0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
];

fn assert_bgzf_eof(path: &Path) {
    let b = std::fs::read(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    assert!(b.len() > 28, "{} too short", path.display());
    assert_eq!(&b[b.len() - 28..], &BGZF_EOF, "{}: non-standard EOF block", path.display());
    // exactly one EOF block at the end
    assert_ne!(&b[b.len() - 56..b.len() - 28], &BGZF_EOF, "{}", path.display());
}

#[test]
fn bam_level0_has_standard_eof_marker() {
    let gtf = "chr1\tt\texon\t1001\t1200\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
               chr1\tt\texon\t1601\t1900\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n";
    let (dir, genome, chrs) = small_genome("eof0", Some(gtf));
    let tr = format!("{}{}", &chrs[0][1000..1200], &chrs[0][1600..1900]);
    let mut reads = Vec::new();
    for i in 0..40 {
        let p = (i * 9) % (tr.len() - 80);
        reads.push((format!("t{i}"), tr[p..p + 80].to_string()));
        let q = 100 + i * 97;
        reads.push((format!("g{i}"), chrs[1][q..q + 80].to_string()));
        // duplicates for bamRemoveDuplicates
        reads.push((format!("d{i}"), chrs[1][q..q + 80].to_string()));
    }
    std::fs::write(dir.join("r.fq"), fastq(&reads)).unwrap();
    let out = dir.join("o");
    std::fs::create_dir_all(&out).unwrap();
    run_cli(&args(&[
        "--genomeDir",
        &s(&genome),
        "--readFilesIn",
        &s(&dir.join("r.fq")),
        "--outFileNamePrefix",
        &format!("{}/", s(&out)),
        "--outSAMtype",
        "BAM",
        "Unsorted",
        "SortedByCoordinate",
        "--outBAMcompression",
        "0",
        "--quantMode",
        "TranscriptomeSAM",
        "--quantTranscriptomeBAMcompression",
        "0",
    ]))
    .unwrap();
    for f in [
        "Aligned.out.bam",
        "Aligned.sortedByCoord.out.bam",
        "Aligned.toTranscriptome.out.bam",
    ] {
        assert_bgzf_eof(&out.join(f));
    }

    let dd = dir.join("dd");
    std::fs::create_dir_all(&dd).unwrap();
    run_cli(&args(&[
        "--runMode",
        "inputAlignmentsFromBAM",
        "--inputBAMfile",
        &s(&out.join("Aligned.sortedByCoord.out.bam")),
        "--bamRemoveDuplicatesType",
        "UniqueIdentical",
        "--outBAMcompression",
        "0",
        "--outFileNamePrefix",
        &format!("{}/", s(&dd)),
    ]))
    .unwrap();
    assert_bgzf_eof(&dd.join("Processed.out.bam"));
}

#[test]
fn bgzf_compress_bam_level0_eof() {
    // in-memory path (bgzf_compress_bam): header-only BAM
    let mut bam = b"BAM\x01".to_vec();
    bam.extend_from_slice(&0u32.to_le_bytes());
    bam.extend_from_slice(&0u32.to_le_bytes());
    for level in [0, -1, 1, 10] {
        let out = star_rs::bam_functions::bgzf_compress_bam(&bam, level).unwrap();
        assert_eq!(&out[out.len() - 28..], &BGZF_EOF, "level {level}");
    }
    assert_eq!(star_rs::bam_functions::BGZF_EOF, BGZF_EOF);
}

// ---------------------------------------------------------------------------
// a3-3: an index built by upstream from a GTF with non-UTF-8 bytes has raw
// bytes in geneInfo.tab / transcriptInfo.tab; star-rs must load them (C++
// reads bytes) instead of failing with "could not open input file".

fn replace_bytes(path: &Path, from: &[u8], to: &[u8]) {
    let b = std::fs::read(path).unwrap();
    let mut out = Vec::new();
    let mut i = 0;
    while i < b.len() {
        if b[i..].starts_with(from) {
            out.extend_from_slice(to);
            i += from.len();
        } else {
            out.push(b[i]);
            i += 1;
        }
    }
    assert_ne!(out, b, "{}", path.display());
    std::fs::write(path, out).unwrap();
}

#[test]
fn annotation_tables_with_latin1_bytes_load() {
    let gtf = "chr1\tt\texon\t1001\t1200\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"N1\";\n\
               chr1\tt\texon\t1601\t1900\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"N1\";\n";
    let (dir, genome, chrs) = small_genome("latin1", Some(gtf));
    replace_bytes(&genome.join("geneInfo.tab"), b"N1", b"N\xe9\xff1");
    replace_bytes(&genome.join("transcriptInfo.tab"), b"T1", b"T\xe91");
    let tr = format!("{}{}", &chrs[0][1000..1200], &chrs[0][1600..1900]);
    let reads: Vec<(String, String)> = (0..20)
        .map(|i| (format!("t{i}"), tr[i * 15..i * 15 + 80].to_string()))
        .collect();
    std::fs::write(dir.join("r.fq"), fastq(&reads)).unwrap();
    let out = dir.join("o");
    std::fs::create_dir_all(&out).unwrap();
    run_cli(&args(&[
        "--genomeDir",
        &s(&genome),
        "--readFilesIn",
        &s(&dir.join("r.fq")),
        "--outFileNamePrefix",
        &format!("{}/", s(&out)),
        "--quantMode",
        "TranscriptomeSAM",
        "GeneCounts",
    ]))
    .unwrap();
    let counts = std::fs::read_to_string(out.join("ReadsPerGene.out.tab")).unwrap();
    assert!(counts.lines().any(|l| l.starts_with("G1\t20\t")), "{counts}");
}

// ---------------------------------------------------------------------------
// a3-1: the echoed line of a CRLF GTF warning keeps its '\r' (C++ getline),
// both at genomeGenerate and with --sjdbGTFfile at the mapping step.

#[test]
fn crlf_gtf_warning_echo_keeps_cr() {
    let gtf = "chr1\tt\texon\t1001\t1200\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\r\n\
               chr1\tt\texon\t1601\t1900\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\r\n\
               chr2\tt\texon\t4901\t5200\t.\t+\t.\tgene_id \"G2\"; transcript_id \"T2\";\r\n";
    let (dir, genome, chrs) = small_genome("crlf", Some(gtf));
    let expect = "line:\nchr2\tt\texon\t4901\t5200\t.\t+\t.\tgene_id \"G2\"; transcript_id \"T2\";\r\n exon end = 5200";
    let log = std::fs::read_to_string(genome.join("Log.out")).unwrap();
    assert!(log.contains(expect), "{log}");
    // the annotation itself is not affected by the '\r'
    let tr = std::fs::read_to_string(genome.join("transcriptInfo.tab")).unwrap();
    assert!(tr.lines().nth(1).unwrap().starts_with("T1\t"), "{tr}");

    // mapping step, plain genome + the same GTF
    let (_d2, plain, _) = small_genome("crlf_plain", None);
    std::fs::write(dir.join("r.fq"), fastq(&[("r1".to_string(), chrs[0][1000..1080].to_string())])).unwrap();
    let out = dir.join("o");
    std::fs::create_dir_all(&out).unwrap();
    run_cli(&args(&[
        "--genomeDir",
        &s(&plain),
        "--readFilesIn",
        &s(&dir.join("r.fq")),
        "--sjdbGTFfile",
        &s(&dir.join("a.gtf")),
        "--sjdbOverhang",
        "49",
        "--outFileNamePrefix",
        &format!("{}/", s(&out)),
    ]))
    .unwrap();
    let log = std::fs::read_to_string(out.join("Log.out")).unwrap();
    assert!(log.contains(expect), "{log}");
}

// ---------------------------------------------------------------------------
// a7-2: the transcript tables are shared (Arc) between the per-thread
// transcriptome copies, like the C++ copy constructor's pointers.

#[test]
fn transcriptome_clone_shares_tables() {
    let mut tr = star_rs::transcriptome::Transcriptome::default();
    tr.tr_id.push("T1".to_string());
    tr.tr_s.push(5);
    tr.ge_id.push("G1".to_string());
    tr.ex_se.extend([1, 2]);
    tr.ex_len_cum.push(0);
    let c = tr.clone();
    assert!(c.tr_id.shares_with(&tr.tr_id));
    assert!(c.tr_s.shares_with(&tr.tr_s));
    assert!(c.ge_id.shares_with(&tr.ge_id));
    assert!(c.ex_se.shares_with(&tr.ex_se));
    assert!(c.ex_len_cum.shares_with(&tr.ex_len_cum));
    assert_eq!(c, tr);
    // copy on write keeps clone semantics
    let mut d = tr.clone();
    d.tr_s.push(7);
    assert_eq!(tr.tr_s.len(), 1);
    assert_eq!(d.tr_s.len(), 2);
}

// ---------------------------------------------------------------------------
// a2-1 / a6-1 / a3-4: fatal errors in the 2-pass 1st pass, in junction
// insertion at the mapping step, in genome loading and at N>1 keep the
// stdout / Log.out / Log.progress.out lines written so far (upstream streams
// them).

fn run_binary(args: &[&str]) -> Option<(i32, String)> {
    let bin = option_env!("CARGO_BIN_EXE_star-rs")?;
    let out = std::process::Command::new(bin).args(args).output().unwrap();
    Some((out.status.code().unwrap_or(-1), String::from_utf8_lossy(&out.stdout).into_owned()))
}

#[test]
fn fatal_errors_keep_streamed_logs() {
    let gtf = "chr1\tt\texon\t1001\t1200\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
               chr1\tt\texon\t1601\t1900\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n";
    let (dir, genome, chrs) = small_genome("fatallogs", Some(gtf));
    let (_d2, plain, _) = small_genome("fatallogs_plain", None);
    let mut fq = String::new();
    for i in 0..300 {
        let p = (i * 13) % 4800;
        fq.push_str(&format!("@r{i}\n{}\n+\n{}\n", &chrs[i % 2][p..p + 80], "I".repeat(80)));
    }
    fq.push_str("Xbad\nACGT\n+\nIIII\n");
    std::fs::write(dir.join("bad.fq"), fq).unwrap();
    let bad = s(&dir.join("bad.fq"));
    let g = s(&genome);
    let prefix = |name: &str| {
        let o = dir.join(name);
        std::fs::create_dir_all(&o).unwrap();
        (o.clone(), format!("{}/", s(&o)))
    };

    // 2-pass, bad read in the 1st pass
    let (o, pf) = prefix("tp");
    let Some((code, stdout)) = run_binary(&[
        "--genomeDir", &g, "--readFilesIn", &bad, "--outFileNamePrefix", &pf, "--twopassMode", "Basic",
    ]) else {
        return;
    };
    assert_eq!(code, 104);
    assert!(stdout.contains(" ..... started 1st pass mapping\n"), "{stdout}");
    let progress = std::fs::read_to_string(o.join("Log.progress.out")).unwrap();
    assert!(progress.contains("\tStarted 1st pass mapping\n"), "{progress}");

    // missing GTF at the mapping step
    let (o, pf) = prefix("gtf");
    let (code, stdout) = run_binary(&[
        "--genomeDir", &g, "--readFilesIn", &bad, "--outFileNamePrefix", &pf, "--sjdbGTFfile",
        "/nonexistent/x.gtf",
    ])
    .unwrap();
    assert_eq!(code, 104);
    assert!(stdout.contains(" ..... processing annotations GTF\n"), "{stdout}");
    let log = std::fs::read_to_string(o.join("Log.out")).unwrap();
    assert!(log.contains("Loaded database junctions from the generated genome"), "{log}");
    assert!(log.contains("FATAL error, could not open file pGe.sjdbGTFfile=/nonexistent/x.gtf"), "{log}");

    // genome-load error after genomeParameters.txt was read
    let (o, pf) = prefix("ovh");
    let (code, stdout) = run_binary(&[
        "--genomeDir", &g, "--readFilesIn", &bad, "--outFileNamePrefix", &pf, "--sjdbOverhang", "30",
    ])
    .unwrap();
    assert_eq!(code, 105);
    assert!(stdout.contains(" ..... loading genome\n"), "{stdout}");
    let log = std::fs::read_to_string(o.join("Log.out")).unwrap();
    assert!(log.contains("Reading genome generation parameters:"), "{log}");
    assert!(log.contains("present --sjdbOverhang=30 is not equal"), "{log}");

    // N=2 with BySJout: the thread / temp-file lines precede the error
    let (o, pf) = prefix("n2");
    let (code, _) = run_binary(&[
        "--genomeDir", &s(&plain), "--readFilesIn", &bad, "--outFileNamePrefix", &pf, "--runThreadN", "2",
        "--outFilterType", "BySJout",
    ])
    .unwrap();
    assert_eq!(code, 104);
    let log = std::fs::read_to_string(o.join("Log.out")).unwrap();
    let open = log.find("FilterBySJoutFiles.mate1.thread1 ... ok\n").expect(&log);
    let created = log.find("Created thread # 1\n").expect(&log);
    let err = log.find("wrong read ID line format").expect(&log);
    assert!(open < created && created < err, "{log}");
}

// ---------------------------------------------------------------------------
// a6-3: DirectStarRun applies the --outTmpDir rules (P3) and removes the
// temporary directory it created when the run is finished or dropped.

fn direct_args(genome: &Path, prefix: &str, extra: &[&str]) -> Vec<String> {
    let mut a = args(&["--genomeDir", &s(genome), "--readFilesIn", "in-memory.fq", "--outFileNamePrefix", prefix]);
    a.extend(extra.iter().map(|x| x.to_string()));
    a
}

#[test]
fn direct_run_tmp_dir_rules_and_cleanup() {
    use star_rs::direct::{DirectReadPair, DirectStarContext, DirectStarRun};
    let (dir, genome, chrs) = small_genome("direct_tmp", None);

    // default tmp dir: created, removed by finish()
    let prefix = format!("{}/d1/", s(&dir));
    let mut run = DirectStarRun::new(&direct_args(&genome, &prefix, &[])).unwrap();
    let tmp = dir.join("d1/_STARtmp");
    assert!(tmp.is_dir());
    run.clear_chunk_input();
    let q = "I".repeat(80);
    run.append_read_pair(&DirectReadPair {
        name: "r1",
        r1: chrs[0][100..180].as_bytes(),
        q1: q.as_bytes(),
        r2: b"",
        q2: b"",
    });
    run.finalize_and_map_chunk().unwrap();
    let result = run.finish();
    assert_eq!(result.stats_all.mapped_reads_u, 1);
    assert!(!result.parameters.out_file_name_prefix.is_empty());
    assert!(!tmp.exists(), "tmp dir left behind");

    // dropped without finish(), and the shared-context API
    let run = DirectStarRun::new(&direct_args(&genome, &prefix, &[])).unwrap();
    assert!(tmp.is_dir());
    drop(run);
    assert!(!tmp.exists());
    let ctx = DirectStarContext::new(&direct_args(&genome, &prefix, &[])).unwrap();
    assert!(tmp.is_dir());
    drop(ctx);
    assert!(!tmp.exists());

    // an existing user --outTmpDir is refused and kept
    let user_tmp = dir.join("usertmp");
    std::fs::create_dir_all(&user_tmp).unwrap();
    std::fs::write(user_tmp.join("keep.txt"), "x").unwrap();
    let err = DirectStarRun::new(&direct_args(&genome, &prefix, &["--outTmpDir", &s(&user_tmp)]))
        .err()
        .expect("existing --outTmpDir must be refused");
    assert!(err.contains("could not make temporary directory"), "{err}");
    assert!(user_tmp.join("keep.txt").exists());

    // a new user --outTmpDir is created and removed
    let user_tmp2 = dir.join("usertmp2");
    let run = DirectStarRun::new(&direct_args(&genome, &prefix, &["--outTmpDir", &s(&user_tmp2)])).unwrap();
    assert!(user_tmp2.is_dir());
    let _ = run.finish();
    assert!(!user_tmp2.exists());
}
