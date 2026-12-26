//! Regression tests for the round-2 "misc" fix stream (stream name r2misc):
//! genome / sjdb / GTF / driver ordering, read input and log fidelity.
//!
//! All runs use absolute paths in private temporary directories.

use star_rs::cli::run_cli_binary;
use std::path::{Path, PathBuf};

fn temp_dir(label: &str) -> PathBuf {
    let unique = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap()
        .as_nanos();
    let dir = std::env::temp_dir().join(format!(
        "star_rs_fix_r2misc_{label}_{}_{unique}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

fn p(path: &Path) -> String {
    path.to_str().unwrap().to_string()
}

fn args(list: &[&str]) -> Vec<String> {
    std::iter::once("star-rs")
        .chain(list.iter().copied())
        .map(str::to_string)
        .collect()
}

fn read(path: &Path) -> String {
    std::fs::read_to_string(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()))
}

fn original_star() -> Option<PathBuf> {
    let path = if let Ok(path) = std::env::var("STAR_RS_ORIGINAL_STAR") {
        PathBuf::from(path)
    } else {
        let rel = if cfg!(target_os = "macos") {
            "STAR/bin/MacOSX_x86_64/STAR"
        } else {
            "STAR/bin/Linux_x86_64_static/STAR"
        };
        PathBuf::from(env!("CARGO_MANIFEST_DIR")).join(rel)
    };
    if path.exists() {
        Some(path)
    } else {
        eprintln!("skipping parity part: original STAR absent");
        None
    }
}

/// Deterministic genome (one 6000 bp chromosome) with a + strand transcript
/// T1 (exons 101-400, 1001-1300) and a - strand transcript T2 (exons
/// 2101-2400, 3001-3300), canonical splice motifs, a GTF and spliced reads.
struct Fixture {
    dir: PathBuf,
    fasta: PathBuf,
    gtf: PathBuf,
    reads: PathBuf,
}

fn fixture(label: &str) -> Fixture {
    let dir = temp_dir(label);
    let mut state: u64 = 987654321;
    let mut g: Vec<u8> = (0..6000)
        .map(|_| {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            b"ACGT"[(state >> 33) as usize % 4]
        })
        .collect();
    // 1-based positions
    let mut put = |pos: usize, s: &[u8]| g[pos - 1..pos - 1 + s.len()].copy_from_slice(s);
    put(401, b"GT");
    put(999, b"AG");
    put(2401, b"CT");
    put(2999, b"AC");
    let fasta = dir.join("g.fa");
    let mut fa = String::from(">chr1\n");
    for line in g.chunks(60) {
        fa.push_str(std::str::from_utf8(line).unwrap());
        fa.push('\n');
    }
    std::fs::write(&fasta, fa).unwrap();
    let gtf = dir.join("a.gtf");
    let mut gtf_text = String::new();
    for (tr, gene, strand, exons) in [
        ("T1", "G1", '+', [(101, 400), (1001, 1300)]),
        ("T2", "G2", '-', [(2101, 2400), (3001, 3300)]),
    ] {
        for (s, e) in exons {
            gtf_text.push_str(&format!(
                "chr1\tt\texon\t{s}\t{e}\t.\t{strand}\t.\tgene_id \"{gene}\"; transcript_id \"{tr}\";\n"
            ));
        }
    }
    std::fs::write(&gtf, gtf_text).unwrap();
    let seg = |a: usize, b: usize| g[a - 1..b].to_vec(); // 1-based inclusive
    let mut fq = String::new();
    let mut n = 0;
    for (donor_end, acceptor_start) in [(400usize, 1001usize), (2400, 3001)] {
        for left in [12usize, 20, 30, 40, 48] {
            let mut s = seg(donor_end + 1 - left, donor_end);
            s.extend(seg(acceptor_start, acceptor_start + 60 - left - 1));
            fq.push_str(&format!(
                "@r{n}\n{}\n+\n{}\n",
                String::from_utf8(s).unwrap(),
                "I".repeat(60)
            ));
            n += 1;
        }
    }
    for start in [150usize, 1100, 2200, 3100] {
        fq.push_str(&format!(
            "@r{n}\n{}\n+\n{}\n",
            String::from_utf8(seg(start, start + 59)).unwrap(),
            "I".repeat(60)
        ));
        n += 1;
    }
    let reads = dir.join("r.fq");
    std::fs::write(&reads, fq).unwrap();
    Fixture {
        dir,
        fasta,
        gtf,
        reads,
    }
}

fn generate(fx: &Fixture, name: &str, extra: &[&str]) -> PathBuf {
    let gdir = fx.dir.join(name);
    let prefix = fx.dir.join(format!("{name}_"));
    let mut a = vec![
        "--runMode",
        "genomeGenerate",
        "--genomeDir",
    ];
    let gdir_s = p(&gdir);
    let fasta_s = p(&fx.fasta);
    let prefix_s = p(&prefix);
    a.extend([
        gdir_s.as_str(),
        "--genomeFastaFiles",
        fasta_s.as_str(),
        "--genomeSAindexNbases",
        "5",
        "--outFileNamePrefix",
        prefix_s.as_str(),
    ]);
    a.extend_from_slice(extra);
    assert_eq!(run_cli_binary(&args(&a)), 0, "genomeGenerate {name}");
    gdir
}

// ------------------------------------------------------------------ a6-1 / a3-1

#[test]
fn quant_with_gtf_at_mapping_matches_gtf_at_genome_generation() {
    let fx = fixture("a61");
    let gtf = p(&fx.gtf);
    let plain = generate(&fx, "gplain", &[]);
    let annotated = generate(&fx, "gann", &["--sjdbGTFfile", &gtf, "--sjdbOverhang", "59"]);
    let reads = p(&fx.reads);

    let out_fly = fx.dir.join("fly_");
    let code = run_cli_binary(&args(&[
        "--genomeDir",
        &p(&plain),
        "--readFilesIn",
        &reads,
        "--sjdbGTFfile",
        &gtf,
        "--sjdbOverhang",
        "59",
        "--quantMode",
        "GeneCounts",
        "TranscriptomeSAM",
        "--outFileNamePrefix",
        &p(&out_fly),
    ]));
    assert_eq!(code, 0, "GTF at mapping + quantMode must not fail (was exit 109)");

    let out_ann = fx.dir.join("ann_");
    let code = run_cli_binary(&args(&[
        "--genomeDir",
        &p(&annotated),
        "--readFilesIn",
        &reads,
        "--quantMode",
        "GeneCounts",
        "TranscriptomeSAM",
        "--outFileNamePrefix",
        &p(&out_ann),
    ]));
    assert_eq!(code, 0);

    let fly = read(&fx.dir.join("fly_ReadsPerGene.out.tab"));
    let ann = read(&fx.dir.join("ann_ReadsPerGene.out.tab"));
    assert_eq!(fly, ann);
    assert!(fly.contains("G1\t") && fly.contains("G2\t"), "{fly}");
    let counted: u64 = fly
        .lines()
        .filter(|l| l.starts_with('G'))
        .map(|l| l.split('\t').nth(1).unwrap().parse::<u64>().unwrap())
        .sum();
    assert!(counted >= 10, "{fly}");
    assert_eq!(
        std::fs::read(fx.dir.join("fly_Aligned.toTranscriptome.out.bam")).unwrap(),
        std::fs::read(fx.dir.join("ann_Aligned.toTranscriptome.out.bam")).unwrap()
    );
}

// ------------------------------------------------------------------ a6-3, a6-7

/// Log.progress.out without the timestamps and without the "Speed M/hr"
/// column of progress lines: speed = reads/elapsed seconds, so it depends on
/// whether the run crossed a second boundary (it was the cause of a flaky
/// comparison with upstream).
fn strip_time(text: &str) -> Vec<String> {
    text.lines()
        .filter(|l| !l.starts_with('\t'))
        .map(|l| {
            let rest = l.get(15..).unwrap_or(l);
            if rest.contains('%') {
                // progress line: drop the speed field
                rest.split_whitespace().skip(1).collect::<Vec<_>>().join(" ")
            } else {
                rest.to_string()
            }
        })
        .collect()
}

#[test]
fn two_pass_without_annotations_inserts_junctions_only_after_pass1() {
    let fx = fixture("a63");
    let plain = generate(&fx, "gplain", &[]);
    let prefix = fx.dir.join("tp_");
    let mut a = vec![
        "--genomeDir".to_string(),
        p(&plain),
        "--readFilesIn".to_string(),
        p(&fx.reads),
        "--twopassMode".to_string(),
        "Basic".to_string(),
        "--outFileNamePrefix".to_string(),
    ];
    a.push(p(&prefix));
    let a_ref: Vec<&str> = a.iter().map(String::as_str).collect();
    assert_eq!(run_cli_binary(&args(&a_ref)), 0);
    let log = read(&fx.dir.join("tp_Log.out"));
    assert_eq!(
        log.matches("Finished preparing junctions").count(),
        1,
        "only the pass-2 insertion: {log}"
    );
    let started_pass1 = log.find("Thread #0").unwrap();
    assert!(!log[..started_pass1].contains("inserting junctions"));
    let progress = read(&fx.dir.join("tp_Log.progress.out"));
    let lines: Vec<&str> = progress.lines().collect();
    // header (2), Started 1st pass, the pass-1 progress line, Finished 1st pass, ALL DONE
    assert_eq!(lines.len(), 6, "{progress}");
    assert!(lines[2].ends_with("Started 1st pass mapping"));
    assert!(lines[4].ends_with("Finished 1st pass mapping"));
    assert_eq!(lines[5], "ALL DONE!");

    if let Some(star) = original_star() {
        let cdir = fx.dir.join("cpp");
        std::fs::create_dir_all(&cdir).unwrap();
        let status = std::process::Command::new(star)
            .current_dir(&cdir)
            .args(&a[..a.len() - 1])
            .arg(p(&cdir.join("tp_")))
            .stdout(std::process::Stdio::null())
            .status()
            .unwrap();
        assert!(status.success());
        let rs_stdout_lines = [
            " ..... loading genome",
            " ..... started 1st pass mapping",
            " ..... finished 1st pass mapping",
            " ..... inserting junctions into the genome indices",
            " ..... started mapping",
        ];
        let cpp_log = read(&cdir.join("tp_Log.out"));
        for line in rs_stdout_lines {
            assert_eq!(
                cpp_log.matches(line).count(),
                log.matches(line).count(),
                "{line}"
            );
        }
        assert_eq!(
            strip_time(&read(&cdir.join("tp_Log.progress.out"))),
            strip_time(&progress)
        );
        assert_eq!(
            read(&cdir.join("tp_SJ.out.tab")),
            read(&fx.dir.join("tp_SJ.out.tab"))
        );
    }
}

#[test]
fn short_run_has_no_fabricated_progress_line() {
    let fx = fixture("a67");
    let plain = generate(&fx, "gplain", &[]);
    let prefix = fx.dir.join("pe_");
    assert_eq!(
        run_cli_binary(&args(&[
            "--genomeDir",
            &p(&plain),
            "--readFilesIn",
            &p(&fx.reads),
            "--outFileNamePrefix",
            &p(&prefix),
        ])),
        0
    );
    let progress = read(&fx.dir.join("pe_Log.progress.out"));
    assert_eq!(progress.lines().count(), 3, "{progress}");
}

// ------------------------------------------------------------------ a6-4 / a6-6

#[test]
fn genome_load_and_generate_log_lines() {
    let fx = fixture("a64");
    let gtf = p(&fx.gtf);
    let gdir = generate(&fx, "gann", &["--sjdbGTFfile", &gtf, "--sjdbOverhang", "59"]);
    // genomeGenerate: Log.out moved into the genome directory
    let glog = read(&gdir.join("Log.out"));
    assert!(!fx.dir.join("gann_Log.out").exists());
    assert!(glog.contains("--genomeDir directory created: "));
    assert!(glog.contains(" : chr # 0  \"chr1\" chrStart: 0\n"));
    assert!(glog.contains("Chromosome sequence lengths: \nchr1\t6000\n"));
    assert!(glog.contains(" ..... processing annotations GTF\n"));
    assert!(glog.contains("/Genome ; empty space on disk = "));
    assert!(glog.contains("DONE: Genome generation, EXITING\n"));

    let prefix = fx.dir.join("m_");
    assert_eq!(
        run_cli_binary(&args(&[
            "--genomeDir",
            &p(&gdir),
            "--readFilesIn",
            &p(&fx.reads),
            "--outFileNamePrefix",
            &p(&prefix),
        ])),
        0
    );
    let log = read(&fx.dir.join("m_Log.out"));
    assert!(log.contains("versionGenome                 2.7.4a     ~RE-DEFINED\n"));
    assert!(log.contains("sjdbGTFtagExonParentTranscripttranscript_id     ~RE-DEFINED\n"));
    assert!(log.contains("### GstrandBit=32\n"));
    assert!(log.contains("   --runMode genomeGenerate      --genomeDir "), "verbatim ### line");
    let started = log.find("Started loading the genome: ").unwrap();
    let rest = &log[started + "Started loading the genome: ".len()..];
    assert!(rest.starts_with(|c: char| c.is_ascii_uppercase()), "asctime missing");
    assert!(log.contains("Genome: size given as a parameter = "));
    assert!(log.contains("SAindex: size given as a parameter = 1\n"));
    assert!(log.contains("Shared memory is not used for genomes. Allocated a private copy of the genome.\n"));
    assert!(log.contains("RAM after freeing genome index memory:\n"));
    assert!(!log.contains("RAM after mapping:\n\n\n"));
}

// ------------------------------------------------------------------ a3-3

#[test]
fn transcriptome_genome_type_fails_fast() {
    let fx = fixture("a33");
    let gtf = p(&fx.gtf);
    for gtype in ["Transcriptome", "SuperTranscriptome"] {
        let gdir = fx.dir.join(gtype);
        let code = run_cli_binary(&args(&[
            "--runMode",
            "genomeGenerate",
            "--genomeDir",
            &p(&gdir),
            "--genomeFastaFiles",
            &p(&fx.fasta),
            "--genomeSAindexNbases",
            "5",
            "--sjdbGTFfile",
            &gtf,
            "--sjdbOverhang",
            "59",
            "--genomeType",
            gtype,
            "--outFileNamePrefix",
            &p(&fx.dir.join(format!("{gtype}_"))),
        ]));
        assert_ne!(code, 0);
        assert_ne!(code, 101, "no panic");
        let log = read(&gdir.join("Log.out"));
        assert!(log.contains("is not supported in star-rs"), "{log}");
    }
}

// ------------------------------------------------------------------ a3-6

#[test]
fn sjdb_file_junction_with_start_zero_is_skipped() {
    let fx = fixture("a36");
    let sj = fx.dir.join("j.tab");
    std::fs::write(&sj, "chr1\t0\t100\t-\nchr1\t401\t1000\t+\n").unwrap();
    let gdir = generate(
        &fx,
        "gsj",
        &["--sjdbFileChrStartEnd", sj.to_str().unwrap(), "--sjdbOverhang", "59"],
    );
    let list = read(&gdir.join("sjdbList.out.tab"));
    assert_eq!(list, "chr1\t401\t1000\t+\n");
    assert!(read(&gdir.join("Log.out")).contains("will skip this junction"));
}

// ------------------------------------------------------------------ a2-5

fn n_input_reads(log_final: &str) -> u64 {
    log_final
        .lines()
        .find(|l| l.contains("Number of input reads"))
        .and_then(|l| l.split('\t').nth(1))
        .unwrap()
        .trim()
        .parse()
        .unwrap()
}

#[test]
fn blank_lines_do_not_drop_later_files() {
    let fx = fixture("a25");
    let plain = generate(&fx, "gplain", &[]);
    let reads = read(&fx.reads);
    let n_reads = reads.lines().count() as u64 / 4;
    let blank_end = fx.dir.join("blank_end.fq");
    std::fs::write(&blank_end, format!("{reads}\n")).unwrap();
    let list = format!("{},{}", p(&blank_end), p(&fx.reads));

    for (name, command) in [("builtin", None), ("cmd", Some("cat"))] {
        let prefix = fx.dir.join(format!("{name}_"));
        let mut a = vec![
            "--genomeDir".to_string(),
            p(&plain),
            "--readFilesIn".to_string(),
            list.clone(),
            "--outFileNamePrefix".to_string(),
            p(&prefix),
        ];
        if let Some(c) = command {
            a.push("--readFilesCommand".to_string());
            a.push(c.to_string());
        }
        let a_ref: Vec<&str> = a.iter().map(String::as_str).collect();
        assert_eq!(run_cli_binary(&args(&a_ref)), 0);
        let fin = read(&fx.dir.join(format!("{name}_Log.final.out")));
        assert_eq!(n_input_reads(&fin), 2 * n_reads, "{name}");
    }

    // a trailing blank line of a single file: same as upstream (2 log lines)
    let prefix = fx.dir.join("single_");
    assert_eq!(
        run_cli_binary(&args(&[
            "--genomeDir",
            &p(&plain),
            "--readFilesIn",
            &p(&blank_end),
            "--outFileNamePrefix",
            &p(&prefix),
        ])),
        0
    );
    let log = read(&fx.dir.join("single_Log.out"));
    assert_eq!(log.matches("end of input stream, nextChar=10").count(), 2, "{log}");

    // a blank line followed by more reads in the same file: fatal error
    let mid = fx.dir.join("blank_mid.fq");
    let mut lines: Vec<&str> = reads.lines().collect();
    lines.insert(8, "");
    std::fs::write(&mid, lines.join("\n") + "\n").unwrap();
    let code = run_cli_binary(&args(&[
        "--genomeDir",
        &p(&plain),
        "--readFilesIn",
        &p(&mid),
        "--outFileNamePrefix",
        &p(&fx.dir.join("mid_")),
    ]));
    assert_eq!(code, 104);
    assert!(read(&fx.dir.join("mid_Log.out")).contains("blank line in the read file(s) before read # 3"));
}

// ------------------------------------------------------------------ a2-6, a2-7

#[test]
fn sam_input_header_lines_from_all_files() {
    let fx = fixture("a26");
    let plain = generate(&fx, "gplain", &[]);
    let reads = read(&fx.reads);
    let lines: Vec<&str> = reads.lines().collect();
    let sam_record = |i: usize| {
        format!(
            "{}\t4\t*\t0\t0\t*\t*\t0\t0\t{}\t{}\n",
            &lines[4 * i][1..],
            lines[4 * i + 1],
            lines[4 * i + 3]
        )
    };
    let f1 = fx.dir.join("a.sam");
    let f2 = fx.dir.join("b.sam");
    std::fs::write(&f1, format!("@HD\tVN:1.0\n@CO\tfirst\n{}{}", sam_record(0), sam_record(1))).unwrap();
    std::fs::write(&f2, format!("@CO\tsecond\n@RG\tID:z\n{}{}", sam_record(2), sam_record(3))).unwrap();
    let list = format!("{},{}", p(&f1), p(&f2));
    for (name, command) in [("plain", None), ("cmd", Some("cat"))] {
        let prefix = fx.dir.join(format!("{name}_"));
        let mut a = vec![
            "--genomeDir".to_string(),
            p(&plain),
            "--readFilesIn".to_string(),
            list.clone(),
            "--readFilesType".to_string(),
            "SAM".to_string(),
            "SE".to_string(),
            "--outFileNamePrefix".to_string(),
            p(&prefix),
        ];
        if let Some(c) = command {
            a.push("--readFilesCommand".to_string());
            a.push(c.to_string());
        }
        let a_ref: Vec<&str> = a.iter().map(String::as_str).collect();
        assert_eq!(run_cli_binary(&args(&a_ref)), 0);
        let sam = read(&fx.dir.join(format!("{name}_Aligned.out.sam")));
        let header: Vec<&str> = sam.lines().filter(|l| l.starts_with('@')).collect();
        for want in ["@CO\tfirst", "@CO\tsecond", "@RG\tID:z"] {
            assert_eq!(header.iter().filter(|l| **l == want).count(), 1, "{name}: {want}\n{sam}");
        }
        assert!(!header.contains(&"@HD\tVN:1.0"));
    }
}

// ------------------------------------------------------------------ a6-8, a6-9

#[test]
fn missing_read_file_is_reported_before_genome_load() {
    let fx = fixture("a68");
    let plain = generate(&fx, "gplain", &[]);
    let missing = fx.dir.join("missing.fq");
    let code = run_cli_binary(&args(&[
        "--genomeDir",
        &p(&plain),
        "--readFilesIn",
        &p(&missing),
        "--outFileNamePrefix",
        &p(&fx.dir.join("e1_")),
    ]));
    assert_eq!(code, 102);
    let log = read(&fx.dir.join("e1_Log.out"));
    assert!(log.contains("could not open readFilesIn="));
    assert!(!log.contains("Reading genome generation parameters"));

    let code = run_cli_binary(&args(&[
        "--genomeDir",
        &p(&plain),
        "--readFilesManifest",
        &p(&fx.dir.join("missing.tsv")),
        "--outFileNamePrefix",
        &p(&fx.dir.join("e2_")),
    ]));
    assert_eq!(code, 109);
}

// ------------------------------------------------------------------ a2-8

#[test]
fn manifest_with_empty_read_group_column_is_accepted() {
    let fx = fixture("a28");
    let plain = generate(&fx, "gplain", &[]);
    let manifest = fx.dir.join("m.tsv");
    std::fs::write(&manifest, format!("{}\t-\t\n", p(&fx.reads))).unwrap();
    let code = run_cli_binary(&args(&[
        "--genomeDir",
        &p(&plain),
        "--readFilesManifest",
        &p(&manifest),
        "--outFileNamePrefix",
        &p(&fx.dir.join("m_")),
    ]));
    assert_eq!(code, 0);
    let sam = read(&fx.dir.join("m_Aligned.out.sam"));
    assert!(sam.contains("@RG\tID:\n"), "{sam}");
}

// ------------------------------------------------------------------ a3-2

#[test]
fn on_the_fly_insertion_in_place_matches_genome_generate() {
    // sjdbInsertJunctions now inserts into the loaded genome in place (no
    // copy); the saved run-time genome must equal the generated one
    let fx = fixture("a32");
    let gtf = p(&fx.gtf);
    let with_copy = generate(&fx, "gann", &["--sjdbGTFfile", &gtf, "--sjdbOverhang", "59"]);
    // the on-the-fly path (in place) must give the same Genome/SA as genomeGenerate
    let plain = generate(&fx, "gplain", &[]);
    let prefix = fx.dir.join("save_");
    assert_eq!(
        run_cli_binary(&args(&[
            "--genomeDir",
            &p(&plain),
            "--readFilesIn",
            &p(&fx.reads),
            "--sjdbGTFfile",
            &gtf,
            "--sjdbOverhang",
            "59",
            "--sjdbInsertSave",
            "All",
            "--outFileNamePrefix",
            &p(&prefix),
        ])),
        0
    );
    let saved = fx.dir.join("save__STARgenome");
    for f in ["Genome", "SA", "SAindex", "sjdbList.out.tab", "sjdbInfo.txt"] {
        assert_eq!(
            std::fs::read(with_copy.join(f)).unwrap(),
            std::fs::read(saved.join(f)).unwrap(),
            "{f}"
        );
    }
}
