//! Regression tests for the round-2 STARsolo fix stream (audit2 a4 / a5, solo parts of a2).
//!
//! Small synthetic data set (same layout as tests/fix_solo.rs):
//! * chr1, 3000 bp pseudo-random sequence
//! * G1 (+) exons 101-400, 601-900; G2 (-) exon 1201-1700; G3 (+) exon 2001-2500
//! * whitelist CB_C, CB_A, CB_B
//! * cDNA reads 50 bp (chimeric reads 80 bp), barcode read CB16 + UMI12

use star_rs::cli::run_cli;
use star_rs::error_warning::fatal_error_code_and_message;
use std::path::{Path, PathBuf};
use std::sync::OnceLock;

const CB_A: &str = "AAACCCAAGAAACACT";
const CB_B: &str = "CAACCCAAGAAACACT";
const CB_C: &str = "GAACCCAAGAAACACT";
const UMIS: [&str; 6] = [
    "ACGTACGTACGT",
    "TGCATGCATGCA",
    "CATGCATGCATG",
    "GTACGTACGTAC",
    "AACCGGTTAACC",
    "TTGGCCAATTGG",
];

fn genome_sequence() -> Vec<u8> {
    let mut state = 0x9E37_79B9_7F4A_7C15_u64;
    (0..3000)
        .map(|_| {
            state ^= state >> 12;
            state ^= state << 25;
            state ^= state >> 27;
            b"ACGT"[(state.wrapping_mul(0x2545_F491_4F6C_DD1D) >> 62) as usize]
        })
        .collect()
}

fn rc(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|c| match c {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            _ => b'A',
        })
        .collect()
}

fn args(v: &[&str]) -> Vec<String> {
    std::iter::once("STAR")
        .chain(v.iter().copied())
        .map(str::to_string)
        .collect()
}

struct Fixture {
    dir: PathBuf,
}

fn write_fastq(path: &Path, reads: &[(String, Vec<u8>)]) {
    let mut s = String::new();
    for (name, seq) in reads {
        s.push_str(&format!(
            "@{name}\n{}\n+\n{}\n",
            std::str::from_utf8(seq).unwrap(),
            "I".repeat(seq.len())
        ));
    }
    std::fs::write(path, s).unwrap();
}

fn fixture() -> &'static Fixture {
    static FIXTURE: OnceLock<Fixture> = OnceLock::new();
    FIXTURE.get_or_init(|| {
        let dir = Path::new(env!("CARGO_TARGET_TMPDIR"))
            .join(format!("star_rs_fix_r2solo_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(dir.join("gen")).unwrap();
        let g = genome_sequence();
        let mut fa = String::from(">chr1\n");
        for chunk in g.chunks(60) {
            fa.push_str(std::str::from_utf8(chunk).unwrap());
            fa.push('\n');
        }
        std::fs::write(dir.join("g.fa"), fa).unwrap();
        let mut gtf = String::new();
        for (gid, strand, exons) in [
            ("G1", '+', vec![(101, 400), (601, 900)]),
            ("G2", '-', vec![(1201, 1700)]),
            ("G3", '+', vec![(2001, 2500)]),
        ] {
            for (a, b) in exons {
                gtf.push_str(&format!(
                    "chr1\tt\texon\t{a}\t{b}\t.\t{strand}\t.\tgene_id \"{gid}\"; transcript_id \"T{gid}\"; gene_name \"N{gid}\";\n"
                ));
            }
        }
        std::fs::write(dir.join("g.gtf"), gtf).unwrap();
        std::fs::write(dir.join("wl.txt"), format!("{CB_C}\n{CB_A}\n{CB_B}\n")).unwrap();
        // Transcript3p cluster file: CB_A -> 1, CB_B -> 2, a CB that is not in the whitelist
        // but sorts before CB_C (C++ would assign it to CB_C, a5-6)
        std::fs::write(
            dir.join("clusters.txt"),
            format!("{CB_A} 1\n{CB_B} 2\nCAACCCAAGAAACACC 3\n"),
        )
        .unwrap();

        let gseq = |a: usize, b: usize| g[a - 1..b].to_vec();
        let sense = |s: usize| gseq(s, s + 49);
        let anti = |s: usize| rc(&gseq(s, s + 49));
        let u = |i: usize| UMIS[i].to_string();
        // (CB, UMI, cDNA)
        let reads: Vec<(String, String, Vec<u8>)> = vec![
            (CB_A.into(), u(0), sense(150)),
            (CB_A.into(), u(0), sense(160)),
            (CB_A.into(), u(1), sense(200)),
            (CB_A.into(), u(2), anti(1300)),
            // UMI 3 of CB_A seen in G1 (2 reads) and G3 (1 read): a multigene UMI
            (CB_A.into(), u(3), sense(250)),
            (CB_A.into(), u(3), sense(260)),
            (CB_A.into(), u(3), sense(2100)),
            (CB_B.into(), u(4), sense(2150)),
            (CB_C.into(), u(5), anti(1500)),
        ];
        let mut r1 = Vec::new();
        let mut r2 = Vec::new();
        for (i, (cb, umi, cdna)) in reads.iter().enumerate() {
            r1.push((format!("r{i}"), format!("{cb}{umi}").into_bytes()));
            r2.push((format!("r{i}"), cdna.clone()));
        }
        write_fastq(&dir.join("R1.fq"), &r1);
        write_fastq(&dir.join("R2.fq"), &r2);

        // chimeric reads: 40 bases of one locus + 40 bases of a distant locus, on either strand
        let mut c1 = Vec::new();
        let mut c2 = Vec::new();
        let cbs = [CB_A, CB_B, CB_C];
        for i in 0..6usize {
            let a = 120 + 37 * i;
            let b = 2050 + 41 * i;
            let mut seq = gseq(a, a + 39);
            if i % 2 == 0 {
                seq.extend(gseq(b, b + 39));
            } else {
                seq.extend(rc(&gseq(b, b + 39)));
            }
            if i % 3 == 2 {
                seq = rc(&seq);
            }
            c1.push((format!("c{i}"), format!("{}{}", cbs[i % 3], UMIS[i]).into_bytes()));
            c2.push((format!("c{i}"), seq));
        }
        write_fastq(&dir.join("C1.fq"), &c1);
        write_fastq(&dir.join("C2.fq"), &c2);

        let d = |p: &str| dir.join(p).to_str().unwrap().to_string();
        let generated = run_cli(&args(&[
            "--runMode",
            "genomeGenerate",
            "--genomeDir",
            &d("gen"),
            "--genomeFastaFiles",
            &d("g.fa"),
            "--sjdbGTFfile",
            &d("g.gtf"),
            "--sjdbOverhang",
            "49",
            "--genomeSAindexNbases",
            "5",
            "--outFileNamePrefix",
            &d("gen_"),
        ]))
        .unwrap();
        assert_eq!(generated.exit_code, 0);
        Fixture { dir }
    })
}

/// Run a CB_UMI_Simple solo job; Err((exit code, message)) on fatal errors.
fn run_solo_reads(
    label: &str,
    cdna: &str,
    barcodes: &str,
    extra: &[&str],
) -> Result<PathBuf, (i32, String)> {
    let fx = fixture();
    let out = fx.dir.join(label);
    let _ = std::fs::remove_dir_all(&out);
    std::fs::create_dir_all(&out).unwrap();
    let d = |p: &str| fx.dir.join(p).to_str().unwrap().to_string();
    let mut a = vec![
        "--genomeDir".to_string(),
        d("gen"),
        "--readFilesIn".to_string(),
        d(cdna),
        d(barcodes),
        "--soloType".to_string(),
        "CB_UMI_Simple".to_string(),
        "--soloCBwhitelist".to_string(),
        d("wl.txt"),
        "--soloUMIlen".to_string(),
        "12".to_string(),
        "--outSAMtype".to_string(),
        "None".to_string(),
        "--outFileNamePrefix".to_string(),
        format!("{}/", out.to_str().unwrap()),
    ];
    a.extend(
        extra
            .iter()
            .map(|s| s.replace("{dir}", fx.dir.to_str().unwrap())),
    );
    match run_cli(&args(&a.iter().map(String::as_str).collect::<Vec<_>>())) {
        Ok(r) if r.exit_code == 0 => Ok(out),
        Ok(r) => Err((r.exit_code, String::new())),
        Err(e) => Err(fatal_error_code_and_message(&e)),
    }
}

fn run_solo(label: &str, extra: &[&str]) -> Result<PathBuf, (i32, String)> {
    run_solo_reads(label, "R2.fq", "R1.fq", extra)
}

fn read(p: &Path) -> String {
    std::fs::read_to_string(p).unwrap_or_else(|e| panic!("{}: {e}", p.display()))
}

const MTX_HEADER: &str = "%%MatrixMarket matrix coordinate integer general\n%\n";

#[test]
fn a4_1_clipping_is_initialized_after_solo() {
    // C++ initializes pSolo before pClip: with a separate barcode read readNmates=1, so one
    // clip value is required and CellRanger4 clipping is valid (exit 0 upstream, verified with
    // the upstream binary using --soloFeatures SJ).
    let base = run_solo("clip_base", &["--soloFeatures", "Gene"]).unwrap();
    let cr4 = run_solo(
        "clip_cr4",
        &["--soloFeatures", "Gene", "--clipAdapterType", "CellRanger4"],
    )
    .unwrap();
    assert!(cr4.join("Solo.out/Gene/raw/matrix.mtx").exists());
    let clip3 = run_solo("clip_3p", &["--soloFeatures", "Gene", "--clip3pNbases", "5"]).unwrap();
    // clipping 5 bases of the 50-base cDNA does not change gene assignment here
    assert_eq!(
        read(&clip3.join("Solo.out/Gene/raw/matrix.mtx")),
        read(&base.join("Solo.out/Gene/raw/matrix.mtx"))
    );
    // two values do not match the single cDNA mate (C++: exit 102)
    let (code, msg) = run_solo(
        "clip_3p_two",
        &["--soloFeatures", "Gene", "--clip3pNbases", "5", "5"],
    )
    .unwrap_err();
    assert_eq!(code, 102, "{msg}");
    assert!(msg.contains("--clip3pNbases has to contain 1 values"), "{msg}");
}

#[test]
fn a4_2_records_go_to_temporary_files() {
    let out = run_solo(
        "tmp_records",
        &["--soloFeatures", "Gene", "GeneFull", "--outTmpKeep", "All"],
    )
    .unwrap();
    let gene_tmp = read(&out.join("_STARtmp/soloGene_0"));
    // one record per counted read: umi gene cbMatch cb
    assert_eq!(gene_tmp.lines().count(), 9, "{gene_tmp}");
    assert!(out.join("_STARtmp/soloGeneFull_0").exists());
    // the counts read back from the files
    assert_eq!(
        read(&out.join("Solo.out/Gene/raw/matrix.mtx")),
        format!("{MTX_HEADER}3 3 5\n1 1 3\n2 1 1\n3 1 1\n3 2 1\n2 3 1\n")
    );
}

#[test]
fn a5_5_multigene_umi_all_removes_multigene_umis() {
    // UMI 3 of CB_A maps to G1 (2 reads) and G3 (1 read). No filtering: counted in both genes.
    let none = run_solo("mg_none", &["--soloFeatures", "Gene"]).unwrap();
    assert_eq!(
        read(&none.join("Solo.out/Gene/raw/matrix.mtx")),
        format!("{MTX_HEADER}3 3 5\n1 1 3\n2 1 1\n3 1 1\n3 2 1\n2 3 1\n")
    );
    // MultiGeneUMI keeps the gene with the most reads (G1)
    let mg = run_solo(
        "mg_mg",
        &["--soloFeatures", "Gene", "--soloUMIfiltering", "MultiGeneUMI"],
    )
    .unwrap();
    assert_eq!(
        read(&mg.join("Solo.out/Gene/raw/matrix.mtx")),
        format!("{MTX_HEADER}3 3 4\n1 1 3\n2 1 1\n3 2 1\n2 3 1\n")
    );
    // MultiGeneUMI_All removes the UMI from both genes (documented behaviour; upstream does not)
    let all = run_solo(
        "mg_all",
        &["--soloFeatures", "Gene", "--soloUMIfiltering", "MultiGeneUMI_All"],
    )
    .unwrap();
    assert_eq!(
        read(&all.join("Solo.out/Gene/raw/matrix.mtx")),
        format!("{MTX_HEADER}3 3 4\n1 1 2\n2 1 1\n3 2 1\n2 3 1\n")
    );
}

#[test]
fn a5_1_transcript3p_writes_its_outputs() {
    let out = run_solo(
        "t3p",
        &[
            "--soloFeatures",
            "Gene",
            "Transcript3p",
            "--soloClusterCBfile",
            "{dir}/clusters.txt",
        ],
    )
    .unwrap();
    let t3 = out.join("Solo.out/Transcript3p");
    assert_eq!(
        read(&t3.join("features.tsv")),
        "TG1\t600\tNG1\nTG2\t500\tNG2\nTG3\t500\tNG3\n"
    );
    let mtx = read(&t3.join("matrix.mtx"));
    assert!(
        mtx.starts_with("%%MatrixMarket matrix coordinate real general\n%\n3 2 "),
        "{mtx}"
    );
    assert!(t3.join("transcriptEndDistanceDistribution.txt").exists());
    let log = read(&out.join("Log.out"));
    // a5-6: the CB missing from the whitelist is ignored with the warning, not mapped to CB_C
    assert!(
        log.contains("WARNING: cluster CB sequence not present in whitelist and is ignored: CAACCCAAGAAACACC"),
        "{log}"
    );
}

#[test]
fn a5_7_sj_feature_without_sj_output_is_fatal() {
    let (code, msg) = run_solo(
        "sj_none",
        &["--soloFeatures", "SJ", "--outSJtype", "None"],
    )
    .unwrap_err();
    assert_eq!(code, 109, "{msg}");
    assert!(
        msg.starts_with("SoloFeature_processRecords.cpp:30:processRecords: exiting because of *INPUT FILE* error: could not open input file"),
        "{msg}"
    );
    assert!(msg.contains("SJ.start_gap.tsv"), "{msg}");
}

#[test]
fn a5_8_output_directories_use_run_dir_perm_and_are_logged() {
    let out = run_solo("perm", &["--soloFeatures", "Gene", "--soloCellFilter", "TopCells", "2"])
        .unwrap();
    let log = read(&out.join("Log.out"));
    assert!(log.contains("Solo output directory directory created: "), "{log}");
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        for dir in ["Solo.out", "Solo.out/Gene", "Solo.out/Gene/raw", "Solo.out/Gene/filtered"] {
            let mode = std::fs::metadata(out.join(dir)).unwrap().permissions().mode() & 0o777;
            assert_eq!(mode, 0o700, "{dir}");
        }
    }
    // TopCells 2: the 2nd cell has 1 UMI, tied with the 3rd
    assert_eq!(
        read(&out.join("Solo.out/Gene/filtered/barcodes.tsv")),
        format!("{CB_A}\n{CB_B}\n{CB_C}\n")
    );
}

#[test]
fn a4_8_too_few_out_file_names_is_fatal_at_parameter_time() {
    let (code, msg) = run_solo(
        "outnames",
        &["--soloFeatures", "Gene", "--soloOutFileNames", "Solo.out/"],
    )
    .unwrap_err();
    assert_eq!(code, 102, "{msg}");
    assert!(msg.contains("--soloOutFileNames has to contain 4 values"), "{msg}");
}

#[test]
fn a4_7_unknown_feature_message_matches_upstream() {
    let (code, msg) = run_solo("badfeat", &["--soloFeatures", "SJ", "Foo"]).unwrap_err();
    assert_eq!(code, 102);
    assert!(
        msg.contains("unrecognized option(s) in --soloFeatures SJ Foo \nSOLUTION: use allowed option: SJ   OR   SJ   OR   Transcript3p   OR   GeneFull"),
        "{msg}"
    );
}

#[test]
fn a2_3_a2_4_chimeric_junctions_with_solo() {
    // a2-3: old chimeric output used readFilesIn.size() (counting the barcode read) to pick the
    // left mate and panicked in debug builds
    let old = run_solo_reads(
        "chim_old",
        "C2.fq",
        "C1.fq",
        &["--soloFeatures", "Gene", "--chimSegmentMin", "12", "--chimOutType", "Junctions"],
    )
    .unwrap();
    let junctions_old = read(&old.join("Chimeric.out.junction"));
    assert!(!junctions_old.contains("18446744"), "{junctions_old}");

    // the CIGARs equal those of the same cDNA reads mapped without solo
    let fx = fixture();
    let plain = fx.dir.join("chim_plain");
    let _ = std::fs::remove_dir_all(&plain);
    std::fs::create_dir_all(&plain).unwrap();
    let r = run_cli(&args(&[
        "--genomeDir",
        fx.dir.join("gen").to_str().unwrap(),
        "--readFilesIn",
        fx.dir.join("C2.fq").to_str().unwrap(),
        "--chimSegmentMin",
        "12",
        "--chimOutType",
        "Junctions",
        "--outSAMtype",
        "None",
        "--outFileNamePrefix",
        &format!("{}/", plain.to_str().unwrap()),
    ]))
    .unwrap();
    assert_eq!(r.exit_code, 0);
    assert_eq!(junctions_old, read(&plain.join("Chimeric.out.junction")));

    // a2-4: CB/UMI columns hold the barcode of the read itself (C++: the previous read's)
    let mult = run_solo_reads(
        "chim_mult",
        "C2.fq",
        "C1.fq",
        &[
            "--soloFeatures",
            "Gene",
            "--chimSegmentMin",
            "12",
            "--chimOutType",
            "Junctions",
            "--chimMultimapNmax",
            "5",
        ],
    )
    .unwrap();
    let junctions = read(&mult.join("Chimeric.out.junction"));
    let cbs = [CB_A, CB_B, CB_C];
    let mut n = 0;
    for line in junctions.lines().filter(|l| !l.starts_with('#') && !l.starts_with("chr_donorA")) {
        let f: Vec<&str> = line.split('\t').collect();
        let i: usize = f[9].trim_start_matches('c').parse().unwrap();
        assert_eq!(f[f.len() - 2], cbs[i % 3], "{line}");
        assert_eq!(f[f.len() - 1], UMIS[i], "{line}");
        n += 1;
    }
    assert!(n > 0, "{junctions}");
    // barcode statistics are unchanged by the extra extraction
    let nochim = run_solo_reads("chim_nochim", "C2.fq", "C1.fq", &["--soloFeatures", "Gene"]).unwrap();
    assert_eq!(
        read(&mult.join("Solo.out/Barcodes.stats")),
        read(&nochim.join("Solo.out/Barcodes.stats"))
    );
}

#[test]
fn a5_2_a5_4_cell_filtering_streams_matrix_and_copies_features() {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join(format!("star_rs_fix_r2solo_cf_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let raw = dir.join("raw");
    std::fs::create_dir_all(&raw).unwrap();
    std::fs::create_dir_all(dir.join("star")).unwrap();
    std::fs::write(raw.join("features.tsv"), "g1\tG1\tGene Expression\ng2\tG2\tGene Expression\n")
        .unwrap();
    std::fs::write(raw.join("barcodes.tsv"), "CB1\nCB2\nCB3\n").unwrap();
    // extra comment lines and irregular whitespace (C++ istream >> semantics)
    std::fs::write(
        raw.join("matrix.mtx"),
        format!("{MTX_HEADER}%extra\n2 3 4\n1 1 50\n2  1\t20\n1 2 30\n\n2 3 1"),
    )
    .unwrap();
    let filtered = format!("{}/filtered/", dir.to_str().unwrap());
    let run = |matrix_ok: bool| {
        run_cli(&args(&[
            "--runMode",
            "soloCellFiltering",
            raw.to_str().unwrap(),
            &filtered,
            "--soloCellFilter",
            "TopCells",
            "2",
            "--outFileNamePrefix",
            &format!("{}/star/", dir.to_str().unwrap()),
        ]))
        .map(|r| {
            assert!(matrix_ok);
            r.exit_code
        })
    };
    assert_eq!(run(true).unwrap(), 0);
    assert_eq!(
        read(&Path::new(&filtered).join("features.tsv")),
        "g1\tG1\tGene Expression\ng2\tG2\tGene Expression\n"
    );
    assert_eq!(read(&Path::new(&filtered).join("barcodes.tsv")), "CB1\nCB2\n");
    assert_eq!(
        read(&Path::new(&filtered).join("matrix.mtx")),
        format!("{MTX_HEADER}2 2 3\n1 1 50\n2 1 20\n1 2 30\n")
    );
    let log = read(&dir.join("star/Log.out"));
    assert!(log.contains("Solo output directory directory created: "), "{log}");

    // malformed and truncated matrices are fatal errors, not panics
    std::fs::write(raw.join("matrix.mtx"), format!("{MTX_HEADER}2 3 4\n1 1 50\n2 x 20\n")).unwrap();
    let err = run(false).unwrap_err();
    assert!(err.contains("invalid cell entry x"), "{err}");
    std::fs::write(raw.join("matrix.mtx"), format!("{MTX_HEADER}2 3 4000000000\n1 1 50\n")).unwrap();
    let err = run(false).unwrap_err();
    assert!(err.contains("missing gene entry"), "{err}");
}

#[test]
fn a4_9_long_cell_barcode_one_mismatch_does_not_overflow() {
    let p_solo = star_rs::ParametersSolo {
        cb_match_wl: star_rs::CBMatchWL {
            mm1: true,
            mm1_multi: true,
            ..Default::default()
        },
        ..Default::default()
    };
    let cb = "ACGTACGTACGTACGTACGTACGTACGTACGTACG"; // 35 bases
    let qual = "I".repeat(cb.len());
    // only checks that the 1MM search does not shift past bit 63 (C++ UB, Rust debug panic)
    let _ =
        star_rs::soloreadbarcode_getcbandumi_l9_soloreadbarcode_matchcbtowl(&p_solo, cb, &qual, &[1, 2, 3]);
    let cbn = "ACGTACGTACGTACGTACGTACGTACGTACGTANG";
    let _ =
        star_rs::soloreadbarcode_getcbandumi_l9_soloreadbarcode_matchcbtowl(&p_solo, cbn, &qual, &[1, 2, 3]);
}

#[test]
fn record_stream_memory_and_file_modes() {
    use std::fmt::Write as _;
    let mut mem = star_rs::SoloRecordStream::default();
    write!(mem, "1 2 3\n4 5 6\n").unwrap();
    mem.finish().unwrap();
    let mut lines = Vec::new();
    let mut rd = mem.reader().unwrap();
    let mut line = String::new();
    while rd.next_line(&mut line).unwrap() {
        lines.push(line.clone());
    }
    assert_eq!(lines, vec!["1 2 3", "4 5 6"]);

    let dir = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join(format!("star_rs_fix_r2solo_stream_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("soloGene_0").to_str().unwrap().to_string();
    let mut file = star_rs::SoloRecordStream::new(Some(path.clone()));
    // nothing written yet: no file, empty reader
    file.finish().unwrap();
    assert!(!file.reader().unwrap().next_line(&mut line).unwrap());
    file.push_str("7 8");
    file.push('\n');
    // reading before finish is an internal error, not silently truncated data
    assert!(file.reader().is_err());
    file.finish().unwrap();
    assert_eq!(read(Path::new(&path)), "7 8\n");
    let mut rd = file.reader().unwrap();
    assert!(rd.next_line(&mut line).unwrap());
    assert_eq!(line, "7 8");
    // unwritable path: sticky error reported at finish
    let mut bad = star_rs::SoloRecordStream::new(Some(format!("{}/no/such/dir/x", dir.display())));
    bad.push_str("1\n");
    assert!(bad.finish().is_err());
}

// r3perf a5-2: the Transcript3p EM lines are part of the stdout timeline, before
// "finished Solo counting" (C++ prints them to cout while counting)
#[test]
fn a5_2_transcript3p_em_lines_come_before_finished_solo_counting() {
    let fx = fixture();
    let out = fx.dir.join("t3p_stdout");
    let _ = std::fs::remove_dir_all(&out);
    std::fs::create_dir_all(&out).unwrap();
    let d = |p: &str| fx.dir.join(p).to_str().unwrap().to_string();
    let a = vec![
        "--genomeDir".to_string(), d("gen"),
        "--readFilesIn".to_string(), d("R2.fq"), d("R1.fq"),
        "--soloType".to_string(), "CB_UMI_Simple".to_string(),
        "--soloCBwhitelist".to_string(), d("wl.txt"),
        "--soloUMIlen".to_string(), "12".to_string(),
        "--outSAMtype".to_string(), "None".to_string(),
        "--outFileNamePrefix".to_string(), format!("{}/", out.to_str().unwrap()),
        "--soloFeatures".to_string(), "Gene".to_string(), "Transcript3p".to_string(),
        "--soloClusterCBfile".to_string(), d("clusters.txt"),
    ];
    let r = run_cli(&args(&a.iter().map(String::as_str).collect::<Vec<_>>())).unwrap();
    let so = &r.log_stdout;
    let started = so.find("..... started Solo counting").expect(so);
    let finished = so.find("..... finished Solo counting").expect(so);
    let between = &so[started..finished];
    let between = &between[between.find('\n').unwrap() + 1..];
    let em_lines: Vec<&str> = between.lines().collect();
    // the last line before "finished" is only the timestamp prefix of that line
    assert!(em_lines.len() > 1, "{so}");
    assert!(!so[finished..].lines().skip(1).any(|l| !l.contains(" ..... ")), "{so}");
}
