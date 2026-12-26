//! Regression tests for the STARsolo fix stream (audit 4_solo_read / 5_solo_feature).
//!
//! The upstream Mac binary cannot run solo (uninitialized `transform.outQuant`), so the expected
//! values below are derived by hand from the C++ sources for a small synthetic data set:
//!
//! * chr1, 3000 bp pseudo-random sequence
//! * G1 (+) exons 101-400, 601-900; G2 (-) exon 1201-1700; G3 (+) exon 2001-2500
//! * whitelist CB_C, CB_A, CB_B (sorted: CB_A, CB_B, CB_C)
//! * reads (cDNA 50 bp, barcode read CB16 + UMI12):
//!   - CB_A: G1 sense U0 x3, U1, U1 with 1 mismatch (collapsed by 1MM_All); G2 sense U2, U3;
//!     G3 antisense U8; G1 intronic U4
//!   - CB_B: G3 sense U4; G1 spliced (exon1/exon2) U5
//!   - CB_C: G2 sense U6; CB_C with one mismatch, G2 sense U7 (CB corrected via 1MM)
//!   - one read with a CB not in the whitelist

use star_rs::cli::run_cli;
use star_rs::solo_format_double;
use std::path::{Path, PathBuf};
use std::sync::OnceLock;

const CB_A: &str = "AAACCCAAGAAACACT";
const CB_B: &str = "CAACCCAAGAAACACT";
const CB_C: &str = "GAACCCAAGAAACACT";
const UMIS: [&str; 9] = [
    "ACGTACGTACGT",
    "TGCATGCATGCA",
    "CATGCATGCATG",
    "GTACGTACGTAC",
    "AACCGGTTAACC",
    "TTGGCCAATTGG",
    "CCAAGGTTCCAA",
    "GGTTAACCGGTT",
    "ATATCGCGATAT",
];

fn genome_sequence() -> Vec<u8> {
    // xorshift64*: deterministic pseudo-random genome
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

fn mismatch(s: &str, pos: usize) -> String {
    let mut b = s.as_bytes().to_vec();
    b[pos] = match b[pos] {
        b'A' => b'C',
        b'C' => b'G',
        b'G' => b'T',
        _ => b'A',
    };
    String::from_utf8(b).unwrap()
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

/// Genome + reads, generated once per test binary.
fn fixture() -> &'static Fixture {
    static FIXTURE: OnceLock<Fixture> = OnceLock::new();
    FIXTURE.get_or_init(|| {
        let dir = Path::new(env!("CARGO_TARGET_TMPDIR"))
            .join(format!("star_rs_fix_solo_{}", std::process::id()));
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

        let gseq = |a: usize, b: usize| g[a - 1..b].to_vec();
        let sense = |s: usize| gseq(s, s + 49);
        let anti = |s: usize| rc(&gseq(s, s + 49));
        let mut spliced = gseq(376, 400);
        spliced.extend(gseq(601, 625));
        let u = |i: usize| UMIS[i].to_string();
        let reads: Vec<(String, String, Vec<u8>)> = vec![
            (CB_A.into(), u(0), sense(150)),
            (CB_A.into(), u(0), sense(160)),
            (CB_A.into(), u(0), sense(170)),
            (CB_A.into(), u(1), sense(200)),
            (CB_A.into(), mismatch(UMIS[1], 11), sense(210)),
            (CB_A.into(), u(2), anti(1300)),
            (CB_A.into(), u(3), anti(1400)),
            (CB_B.into(), u(4), sense(2100)),
            (CB_B.into(), u(5), spliced),
            (CB_C.into(), u(6), anti(1500)),
            (mismatch(CB_C, 5), u(7), anti(1550)),
            (CB_A.into(), u(8), anti(2200)),
            ("TTTTGGGGTTTTGGGG".into(), u(0), sense(300)),
            (CB_A.into(), u(4), sense(450)),
        ];
        let mut r1 = String::new();
        let mut r2 = String::new();
        for (i, (cb, umi, cdna)) in reads.iter().enumerate() {
            r1.push_str(&format!("@r{i}\n{cb}{umi}\n+\n{}\n", "I".repeat(28)));
            r2.push_str(&format!(
                "@r{i}\n{}\n+\n{}\n",
                std::str::from_utf8(cdna).unwrap(),
                "I".repeat(cdna.len())
            ));
        }
        std::fs::write(dir.join("R1.fq"), r1).unwrap();
        std::fs::write(dir.join("R2.fq"), r2).unwrap();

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

fn run_solo(label: &str, extra: &[&str]) -> Result<PathBuf, String> {
    let fx = fixture();
    let out = fx.dir.join(label);
    let _ = std::fs::remove_dir_all(&out);
    std::fs::create_dir_all(&out).unwrap();
    let d = |p: &str| fx.dir.join(p).to_str().unwrap().to_string();
    let prefix = format!("{}/", out.to_str().unwrap());
    let mut a = vec![
        "--genomeDir".to_string(),
        d("gen"),
        "--readFilesIn".to_string(),
        d("R2.fq"),
        d("R1.fq"),
        "--soloType".to_string(),
        "CB_UMI_Simple".to_string(),
        "--soloCBwhitelist".to_string(),
        d("wl.txt"),
        "--soloUMIlen".to_string(),
        "12".to_string(),
        "--outSAMtype".to_string(),
        "None".to_string(),
        "--outFileNamePrefix".to_string(),
        prefix,
    ];
    a.extend(extra.iter().map(|s| s.to_string()));
    let r = run_cli(&args(&a.iter().map(String::as_str).collect::<Vec<_>>()))?;
    if r.exit_code != 0 {
        return Err(format!("exit code {}", r.exit_code));
    }
    Ok(out)
}

fn read(p: &Path) -> String {
    std::fs::read_to_string(p).unwrap_or_else(|e| panic!("{}: {e}", p.display()))
}

const MTX_HEADER: &str = "%%MatrixMarket matrix coordinate integer general\n%\n";

#[test]
fn simple_gene_genefull_sj_velocyto_complete_with_expected_matrices() {
    // S1/S4/S-01/S-02: CB_UMI_Simple runs used to panic; outputs must match hand-derived counts
    let out = run_solo("all", &["--soloFeatures", "Gene", "GeneFull", "SJ", "Velocyto"]).unwrap();
    let solo = out.join("Solo.out");
    assert_eq!(
        read(&solo.join("Gene/raw/barcodes.tsv")),
        format!("{CB_A}\n{CB_B}\n{CB_C}\n")
    );
    assert_eq!(
        read(&solo.join("Gene/raw/features.tsv")),
        "G1\tNG1\tGene Expression\nG2\tNG2\tGene Expression\nG3\tNG3\tGene Expression\n"
    );
    assert_eq!(
        read(&solo.join("Gene/raw/matrix.mtx")),
        format!("{MTX_HEADER}3 3 5\n1 1 2\n2 1 2\n1 2 1\n3 2 1\n2 3 2\n")
    );
    // the intronic G1 read adds one UMI to GeneFull
    assert_eq!(
        read(&solo.join("GeneFull/raw/matrix.mtx")),
        format!("{MTX_HEADER}3 3 5\n1 1 3\n2 1 2\n1 2 1\n3 2 1\n2 3 2\n")
    );
    // one annotated junction (401-600), seen by the CB_B spliced read
    assert_eq!(
        read(&solo.join("SJ/raw/matrix.mtx")),
        format!("{MTX_HEADER}1 3 1\n1 2 1\n")
    );
    // Velocyto: exonic reads spliced, the intronic G1 read unspliced
    assert_eq!(
        read(&solo.join("Velocyto/raw/spliced.mtx")),
        format!("{MTX_HEADER}3 3 5\n1 1 2\n2 1 2\n1 2 1\n3 2 1\n2 3 2\n")
    );
    assert_eq!(
        read(&solo.join("Velocyto/raw/unspliced.mtx")),
        format!("{MTX_HEADER}3 3 5\n1 1 1\n2 1 0\n1 2 0\n3 2 0\n2 3 0\n")
    );

    // Barcodes.stats: shared readBarSum survives across features (S-01)
    let bstats = read(&solo.join("Barcodes.stats"));
    assert!(bstats.contains("noNoWLmatch              1\n"), "{bstats}");
    assert!(bstats.contains("yesWLmatchExact             12\n"), "{bstats}");
    assert!(bstats.contains("yesOneWLmatchWithMM              1\n"), "{bstats}");

    // Features.stats: names initialized and per-thread stats summed
    let fstats = read(&solo.join("Gene/Features.stats"));
    for (name, value) in [
        ("noNoFeature", 2),
        ("yesWLmatch", 11),
        ("yessubWLmatch_UniqueFeature", 11),
        ("yesCellBarcodes", 3),
        ("yesUMIs", 8),
    ] {
        assert!(
            fstats.contains(&format!("{name:>50}{value:>15}\n")),
            "{name} {value}\n{fstats}"
        );
    }

    // Summary.csv uses C++ ostream double formatting (S-08)
    let summary = read(&solo.join("Gene/Summary.csv"));
    assert!(summary.contains("Reads With Valid Barcodes,0.928571\n"), "{summary}");
    assert!(summary.contains("Sequencing Saturation,0.272727\n"), "{summary}");
    assert!(summary.contains("Reads Mapped to Gene: Unique Gene,0.785714\n"), "{summary}");
    assert_eq!(read(&solo.join("Gene/UMIperCellSorted.txt")), "4\n2\n2\n");
}

#[test]
fn solo_strand_unstranded_and_reverse_map_like_star() {
    // S2/F04: Unstranded=-1, Forward=0, Reverse=1
    let out = run_solo("unstranded", &["--soloStrand", "Unstranded"]).unwrap();
    assert_eq!(
        read(&out.join("Solo.out/Gene/raw/matrix.mtx")),
        format!("{MTX_HEADER}3 3 6\n1 1 2\n2 1 2\n3 1 1\n1 2 1\n3 2 1\n2 3 2\n")
    );
    let out = run_solo("reverse", &["--soloStrand", "Reverse"]).unwrap();
    assert_eq!(
        read(&out.join("Solo.out/Gene/raw/matrix.mtx")),
        format!("{MTX_HEADER}3 3 1\n3 1 1\n")
    );
    let err = run_solo("badstrand", &["--soloStrand", "Sideways"]).unwrap_err();
    assert!(err.contains("--soloStrand"), "{err}");
}

#[test]
fn velocyto_without_gene_is_fatal_not_panic() {
    let err = run_solo("velo_only", &["--soloFeatures", "Velocyto"]).unwrap_err();
    assert!(err.contains("Velocyto requires --soloFeatures Gene"), "{err}");
}

#[test]
fn unknown_cb_type_is_fatal() {
    let err = run_solo("badcbtype", &["--soloCBtype", "Banana"]).unwrap_err();
    assert!(err.contains("--soloCBtype"), "{err}");
}

#[test]
fn format_double_matches_cpp_ostream_defaults() {
    assert_eq!(solo_format_double(0.0), "0");
    assert_eq!(solo_format_double(1.0), "1");
    assert_eq!(solo_format_double(13.0 / 14.0), "0.928571");
    assert_eq!(solo_format_double(6.5), "6.5");
    assert_eq!(solo_format_double(0.0001), "0.0001");
    assert_eq!(solo_format_double(0.00001234567), "1.23457e-05");
    assert_eq!(solo_format_double(123456.0), "123456");
    assert_eq!(solo_format_double(1234567.0), "1.23457e+06");
    assert_eq!(solo_format_double(999999.5), "1e+06");
    assert_eq!(solo_format_double(f64::NAN), "-nan");
    assert_eq!(solo_format_double(f64::INFINITY), "inf");
    assert_eq!(solo_format_double(f64::NEG_INFINITY), "-inf");
}

/// (read name, Z-type tags) of every record of a BGZF BAM file.
fn bam_records_z_tags(path: &Path) -> Vec<(String, Vec<(String, String)>)> {
    use std::io::Read;
    let mut data = Vec::new();
    flate2::read::MultiGzDecoder::new(std::fs::File::open(path).unwrap())
        .read_to_end(&mut data)
        .unwrap();
    assert_eq!(&data[..4], b"BAM\x01");
    let i32_at = |p: usize| i32::from_le_bytes(data[p..p + 4].try_into().unwrap()) as usize;
    let mut p = 8 + i32_at(4);
    let n_ref = i32_at(p);
    p += 4;
    for _ in 0..n_ref {
        p += 4 + i32_at(p) + 4;
    }
    let mut out = Vec::new();
    while p < data.len() {
        let block = i32_at(p);
        let rec = &data[p + 4..p + 4 + block];
        p += 4 + block;
        let l_name = rec[8] as usize;
        let n_cigar = u16::from_le_bytes([rec[12], rec[13]]) as usize;
        let l_seq = u32::from_le_bytes(rec[16..20].try_into().unwrap()) as usize;
        let name = String::from_utf8(rec[32..32 + l_name - 1].to_vec()).unwrap();
        let mut i = 32 + l_name + 4 * n_cigar + l_seq.div_ceil(2) + l_seq;
        let mut tags = Vec::new();
        while i < rec.len() {
            let tag = String::from_utf8(rec[i..i + 2].to_vec()).unwrap();
            let ty = rec[i + 2];
            i += 3;
            match ty {
                b'Z' => {
                    let end = i + rec[i..].iter().position(|&b| b == 0).unwrap();
                    tags.push((tag, String::from_utf8(rec[i..end].to_vec()).unwrap()));
                    i = end + 1;
                }
                b'c' | b'C' | b'A' => i += 1,
                b's' | b'S' => i += 2,
                b'i' | b'I' | b'f' => i += 4,
                other => panic!("unexpected BAM tag type {other}"),
            }
        }
        out.push((name, tags));
    }
    out
}

#[test]
fn sorted_bam_gets_cb_ub_tags() {
    // F12/S-04: CB/UB added while writing the coordinate-sorted BAM
    // (run_solo cannot be used: it already passes --outSAMtype None)
    let fx = fixture();
    let outdir = fx.dir.join("bamtags2");
    let _ = std::fs::remove_dir_all(&outdir);
    std::fs::create_dir_all(&outdir).unwrap();
    let d = |p: &str| fx.dir.join(p).to_str().unwrap().to_string();
    let prefix = format!("{}/", outdir.to_str().unwrap());
    let r = run_cli(&args(&[
        "--genomeDir",
        &d("gen"),
        "--readFilesIn",
        &d("R2.fq"),
        &d("R1.fq"),
        "--soloType",
        "CB_UMI_Simple",
        "--soloCBwhitelist",
        &d("wl.txt"),
        "--soloUMIlen",
        "12",
        "--outSAMtype",
        "BAM",
        "SortedByCoordinate",
        "--outSAMattributes",
        "NH",
        "HI",
        "CR",
        "UR",
        "CB",
        "UB",
        "--outFileNamePrefix",
        &prefix,
    ]))
    .unwrap();
    assert_eq!(r.exit_code, 0);
    let records = bam_records_z_tags(&outdir.join("Aligned.sortedByCoord.out.bam"));
    assert_eq!(records.len(), 14);
    let get = |name: &str, tag: &str| -> String {
        let (_, tags) = records.iter().find(|(n, _)| n == name).unwrap();
        tags.iter()
            .find(|(t, _)| t == tag)
            .map(|(_, v)| v.clone())
            .unwrap_or_else(|| panic!("{name} has no {tag}: {tags:?}"))
    };
    // exact whitelist CB
    assert_eq!(get("r0", "CB"), CB_A);
    assert_eq!(get("r0", "UB"), UMIS[0]);
    // CB with one mismatch is corrected; CR keeps the raw sequence
    assert_eq!(get("r10", "CR"), mismatch(CB_C, 5));
    assert_eq!(get("r10", "CB"), CB_C);
    assert_eq!(get("r10", "UB"), UMIS[7]);
    // CB not in the whitelist
    assert_eq!(get("r12", "CB"), "-");
    assert_eq!(get("r12", "UB"), "-");
    // CB and UB come last, in this order
    let (_, tags) = records.iter().find(|(n, _)| n == "r7").unwrap();
    let names: Vec<&str> = tags.iter().map(|(t, _)| t.as_str()).collect();
    assert_eq!(names, ["CR", "UR", "CB", "UB"]);
}

#[test]
fn mt19937_and_libstdcxx_discrete_distribution() {
    use star_rs::{libstdcxx_generate_canonical_f64, LibstdcxxDiscreteDistribution, Mt19937};
    // C++11 [rand.predef]: the 10000th output of a default-constructed mt19937 is 4123659995
    let mut rng = Mt19937::new(5489);
    let mut last = 0;
    for _ in 0..10000 {
        last = rng.next_u32();
    }
    assert_eq!(last, 4123659995);

    // generate_canonical<double,53> consumes two draws: (r1 + r2*2^32) / 2^64
    let mut a = Mt19937::new(19760110);
    let mut b = Mt19937::new(19760110);
    let r1 = b.next_u32() as f64;
    let r2 = b.next_u32() as f64;
    assert_eq!(
        libstdcxx_generate_canonical_f64(&mut a),
        (r1 + r2 * 4294967296.0) / 18446744073709551616.0
    );
    assert_eq!(a.next_u32(), b.next_u32());

    // lower_bound over normalized cumulative weights; a single weight never draws
    let single = LibstdcxxDiscreteDistribution::new(&[0.3]);
    let mut c = Mt19937::new(1);
    assert_eq!(single.sample(&mut c), 0);
    assert_eq!(c.next_u32(), Mt19937::new(1).next_u32());
    let d = LibstdcxxDiscreteDistribution::new(&[1.0, 0.0, 3.0]);
    let mut rng = Mt19937::new(7);
    let mut check = Mt19937::new(7);
    for _ in 0..1000 {
        let p = libstdcxx_generate_canonical_f64(&mut check);
        let expected = if p <= 0.25 { 0 } else { 2 };
        assert_eq!(d.sample(&mut rng), expected);
    }
}

#[test]
fn solo_cell_filtering_run_mode_with_emptydrops_does_not_panic() {
    // S-06: the runMode check tested outSAMmode, leaving umiDedup uninitialized
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join(format!("star_rs_fix_solo_cf_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let raw = dir.join("raw");
    std::fs::create_dir_all(&raw).unwrap();
    std::fs::write(raw.join("features.tsv"), "g1\tG1\ng2\tG2\n").unwrap();
    std::fs::write(raw.join("barcodes.tsv"), "CB1\nCB2\nCB3\n").unwrap();
    std::fs::write(
        raw.join("matrix.mtx"),
        format!("{MTX_HEADER}2 3 4\n1 1 50\n2 1 20\n1 2 30\n2 3 1\n"),
    )
    .unwrap();
    let filtered = format!("{}/filtered/", dir.to_str().unwrap());
    let prefix = format!("{}/star/", dir.to_str().unwrap());
    std::fs::create_dir_all(dir.join("star")).unwrap();
    let r = run_cli(&args(&[
        "--runMode",
        "soloCellFiltering",
        raw.to_str().unwrap(),
        &filtered,
        "--soloCellFilter",
        "EmptyDrops_CR",
        "--outFileNamePrefix",
        &prefix,
    ]))
    .unwrap();
    assert_eq!(r.exit_code, 0);
    let log = read(&dir.join("star/Log.out"));
    assert!(log.contains("emptyDrops_CR filtering: total number of cells: nCB=3"), "{log}");
    assert!(Path::new(&filtered).join("matrix.mtx").exists());
}

/// Run STAR in a fresh output directory; `{dir}` in arguments is replaced by the fixture dir.
fn run_star(label: &str, extra: &[&str]) -> Result<PathBuf, String> {
    let fx = fixture();
    let out = fx.dir.join(label);
    let _ = std::fs::remove_dir_all(&out);
    std::fs::create_dir_all(&out).unwrap();
    let d = |p: &str| fx.dir.join(p).to_str().unwrap().to_string();
    let mut a: Vec<String> = vec![
        "--genomeDir".into(),
        d("gen"),
        "--readFilesIn".into(),
        d("R2.fq"),
        d("R1.fq"),
        "--outFileNamePrefix".into(),
        format!("{}/", out.to_str().unwrap()),
    ];
    a.extend(
        extra
            .iter()
            .map(|s| s.replace("{dir}", fx.dir.to_str().unwrap())),
    );
    let r = run_cli(&args(&a.iter().map(String::as_str).collect::<Vec<_>>()))?;
    if r.exit_code != 0 {
        return Err(format!("exit code {}", r.exit_code));
    }
    Ok(out)
}

#[test]
fn complex_barcodes_give_same_counts_as_simple() {
    // S3/S4/S9/S18: complex positions parsed, umiL shared across chunks
    let fx = fixture();
    std::fs::write(fx.dir.join("wl1.txt"), "AAACCCAA\nCAACCCAA\nGAACCCAA\n").unwrap();
    std::fs::write(fx.dir.join("wl2.txt"), "GAAACACT\n").unwrap();
    let out = run_star(
        "complex",
        &[
            "--soloType",
            "CB_UMI_Complex",
            "--soloCBwhitelist",
            "{dir}/wl1.txt",
            "{dir}/wl2.txt",
            "--soloCBposition",
            "0_0_0_7",
            "0_8_0_15",
            "--soloUMIposition",
            "0_16_0_27",
            "--soloCBmatchWLtype",
            "1MM",
            "--outSAMtype",
            "None",
        ],
    )
    .unwrap();
    assert_eq!(
        read(&out.join("Solo.out/Gene/raw/barcodes.tsv")),
        "AAACCCAA_GAAACACT\nCAACCCAA_GAAACACT\nGAACCCAA_GAAACACT\n"
    );
    assert_eq!(
        read(&out.join("Solo.out/Gene/raw/matrix.mtx")),
        format!("{MTX_HEADER}3 3 5\n1 1 2\n2 1 2\n1 2 1\n3 2 1\n2 3 2\n")
    );
    let bstats = read(&out.join("Solo.out/Barcodes.stats"));
    assert!(bstats.contains("yesOneWLmatchWithMM              1\n"), "{bstats}");
}

#[test]
fn smartseq_counts_and_cell_read_stats_do_not_panic() {
    // S-02/S-19: SmartSeq used readFeatAll (never filled) and misparsed records with read index
    for (label, extra) in [
        ("smartseq", &[][..]),
        ("smartseq_stats", &["--soloCellReadStats", "Standard"][..]),
    ] {
        let mut a = vec![
            "--soloType",
            "SmartSeq",
            "--outSAMattrRGline",
            "ID:c1",
            "--soloUMIdedup",
            "Exact",
            "NoDedup",
            "--soloFeatures",
            "Gene",
            "--outSAMtype",
            "None",
        ];
        a.extend_from_slice(extra);
        // SmartSeq uses only the cDNA read: one file, one read group
        let fx = fixture();
        let out = fx.dir.join(label);
        let _ = std::fs::remove_dir_all(&out);
        std::fs::create_dir_all(&out).unwrap();
        let r2 = fx.dir.join("R2.fq").to_str().unwrap().to_string();
        let genome_dir = fx.dir.join("gen").to_str().unwrap().to_string();
        let prefix = format!("{}/", out.to_str().unwrap());
        let mut full = vec!["--genomeDir", &genome_dir, "--readFilesIn", &r2, "--outFileNamePrefix", &prefix];
        full.extend_from_slice(&a);
        let r = run_cli(&args(&full)).unwrap();
        assert_eq!(r.exit_code, 0, "{label}");
        // every distinct alignment start is a "UMI": G1 7 reads (incl. the non-whitelist CB read),
        // G2 4, G3 1 (antisense and intronic reads are not counted)
        let expected = format!("{MTX_HEADER}3 1 3\n1 1 7\n2 1 4\n3 1 1\n");
        assert_eq!(read(&out.join("Solo.out/Gene/raw/umiDedup-Exact.mtx")), expected, "{label}");
        assert_eq!(read(&out.join("Solo.out/Gene/raw/umiDedup-NoDedup.mtx")), expected, "{label}");
    }
}

/// Genome with G3's exon duplicated on chr2 as G4: G3 reads become multigene multimappers.
fn multimapper_genome() -> &'static str {
    static GENOME: OnceLock<String> = OnceLock::new();
    GENOME.get_or_init(|| {
        let fx = fixture();
        let dir = fx.dir.join("gen_mm");
        std::fs::create_dir_all(&dir).unwrap();
        let g = genome_sequence();
        // xorshift flank so the duplicate is embedded in unrelated sequence
        let mut state = 0x1234_5678_9ABC_DEF1_u64;
        let mut flank = || -> String {
            (0..200)
                .map(|_| {
                    state ^= state << 13;
                    state ^= state >> 7;
                    state ^= state << 17;
                    b"ACGT"[(state >> 62) as usize] as char
                })
                .collect()
        };
        let chr2 = format!(
            "{}{}{}",
            flank(),
            std::str::from_utf8(&g[2000..2500]).unwrap(),
            flank()
        );
        std::fs::write(
            fx.dir.join("g_mm.fa"),
            format!(">chr1\n{}\n>chr2\n{chr2}\n", std::str::from_utf8(&g).unwrap()),
        )
        .unwrap();
        let mut gtf = read(&fx.dir.join("g.gtf"));
        gtf.push_str("chr2\tt\texon\t201\t700\t.\t+\t.\tgene_id \"G4\"; transcript_id \"TG4\"; gene_name \"NG4\";\n");
        std::fs::write(fx.dir.join("g_mm.gtf"), gtf).unwrap();
        let d = |p: &str| fx.dir.join(p).to_str().unwrap().to_string();
        let r = run_cli(&args(&[
            "--runMode",
            "genomeGenerate",
            "--genomeDir",
            &d("gen_mm"),
            "--genomeFastaFiles",
            &d("g_mm.fa"),
            "--sjdbGTFfile",
            &d("g_mm.gtf"),
            "--sjdbOverhang",
            "49",
            "--genomeSAindexNbases",
            "5",
            "--outFileNamePrefix",
            &d("gen_mm_"),
        ]))
        .unwrap();
        assert_eq!(r.exit_code, 0);
        d("gen_mm")
    })
}

#[test]
fn multimapper_matrices_with_two_dedup_types() {
    // S-17: with several --soloUMIdedup types the multimapper blocks were misaligned
    // S-11: fractional UMIs per cell
    let genome = multimapper_genome();
    let fx = fixture();
    let out = fx.dir.join("multi");
    let _ = std::fs::remove_dir_all(&out);
    std::fs::create_dir_all(&out).unwrap();
    let d = |p: &str| fx.dir.join(p).to_str().unwrap().to_string();
    let prefix = format!("{}/", out.to_str().unwrap());
    let r = run_cli(&args(&[
        "--genomeDir",
        genome,
        "--readFilesIn",
        &d("R2.fq"),
        &d("R1.fq"),
        "--soloType",
        "CB_UMI_Simple",
        "--soloCBwhitelist",
        &d("wl.txt"),
        "--soloUMIlen",
        "12",
        "--outSAMtype",
        "None",
        "--soloMultiMappers",
        "Uniform",
        "EM",
        "--soloUMIdedup",
        "1MM_All",
        "Exact",
        "--outFileNamePrefix",
        &prefix,
    ]))
    .unwrap();
    assert_eq!(r.exit_code, 0);
    let raw = out.join("Solo.out/Gene/raw");
    let real = "%%MatrixMarket matrix coordinate real general\n%\n";
    for mult in ["Uniform", "EM"] {
        assert_eq!(
            read(&raw.join(format!("UniqueAndMult-{mult}_umiDedup-1MM_All.mtx"))),
            format!("{real}4 3 6\n1 1 2\n2 1 2\n1 2 1\n3 2 0.5\n4 2 0.5\n2 3 2\n"),
            "{mult}"
        );
        // Exact: U1 and U1-with-mismatch stay separate UMIs
        assert_eq!(
            read(&raw.join(format!("UniqueAndMult-{mult}_umiDedup-Exact.mtx"))),
            format!("{real}4 3 6\n1 1 3\n2 1 2\n1 2 1\n3 2 0.5\n4 2 0.5\n2 3 2\n"),
            "{mult}"
        );
    }
    assert_eq!(
        read(&raw.join("umiDedup-Exact.mtx")),
        format!("{MTX_HEADER}4 3 4\n1 1 3\n2 1 2\n1 2 1\n2 3 2\n")
    );
}

#[test]
fn malformed_cell_filter_number_is_fatal() {
    // S27: "TopCells abc" used to become 0 silently
    let err = run_solo("badfilter", &["--soloCellFilter", "TopCells", "abc"]).unwrap_err();
    assert!(err.contains("invalid numerical parameter \"abc\""), "{err}");
}
