//! Regression tests for the "core" fix stream (read-align core, genome, sjdb,
//! stats). Parity tests compare against the upstream STAR binary when present.

use star_rs::cli::run_cli;
use star_rs::std_random::Mt19937;
use std::path::{Path, PathBuf};
use std::process::Command;

fn temp_dir(label: &str) -> PathBuf {
    let unique = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap()
        .as_nanos();
    let d = std::env::temp_dir().join(format!("star_rs_fixcore_{label}_{}_{unique}", std::process::id()));
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn original_star() -> Option<PathBuf> {
    let p = if let Ok(p) = std::env::var("STAR_RS_ORIGINAL_STAR") {
        PathBuf::from(p)
    } else {
        let rel = if cfg!(target_os = "macos") {
            "STAR/bin/MacOSX_x86_64/STAR"
        } else {
            "STAR/bin/Linux_x86_64_static/STAR"
        };
        PathBuf::from(env!("CARGO_MANIFEST_DIR")).join(rel)
    };
    if p.exists() {
        Some(p)
    } else {
        eprintln!("skipping parity part: original STAR absent");
        None
    }
}

fn run_star(bin: &Path, args: &[String]) {
    let cwd = temp_dir("cwd");
    let out = Command::new(bin).args(args).current_dir(&cwd).output().unwrap();
    assert!(out.status.success(), "STAR failed: {}", String::from_utf8_lossy(&out.stdout));
}

fn s(v: &[&str]) -> Vec<String> {
    v.iter().map(|x| x.to_string()).collect()
}

fn rust(args: &[String]) -> Result<star_rs::StarMainResult, String> {
    let mut a = vec!["STAR".to_string()];
    a.extend_from_slice(args);
    run_cli(&a)
}

fn records(path: &Path) -> Vec<String> {
    std::fs::read_to_string(path)
        .unwrap()
        .lines()
        .filter(|l| !l.starts_with('@'))
        .map(String::from)
        .collect()
}

struct Lcg(u64);
impl Lcg {
    fn seq(&mut self, n: usize) -> String {
        (0..n)
            .map(|_| {
                self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                b"ACGT"[(self.0 >> 62) as usize] as char
            })
            .collect()
    }
}

fn revcomp(x: &str) -> String {
    x.chars()
        .rev()
        .map(|c| match c {
            'A' => 'T',
            'C' => 'G',
            'G' => 'C',
            _ => 'A',
        })
        .collect()
}

fn generate(dir: &Path, fasta: &Path, extra: &[&str]) -> Vec<String> {
    let mut a = s(&[
        "--runMode",
        "genomeGenerate",
        "--genomeDir",
        dir.to_str().unwrap(),
        "--genomeFastaFiles",
        fasta.to_str().unwrap(),
        "--genomeSAindexNbases",
        "4",
        "--outFileNamePrefix",
    ]);
    a.push(format!("{}/", dir.display()));
    a.extend(s(extra));
    a
}

// F1: std::mt19937 + libstdc++ uniform_real_distribution.
#[test]
fn mt19937_matches_standard_and_generate_canonical() {
    let mut g = Mt19937::default();
    let mut v = 0;
    for _ in 0..10000 {
        v = g.next_u32();
    }
    assert_eq!(v, 4_123_659_995);
    let mut g = Mt19937::default();
    let u = g.uniform_real_0_1();
    let expect = (3_499_211_612f64 + 581_869_302f64 * 4_294_967_296.0) / 18_446_744_073_709_551_616.0;
    assert_eq!(u, expect);
}

/// Genome with a 40 bp palindrome at three loci, fully overlapping mates.
fn palindrome_case(dir: &Path) -> (PathBuf, PathBuf, PathBuf) {
    let mut r = Lcg(11);
    let h = r.seq(20);
    let seg = format!("{h}{}", revcomp(&h));
    let g = format!("{}{seg}{}{seg}{}{seg}{}", r.seq(300), r.seq(120), r.seq(130), r.seq(300));
    let fa = dir.join("g.fa");
    std::fs::write(&fa, format!(">chr1\n{g}\n")).unwrap();
    let q = |x: &str| "F".repeat(x.len());
    let m1 = [seg.clone(), seg[..35].to_string(), seg[2..].to_string()];
    let rc = revcomp(&seg);
    let m2 = [rc.clone(), rc[..35].to_string(), rc[..30].to_string()];
    let r1 = dir.join("r1.fq");
    let r2 = dir.join("r2.fq");
    std::fs::write(&r1, m1.iter().enumerate().map(|(i, x)| format!("@p{i}\n{x}\n+\n{}\n", q(x))).collect::<String>()).unwrap();
    std::fs::write(&r2, m2.iter().enumerate().map(|(i, x)| format!("@p{i}\n{x}\n+\n{}\n", q(x))).collect::<String>()).unwrap();
    (fa, r1, r2)
}

fn map_both(bin: Option<&Path>, gdir: &Path, r1: &Path, r2: &Path, out: &Path, extra: &[&str]) -> Vec<String> {
    let mut a = s(&["--genomeDir", gdir.to_str().unwrap(), "--readFilesIn", r1.to_str().unwrap(), r2.to_str().unwrap(), "--outSAMtype", "SAM"]);
    a.extend(s(extra));
    let mut ar = a.clone();
    ar.push("--outFileNamePrefix".into());
    ar.push(format!("{}/rs/", out.display()));
    let res = rust(&ar).unwrap();
    assert_eq!(res.exit_code, 0);
    let rs = records(&out.join("rs/Aligned.out.sam"));
    if let Some(bin) = bin {
        a.push("--outFileNamePrefix".into());
        a.push(format!("{}/cpp/", out.display()));
        run_star(bin, &a);
        assert_eq!(records(&out.join("cpp/Aligned.out.sam")), rs, "SAM differs from STAR for {extra:?}");
    }
    rs
}

// F1 (random order, RNG stream across reads), F6 (no invented pairings),
// F3/F4 + aux ReadAlign init (peOverlap used to panic).
#[test]
fn paired_multimappers_random_order_and_pe_overlap_match_star() {
    let dir = temp_dir("pal");
    let (fa, r1, r2) = palindrome_case(&dir);
    let gdir = dir.join("gen");
    std::fs::create_dir_all(&gdir).unwrap();
    let bin = original_star();
    match &bin {
        Some(b) => run_star(b, &generate(&gdir, &fa, &[])),
        None => assert_eq!(rust(&generate(&gdir, &fa, &[])).unwrap().exit_code, 0),
    }
    let base = ["--outFilterMultimapNmax", "100"];
    let plain = map_both(bin.as_deref(), &gdir, &r1, &r2, &dir.join("a"), &base);
    assert_eq!(plain.iter().filter(|l| l.starts_with("p0\t")).count(), 24);
    map_both(bin.as_deref(), &gdir, &r1, &r2, &dir.join("b"), &[&base[..], &["--outMultimapperOrder", "Random", "--outSAMmultNmax", "5", "--runRNGseed", "3"]].concat());
    map_both(bin.as_deref(), &gdir, &r1, &r2, &dir.join("c"), &[&base[..], &["--outMultimapperOrder", "Random", "--outSAMprimaryFlag", "AllBestScore"]].concat());
    map_both(bin.as_deref(), &gdir, &r1, &r2, &dir.join("d"), &[&base[..], &["--peOverlapNbasesMin", "10"]].concat());
    let _ = std::fs::remove_dir_all(dir);
}

// G2: winBinNbits = floor(log2(max/4)+0.5): 1000000 -> 18 (was 17).
#[test]
fn win_bin_nbits_rounds_to_nearest() {
    let dir = temp_dir("winbin");
    let (fa, r1, r2) = palindrome_case(&dir);
    let gdir = dir.join("gen");
    std::fs::create_dir_all(&gdir).unwrap();
    assert_eq!(rust(&generate(&gdir, &fa, &[])).unwrap().exit_code, 0);
    let mut a = s(&["--genomeDir", gdir.to_str().unwrap(), "--readFilesIn", r1.to_str().unwrap(), r2.to_str().unwrap(), "--outSAMtype", "None", "--alignIntronMax", "1000000", "--alignMatesGapMax", "1000000", "--outFileNamePrefix"]);
    a.push(format!("{}/", dir.display()));
    let res = rust(&a).unwrap();
    assert_eq!(res.parameters.win_bin_nbits, 18);
    assert_eq!(res.parameters.win_flank_nbins, 4);
    let _ = std::fs::remove_dir_all(dir);
}

// G3: junction flanks running off the genome start (generate) and the genome
// end (on-the-fly insertion) used to panic.
#[test]
fn sjdb_flanks_near_genome_ends_do_not_panic_and_match_star() {
    let dir = temp_dir("sjdb");
    let mut r = Lcg(3);
    let mut c1: Vec<u8> = r.seq(3000).into_bytes();
    c1[50..52].copy_from_slice(b"GT");
    c1[198..200].copy_from_slice(b"AG");
    let c1 = String::from_utf8(c1).unwrap();
    let c2 = r.seq(3070);
    let fa = dir.join("g.fa");
    std::fs::write(&fa, format!(">chr1\n{c1}\n>chr2\n{c2}\n")).unwrap();
    let gtf = dir.join("a.gtf");
    std::fs::write(&gtf, "chr1\tt\texon\t1\t50\t.\t+\t.\tgene_id \"g1\"; transcript_id \"t1\";\nchr1\tt\texon\t201\t400\t.\t+\t.\tgene_id \"g1\"; transcript_id \"t1\";\nchr2\tt\texon\t2800\t2900\t.\t+\t.\tgene_id \"g2\"; transcript_id \"t2\";\nchr2\tt\texon\t3000\t3070\t.\t+\t.\tgene_id \"g2\"; transcript_id \"t2\";\nchr2\tt\texon\t0\t10\t.\t+\t.\tgene_id \"g3\"; transcript_id \"t3\";\n").unwrap();
    let rd = format!("{}{}", &c1[10..50], &c1[200..240]);
    let rd2 = format!("{}{}", &c2[2860..2900], &c2[2999..3039]);
    let reads = dir.join("r.fq");
    std::fs::write(&reads, format!("@a\n{rd}\n+\n{}\n@b\n{rd2}\n+\n{}\n", "I".repeat(80), "I".repeat(80))).unwrap();

    let g_rs = dir.join("grs");
    std::fs::create_dir_all(&g_rs).unwrap();
    let extra = ["--sjdbGTFfile", gtf.to_str().unwrap(), "--sjdbOverhang", "100", "--genomeChrBinNbits", "8"];
    assert_eq!(rust(&generate(&g_rs, &fa, &extra)).unwrap().exit_code, 0);
    if let Some(bin) = original_star() {
        let g_c = dir.join("gc");
        std::fs::create_dir_all(&g_c).unwrap();
        // Upstream would keep the start-0 exon; drop it for the comparison.
        let gtf_ok = dir.join("ok.gtf");
        let txt = std::fs::read_to_string(&gtf).unwrap();
        std::fs::write(&gtf_ok, txt.lines().filter(|l| !l.contains("g3")).map(|l| format!("{l}\n")).collect::<String>()).unwrap();
        let extra_ok = ["--sjdbGTFfile", gtf_ok.to_str().unwrap(), "--sjdbOverhang", "100", "--genomeChrBinNbits", "8"];
        run_star(&bin, &generate(&g_c, &fa, &extra_ok));
        for f in ["Genome", "SA", "SAindex", "sjdbInfo.txt", "sjdbList.out.tab"] {
            assert_eq!(std::fs::read(g_c.join(f)).unwrap(), std::fs::read(g_rs.join(f)).unwrap(), "{f}");
        }
    }

    // on-the-fly insertion near the end of the last chromosome
    let g0 = dir.join("g0");
    std::fs::create_dir_all(&g0).unwrap();
    assert_eq!(rust(&generate(&g0, &fa, &["--genomeChrBinNbits", "8"])).unwrap().exit_code, 0);
    let mut a = s(&["--genomeDir", g0.to_str().unwrap(), "--readFilesIn", reads.to_str().unwrap(), "--sjdbGTFfile", gtf.to_str().unwrap(), "--sjdbOverhang", "100", "--outFileNamePrefix"]);
    a.push(format!("{}/m/", dir.display()));
    let res = rust(&a).unwrap();
    assert_eq!(res.exit_code, 0);
    let recs = records(&dir.join("m/Aligned.out.sam"));
    assert!(recs.iter().any(|l| l.contains("40M99N40M")), "{recs:?}");
    let _ = std::fs::remove_dir_all(dir);
}

// G6: --genomeSuffixLengthMax is honored.
#[test]
fn genome_suffix_length_max_matches_star() {
    let Some(bin) = original_star() else { return };
    let dir = temp_dir("suflen");
    let mut r = Lcg(5);
    let rep = r.seq(100);
    let fa = dir.join("g.fa");
    std::fs::write(&fa, format!(">a\n{}{rep}{}{rep}{}\n", r.seq(300), r.seq(200), r.seq(300))).unwrap();
    let (gc, gr) = (dir.join("c"), dir.join("r"));
    std::fs::create_dir_all(&gc).unwrap();
    std::fs::create_dir_all(&gr).unwrap();
    run_star(&bin, &generate(&gc, &fa, &["--genomeSuffixLengthMax", "16"]));
    assert_eq!(rust(&generate(&gr, &fa, &["--genomeSuffixLengthMax", "16"])).unwrap().exit_code, 0);
    assert_eq!(std::fs::read(gc.join("SA")).unwrap(), std::fs::read(gr.join("SA")).unwrap());
    let _ = std::fs::remove_dir_all(dir);
}

// G7: an all-N genome is refused instead of producing an unusable index.
#[test]
fn all_n_genome_is_refused() {
    let dir = temp_dir("alln");
    let fa = dir.join("g.fa");
    std::fs::write(&fa, ">a\nNNNNNNNNNN\n").unwrap();
    let err = rust(&generate(&dir, &fa, &[])).err().unwrap();
    assert!(err.contains("suffix array would be empty"), "{err}");
    let _ = std::fs::remove_dir_all(dir);
}

// G4, G13: unsupported modes fail fast with a clear message.
#[test]
fn unsupported_genome_modes_fail_fast() {
    let dir = temp_dir("unsup");
    let (fa, r1, _) = palindrome_case(&dir);
    let gdir = dir.join("gen");
    std::fs::create_dir_all(&gdir).unwrap();
    assert_eq!(rust(&generate(&gdir, &fa, &[])).unwrap().exit_code, 0);
    let base = s(&["--genomeDir", gdir.to_str().unwrap(), "--readFilesIn", r1.to_str().unwrap(), "--outFileNamePrefix", &format!("{}/", dir.display())]);
    // Remove: nothing is ever in shared memory, so upstream's own
    // "Did not find the genome in memory" error (exit 105) applies.
    let err = rust(&[base.clone(), s(&["--genomeLoad", "Remove"])].concat()).err().unwrap();
    assert!(err.contains("Did not find the genome in memory"), "{err}");
    let err = rust(&[base.clone(), s(&["--genomeFastaFiles", fa.to_str().unwrap()])].concat()).err().unwrap();
    assert!(err.contains("not supported in star-rs"), "{err}");
    let _ = std::fs::remove_dir_all(dir);
}

// F5: Stats counters are 64-bit.
#[test]
fn stats_counters_do_not_overflow_u32() {
    let mut a = star_rs::Stats::default();
    let b = star_rs::Stats { read_bases: 3_000_000_000, mapped_bases: 3_000_000_000, read_n: 1, ..Default::default() };
    star_rs::stats_l21_stats_addstats(&mut a, &b);
    star_rs::stats_l21_stats_addstats(&mut a, &b);
    assert_eq!(a.read_bases, 6_000_000_000);
    assert_eq!(a.mapped_bases, 6_000_000_000);
}

// G11/G15: non-UTF-8 FASTA headers accepted; a tab inside a sequence line no
// longer shifts the bases.
#[test]
fn fasta_bytes_and_controls() {
    let dir = temp_dir("fasta");
    let fa = dir.join("g.fa");
    let mut seq = Lcg(9).seq(200);
    seq.insert(100, '\t');
    let mut bytes = b">chr1 caf\xe9\n".to_vec();
    bytes.extend_from_slice(seq.as_bytes());
    bytes.push(b'\n');
    std::fs::write(&fa, bytes).unwrap();
    assert_eq!(rust(&generate(&dir, &fa, &[])).unwrap().exit_code, 0);
    let g = std::fs::read(dir.join("Genome")).unwrap();
    let expect: Vec<u8> = seq
        .bytes()
        .filter(|&b| b != b'\t')
        .map(|b| match b {
            b'A' => 0,
            b'C' => 1,
            b'G' => 2,
            _ => 3,
        })
        .collect();
    assert_eq!(&g[..200], &expect[..]);
    assert_eq!(std::fs::read_to_string(dir.join("chrName.txt")).unwrap(), "chr1\n");
    let _ = std::fs::remove_dir_all(dir);
}

// G14: --sjdbOverhang "set by the user" is the parameter's inputLevel.
#[test]
fn sjdb_overhang_user_detection_uses_input_level() {
    let dir = temp_dir("g14");
    let mut r = Lcg(21);
    let g = r.seq(2000);
    let fa = dir.join("g.fa");
    std::fs::write(&fa, format!(">chr1\n{g}\n")).unwrap();
    let gtf = dir.join("a.gtf");
    std::fs::write(&gtf, "chr1\tt\texon\t101\t300\t.\t+\t.\tgene_id \"g\"; transcript_id \"t\";\nchr1\tt\texon\t501\t800\t.\t+\t.\tgene_id \"g\"; transcript_id \"t\";\n").unwrap();
    let reads = dir.join("r.fq");
    std::fs::write(&reads, format!("@a\n{}\n+\n{}\n", &g[200..260], "I".repeat(60))).unwrap();
    let gdir = dir.join("gen");
    std::fs::create_dir_all(&gdir).unwrap();
    assert_eq!(rust(&generate(&gdir, &fa, &["--sjdbGTFfile", gtf.to_str().unwrap(), "--sjdbOverhang", "75"])).unwrap().exit_code, 0);
    let base = s(&["--genomeDir", gdir.to_str().unwrap(), "--readFilesIn", reads.to_str().unwrap(), "--outSAMtype", "None", "--outFileNamePrefix", &format!("{}/", dir.display())]);
    // explicit value equal to the default (100) must be checked against 75
    let err = rust(&[base.clone(), s(&["--sjdbOverhang", "100"])].concat()).err().unwrap();
    assert!(err.contains("is not equal to the value at the genome generation step =75"), "{err}");
    let res = rust(&base).unwrap();
    assert_eq!(res.parameters.p_ge.sjdb_overhang, 75);
    // generate without annotations: an explicit --sjdbOverhang is refused
    let g0 = dir.join("g0");
    std::fs::create_dir_all(&g0).unwrap();
    let err = rust(&generate(&g0, &fa, &["--sjdbOverhang", "75"])).err().unwrap();
    assert!(err.contains("do not specify >0 --sjdbOverhang"), "{err}");
    let _ = std::fs::remove_dir_all(dir);
}

// Round 2 a1-1: --alignEndsProtrude makes the extension length "negative"
// (an unsigned wrap). C++ casts it to int and extends nothing; star-rs used to
// overflow (debug panic) or over-extend (release).
#[test]
fn extend_align_negative_length_extends_nothing() {
    use star_rs::extend_align::extendalign_l6_extendalign;
    let read = [0u8, 1, 2, 3, 0, 1, 2, 3];
    let genome = [0u8, 1, 2, 3, 0, 1, 2, 3];
    let neg_len = (-5i64) as u64;
    let mut tr = star_rs::transcript::Transcript::default();
    let extended =
        extendalign_l6_extendalign(&read, &genome, 0, 0, 1, 1, neg_len, 10, 0, 10, 0.3, false, &mut tr);
    assert!(!extended);
    assert_eq!(tr.max_score, 0);
    let mut e2e = star_rs::transcript::Transcript::default();
    let _ = extendalign_l6_extendalign(&read, &genome, 0, 0, 1, 1, neg_len, 10, 0, 10, 0.3, true, &mut e2e);
    assert_eq!(e2e.extend_l, 0);
}
