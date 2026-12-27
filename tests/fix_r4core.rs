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
