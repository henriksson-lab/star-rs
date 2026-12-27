//! Round-3 "solo" fix stream: --soloCBtype String barcodes without thread
//! ordering waits (renumbered to first-seen input order after mapping), one
//! copy of the CB whitelist, _STARtmp/SJ.start_gap.tsv, streamed statsOutput.
#![allow(dead_code)]

use star_rs::cli::run_cli;
use std::collections::BTreeMap;
use std::io::Read;
use std::path::{Path, PathBuf};

fn temp_dir(label: &str) -> PathBuf {
    let unique = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap()
        .as_nanos();
    let d = std::env::temp_dir().join(format!(
        "star_rs_fix_r3solo_{label}_{}_{}",
        std::process::id(),
        unique
    ));
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn s(p: &Path) -> String {
    p.to_string_lossy().to_string()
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

struct TestData {
    dir: PathBuf,
    genome: PathBuf,
    se: PathBuf,
    r1: PathBuf,
    r2: PathBuf,
    bc: PathBuf,
    wl: PathBuf,
    sam: PathBuf,
}

/// Two chromosomes with spliced annotated genes, a 3-copy repeat
/// (multimappers), and reads: spliced, genomic, repeat, random (unmapped),
/// chimeric (chr1 + chr2).
fn test_data(label: &str, n_reads: usize) -> TestData {
    let dir = temp_dir(label);
    let mut rng = Rng(0x9e37_79b9_7f4a_7c15);
    let len = 30_000usize;
    let mut chrs: Vec<Vec<u8>> = (0..2).map(|_| rng.seq(len).into_bytes()).collect();
    let rep = rng.seq(300).into_bytes();
    for (c, pos) in [(0usize, 9_000usize), (0, 21_000), (1, 15_000)] {
        chrs[c][pos..pos + 300].copy_from_slice(&rep);
    }
    let mut gtf = String::new();
    let mut transcripts: Vec<(usize, Vec<(usize, usize)>)> = Vec::new();
    let mut gi = 0;
    for (c, chr) in chrs.iter_mut().enumerate() {
        let mut start = 1_500;
        while start + 6_000 < len {
            gi += 1;
            let mut exons = Vec::new();
            let mut s0 = start;
            for _ in 0..3 {
                let e = s0 + 150 + rng.below(200);
                exons.push((s0, e));
                s0 = e + 300 + rng.below(700);
            }
            for w in exons.windows(2) {
                let (_, b) = w[0];
                let (a2, _) = w[1];
                chr[b + 1..b + 3].copy_from_slice(b"GT");
                chr[a2 - 3..a2 - 1].copy_from_slice(b"AG");
            }
            let strand = if gi % 2 == 1 { '+' } else { '-' };
            for (a, b) in &exons {
                gtf.push_str(&format!(
                    "chr{}\tt\texon\t{}\t{}\t.\t{}\t.\tgene_id \"G{}\"; transcript_id \"T{}\";\n",
                    c + 1,
                    a + 1,
                    b + 1,
                    strand,
                    gi,
                    gi
                ));
            }
            transcripts.push((c, exons));
            start += 5_000;
        }
    }
    let mut fa = String::new();
    for (c, chr) in chrs.iter().enumerate() {
        fa.push_str(&format!(">chr{}\n{}\n", c + 1, String::from_utf8_lossy(chr)));
    }
    std::fs::write(dir.join("g.fa"), fa).unwrap();
    std::fs::write(dir.join("a.gtf"), gtf).unwrap();
    let genome = dir.join("genome");
    std::fs::create_dir_all(&genome).unwrap();
    run_cli(&[
        "STAR".to_string(),
        "--runMode".to_string(),
        "genomeGenerate".to_string(),
        "--genomeSAindexNbases".to_string(),
        "6".to_string(),
        "--genomeDir".to_string(),
        s(&genome),
        "--genomeFastaFiles".to_string(),
        s(&dir.join("g.fa")),
        "--sjdbGTFfile".to_string(),
        s(&dir.join("a.gtf")),
        "--sjdbOverhang".to_string(),
        "59".to_string(),
        "--outFileNamePrefix".to_string(),
        format!("{}/", s(&genome)),
    ])
    .unwrap();

    let chr_str: Vec<String> = chrs
        .iter()
        .map(|c| String::from_utf8_lossy(c).to_string())
        .collect();
    let wl: Vec<String> = (0..30).map(|_| rng.seq(16)).collect();
    let (mut se, mut r1, mut r2, mut bc) = (String::new(), String::new(), String::new(), String::new());
    let mut sam = String::from("@HD\tVN:1.4\n");
    let q60 = "I".repeat(60);
    for i in 0..n_reads {
        let kind = rng.below(10);
        let mut frag = match kind {
            0..=3 => {
                let (c, exons) = &transcripts[rng.below(transcripts.len())];
                let t: String = exons.iter().map(|(a, b)| &chr_str[*c][*a..=*b]).collect();
                let p = rng.below(t.len() - 200);
                t[p..p + 200].to_string()
            }
            4..=6 => {
                let c = rng.below(2);
                let p = rng.below(len - 200);
                chr_str[c][p..p + 200].to_string()
            }
            7 => {
                let p = rng.below(100);
                String::from_utf8_lossy(&rep[p..p + 200]).to_string()
            }
            8 => rng.seq(200),
            _ => {
                let p1 = rng.below(len - 100);
                let p2 = rng.below(len - 100);
                format!("{}{}", &chr_str[0][p1..p1 + 100], rc(&chr_str[1][p2..p2 + 100]))
            }
        };
        if rng.below(2) == 1 {
            frag = rc(&frag);
        }
        let mutate = |x: &str, rng: &mut Rng| -> String {
            let mut b = x.as_bytes().to_vec();
            for _ in 0..rng.below(3) {
                let k = rng.below(b.len());
                b[k] = b"ACGT"[rng.below(4)];
            }
            String::from_utf8(b).unwrap()
        };
        let m1 = mutate(&frag[..60], &mut rng);
        let m2 = mutate(&rc(&frag[frag.len() - 60..]), &mut rng);
        se.push_str(&format!("@r{i}\n{m1}\n+\n{q60}\n"));
        r1.push_str(&format!("@p{i}\n{m1}\n+\n{q60}\n"));
        r2.push_str(&format!("@p{i}\n{m2}\n+\n{q60}\n"));
        let cb = if rng.below(10) < 5 {
            wl[rng.below(20)].clone()
        } else {
            rng.seq(16)
        };
        let umi = rng.seq(10);
        bc.push_str(&format!("@r{i}\n{cb}{umi}\n+\n{}\n", "I".repeat(26)));
        sam.push_str(&format!(
            "r{i}\t4\t*\t0\t0\t*\t*\t0\t0\t{m1}\t{q60}\tCR:Z:{cb}\tUR:Z:{umi}\n"
        ));
    }
    let data = TestData {
        se: dir.join("se.fq"),
        r1: dir.join("r1.fq"),
        r2: dir.join("r2.fq"),
        bc: dir.join("bc.fq"),
        wl: dir.join("wl.txt"),
        sam: dir.join("cb.sam"),
        genome,
        dir,
    };
    std::fs::write(&data.se, se).unwrap();
    std::fs::write(&data.r1, r1).unwrap();
    std::fs::write(&data.r2, r2).unwrap();
    std::fs::write(&data.bc, bc).unwrap();
    std::fs::write(&data.wl, wl.join("\n") + "\n").unwrap();
    std::fs::write(&data.sam, sam).unwrap();
    data
}

/// Small input buffers: about 50 reads per chunk, so every run has many chunks.
const SE_IO: [&str; 3] = ["--limitIObufferSize", "111302", "1000000"];
const PE_IO: [&str; 3] = ["--limitIObufferSize", "222604", "1000000"];

fn align(data: &TestData, out: &str, n: usize, reads: &[&Path], extra: &[&str]) -> PathBuf {
    let prefix = data.dir.join(out);
    std::fs::create_dir_all(&prefix).unwrap();
    let mut args = vec![
        "STAR".to_string(),
        "--genomeDir".to_string(),
        s(&data.genome),
        "--outFileNamePrefix".to_string(),
        format!("{}/", s(&prefix)),
        "--runThreadN".to_string(),
        n.to_string(),
        "--readFilesIn".to_string(),
    ];
    args.extend(reads.iter().map(|r| s(r)));
    args.extend(extra.iter().map(|x| x.to_string()));
    let res = run_cli(&args).unwrap_or_else(|e| panic!("run {out} failed: {e}"));
    assert_eq!(res.exit_code, 0, "{out}");
    prefix
}

fn read(path: &Path) -> Vec<u8> {
    std::fs::read(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()))
}

fn sam_body(path: &Path) -> String {
    String::from_utf8(read(path))
        .unwrap()
        .lines()
        .filter(|l| !l.starts_with("@PG") && !l.starts_with("@CO"))
        .map(|l| format!("{l}\n"))
        .collect()
}

/// Decompressed BAM records (header skipped: it holds the command line).
fn bam_body(path: &Path) -> Vec<u8> {
    let compressed = read(path);
    let mut raw = Vec::new();
    flate2::read::MultiGzDecoder::new(&compressed[..])
        .read_to_end(&mut raw)
        .unwrap();
    let rd = |o: usize| u32::from_le_bytes(raw[o..o + 4].try_into().unwrap()) as usize;
    let mut o = 8 + rd(4);
    let n_ref = rd(o);
    o += 4;
    for _ in 0..n_ref {
        o += 4 + rd(o) + 4;
    }
    raw[o..].to_vec()
}

/// Counting lines of Log.final.out (no times / speed).
fn final_counts(path: &Path) -> String {
    String::from_utf8(read(path))
        .unwrap()
        .lines()
        .filter(|l| l.contains('|') && !l.contains("Started") && !l.contains("Finished") && !l.contains("speed"))
        .map(|l| format!("{l}\n"))
        .collect()
}

fn sorted_lines(text: &str) -> Vec<String> {
    let mut v: Vec<String> = text.lines().map(str::to_string).collect();
    v.sort();
    v
}

/// FASTQ records as a sorted multiset.
fn fastq_records(path: &Path) -> Vec<String> {
    let text = String::from_utf8(read(path)).unwrap();
    let lines: Vec<&str> = text.lines().collect();
    let mut recs: Vec<String> = lines.chunks(4).map(|c| c.join("\n")).collect();
    recs.sort();
    recs
}

/// All files below `dir` (relative path -> contents).
fn tree(dir: &Path) -> BTreeMap<String, Vec<u8>> {
    let mut out = BTreeMap::new();
    let mut stack = vec![dir.to_path_buf()];
    while let Some(d) = stack.pop() {
        for e in std::fs::read_dir(&d).unwrap() {
            let p = e.unwrap().path();
            if p.is_dir() {
                stack.push(p);
            } else {
                out.insert(p.strip_prefix(dir).unwrap().to_string_lossy().to_string(), read(&p));
            }
        }
    }
    out
}


/// Solo arguments for SAM input with CR/UR tags and --soloCBtype String.
fn string_args(extra: &[&'static str]) -> Vec<&'static str> {
    let mut v = SE_IO.to_vec();
    v.extend([
        "--readFilesType",
        "SAM",
        "SE",
        "--soloType",
        "CB_UMI_Simple",
        "--soloCBtype",
        "String",
        "--soloCBwhitelist",
        "None",
        "--soloInputSAMattrBarcodeSeq",
        "CR",
        "UR",
        "--soloInputSAMattrBarcodeQual",
        "-",
        "--soloUMIlen",
        "10",
    ]);
    v.extend(extra);
    v
}

#[test]
fn cb_string_indices_are_first_seen_order_for_any_thread_count() {
    let data = test_data("strorder", 1500);
    let extra = string_args(&[
        "--soloFeatures",
        "Gene",
        "SJ",
        "--soloCellFilter",
        "None",
        "--outSAMtype",
        "BAM",
        "SortedByCoordinate",
        "--outSAMattributes",
        "NH",
        "HI",
        "CB",
        "UB",
    ]);
    let o1 = align(&data, "o1", 1, &[&data.sam], &extra);
    let t1 = tree(&o1.join("Solo.out"));
    let bam1 = bam_body(&o1.join("Aligned.sortedByCoord.out.bam"));
    for n in [2, 3, 4] {
        let on = align(&data, &format!("o{n}"), n, &[&data.sam], &extra);
        assert_eq!(tree(&on.join("Solo.out")), t1, "N={n}");
        assert_eq!(bam_body(&on.join("Aligned.sortedByCoord.out.bam")), bam1, "N={n}");
    }
    // raw barcodes.tsv lists the counted CB strings in the order they first occur in the input
    let sam = String::from_utf8(read(&data.sam)).unwrap();
    let mut first_seen: Vec<String> = Vec::new();
    let mut seen = std::collections::HashSet::new();
    for line in sam.lines().filter(|l| !l.starts_with('@')) {
        let cr = line.split('\t').find_map(|f| f.strip_prefix("CR:Z:")).unwrap();
        if seen.insert(cr.to_string()) {
            first_seen.push(cr.to_string());
        }
    }
    let barcodes = String::from_utf8(t1["Gene/raw/barcodes.tsv"].clone()).unwrap();
    let rank: std::collections::HashMap<&str, usize> =
        first_seen.iter().enumerate().map(|(i, s)| (s.as_str(), i)).collect();
    let ranks: Vec<usize> = barcodes.lines().map(|b| rank[b]).collect();
    assert!(ranks.len() > 50, "{} barcodes", ranks.len());
    assert!(ranks.windows(2).all(|w| w[0] < w[1]), "barcodes.tsv not in first-seen order");
    std::fs::remove_dir_all(&data.dir).unwrap();
}

#[test]
fn cb_string_with_bysjout_matches_one_thread() {
    // a4-2: BySJout stage-2 reads come after all stage-1 reads in the first-seen order,
    // also with several threads
    let data = test_data("strbysj", 1500);
    let extra = string_args(&[
        "--soloFeatures",
        "SJ",
        "Gene",
        "--outSAMtype",
        "None",
        "--outFilterType",
        "BySJout",
    ]);
    let o1 = align(&data, "o1", 1, &[&data.sam], &extra);
    let t1 = tree(&o1.join("Solo.out"));
    assert!(t1.keys().any(|k| k.ends_with("barcodes.tsv")));
    for n in [3, 4] {
        let on = align(&data, &format!("o{n}"), n, &[&data.sam], &extra);
        assert_eq!(tree(&on.join("Solo.out")), t1, "N={n}");
    }
    std::fs::remove_dir_all(&data.dir).unwrap();
}

#[test]
fn provisional_cb_string_indices_are_renumbered_by_first_position() {
    use star_rs::parameters_solo::{
        parameterssolo_sync_shared_state, solo_cb_string_position, ParametersSolo,
    };
    let mut p_solo = ParametersSolo {
        cb_type_type: 2,
        ..Default::default()
    };
    let sh = p_solo.shared.clone();
    // a later chunk's thread gets there first
    assert_eq!(sh.cb_string_index("X", solo_cb_string_position(0, 100)).unwrap(), 0);
    assert_eq!(sh.cb_string_index("Y", solo_cb_string_position(0, 7)).unwrap(), 1);
    // an earlier read with X lowers its first position
    assert_eq!(sh.cb_string_index("X", solo_cb_string_position(0, 3)).unwrap(), 0);
    // BySJout stage 2 comes after every stage-1 read
    assert_eq!(sh.cb_string_index("Z", solo_cb_string_position(2, 1)).unwrap(), 2);
    assert_eq!(sh.cb_string_index("W", solo_cb_string_position(1, 500)).unwrap(), 3);
    parameterssolo_sync_shared_state(&mut p_solo);
    let order: Vec<(&str, u32)> =
        p_solo.cb_type_str_map.iter().map(|(k, v)| (k.as_str(), *v)).collect();
    assert_eq!(order, vec![("W", 2), ("X", 0), ("Y", 1), ("Z", 3)]);
    assert_eq!(p_solo.cb_type_str_perm, vec![0, 1, 3, 2]);
    assert_eq!(p_solo.cb_type_final_index(2).unwrap(), 3);
    assert!(p_solo.cb_type_final_index(9).is_err());
}

#[test]
fn whitelist_is_back_in_parameters_and_tmp_sj_start_gap_is_kept() {
    let data = test_data("wl", 600);
    let wl = s(&data.wl);
    let mut extra = PE_IO.to_vec();
    extra.extend([
        "--soloType",
        "CB_UMI_Simple",
        "--soloCBwhitelist",
        wl.as_str(),
        "--soloUMIlen",
        "10",
        "--soloFeatures",
        "Gene",
        "SJ",
        "--soloCellReadStats",
        "Standard",
        "--outSAMtype",
        "None",
        "--outTmpKeep",
        "All",
    ]);
    let prefix = data.dir.join("w1");
    std::fs::create_dir_all(&prefix).unwrap();
    let mut args = vec![
        "STAR".to_string(),
        "--genomeDir".to_string(),
        s(&data.genome),
        "--outFileNamePrefix".to_string(),
        format!("{}/", s(&prefix)),
        "--readFilesIn".to_string(),
        s(&data.se),
        s(&data.bc),
    ];
    args.extend(extra.iter().map(|x| x.to_string()));
    let res = run_cli(&args).unwrap();
    assert_eq!(res.exit_code, 0);
    // the whitelist was moved through Solo and back, not copied
    assert_eq!(res.parameters.p_solo.cb_wl_size, 30);
    assert_eq!(res.parameters.p_solo.cb_wl.len(), 30);
    assert_eq!(res.parameters.p_solo.cb_wl_str.len(), 30);

    // a4-4: outputSJ.cpp writes _STARtmp/SJ.start_gap.tsv (start, gap of each SJ.out.tab line)
    let sj_tab = String::from_utf8(read(&prefix.join("SJ.out.tab"))).unwrap();
    let gaps = String::from_utf8(read(&prefix.join("_STARtmp/SJ.start_gap.tsv"))).unwrap();
    assert!(!sj_tab.is_empty());
    assert_eq!(gaps.lines().count(), sj_tab.lines().count());
    for line in gaps.lines() {
        let f: Vec<u64> = line.split('\t').map(|x| x.parse().unwrap()).collect();
        assert_eq!(f.len(), 2);
    }

    // a5-5: streamed statsOutput files
    let stats = String::from_utf8(read(&prefix.join("Solo.out/Gene/CellReads.stats"))).unwrap();
    assert!(stats.starts_with("CB\tcbMatch\tcbPerfect"));
    assert!(stats.lines().nth(1).unwrap().starts_with("CBnotInPasslist\t"));
    assert!(stats.lines().count() > 2);
    let summary = String::from_utf8(read(&prefix.join("Solo.out/Gene/Summary.csv"))).unwrap();
    assert!(summary.starts_with("Number of Reads,600\n"));
    assert!(prefix.join("Solo.out/Gene/UMIperCellSorted.txt").exists());
    std::fs::remove_dir_all(&data.dir).unwrap();
}
