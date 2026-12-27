//! Round-4 "r4solo" fix stream: CB lists without a whitelist (BAM CB tags of the
//! samAttrFeature, Velocyto on Gene's list), chimeric scratch barcode, whitelist /
//! CB-string copies, CB_samTagOut whitelist restore, Velocyto log time.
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
        "star_rs_fix_r4solo_{label}_{}_{}",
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
                // chimeric junction inside the first 60 bases (the SE / SAM read)
                let p1 = rng.below(len - 100);
                let p2 = rng.below(len - 200);
                format!("{}{}", &chr_str[0][p1..p1 + 30], rc(&chr_str[1][p2..p2 + 170]))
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


/// (records with a CB tag, records whose CB tag differs from the CR tag)
fn cb_vs_cr(bam: &Path) -> (usize, usize) {
    let body = bam_body(bam);
    let tag = |rec: &[u8], name: &[u8]| -> Option<Vec<u8>> {
        let pos = rec.windows(3).position(|w| w == name)?;
        let rest = &rec[pos + 3..];
        let end = rest.iter().position(|&b| b == 0)?;
        Some(rest[..end].to_vec())
    };
    let (mut with_cb, mut bad) = (0, 0);
    let mut o = 0;
    while o + 4 <= body.len() {
        let n = u32::from_le_bytes(body[o..o + 4].try_into().unwrap()) as usize;
        let rec = &body[o + 4..o + 4 + n];
        o += 4 + n;
        // "-": the read has no CB in the samAttrFeature
        if let Some(cb) = tag(rec, b"CBZ").filter(|cb| cb != b"-") {
            with_cb += 1;
            if Some(cb) != tag(rec, b"CRZ") {
                bad += 1;
            }
        }
    }
    (with_cb, bad)
}

const BAM_CB: [&str; 9] = [
    "--outSAMtype",
    "BAM",
    "SortedByCoordinate",
    "--outSAMattributes",
    "NH",
    "HI",
    "CR",
    "CB",
    "UB",
];

fn seq_none_args(features: &[&'static str]) -> Vec<&'static str> {
    let mut v = PE_IO.to_vec();
    v.extend([
        "--soloType",
        "CB_UMI_Simple",
        "--soloCBwhitelist",
        "None",
        "--soloUMIlen",
        "10",
        "--soloCellFilter",
        "None",
        "--soloFeatures",
    ]);
    v.extend(features);
    v.extend(BAM_CB);
    v
}

/// a4-1: without a whitelist, the sorted-BAM CB tags use the samAttrFeature's (first listed
/// feature's) CB list, also when other features are processed after it, and Velocyto counts on
/// Gene's list (C++ pairs Gene's indices with the last feature's list).
#[test]
fn no_whitelist_bam_cb_tags_and_velocyto_use_the_right_cb_list() {
    let data = test_data("nowl", 1500);
    let cases: [&[&'static str]; 4] = [
        &["GeneFull", "Gene"],
        &["Gene", "Velocyto"],
        &["GeneFull", "Gene", "Velocyto"],
        &["Gene", "VelocytoSimple", "Velocyto"],
    ];
    for (ci, features) in cases.iter().enumerate() {
        let mut str_extra = string_args(&["--soloCellFilter", "None", "--soloFeatures"]);
        str_extra.extend(*features);
        str_extra.extend(BAM_CB);
        let seq_extra = seq_none_args(features);
        let runs: [(&str, Vec<&Path>, &Vec<&'static str>); 2] = [
            ("str", vec![data.sam.as_path()], &str_extra),
            ("seq", vec![data.se.as_path(), data.bc.as_path()], &seq_extra),
        ];
        for (mode, reads, extra) in runs.iter() {
            let o1 = align(&data, &format!("{mode}{ci}_1"), 1, reads, extra);
            let (with_cb, bad) = cb_vs_cr(&o1.join("Aligned.sortedByCoord.out.bam"));
            assert!(with_cb > 100, "{mode} {features:?}: {with_cb} records with CB");
            assert_eq!(bad, 0, "{mode} {features:?}: CB != CR");
            let t1 = tree(&o1.join("Solo.out"));
            if features.contains(&"Velocyto") {
                assert_eq!(
                    t1["Velocyto/raw/barcodes.tsv"], t1["Gene/raw/barcodes.tsv"],
                    "{mode} {features:?}"
                );
            }
            let o3 = align(&data, &format!("{mode}{ci}_3"), 3, reads, extra);
            assert_eq!(tree(&o3.join("Solo.out")), t1, "{mode} {features:?} N=3");
            assert_eq!(
                bam_body(&o3.join("Aligned.sortedByCoord.out.bam")),
                bam_body(&o1.join("Aligned.sortedByCoord.out.bam")),
                "{mode} {features:?} N=3"
            );
        }
    }

    // Velocyto without a whitelist equals Velocyto with a whitelist made of the same barcodes
    // (exact matching), where C++ is correct
    let o = align(&data, "velo_none", 1, &[&data.se, &data.bc], &seq_none_args(&["Gene", "Velocyto"]));
    let wl = data.dir.join("gene_barcodes.txt");
    std::fs::copy(o.join("Solo.out/Gene/raw/barcodes.tsv"), &wl).unwrap();
    let wl_s = s(&wl);
    let mut extra = PE_IO.to_vec();
    extra.extend([
        "--soloType",
        "CB_UMI_Simple",
        "--soloCBwhitelist",
        wl_s.as_str(),
        "--soloCBmatchWLtype",
        "Exact",
        "--soloUMIlen",
        "10",
        "--soloCellFilter",
        "None",
        "--soloFeatures",
        "Gene",
        "Velocyto",
    ]);
    extra.extend(BAM_CB);
    let w = align(&data, "velo_wl", 1, &[&data.se, &data.bc], &extra);
    for f in [
        "Gene/raw/barcodes.tsv",
        "Gene/raw/matrix.mtx",
        "Velocyto/raw/barcodes.tsv",
        "Velocyto/raw/spliced.mtx",
        "Velocyto/raw/unspliced.mtx",
        "Velocyto/raw/ambiguous.mtx",
    ] {
        assert_eq!(read(&o.join("Solo.out").join(f)), read(&w.join("Solo.out").join(f)), "{f}");
    }
    let spliced = String::from_utf8(read(&o.join("Solo.out/Velocyto/raw/spliced.mtx"))).unwrap();
    assert!(spliced.lines().count() > 10, "Velocyto matrix is empty");
    assert_eq!(
        bam_body(&o.join("Aligned.sortedByCoord.out.bam")),
        bam_body(&w.join("Aligned.sortedByCoord.out.bam"))
    );
    std::fs::remove_dir_all(&data.dir).unwrap();
}

/// a4-2: the chimeric-output scratch barcode does not register --soloCBtype String barcodes, so
/// with BySJout the barcode order is the same as without chimeric detection.
#[test]
fn chimeric_scratch_barcode_does_not_register_cb_strings() {
    let data = test_data("chimstr", 1500);
    let base = string_args(&[
        "--soloFeatures",
        "SJ",
        "Gene",
        "--soloCellFilter",
        "None",
        "--outSAMtype",
        "None",
        "--outFilterType",
        "BySJout",
    ]);
    let mut chim = base.clone();
    chim.extend([
        "--chimSegmentMin",
        "12",
        "--chimMultimapNmax",
        "10",
        "--chimOutType",
        "Junctions",
    ]);
    let o_plain = align(&data, "plain", 1, &[&data.sam], &base);
    let o_chim = align(&data, "chim", 1, &[&data.sam], &chim);
    let junctions = String::from_utf8(read(&o_chim.join("Chimeric.out.junction"))).unwrap();
    assert!(junctions.lines().count() > 5, "no chimeric junctions");
    for f in ["SJ/raw/barcodes.tsv", "Gene/raw/barcodes.tsv", "Gene/raw/matrix.mtx"] {
        assert_eq!(
            read(&o_plain.join("Solo.out").join(f)),
            read(&o_chim.join("Solo.out").join(f)),
            "{f}"
        );
    }
    let o_chim3 = align(&data, "chim3", 3, &[&data.sam], &chim);
    assert_eq!(tree(&o_chim3.join("Solo.out")), tree(&o_chim.join("Solo.out")));
    std::fs::remove_dir_all(&data.dir).unwrap();
}

/// a4-5: CB_samTagOut moves the whitelist back into the run's parameters.
#[test]
fn cb_samtagout_whitelist_is_back_in_parameters() {
    let data = test_data("tagout", 300);
    let wl = s(&data.wl);
    let prefix = data.dir.join("t");
    std::fs::create_dir_all(&prefix).unwrap();
    let mut args: Vec<String> = [
        "STAR",
        "--genomeDir",
        &s(&data.genome),
        "--outFileNamePrefix",
        &format!("{}/", s(&prefix)),
        "--readFilesIn",
        &s(&data.se),
        &s(&data.bc),
        "--soloType",
        "CB_samTagOut",
        "--soloCBwhitelist",
        &wl,
        "--soloCBmatchWLtype",
        "1MM",
        "--soloUMIlen",
        "10",
        "--outSAMtype",
        "BAM",
        "Unsorted",
        "--outSAMattributes",
        "NH",
        "HI",
        "CR",
        "CY",
        "UR",
        "UY",
        "CB",
    ]
    .iter()
    .map(|x| x.to_string())
    .collect();
    args.extend(PE_IO.iter().map(|x| x.to_string()));
    let res = run_cli(&args).unwrap();
    assert_eq!(res.exit_code, 0);
    assert_eq!(res.parameters.p_solo.cb_wl_size, 30);
    assert_eq!(res.parameters.p_solo.cb_wl.len(), 30);
    assert_eq!(res.parameters.p_solo.cb_wl_str.len(), 30);
    std::fs::remove_dir_all(&data.dir).unwrap();
}

/// a4-3: the soloCellFiltering constructor does not copy the solo parameters (whitelist) for
/// other run modes.
#[test]
fn solo_cell_filtering_constructor_copies_nothing_for_align_reads() {
    let mut p = star_rs::parameters_chimeric::Parameters::default();
    p.run_mode_in = vec!["alignReads".to_string()];
    p.p_solo.cb_wl = vec![1, 2, 3];
    p.p_solo.cb_wl_str = vec!["A".into(), "C".into(), "G".into()];
    let r = star_rs::solo::solo_l23_solo_solo(
        &p,
        &star_rs::transcriptome::Transcriptome::default(),
        ".",
    )
    .unwrap();
    assert!(!r.exited);
    assert!(r.solo.p_solo.cb_wl.is_empty());
    assert!(r.solo.p_solo.cb_wl_str.is_empty());
}

/// a4-4: the CB strings are moved out of the shared map, by final index, and travel with the
/// whitelist (not copied by clone_without_whitelist).
#[test]
fn cb_strings_are_moved_not_copied() {
    use star_rs::parameters_solo::{
        parameterssolo_sync_shared_state, solo_cb_string_position, ParametersSolo,
    };
    let mut p_solo = ParametersSolo {
        cb_type_type: 2,
        ..Default::default()
    };
    let sh = p_solo.shared.clone();
    sh.cb_string_index("B", solo_cb_string_position(0, 5)).unwrap();
    sh.cb_string_index("A", solo_cb_string_position(0, 9)).unwrap();
    parameterssolo_sync_shared_state(&mut p_solo);
    assert!(sh.lock().cb_type_str_map.is_empty());
    assert_eq!(p_solo.cb_type_strs, vec!["B", "A"]);
    assert_eq!(p_solo.cb_type_str_perm, vec![0, 1]);
    // a second sync keeps the published strings
    parameterssolo_sync_shared_state(&mut p_solo);
    assert_eq!(p_solo.cb_type_strs, vec!["B", "A"]);
    let copy = p_solo.clone_without_whitelist();
    assert!(copy.cb_type_strs.is_empty());
    assert_eq!(p_solo.cb_type_strs.len(), 2);
}

/// a5-1: "Velocyto counting: allocated arrays" takes the time when it is written.
#[test]
fn velocyto_allocated_arrays_line_takes_its_own_time() {
    let mut sf = star_rs::solo_feature::SoloFeature {
        read_feat_sum: Some(Default::default()),
        ..Default::default()
    };
    let log = star_rs::solo_feature_count_velocyto::solofeature_countvelocyto_l12_solofeature_countvelocyto(
        &mut sf,
        &[],
        &star_rs::transcriptome::Transcriptome::default(),
        1,
        "",
        "T1",
        "T2",
        "MEM\n",
    )
    .unwrap();
    let first = log.lines().next().unwrap();
    assert!(first.ends_with(" ... Velocyto counting: allocated arrays"), "{first}");
    assert!(!first.starts_with(' '), "{first}");
}
