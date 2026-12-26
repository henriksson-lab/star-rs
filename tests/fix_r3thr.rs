//! Round-3 "threads" stream: multi-threaded mapping (--runThreadN) with a
//! deterministic schedule. For a given N the outputs are deterministic, and
//! everything that does not depend on the per-thread multimapper RNG or on
//! the thread grouping of per-thread files is byte-identical to N=1.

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
        "star_rs_fix_r3thr_{label}_{}_{}",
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
        let cb = if rng.below(10) < 9 {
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

#[test]
fn se_sam_sj_and_stats_are_identical_for_1_2_4_threads() {
    let data = test_data("se", 1500);
    let mut outs = Vec::new();
    for n in [1, 2, 4] {
        let mut extra = SE_IO.to_vec();
        extra.extend([
            "--outSAMtype",
            "SAM",
            "--outSAMattributes",
            "NH",
            "HI",
            "AS",
            "nM",
            "NM",
            "MD",
            "jM",
            "jI",
            "MC",
        ]);
        outs.push(align(&data, &format!("se{n}"), n, &[&data.se], &extra));
    }
    let sam1 = sam_body(&outs[0].join("Aligned.out.sam"));
    assert!(sam1.lines().filter(|l| !l.starts_with('@')).count() > 1000);
    for o in &outs[1..] {
        assert_eq!(sam_body(&o.join("Aligned.out.sam")), sam1, "{}", o.display());
        assert_eq!(read(&o.join("SJ.out.tab")), read(&outs[0].join("SJ.out.tab")));
        assert_eq!(
            final_counts(&o.join("Log.final.out")),
            final_counts(&outs[0].join("Log.final.out"))
        );
    }
    // many chunks were mapped, by every thread, in a deterministic order
    let log4 = String::from_utf8(read(&outs[2].join("Log.out"))).unwrap();
    for line in [
        "Created thread # 1",
        "Created thread # 3",
        "Completed: thread #0",
        "Completed: thread #3",
        "Joined thread # 3",
    ] {
        assert!(log4.contains(line), "{line}");
    }
    let log1 = String::from_utf8(read(&outs[0].join("Log.out"))).unwrap();
    assert!(!log1.contains("Created thread"));
    assert!(log1.contains("Thread #0 end of input stream, nextChar=-1\nCompleted: thread #0\n"));
    std::fs::remove_dir_all(&data.dir).unwrap();
}

#[test]
fn pe_bam_quant_unmapped_and_chimeric_outputs_do_not_depend_on_thread_count() {
    let data = test_data("pe", 1200);
    let mut outs = Vec::new();
    for n in [1, 2, 4] {
        let mut extra = PE_IO.to_vec();
        extra.extend([
            "--outSAMtype",
            "BAM",
            "Unsorted",
            "SortedByCoordinate",
            "--quantMode",
            "GeneCounts",
            "TranscriptomeSAM",
            "--outSAMunmapped",
            "Within",
            "--outReadsUnmapped",
            "Fastx",
            "--outSAMattributes",
            "NH",
            "HI",
            "AS",
            "nM",
            "MD",
            "--chimSegmentMin",
            "20",
            "--chimOutType",
            "Junctions",
            "--outBAMsortingBinsN",
            "5",
        ]);
        outs.push(align(&data, &format!("pe{n}"), n, &[&data.r1, &data.r2], &extra));
    }
    let o1 = &outs[0];
    for o in &outs[1..] {
        for bam in [
            "Aligned.out.bam",
            "Aligned.sortedByCoord.out.bam",
            "Aligned.toTranscriptome.out.bam",
        ] {
            assert_eq!(bam_body(&o.join(bam)), bam_body(&o1.join(bam)), "{bam} {}", o.display());
        }
        for f in ["SJ.out.tab", "ReadsPerGene.out.tab"] {
            assert_eq!(read(&o.join(f)), read(&o1.join(f)), "{f}");
        }
        assert_eq!(
            final_counts(&o.join("Log.final.out")),
            final_counts(&o1.join("Log.final.out"))
        );
        // per-thread files are concatenated in thread order: same records
        for f in ["Unmapped.out.mate1", "Unmapped.out.mate2"] {
            assert_eq!(fastq_records(&o.join(f)), fastq_records(&o1.join(f)), "{f}");
        }
        let junction = |p: &Path| {
            sorted_lines(&String::from_utf8(read(&p.join("Chimeric.out.junction"))).unwrap())
        };
        assert_eq!(junction(o), junction(o1));
    }
    assert!(!fastq_records(&o1.join("Unmapped.out.mate1")).is_empty());
    let junctions = String::from_utf8(read(&o1.join("Chimeric.out.junction"))).unwrap();
    assert!(junctions.lines().filter(|l| !l.starts_with('#')).count() > 10);
    // the sorting bins are decided by the first chunk in input order: same
    // bins (Log.out) for a given thread count
    let bins = |p: &Path| -> String {
        String::from_utf8(read(&p.join("Log.out")))
            .unwrap()
            .lines()
            .skip_while(|l| !l.starts_with("BAM sorting bins genomic start loci"))
            .take(5)
            .map(|l| format!("{l}\n"))
            .collect()
    };
    let again = {
        let mut extra = PE_IO.to_vec();
        extra.extend(["--outSAMtype", "BAM", "SortedByCoordinate", "--outBAMsortingBinsN", "5"]);
        align(&data, "pe4b", 4, &[&data.r1, &data.r2], &extra)
    };
    assert!(!bins(&again).is_empty());
    assert_eq!(bins(&again), bins(&outs[2]));
    assert_eq!(
        bam_body(&again.join("Aligned.sortedByCoord.out.bam")).len() > 0,
        true
    );
    std::fs::remove_dir_all(&data.dir).unwrap();
}

#[test]
fn random_multimapper_order_is_deterministic_for_a_given_thread_count() {
    let data = test_data("rand", 800);
    let mut extra = SE_IO.to_vec();
    extra.extend([
        "--outSAMtype",
        "SAM",
        "--outMultimapperOrder",
        "Random",
        "--outSAMmultNmax",
        "1",
        "--outSAMprimaryFlag",
        "AllBestScore",
    ]);
    let a = align(&data, "a", 3, &[&data.se], &extra);
    let b = align(&data, "b", 3, &[&data.se], &extra);
    assert_eq!(sam_body(&a.join("Aligned.out.sam")), sam_body(&b.join("Aligned.out.sam")));
    // the same reads in the same order as with one thread
    let c = align(&data, "c", 1, &[&data.se], &extra);
    let names = |p: &Path| -> Vec<String> {
        sam_body(&p.join("Aligned.out.sam"))
            .lines()
            .filter(|l| !l.starts_with('@'))
            .map(|l| l.split('\t').next().unwrap().to_string())
            .collect()
    };
    assert_eq!(names(&a), names(&c));
    std::fs::remove_dir_all(&data.dir).unwrap();
}

#[test]
fn bysjout_two_pass_and_paired_keep_input_order_with_threads() {
    let data = test_data("bysj", 1000);
    let run = |name: &str, n: usize, opts: &[&str]| {
        let mut extra = PE_IO.to_vec();
        extra.extend(opts);
        align(&data, name, n, &[&data.r1, &data.r2], &extra)
    };
    // BySJout: stage-2 reads come per thread (upstream: per-thread files)
    let bysj = ["--outFilterType", "BySJout", "--outSAMtype", "SAM"];
    let b1 = run("b1", 1, &bysj);
    let b3 = run("b3", 3, &bysj);
    let b3b = run("b3b", 3, &bysj);
    assert_eq!(sam_body(&b3.join("Aligned.out.sam")), sam_body(&b3b.join("Aligned.out.sam")));
    assert_eq!(
        sorted_lines(&sam_body(&b3.join("Aligned.out.sam"))),
        sorted_lines(&sam_body(&b1.join("Aligned.out.sam")))
    );
    assert_eq!(read(&b3.join("SJ.out.tab")), read(&b1.join("SJ.out.tab")));
    assert_eq!(final_counts(&b3.join("Log.final.out")), final_counts(&b1.join("Log.final.out")));

    // 2-pass: the 1st pass is multi-threaded too
    let tp = ["--twopassMode", "Basic", "--outSAMtype", "SAM"];
    let t1 = run("t1", 1, &tp);
    let t2 = run("t2", 2, &tp);
    assert_eq!(sam_body(&t2.join("Aligned.out.sam")), sam_body(&t1.join("Aligned.out.sam")));
    assert_eq!(
        read(&t2.join("_STARpass1/SJ.out.tab")),
        read(&t1.join("_STARpass1/SJ.out.tab"))
    );

    // PairedKeepInputOrder: input order, without per-chunk temp files
    let pk = ["--outSAMorder", "PairedKeepInputOrder", "--outSAMtype", "SAM"];
    let p1 = run("k1", 1, &pk);
    let p4 = run("k4", 4, &pk);
    assert_eq!(sam_body(&p4.join("Aligned.out.sam")), sam_body(&p1.join("Aligned.out.sam")));
    std::fs::remove_dir_all(&data.dir).unwrap();
}

#[test]
fn solo_matrices_do_not_depend_on_thread_count() {
    let data = test_data("solo", 1200);
    let wl = s(&data.wl);
    let solo = |name: &str, n: usize| {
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
            "GeneFull",
            "SJ",
            "--outSAMtype",
            "BAM",
            "SortedByCoordinate",
            "--outSAMattributes",
            "NH",
            "HI",
            "CB",
            "UB",
            "GX",
            "GN",
        ]);
        align(&data, name, n, &[&data.se, &data.bc], &extra)
    };
    let s1 = solo("s1", 1);
    let s3 = solo("s3", 3);
    let t1 = tree(&s1.join("Solo.out"));
    assert!(t1.keys().any(|k| k.ends_with("matrix.mtx")));
    assert_eq!(tree(&s3.join("Solo.out")), t1);
    assert_eq!(
        bam_body(&s3.join("Aligned.sortedByCoord.out.bam")),
        bam_body(&s1.join("Aligned.sortedByCoord.out.bam"))
    );

    // --soloCBtype String: barcode indices are first-seen order, like one thread
    let str_run = |name: &str, n: usize| {
        let mut extra = SE_IO.to_vec();
        extra.extend([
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
            "--soloFeatures",
            "Gene",
            "--outSAMtype",
            "None",
        ]);
        align(&data, name, n, &[&data.sam], &extra)
    };
    let c1 = str_run("c1", 1);
    let c4 = str_run("c4", 4);
    let t1 = tree(&c1.join("Solo.out"));
    assert!(t1.keys().any(|k| k.ends_with("barcodes.tsv")));
    assert_eq!(tree(&c4.join("Solo.out")), t1);
    std::fs::remove_dir_all(&data.dir).unwrap();
}

#[test]
fn wiggle_output_comes_from_the_sorted_bam() {
    let data = test_data("wig", 1000);
    let run = |name: &str, n: usize| {
        let mut extra = PE_IO.to_vec();
        extra.extend([
            "--outSAMtype",
            "BAM",
            "SortedByCoordinate",
            "--outWigType",
            "bedGraph",
            "--outWigNorm",
            "RPM",
        ]);
        align(&data, name, n, &[&data.r1, &data.r2], &extra)
    };
    let w1 = run("w1", 1);
    let w3 = run("w3", 3);
    let files = [
        "Signal.Unique.str1.out.bg",
        "Signal.UniqueMultiple.str1.out.bg",
        "Signal.Unique.str2.out.bg",
        "Signal.UniqueMultiple.str2.out.bg",
    ];
    for f in files {
        assert_eq!(read(&w3.join(f)), read(&w1.join(f)), "{f}");
        // one block per chromosome, intervals in order (the signal used to be
        // computed in mapping order, which restarted a chromosome each time
        // the chromosome of consecutive alignments changed)
        let text = String::from_utf8(read(&w1.join(f))).unwrap();
        let mut seen = Vec::<String>::new();
        let mut last_end = 0u64;
        for line in text.lines() {
            let cols: Vec<&str> = line.split('\t').collect();
            if seen.last().map(String::as_str) != Some(cols[0]) {
                assert!(!seen.iter().any(|c| c == cols[0]), "{f}: {} twice", cols[0]);
                seen.push(cols[0].to_string());
                last_end = 0;
            }
            let start: u64 = cols[1].parse().unwrap();
            let end: u64 = cols[2].parse().unwrap();
            assert!(start >= last_end && end > start, "{f}: {line}");
            last_end = end;
        }
        assert!(!seen.is_empty());
    }
    std::fs::remove_dir_all(&data.dir).unwrap();
}

#[test]
fn input_errors_are_reported_the_same_way_with_threads() {
    let data = test_data("err", 300);
    // a malformed record after a few chunks: same error for 1 and 4 threads
    let mut fq = String::from_utf8(read(&data.se)).unwrap();
    fq.push_str("@bad\nACGT\n");
    fq.push_str("xyz\n");
    let bad = data.dir.join("bad.fq");
    std::fs::write(&bad, fq).unwrap();
    let mut errs = Vec::new();
    for n in [1usize, 4] {
        let prefix = data.dir.join(format!("e{n}"));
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
            s(&bad),
        ];
        args.extend(SE_IO.iter().map(|x| x.to_string()));
        errs.push(run_cli(&args).expect_err("malformed input must fail"));
    }
    assert_eq!(errs[0], errs[1]);
    assert!(errs[0].contains("quality string length is not equal to sequence length"), "{}", errs[0]);
    std::fs::remove_dir_all(&data.dir).unwrap();
}

/// a4-5: a CB whitelist that cannot be opened is the ifstrOpen error of
/// ParametersSolo initialize (exit 109), raised after the other solo checks.
#[test]
fn missing_cb_whitelist_is_reported_by_solo_initialize() {
    let dir = temp_dir("wl");
    let missing = s(&dir.join("nowl.txt"));
    let base = |extra: &[&str]| -> Vec<String> {
        let mut args: Vec<String> = [
            "STAR",
            "--genomeDir",
            "/nonexistent/genome",
            "--readFilesIn",
            "r.fq",
            "bc.fq",
            "--soloType",
            "CB_UMI_Simple",
        ]
        .iter()
        .map(|x| x.to_string())
        .collect();
        args.extend(extra.iter().map(|x| x.to_string()));
        args.push("--outFileNamePrefix".to_string());
        args.push(format!("{}/", s(&dir)));
        args
    };
    let err = run_cli(&base(&["--soloCBwhitelist", &missing])).unwrap_err();
    let (code, msg) = star_rs::error_warning::fatal_error_code_and_message(&err);
    assert_eq!(code, 109, "{msg}");
    assert!(
        msg.starts_with(&format!(
            "ParametersSolo.cpp:310:initialize: exiting because of *INPUT FILE* error: could not open input file {missing}\n"
        )),
        "{msg}"
    );
    assert!(msg.contains(&format!(
        "SOLUTION: check the path and permissions of the CB whitelist file: {missing}"
    )));
    // an earlier solo parameter error wins over the unreadable file
    let err = run_cli(&base(&["--soloCBwhitelist", &missing, &missing])).unwrap_err();
    let (code, msg) = star_rs::error_warning::fatal_error_code_and_message(&err);
    assert!(msg.contains("--soloCBwhitelist contains more than one file"), "{code} {msg}");
    std::fs::remove_dir_all(&dir).unwrap();
}
