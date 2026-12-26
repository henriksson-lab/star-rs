//! Round-3 "perf" stream: parallel BAM sorting/compression, bounded memory
//! (sjdb insertion, BySJout stage 2), streamed logs on fatal errors, and
//! genomeGenerate GTF/FASTA reading.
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
        "star_rs_fix_r3perf_{label}_{}_{}",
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

// ---------------------------------------------------------------------------
// a7-1: sorted BAM bins sorted and compressed on outBAMsortingThreadNactual
// threads; output bytes unchanged.
// ---------------------------------------------------------------------------

#[test]
fn parallel_bgzf_writer_gives_the_same_bytes_as_one_thread() {
    use star_rs::in_out_streams::{BgzfWriter, OutStream};
    let dir = temp_dir("bgzf");
    let mut rng = Rng(7);
    let header = b"BAM\x01\x00\x00\x00\x00\x00\x00\x00\x00".to_vec();
    // records of varied sizes, written in pieces of varied sizes
    let mut pieces: Vec<Vec<u8>> = Vec::new();
    for _ in 0..3000 {
        let n = 1 + rng.below(700);
        pieces.push(rng.seq(n).into_bytes());
    }
    let mut outputs = Vec::new();
    for threads in [1usize, 2, 3, 8] {
        let path = dir.join(format!("t{threads}.bam"));
        let mut w = BgzfWriter::new(OutStream::create_file(&s(&path)).unwrap(), -1).with_threads(threads);
        w.write_header(&header).unwrap();
        for p in &pieces {
            w.write(p).unwrap();
        }
        w.finish().unwrap();
        outputs.push(read(&path));
    }
    for o in &outputs[1..] {
        assert!(o == &outputs[0], "compressed BGZF bytes differ between thread counts");
    }
    let mut raw = Vec::new();
    flate2::read::MultiGzDecoder::new(&outputs[0][..]).read_to_end(&mut raw).unwrap();
    let mut expect = header.clone();
    for p in &pieces {
        expect.extend_from_slice(p);
    }
    assert!(raw == expect);
}

#[test]
fn sorted_bam_is_identical_for_any_sorting_thread_count() {
    let data = test_data("sortthreads", 1200);
    let mut bodies = Vec::new();
    for (k, (n, sort_t, ram)) in [(1usize, "1", "1000000000"), (3, "4", "1000000000"), (2, "6", "120000"), (1, "3", "60000")]
        .into_iter()
        .enumerate()
    {
        let out = align(
            &data,
            &format!("o{k}"),
            n,
            &[&data.r1, &data.r2],
            &[
                &PE_IO[..],
                &[
                    "--outSAMtype", "BAM", "SortedByCoordinate",
                    "--outSAMunmapped", "Within",
                    "--outBAMsortingBinsN", "20",
                    "--outBAMsortingThreadN", sort_t,
                    "--limitBAMsortRAM", ram,
                ],
            ]
            .concat(),
        );
        bodies.push(bam_body(&out.join("Aligned.sortedByCoord.out.bam")));
        // no bin files are left behind
        assert!(!out.join("_STARtmp").exists(), "{k}");
    }
    assert!(!bodies[0].is_empty());
    for (k, b) in bodies.iter().enumerate().skip(1) {
        assert!(b == &bodies[0], "sorted BAM differs for case {k}");
    }
}

// ---------------------------------------------------------------------------
// a2-1: outputs of chunks that must wait (BySJout stage 2 of threads 1..)
// are spilled to files above a threshold; output order unchanged.
// ---------------------------------------------------------------------------

#[test]
fn committer_spills_waiting_chunks_and_keeps_chunk_order() {
    use star_rs::in_out_streams::{OutStream, OutputSinks, OutputSinksHandle};
    use star_rs::map_threads_spawn::{ChunkCommit, MapOutputCommitter, OrderedStream};
    let dir = temp_dir("spill");
    let out_path = dir.join("out.sam");
    let sinks = OutputSinksHandle::new(OutputSinks {
        sam: std::sync::Mutex::new(Some(OutStream::create_file(&s(&out_path)).unwrap())),
        ..Default::default()
    });
    let spill = dir.join("tmp");
    std::fs::create_dir_all(&spill).unwrap();
    let committer = MapOutputCommitter::new(sinks.clone(), Default::default(), 0)
        .with_spill_dir(Some(s(&spill)))
        .with_spill_threshold(100);
    let line = |seq: u64, k: usize| format!("chunk{seq}_piece{k}\n").repeat(7).into_bytes();
    let mut expect = Vec::new();
    // chunk 2 and 1 write before chunk 0: staged, spilled above 100 bytes
    let mut staged2 = Vec::new();
    for k in 0..20 {
        committer.write_or_stage(2, OrderedStream::Sam, &line(2, k), &mut staged2).unwrap();
    }
    let mut staged1 = Vec::new();
    for k in 0..20 {
        committer.write_or_stage(1, OrderedStream::Sam, &line(1, k), &mut staged1).unwrap();
    }
    assert!(staged1.len() < 200 && staged2.len() < 200, "staged data was not spilled");
    assert!(std::fs::read_dir(&spill).unwrap().count() >= 2);
    let mut staged0 = Vec::new();
    for k in 0..20 {
        committer.write_or_stage(0, OrderedStream::Sam, &line(0, k), &mut staged0).unwrap();
    }
    committer
        .commit(0, ChunkCommit { sam: staged0, ..Default::default() })
        .unwrap();
    // chunk 1 is now next: further writes catch up (spill, staged, new data)
    for k in 20..25 {
        committer.write_or_stage(1, OrderedStream::Sam, &line(1, k), &mut staged1).unwrap();
    }
    assert!(staged1.is_empty());
    committer
        .commit(2, ChunkCommit { sam: staged2, ..Default::default() })
        .unwrap();
    committer
        .commit(1, ChunkCommit { sam: staged1, ..Default::default() })
        .unwrap();
    sinks.finish_all().unwrap();
    for seq in 0..3u64 {
        let n = if seq == 1 { 25 } else { 20 };
        for k in 0..n {
            expect.extend_from_slice(&line(seq, k));
        }
    }
    assert!(read(&out_path) == expect, "committed output is out of order");
    assert_eq!(std::fs::read_dir(&spill).unwrap().count(), 0, "spill files left");
}

#[test]
fn bysjout_with_threads_gives_the_same_output_as_before() {
    let data = test_data("bysjout", 1500);
    let extra = |sorted: bool| -> Vec<&str> {
        let mut v = vec![
            "--outFilterType", "BySJout",
            "--outSAMunmapped", "Within",
            "--outReadsUnmapped", "Fastx",
            "--quantMode", "TranscriptomeSAM",
        ];
        v.extend_from_slice(&PE_IO);
        if sorted {
            v.extend_from_slice(&["--outSAMtype", "BAM", "Unsorted", "SortedByCoordinate"]);
        }
        v
    };
    let a = align(&data, "b3", 3, &[&data.r1, &data.r2], &extra(true));
    let b = align(&data, "b3again", 3, &[&data.r1, &data.r2], &extra(true));
    let one = align(&data, "b1", 1, &[&data.r1, &data.r2], &extra(true));
    // deterministic for a given N
    for f in ["Aligned.out.bam", "Aligned.sortedByCoord.out.bam"] {
        assert!(bam_body(&a.join(f)) == bam_body(&b.join(f)), "{f}");
    }
    // sorted BAM identical to N=1, unsorted same records
    assert!(bam_body(&a.join("Aligned.sortedByCoord.out.bam")) == bam_body(&one.join("Aligned.sortedByCoord.out.bam")));
    assert_eq!(read(&a.join("SJ.out.tab")), read(&one.join("SJ.out.tab")));
    assert_eq!(fastq_records(&a.join("Unmapped.out.mate1")), fastq_records(&one.join("Unmapped.out.mate1")));
    assert!(!a.join("_STARtmp").exists());
}
