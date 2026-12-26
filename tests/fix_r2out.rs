//! Regression tests for the round-2 output-streaming fixes (stream r2out):
//! streamed SAM/BAM outputs, sorted-BAM bins in _STARtmp, BySJout temp
//! files, streaming bamRemoveDuplicates, rB with TranscriptomeSAM.

use star_rs::cli::run_cli;
use star_rs::*;
use std::io::Read;
use std::path::{Path, PathBuf};

fn temp_dir(label: &str) -> PathBuf {
    let unique = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap()
        .as_nanos();
    let d = std::env::temp_dir().join(format!(
        "star_rs_fix_r2out_{label}_{}_{}",
        std::process::id(),
        unique
    ));
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn inflate(path: &Path) -> Vec<u8> {
    let compressed = std::fs::read(path).unwrap();
    let mut raw = Vec::new();
    flate2::read::MultiGzDecoder::new(&compressed[..])
        .read_to_end(&mut raw)
        .unwrap();
    raw
}

fn bam_records(raw: &[u8]) -> Vec<Vec<u8>> {
    let rd = |o: usize| u32::from_le_bytes(raw[o..o + 4].try_into().unwrap()) as usize;
    let mut o = 8 + rd(4);
    let n_ref = rd(o);
    o += 4;
    for _ in 0..n_ref {
        o += 4 + rd(o) + 4;
    }
    let mut out = Vec::new();
    while o < raw.len() {
        let n = rd(o) + 4;
        out.push(raw[o..o + n].to_vec());
        o += n;
    }
    out
}

fn s(p: &Path) -> String {
    p.to_string_lossy().to_string()
}

fn rng_seq(state: &mut u64, n: usize) -> String {
    (0..n)
        .map(|_| {
            *state ^= *state << 13;
            *state ^= *state >> 7;
            *state ^= *state << 17;
            b"ACGT"[(*state % 4) as usize] as char
        })
        .collect()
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

fn write_fq(path: &Path, reads: &[(String, String)]) {
    let mut out = String::new();
    for (name, seq) in reads {
        out.push_str(&format!("@{name}\n{seq}\n+\n{}\n", "I".repeat(seq.len())));
    }
    std::fs::write(path, out).unwrap();
}

/// One chromosome with three annotated transcripts (more transcripts than
/// chromosomes, the a7-3 trigger).
fn genome_with_gtf(dir: &Path) -> (PathBuf, String) {
    let mut state = 0x1234_5678_9abc_def1u64;
    let mut chr1 = rng_seq(&mut state, 8000);
    // a GT..AG intron at 6100..6300 (novel junction for BySJout tests)
    chr1.replace_range(6100..6102, "GT");
    chr1.replace_range(6298..6300, "AG");
    std::fs::write(dir.join("g.fa"), format!(">chr1\n{chr1}\n")).unwrap();
    std::fs::write(
        dir.join("a.gtf"),
        "chr1\tt\texon\t1001\t1600\t.\t+\t.\tgene_id \"GA\"; transcript_id \"TA\";\n\
         chr1\tt\texon\t3001\t3600\t.\t+\t.\tgene_id \"GB\"; transcript_id \"TB\";\n\
         chr1\tt\texon\t5001\t5600\t.\t-\t.\tgene_id \"GC\"; transcript_id \"TC\";\n",
    )
    .unwrap();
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
        "49".to_string(),
        "--outFileNamePrefix".to_string(),
        format!("{}/", s(&genome)),
    ])
    .unwrap();
    (genome, chr1)
}

fn align(genome: &Path, prefix: &Path, reads: &[&Path], extra: &[&str]) -> Result<StarMainResult, String> {
    std::fs::create_dir_all(prefix).unwrap();
    let mut args = vec![
        "STAR".to_string(),
        "--genomeDir".to_string(),
        s(genome),
        "--outFileNamePrefix".to_string(),
        format!("{}/", s(prefix)),
        "--readFilesIn".to_string(),
    ];
    args.extend(reads.iter().map(|r| s(r)));
    args.extend(extra.iter().map(|x| x.to_string()));
    run_cli(&args)
}

#[test]
fn bgzf_writer_has_the_block_layout_of_bgzf_compress_bam() {
    let header = bamfunctions_l77_outbamwriteheader("@HD\tVN:1.4\n", &["chr1".to_string()], &[1000]);
    let mut state = 77u64;
    let records: Vec<u8> = rng_seq(&mut state, 200_000).into_bytes();
    let mut bam = header.clone();
    bam.extend_from_slice(&records);
    let expected = bgzf_compress_bam(&bam, -1).unwrap();

    let dir = temp_dir("bgzf");
    let path = dir.join("x.bam");
    let mut writer = BgzfWriter::create_with_header(&s(&path), -1, &header).unwrap();
    // uneven pieces across block boundaries
    let mut off = 0;
    let mut step = 1;
    while off < records.len() {
        let end = (off + step).min(records.len());
        writer.write(&records[off..end]).unwrap();
        off = end;
        step = step * 3 % 70_001 + 1;
    }
    writer.finish().unwrap();
    assert_eq!(std::fs::read(&path).unwrap(), expected);
    std::fs::remove_dir_all(&dir).unwrap();
}

/// BAM record as u32 words.
fn dedup_record(chr: i32, pos: u32, flag: u32, cigar: &[u32], mpos: u32, name: &[u8], nh: u8, as_: u8) -> Vec<u32> {
    let mut b = Vec::new();
    b.extend_from_slice(&0u32.to_le_bytes());
    b.extend_from_slice(&chr.to_le_bytes());
    b.extend_from_slice(&pos.to_le_bytes());
    b.extend_from_slice(&((name.len() as u32 + 1) | (255 << 8)).to_le_bytes());
    b.extend_from_slice(&((flag << 16) | cigar.len() as u32).to_le_bytes());
    b.extend_from_slice(&4u32.to_le_bytes());
    b.extend_from_slice(&chr.to_le_bytes());
    b.extend_from_slice(&mpos.to_le_bytes());
    b.extend_from_slice(&0u32.to_le_bytes());
    b.extend_from_slice(name);
    b.push(0);
    for c in cigar {
        b.extend_from_slice(&c.to_le_bytes());
    }
    b.extend_from_slice(&[0x12, 0x48]);
    b.extend_from_slice(&[30; 4]);
    b.extend_from_slice(b"NHC");
    b.push(nh);
    b.extend_from_slice(b"ASC");
    b.push(as_);
    let block_size = (b.len() - 4) as u32;
    b[0..4].copy_from_slice(&block_size.to_le_bytes());
    while b.len() % 4 != 0 {
        b.push(0);
    }
    b.chunks(4)
        .map(|c| u32::from_le_bytes(c.try_into().unwrap()))
        .collect()
}

fn dedup_input() -> Vec<Vec<u32>> {
    let m4 = [4u32 << 4];
    vec![
        dedup_record(0, 100, 99, &m4, 300, b"a", 1, 3),
        dedup_record(0, 100, 99, &m4, 300, b"b", 1, 4),
        dedup_record(0, 150, 99, &m4, 160, b"m", 2, 4),
        dedup_record(0, 300, 147, &m4, 100, b"a", 1, 3),
        dedup_record(0, 300, 147, &m4, 100, b"b", 1, 4),
        dedup_record(0, 900, 99, &m4, 950, b"c", 1, 3),
        dedup_record(0, 950, 147, &m4, 900, b"c", 1, 3),
        dedup_record(1, 100, 99, &m4, 300, b"d", 1, 3),
        dedup_record(1, 300, 147, &m4, 100, b"d", 1, 3),
    ]
}

#[test]
fn streaming_dedup_matches_whole_file_dedup_and_keeps_order() {
    let mut whole = dedup_input();
    bamremoveduplicates_l114_bamremoveduplicates(&mut whole, 0, true).unwrap();

    let mut stream = BamDedupStream::new(0, true, u64::MAX);
    let mut out = Vec::new();
    for rec in dedup_input() {
        let len = rec.len() * 4;
        stream.push(rec, len).unwrap();
        out.extend(stream.take_ready().into_iter().map(|(r, _)| r));
    }
    stream.finish().unwrap();
    out.extend(stream.take_ready().into_iter().map(|(r, _)| r));
    assert_eq!(out, whole);
    let dup: Vec<bool> = out.iter().map(|r| (r[4] >> 16) & 0x400 != 0).collect();
    assert_eq!(dup, vec![true, false, true, true, false, false, false, false, false]);
}

#[test]
fn streaming_dedup_group_larger_than_limit_bam_sort_ram_is_the_upstream_error() {
    let mut stream = BamDedupStream::new(0, false, 100);
    let mut err = None;
    for rec in dedup_input() {
        let len = rec.len() * 4;
        if let Err(e) = stream.push(rec, len) {
            err = Some(e);
            break;
        }
    }
    let err = err.expect("group exceeding the buffer must fail");
    assert!(err.contains("not enough memory for marking duplicates"), "{err}");
    assert!(err.contains("--limitBAMsortRAM 200"), "{err}");
}

#[test]
fn rb_attribute_with_transcriptome_sam_does_not_panic_and_uses_transcript_coordinates() {
    let dir = temp_dir("rb_quant");
    let (genome, chr1) = genome_with_gtf(&dir);
    // reads inside the 2nd and 3rd transcripts (transcript index >= nChr)
    let reads = vec![
        ("r1".to_string(), chr1[3100..3150].to_string()),
        ("r2".to_string(), rc(&chr1[5200..5250])),
    ];
    let fq = dir.join("r.fq");
    write_fq(&fq, &reads);
    let out = dir.join("o");
    align(
        &genome,
        &out,
        &[&fq],
        &[
            "--quantMode",
            "TranscriptomeSAM",
            "--outSAMtype",
            "BAM",
            "Unsorted",
            "--outSAMattributes",
            "NH",
            "HI",
            "rB",
        ],
    )
    .unwrap();
    let recs = bam_records(&inflate(&out.join("Aligned.toTranscriptome.out.bam")));
    assert_eq!(recs.len(), 2);
    for rec in &recs {
        let pos = i32::from_le_bytes(rec[8..12].try_into().unwrap());
        // rB:B:i,<read start>,<read end>,<start>,<end>: start is 1-based
        // transcript coordinate (pos+1), not shifted by a chromosome start
        let at = rec.windows(4).position(|w| w == b"rBBi").expect("rB tag");
        let v = |k: usize| {
            let o = at + 8 + 4 * k;
            i32::from_le_bytes(rec[o..o + 4].try_into().unwrap())
        };
        assert_eq!(v(2), pos + 1);
        assert_eq!(v(3), pos + 50);
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn streamed_outputs_bysjout_and_sorted_bins_in_tmp() {
    let dir = temp_dir("stream");
    let (genome, chr1) = genome_with_gtf(&dir);
    let mut r1 = Vec::new();
    let mut r2 = Vec::new();
    for i in 0..3000usize {
        let st = (i * 17) % 7500;
        if i % 10 == 5 {
            // spliced mate 1 across the novel 6100..6300 intron
            let a = 6100 - 25 - (i % 5);
            r1.push((format!("p{i}"), format!("{}{}", &chr1[a..6100], &chr1[6300..6300 + 50 - (6100 - a)])));
            r2.push((format!("p{i}"), rc(&chr1[6500..6550])));
        } else if i % 10 == 9 {
            // unmapped pair
            r1.push((format!("p{i}"), "ACGT".repeat(12) + "AC"));
            r2.push((format!("p{i}"), "TTGCA".repeat(10)));
        } else {
            r1.push((format!("p{i}"), chr1[st..st + 50].to_string()));
            r2.push((format!("p{i}"), rc(&chr1[st + 300..st + 350])));
        }
    }
    let fq1 = dir.join("m1.fq");
    let fq2 = dir.join("m2.fq");
    write_fq(&fq1, &r1);
    write_fq(&fq2, &r2);
    let out = dir.join("s");
    align(
        &genome,
        &out,
        &[&fq1, &fq2],
        &[
            "--outFilterType",
            "BySJout",
            "--outSAMtype",
            "BAM",
            "Unsorted",
            "SortedByCoordinate",
            "--outSAMunmapped",
            "Within",
            "--outReadsUnmapped",
            "Fastx",
            "--outBAMsortingBinsN",
            "5",
            "--limitIObufferSize",
            "220000",
            "220000",
            "--outTmpKeep",
            "All",
            "--limitBAMsortRAM",
            "100000000",
        ],
    )
    .unwrap();
    let sorted = bam_records(&inflate(&out.join("Aligned.sortedByCoord.out.bam")));
    let unsorted = bam_records(&inflate(&out.join("Aligned.out.bam")));
    assert_eq!(sorted.len(), unsorted.len());
    let mut a = sorted.clone();
    let mut b = unsorted.clone();
    a.sort();
    b.sort();
    assert_eq!(a, b, "same records in sorted and unsorted BAM");
    let key = |r: &Vec<u8>| u32::from_le_bytes(r[4..8].try_into().unwrap()) as u64 * (1 << 32)
        + u32::from_le_bytes(r[8..12].try_into().unwrap()) as u64;
    assert!(sorted.windows(2).all(|w| key(&w[0]) <= key(&w[1])));
    let unmapped1 = std::fs::read_to_string(out.join("Unmapped.out.mate1")).unwrap();
    assert_eq!(unmapped1.lines().filter(|l| l.starts_with('@')).count(), 300);
    // bins were spilled to _STARtmp/BAMsort and consumed by sorting
    let bamsort = out.join("_STARtmp/BAMsort/0");
    assert!(bamsort.is_dir());
    for ibin in 0..4 {
        assert!(!bamsort.join(ibin.to_string()).exists(), "bin {ibin} removed after sorting");
    }
    // BySJout held reads went to the temp file
    let held = std::fs::metadata(out.join("_STARtmp/FilterBySJoutFiles.mate1.thread0")).unwrap();
    assert!(held.len() > 0);
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn bam_sort_failure_leaves_sj_out_tab_like_upstream() {
    let dir = temp_dir("sortfail");
    let (genome, chr1) = genome_with_gtf(&dir);
    let reads: Vec<(String, String)> = (0..200)
        .map(|i| (format!("r{i}"), chr1[i * 30..i * 30 + 50].to_string()))
        .collect();
    let fq = dir.join("r.fq");
    write_fq(&fq, &reads);
    let out = dir.join("o");
    let err = align(
        &genome,
        &out,
        &[&fq],
        &["--outSAMtype", "BAM", "SortedByCoordinate", "--limitBAMsortRAM", "1000"],
    )
    .unwrap_err();
    assert!(err.contains("not enough memory for BAM sorting"), "{err}");
    assert!(out.join("SJ.out.tab").exists());
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn sorted_bam_logs_started_sorting_to_stdout_and_log_out() {
    let dir = temp_dir("sortlog");
    let (genome, chr1) = genome_with_gtf(&dir);
    let reads: Vec<(String, String)> = (0..50)
        .map(|i| (format!("r{i}"), chr1[i * 30..i * 30 + 50].to_string()))
        .collect();
    let fq = dir.join("r.fq");
    write_fq(&fq, &reads);
    let out = dir.join("o");
    let result = align(&genome, &out, &[&fq], &["--outSAMtype", "BAM", "SortedByCoordinate"]).unwrap();
    assert!(result.log_stdout.contains(" ..... started sorting BAM\n"));
    let log = std::fs::read_to_string(out.join("Log.out")).unwrap();
    assert!(log.contains(" ..... started sorting BAM\n"));
    assert!(log.contains("Max memory needed for sorting = "));
    std::fs::remove_dir_all(&dir).unwrap();
}
