//! Regression tests for the "io" fix stream: read input streaming, read
//! parsing, chunking, unmapped/BySJout records, chimeric BAM SA tags, CR4
//! clipping (opal OV mode).

use std::io::{BufRead, Cursor, Read, Write};
use std::path::{Path, PathBuf};
use std::process::Command;

use star_rs::*;
use star_rs::{ClipMate, Parameters};

fn tmp_dir(label: &str) -> PathBuf {
    let unique = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap()
        .as_nanos();
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR"))
        .join(format!("fix_io_{label}_{}_{unique}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

fn gzip_bytes(data: &[u8]) -> Vec<u8> {
    let mut enc = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    enc.write_all(data).unwrap();
    enc.finish().unwrap()
}

/// A non-seekable reader that returns one byte per read() call (like a pipe
/// delivering data slowly).
struct Trickle(Cursor<Vec<u8>>);
impl Read for Trickle {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        let n = buf.len().min(1);
        self.0.read(&mut buf[..n])
    }
}

fn read_all(mut r: impl BufRead) -> Vec<u8> {
    let mut out = Vec::new();
    r.read_to_end(&mut out).unwrap();
    out
}

// ---------------------------------------------------------------- F16 / R7

#[test]
fn gzip_detection_peeks_without_seeking() {
    let data = b"@r\nACGT\n+\nIIII\n".to_vec();
    let gz = gzip_bytes(&data);
    let plain = io_utils::bufread_auto_gzip(Trickle(Cursor::new(data.clone()))).unwrap();
    assert_eq!(read_all(plain), data);
    let unzipped = io_utils::bufread_auto_gzip(Trickle(Cursor::new(gz))).unwrap();
    assert_eq!(read_all(unzipped), data);
    // a lone 0x1f byte is not gzip and must be passed through
    let one = io_utils::bufread_auto_gzip(Trickle(Cursor::new(vec![0x1f]))).unwrap();
    assert_eq!(read_all(one), vec![0x1f]);
}

#[cfg(unix)]
#[test]
fn gzip_detection_works_on_a_fifo() {
    let dir = tmp_dir("fifo");
    let fifo = dir.join("reads.fifo");
    let status = Command::new("mkfifo").arg(&fifo).status().unwrap();
    assert!(status.success());
    let data = b"@r\nACGT\n+\nIIII\n".to_vec();
    let gz = gzip_bytes(&data);
    let fifo_w = fifo.clone();
    let writer = std::thread::spawn(move || {
        let mut f = std::fs::OpenOptions::new()
            .write(true)
            .open(fifo_w)
            .unwrap();
        f.write_all(&gz).unwrap();
    });
    let r = io_utils::open_bufread_auto_gzip(&fifo).unwrap();
    assert_eq!(read_all(r), data);
    writer.join().unwrap();
}

fn stream_params(names: Vec<Vec<String>>) -> Parameters {
    let read_files_n = names[0].len() as u32;
    Parameters {
        read_files_in: names.iter().map(|v| v.join(",")).collect(),
        read_files_names: names,
        read_files_n,
        read_files_command: vec!["-".to_string()],
        read_files_command_string: if read_files_n > 1 {
            "cat   ".to_string()
        } else {
            String::new()
        },
        sys_shell: "-".to_string(),
        ..Default::default()
    }
}

#[test]
fn multi_file_input_is_streamed_with_file_markers_and_gzip() {
    let dir = tmp_dir("multi");
    let f0 = dir.join("a.fq.gz");
    let f1 = dir.join("b.fq");
    std::fs::write(&f0, gzip_bytes(b"@a\nAC\n+\nII\n")).unwrap();
    // no trailing newline: the FILE marker must still start a new line
    std::fs::write(&f1, b"@b\nGT\n+\nII").unwrap();
    let p = stream_params(vec![vec![
        f0.to_string_lossy().to_string(),
        f1.to_string_lossy().to_string(),
    ]]);
    let (mut streams, log) = parameters_open_read_input_streams(&p).unwrap();
    assert_eq!(streams.len(), 1);
    assert!(log.contains("Input read files for mate 1"));
    let out = read_all(streams.remove(0));
    assert_eq!(
        String::from_utf8(out).unwrap(),
        "FILE 0\n@a\nAC\n+\nII\nFILE 1\n@b\nGT\n+\nII\n"
    );
}

/// STAR-B053: with --readFilesCommand too, a file without a final newline must
/// not swallow the next FILE marker. STAR-B118: file names reach the command
/// literally, while the command itself is shell code.
#[cfg(unix)]
#[test]
fn read_files_command_keeps_markers_apart_and_file_names_literal() {
    let dir = tmp_dir("cmd_names");
    let names: Vec<String> = ["a.fq", "b $HOME.fq", "c \"q\" 'r' \\ `x`.fq"]
        .iter()
        .map(|n| dir.join(n).to_string_lossy().to_string())
        .collect();
    std::fs::write(&names[0], b"@a\nAC\n+\nII").unwrap();
    std::fs::write(&names[1], b"@b\nGT\n+\nII\n").unwrap();
    std::fs::write(&names[2], b"@c\nTT\n+\nII").unwrap();
    let mut p = stream_params(vec![names.clone()]);
    p.read_files_command = vec!["cat".to_string()];
    let expected =
        "FILE 0\n@a\nAC\n+\nII\nFILE 1\n@b\nGT\n+\nII\nFILE 2\n@c\nTT\n+\nII\n";
    for command in ["cat   ", "x=-u; cat $x   "] {
        p.read_files_command_string = command.to_string();
        let (mut streams, log) = parameters_open_read_input_streams(&p).unwrap();
        assert!(log.contains(&format!("echo FILE 0\n{command}   \"{}\"\n", names[0])));
        assert_eq!(
            String::from_utf8(read_all(streams.remove(0))).unwrap(),
            expected
        );
    }
    p.sys_shell = dir.join("no_shell").to_string_lossy().to_string();
    let err = parameters_open_read_input_streams(&p).err().unwrap();
    assert!(err.contains("Failed vforking readFilesCommand"), "{err}");

    // the header of SAM input is read with the same command
    let sam = dir.join("$HOME x.sam").to_string_lossy().to_string();
    std::fs::write(&sam, b"@HD\tVN:1.4\n@CO\thello\nr\t4\n").unwrap();
    let mut p = stream_params(vec![vec![sam]]);
    p.read_files_command = vec!["cat".to_string()];
    p.read_files_command_string = "cat   ".to_string();
    assert_eq!(
        parameters_read_input_sam_header(&p).unwrap(),
        "@CO\thello\n"
    );
}

#[test]
fn missing_read_file_in_a_list_is_a_clean_error() {
    let dir = tmp_dir("missing");
    let f0 = dir.join("a.fq");
    std::fs::write(&f0, b"@a\nAC\n+\nII\n").unwrap();
    let p = stream_params(vec![vec![
        f0.to_string_lossy().to_string(),
        dir.join("nope.fq").to_string_lossy().to_string(),
    ]]);
    let err = parameters_open_read_input_streams(&p).err().unwrap();
    assert!(err.contains("could not open read file"), "{err}");
}

#[cfg(unix)]
#[test]
fn read_files_command_runs_through_the_shell_and_ignores_exit_status() {
    let dir = tmp_dir("cmd");
    let f0 = dir.join("a.fq");
    std::fs::write(&f0, b"@a\nAC\n+\nII\n").unwrap();
    let mut p = stream_params(vec![vec![f0.to_string_lossy().to_string()]]);
    // shell syntax (";") and a non-zero exit status, as in STAR's script
    p.read_files_command = vec!["cat".to_string()];
    p.read_files_command_string =
        format!("echo '@x' ; echo GG ; echo + ; echo II ; sh -c 'cat \"$0\"; exit 3'   ");
    let (mut streams, _log) = parameters_open_read_input_streams(&p).unwrap();
    let out = read_all(streams.remove(0));
    assert_eq!(
        String::from_utf8(out).unwrap(),
        "FILE 0\n@x\nGG\n+\nII\n@a\nAC\n+\nII\n"
    );
}

// ------------------------------------------------------- processChunks

fn chunk_params(read_nends: u32) -> Parameters {
    Parameters {
        read_files_type_n: 1,
        read_nends,
        read_nmates: read_nends,
        chunk_in_size_bytes: 100_000,
        read_map_number: u64::MAX,
        out_sam_read_id: "Standard".to_string(),
        ..Default::default()
    }
}

fn run_chunks(
    p: &mut Parameters,
    input: Vec<Vec<u8>>,
) -> Result<star_rs::ReadAlignChunkProcessChunksResult, String> {
    let mut chunk = star_rs::ReadAlignChunk {
        chunk_in: vec![Vec::new(); p.read_nends as usize],
        chunk_in_size_bytes_total: vec![0; p.read_nends as usize],
        ..Default::default()
    };
    let mut thread_chunks = star_rs::ThreadControl::default();
    let mut stats = star_rs::Stats::default();
    let mut readers: Vec<Box<dyn BufRead + Send>> = input
        .into_iter()
        .map(|v| Box::new(Cursor::new(v)) as Box<dyn BufRead + Send>)
        .collect();
    readalignchunk_processchunks_from_readers_l11_readalignchunk_processchunks(
        &mut chunk,
        p,
        &mut thread_chunks,
        &mut stats,
        0,
        &mut readers,
        |_ra| -1,
        None,
    )
}

#[test]
fn sam_input_keeps_attributes_verbatim_and_parses_file_markers() {
    // R3: attributes keep their tabs; R4: "FILE <n>" markers in SAM input
    let mut p = chunk_params(1);
    p.read_files_type_n = 10;
    let sam =
        b"@HD\tVN:1.4\nFILE 3\nr0\t16\t*\t0\t0\t*\t*\t0\t0\tAACG\tABCD\tRG:Z:x\tCO:Z:hello world\n"
            .to_vec();
    let result = run_chunks(&mut p, vec![sam]).unwrap();
    assert_eq!(p.read_files_index, 3);
    assert_eq!(
        String::from_utf8(result.chunk_inputs[0][0].clone()).unwrap(),
        "@r0 1 N 3\tRG:Z:x\tCO:Z:hello world\nCGTT\n+\nDCBA\n\n"
    );
}

#[test]
fn read_map_number_zero_maps_no_reads() {
    // R5
    let mut p = chunk_params(1);
    p.read_map_number = 0;
    let result = run_chunks(&mut p, vec![b"@r\nACGT\n+\nIIII\n".to_vec()]).unwrap();
    assert_eq!(p.i_read_all, 0);
    assert_eq!(result.chunks_read, 0);
}

#[test]
fn fasta_blank_crlf_line_inside_record_is_skipped() {
    // R8
    let mut p = chunk_params(1);
    let fa = b">r0\r\nACGT\r\n\r\nGGCC\r\n>r1\nTTTT\n".to_vec();
    let result = run_chunks(&mut p, vec![fa]).unwrap();
    assert_eq!(p.i_read_all, 2);
    assert_eq!(
        String::from_utf8(result.chunk_inputs[0][0].clone()).unwrap(),
        ">r0 1 N 0 \nACGTGGCC\n>r1 2 N 0 \nTTTT\n\n"
    );
}

#[test]
fn non_utf8_bytes_are_carried_through_chunking() {
    // R6: the chunker works on bytes
    let mut p = chunk_params(1);
    let fq = b"@r\xe9 1:N:0\nACGT\n+\nIIII\n".to_vec();
    let result = run_chunks(&mut p, vec![fq]).unwrap();
    assert_eq!(
        result.chunk_inputs[0][0],
        b"@r\xe9 1 N 0\nACGT\n+\nIIII\n\n".to_vec()
    );
}

#[test]
fn mate_files_with_different_read_counts_are_an_error() {
    // R12
    let r1 = b"@a\nAC\n+\nII\n@b\nAC\n+\nII\n".to_vec();
    let r2 = b"@a\nGT\n+\nII\n".to_vec();
    let mut p = chunk_params(2);
    let err = run_chunks(&mut p, vec![r1.clone(), r2.clone()])
        .err()
        .unwrap();
    assert!(err.contains("read files are not consistent"), "{err}");
    let mut p = chunk_params(2);
    let err = run_chunks(&mut p, vec![r2, r1]).err().unwrap();
    assert!(err.contains("read files are not consistent"), "{err}");
}

// ------------------------------------------------------------ readLoad

struct Loaded {
    status: Result<i32, String>,
    name: String,
    extra: String,
    seq: String,
}

fn load(record: &[u8]) -> Loaded {
    let p = Parameters::default();
    let mut cursor = Cursor::new(record.to_vec());
    let (mut l, mut lo) = (0, 0);
    let (mut name, mut seq, mut qual, mut extra) =
        (String::new(), String::new(), String::new(), String::new());
    let mut seq_num = Vec::new();
    let mut clip = vec![
        ClipMate {
            type_: -1,
            ..Default::default()
        },
        ClipMate {
            type_: -1,
            ..Default::default()
        },
    ];
    let (mut i_read_all, mut rfi, mut filt) = (0, 0, 0);
    let status = readload_l4_readload(
        &mut cursor,
        &p,
        &mut l,
        &mut lo,
        &mut name,
        &mut seq,
        &mut seq_num,
        &mut qual,
        &mut clip,
        &mut i_read_all,
        &mut rfi,
        &mut filt,
        &mut extra,
    );
    Loaded {
        status,
        name,
        extra,
        seq,
    }
}

#[test]
fn read_load_keeps_sam_attributes_verbatim() {
    let r = load(b"@r 1 N 0\tRG:Z:x\tCO:Z:a  b\nACGT\n+\nIIII\n");
    assert_eq!(r.status, Ok(2));
    assert_eq!(r.name, "@r");
    assert_eq!(r.extra, "RG:Z:x\tCO:Z:a  b");
}

#[test]
fn read_load_rejects_invalid_bytes_cleanly() {
    // R6 / R14 / R15: clean errors instead of panics
    let r = load(b"@r\xe9 1 N 0\nACGT\n+\nIIII\n");
    assert!(r.status.unwrap_err().contains("not valid UTF-8"));
    let r = load("@r 1 N 0\nAC\u{e9}T\n+\nIIIII\n".as_bytes());
    assert!(r.status.unwrap_err().contains("non-ASCII"));
    let r = load(b"@r 1 N 0\nACGT\n+\nIII\xff\n");
    assert!(r.status.unwrap_err().contains("non-ASCII"));
}

#[test]
fn read_load_accepts_a_read_of_max_length() {
    // R11 (upstream rejects exactly DEF_readSeqLengthMax bases)
    let seq = "A".repeat(DEF_READ_SEQ_LENGTH_MAX);
    let rec = format!("@r 1 N 0\n{seq}\n+\n{}\n", "I".repeat(seq.len()));
    let r = load(rec.as_bytes());
    assert_eq!(r.status, Ok(2));
    assert_eq!(r.seq.len(), DEF_READ_SEQ_LENGTH_MAX);
    let seq = "A".repeat(DEF_READ_SEQ_LENGTH_MAX + 1);
    let rec = format!("@r 1 N 0\n{seq}\n+\n{}\n", "I".repeat(seq.len()));
    assert!(load(rec.as_bytes()).status.unwrap_err().contains("Lread>="));
}

// ------------------------------------------------- R2 readFilter as char

#[test]
fn unmapped_fastx_prints_read_filter_as_char() {
    let mut out = vec![String::new()];
    readalign_outputalignments_l259_readalign_outreadsunmapped(
        "Fastx",
        1,
        1,
        &["@r".to_string()],
        b'Y' as i32,
        &[String::new()],
        &[false, false],
        &["ACGT".to_string()],
        2,
        &["IIII".to_string()],
        &mut out,
    );
    assert_eq!(out[0], "@r 0:Y: \nACGT\n+\nIIII\n");
}

// --------------------------------------------- R1 BySJout stage-2 buffers

#[test]
fn bysjout_held_read_buffers_start_empty() {
    let dir = tmp_dir("bysj");
    let p = Parameters {
        out_file_tmp: dir.to_string_lossy().to_string(),
        out_filter_type: "BySJout".to_string(),
        read_nends: 2,
        read_nmates: 2,
        ..Default::default()
    };
    let genome = star_rs::Genome::default();
    let chunk = readalignchunk_l5_readalignchunk_readalignchunk(&p, &genome, None, 0).unwrap();
    assert_eq!(
        chunk.chunk_out_filter_by_sjout_files,
        vec![String::new(), String::new()]
    );
}

// ------------------------------------------------- F19 opal OV / CR4

#[test]
fn opal_overlap_mode_uses_free_end_gaps() {
    // match +1, mismatch -1: query "AC" vs target "C" scores 1 in STAR's OV mode
    let score = vec![1, -1, -1, 1];
    let query = [0u8, 1u8];
    let target = [1u8];
    let db: Vec<&[u8]> = vec![&target];
    let mut results = vec![OpalSearchResult::default()];
    opal_l1553_opalinitsearchresult(&mut results[0]);
    let status = opal_l1437_opalsearchdatabase(
        &query,
        2,
        &db,
        1,
        &[1],
        2,
        2,
        &score,
        2,
        &mut results,
        OPAL_SEARCH_SCORE_END,
        OPAL_MODE_OV,
        OPAL_OVERFLOW_BUCKETS,
    );
    assert_eq!(status, 0);
    assert_eq!(results[0].score, 1);
    assert_eq!(results[0].end_location_query, 1);
    assert_eq!(results[0].end_location_target, 0);
}

#[test]
fn opal_overlap_mode_end_location_in_last_row() {
    // best score reached in the last row before the last column:
    // end location is (queryLength-1, bestColumn), not past the query
    let score = vec![1, -1, -1, 1];
    let query = [0u8, 0u8];
    let target = [0u8, 0u8, 1u8, 1u8];
    let db: Vec<&[u8]> = vec![&target];
    let mut results = vec![OpalSearchResult::default()];
    opal_l1553_opalinitsearchresult(&mut results[0]);
    opal_l1437_opalsearchdatabase(
        &query,
        2,
        &db,
        1,
        &[4],
        2,
        2,
        &score,
        2,
        &mut results,
        OPAL_SEARCH_SCORE_END,
        OPAL_MODE_OV,
        OPAL_OVERFLOW_BUCKETS,
    );
    assert_eq!(results[0].score, 2);
    assert_eq!(results[0].end_location_query, 1);
    assert_eq!(results[0].end_location_target, 1);
}

#[test]
fn cr4_clip_chunk_tolerates_malformed_last_record() {
    // R16: quality longer than sequence / missing newline: no error, no panic
    let mut clip_mate = ClipMate {
        type_: 10,
        ad_seq_num: vec![0; 25],
        cr4: Some(clipcr4_l3_clipcr4_clipcr4()),
        ..Default::default()
    };
    let mut chunk = b"@r1 1 N 0\nACGTACGT\n+\nIIIIIIIIIIIIIIIIIIII\n@r2 2 N 0\nACGT".to_vec();
    let len = chunk.len() as u64;
    clipmate_clipchunk_l7_clipmate_clipchunk(&mut clip_mate, &mut chunk, len).unwrap();
}

// ------------------------------------------------------ O4 SA tags

fn bam_record(
    refid: i32,
    pos: i32,
    flag: u16,
    mapq: u8,
    cigar: &[(u32, u32)],
    aux: &[u8],
) -> Vec<u8> {
    let name = b"r1\0";
    let l_seq = 2usize;
    let mut r = Vec::new();
    r.extend_from_slice(&0u32.to_le_bytes());
    r.extend_from_slice(&refid.to_le_bytes());
    r.extend_from_slice(&pos.to_le_bytes());
    r.push(name.len() as u8);
    r.push(mapq);
    r.extend_from_slice(&0u16.to_le_bytes());
    r.extend_from_slice(&(cigar.len() as u16).to_le_bytes());
    r.extend_from_slice(&flag.to_le_bytes());
    r.extend_from_slice(&(l_seq as u32).to_le_bytes());
    r.extend_from_slice(&(-1i32).to_le_bytes());
    r.extend_from_slice(&(-1i32).to_le_bytes());
    r.extend_from_slice(&0i32.to_le_bytes());
    r.extend_from_slice(name);
    for &(len, op) in cigar {
        r.extend_from_slice(&((len << 4) | op).to_le_bytes());
    }
    r.push(0x12);
    r.extend_from_slice(&[30, 30]);
    r.extend_from_slice(aux);
    let bs = (r.len() - 4) as u32;
    r[0..4].copy_from_slice(&bs.to_le_bytes());
    r
}

#[test]
fn within_bam_chimeric_records_get_sa_tags() {
    let rec_a = bam_record(0, 99, 0, 255, &[(40, 0), (40, 4)], b"NHC\x01NMC\x02");
    let rec_b = bam_record(1, 499, 0x10 | 0x800, 3, &[(40, 5), (40, 0)], b"NHC\x01");
    let chim = star_rs::ChimericBamOutputResult {
        chim_represent: 0,
        chim_type: 3,
        representative_request_index: 0,
        supplementary_request_index: 1,
        bam_requests: vec![Default::default(), Default::default()],
    };
    let recs = [rec_a.clone(), rec_b.clone()];
    let mut k = 0;
    let out = chimericalign_chimericbamoutput_records(
        &chim,
        &["chr1".to_string(), "chr2".to_string()],
        |_req| {
            let rec = recs[k].clone();
            k += 1;
            Ok(star_rs::AlignBamResult {
                n_lines: 1,
                record_sizes: [rec.len() as u32, 0],
                records: [rec, Vec::new()],
                ..Default::default()
            })
        },
    )
    .unwrap();
    assert_eq!(out.len(), 2);
    let sa_a = b"SAZchr2,500,-,40H40M,3,0;\0";
    let sa_b = b"SAZchr1,100,+,40M40S,255,2;\0";
    assert_eq!(&out[0][rec_a.len()..], &sa_a[..]);
    assert_eq!(&out[1][rec_b.len()..], &sa_b[..]);
    let bs0 = u32::from_le_bytes(out[0][0..4].try_into().unwrap()) as usize;
    assert_eq!(bs0, out[0].len() - 4);
}

// ------------------------------------- parity with STAR (binary-level)

fn original_star_bin() -> Option<PathBuf> {
    let manifest_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    let p = match std::env::var("STAR_RS_ORIGINAL_STAR") {
        Ok(p) => PathBuf::from(p),
        Err(_) => manifest_dir.join(if cfg!(target_os = "macos") {
            "STAR/bin/MacOSX_x86_64/STAR"
        } else {
            "STAR/bin/Linux_x86_64_static/STAR"
        }),
    };
    p.exists().then_some(p)
}

/// Deterministic pseudo-random genome of `n` bases.
fn synthetic_genome(n: usize) -> Vec<u8> {
    let mut x: u64 = 0x9e3779b97f4a7c15;
    (0..n)
        .map(|_| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            b"ACGT"[(x % 4) as usize]
        })
        .collect()
}

struct Fixture {
    dir: PathBuf,
    genome_dir: PathBuf,
    genome: Vec<u8>,
}

fn fixture(label: &str, star: &Path) -> Fixture {
    let dir = tmp_dir(label);
    let mut genome = synthetic_genome(20_000);
    // a GT..AG intron at [3000, 3300)
    genome[3000..3002].copy_from_slice(b"GT");
    genome[3298..3300].copy_from_slice(b"AG");
    let fa = dir.join("g.fa");
    let mut text = b">chr1\n".to_vec();
    for line in genome.chunks(60) {
        text.extend_from_slice(line);
        text.push(b'\n');
    }
    std::fs::write(&fa, text).unwrap();
    let genome_dir = dir.join("genome");
    std::fs::create_dir_all(&genome_dir).unwrap();
    let out = Command::new(star)
        .args(["--runMode", "genomeGenerate", "--genomeDir"])
        .arg(&genome_dir)
        .arg("--genomeFastaFiles")
        .arg(&fa)
        .args(["--genomeSAindexNbases", "5", "--outFileNamePrefix"])
        .arg(dir.join("gen_"))
        .current_dir(&dir)
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    Fixture {
        dir,
        genome_dir,
        genome,
    }
}

fn fastq(records: &[(String, Vec<u8>)]) -> Vec<u8> {
    let mut out = Vec::new();
    for (name, seq) in records {
        out.extend_from_slice(format!("@{name}\n").as_bytes());
        out.extend_from_slice(seq);
        out.extend_from_slice(b"\n+\n");
        out.extend(std::iter::repeat_n(b'I', seq.len()));
        out.push(b'\n');
    }
    out
}

fn run_both(fx: &Fixture, star: &Path, label: &str, args: &[&str]) -> (PathBuf, PathBuf) {
    let c = fx.dir.join(format!("{label}_c/"));
    let r = fx.dir.join(format!("{label}_r/"));
    std::fs::create_dir_all(&c).unwrap();
    std::fs::create_dir_all(&r).unwrap();
    let out = Command::new(star)
        .arg("--genomeDir")
        .arg(&fx.genome_dir)
        .args(args)
        .arg("--outFileNamePrefix")
        .arg(&c)
        .current_dir(&fx.dir)
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "STAR: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    let mut rargs = vec![
        "STAR".to_string(),
        "--genomeDir".to_string(),
        fx.genome_dir.to_string_lossy().to_string(),
    ];
    rargs.extend(args.iter().map(|s| s.to_string()));
    rargs.push("--outFileNamePrefix".to_string());
    rargs.push(r.to_string_lossy().to_string());
    let result = star_rs::cli::run_cli(&rargs).unwrap();
    assert_eq!(result.exit_code, 0);
    (c, r)
}

fn sam_body(path: &Path) -> String {
    std::fs::read_to_string(path)
        .unwrap()
        .lines()
        .filter(|l| !l.starts_with('@'))
        .map(|l| format!("{l}\n"))
        .collect()
}

#[test]
fn parity_bysjout_streaming_sam_pe_and_cr4() {
    let Some(star) = original_star_bin() else {
        eprintln!("skipping: original STAR binary absent");
        return;
    };
    let fx = fixture("parity", &star);
    let g = &fx.genome;
    let rc = |s: &[u8]| -> Vec<u8> {
        s.iter()
            .rev()
            .map(|b| match b {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                _ => b'A',
            })
            .collect()
    };
    // linear and spliced (novel junction) reads; header with Y filter flag
    let mut reads = Vec::new();
    for i in 0..10usize {
        let a = 5000 + 700 * i;
        reads.push((format!("lin{i} 1:N:0:AAA"), g[a..a + 50].to_vec()));
    }
    for i in 0..4usize {
        let mut s = g[2970 + i..3000].to_vec();
        s.extend_from_slice(&g[3300..3330 + i]);
        reads.push((format!("sp{i} 1:Y:0:AAA"), s));
    }
    let fq = fx.dir.join("r.fq");
    std::fs::write(&fq, fastq(&reads)).unwrap();
    let fqs = fq.to_str().unwrap();

    // R1/R2: BySJout keeps and re-maps held reads, with the QC-fail flag
    let (c, r) = run_both(
        &fx,
        &star,
        "bysj",
        &["--readFilesIn", fqs, "--outFilterType", "BySJout"],
    );
    let bysj_sam = sam_body(&c.join("Aligned.out.sam"));
    assert!(
        bysj_sam
            .lines()
            .any(|l| l.starts_with("sp0\t512\t") && l.contains("N"))
    );
    assert!(!std::fs::read(c.join("SJ.out.tab")).unwrap().is_empty());
    assert_eq!(
        sam_body(&r.join("Aligned.out.sam")),
        sam_body(&c.join("Aligned.out.sam"))
    );
    assert_eq!(
        std::fs::read(r.join("SJ.out.tab")).unwrap(),
        std::fs::read(c.join("SJ.out.tab")).unwrap()
    );

    // R7/F17: comma-separated gz + plain list (built-in streaming cat), and
    // readFilesCommand with shell syntax through a pipe
    let gz = fx.dir.join("r.fq.gz");
    std::fs::write(&gz, gzip_bytes(&std::fs::read(&fq).unwrap())).unwrap();
    let (c, r) = run_both(
        &fx,
        &star,
        "cmd",
        &[
            "--readFilesIn",
            &format!("{},{}", gz.display(), fqs),
            "--readFilesCommand",
            "gzip -cdf",
        ],
    );
    assert_eq!(
        sam_body(&r.join("Aligned.out.sam")),
        sam_body(&c.join("Aligned.out.sam"))
    );
    let rr = fx.dir.join("multi_r/");
    let args = vec![
        "STAR".to_string(),
        "--genomeDir".to_string(),
        fx.genome_dir.to_string_lossy().to_string(),
        "--readFilesIn".to_string(),
        format!("{},{}", gz.display(), fqs),
        "--outFileNamePrefix".to_string(),
        rr.to_string_lossy().to_string(),
    ];
    star_rs::cli::run_cli(&args).unwrap();
    assert_eq!(
        sam_body(&rr.join("Aligned.out.sam")),
        sam_body(&c.join("Aligned.out.sam"))
    );

    // R3/R4: SAM PE input (directly and via readFilesCommand) with tab-separated attributes
    let mut sam = String::new();
    for i in 0..5usize {
        let a = 8000 + 900 * i;
        let m1 = String::from_utf8(g[a..a + 50].to_vec()).unwrap();
        let m2 = String::from_utf8(rc(&g[a + 150..a + 200])).unwrap();
        let q = "I".repeat(50);
        sam.push_str(&format!(
            "p{i}\t77\t*\t0\t0\t*\t*\t0\t0\t{m1}\t{q}\tRG:Z:x\tCO:Z:hello\n"
        ));
        sam.push_str(&format!(
            "p{i}\t141\t*\t0\t0\t*\t*\t0\t0\t{m2}\t{q}\tRG:Z:x\tCO:Z:hello\n"
        ));
    }
    let samf = fx.dir.join("in.sam");
    std::fs::write(&samf, sam).unwrap();
    let samfs = samf.to_str().unwrap();
    for (label, extra) in [
        ("sampe", vec![]),
        ("sampe_cmd", vec!["--readFilesCommand", "cat"]),
    ] {
        let mut args = vec!["--readFilesIn", samfs, "--readFilesType", "SAM", "PE"];
        args.extend(extra);
        let (c, r) = run_both(&fx, &star, label, &args);
        assert_eq!(
            sam_body(&r.join("Aligned.out.sam")),
            sam_body(&c.join("Aligned.out.sam"))
        );
    }

    // F19: CellRanger4 5' adapter clipping (opal OV mode)
    let tso = b"AAGCAGTGGTATCAACGCAGAGTACATGGG";
    let mut cr4 = Vec::new();
    for i in 0..31usize {
        let a = 1000 + 400 * i;
        let mut s = tso[tso.len() - i..].to_vec();
        s.extend_from_slice(&g[a..a + 50]);
        cr4.push((format!("t{i}"), s));
    }
    let cr4f = fx.dir.join("cr4.fq");
    std::fs::write(&cr4f, fastq(&cr4)).unwrap();
    let (c, r) = run_both(
        &fx,
        &star,
        "cr4",
        &[
            "--readFilesIn",
            cr4f.to_str().unwrap(),
            "--clipAdapterType",
            "CellRanger4",
        ],
    );
    assert_eq!(
        sam_body(&r.join("Aligned.out.sam")),
        sam_body(&c.join("Aligned.out.sam"))
    );
}
