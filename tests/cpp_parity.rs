use star_rs::cli::run_cli;
use std::path::{Path, PathBuf};
use std::process::Command;

fn unique_temp_dir(label: &str) -> PathBuf {
    let unique = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap()
        .as_nanos();
    std::env::temp_dir().join(format!("star_rs_{label}_{}_{}", std::process::id(), unique))
}

/// Locate the original STAR binary: `STAR_RS_ORIGINAL_STAR` if set, otherwise the
/// vendored prebuilt binary matching the host OS.
fn original_star_bin(manifest_dir: &Path) -> PathBuf {
    if let Ok(p) = std::env::var("STAR_RS_ORIGINAL_STAR") {
        return PathBuf::from(p);
    }
    let rel = if cfg!(target_os = "macos") {
        "STAR/bin/MacOSX_x86_64/STAR"
    } else {
        "STAR/bin/Linux_x86_64_static/STAR"
    };
    manifest_dir.join(rel)
}

fn run_original_star(star_bin: &Path, args: &[String]) {
    let run_dir = unique_temp_dir("original_star_cwd");
    std::fs::create_dir_all(&run_dir).unwrap();
    let output = Command::new(star_bin)
        .args(args)
        .current_dir(&run_dir)
        .output()
        .expect("failed to run original STAR binary");
    let _ = std::fs::remove_dir_all(&run_dir);
    assert!(
        output.status.success(),
        "original STAR failed\nstatus: {}\nstdout:\n{}\nstderr:\n{}",
        output.status,
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    );
}

fn sam_records(sam: &str) -> Vec<String> {
    sam.lines()
        .filter(|line| !line.starts_with('@'))
        .filter(|line| !line.as_bytes().iter().all(|b| *b == 0))
        .map(ToString::to_string)
        .collect()
}

fn sam_core_fields(sam: &str) -> Vec<String> {
    sam_records(sam)
        .into_iter()
        .map(|line| {
            let fields = line.split('\t').collect::<Vec<_>>();
            [
                fields.first().copied().unwrap_or_default(),
                fields.get(1).copied().unwrap_or_default(),
                fields.get(2).copied().unwrap_or_default(),
                fields.get(3).copied().unwrap_or_default(),
                fields.get(4).copied().unwrap_or_default(),
                fields.get(5).copied().unwrap_or_default(),
                fields.get(9).copied().unwrap_or_default(),
            ]
            .join("\t")
        })
        .collect()
}

fn assert_vec_eq_with_context(label: &str, left: &[String], right: &[String]) {
    if left == right {
        return;
    }
    let first_diff = left
        .iter()
        .zip(right.iter())
        .position(|(left, right)| left != right);
    match first_diff {
        Some(index) => panic!(
            "{label} differs at record {index}\nleft:  {}\nright: {}",
            left[index], right[index]
        ),
        None => panic!(
            "{label} length differs: left={} right={}",
            left.len(),
            right.len()
        ),
    }
}

fn log_final_value(log: &str, key: &str) -> Option<String> {
    log.lines().find_map(|line| {
        let (left, right) = line.split_once('|')?;
        (left.trim() == key).then(|| right.trim().to_string())
    })
}

fn log_final_usize(log: &str, key: &str) -> usize {
    log_final_value(log, key)
        .unwrap_or_else(|| panic!("{key} is missing from Log.final.out"))
        .parse()
        .unwrap_or_else(|err| panic!("{key} is not an integer: {err}"))
}

fn spliced_sam_record_count(sam: &str) -> usize {
    sam_records(sam)
        .into_iter()
        .filter(|line| {
            line.split('\t')
                .nth(5)
                .is_some_and(|cigar| cigar.contains('N'))
        })
        .count()
}

const TWENTY_READ_GENOME: &str = concat!(
    ">chr1\n",
    "TAGGCGTCGATGCCGATCCCACGGATGATAACCGATACTCGACATCCGTCACGACCGGCTGAAATATCAGCATAATGTCGACATCGCCCCGCAACATCAGTATTCCCAGGCTCCCTTGAATCCCCGGCAGTAGAACGAGTGTGTGGTTAGTACGCAAAACTTCGGCGGTAGGATCCACGCGTCACAAGTGACATCCGGCGAAACTACGCTTTAGATGAGTTAGGTGCTAATAACAAGCATTTATCCGCTCTCCCCTACAAAAGCCGCTGTTCTAAGCTTATTAGCTGTACCTGCAGATGCGATGCGCACGAACCGCCGGACTTTTGGATTCTAAAGGTTTATATCATCAGCGCTCGGGTAGCTAGTTCGGCTTATGCTTCGTGCTGACCAATCGACCAAGGCGGGGTAATTGCGACGACCCGCGGAACCACAACTTTACCCTAGACAAGCGGCGCGTAGCGTCCTATCGCCGGGAGTCTAACTCAAATCATATGGCCCATCGCAGTGCGTGAGTTTTATTCAGCCCACCCCAACAAGAGATCGAAATAGTAATCTGTCTCTCTGCTATGATGAGACAATGTCCGTACACTCACTACTTGTTGTACAGTAGATATTCAACCTTAGTGGTTGGTACCTTAGGGTGGGCGAATTTTCTCCGTGTTAAGTACACGACAGTCCGGGTCCTACCCTCATCCTGCGAACCAAGTGGCTATCTCACCGAAGCGCTAGGTGAGAGCAACCGGTTAAAAGCTGAACGCCTCTGCTGCGCTTTGCTACTCAGGTAGTGTAGGCAAGCCCGTATAGTATAACACGACCCATCGTGAAGGTAGACGGAGGATTTAAAATGAGTAGTAGAGACTAGGGGATCATGCAACGTATTGAAAAACCACCCGGACATGA\n",
    ">chr2\n",
    "TCGTCTACTTGTCTGGTTAAGAGGGCTTGATGGTAGTGCGCCCGAGCCTCGATGAATTACGCGCGCTCAGAACCAACGGAAAGTCTGTTGTCCATTGTTAAGGGACTTTCAAGTTTCCGTGATAGACTAGCGCAAGGCTAGGCCGTCGGCATAAACGTGGGATTCCCGACGTTAACAGTACTAAACATAGGAGACAATTCAATATGGCATGTATAGCGACTCATGGTTGGCACCGGACCGTCTGAAAATGATGACATGAAGACCGCTATCCGACTCCCCATCTCCAATGGCCCTTGTGTAGGCGCGTCTACGCCCTAGACGCTGTAGTTCTGTAAAAGCAGATCAACCTCCGGCAAGCTGTCCATGCTTGCCTGTGAGCGAAATGCAACTTTAGACGCTTCGGTAGAGATTCCGAGAGCGAGAGGTGATAAGTAAATTGCTCTGCTGATAAGTCAAGCAGTATTTTATCAGCACGTTATTATATCATCCTAGTAAATGGAGCGGGCCAGTTAGCGTCGCAGATAGCAGAACATAACTTGGATAGAAGTGCTGCGTCGCGACGGGGGTGTGAATGTGCCGTACTTCCTCTGACAATGGTAGTTCGACGTGCCCTGAGATATAGAATATAAGTTTCCCGTGCAACTAACGGAACCGAGAGAGAAAGTTAAAATGGGCCGTGCAGGCATAGTATTGGCGGGAC\n",
);

const TWENTY_READ_FASTQ: &str = concat!(
    "@r0_36\nAGAAGTGCTGCGTCGCGACCGGGGTGTGAATGTGAC\n+\nFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF\n",
    "@r1_36\nAAGAGGGCTTGATGGTAGTGCGCCCGAGCCTCGATG\n+\nFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF\n",
    "@r2_30\nAGGCGCGTCTACGCCCTAGACGCTGTAGTT\n+\nFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF\n",
    "@r3_75\nTCTACGCCCTAGACGCTGTAGTTCTGTAAAAGCAGATCAACCTCCGGCACGCTGTCCATGCTTGCCTGTGAGCGA\n+\nFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF\n",
    "@r4_75\nCTAATAACAAGCATTTATCCGCTCTCCCCTACACAAGCCGCTGTTCTAAGCTTATTAGTTGTACCTGCAGATGCG\n+\nFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF\n",
    "@r5_75\nGTAGAGATTCCGAGAGCAAGAGGTGATCGGTAAATTGCTCTGCTGATAAGTCAAGGAGTATTTTATCAGCACGTT\n+\nFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF\n",
    "@r6_60\nGATGCGCACGAACCGCTGGACTTTTGGATTCTAAAGGTTTATATAATCAGCGCTCGGGTA\n+\nFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF\n",
    "@r7_30\nAGTTCGGCATATGCTTCGTGCTGACCAATC\n+\nFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF\n",
    "@r8_30\nGATCAACCTCCGGCAAGCTCTCCATGCTTG\n+\nFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF\n",
    "@r9_30\nTGGTAATTGCGACGACCCGCGGAACCACAA\n+\nFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF\n",
    "@r10_45\nCCTGCGAAACTACGCTTTAGATGAGTTAGGTGCTAATGACAAGCA\n+\nFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF\n",
    "@r11_75\nCGGACTTTTGGATTCTAAAGGTTTATATCATCGGCGCTCGAGTAGCTAGTTCGGCTTATGCTTCGTGCTGACCAA\n+\nFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF\n",
    "@r12_30\nTCGCAGATAGCAGAACATAACTTGGATAGA\n+\nFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF\n",
    "@r13_30\nATGGCCCATCGCAGTGCGTGAGTTTTATTG\n+\nFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF\n",
    "@r14_30\nATTCTAAAGGTTTATATCATCAGCGCTCGA\n+\nFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF\n",
    "@r15_60\nCTAGTTCGGCTTATGCTTCGGGCTGACCAATCGACCAAGGCGGGGTATTTGCAACGAACC\n+\nFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF\n",
    "@r16_45\nCAACCTACGGCAAGCTGTCCATGCTTGCCTGTGAGCGAAATGCAC\n+\nFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF\n",
    "@r17_45\nCGGACCGTCTGAAAATGATGACATGAAGACCGCTATCCGACTCCC\n+\nFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF\n",
    "@r18_75\nGCTTTAGATGAGTTGGGTGCTATTAACAAGCATTTATCCGCTCTCCCCTACAAAAGCCGCTGTTCTAAGCTTATT\n+\nFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF\n",
    "@r19_30\nCGCCCCGCAACATCAGTATTCTCAGGCTCC\n+\nFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF\n",
);

#[test]
fn rust_matches_original_star_on_twenty_read_window_stress_fixture() {
    let manifest_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    let star_bin = original_star_bin(&manifest_dir);
    if !star_bin.exists() {
        eprintln!(
            "skipping original STAR parity test: {} is absent",
            star_bin.display()
        );
        return;
    }

    let dir = unique_temp_dir("cpp_parity_twenty_read_stress");
    let genome_dir = dir.join("genome");
    let cpp_prefix = dir.join("cpp/");
    let rust_prefix = dir.join("rust/");
    std::fs::create_dir_all(&genome_dir).unwrap();

    let fasta = dir.join("genome.fa");
    let reads = dir.join("reads.fq");
    std::fs::write(&fasta, TWENTY_READ_GENOME).unwrap();
    std::fs::write(&reads, TWENTY_READ_FASTQ).unwrap();

    run_original_star(
        &star_bin,
        &[
            "--runMode".to_string(),
            "genomeGenerate".to_string(),
            "--genomeDir".to_string(),
            genome_dir.to_string_lossy().to_string(),
            "--genomeFastaFiles".to_string(),
            fasta.to_string_lossy().to_string(),
            "--genomeSAindexNbases".to_string(),
            "3".to_string(),
            "--genomeChrBinNbits".to_string(),
            "5".to_string(),
            "--limitGenomeGenerateRAM".to_string(),
            "1000000".to_string(),
        ],
    );

    let align_args = [
        "--genomeDir",
        genome_dir.to_str().unwrap(),
        "--readFilesIn",
        reads.to_str().unwrap(),
        "--outSAMtype",
        "SAM",
        "--seedSplitMin",
        "12",
        "--seedMapMin",
        "5",
        "--outFilterMatchNmin",
        "0",
        "--outFilterScoreMin",
        "0",
        "--outFilterMultimapNmax",
        "20",
        "--outSAMmultNmax",
        "20",
    ];

    run_original_star(
        &star_bin,
        &[
            align_args.iter().map(|s| s.to_string()).collect::<Vec<_>>(),
            vec![
                "--outFileNamePrefix".to_string(),
                cpp_prefix.to_string_lossy().to_string(),
            ],
        ]
        .concat(),
    );
    let rust_result = run_cli(
        &[
            vec![
                "STAR".to_string(),
                "--outFileNamePrefix".to_string(),
                rust_prefix.to_string_lossy().to_string(),
            ],
            align_args.iter().map(|s| s.to_string()).collect::<Vec<_>>(),
        ]
        .concat(),
    )
    .unwrap();
    assert_eq!(rust_result.exit_code, 0);
    assert_eq!(rust_result.stats_all.read_n, 20);
    assert_eq!(rust_result.stats_all.mapped_reads_u, 20);
    assert_eq!(rust_result.stats_all.unmapped_other, 0);

    let cpp_sam = std::fs::read_to_string(dir.join("cpp/Aligned.out.sam")).unwrap();
    let rust_sam = std::fs::read_to_string(dir.join("rust/Aligned.out.sam")).unwrap();
    assert_vec_eq_with_context(
        "twenty-read SAM core fields",
        &sam_core_fields(&cpp_sam),
        &sam_core_fields(&rust_sam),
    );

    let cpp_log = std::fs::read_to_string(dir.join("cpp/Log.final.out")).unwrap();
    let rust_log = std::fs::read_to_string(dir.join("rust/Log.final.out")).unwrap();
    for key in [
        "Number of input reads",
        "Uniquely mapped reads number",
        "Number of reads mapped to multiple loci",
        "Number of reads unmapped: other",
    ] {
        assert_eq!(
            log_final_value(&cpp_log, key),
            log_final_value(&rust_log, key),
            "{key} differs"
        );
    }

    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn real_world_conformance_from_env_matches_original_star_core_sam_fields() {
    let Ok(fasta) = std::env::var("STAR_RS_REAL_FASTA") else {
        eprintln!("skipping real-world conformance: STAR_RS_REAL_FASTA is unset");
        return;
    };
    let Ok(reads) = std::env::var("STAR_RS_REAL_FASTQ") else {
        eprintln!("skipping real-world conformance: STAR_RS_REAL_FASTQ is unset");
        return;
    };
    let manifest_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    let star_bin = original_star_bin(&manifest_dir);
    if !star_bin.exists() {
        eprintln!(
            "skipping real-world conformance: {} is absent",
            star_bin.display()
        );
        return;
    }

    let dir = unique_temp_dir("real_world_conformance");
    let cpp_genome_dir = dir.join("cpp_genome");
    let rust_genome_dir = dir.join("rust_genome");
    let cpp_prefix = dir.join("cpp/");
    let rust_prefix = dir.join("rust/");
    std::fs::create_dir_all(&cpp_genome_dir).unwrap();
    std::fs::create_dir_all(&rust_genome_dir).unwrap();

    let genome_sa_index_nbases =
        std::env::var("STAR_RS_REAL_GENOME_SA_INDEX_NBASES").unwrap_or_else(|_| "3".to_string());
    let genome_chr_bin_nbits =
        std::env::var("STAR_RS_REAL_GENOME_CHR_BIN_NBITS").unwrap_or_else(|_| "5".to_string());
    let read_limit = std::env::var("STAR_RS_REAL_READ_LIMIT").unwrap_or_else(|_| "100".to_string());
    let limit_ram =
        std::env::var("STAR_RS_REAL_LIMIT_GENOME_RAM").unwrap_or_else(|_| "100000000".to_string());
    let gtf = std::env::var("STAR_RS_REAL_GTF").ok();
    let sjdb_overhang =
        std::env::var("STAR_RS_REAL_SJDB_OVERHANG").unwrap_or_else(|_| "50".to_string());
    let min_splices = std::env::var("STAR_RS_REAL_MIN_SPLICES")
        .unwrap_or_else(|_| "1".to_string())
        .parse::<usize>()
        .expect("STAR_RS_REAL_MIN_SPLICES must be an integer");

    let mut generate_args = vec![
        "--runMode",
        "genomeGenerate",
        "--genomeFastaFiles",
        &fasta,
        "--genomeSAindexNbases",
        &genome_sa_index_nbases,
        "--genomeChrBinNbits",
        &genome_chr_bin_nbits,
        "--limitGenomeGenerateRAM",
        &limit_ram,
    ];
    if let Some(gtf) = gtf.as_deref() {
        generate_args.extend(["--sjdbGTFfile", gtf, "--sjdbOverhang", &sjdb_overhang]);
    }
    run_original_star(
        &star_bin,
        &[
            generate_args
                .iter()
                .map(|s| s.to_string())
                .collect::<Vec<_>>(),
            vec![
                "--genomeDir".to_string(),
                cpp_genome_dir.to_string_lossy().to_string(),
            ],
        ]
        .concat(),
    );
    run_cli(
        &[
            vec![
                "STAR".to_string(),
                "--genomeDir".to_string(),
                rust_genome_dir.to_string_lossy().to_string(),
            ],
            generate_args
                .iter()
                .map(|s| s.to_string())
                .collect::<Vec<_>>(),
        ]
        .concat(),
    )
    .unwrap();

    let align_args = vec![
        "--readFilesIn",
        &reads,
        "--outSAMtype",
        "SAM",
        "--readMapNumber",
        &read_limit,
        "--outFilterMatchNmin",
        "0",
        "--outFilterScoreMin",
        "0",
    ];
    run_original_star(
        &star_bin,
        &[
            vec![
                "--genomeDir".to_string(),
                cpp_genome_dir.to_string_lossy().to_string(),
                "--outFileNamePrefix".to_string(),
                cpp_prefix.to_string_lossy().to_string(),
            ],
            align_args.iter().map(|s| s.to_string()).collect::<Vec<_>>(),
        ]
        .concat(),
    );
    let rust_result = run_cli(
        &[
            vec![
                "STAR".to_string(),
                "--genomeDir".to_string(),
                rust_genome_dir.to_string_lossy().to_string(),
                "--outFileNamePrefix".to_string(),
                rust_prefix.to_string_lossy().to_string(),
            ],
            align_args.iter().map(|s| s.to_string()).collect::<Vec<_>>(),
        ]
        .concat(),
    )
    .unwrap();
    assert_eq!(rust_result.exit_code, 0);

    let cpp_sam = std::fs::read_to_string(dir.join("cpp/Aligned.out.sam")).unwrap();
    let rust_sam = std::fs::read_to_string(dir.join("rust/Aligned.out.sam")).unwrap();
    assert_vec_eq_with_context(
        "real-world SAM core fields",
        &sam_core_fields(&cpp_sam),
        &sam_core_fields(&rust_sam),
    );

    let cpp_sj = std::fs::read_to_string(dir.join("cpp/SJ.out.tab")).unwrap();
    let rust_sj = std::fs::read_to_string(dir.join("rust/SJ.out.tab")).unwrap();
    assert_eq!(cpp_sj, rust_sj);

    let cpp_log = std::fs::read_to_string(dir.join("cpp/Log.final.out")).unwrap();
    let rust_log = std::fs::read_to_string(dir.join("rust/Log.final.out")).unwrap();
    for key in [
        "Number of splices: Total",
        "Number of splices: Annotated (sjdb)",
        "Number of splices: GT/AG",
        "Number of splices: GC/AG",
        "Number of splices: AT/AC",
        "Number of splices: Non-canonical",
    ] {
        assert_eq!(
            log_final_value(&cpp_log, key),
            log_final_value(&rust_log, key),
            "{key} differs"
        );
    }
    let cpp_splices = log_final_usize(&cpp_log, "Number of splices: Total");
    assert!(
        cpp_splices >= min_splices,
        "real-world conformance fixture did not exercise enough splicing: observed {cpp_splices}, required {min_splices}. Re-run tools/prepare_yeast_conformance.sh with splice enrichment enabled or set STAR_RS_REAL_MIN_SPLICES=0 for non-splice smoke data."
    );
    if min_splices > 0 {
        assert!(
            spliced_sam_record_count(&cpp_sam) > 0,
            "real-world conformance fixture produced splice counts but no SAM records with N CIGARs"
        );
        assert_eq!(
            spliced_sam_record_count(&cpp_sam),
            spliced_sam_record_count(&rust_sam),
            "spliced SAM record count differs"
        );
    }

    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn rust_matches_original_star_on_cpp_generated_unique_read() {
    let manifest_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    let star_bin = original_star_bin(&manifest_dir);
    if !star_bin.exists() {
        eprintln!(
            "skipping original STAR parity test: {} is absent",
            star_bin.display()
        );
        return;
    }

    let dir = unique_temp_dir("cpp_parity_unique");
    let cpp_genome_dir = dir.join("cpp_genome");
    let rust_genome_dir = dir.join("rust_genome");
    let cpp_prefix = dir.join("cpp/");
    let rust_prefix = dir.join("rust/");
    std::fs::create_dir_all(&cpp_genome_dir).unwrap();
    std::fs::create_dir_all(&rust_genome_dir).unwrap();

    let seq = "ACGTTGCAACGTTGCAACGTTGCAACGTTGCAACGTTGCAACGTTGCA";
    let fasta = dir.join("tiny.fa");
    let reads = dir.join("reads.fq");
    std::fs::write(&fasta, format!(">chr1\n{seq}\n")).unwrap();
    std::fs::write(
        &reads,
        format!("@r1\n{seq}\n+\n{}\n", "F".repeat(seq.len())),
    )
    .unwrap();

    run_original_star(
        &star_bin,
        &[
            "--runMode".to_string(),
            "genomeGenerate".to_string(),
            "--genomeDir".to_string(),
            cpp_genome_dir.to_string_lossy().to_string(),
            "--genomeFastaFiles".to_string(),
            fasta.to_string_lossy().to_string(),
            "--genomeSAindexNbases".to_string(),
            "2".to_string(),
            "--genomeChrBinNbits".to_string(),
            "4".to_string(),
            "--limitGenomeGenerateRAM".to_string(),
            "1000000".to_string(),
        ],
    );
    run_cli(&[
        "STAR".to_string(),
        "--runMode".to_string(),
        "genomeGenerate".to_string(),
        "--genomeDir".to_string(),
        rust_genome_dir.to_string_lossy().to_string(),
        "--genomeFastaFiles".to_string(),
        fasta.to_string_lossy().to_string(),
        "--genomeSAindexNbases".to_string(),
        "2".to_string(),
        "--genomeChrBinNbits".to_string(),
        "4".to_string(),
        "--limitGenomeGenerateRAM".to_string(),
        "1000000".to_string(),
    ])
    .unwrap();

    for index_file in [
        "Genome",
        "SA",
        "SAindex",
        "chrName.txt",
        "chrLength.txt",
        "chrStart.txt",
    ] {
        assert_eq!(
            std::fs::read(cpp_genome_dir.join(index_file)).unwrap(),
            std::fs::read(rust_genome_dir.join(index_file)).unwrap(),
            "{index_file} differs between original STAR and Rust genomeGenerate"
        );
    }

    let cpp_align_args = [
        "--genomeDir",
        cpp_genome_dir.to_str().unwrap(),
        "--readFilesIn",
        reads.to_str().unwrap(),
        "--outSAMtype",
        "SAM",
        "--seedSplitMin",
        "12",
        "--seedMapMin",
        "5",
        "--outFilterMatchNmin",
        "20",
        "--outFilterScoreMin",
        "20",
    ];
    let rust_align_args = [
        "--genomeDir",
        rust_genome_dir.to_str().unwrap(),
        "--readFilesIn",
        reads.to_str().unwrap(),
        "--outSAMtype",
        "SAM",
        "--seedSplitMin",
        "12",
        "--seedMapMin",
        "5",
        "--outFilterMatchNmin",
        "20",
        "--outFilterScoreMin",
        "20",
    ];

    run_original_star(
        &star_bin,
        &[
            cpp_align_args
                .iter()
                .map(|s| s.to_string())
                .collect::<Vec<_>>(),
            vec![
                "--outFileNamePrefix".to_string(),
                cpp_prefix.to_string_lossy().to_string(),
            ],
        ]
        .concat(),
    );

    let rust_result = run_cli(
        &[
            vec![
                "STAR".to_string(),
                "--outFileNamePrefix".to_string(),
                rust_prefix.to_string_lossy().to_string(),
            ],
            rust_align_args
                .iter()
                .map(|s| s.to_string())
                .collect::<Vec<_>>(),
        ]
        .concat(),
    )
    .unwrap();
    assert_eq!(rust_result.exit_code, 0);
    assert_eq!(rust_result.stats_all.read_n, 1);
    assert_eq!(rust_result.stats_all.mapped_reads_u, 1);

    let cpp_sam = std::fs::read_to_string(dir.join("cpp/Aligned.out.sam")).unwrap();
    let rust_sam = std::fs::read_to_string(dir.join("rust/Aligned.out.sam")).unwrap();
    assert_eq!(sam_records(&cpp_sam), sam_records(&rust_sam));

    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn rust_matches_original_star_too_many_paired_repeated_read() {
    let manifest_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    let star_bin = original_star_bin(&manifest_dir);
    if !star_bin.exists() {
        eprintln!(
            "skipping original STAR parity test: {} is absent",
            star_bin.display()
        );
        return;
    }

    let dir = unique_temp_dir("cpp_parity_paired_too_many");
    let genome_dir = dir.join("genome");
    let cpp_prefix = dir.join("cpp/");
    let rust_prefix = dir.join("rust/");
    std::fs::create_dir_all(&genome_dir).unwrap();

    let fasta = dir.join("tiny.fa");
    let reads_1 = dir.join("reads_1.fq");
    let reads_2 = dir.join("reads_2.fq");
    std::fs::write(&fasta, ">chr1\nACGTACGTACGTACGTACGTACGTACGTACGT\n").unwrap();
    std::fs::write(&reads_1, "@pair1/1\nACGTACGT\n+\nFFFFFFFF\n").unwrap();
    std::fs::write(&reads_2, "@pair1/2\nACGTACGT\n+\nFFFFFFFF\n").unwrap();

    run_original_star(
        &star_bin,
        &[
            "--runMode".to_string(),
            "genomeGenerate".to_string(),
            "--genomeDir".to_string(),
            genome_dir.to_string_lossy().to_string(),
            "--genomeFastaFiles".to_string(),
            fasta.to_string_lossy().to_string(),
            "--genomeSAindexNbases".to_string(),
            "1".to_string(),
            "--genomeChrBinNbits".to_string(),
            "2".to_string(),
            "--limitGenomeGenerateRAM".to_string(),
            "1000000".to_string(),
        ],
    );

    let align_args = [
        "--genomeDir",
        genome_dir.to_str().unwrap(),
        "--readFilesIn",
        reads_1.to_str().unwrap(),
        reads_2.to_str().unwrap(),
        "--outSAMtype",
        "SAM",
        "--seedSplitMin",
        "1",
        "--seedMapMin",
        "0",
        "--outFilterMatchNmin",
        "0",
        "--outFilterScoreMin",
        "0",
    ];

    run_original_star(
        &star_bin,
        &[
            align_args.iter().map(|s| s.to_string()).collect::<Vec<_>>(),
            vec![
                "--outFileNamePrefix".to_string(),
                cpp_prefix.to_string_lossy().to_string(),
            ],
        ]
        .concat(),
    );

    let rust_result = run_cli(
        &[
            vec![
                "STAR".to_string(),
                "--outFileNamePrefix".to_string(),
                rust_prefix.to_string_lossy().to_string(),
            ],
            align_args.iter().map(|s| s.to_string()).collect::<Vec<_>>(),
        ]
        .concat(),
    )
    .unwrap();
    assert_eq!(rust_result.exit_code, 0);
    assert_eq!(rust_result.stats_all.read_n, 1);
    assert_eq!(rust_result.stats_all.mapped_reads_m, 0);
    assert_eq!(rust_result.stats_all.unmapped_multi, 1);

    let cpp_sam = std::fs::read_to_string(dir.join("cpp/Aligned.out.sam")).unwrap();
    let rust_sam = std::fs::read_to_string(dir.join("rust/Aligned.out.sam")).unwrap();
    assert_eq!(sam_records(&cpp_sam), sam_records(&rust_sam));
    assert!(sam_records(&rust_sam).is_empty());

    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn rust_matches_original_star_high_nmax_paired_repeated_read() {
    let manifest_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    let star_bin = original_star_bin(&manifest_dir);
    if !star_bin.exists() {
        eprintln!(
            "skipping original STAR parity test: {} is absent",
            star_bin.display()
        );
        return;
    }

    let dir = unique_temp_dir("cpp_parity_paired_high_nmax");
    let genome_dir = dir.join("genome");
    let cpp_prefix = dir.join("cpp/");
    let rust_prefix = dir.join("rust/");
    std::fs::create_dir_all(&genome_dir).unwrap();

    let fasta = dir.join("tiny.fa");
    let reads_1 = dir.join("reads_1.fq");
    let reads_2 = dir.join("reads_2.fq");
    std::fs::write(&fasta, ">chr1\nACGTACGTACGTACGTACGTACGTACGTACGT\n").unwrap();
    std::fs::write(&reads_1, "@pair1/1\nACGTACGT\n+\nFFFFFFFF\n").unwrap();
    std::fs::write(&reads_2, "@pair1/2\nACGTACGT\n+\nFFFFFFFF\n").unwrap();

    run_original_star(
        &star_bin,
        &[
            "--runMode".to_string(),
            "genomeGenerate".to_string(),
            "--genomeDir".to_string(),
            genome_dir.to_string_lossy().to_string(),
            "--genomeFastaFiles".to_string(),
            fasta.to_string_lossy().to_string(),
            "--genomeSAindexNbases".to_string(),
            "1".to_string(),
            "--genomeChrBinNbits".to_string(),
            "2".to_string(),
            "--limitGenomeGenerateRAM".to_string(),
            "1000000".to_string(),
        ],
    );

    let align_args = [
        "--genomeDir",
        genome_dir.to_str().unwrap(),
        "--readFilesIn",
        reads_1.to_str().unwrap(),
        reads_2.to_str().unwrap(),
        "--outSAMtype",
        "SAM",
        "--seedSplitMin",
        "1",
        "--seedMapMin",
        "0",
        "--outFilterMatchNmin",
        "0",
        "--outFilterScoreMin",
        "0",
        "--outFilterMultimapNmax",
        "100",
        "--outSAMmultNmax",
        "100",
    ];

    run_original_star(
        &star_bin,
        &[
            align_args.iter().map(|s| s.to_string()).collect::<Vec<_>>(),
            vec![
                "--outFileNamePrefix".to_string(),
                cpp_prefix.to_string_lossy().to_string(),
            ],
        ]
        .concat(),
    );

    let rust_result = run_cli(
        &[
            vec![
                "STAR".to_string(),
                "--outFileNamePrefix".to_string(),
                rust_prefix.to_string_lossy().to_string(),
            ],
            align_args.iter().map(|s| s.to_string()).collect::<Vec<_>>(),
        ]
        .concat(),
    )
    .unwrap();
    assert_eq!(rust_result.exit_code, 0);
    assert_eq!(rust_result.stats_all.read_n, 1);
    assert_eq!(rust_result.stats_all.mapped_reads_m, 1);
    assert_eq!(rust_result.stats_all.unmapped_multi, 0);

    let cpp_sam = std::fs::read_to_string(dir.join("cpp/Aligned.out.sam")).unwrap();
    let rust_sam = std::fs::read_to_string(dir.join("rust/Aligned.out.sam")).unwrap();
    let cpp_records = sam_records(&cpp_sam);
    let rust_records = sam_records(&rust_sam);
    assert_eq!(cpp_records.len(), 112);
    assert_eq!(rust_records.len(), 112);
    assert_eq!(cpp_records, rust_records);

    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn rust_matches_original_star_annotated_spliced_read() {
    let manifest_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    let star_bin = original_star_bin(&manifest_dir);
    if !star_bin.exists() {
        eprintln!(
            "skipping original STAR parity test: {} is absent",
            star_bin.display()
        );
        return;
    }

    let dir = unique_temp_dir("cpp_parity_annotated_splice");
    let cpp_genome_dir = dir.join("cpp_genome");
    let rust_genome_dir = dir.join("rust_genome");
    let cpp_prefix = dir.join("cpp/");
    let rust_prefix = dir.join("rust/");
    std::fs::create_dir_all(&cpp_genome_dir).unwrap();
    std::fs::create_dir_all(&rust_genome_dir).unwrap();

    let exon1 = "ACGTACGTAA";
    let intron = "C".repeat(90);
    let exon2 = "TTGGAACCTT";
    let fasta = dir.join("spliced.fa");
    let gtf = dir.join("spliced.gtf");
    let reads = dir.join("reads.fq");
    std::fs::write(&fasta, format!(">chr1\n{exon1}{intron}{exon2}\n")).unwrap();
    std::fs::write(
        &gtf,
        concat!(
            "chr1\ttest\texon\t1\t10\t.\t+\t.\tgene_id \"g1\"; transcript_id \"t1\";\n",
            "chr1\ttest\texon\t101\t110\t.\t+\t.\tgene_id \"g1\"; transcript_id \"t1\";\n",
        ),
    )
    .unwrap();
    std::fs::write(
        &reads,
        format!("@splice1\n{exon1}{exon2}\n+\n{}\n", "F".repeat(20)),
    )
    .unwrap();

    let generate_args = [
        "--runMode",
        "genomeGenerate",
        "--genomeFastaFiles",
        fasta.to_str().unwrap(),
        "--sjdbGTFfile",
        gtf.to_str().unwrap(),
        "--sjdbOverhang",
        "9",
        "--genomeSAindexNbases",
        "2",
        "--genomeChrBinNbits",
        "4",
        "--limitGenomeGenerateRAM",
        "1000000",
    ];

    run_original_star(
        &star_bin,
        &[
            generate_args
                .iter()
                .map(|s| s.to_string())
                .collect::<Vec<_>>(),
            vec![
                "--genomeDir".to_string(),
                cpp_genome_dir.to_string_lossy().to_string(),
            ],
        ]
        .concat(),
    );
    run_cli(
        &[
            vec![
                "STAR".to_string(),
                "--genomeDir".to_string(),
                rust_genome_dir.to_string_lossy().to_string(),
            ],
            generate_args
                .iter()
                .map(|s| s.to_string())
                .collect::<Vec<_>>(),
        ]
        .concat(),
    )
    .unwrap();

    let align_args = [
        "--readFilesIn",
        reads.to_str().unwrap(),
        "--outSAMtype",
        "SAM",
        "--seedSplitMin",
        "1",
        "--seedMapMin",
        "0",
        "--outFilterMatchNmin",
        "0",
        "--outFilterScoreMin",
        "0",
    ];

    run_original_star(
        &star_bin,
        &[
            vec![
                "--genomeDir".to_string(),
                cpp_genome_dir.to_string_lossy().to_string(),
                "--outFileNamePrefix".to_string(),
                cpp_prefix.to_string_lossy().to_string(),
            ],
            align_args.iter().map(|s| s.to_string()).collect::<Vec<_>>(),
        ]
        .concat(),
    );

    let rust_result = run_cli(
        &[
            vec![
                "STAR".to_string(),
                "--genomeDir".to_string(),
                rust_genome_dir.to_string_lossy().to_string(),
                "--outFileNamePrefix".to_string(),
                rust_prefix.to_string_lossy().to_string(),
            ],
            align_args.iter().map(|s| s.to_string()).collect::<Vec<_>>(),
        ]
        .concat(),
    )
    .unwrap();
    assert_eq!(rust_result.exit_code, 0);

    let cpp_sam = std::fs::read_to_string(dir.join("cpp/Aligned.out.sam")).unwrap();
    let rust_sam = std::fs::read_to_string(dir.join("rust/Aligned.out.sam")).unwrap();
    assert_eq!(sam_records(&cpp_sam), sam_records(&rust_sam));

    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn rust_matches_original_star_novel_spliced_read() {
    let manifest_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    let star_bin = original_star_bin(&manifest_dir);
    if !star_bin.exists() {
        eprintln!(
            "skipping original STAR parity test: {} is absent",
            star_bin.display()
        );
        return;
    }

    let dir = unique_temp_dir("cpp_parity_novel_splice");
    let cpp_genome_dir = dir.join("cpp_genome");
    let rust_genome_dir = dir.join("rust_genome");
    let cpp_prefix = dir.join("cpp/");
    let rust_prefix = dir.join("rust/");
    std::fs::create_dir_all(&cpp_genome_dir).unwrap();
    std::fs::create_dir_all(&rust_genome_dir).unwrap();

    let exon1 = "ACGTACGTAA";
    let intron = format!("GT{}AG", "C".repeat(86));
    let exon2 = "TTGGAACCTT";
    let fasta = dir.join("novel_spliced.fa");
    let reads = dir.join("reads.fq");
    std::fs::write(&fasta, format!(">chr1\n{exon1}{intron}{exon2}\n")).unwrap();
    std::fs::write(
        &reads,
        format!("@splice1\n{exon1}{exon2}\n+\n{}\n", "F".repeat(20)),
    )
    .unwrap();

    let generate_args = [
        "--runMode",
        "genomeGenerate",
        "--genomeFastaFiles",
        fasta.to_str().unwrap(),
        "--genomeSAindexNbases",
        "2",
        "--genomeChrBinNbits",
        "4",
        "--limitGenomeGenerateRAM",
        "1000000",
    ];

    run_original_star(
        &star_bin,
        &[
            generate_args
                .iter()
                .map(|s| s.to_string())
                .collect::<Vec<_>>(),
            vec![
                "--genomeDir".to_string(),
                cpp_genome_dir.to_string_lossy().to_string(),
            ],
        ]
        .concat(),
    );
    run_cli(
        &[
            vec![
                "STAR".to_string(),
                "--genomeDir".to_string(),
                rust_genome_dir.to_string_lossy().to_string(),
            ],
            generate_args
                .iter()
                .map(|s| s.to_string())
                .collect::<Vec<_>>(),
        ]
        .concat(),
    )
    .unwrap();

    let align_args = [
        "--readFilesIn",
        reads.to_str().unwrap(),
        "--outSAMtype",
        "SAM",
        "--seedSplitMin",
        "1",
        "--seedMapMin",
        "0",
        "--outFilterMatchNmin",
        "0",
        "--outFilterScoreMin",
        "0",
    ];

    run_original_star(
        &star_bin,
        &[
            vec![
                "--genomeDir".to_string(),
                cpp_genome_dir.to_string_lossy().to_string(),
                "--outFileNamePrefix".to_string(),
                cpp_prefix.to_string_lossy().to_string(),
            ],
            align_args.iter().map(|s| s.to_string()).collect::<Vec<_>>(),
        ]
        .concat(),
    );

    let rust_result = run_cli(
        &[
            vec![
                "STAR".to_string(),
                "--genomeDir".to_string(),
                rust_genome_dir.to_string_lossy().to_string(),
                "--outFileNamePrefix".to_string(),
                rust_prefix.to_string_lossy().to_string(),
            ],
            align_args.iter().map(|s| s.to_string()).collect::<Vec<_>>(),
        ]
        .concat(),
    )
    .unwrap();
    assert_eq!(rust_result.exit_code, 0);
    assert_eq!(rust_result.stats_all.read_n, 1);
    assert_eq!(rust_result.stats_all.mapped_reads_u, 1);
    assert_eq!(rust_result.stats_all.splices_n.iter().sum::<u32>(), 1);
    assert_eq!(
        rust_result.stats_all.splices_n[1] + rust_result.stats_all.splices_n[2],
        1
    );

    let cpp_sam = std::fs::read_to_string(dir.join("cpp/Aligned.out.sam")).unwrap();
    let rust_sam = std::fs::read_to_string(dir.join("rust/Aligned.out.sam")).unwrap();
    assert_eq!(sam_records(&cpp_sam), sam_records(&rust_sam));

    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn rust_matches_original_star_chimeric_split_read() {
    let manifest_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    let star_bin = original_star_bin(&manifest_dir);
    if !star_bin.exists() {
        eprintln!(
            "skipping original STAR parity test: {} is absent",
            star_bin.display()
        );
        return;
    }

    let dir = unique_temp_dir("cpp_parity_chimeric");
    let cpp_genome_dir = dir.join("cpp_genome");
    let rust_genome_dir = dir.join("rust_genome");
    let cpp_prefix = dir.join("cpp/");
    let rust_prefix = dir.join("rust/");
    std::fs::create_dir_all(&cpp_genome_dir).unwrap();
    std::fs::create_dir_all(&rust_genome_dir).unwrap();

    let chr_a = "AAAGCGGCACTTGTGAAGTGTTCCCCACGCCGCTTGGGTCTTCTGTGTTGTTCGCGTGGTGCTGAGACAAAGCACGCCATAAGGCCAAAAAAAGGCCCATACCAAGAGGTAGTAGTCTCAGAATCTTGCGGGTACAGACCCATCACCTAGACGGTGACATTCAACAAACCACATTGTCCTTAATCATGAAGGGGATAAGCATATTTCAAGAGGACTCAGTTCGTAGAAAGTCAATATGGTCGGTTTTGTCCTGTAAAGCCTAAACGTCGTCGACTAGCGCCTCTGCTTATCTATGTGTTG";
    let chr_b = "GACCTTAGTTCAATCTCATCGCTCATTGCTCAGATATGTGTAAGCTGCACTTTGCAGTAGATTCGTCTGAGGGGGTACTCAGACTCGAAATGCGGAGTGCTTGTCTCGGCACTCGCGCCCGTTGGGTGAGGTTCGGTTACGTCAAGCGATAGCTGTCGGCTACCGGCTGGAGCCCAGGACCATTGCGAGTCATTTGATTTCTTTAATCACATGTAGAGCCACTAGTATCATCACAACAGCCGTACACATCACTGTCACCCTCGGTCTCTGGAATGGTGCTCAACCCTACAGTACCGACAC";
    let read = format!("{}{}", &chr_a[70..105], &chr_b[140..175]);
    let fasta = dir.join("chim.fa");
    let reads = dir.join("reads.fq");
    std::fs::write(&fasta, format!(">chrA\n{chr_a}\n>chrB\n{chr_b}\n")).unwrap();
    std::fs::write(
        &reads,
        format!("@chim1\n{read}\n+\n{}\n", "F".repeat(read.len())),
    )
    .unwrap();

    let generate_args = [
        "--runMode",
        "genomeGenerate",
        "--genomeFastaFiles",
        fasta.to_str().unwrap(),
        "--genomeSAindexNbases",
        "3",
        "--genomeChrBinNbits",
        "5",
        "--limitGenomeGenerateRAM",
        "1000000",
    ];

    run_original_star(
        &star_bin,
        &[
            generate_args
                .iter()
                .map(|s| s.to_string())
                .collect::<Vec<_>>(),
            vec![
                "--genomeDir".to_string(),
                cpp_genome_dir.to_string_lossy().to_string(),
            ],
        ]
        .concat(),
    );
    run_cli(
        &[
            vec![
                "STAR".to_string(),
                "--genomeDir".to_string(),
                rust_genome_dir.to_string_lossy().to_string(),
            ],
            generate_args
                .iter()
                .map(|s| s.to_string())
                .collect::<Vec<_>>(),
        ]
        .concat(),
    )
    .unwrap();

    let align_args = [
        "--readFilesIn",
        reads.to_str().unwrap(),
        "--outSAMtype",
        "SAM",
        "--seedSplitMin",
        "8",
        "--seedMapMin",
        "5",
        "--seedPerWindowNmax",
        "1000",
        "--outFilterMatchNmin",
        "0",
        "--outFilterScoreMin",
        "0",
        "--chimSegmentMin",
        "12",
        "--chimJunctionOverhangMin",
        "12",
        "--chimOutType",
        "Junctions",
        "SeparateSAMold",
        "--chimOutJunctionFormat",
        "1",
        "--chimScoreMin",
        "1",
        "--chimScoreDropMax",
        "1000",
        "--chimNonchimScoreDropMin",
        "0",
    ];

    run_original_star(
        &star_bin,
        &[
            vec![
                "--genomeDir".to_string(),
                cpp_genome_dir.to_string_lossy().to_string(),
                "--outFileNamePrefix".to_string(),
                cpp_prefix.to_string_lossy().to_string(),
            ],
            align_args.iter().map(|s| s.to_string()).collect::<Vec<_>>(),
        ]
        .concat(),
    );

    let rust_result = run_cli(
        &[
            vec![
                "STAR".to_string(),
                "--genomeDir".to_string(),
                rust_genome_dir.to_string_lossy().to_string(),
                "--outFileNamePrefix".to_string(),
                rust_prefix.to_string_lossy().to_string(),
            ],
            align_args.iter().map(|s| s.to_string()).collect::<Vec<_>>(),
        ]
        .concat(),
    )
    .unwrap();
    assert_eq!(rust_result.exit_code, 0);
    assert_eq!(rust_result.stats_all.read_n, 1);
    assert_eq!(rust_result.stats_all.chimeric_all, 1);

    let cpp_junction = std::fs::read_to_string(dir.join("cpp/Chimeric.out.junction")).unwrap();
    let rust_junction = std::fs::read_to_string(dir.join("rust/Chimeric.out.junction")).unwrap();
    assert_eq!(cpp_junction.lines().next(), rust_junction.lines().next());

    let cpp_sam = std::fs::read_to_string(dir.join("cpp/Chimeric.out.sam")).unwrap();
    let rust_sam = std::fs::read_to_string(dir.join("rust/Chimeric.out.sam")).unwrap();
    assert_eq!(sam_records(&cpp_sam), sam_records(&rust_sam));

    std::fs::remove_dir_all(dir).unwrap();
}

/// Decompresses a BGZF BAM file and returns (header text without @PG/@CO
/// lines, reference block, records).
fn bam_parse_for_parity(path: &Path) -> (String, Vec<u8>, Vec<Vec<u8>>) {
    use std::io::Read;
    let compressed = std::fs::read(path).unwrap();
    let mut raw = Vec::new();
    flate2::read::MultiGzDecoder::new(&compressed[..])
        .read_to_end(&mut raw)
        .unwrap();
    assert_eq!(&raw[0..4], b"BAM\x01", "{} is not a BAM file", path.display());
    let rd = |o: usize| u32::from_le_bytes(raw[o..o + 4].try_into().unwrap()) as usize;
    let l_text = rd(4);
    let text = String::from_utf8_lossy(&raw[8..8 + l_text]).to_string();
    let text: String = text
        .split('\n')
        .filter(|l| !l.starts_with("@PG") && !l.starts_with("@CO"))
        .collect::<Vec<_>>()
        .join("\n");
    let mut o = 8 + l_text;
    let n_ref = rd(o);
    let refs_start = o;
    o += 4;
    for _ in 0..n_ref {
        let l_name = rd(o);
        o += 4 + l_name + 4;
    }
    let refs = raw[refs_start..o].to_vec();
    let mut records = Vec::new();
    while o < raw.len() {
        let block_size = rd(o);
        records.push(raw[o..o + 4 + block_size].to_vec());
        o += 4 + block_size;
    }
    assert_eq!(
        raw.windows(4).filter(|w| w == b"BAM\x01").count(),
        1,
        "{}: more than one BAM header in the stream",
        path.display()
    );
    (text, refs, records)
}

fn assert_bam_parity(label: &str, cpp: &Path, rust: &Path) {
    let (cpp_text, cpp_refs, cpp_records) = bam_parse_for_parity(cpp);
    let (rust_text, rust_refs, rust_records) = bam_parse_for_parity(rust);
    assert_eq!(cpp_text, rust_text, "{label}: header text differs");
    assert_eq!(cpp_refs, rust_refs, "{label}: reference block differs");
    assert_eq!(
        cpp_records.len(),
        rust_records.len(),
        "{label}: record count differs"
    );
    for (i, (c, r)) in cpp_records.iter().zip(rust_records.iter()).enumerate() {
        assert_eq!(c, r, "{label}: record {i} differs");
    }
}

#[test]
fn rust_matches_original_star_bam_outputs() {
    let manifest_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    let star_bin = original_star_bin(&manifest_dir);
    if !star_bin.exists() {
        eprintln!(
            "skipping original STAR parity test: {} is absent",
            star_bin.display()
        );
        return;
    }

    let dir = unique_temp_dir("cpp_parity_bam");
    let genome_dir = dir.join("genome");
    std::fs::create_dir_all(&genome_dir).unwrap();

    // deterministic pseudo-random genome and reads
    let mut state: u64 = 0x2545_f491_4f6c_dd1d;
    let mut next = move || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state
    };
    let mut rand_seq = |n: usize, next: &mut dyn FnMut() -> u64| -> String {
        (0..n).map(|_| b"ACGT"[(next() % 4) as usize] as char).collect()
    };
    let chr1 = rand_seq(8000, &mut next);
    let chr2 = rand_seq(8000, &mut next);
    let fasta = dir.join("g.fa");
    std::fs::write(&fasta, format!(">chr1\n{chr1}\n>chr2\n{chr2}\n")).unwrap();
    let gtf = dir.join("a.gtf");
    std::fs::write(
        &gtf,
        "chr1\tt\texon\t1000\t1500\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
         chr1\tt\texon\t3000\t3500\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n",
    )
    .unwrap();
    let rc = |s: &str| -> String {
        s.bytes()
            .rev()
            .map(|b| match b {
                b'A' => 'T',
                b'C' => 'G',
                b'G' => 'C',
                _ => 'A',
            })
            .collect()
    };
    let mut fq1 = String::new();
    let mut fq2 = String::new();
    let qual = "I".repeat(50);
    let mut add = |name: &str, a: &str, b: &str| {
        fq1.push_str(&format!("@{name}\n{a}\n+\n{}\n", &qual[..a.len()]));
        fq2.push_str(&format!("@{name}\n{b}\n+\n{}\n", &qual[..b.len()]));
    };
    for i in 0..300 {
        let c = if next() % 2 == 0 { &chr1 } else { &chr2 };
        let s = (next() % 7500) as usize;
        let ins = 150 + (next() % 250) as usize;
        let ins = ins.min(c.len() - s);
        add(&format!("r{i}"), &c[s..s + 50], &rc(&c[s + ins - 50..s + ins]));
    }
    // Duplicate pairs at the same coordinates on both chromosomes. All but one
    // pair per group carry a mismatch in mate 1, so the best-scoring pair is
    // unique (upstream picks among equal scores in qsort order, which is
    // platform dependent).
    let mismatch = |seq: &str, k: usize| -> String {
        let mut b = seq.as_bytes().to_vec();
        let i = 10 + 7 * k;
        b[i] = if b[i] == b'A' { b'C' } else { b'A' };
        String::from_utf8(b).unwrap()
    };
    for k in 0..3 {
        let a1 = if k == 0 { chr1[5000..5050].to_string() } else { mismatch(&chr1[5000..5050], k) };
        let a2 = if k == 2 { chr2[5000..5050].to_string() } else { mismatch(&chr2[5000..5050], k) };
        add(&format!("d1_{k}"), &a1, &rc(&chr1[5250..5300]));
        add(&format!("d2_{k}"), &a2, &rc(&chr2[5250..5300]));
    }
    for k in 0..5 {
        let a = format!("{}{}", &chr1[1470..1500], &chr1[2999..3019]);
        add(&format!("sp{k}"), &a, &rc(&chr1[3100..3150]));
    }
    for k in 0..5 {
        let a = rand_seq(50, &mut next);
        let b = rand_seq(50, &mut next);
        add(&format!("un{k}"), &a, &b);
    }
    let r1 = dir.join("r1.fq");
    let r2 = dir.join("r2.fq");
    std::fs::write(&r1, fq1).unwrap();
    std::fs::write(&r2, fq2).unwrap();

    let s = |x: &Path| x.to_string_lossy().to_string();
    run_original_star(
        &star_bin,
        &[
            "--runMode",
            "genomeGenerate",
            "--genomeDir",
            &s(&genome_dir),
            "--genomeFastaFiles",
            &s(&fasta),
            "--sjdbGTFfile",
            &s(&gtf),
            "--sjdbOverhang",
            "49",
            "--genomeSAindexNbases",
            "6",
            "--outFileNamePrefix",
            &format!("{}/", s(&genome_dir)),
        ]
        .map(|x| x.to_string()),
    );

    let align_args: Vec<String> = [
        "--genomeDir",
        &s(&genome_dir),
        "--readFilesIn",
        &s(&r1),
        &s(&r2),
        "--outSAMtype",
        "BAM",
        "Unsorted",
        "SortedByCoordinate",
        "--outSAMunmapped",
        "Within",
        "KeepPairs",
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
        "ch",
        "--outBAMsortingBinsN",
        "5",
        "--outBAMcompression",
        "-1",
    ]
    .map(|x| x.to_string())
    .to_vec();
    let cpp_prefix = format!("{}/cpp/", s(&dir));
    let rust_prefix = format!("{}/rust/", s(&dir));
    std::fs::create_dir_all(&cpp_prefix).unwrap();
    std::fs::create_dir_all(&rust_prefix).unwrap();
    run_original_star(
        &star_bin,
        &[
            align_args.clone(),
            vec!["--outFileNamePrefix".to_string(), cpp_prefix.clone()],
        ]
        .concat(),
    );
    let rust_result = run_cli(
        &[
            vec![
                "STAR".to_string(),
                "--outFileNamePrefix".to_string(),
                rust_prefix.clone(),
            ],
            align_args,
        ]
        .concat(),
    )
    .unwrap();
    assert_eq!(rust_result.exit_code, 0);
    assert_bam_parity(
        "unsorted",
        Path::new(&format!("{cpp_prefix}Aligned.out.bam")),
        Path::new(&format!("{rust_prefix}Aligned.out.bam")),
    );
    assert_bam_parity(
        "sorted",
        Path::new(&format!("{cpp_prefix}Aligned.sortedByCoord.out.bam")),
        Path::new(&format!("{rust_prefix}Aligned.sortedByCoord.out.bam")),
    );

    // bamRemoveDuplicates on the sorted BAM written by the original STAR
    let sorted = format!("{cpp_prefix}Aligned.sortedByCoord.out.bam");
    let cpp_dedup = format!("{}/cpp_dedup/", s(&dir));
    let rust_dedup = format!("{}/rust_dedup/", s(&dir));
    std::fs::create_dir_all(&cpp_dedup).unwrap();
    std::fs::create_dir_all(&rust_dedup).unwrap();
    let dedup_args: Vec<String> = [
        "--runMode",
        "inputAlignmentsFromBAM",
        "--inputBAMfile",
        &sorted,
        "--bamRemoveDuplicatesType",
        "UniqueIdentical",
    ]
    .map(|x| x.to_string())
    .to_vec();
    run_original_star(
        &star_bin,
        &[
            dedup_args.clone(),
            vec!["--outFileNamePrefix".to_string(), cpp_dedup.clone()],
        ]
        .concat(),
    );
    let rust_result = run_cli(
        &[
            vec![
                "STAR".to_string(),
                "--outFileNamePrefix".to_string(),
                rust_dedup.clone(),
            ],
            dedup_args,
        ]
        .concat(),
    )
    .unwrap();
    assert_eq!(rust_result.exit_code, 0);
    assert_bam_parity(
        "bamRemoveDuplicates",
        Path::new(&format!("{cpp_dedup}Processed.out.bam")),
        Path::new(&format!("{rust_dedup}Processed.out.bam")),
    );

    std::fs::remove_dir_all(dir).unwrap();
}
