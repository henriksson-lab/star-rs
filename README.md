# star-rs

Rust translation of the STAR RNA-seq aligner 

* 2027-01-01: Fixed more upstream bugs, some of which change alignments (STAR-B014, B023, B053, B098, B105, B113 and B118 in [UPSTREAM_BUGS.md](UPSTREAM_BUGS.md))
* 2026-12-29: Optimized splice-aware mapping and added a [benchmark on 1 million Drosophila RNA-seq reads](#benchmarking-splice-aware-rna-seq-alignment).
* 2026-12-27: Six audit/fix rounds vs STAR 2.7.11b: uint fixed, upstream bugs not replicated ([list](UPSTREAM_BUGS.md)), faster multithreading, memory on par with upstream
* 2026-08-01: CI added. Fixed tests. More audit pending
* 2026-05-16: Restructured code, fixed STAR index bug + multithreading
* 2026-05-13: Automatically detects gzip files if provided by name (not piped, CLI). Binary is now an optional feature
* 2026-05-02: Passes basic tests but a larger battery is needed before we can assert that this translation is fully functional

## This is an LLM-mediated faithful translation, not the original code

* You can [see how we approach translations here](https://github.com/henriksson-lab/rustification)
* In short, we mostly agree with [this manifesto](https://rewrites.bio/)
* **Check the original GitHub pages for information about the package**. This README is kept sparse on purpose. It is not meant to be the primary source of information.
* Translations are not endorsed by the original authors unless otherwise noted. **Do not send bug
  reports to the original developers**. Use the Rust translation GitHub issues page instead.
* If this is scientific code and you use it for your research:
  * Please cite the original authors
  * Behavior is not guaranteed to be the same as the original version. Be sure to specify the git commit hash of the Rust translation
  * If you like our translations, feel free to also cite [our preprint](https://doi.org/10.48550/arXiv.2608.13029)

## Building

Build the optional CLI binary with:

```sh
cargo build --release --features binary
```

The CLI binary is named `star-rs`. The STAR-style CLI implementation is also
available as the library module `star_rs::cli`.

## Running

The CLI accepts STAR-style arguments. For example:

```sh
cargo run --features binary -- \
  --genomeDir path/to/genome \
  --readFilesIn reads.fq \
  --outSAMtype SAM \
  --outFileNamePrefix out/
```

Genome generation uses the same CLI entry point:

```sh
cargo run --features binary -- \
  --runMode genomeGenerate \
  --genomeDir path/to/genome \
  --genomeFastaFiles genome.fa
```

## Behavior Differences From Original STAR

This translation aims to preserve original STAR behavior, but it also includes
some Rust-specific CLI/filesystem glue where that makes use more practical.

- Named input files are automatically detected as gzip-compressed by their magic
  bytes and decompressed when loaded. This applies to read files, GTF files, and
  genome index files loaded from `--genomeDir`.
- Explicit streaming or command-based input remains under user control. In
  particular, `--readFilesCommand` still runs the command requested by the user,
  and data provided through such commands is not re-detected or re-decompressed
  by star-rs.

- Where upstream STAR has a memory-safety bug (out-of-bounds access, uninitialized
  values, overflow), star-rs does the evidently intended thing or exits with a
  clear error instead. A few deterministic upstream logic quirks are kept on
  purpose so that alignments stay identical. See
  [UPSTREAM_BUGS.md](UPSTREAM_BUGS.md), [DEVIATIONS.md](DEVIATIONS.md) and
  [docs/DECISIONS.md](docs/DECISIONS.md).
- Not supported (they exit with a "not supported in star-rs" error): System V
  shared-memory genomes, genome transformation (`--genomeTransformType`), the
  SuperTranscriptome, `--genomeFastaFiles` at the mapping step, and WASP
  re-mapping (`--waspOutputMode`).
- `--features validateinput` turns on extra input checks in hot loops. Cheaper
  checks are always on.
- `--runThreadN` > 1: output is deterministic for a given thread count and
  equals the 1-thread output, except where upstream itself depends on thread
  scheduling: which alignment is primary with `--outMultimapperOrder Random`
  (and the transcriptome BAM primary flag), the record order of BySJout
  stage-2 reads, and the line order of Chimeric.out.junction / unmapped
  output. See the R3THR decisions in [docs/DECISIONS.md](docs/DECISIONS.md).
- Text inputs (GTF, annotation tables, whitelists, junction files) are read as
  bytes; bytes that are not valid UTF-8 are carried as U+FFFD in names
  (CORE-D9). Tokens are split on ASCII whitespace like C++ `>>`.

## Testing

Run the full Rust test suite:

```sh
cargo test
```

Run focused test groups while working on the aligner core:

```sh
cargo test --test core_leaf
cargo test --test cli
cargo test --test cpp_parity
```

Several parity tests compare Rust behavior with the vendored C++ STAR source or
binary. Prefer real-world or externally derived data when adding broader tests;
synthetic fixtures are useful for isolating failures but should not be the only
evidence for parity.

The env-gated real-world parity test can be prepared with a splice-enriched
yeast RNA-seq fixture:

```sh
tools/prepare_yeast_conformance.sh
source .tmp/yeast_conformance/env.sh
cargo test real_world_conformance_from_env_matches_original_star_core_sam_fields --test cpp_parity -- --nocapture
```

The preparation script uses original STAR to select real reads whose alignments
contain splice-junction CIGARs, and the test requires at least one splice event
unless `STAR_RS_REAL_MIN_SPLICES=0` is set.

## Benchmarking splice-aware RNA-seq alignment

We mapped the first 1,000,000 single-end 45-base reads from the modENCODE
*Drosophila melanogaster* RNA-seq run [SRR031708](https://www.ebi.ac.uk/ena/browser/view/SRR031708)
against the full [Ensembl release 113 genome](https://ftp.ensembl.org/pub/release-113/fasta/drosophila_melanogaster/dna/Drosophila_melanogaster.BDGP6.46.dna.toplevel.fa.gz)
(BDGP6.46). Both programs used the same STAR index without gene annotations
and inferred splice junctions from the reads.

Both programs reported **725,933 uniquely mapped reads**, 52,154 reads
mapping to multiple loci and **29,681 splice events** in every trial.
In a separate single-thread check, all 1,020,503 SAM alignment records
were byte-identical after excluding headers. This was at `f8668b4`, before the
bug fixes of 1 January 2027.

| Threads | Metric | STAR | star-rs | star-rs / STAR |
| ---: | --- | ---: | ---: | ---: |
| 1 | Wall time | 103.46 s (101.44–106.94) | 68.61 s (68.12–72.10) | 0.663 |
| 1 | CPU time | 103.43 s | 68.58 s | 0.663 |
| 1 | Peak RSS | 1,613.1 MiB | 1,597.6 MiB | 0.990 |
| 4 | Wall time | 39.41 s (38.61–42.89) | 24.65 s (24.32–25.70) | 0.626 |
| 4 | CPU time | 104.73 s | 68.38 s | 0.653 |
| 4 | Peak RSS | 2,020.3 MiB | 1,998.9 MiB | 0.989 |

Values are medians of three trials per program and thread count. Parentheses
show the wall time range. Ratios divide the unrounded star-rs median by
the STAR median. A ratio of 0.65 means star-rs used 35% less.

CPU time sums user and system time across all threads. The measurements
include loading the index, reading uncompressed FASTQ, mapping and writing
SAM. They exclude downloads and index construction. We alternated program
order between trials on a shared host.

We compared vendored STAR 2.7.11b (static Linux binary) with star-rs
at `f8668b4` (Rust 1.98.1, release build) on 2026-12-29. The host ran
Linux 6.8 x86_64 on an Intel Xeon Gold 6138.

### Reproduce the comparison

Run from the repository root on Linux with Python 3.10+ and GNU time installed.
The preparation script downloads and verifies the inputs and builds the
shared index in `.tmp/fly`.

```sh
cargo build --release --features binary
python3 tools/prepare_fly_benchmark.py
python3 -B tools/bench_mapping.py .tmp/fly/index .tmp/fly/reads.fq
```

To benchmark index construction separately, run
`python3 tools/bench_genome_generate.py --fasta .tmp/fly/fly.fa --sa-index-nbases 12 --chr-bin-nbits 16`.

## Citing

Please cite the original software:

> Alexander Dobin, Carrie A. Davis, Felix Schlesinger, Jorg Drenkow, Chris Zaleski, Sonali Jha, Philippe Batut, Mark Chaisson, Thomas R. Gingeras, STAR: ultrafast universal RNA-seq aligner, Bioinformatics, Volume 29, Issue 1, January 2013, Pages 15–21, https://doi.org/10.1093/bioinformatics/bts635

If you use our translation, we recommend that you also cite the precise version you use. If you link to [crates.io](http://crates.io), you can cite the version number;
but if you link to our Git repository, for reproducibility, it is better that you provide the URL to the repository and the git hash (Github lists it high up on the page as 7 letters, under the Code button, e.g. '21751cd')

In addition, we appreciate if you cite the paper below describing the translation approach. If for some reason you struggle with journal citation limits, please prioritizing citing the original software over our translation paper.

> Johan Henriksson. Static analysis-guided agentic AI translation enables Rust as a full stack bioinformatics language. arXiv:2608.13029, 2026. https://doi.org/10.48550/arXiv.2608.13029

## License

MIT license
