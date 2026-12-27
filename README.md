# star-rs

Rust translation of the STAR RNA-seq aligner 

* 2026-12-27: Six rounds of audit and fixes against upstream STAR 2.7.11b
  (no open medium/high findings): C++ `uint` handled as 64-bit, upstream memory
  bugs not replicated, parallel mapping and BAM sorting, memory comparable to
  upstream. See [docs/DECISIONS.md](docs/DECISIONS.md) and
  [docs/UPSTREAM_BUGS.md](docs/UPSTREAM_BUGS.md)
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
  [docs/UPSTREAM_BUGS.md](docs/UPSTREAM_BUGS.md) and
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

## Benchmarking

Original benchmark baseline: vendored upstream STAR commit `b1edc1208d91` (`2.7.11b`).

The included benchmark helpers are smoke checks for translation work, not
published performance claims. Build the release binary first:

```sh
cargo build --release --features binary
```

Run the small read-mapping baseline with:

```sh
tools/perf_baseline.py
```

The output includes both wall-time and peak RSS comparisons:

```text
ratio_star_rs_over_original_wall    ...
ratio_star_rs_over_original_rss     ...
```

Current smoke result from this fixture, measured on 2026-07-07 with original
STAR 2.7.11b and `cargo build --release --features binary` on Linux 6.8
(`x86_64`, Intel Xeon Gold 6138):

| benchmark | original STAR | star-rs | star-rs / original |
| --- | ---: | ---: | ---: |
| read mapping wall time, median of 5 | 0.125 s | 0.068 s | 0.537 |
| read mapping peak RSS | 156,160 KB | 79,360 KB | 0.508 |

The wall-time ratio varied from 0.387 to 0.580 across the five runs, so treat
the numbers as a regression smoke signal rather than a stable throughput
benchmark.

Run a genome-generation comparison on a chosen FASTA with:

```sh
tools/bench_genome_generate.py --fasta path/to/genome.fa
```

When both binaries finish successfully, it reports:

```text
ratio_rust_over_cpp_wall    ...
ratio_rust_over_cpp_rss     ...
```

## Citing

Please cite the original software:

> Alexander Dobin, Carrie A. Davis, Felix Schlesinger, Jorg Drenkow, Chris Zaleski, Sonali Jha, Philippe Batut, Mark Chaisson, Thomas R. Gingeras, STAR: ultrafast universal RNA-seq aligner, Bioinformatics, Volume 29, Issue 1, January 2013, Pages 15–21, https://doi.org/10.1093/bioinformatics/bts635

If you use our translation, we recommend that you also cite the precise version you use. If you link to [crates.io](http://crates.io), you can cite the version number;
but if you link to our Git repository, for reproducibility, it is better that you provide the URL to the repository and the git hash (Github lists it high up on the page as 7 letters, under the Code button, e.g. '21751cd')

In addition, we appreciate if you cite the paper below describing the translation approach. If for some reason you struggle with journal citation limits, please prioritizing citing the original software over our translation paper.

> Johan Henriksson. Static analysis-guided agentic AI translation enables Rust as a full stack bioinformatics language. arXiv:2608.13029, 2026. https://doi.org/10.48550/arXiv.2608.13029

## License

MIT license
