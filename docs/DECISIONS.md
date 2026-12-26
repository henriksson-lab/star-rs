# Decisions log

Choices made while auditing and fixing the translation that someone may want
to revisit. Newest at the bottom. Upstream = STAR 2.7.11b (`b1edc1208d91`).

## D1. Emulate STAR's genome padding virtually instead of storing it

STAR allocates 200 bytes of `GENOME_spacingChar` (5) before `G[0]` and after
the last base, and several routines read into it (suffix-array comparison,
sjdb insertion, transcriptome quantification, chimeric repeat scans). The Rust
`Genome::g` is unpadded. Rather than change the storage layout (66+ call
sites), out-of-range reads go through
`suffix_array_funs::genome_base_padded`, which returns 5. Same results as
upstream; costs one compare per base. Revisit if profiling shows it matters, in
which case store the genome padded with an offset.
