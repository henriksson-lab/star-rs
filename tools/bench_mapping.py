#!/usr/bin/env python3
"""Compare STAR and star-rs on the same prebuilt index and uncompressed FASTQ."""
import argparse
import os
from pathlib import Path
from statistics import median
import tempfile

from bench_genome_generate import run_timed


def measure(binary, index, fastq, threads):
    metrics = ["Number of input reads", "Uniquely mapped reads number",
               "Number of reads mapped to multiple loci", "Number of splices: Total"]
    with tempfile.TemporaryDirectory() as work:
        log = Path(work) / "mapping.log"
        result = run_timed([
            binary, "--genomeDir", str(index),
            "--readFilesIn", str(fastq), "--runThreadN", str(threads),
            "--outSAMtype", "SAM", "--outFileNamePrefix", work + "/",
        ], log)
        if result["returncode"] or not result["rss_kb"]:
            raise RuntimeError(f"{binary} failed or missing RSS: {log.read_text()}")
        if result["user_s"] is None or result["sys_s"] is None:
            raise RuntimeError(f"Missing CPU time for {binary} in GNU time output")
        result["cpu_s"] = result["user_s"] + result["sys_s"]
        lines = (Path(work) / "Log.final.out").read_text().splitlines()
        fields = {k.strip(): v.strip() for k, sep, v in
                  (line.partition("|") for line in lines) if sep}
        counts = {key: int(fields[key]) for key in metrics}
        return result, counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("index", type=Path)
    parser.add_argument("fastq", type=Path)
    parser.add_argument("--star", default="STAR/bin/Linux_x86_64_static/STAR")
    parser.add_argument("--star-rs", default="target/release/star-rs")
    parser.add_argument("--threads", type=int, nargs="+", default=[1, 4])
    parser.add_argument("--runs", type=int, default=3)
    args = parser.parse_args()
    if min(args.runs, *args.threads) < 1:
        parser.error("runs and thread counts must be positive")

    os.environ["LC_ALL"] = "C"
    baseline = None
    for threads in args.threads:
        label = f"{threads} thread" if threads == 1 else f"{threads} threads"
        results = {"STAR": [], "star-rs": []}
        binaries = [("STAR", args.star), ("star-rs", args.star_rs)]
        for trial in range(args.runs):
            for name, binary in binaries:
                result, counts = measure(binary, args.index, args.fastq, threads)
                if baseline is None:
                    baseline = counts
                    print(counts, flush=True)
                elif counts != baseline:
                    raise RuntimeError(f"{name} ({threads} threads) differs: {counts}")
                results[name].append(result)
                print(f"{label}, trial {trial + 1}, {name}: "
                      f"{result['elapsed_s']:.3f} s wall, {result['cpu_s']:.2f} s CPU, "
                      f"{result['rss_kb']} KiB", flush=True)
            binaries.reverse()
        medians = {}
        for name, runs in results.items():
            times = [r["elapsed_s"] for r in runs]
            cpu = median(r["cpu_s"] for r in runs)
            rss = median(r["rss_kb"] for r in runs)
            medians[name] = (median(times), cpu, rss)
            print(f"{label}, {name} median: {median(times):.3f} s wall "
                  f"(range {min(times):.3f}–{max(times):.3f}), "
                  f"{cpu:.2f} s CPU, {rss / 1024:.1f} MiB",
                  flush=True)
        ratios = [f"{metric} {rust / star:.3f}" if star else f"{metric} n/a"
                  for metric, rust, star in zip(("wall", "CPU", "RSS"),
                                                medians["star-rs"], medians["STAR"])]
        print(f"{label}, star-rs / STAR: {', '.join(ratios)}", flush=True)


if __name__ == "__main__":
    main()
