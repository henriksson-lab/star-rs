#!/usr/bin/env python3
"""Fetch the fly reference and first million reads, then build a shared STAR index."""
import gzip
import hashlib
from pathlib import Path
import shutil
import subprocess
import urllib.request

work = Path(".tmp/fly")


def download(name, url, checksum, reads=None):
    dest = work / name
    temp = dest
    if not dest.exists():
        temp = dest.with_suffix(".part")
        print(f"Downloading {name} from {url}", flush=True)
        with urllib.request.urlopen(url, timeout=120) as response, \
                gzip.GzipFile(fileobj=response) as data, temp.open("wb") as out:
            if reads:
                for _ in range(4 * reads):
                    line = data.readline()
                    if not line:
                        raise EOFError(f"Incomplete FASTQ from {url}")
                    out.write(line)
            else:
                shutil.copyfileobj(data, out)
    digest = hashlib.sha256()
    with temp.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            digest.update(chunk)
    if digest.hexdigest() != checksum:
        raise SystemExit(f"Unexpected contents of {temp}. Check the download before benchmarking.")
    if temp != dest:
        temp.replace(dest)


def main():
    index = work / "index"
    index.mkdir(parents=True, exist_ok=True)
    download("fly.fa", "https://ftp.ensembl.org/pub/release-113/fasta/drosophila_melanogaster/"
             "dna/Drosophila_melanogaster.BDGP6.46.dna.toplevel.fa.gz",
             "4f9f5c46e5762ce482bb60c725c5393b754c470cc47f000bbd08a172ce4c3b3b")
    download("reads.fq", "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR031/SRR031708/SRR031708.fastq.gz",
             "14136f5a1e119ca50279197e9e604e2b7cc334d40720d4121cc4a94e8e22f81a",
             reads=1_000_000)
    subprocess.run([
        "STAR/bin/Linux_x86_64_static/STAR", "--runMode", "genomeGenerate",
        "--runThreadN", "12", "--genomeDir", index, "--genomeFastaFiles", work / "fly.fa",
        "--genomeSAindexNbases", "12", "--genomeChrBinNbits", "16",
        "--outFileNamePrefix", str(index) + "/",
    ], check=True)


if __name__ == "__main__":
    main()
