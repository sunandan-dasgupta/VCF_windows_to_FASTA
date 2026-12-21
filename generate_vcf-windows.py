#!/usr/bin/env python3
"""Generate full, regularly spaced BED windows from reference contig lengths."""
import argparse
import re
import subprocess
import sys
from pathlib import Path


def bcftools(*args):
    return subprocess.check_output(["bcftools", *map(str, args)], text=True)


def header_lengths(header):
    lengths = {}
    for line in header.splitlines():
        if not line.startswith("##contig=<"):
            continue
        name = re.search(r'(?:<|,)ID=("[^"]+"|[^,>]+)', line)
        length = re.search(r'(?:<|,)length="?(\d+)"?(?=[,>])', line, re.I)
        if name and length:
            lengths[name.group(1).strip('"')] = int(length.group(1))
    return lengths


def intervals(length, step, size):
    if not 0 < size <= step or length < 0:
        raise ValueError("Require 0 < window length <= interval, and nonnegative contig length")
    for start in range(0, length - size + 1, step):
        yield start, start + size


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("-i", "--input", required=True, type=Path, help="Indexed VCF.gz or BCF")
    p.add_argument("-o", "--output", required=True, type=Path, help="Output .bed file")
    p.add_argument("--interval", required=True, type=int, help="Distance between window starts (bp)")
    p.add_argument("--window-length", "--window_length", required=True, type=int, help="Window length (bp)")
    p.add_argument("--chromosome", help="Select one contig by exact ID from a multichromosome VCF")
    p.add_argument("--fai", type=Path, help="Reference FASTA .fai; required if header length is absent")
    a = p.parse_args()
    if not 0 < a.window_length <= a.interval:
        p.error("Require 0 < --window-length <= --interval (nonoverlapping windows)")
    if a.output.suffix != ".bed":
        p.error("Output must end in .bed (BED coordinates)")
    if a.output.exists():
        p.error(f"Output already exists: {a.output}")

    # A split chromosome BCF can retain header entries for every chromosome.
    # Use the index, not the mere presence of header contig declarations.
    observed = [r.split()[0] for r in bcftools("index", "-s", a.input).splitlines()
                if len(r.split()) >= 3 and r.split()[2].isdigit() and int(r.split()[2]) > 0]
    if a.chromosome:
        if a.chromosome not in observed:
            raise ValueError(f"No indexed records on {a.chromosome}")
        chrom = a.chromosome
    elif len(observed) == 1:
        chrom = observed[0]
    else:
        raise ValueError("Expected one nonempty contig; use --chromosome or split the VCF first")

    lengths = header_lengths(bcftools("view", "-h", a.input))
    length = lengths.get(chrom)
    if a.fai:
        with a.fai.open() as f:
            hits = [int(line.split()[1]) for line in f if line.split() and line.split()[0] == chrom]
        if len(hits) != 1:
            raise ValueError(f"Expected one .fai entry for {chrom}")
        if length is not None and length != hits[0]:
            raise ValueError(f"VCF header and .fai disagree for {chrom}: {length} versus {hits[0]}")
        length = hits[0]
    if length is None or length <= 0:
        raise ValueError(f"Unknown reference length for {chrom}; supply --fai")
    if length < a.window_length:
        raise ValueError(f"{chrom} is shorter than one full window; no BED written")

    a.output.parent.mkdir(parents=True, exist_ok=True)
    with a.output.open("x") as f:
        count = 0
        for start, end in intervals(length, a.interval, a.window_length):
            f.write(f"{chrom}\t{start}\t{end}\n")
            count += 1
    print(f"Chromosome\t{chrom}\nReference_length\t{length}\nWindows\t{count}\nSampled_reference_bp\t{count * a.window_length}")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, subprocess.CalledProcessError) as exc:
        sys.exit(f"Error: {exc}")
