#!/usr/bin/env python3
"""Convert nonoverlapping BED windows in a diploid VCF/BCF to IUPAC FASTA.

One alignment column per retained genomic position, in genomic order.
Absent positions and unsupported records are omitted, not imputed.
"""
import argparse
import gzip
import re
import shutil
import subprocess
import sys
import tempfile
from contextlib import ExitStack
from pathlib import Path

BASES = b"ACGT"
IUPAC = {b"AC": ord("M"), b"AG": ord("R"), b"AT": ord("W"),
         b"CG": ord("S"), b"CT": ord("Y"), b"GT": ord("K")}
MISSING = ord("N")
HET = set(IUPAC.values())
BLOCK = 100_000


def bcftools(*args):
    return subprocess.check_output(["bcftools", *map(str, args)], text=True)


def genotype_table(ref, alt):
    """Lookup for diploid biallelic GTs (both phased and unphased)."""
    alleles = ref if alt == b"." else ref + alt
    table = {b".": MISSING}
    for i, base1 in enumerate(alleles):
        for j, base2 in enumerate(alleles):
            value = base1 if base1 == base2 else IUPAC[bytes(sorted((base1, base2)))]
            for sep in ("/", "|"):
                table[f"{i}{sep}{j}".encode()] = value
        for sep in ("/", "|"):
            table[f"{i}{sep}.".encode()] = MISSING
            table[f".{sep}{i}".encode()] = MISSING
    table[b"./."] = table[b".|."] = MISSING
    return table


TABLES = {(bytes([r]), a): genotype_table(bytes([r]), a)
          for r in BASES for a in [b"."] + [bytes([x]) for x in BASES if x != r]}


def read_windows(path):
    """Validate a single-contig, sorted, nonoverlapping BED3 file."""
    if path.suffix != ".bed":
        raise ValueError("Use a plain .bed file (zero-based, end-exclusive)")
    windows = []
    chrom = None
    with path.open() as f:
        for number, line in enumerate(f, 1):
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.split()
            if len(fields) < 3:
                raise ValueError(f"Invalid BED line {number}")
            c, start, end = fields[:3]
            start, end = int(start), int(end)
            if chrom is None:
                chrom = c
            if c != chrom:
                raise ValueError("Use one contig per BED file")
            if start < 0 or end <= start or (windows and start < windows[-1][1]):
                raise ValueError(f"Invalid, unordered or overlapping BED interval at line {number}")
            windows.append((start, end))
    if not windows:
        raise ValueError("No BED intervals")
    return chrom, windows


def valid_non_diploid(gt, allele_count):
    """Recognise well-formed non-diploid GTs with valid allele indices."""
    if not re.fullmatch(rb"(?:0|[1-9][0-9]*|\.)(?:[/|](?:0|[1-9][0-9]*|\.))*", gt):
        return False
    alleles = re.split(rb"[/|]", gt)
    return len(alleles) != 2 and all(
        a == b"." or a in (b"0", b"1")[:allele_count] for a in alleles
    )


def convert(input_file, bed, outdir, keep_raw=False, save_positions=False,
            non_diploid="error"):
    if non_diploid not in ("error", "missing"):
        raise ValueError("Invalid non-diploid policy")
    chrom, windows = read_windows(bed)
    samples = bcftools("query", "-l", input_file).splitlines()
    if not samples or len(set(samples)) != len(samples) or any(not s or any(c.isspace() for c in s) for s in samples):
        raise ValueError("Require unique nonempty sample IDs without whitespace")
    if keep_raw and any(not re.fullmatch(r"[A-Za-z0-9_.-]+", s) or s in (".", "..") for s in samples):
        raise ValueError("--raw requires portable sample IDs (letters, numbers, _, ., -)")
    header = bcftools("view", "-h", input_file)
    if not re.search(r"^##FORMAT=<ID=GT,", header, re.M):
        raise ValueError("Input must define FORMAT/GT and contain diploid hard calls")
    stats = bcftools("index", "-s", input_file)
    if not any(line.split()[0] == chrom for line in stats.splitlines() if line.strip()):
        raise ValueError(f"Contig {chrom} has no indexed records in the VCF")
    # Check bounds when a reference length is declared. The BED itself remains
    # the source of interval coordinates (e.g. it may have been built from .fai).
    for line in header.splitlines():
        if not line.startswith("##contig=<"):
            continue
        name = re.search(r'(?:<|,)ID=("[^"]+"|[^,>]+)', line)
        length = re.search(r'(?:<|,)length="?(\d+)"?(?=[,>])', line, re.I)
        if name and name.group(1).strip('"') == chrom and length and windows[-1][1] > int(length.group(1)):
            raise ValueError("BED exceeds the declared reference length")
    if outdir.exists():
        raise ValueError(f"Output directory already exists: {outdir}")
    outdir.parent.mkdir(parents=True, exist_ok=True)

    # Write to a temporary sibling directory; publish only after successful conversion.
    with tempfile.TemporaryDirectory(prefix=".vcf-fasta-", dir=outdir.parent) as td:
        stage = Path(td) / "output"
        stage.mkdir()
        # Save canonical BED3 and query that exact file (even if input has comments).
        canonical_bed = stage / "selected_windows.bed"
        with canonical_bed.open("w") as out:
            for start, end in windows:
                out.write(f"{chrom}\t{start}\t{end}\n")
        raw = stage / "raw"
        raw.mkdir()
        paths = [raw / f"{i}.seq" for i in range(len(samples))]
        buffers = [bytearray() for _ in samples]
        missing = [0] * len(samples)
        het = [0] * len(samples)
        non_diploid_masked = [0] * len(samples)
        # Per-window counts: retained, variable, all missing.
        counts = [[0, 0, 0] for _ in windows]
        retained = previous = w = skipped = variable = all_missing = 0

        with ExitStack() as stack:
            files = [stack.enter_context(path.open("wb")) for path in paths]
            positions = stack.enter_context(gzip.open(stage / "positions.tsv.gz", "wt", compresslevel=3)) if save_positions else None
            if positions:
                positions.write("offset\tchrom\tpos1\n")

            def flush():
                for handle, buf in zip(files, buffers):
                    handle.write(buf)
                    buf.clear()

            # GT is decoded explicitly rather than relying on a caller-specific
            # consensus convention. -u allows INFO/END to be absent from headers.
            cmd = ["bcftools", "query", "-u", "-R", str(canonical_bed), "--regions-overlap", "0",
                   "-f", "%CHROM\\t%POS\\t%REF\\t%ALT\\t%INFO/END[\\t%GT]\\n", str(input_file)]
            proc = subprocess.Popen(cmd, stdout=subprocess.PIPE)
            try:
                for line in proc.stdout:
                    fields = line.rstrip(b"\n").split(b"\t")
                    if len(fields) != len(samples) + 5:
                        raise ValueError("Unexpected query field count; verify FORMAT/GT and sample count")
                    c, pos_s, ref, alt, end = fields[:5]
                    pos = int(pos_s)
                    ref, alt = ref.upper(), alt.upper()
                    if c.decode() != chrom:
                        raise ValueError(f"Unexpected contig at {c!r}:{pos}")
                    # gVCF reference blocks are not a per-position genotype alignment.
                    if b"<NON_REF>" in alt.split(b",") or b"<*>" in alt.split(b",") or (alt == b"." and end != b"." and int(end) > pos):
                        raise ValueError(f"gVCF reference block/symbolic reference allele at {chrom}:{pos}; use a joint-called per-site VCF")
                    if (ref, alt) not in TABLES:
                        skipped += 1
                        continue
                    if pos <= previous:
                        raise ValueError(f"Duplicate or unordered eligible record at {chrom}:{pos}; normalize/resolve duplicates upstream")
                    previous = pos
                    p0 = pos - 1
                    while w < len(windows) and p0 >= windows[w][1]:
                        w += 1
                    if w == len(windows) or p0 < windows[w][0]:
                        raise ValueError(f"Record outside BED intervals: {chrom}:{pos}")
                    table = TABLES[ref, alt]
                    seen = set()
                    for i, gt in enumerate(fields[5:]):
                        try:
                            base = table[gt]
                        except KeyError:
                            if non_diploid == "missing" and valid_non_diploid(gt, 1 if alt == b"." else 2):
                                base = MISSING
                                non_diploid_masked[i] += 1
                            else:
                                raise ValueError(f"Invalid/non-diploid GT {gt!r} for {samples[i]} at {chrom}:{pos}") from None
                        buffers[i].append(base)
                        if base == MISSING:
                            missing[i] += 1
                        else:
                            seen.add(base)
                            if base in HET:
                                het[i] += 1
                    is_variable = len(seen) > 1 or bool(seen & HET)
                    is_empty = not seen
                    counts[w][0] += 1
                    counts[w][1] += is_variable
                    counts[w][2] += is_empty
                    variable += is_variable
                    all_missing += is_empty
                    if positions:
                        positions.write(f"{retained}\t{chrom}\t{pos}\n")
                    retained += 1
                    if retained % BLOCK == 0:
                        flush()
                    if retained % 1_000_000 == 0:
                        print(f"{chrom}: {retained:,} retained columns", file=sys.stderr)
                if proc.wait() != 0:
                    raise RuntimeError("bcftools query failed")
                flush()
            finally:
                if proc.poll() is None:
                    proc.terminate()
                proc.stdout.close()
                proc.wait()

        if not retained:
            raise ValueError("No eligible SNP or reference-only records in the requested windows")
        # Each sample is spooled to disk, so RAM does not scale with alignment length.
        with (stage / "alignment.fasta").open("wb") as fasta:
            for sample, path in zip(samples, paths):
                if path.stat().st_size != retained:
                    raise RuntimeError(f"Sequence length mismatch for {sample}")
                fasta.write(f">{sample}\n".encode())
                with path.open("rb") as source:
                    shutil.copyfileobj(source, fasta)
                fasta.write(b"\n")
        if keep_raw:
            # Avoid collisions with the numbered temporary names when sample IDs are numeric.
            final_raw = stage / "sequences"
            final_raw.mkdir()
            for sample, path in zip(samples, paths):
                path.rename(final_raw / f"{sample}.seq")
        shutil.rmtree(raw)

        with (stage / "windows.tsv").open("w") as out:
            out.write("chrom\tstart\tend\twindow_offset_start\twindow_offset_end\tretained_positions\tpositional_completeness\tvariable_positions\tall_missing_positions\n")
            offset = 0
            for (start, end), (n, v, empty) in zip(windows, counts):
                out.write(f"{chrom}\t{start}\t{end}\t{offset}\t{offset+n}\t{n}\t{n/(end-start):.8f}\t{v}\t{empty}\n")
                offset += n
        with (stage / "sample_qc.tsv").open("w") as out:
            out.write("sample\tcolumns\tmissing\theterozygous\tmissing_fraction\tnon_diploid_masked\n")
            for s, m, h, nd in zip(samples, missing, het, non_diploid_masked):
                out.write(f"{s}\t{retained}\t{m}\t{h}\t{m/retained:.8f}\t{nd}\n")
        summary = {"chromosome": chrom, "samples": len(samples), "windows": len(windows),
                   "sampled_reference_bp": sum(b-a for a, b in windows), "retained_positions": retained,
                   "variable_positions": variable, "observed_invariant_positions": retained-variable-all_missing,
                   "all_missing_positions": all_missing, "skipped_unsupported_records": skipped,
                   "non_diploid_policy": non_diploid,
                   "non_diploid_genotypes_masked": sum(non_diploid_masked),
                   "samples_with_non_diploid_genotypes_masked": sum(n > 0 for n in non_diploid_masked),
                   "missing_genotypes": sum(missing), "heterozygous_genotypes": sum(het),
                   "missing_fraction": f"{sum(missing)/(retained*len(samples)):.8f}"}
        with (stage / "summary.tsv").open("w") as out:
            for k, v in summary.items():
                out.write(f"{k}\t{v}\n")
        # Preserve VCF column order explicitly for concatenation or downstream QC.
        (stage / "samples.txt").write_text("\n".join(samples) + "\n")
        stage.rename(outdir)
    print(f"{chrom}: {len(samples)} samples, {retained:,} columns, {len(windows)} windows -> {outdir}")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("-i", "--input", required=True, type=Path, help="Indexed VCF.gz or BCF")
    p.add_argument("-w", "--windows", required=True, type=Path, help="Sorted nonoverlapping single-contig BED")
    p.add_argument("-o", "--output-dir", required=True, type=Path, help="New output directory")
    p.add_argument("--raw", action="store_true", help="Also retain one headerless .seq per individual")
    p.add_argument("--positions", action="store_true", help="Write compressed exact alignment-offset to genomic-position map")
    p.add_argument("--non-diploid", choices=("error", "missing"), default="error",
                   help="Reject non-diploid GTs (default), or mask valid non-diploid GTs as N; malformed GTs always fail")
    a = p.parse_args()
    convert(a.input, a.windows, a.output_dir, a.raw, a.positions, a.non_diploid)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, RuntimeError, subprocess.CalledProcessError) as exc:
        sys.exit(f"Error: {exc}")
