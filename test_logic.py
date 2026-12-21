#!/usr/bin/env python3
"""Local tests of Python logic using a simulated bcftools query stream.
The integration smoke test separately exercises actual bcftools.
"""
import csv
import gzip
import importlib.util
import io
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]


def load(name, file):
    spec = importlib.util.spec_from_file_location(name, ROOT / file)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


windows = load("windows", "generate_vcf-windows.py")
conv = load("conv", "vcf_windows_to_fasta.py")

HEADER = "\n".join(line for line in (ROOT / "tests/example.vcf").read_text().splitlines() if line.startswith("#"))
QUERY = b"""chr1\t1\tA\t.\t.\t0/0\t./.
chr1\t2\tC\tT\t.\t0/1\t1|1
chr1\t3\tA\tAT\t.\t0/1\t0/0
chr1\t4\tG\tC\t.\t1|0\t0/0
chr1\t7\tT\tA\t.\t1/1\t0|1
chr1\t8\tG\tA,C\t.\t1/2\t0/1
chr1\t9\tA\tG\t.\t./1\t1/0
chr1\t10\tT\t.\t.\t0/0\t./.
"""


class FakeQuery:
    def __init__(self, data, code=0):
        self.stdout = io.BytesIO(data)
        self.code = code

    def wait(self):
        return self.code

    def poll(self):
        return self.code

    def terminate(self):
        pass


def fake_bcftools(*args):
    return {("query", "-l"): "A\nB\n", ("view", "-h"): HEADER,
            ("index", "-s"): "chr1\t16\t10\nchr2\t8\t2\n"}[args[:2]]


class TestLogic(unittest.TestCase):
    def test_full_windows(self):
        self.assertEqual(list(windows.intervals(16, 6, 4)), [(0, 4), (6, 10), (12, 16)])
        self.assertEqual(list(windows.intervals(10, 6, 4)), [(0, 4), (6, 10)])
        self.assertEqual(list(windows.intervals(9, 6, 4)), [(0, 4)])
        self.assertEqual(windows.header_lengths(HEADER), {"chr1": 16, "chr2": 8})
        with self.assertRaises(ValueError):
            list(windows.intervals(16, 3, 4))

    def test_all_ambiguities(self):
        for pair, expected in {"AC": "M", "AG": "R", "AT": "W", "CG": "S", "CT": "Y", "GT": "K"}.items():
            for ref, alt in (pair, pair[::-1]):
                table = conv.TABLES[(ref.encode(), alt.encode())]
                for gt in (b"0/1", b"1/0", b"0|1", b"1|0"):
                    self.assertEqual(chr(table[gt]), expected)
                self.assertEqual(chr(table[b"0/0"]), ref)
                self.assertEqual(chr(table[b"1|1"]), alt)
                for gt in (b".", b"./.", b".|.", b"0/.", b"./1", b"1|."):
                    self.assertEqual(chr(table[gt]), "N")
                self.assertNotIn(b"0", table)
                self.assertNotIn(b"0/1/1", table)

    def run_conversion(self, data=QUERY, code=0, expect_error=None):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            bed = root / "test.bed"
            bed.write_text("chr1\t0\t4\nchr1\t6\t10\nchr1\t12\t16\n")
            with patch.object(conv, "bcftools", side_effect=fake_bcftools), patch.object(conv.subprocess, "Popen", return_value=FakeQuery(data, code)):
                if expect_error:
                    with self.assertRaisesRegex((ValueError, RuntimeError), expect_error):
                        conv.convert(root / "test.bcf", bed, root / "out", True, True)
                    self.assertFalse((root / "out").exists())
                    return
                conv.convert(root / "test.bcf", bed, root / "out", True, True)
            out = root / "out"
            self.assertEqual((out / "alignment.fasta").read_text(), ">A\nAYSANT\n>B\nNTGWRN\n")
            self.assertEqual((out / "sequences/A.seq").read_bytes(), b"AYSANT")
            self.assertEqual((out / "sequences/B.seq").read_bytes(), b"NTGWRN")
            with (out / "windows.tsv").open() as f:
                rows = list(csv.DictReader(f, delimiter="\t"))
            self.assertEqual([(r["window_offset_start"], r["window_offset_end"]) for r in rows], [("0", "3"), ("3", "6"), ("6", "6")])
            with gzip.open(out / "positions.tsv.gz", "rt") as f:
                pos = list(csv.DictReader(f, delimiter="\t"))
            self.assertEqual([int(r["pos1"]) for r in pos], [1, 2, 4, 7, 9, 10])
            self.assertEqual([int(r["offset"]) for r in pos], list(range(6)))
            summary = dict(line.split("\t") for line in (out / "summary.tsv").read_text().splitlines())
            self.assertEqual(summary["skipped_unsupported_records"], "2")
            self.assertEqual(summary["variable_positions"], "4")
            self.assertEqual(summary["missing_genotypes"], "3")
            self.assertEqual(summary["heterozygous_genotypes"], "4")

    def test_conversion(self):
        self.run_conversion()

    def test_duplicate(self):
        self.run_conversion(QUERY + QUERY.splitlines()[0] + b"\n", expect_error="Duplicate or unordered")

    def test_gvcf(self):
        self.run_conversion(QUERY.replace(b"A\t.\t.\t0/0", b"A\t<NON_REF>\t4\t0/0", 1), expect_error="gVCF")

    def test_invalid_ploidy(self):
        self.run_conversion(QUERY.replace(b"0/1\t1|1", b"0\t1|1", 1), expect_error="non-diploid")

    def test_non_diploid_policy(self):
        for gt in (b"0", b"1", b"0/1/1", b"0|1|."):
            self.assertTrue(conv.valid_non_diploid(gt, 2))
        for gt in (b"2", b"0/2/1", b"0//1", b"abc", b"0/1"):
            self.assertFalse(conv.valid_non_diploid(gt, 2))
        self.assertFalse(conv.valid_non_diploid(b"1", 1))

    def test_mask_non_diploid(self):
        data = QUERY.replace(b"0/1\t1|1", b"0\t1|1", 1)
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            bed = root / "test.bed"
            bed.write_text("chr1\t0\t4\nchr1\t6\t10\nchr1\t12\t16\n")
            with patch.object(conv, "bcftools", side_effect=fake_bcftools), patch.object(conv.subprocess, "Popen", return_value=FakeQuery(data)):
                conv.convert(root / "test.bcf", bed, root / "out", True, True, "missing")
            out = root / "out"
            self.assertEqual((out / "alignment.fasta").read_text(), ">A\nANSANT\n>B\nNTGWRN\n")
            summary = dict(line.split("\t") for line in (out / "summary.tsv").read_text().splitlines())
            self.assertEqual(summary["non_diploid_genotypes_masked"], "1")
            self.assertEqual(summary["missing_genotypes"], "4")
            with (out / "sample_qc.tsv").open() as f:
                rows = list(csv.DictReader(f, delimiter="\t"))
            self.assertEqual([r["non_diploid_masked"] for r in rows], ["1", "0"])
            for invalid in (b"2", b"0//1", b"0/2/1"):
                bad = QUERY.replace(b"0/1\t1|1", invalid + b"\t1|1", 1)
                with patch.object(conv, "bcftools", side_effect=fake_bcftools), patch.object(conv.subprocess, "Popen", return_value=FakeQuery(bad)):
                    with self.assertRaisesRegex(ValueError, "Invalid/non-diploid"):
                        conv.convert(root / "test.bcf", bed, root / "bad", non_diploid="missing")
                self.assertFalse((root / "bad").exists())

    def test_failed_query(self):
        self.run_conversion(code=1, expect_error="query failed")

    def test_overlapping_bed(self):
        with tempfile.TemporaryDirectory() as temp:
            bed = Path(temp) / "test.bed"
            bed.write_text("chr1\t0\t5\nchr1\t4\t10\n")
            with self.assertRaisesRegex(ValueError, "overlapping"):
                conv.read_windows(bed)


if __name__ == "__main__":
    unittest.main()
