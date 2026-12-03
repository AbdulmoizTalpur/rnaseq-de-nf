#!/usr/bin/env python3
"""Unit tests for bin/validate_samplesheet.py."""

from __future__ import annotations

import csv
import sys
import tempfile
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
BIN_DIR = REPO_ROOT / "bin"
sys.path.insert(0, str(BIN_DIR))

from validate_samplesheet import SamplesheetError, validate_samplesheet  # noqa: E402


class TestValidateSamplesheet(unittest.TestCase):
    def setUp(self) -> None:
        self.tmpdir = tempfile.TemporaryDirectory()
        self.tmp_path = Path(self.tmpdir.name)

    def tearDown(self) -> None:
        self.tmpdir.cleanup()

    def _write_csv(self, name: str, content: str) -> Path:
        p = self.tmp_path / name
        p.write_text(content, encoding="utf-8", newline="\n")
        return p

    def test_valid_single_end(self) -> None:
        in_csv = self._write_csv(
            "se.csv",
            "sample,condition,fastq_1,fastq_2\n"
            "CTRL_1,control,reads/c1.fastq.gz,\n"
            "CTRL_2,control,reads/c2.fq.gz,\n"
            "TRT_1,treated,reads/t1.fastq.gz,\n"
            "TRT_2,treated,reads/t2.fastq,\n",
        )
        out_csv = self.tmp_path / "out_se.csv"
        rows = validate_samplesheet(in_csv, out_csv, self.tmp_path, skip_file_check=True)
        self.assertEqual(len(rows), 4)
        self.assertTrue(out_csv.exists())
        with open(out_csv, "r", encoding="utf-8") as fh:
            parsed = list(csv.DictReader(fh))
        self.assertEqual(parsed[0]["sample"], "CTRL_1")
        self.assertEqual(parsed[0]["fastq_2"], "")

    def test_valid_paired_end(self) -> None:
        in_csv = self._write_csv(
            "pe.csv",
            "sample,condition,fastq_1,fastq_2\n"
            "CTRL_1,control,reads/c1_1.fastq.gz,reads/c1_2.fastq.gz\n"
            "CTRL_2,control,reads/c2_1.fastq.gz,reads/c2_2.fastq.gz\n"
            "TRT_1,treated,reads/t1_1.fastq.gz,reads/t1_2.fastq.gz\n"
            "TRT_2,treated,reads/t2_1.fastq.gz,reads/t2_2.fastq.gz\n",
        )
        out_csv = self.tmp_path / "out_pe.csv"
        rows = validate_samplesheet(in_csv, out_csv, self.tmp_path, skip_file_check=True)
        self.assertEqual(len(rows), 4)
        self.assertTrue(rows[0]["fastq_2"].endswith("c1_2.fastq.gz"))

    def test_bundled_test_samplesheet_exists_and_validates(self) -> None:
        bundled = REPO_ROOT / "data" / "test" / "samplesheet.csv"
        if not bundled.exists():
            self.skipTest("Bundled test samplesheet not present yet")
        out_csv = self.tmp_path / "bundled_validated.csv"
        rows = validate_samplesheet(bundled, out_csv, REPO_ROOT, skip_file_check=False)
        self.assertGreaterEqual(len(rows), 4)
        for row in rows:
            self.assertTrue(Path(row["fastq_1"]).exists(), f"Missing {row['fastq_1']}")
            if row["fastq_2"]:
                self.assertTrue(Path(row["fastq_2"]).exists(), f"Missing {row['fastq_2']}")

    def test_reject_missing_columns(self) -> None:
        in_csv = self._write_csv(
            "bad_cols.csv",
            "sample,condition,fastq_1\n"
            "S1,ctrl,a.fastq.gz\n",
        )
        with self.assertRaises(SamplesheetError):
            validate_samplesheet(in_csv, self.tmp_path / "out.csv", self.tmp_path, skip_file_check=True)

    def test_reject_duplicate_sample_ids(self) -> None:
        in_csv = self._write_csv(
            "dup.csv",
            "sample,condition,fastq_1,fastq_2\n"
            "S1,ctrl,a.fastq.gz,\n"
            "S1,ctrl,b.fastq.gz,\n"
            "S2,trt,c.fastq.gz,\n"
            "S3,trt,d.fastq.gz,\n",
        )
        with self.assertRaises(SamplesheetError):
            validate_samplesheet(in_csv, self.tmp_path / "out.csv", self.tmp_path, skip_file_check=True)

    def test_reject_invalid_sample_chars(self) -> None:
        in_csv = self._write_csv(
            "bad_id.csv",
            "sample,condition,fastq_1,fastq_2\n"
            "S 1,ctrl,a.fastq.gz,\n"
            "S2,ctrl,b.fastq.gz,\n"
            "S3,trt,c.fastq.gz,\n"
            "S4,trt,d.fastq.gz,\n",
        )
        with self.assertRaises(SamplesheetError):
            validate_samplesheet(in_csv, self.tmp_path / "out.csv", self.tmp_path, skip_file_check=True)

    def test_reject_single_condition(self) -> None:
        in_csv = self._write_csv(
            "one_cond.csv",
            "sample,condition,fastq_1,fastq_2\n"
            "S1,ctrl,a.fastq.gz,\n"
            "S2,ctrl,b.fastq.gz,\n",
        )
        with self.assertRaises(SamplesheetError):
            validate_samplesheet(in_csv, self.tmp_path / "out.csv", self.tmp_path, skip_file_check=True)

    def test_reject_under_replicated_condition(self) -> None:
        in_csv = self._write_csv(
            "one_rep.csv",
            "sample,condition,fastq_1,fastq_2\n"
            "S1,ctrl,a.fastq.gz,\n"
            "S2,ctrl,b.fastq.gz,\n"
            "S3,trt,c.fastq.gz,\n",
        )
        with self.assertRaises(SamplesheetError):
            validate_samplesheet(in_csv, self.tmp_path / "out.csv", self.tmp_path, skip_file_check=True)

    def test_reject_invalid_fastq_extension(self) -> None:
        in_csv = self._write_csv(
            "bad_ext.csv",
            "sample,condition,fastq_1,fastq_2\n"
            "S1,ctrl,a.bam,\n"
            "S2,ctrl,b.fastq.gz,\n"
            "S3,trt,c.fastq.gz,\n"
            "S4,trt,d.fastq.gz,\n",
        )
        with self.assertRaises(SamplesheetError):
            validate_samplesheet(in_csv, self.tmp_path / "out.csv", self.tmp_path, skip_file_check=True)

    def test_reject_identical_paired_reads(self) -> None:
        in_csv = self._write_csv(
            "same_mates.csv",
            "sample,condition,fastq_1,fastq_2\n"
            "S1,ctrl,a.fastq.gz,a.fastq.gz\n"
            "S2,ctrl,b1.fastq.gz,b2.fastq.gz\n"
            "S3,trt,c1.fastq.gz,c2.fastq.gz\n"
            "S4,trt,d1.fastq.gz,d2.fastq.gz\n",
        )
        with self.assertRaises(SamplesheetError):
            validate_samplesheet(in_csv, self.tmp_path / "out.csv", self.tmp_path, skip_file_check=True)

    def test_reject_missing_file_on_disk(self) -> None:
        in_csv = self._write_csv(
            "missing_file.csv",
            "sample,condition,fastq_1,fastq_2\n"
            "S1,ctrl,nonexistent_1.fastq.gz,\n"
            "S2,ctrl,nonexistent_2.fastq.gz,\n"
            "S3,trt,nonexistent_3.fastq.gz,\n"
            "S4,trt,nonexistent_4.fastq.gz,\n",
        )
        with self.assertRaises(SamplesheetError):
            validate_samplesheet(in_csv, self.tmp_path / "out.csv", self.tmp_path, skip_file_check=False)


if __name__ == "__main__":
    unittest.main()
