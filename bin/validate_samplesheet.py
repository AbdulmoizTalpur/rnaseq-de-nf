#!/usr/bin/env python3
"""Validate and normalize RNA-seq samplesheet CSV for rnaseq-de-nf."""

from __future__ import annotations

import argparse
import csv
import re
import sys
from collections import Counter
from pathlib import Path
from typing import Dict, List


REQUIRED_COLUMNS = ["sample", "condition", "fastq_1", "fastq_2"]
VALID_ID_RE = re.compile(r"^[A-Za-z0-9_-]+$")
VALID_FASTQ_EXTS = (".fastq.gz", ".fq.gz", ".fastq", ".fq")
REMOTE_PREFIXES = ("http://", "https://", "ftp://", "s3://", "gs://")


class SamplesheetError(ValueError):
    """Raised when samplesheet validation fails."""


def has_valid_fastq_ext(path_str: str) -> bool:
    lower = path_str.lower()
    return any(lower.endswith(ext) for ext in VALID_FASTQ_EXTS)


def resolve_fastq_path(raw_path: str, project_dir: Path, skip_file_check: bool) -> str:
    if raw_path.startswith(REMOTE_PREFIXES):
        return raw_path

    candidate = Path(raw_path)
    if candidate.is_absolute():
        if not skip_file_check and not candidate.exists():
            raise SamplesheetError(f"FASTQ file not found: {candidate}")
        return candidate.as_posix()

    cwd_candidate = Path.cwd() / candidate
    proj_candidate = project_dir / candidate

    if not skip_file_check:
        if cwd_candidate.exists():
            return cwd_candidate.resolve().as_posix()
        if proj_candidate.exists():
            return proj_candidate.resolve().as_posix()
        raise SamplesheetError(
            f"FASTQ file not found relative to CWD ({cwd_candidate}) or projectDir ({proj_candidate})"
        )

    # When running inside an isolated container where projectDir is not mounted,
    # normalize relative paths against projectDir so Nextflow's host driver can stage them.
    return (project_dir / candidate).as_posix()


def validate_samplesheet(
    input_path: Path,
    output_path: Path,
    project_dir: Path,
    skip_file_check: bool = False,
) -> List[Dict[str, str]]:
    if not input_path.exists():
        raise SamplesheetError(f"Samplesheet file does not exist: {input_path}")

    with open(input_path, "r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh)
        if reader.fieldnames is None:
            raise SamplesheetError("Samplesheet is empty or missing a CSV header row.")

        fieldnames = [f.strip() for f in reader.fieldnames]
        missing = [col for col in REQUIRED_COLUMNS if col not in fieldnames]
        if missing:
            raise SamplesheetError(
                f"Missing required column(s): {', '.join(missing)}. "
                f"Expected header: {', '.join(REQUIRED_COLUMNS)}"
            )

        rows: List[Dict[str, str]] = []
        seen_samples = set()
        condition_counts: Counter[str] = Counter()
        layouts = set()

        for row_idx, raw_row in enumerate(reader, start=2):
            # Normalize keys in case of header whitespace
            row = {k.strip(): (v.strip() if v is not None else "") for k, v in raw_row.items()}
            if not any(row.values()):
                continue

            sample = row.get("sample", "")
            condition = row.get("condition", "")
            fastq_1 = row.get("fastq_1", "")
            fastq_2 = row.get("fastq_2", "")

            if not sample:
                raise SamplesheetError(f"Row {row_idx}: 'sample' must not be empty.")
            if not VALID_ID_RE.match(sample):
                raise SamplesheetError(
                    f"Row {row_idx}: invalid sample ID '{sample}'. "
                    "Use only letters, numbers, underscores (_), and hyphens (-)."
                )
            if sample in seen_samples:
                raise SamplesheetError(f"Row {row_idx}: duplicate sample ID '{sample}'.")
            seen_samples.add(sample)

            if not condition:
                raise SamplesheetError(f"Row {row_idx}: 'condition' must not be empty.")
            if not VALID_ID_RE.match(condition):
                raise SamplesheetError(
                    f"Row {row_idx}: invalid condition '{condition}'. "
                    "Use only letters, numbers, underscores (_), and hyphens (-)."
                )
            condition_counts[condition] += 1

            if not fastq_1:
                raise SamplesheetError(f"Row {row_idx}: 'fastq_1' must not be empty.")
            if not has_valid_fastq_ext(fastq_1):
                raise SamplesheetError(
                    f"Row {row_idx}: 'fastq_1' ({fastq_1}) must end with one of {VALID_FASTQ_EXTS}."
                )

            resolved_1 = resolve_fastq_path(fastq_1, project_dir, skip_file_check)
            resolved_2 = ""
            if fastq_2:
                if not has_valid_fastq_ext(fastq_2):
                    raise SamplesheetError(
                        f"Row {row_idx}: 'fastq_2' ({fastq_2}) must end with one of {VALID_FASTQ_EXTS}."
                    )
                resolved_2 = resolve_fastq_path(fastq_2, project_dir, skip_file_check)
                if resolved_1 == resolved_2 or fastq_1 == fastq_2:
                    raise SamplesheetError(
                        f"Row {row_idx}: 'fastq_1' and 'fastq_2' cannot point to the same file ({fastq_1})."
                    )
                layouts.add("PAIRED")
            else:
                layouts.add("SINGLE")

            rows.append(
                {
                    "sample": sample,
                    "condition": condition,
                    "fastq_1": resolved_1,
                    "fastq_2": resolved_2,
                }
            )

    if not rows:
        raise SamplesheetError("Samplesheet contains zero data rows.")

    if len(condition_counts) < 2:
        raise SamplesheetError(
            f"At least 2 distinct conditions are required for differential expression, "
            f"found {len(condition_counts)}: {list(condition_counts.keys())}."
        )

    under_replicated = {c: n for c, n in condition_counts.items() if n < 2}
    if under_replicated:
        raise SamplesheetError(
            f"Each condition requires at least 2 biological replicates for DESeq2 dispersion estimation. "
            f"Insufficient replicates for: {under_replicated}"
        )

    if len(layouts) > 1:
        print(
            "[WARNING] Mixed single-end and paired-end samples detected in samplesheet.",
            file=sys.stderr,
        )

    output_path.parent.mkdir(parents=True, exist_ok=True)
    with open(output_path, "w", encoding="utf-8", newline="\n") as out_fh:
        writer = csv.DictWriter(out_fh, fieldnames=REQUIRED_COLUMNS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

    return rows


def parse_args(argv: List[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Validate RNA-seq samplesheet CSV.")
    parser.add_argument("--input", required=True, help="Path to input samplesheet CSV")
    parser.add_argument("--output", required=True, help="Path to output validated CSV")
    parser.add_argument(
        "--project-dir",
        default=".",
        help="Base project directory used to resolve relative FASTQ paths",
    )
    parser.add_argument(
        "--skip-file-check",
        action="store_true",
        help="Skip on-disk FASTQ existence check (useful inside isolated containers or unit tests)",
    )
    return parser.parse_args(argv)


def main(argv: List[str] | None = None) -> int:
    args = parse_args(argv)
    try:
        rows = validate_samplesheet(
            input_path=Path(args.input),
            output_path=Path(args.output),
            project_dir=Path(args.project_dir),
            skip_file_check=args.skip_file_check,
        )
    except SamplesheetError as err:
        print(f"ERROR: Samplesheet validation failed: {err}", file=sys.stderr)
        return 1

    print(f"Validated {len(rows)} samples successfully -> {args.output}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
