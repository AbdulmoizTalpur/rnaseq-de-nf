#!/usr/bin/env python3
"""Verify BioContainers/Docker tags and fetch/subsample GSE110004 + Ensembl yeast reference."""

from __future__ import annotations

import concurrent.futures
import csv
import gzip
import hashlib
import io
import json
import os
import re
import sys
import time
import urllib.error
import urllib.request
import zlib
from pathlib import Path
from typing import Dict, List, Optional, Tuple


USER_AGENT = "rnaseq-de-nf-setup/1.0"
MAX_TOTAL_BYTES = 18 * 1024 * 1024  # Target strictly under 20 MB (cap at 18 MB)
HARD_LIMIT_BYTES = 20 * 1024 * 1024

QUAY_TOOLS = {
    "fastqc": ["0.12.1--hdfd78af_0", "0.12.1--"],
    "fastp": ["0.24.0--heae3180_1", "0.23.4--h5f740d0_0", "0.24.", "0.23.4--"],
    "salmon": ["1.10.3--h6dccd9a_2", "1.10.3--"],
    "multiqc": ["1.27--pyhdfd78af_0", "1.27.", "1.25.2--pyhdfd78af_0", "1.25--pyhdfd78af_0", "1.25"],
}

ENSEMBL_CANDIDATES = [
    (
        "113",
        "http://ftp.ensembl.org/pub/release-113/fasta/saccharomyces_cerevisiae/cdna/Saccharomyces_cerevisiae.R64-1-1.cdna.all.fa.gz",
    ),
    (
        "113",
        "https://ftp.ensembl.org/pub/release-113/fasta/saccharomyces_cerevisiae/cdna/Saccharomyces_cerevisiae.R64-1-1.cdna.all.fa.gz",
    ),
    (
        "112",
        "http://ftp.ensembl.org/pub/release-112/fasta/saccharomyces_cerevisiae/cdna/Saccharomyces_cerevisiae.R64-1-1.cdna.all.fa.gz",
    ),
    (
        "111",
        "http://ftp.ensembl.org/pub/release-111/fasta/saccharomyces_cerevisiae/cdna/Saccharomyces_cerevisiae.R64-1-1.cdna.all.fa.gz",
    ),
]


def http_get_text(url: str, timeout: int = 90, retries: int = 3) -> str:
    last_err: Optional[Exception] = None
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return resp.read().decode("utf-8")
        except Exception as err:
            last_err = err
            if attempt < retries:
                print(f"[HTTP] Attempt {attempt} failed for {url}: {err}; retrying...")
                time.sleep(2 * attempt)
    raise RuntimeError(f"Failed GET {url} after {retries} attempts: {last_err}") from last_err


def http_get_json(url: str, timeout: int = 90, retries: int = 3) -> dict:
    return json.loads(http_get_text(url, timeout=timeout, retries=retries))


def verify_quay_tags() -> Dict[str, str]:
    verified: Dict[str, str] = {}
    for tool, preferences in QUAY_TOOLS.items():
        url = f"https://quay.io/api/v1/repository/biocontainers/{tool}/tag/?onlyActiveTags=true&limit=100"
        data = http_get_json(url)
        active_names = [t["name"] for t in data.get("tags", [])]
        chosen: Optional[str] = None
        for pref in preferences:
            if "--" in pref and not pref.endswith("--"):
                if pref in active_names:
                    chosen = pref
                    break
            else:
                matches = [name for name in active_names if name.startswith(pref)]
                if matches:
                    if tool == "multiqc":
                        py_matches = [m for m in matches if "pyhdfd78af" in m]
                        chosen = py_matches[0] if py_matches else matches[0]
                    else:
                        chosen = matches[0]
                    break
        if not chosen:
            raise RuntimeError(
                f"Could not find an active Quay.io tag for biocontainers/{tool} matching {preferences}. "
                f"Sample active tags: {active_names[:10]}"
            )
        verified[tool] = f"quay.io/biocontainers/{tool}:{chosen}"
        print(f"[Quay.io] Verified {tool}: {verified[tool]}")
    return verified


def verify_micromamba_tag() -> str:
    candidates = ["2.0.5", "2.0"]
    url = "https://hub.docker.com/v2/repositories/mambaorg/micromamba/tags/?page_size=50"
    try:
        data = http_get_json(url)
        names = [r["name"] for r in data.get("results", [])]
        for c in candidates:
            if c in names:
                print(f"[DockerHub] Verified mambaorg/micromamba:{c}")
                return f"mambaorg/micromamba:{c}"
        for n in names:
            if n.startswith("2.") and re.fullmatch(r"2\.\d+(?:\.\d+)?", n):
                print(f"[DockerHub] Verified mambaorg/micromamba:{n}")
                return f"mambaorg/micromamba:{n}"
    except Exception as exc:
        print(f"[DockerHub] Warning checking mambaorg/micromamba: {exc}")
    return "mambaorg/micromamba:2.0.5"


def query_ena_prjna421472() -> List[Dict[str, str]]:
    url = (
        "https://www.ebi.ac.uk/ena/portal/api/filereport?"
        "accession=PRJNA421472&result=read_run&"
        "fields=run_accession,sample_accession,sample_alias,sample_title,experiment_title,library_layout,fastq_ftp,read_count&"
        "format=tsv"
    )
    text = http_get_text(url)
    reader = csv.DictReader(io.StringIO(text), delimiter="\t")
    rows = [dict(r) for r in reader]
    if not rows:
        raise RuntimeError("ENA Portal API returned 0 runs for PRJNA421472")
    print(f"[ENA] Retrieved {len(rows)} runs for PRJNA421472:")
    for r in rows:
        print(
            f"  {r.get('run_accession')} | layout={r.get('library_layout')} | "
            f"alias={r.get('sample_alias')} | title={r.get('sample_title')} | "
            f"exp={r.get('experiment_title')} | reads={r.get('read_count')} | ftp={r.get('fastq_ftp')}"
        )
    return rows


def classify_sample(row: Dict[str, str]) -> Tuple[Optional[str], Optional[str], str]:
    """Return (condition_label, sample_id_hint, prep_type) from ENA metadata."""
    blob = " ".join(
        [
            row.get("sample_alias", ""),
            row.get("sample_title", ""),
            row.get("experiment_title", ""),
        ]
    ).upper()

    prep = "polyA" if "POLYA" in blob else "total"

    if "NO INDUCTION" in blob or "UNINDUCED" in blob:
        cond = "rap1_uninduced"
    elif "INDUCTION 2 HOURS" in blob or "IAA" in blob or "DEPLET" in blob:
        cond = "rap1_depleted"
    elif "INDUCTION 30 MINUTES" in blob:
        cond = "rap1_depleted_30m"
    elif "WILD-TYPE" in blob or "WILD TYPE" in blob or "WT" in blob:
        cond = "wt"
    else:
        cond = None

    rep_match = re.search(r"(?:REPLICATE|REP)[_ ]?(\d+)", blob)
    rep = rep_match.group(1) if rep_match else row.get("run_accession", "1")
    sample_id = f"{cond.upper()}_REP{rep}" if cond else row.get("run_accession", "")
    return cond, sample_id, prep


def select_samples(rows: List[Dict[str, str]]) -> Tuple[str, List[Dict[str, str]]]:
    """Select 4 runs (2 control vs 2 treated) sharing exact same library_layout and library prep."""
    enriched: List[Dict[str, str]] = []
    for r in rows:
        ftp_raw = (r.get("fastq_ftp") or "").strip()
        if not ftp_raw:
            continue
        cond, sid, prep = classify_sample(r)
        if not cond:
            continue
        copy = dict(r)
        copy["_condition"] = cond
        copy["_sample_id"] = sid
        copy["_prep"] = prep
        copy["_layout"] = (r.get("library_layout") or "").strip().upper()
        enriched.append(copy)

    # Prefer SINGLE-end if two conditions have >=2 SE replicates each; else PAIRED.
    # Within a layout, prefer polyA RNA-Seq (highest transcriptomic mapping rate) over total RNA-Seq.
    for preferred_layout in ("SINGLE", "PAIRED"):
        for preferred_prep in ("polyA", "total"):
            pool = [
                r
                for r in enriched
                if r["_layout"] == preferred_layout and r["_prep"] == preferred_prep
            ]
            by_cond: Dict[str, List[Dict[str, str]]] = {}
            for r in pool:
                by_cond.setdefault(r["_condition"], []).append(r)

            pair_candidates = [("rap1_uninduced", "rap1_depleted"), ("wt", "rap1_depleted")]
            for c_ref, c_trt in pair_candidates:
                if len(by_cond.get(c_ref, [])) >= 2 and len(by_cond.get(c_trt, [])) >= 2:
                    ref_reps = sorted(by_cond[c_ref], key=lambda x: x["run_accession"])[:2]
                    trt_reps = sorted(by_cond[c_trt], key=lambda x: x["run_accession"])[:2]
                    selected = ref_reps + trt_reps
                    seen = set()
                    for item in selected:
                        if item["_sample_id"] in seen:
                            item["_sample_id"] = f"{item['_condition'].upper()}_{item['run_accession']}"
                        seen.add(item["_sample_id"])
                    return preferred_layout, selected

    raise RuntimeError(
        "Unable to find 2 conditions with >=2 replicates sharing the same library_layout in PRJNA421472."
    )


def stream_subsample_fastq_gz(ftp_url_part: str, out_path: Path, n_reads: int) -> int:
    """Stream only the first n_reads (4 * n_reads lines) from remote .fastq.gz without full download."""
    urls = (
        [ftp_url_part]
        if ftp_url_part.startswith(("http://", "https://", "ftp://"))
        else [f"http://{ftp_url_part}", f"ftp://{ftp_url_part}"]
    )
    target_lines = n_reads * 4
    out_path.parent.mkdir(parents=True, exist_ok=True)
    last_err: Optional[Exception] = None

    for url in urls:
        for attempt in range(1, 3):
            decomp = zlib.decompressobj(16 + zlib.MAX_WBITS)
            buffer = b""
            lines_written = 0
            try:
                req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
                with urllib.request.urlopen(req, timeout=90) as resp, gzip.open(
                    out_path, "wt", encoding="ascii", compresslevel=9, newline="\n"
                ) as gz_out:
                    while lines_written < target_lines:
                        chunk = resp.read(65536)
                        if not chunk:
                            break
                        data = decomp.decompress(chunk)
                        if not data:
                            continue
                        buffer += data
                        while b"\n" in buffer and lines_written < target_lines:
                            line_bytes, buffer = buffer.split(b"\n", 1)
                            line = line_bytes.rstrip(b"\r").decode("ascii")
                            gz_out.write(line + "\n")
                            lines_written += 1
                            if lines_written % 40000 == 0:
                                print(f"[FASTQ] {out_path.name}: {lines_written // 4}/{n_reads} reads", flush=True)

                    if lines_written < target_lines:
                        tail = decomp.flush()
                        if tail:
                            buffer += tail
                        while buffer and lines_written < target_lines:
                            if b"\n" in buffer:
                                line_bytes, buffer = buffer.split(b"\n", 1)
                            else:
                                line_bytes, buffer = buffer, b""
                            line = line_bytes.rstrip(b"\r").decode("ascii")
                            if line:
                                gz_out.write(line + "\n")
                                lines_written += 1

                if lines_written != target_lines:
                    raise RuntimeError(
                        f"Expected {target_lines} lines from {url}, got {lines_written}"
                    )
                return n_reads
            except Exception as err:
                last_err = err
                if out_path.exists():
                    out_path.unlink()
                print(f"[FASTQ] Attempt {attempt} failed for {url}: {err}")
                time.sleep(2)

    raise RuntimeError(f"Failed streaming {ftp_url_part}: {last_err}") from last_err


def validate_fastq_gz(path: Path, expected_reads: int) -> List[str]:
    """Validate FASTQ integrity and return read ID prefixes."""
    read_ids: List[str] = []
    line_count = 0
    seq_len = 0
    with gzip.open(path, "rt", encoding="ascii") as fh:
        for idx, raw_line in enumerate(fh):
            line = raw_line.rstrip("\r\n")
            mod = idx % 4
            if mod == 0:
                if not line.startswith("@"):
                    raise ValueError(f"{path} line {idx + 1}: expected '@' header, got {line[:30]}")
                # Normalize read ID before space or /1 /2 suffix
                token = line[1:].split()[0]
                token = re.sub(r"/[12]$", "", token)
                read_ids.append(token)
            elif mod == 1:
                seq_len = len(line)
                if seq_len == 0:
                    raise ValueError(f"{path} line {idx + 1}: empty sequence")
            elif mod == 2:
                if not line.startswith("+"):
                    raise ValueError(f"{path} line {idx + 1}: expected '+', got {line[:30]}")
            elif mod == 3:
                if len(line) != seq_len:
                    raise ValueError(
                        f"{path} line {idx + 1}: qual length {len(line)} != seq length {seq_len}"
                    )
            line_count += 1

    if line_count != expected_reads * 4:
        raise ValueError(f"{path}: expected {expected_reads * 4} lines, found {line_count}")
    return read_ids


def download_ensembl_transcriptome(out_path: Path) -> Tuple[str, str]:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    if out_path.exists() and out_path.stat().st_size > 1_000_000:
        try:
            with gzip.open(out_path, "rb") as gz_check:
                while gz_check.read(262144):
                    pass
            print(
                f"[Ensembl] Reusing verified existing transcriptome ({out_path.stat().st_size / (1024*1024):.2f} MB)"
            )
            return "113", "https://ftp.ensembl.org/pub/release-113/fasta/saccharomyces_cerevisiae/cdna/Saccharomyces_cerevisiae.R64-1-1.cdna.all.fa.gz"
        except Exception:
            out_path.unlink()
    for rel, url in ENSEMBL_CANDIDATES:
        for attempt in range(1, 3):
            try:
                print(f"[Ensembl] Trying release {rel} (attempt {attempt}): {url}")
                req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
                downloaded = 0
                next_report = 1024 * 1024
                with urllib.request.urlopen(req, timeout=45) as resp, open(out_path, "wb") as out_fh:
                    while True:
                        chunk = resp.read(65536)
                        if not chunk:
                            break
                        out_fh.write(chunk)
                        downloaded += len(chunk)
                        if downloaded >= next_report:
                            print(f"[Ensembl] Downloaded {downloaded / (1024*1024):.1f} MB...")
                            next_report += 1024 * 1024
                # Verify gzip EOF integrity
                with gzip.open(out_path, "rb") as gz_check:
                    while gz_check.read(262144):
                        pass
                print(f"[Ensembl] Downloaded release {rel} ({out_path.stat().st_size / (1024*1024):.2f} MB)")
                return rel, url
            except Exception as err:
                print(f"[Ensembl] Release {rel} attempt {attempt} failed ({err}), retrying/falling back...")
                if out_path.exists():
                    out_path.unlink()
                time.sleep(2)
    raise RuntimeError("Failed to download Ensembl Saccharomyces_cerevisiae cDNA FASTA from all candidates")


def generate_tx2gene(fasta_gz_path: Path, tx2gene_path: Path) -> int:
    tx_ids_seen = []
    rows: List[Tuple[str, str, str]] = []
    with gzip.open(fasta_gz_path, "rt", encoding="utf-8") as fh:
        for line in fh:
            if not line.startswith(">"):
                continue
            header = line[1:].strip()
            tx_id = header.split()[0]
            tx_ids_seen.append(tx_id)
            gene_match = re.search(r"\bgene:([^\s]+)", header)
            sym_match = re.search(r"\bgene_symbol:([^\s]+)", header)
            gene_id = gene_match.group(1) if gene_match else tx_id
            gene_symbol = sym_match.group(1) if sym_match else gene_id
            rows.append((tx_id, gene_id, gene_symbol))

    if len(rows) <= 6000:
        raise RuntimeError(f"Expected > 6000 transcripts in Ensembl yeast cDNA FASTA, got {len(rows)}")
    if len(rows) != len(tx_ids_seen):
        raise RuntimeError("tx2gene row count does not match FASTA header count")

    tx2gene_path.parent.mkdir(parents=True, exist_ok=True)
    with open(tx2gene_path, "w", encoding="utf-8", newline="\n") as out_fh:
        out_fh.write("transcript_id\tgene_id\tgene_symbol\n")
        for tx_id, gene_id, gene_symbol in rows:
            out_fh.write(f"{tx_id}\t{gene_id}\t{gene_symbol}\n")
    print(f"[Reference] Wrote {len(rows)} transcript-to-gene mappings to {tx2gene_path}")
    return len(rows)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while True:
            chunk = fh.read(65536)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def dir_size_bytes(root: Path) -> int:
    return sum(p.stat().st_size for p in root.rglob("*") if p.is_file())


def main() -> int:
    repo_root = Path(__file__).resolve().parent.parent
    test_dir = repo_root / "data" / "test"
    fastq_dir = test_dir / "fastq"
    ref_dir = test_dir / "reference"

    verified_quay = verify_quay_tags()
    micromamba_img = verify_micromamba_tag()

    ena_rows = query_ena_prjna421472()
    layout, selected = select_samples(ena_rows)
    print(f"\n[Selection] Layout={layout}, Selected {len(selected)} samples:")
    for s in selected:
        print(f"  {s['_sample_id']} | condition={s['_condition']} | run={s['run_accession']} | ftp={s['fastq_ftp']}")

    # Download reference transcriptome and build tx2gene.tsv
    ref_fasta = ref_dir / "Saccharomyces_cerevisiae.R64-1-1.cdna.all.fa.gz"
    tx2gene_path = ref_dir / "tx2gene.tsv"
    ensembl_rel, ensembl_url = download_ensembl_transcriptome(ref_fasta)
    n_tx = generate_tx2gene(ref_fasta, tx2gene_path)

    # Initial read count per plan
    n_reads = 60000 if layout == "SINGLE" else 30000

    # Subsample loop (reduce n_reads proportionally if total data/test size > 18 MB)
    file_records: List[Dict[str, object]] = []
    for attempt in range(2):
        file_records.clear()
        if fastq_dir.exists():
            for old_f in fastq_dir.glob("*.fastq.gz"):
                old_f.unlink()

        jobs: List[Tuple[str, Path]] = []
        for s in selected:
            sid = s["_sample_id"]
            cond = s["_condition"]
            ftps = [p.strip() for p in s["fastq_ftp"].split(";") if p.strip()]
            if layout == "SINGLE":
                if len(ftps) < 1:
                    raise RuntimeError(f"Missing FTP URL for {s['run_accession']}")
                out_1 = fastq_dir / f"{sid}.fastq.gz"
                jobs.append((ftps[0], out_1))
                file_records.append(
                    {
                        "sample": sid,
                        "condition": cond,
                        "run_accession": s["run_accession"],
                        "sample_accession": s.get("sample_accession", ""),
                        "fastq_1": f"data/test/fastq/{out_1.name}",
                        "fastq_2": "",
                        "reads": n_reads,
                        "files": [out_1],
                    }
                )
            else:
                if len(ftps) < 2:
                    raise RuntimeError(f"Paired run {s['run_accession']} missing mate FTP URLs: {ftps}")
                out_1 = fastq_dir / f"{sid}_1.fastq.gz"
                out_2 = fastq_dir / f"{sid}_2.fastq.gz"
                jobs.append((ftps[0], out_1))
                jobs.append((ftps[1], out_2))
                file_records.append(
                    {
                        "sample": sid,
                        "condition": cond,
                        "run_accession": s["run_accession"],
                        "sample_accession": s.get("sample_accession", ""),
                        "fastq_1": f"data/test/fastq/{out_1.name}",
                        "fastq_2": f"data/test/fastq/{out_2.name}",
                        "reads": n_reads,
                        "files": [out_1, out_2],
                    }
                )

        print(f"[FASTQ] Streaming {len(jobs)} FASTQ files ({n_reads} reads each) in parallel...")
        with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
            fut_map = {
                pool.submit(stream_subsample_fastq_gz, ftp_u, out_p, n_reads): out_p
                for ftp_u, out_p in jobs
            }
            for fut in concurrent.futures.as_completed(fut_map):
                out_p = fut_map[fut]
                fut.result()
                print(f"[FASTQ] Completed {out_p.name} ({out_p.stat().st_size / (1024*1024):.2f} MB)")

        for rec in file_records:
            files = rec["files"]
            if layout == "SINGLE":
                r1_ids = validate_fastq_gz(files[0], n_reads)
                rec["reads"] = len(r1_ids)
            else:
                r1_ids = validate_fastq_gz(files[0], n_reads)
                r2_ids = validate_fastq_gz(files[1], n_reads)
                if r1_ids != r2_ids:
                    raise RuntimeError(f"Paired read ID mismatch between {files[0].name} and {files[1].name}")
                rec["reads"] = len(r1_ids)

        # Write samplesheet.csv
        samplesheet_path = test_dir / "samplesheet.csv"
        with open(samplesheet_path, "w", encoding="utf-8", newline="\n") as ss_fh:
            ss_fh.write("sample,condition,fastq_1,fastq_2\n")
            for rec in file_records:
                ss_fh.write(f"{rec['sample']},{rec['condition']},{rec['fastq_1']},{rec['fastq_2']}\n")

        total_bytes = dir_size_bytes(test_dir)
        total_mb = total_bytes / (1024 * 1024)
        print(f"[Size Check] Total data/test size = {total_mb:.2f} MB ({total_bytes} bytes)")
        if total_bytes <= MAX_TOTAL_BYTES:
            break
        if attempt == 0:
            non_fastq_bytes = dir_size_bytes(ref_dir) + samplesheet_path.stat().st_size
            fastq_budget = max(1, MAX_TOTAL_BYTES - non_fastq_bytes)
            current_fastq = max(1, total_bytes - non_fastq_bytes)
            scale = (fastq_budget * 0.90) / current_fastq
            n_reads = max(10000, int((n_reads * scale) // 1000) * 1000)
            print(f"[Size Check] Reducing read count to {n_reads} to stay comfortably under 18 MB...")

    # Final hard size assertion
    final_bytes = dir_size_bytes(test_dir)
    if final_bytes >= HARD_LIMIT_BYTES:
        raise RuntimeError(f"data/test exceeds 20 MB limit: {final_bytes / (1024 * 1024):.2f} MB")

    # Save verified container tags manifest
    containers_json = test_dir / "verified_containers.json"
    with open(containers_json, "w", encoding="utf-8", newline="\n") as cj:
        json.dump(
            {
                "biocontainers": verified_quay,
                "micromamba_base": micromamba_img,
            },
            cj,
            indent=2,
        )

    # Write PROVENANCE.md
    prov_path = test_dir / "PROVENANCE.md"
    all_files = sorted(p for p in test_dir.rglob("*") if p.is_file() and p.name != "PROVENANCE.md")
    final_bytes = dir_size_bytes(test_dir)
    final_mb = final_bytes / (1024 * 1024)

    lines = [
        "# Test Dataset Provenance",
        "",
        "This directory contains a lightweight, real public RNA-seq test dataset (< 20 MB total) used for local verification and GitHub Actions end-to-end CI.",
        "",
        "## Source Studies & Reference",
        "",
        "- **GEO Series:** `GSE110004` (*Saccharomyces cerevisiae* Rap1 auxin-inducible degron / wild-type RNA-seq; Wu et al., *Cell*, 2018)",
        "- **ENA / SRA BioProject:** `PRJNA421472`",
        f"- **Sequencing Layout:** `{layout}`",
        f"- **Subsampled Reads per Sample:** `{n_reads:,}`",
        f"- **Reference Transcriptome:** Ensembl Release `{ensembl_rel}` (`{ensembl_url}`)",
        f"- **Transcript-to-Gene Mappings:** `{n_tx:,}` transcripts (`data/test/reference/tx2gene.tsv`)",
        f"- **Total Size (`data/test/`):** `{final_mb:.2f} MB` (`{final_bytes:,}` bytes)",
        "",
        "## Selected Samples",
        "",
        "| Sample | Condition | ENA Run | Sample Accession | Reads |",
        "| :--- | :--- | :--- | :--- | ---: |",
    ]
    for rec in file_records:
        lines.append(
            f"| `{rec['sample']}` | `{rec['condition']}` | `{rec['run_accession']}` | `{rec['sample_accession']}` | {rec['reads']:,} |"
        )

    lines.extend(
        [
            "",
            "## File Sizes & SHA-256 Checksums",
            "",
            "| File | Size (MB) | SHA-256 |",
            "| :--- | ---: | :--- |",
        ]
    )
    for fp in all_files:
        rel_p = fp.relative_to(repo_root).as_posix()
        size_mb = fp.stat().st_size / (1024 * 1024)
        digest = sha256_file(fp)
        lines.append(f"| `{rel_p}` | {size_mb:.3f} | `{digest}` |")

    lines.append("")
    with open(prov_path, "w", encoding="utf-8", newline="\n") as pf:
        pf.write("\n".join(lines))

    print(f"\n[Done] Wrote provenance to {prov_path}")
    print(f"[Done] Final data/test total size: {dir_size_bytes(test_dir) / (1024 * 1024):.2f} MB")
    return 0


if __name__ == "__main__":
    sys.exit(main())
