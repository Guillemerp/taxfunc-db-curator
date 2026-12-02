"""FASTA parsing, quality control (QC), and SHA-256 deduplication for 16S and ITS reference databases."""

from __future__ import annotations

import hashlib
from dataclasses import dataclass
from pathlib import Path

VALID_IUPAC = set("ACGTRYSWKMBDHVN")

# Marker-specific biologically sensible amplicon / reference length thresholds (bp)
MARKER_LENGTH_BOUNDS: dict[str, tuple[int, int]] = {
    "16S": (250, 2200),
    "ITS": (200, 1800),
    "DEFAULT": (200, 2500),
}


@dataclass(frozen=True)
class FastaRecord:
    record_id: str
    marker: str
    description: str
    sequence: str
    length: int
    gc_content: float
    ambiguous_rate: float
    seq_sha256: str


@dataclass(frozen=True)
class QAIssue:
    record_id: str
    stage: str
    severity: str  # "REJECTED" | "WARNING" | "NORMALIZED"
    rule_code: str
    detail: str


def infer_marker(record_id: str, description: str = "") -> str:
    """Infer amplicon marker (16S vs ITS) from record ID or header description."""
    upper_id = record_id.upper()
    upper_desc = description.upper()
    if "|ITS" in upper_id or "INTERNAL TRANSCRIBED SPACER" in upper_desc or " ITS" in upper_desc:
        return "ITS"
    if "|16S" in upper_id or "16S RIBOSOMAL" in upper_desc or "16S RRNA" in upper_desc:
        return "16S"
    return "DEFAULT"


def parse_fasta(fasta_path: Path) -> list[tuple[str, str, str]]:
    """Parse a FASTA file into (record_id, description, uppercase_sequence) tuples."""
    records: list[tuple[str, str, str]] = []
    header_id: str | None = None
    header_desc = ""
    seq_chunks: list[str] = []

    with fasta_path.open("r", encoding="utf-8") as fh:
        for raw_line in fh:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header_id is not None:
                    records.append((header_id, header_desc, "".join(seq_chunks).upper().replace("U", "T")))
                header_body = line[1:].strip()
                parts = header_body.split(None, 1)
                header_id = parts[0] if parts else ""
                header_desc = parts[1] if len(parts) > 1 else ""
                seq_chunks = []
            else:
                seq_chunks.append(line)

    if header_id is not None:
        records.append((header_id, header_desc, "".join(seq_chunks).upper().replace("U", "T")))
    return records


def run_fasta_qc(
    fasta_path: Path,
    max_ambiguous_rate: float = 0.02,
    marker_overrides: dict[str, str] | None = None,
) -> tuple[list[FastaRecord], list[QAIssue]]:
    """Validate FASTA sequences for IUPAC compliance, length bounds, ambiguity, and exact duplicates."""
    raw_records = parse_fasta(fasta_path)
    passed: list[FastaRecord] = []
    issues: list[QAIssue] = []
    seen_ids: set[str] = set()
    seen_hashes: dict[str, str] = {}

    for rec_id, desc, seq in raw_records:
        if not rec_id:
            issues.append(QAIssue("<empty>", "fasta_qc", "REJECTED", "EMPTY_HEADER", "Missing FASTA record identifier"))
            continue
        if rec_id in seen_ids:
            issues.append(QAIssue(rec_id, "fasta_qc", "REJECTED", "DUPLICATE_ID", "Duplicate FASTA record_id in input"))
            continue
        seen_ids.add(rec_id)

        marker = (marker_overrides or {}).get(rec_id) or infer_marker(rec_id, desc)
        min_len, max_len = MARKER_LENGTH_BOUNDS.get(marker, MARKER_LENGTH_BOUNDS["DEFAULT"])

        # 1. Non-IUPAC characters
        invalid_chars = sorted(set(seq) - VALID_IUPAC)
        if invalid_chars:
            issues.append(
                QAIssue(
                    rec_id,
                    "fasta_qc",
                    "REJECTED",
                    "INVALID_IUPAC",
                    f"Contains non-IUPAC symbols: {''.join(invalid_chars)}",
                )
            )
            continue

        # 2. Length bounds
        seq_len = len(seq)
        if seq_len < min_len or seq_len > max_len:
            issues.append(
                QAIssue(
                    rec_id,
                    "fasta_qc",
                    "REJECTED",
                    "LENGTH_OUT_OF_BOUNDS",
                    f"Length {seq_len} bp outside [{min_len}, {max_len}] bp for marker {marker}",
                )
            )
            continue

        # 3. Ambiguous base rate (N or degenerate IUPAC bases)
        n_count = seq.count("N")
        ambig_rate = n_count / seq_len
        if ambig_rate > max_ambiguous_rate:
            issues.append(
                QAIssue(
                    rec_id,
                    "fasta_qc",
                    "REJECTED",
                    "HIGH_AMBIGUOUS_N",
                    f"Ambiguous N fraction {ambig_rate:.2%} exceeds limit {max_ambiguous_rate:.2%} ({n_count}/{seq_len} bp)",
                )
            )
            continue

        # 4. Exact sequence deduplication via SHA-256
        seq_hash = hashlib.sha256(seq.encode("ascii")).hexdigest()
        if seq_hash in seen_hashes:
            issues.append(
                QAIssue(
                    rec_id,
                    "fasta_qc",
                    "REJECTED",
                    "DUPLICATE_SEQUENCE",
                    f"Exact sequence duplicate of {seen_hashes[seq_hash]} (SHA-256: {seq_hash[:12]}...)",
                )
            )
            continue
        seen_hashes[seq_hash] = rec_id

        gc_count = seq.count("G") + seq.count("C")
        gc_content = round(gc_count / seq_len, 4)
        passed.append(
            FastaRecord(
                record_id=rec_id,
                marker=marker,
                description=desc,
                sequence=seq,
                length=seq_len,
                gc_content=gc_content,
                ambiguous_rate=round(ambig_rate, 5),
                seq_sha256=seq_hash,
            )
        )

    return passed, issues
