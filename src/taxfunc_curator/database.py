"""Normalized SQLite relational database builder and query API for curated microbiome reference releases."""

from __future__ import annotations

import sqlite3
from datetime import datetime, timezone
from pathlib import Path

from taxfunc_curator.fasta_qc import FastaRecord, QAIssue
from taxfunc_curator.functional import FunctionalTrait, TaxonFunctionLink
from taxfunc_curator.taxonomy import CuratedTaxon, SynonymRule

SCHEMA_SQL = """
PRAGMA foreign_keys = ON;

CREATE TABLE IF NOT EXISTS db_releases (
    release_tag TEXT PRIMARY KEY,
    created_utc TEXT NOT NULL,
    raw_fasta_count INTEGER NOT NULL,
    passed_qc_count INTEGER NOT NULL,
    rejected_qc_count INTEGER NOT NULL,
    synonyms_applied INTEGER NOT NULL,
    functional_coverage_pct REAL NOT NULL
);

CREATE TABLE IF NOT EXISTS taxa (
    record_id TEXT PRIMARY KEY,
    marker TEXT NOT NULL,
    ncbi_taxid INTEGER NOT NULL,
    source_db TEXT NOT NULL,
    kingdom TEXT NOT NULL,
    phylum TEXT NOT NULL,
    tax_class TEXT NOT NULL,
    tax_order TEXT NOT NULL,
    family TEXT NOT NULL,
    genus TEXT NOT NULL,
    species TEXT NOT NULL,
    original_species TEXT NOT NULL,
    was_renamed INTEGER NOT NULL DEFAULT 0,
    rename_note TEXT NOT NULL DEFAULT ''
);

CREATE TABLE IF NOT EXISTS taxonomic_synonyms (
    legacy_species TEXT PRIMARY KEY,
    modern_species TEXT NOT NULL,
    modern_genus TEXT NOT NULL,
    ncbi_taxid INTEGER NOT NULL,
    marker TEXT NOT NULL,
    reference_note TEXT NOT NULL
);

CREATE TABLE IF NOT EXISTS sequences (
    record_id TEXT PRIMARY KEY,
    marker TEXT NOT NULL,
    description TEXT NOT NULL,
    sequence TEXT NOT NULL,
    length INTEGER NOT NULL,
    gc_content REAL NOT NULL,
    ambiguous_rate REAL NOT NULL,
    seq_sha256 TEXT NOT NULL UNIQUE,
    FOREIGN KEY (record_id) REFERENCES taxa(record_id) ON DELETE CASCADE
);

CREATE TABLE IF NOT EXISTS functional_traits (
    trait_code TEXT PRIMARY KEY,
    trait_name TEXT NOT NULL,
    category TEXT NOT NULL,
    source_db TEXT NOT NULL,
    kegg_module TEXT NOT NULL
);

CREATE TABLE IF NOT EXISTS taxon_function_map (
    id INTEGER PRIMARY KEY AUTOINCREMENT,
    record_id TEXT NOT NULL,
    trait_code TEXT NOT NULL,
    annotation_level TEXT NOT NULL,
    UNIQUE(record_id, trait_code),
    FOREIGN KEY (record_id) REFERENCES taxa(record_id) ON DELETE CASCADE,
    FOREIGN KEY (trait_code) REFERENCES functional_traits(trait_code) ON DELETE CASCADE
);

CREATE TABLE IF NOT EXISTS qa_audit_log (
    id INTEGER PRIMARY KEY AUTOINCREMENT,
    record_id TEXT NOT NULL,
    stage TEXT NOT NULL,
    severity TEXT NOT NULL,
    rule_code TEXT NOT NULL,
    detail TEXT NOT NULL
);

CREATE INDEX IF NOT EXISTS idx_taxa_species ON taxa(species);
CREATE INDEX IF NOT EXISTS idx_taxa_genus ON taxa(genus);
CREATE INDEX IF NOT EXISTS idx_taxa_marker ON taxa(marker);
CREATE INDEX IF NOT EXISTS idx_tfm_record ON taxon_function_map(record_id);
"""


def build_sqlite_release(
    db_path: Path,
    release_tag: str,
    fasta_records: list[FastaRecord],
    curated_taxa: list[CuratedTaxon],
    synonym_rules: dict[str, SynonymRule],
    traits: list[FunctionalTrait],
    links: list[TaxonFunctionLink],
    qa_issues: list[QAIssue],
    raw_fasta_count: int,
    coverage_pct: float,
) -> Path:
    """Create a fresh, normalized, integrity-checked SQLite database for a curated release."""
    db_path.parent.mkdir(parents=True, exist_ok=True)
    if db_path.exists():
        db_path.unlink()

    conn = sqlite3.connect(db_path)
    try:
        conn.executescript(SCHEMA_SQL)
        with conn:
            rejected_count = sum(1 for i in qa_issues if i.severity == "REJECTED")
            synonyms_applied = sum(1 for t in curated_taxa if t.was_renamed)

            conn.execute(
                """
                INSERT INTO db_releases (
                    release_tag, created_utc, raw_fasta_count, passed_qc_count,
                    rejected_qc_count, synonyms_applied, functional_coverage_pct
                ) VALUES (?, ?, ?, ?, ?, ?, ?)
                """,
                (
                    release_tag,
                    datetime.now(timezone.utc).isoformat(timespec="seconds"),
                    raw_fasta_count,
                    len(fasta_records),
                    rejected_count,
                    synonyms_applied,
                    coverage_pct,
                ),
            )

            conn.executemany(
                """
                INSERT INTO taxa (
                    record_id, marker, ncbi_taxid, source_db, kingdom, phylum,
                    tax_class, tax_order, family, genus, species,
                    original_species, was_renamed, rename_note
                ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
                """,
                [
                    (
                        t.record_id, t.marker, t.ncbi_taxid, t.source_db, t.kingdom, t.phylum,
                        t.tax_class, t.tax_order, t.family, t.genus, t.species,
                        t.original_species, int(t.was_renamed), t.rename_note,
                    )
                    for t in curated_taxa
                ],
            )

            conn.executemany(
                """
                INSERT OR REPLACE INTO taxonomic_synonyms (
                    legacy_species, modern_species, modern_genus, ncbi_taxid, marker, reference_note
                ) VALUES (?, ?, ?, ?, ?, ?)
                """,
                [
                    (r.legacy_species, r.modern_species, r.modern_genus, r.ncbi_taxid, r.marker, r.reference_note)
                    for r in synonym_rules.values()
                ],
            )

            valid_tax_ids = {t.record_id for t in curated_taxa}
            conn.executemany(
                """
                INSERT INTO sequences (
                    record_id, marker, description, sequence, length, gc_content, ambiguous_rate, seq_sha256
                ) VALUES (?, ?, ?, ?, ?, ?, ?, ?)
                """,
                [
                    (f.record_id, f.marker, f.description, f.sequence, f.length, f.gc_content, f.ambiguous_rate, f.seq_sha256)
                    for f in fasta_records
                    if f.record_id in valid_tax_ids
                ],
            )

            seen_traits: dict[str, FunctionalTrait] = {}
            for tr in traits:
                seen_traits.setdefault(tr.trait_code, tr)
            conn.executemany(
                """
                INSERT OR IGNORE INTO functional_traits (
                    trait_code, trait_name, category, source_db, kegg_module
                ) VALUES (?, ?, ?, ?, ?)
                """,
                [
                    (tr.trait_code, tr.trait_name, tr.category, tr.source_db, tr.kegg_module)
                    for tr in seen_traits.values()
                ],
            )

            conn.executemany(
                """
                INSERT OR IGNORE INTO taxon_function_map (record_id, trait_code, annotation_level)
                VALUES (?, ?, ?)
                """,
                [(lk.record_id, lk.trait_code, lk.annotation_level) for lk in links],
            )

            conn.executemany(
                """
                INSERT INTO qa_audit_log (record_id, stage, severity, rule_code, detail)
                VALUES (?, ?, ?, ?, ?)
                """,
                [(i.record_id, i.stage, i.severity, i.rule_code, i.detail) for i in qa_issues],
            )

        fk_errors = conn.execute("PRAGMA foreign_key_check;").fetchall()
        if fk_errors:
            raise RuntimeError(f"SQLite foreign key integrity check failed: {fk_errors}")
    finally:
        conn.close()

    return db_path


def query_taxon(db_path: Path, search_term: str) -> list[dict]:
    """Search a curated SQLite release by modern species, legacy synonym, genus, or functional category."""
    conn = sqlite3.connect(db_path)
    conn.row_factory = sqlite3.Row
    try:
        like_term = f"%{search_term.strip()}%"
        rows = conn.execute(
            """
            SELECT
                t.record_id, t.marker, t.ncbi_taxid, t.genus, t.species,
                t.original_species, t.was_renamed, s.length, s.gc_content,
                COALESCE(ft.trait_code, 'UNANNOTATED') AS trait_code,
                COALESCE(ft.trait_name, 'Pending manual curation') AS trait_name,
                COALESCE(ft.category, 'unannotated') AS category,
                COALESCE(ft.kegg_module, '') AS kegg_module,
                COALESCE(tfm.annotation_level, 'none') AS annotation_level
            FROM taxa t
            JOIN sequences s ON s.record_id = t.record_id
            LEFT JOIN taxon_function_map tfm ON tfm.record_id = t.record_id
            LEFT JOIN functional_traits ft ON ft.trait_code = tfm.trait_code
            LEFT JOIN taxonomic_synonyms syn ON LOWER(syn.modern_species) = LOWER(t.species)
            WHERE LOWER(t.species) LIKE LOWER(?)
               OR LOWER(t.original_species) LIKE LOWER(?)
               OR LOWER(t.genus) LIKE LOWER(?)
               OR LOWER(COALESCE(syn.legacy_species, '')) LIKE LOWER(?)
               OR LOWER(COALESCE(ft.category, '')) LIKE LOWER(?)
               OR LOWER(COALESCE(ft.trait_name, '')) LIKE LOWER(?)
            GROUP BY t.record_id, ft.trait_code
            ORDER BY t.marker, t.species
            """,
            (like_term,) * 6,
        ).fetchall()
        return [dict(r) for r in rows]
    finally:
        conn.close()
