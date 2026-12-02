"""Taxonomic lineage parsing, 7-rank standardization, synonym resolution, and hierarchy validation."""

from __future__ import annotations

import csv
import re
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

from taxfunc_curator.fasta_qc import QAIssue

RANKS = ("kingdom", "phylum", "class", "order", "family", "genus", "species")
RANK_PREFIXES = ("d__", "k__", "p__", "c__", "o__", "f__", "g__", "s__")
PLACEHOLDER_TOKENS = {"", "unclassified", "incertae_sedis", "incertae sedis", "unknown", "na", "none", "sp."}


@dataclass(frozen=True)
class SynonymRule:
    legacy_species: str
    modern_species: str
    modern_genus: str
    ncbi_taxid: int
    marker: str
    reference_note: str


@dataclass(frozen=True)
class CuratedTaxon:
    record_id: str
    marker: str
    ncbi_taxid: int
    source_db: str
    kingdom: str
    phylum: str
    tax_class: str
    tax_order: str
    family: str
    genus: str
    species: str
    original_species: str
    was_renamed: bool
    rename_note: str

    def to_dada2_string(self) -> str:
        return ";".join(
            [self.kingdom, self.phylum, self.tax_class, self.tax_order, self.family, self.genus, self.species]
        ) + ";"

    def to_qiime2_string(self) -> str:
        k_pref = "k__" if self.kingdom.lower() == "fungi" else "d__"
        sp_clean = self.species.replace(" ", "_")
        return (
            f"{k_pref}{self.kingdom}; p__{self.phylum}; c__{self.tax_class}; "
            f"o__{self.tax_order}; f__{self.family}; g__{self.genus}; s__{sp_clean}"
        )


def load_synonym_rules(path: Path | None) -> dict[str, SynonymRule]:
    """Load curated legacy -> modern taxonomic synonym rules keyed by lowercase legacy species."""
    if path is None or not path.exists():
        return {}
    rules: dict[str, SynonymRule] = {}
    with path.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            key = row["legacy_species"].strip().lower()
            rules[key] = SynonymRule(
                legacy_species=row["legacy_species"].strip(),
                modern_species=row["modern_species"].strip(),
                modern_genus=row["modern_genus"].strip(),
                ncbi_taxid=int(row["ncbi_taxid"]),
                marker=row["marker"].strip(),
                reference_note=row.get("reference_note", "").strip(),
            )
    return rules


def _clean_rank_token(raw_token: str, is_species: bool = False) -> str:
    token = raw_token.strip()
    for pref in RANK_PREFIXES:
        if token.lower().startswith(pref):
            token = token[len(pref):]
            break
    token = re.sub(r"\s+", " ", token).strip()
    if is_species:
        token = token.replace("_", " ").strip()
    else:
        token = token.replace("_", " ").strip()
    if token.lower() in PLACEHOLDER_TOKENS:
        return "Unclassified"
    return token


def parse_lineage_string(raw_taxonomy: str) -> dict[str, str]:
    """Parse a semicolon-delimited SILVA/UNITE/QIIME2 taxonomy string into 7 standard ranks."""
    parts = [p.strip() for p in raw_taxonomy.split(";") if p.strip() != ""]
    parsed: dict[str, str] = {}
    for idx, rank in enumerate(RANKS):
        raw_val = parts[idx] if idx < len(parts) else ""
        parsed[rank] = _clean_rank_token(raw_val, is_species=(rank == "species"))
    return parsed


def curate_taxonomy(
    taxonomy_tsv: Path,
    valid_record_ids: set[str],
    synonym_rules: dict[str, SynonymRule] | None = None,
    apply_synonyms: bool = True,
) -> tuple[list[CuratedTaxon], list[QAIssue]]:
    """Standardize 7-rank taxonomy, resolve legacy synonyms, and audit hierarchy consistency."""
    rules = synonym_rules or {}
    curated: list[CuratedTaxon] = []
    issues: list[QAIssue] = []
    genus_to_families: dict[str, set[str]] = defaultdict(set)

    with taxonomy_tsv.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            rec_id = row["record_id"].strip()
            if rec_id not in valid_record_ids:
                continue

            marker = row["marker"].strip()
            taxid = int(row["ncbi_taxid"])
            source_db = row.get("source_db", "unknown").strip()
            parsed = parse_lineage_string(row["raw_taxonomy"])

            original_species = parsed["species"]
            was_renamed = False
            rename_note = ""

            if apply_synonyms and original_species.lower() in rules:
                rule = rules[original_species.lower()]
                parsed["species"] = rule.modern_species
                parsed["genus"] = rule.modern_genus
                taxid = rule.ncbi_taxid
                was_renamed = True
                rename_note = rule.reference_note
                issues.append(
                    QAIssue(
                        rec_id,
                        "taxonomy",
                        "NORMALIZED",
                        "SYNONYM_UPDATED",
                        f"Resolved legacy taxon '{original_species}' -> '{rule.modern_species}' (TaxID {taxid})",
                    )
                )

            if parsed["genus"] != "Unclassified" and parsed["family"] != "Unclassified":
                genus_to_families[parsed["genus"]].add(parsed["family"])

            if "Unclassified" in (parsed["family"], parsed["genus"], parsed["species"]):
                issues.append(
                    QAIssue(
                        rec_id,
                        "taxonomy",
                        "WARNING",
                        "INCOMPLETE_LINEAGE",
                        f"Contains unclassified lower rank(s): f={parsed['family']}, g={parsed['genus']}, s={parsed['species']}",
                    )
                )

            curated.append(
                CuratedTaxon(
                    record_id=rec_id,
                    marker=marker,
                    ncbi_taxid=taxid,
                    source_db=source_db,
                    kingdom=parsed["kingdom"],
                    phylum=parsed["phylum"],
                    tax_class=parsed["class"],
                    tax_order=parsed["order"],
                    family=parsed["family"],
                    genus=parsed["genus"],
                    species=parsed["species"],
                    original_species=original_species,
                    was_renamed=was_renamed,
                    rename_note=rename_note,
                )
            )

    # Audit cross-record hierarchy conflicts (same genus assigned to >1 family)
    for genus, families in sorted(genus_to_families.items()):
        if len(families) > 1:
            issues.append(
                QAIssue(
                    genus,
                    "taxonomy",
                    "WARNING",
                    "HIERARCHY_CONFLICT",
                    f"Genus '{genus}' mapped to conflicting families: {', '.join(sorted(families))}",
                )
            )

    return curated, issues
