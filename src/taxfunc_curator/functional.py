"""Functional annotation mapper (FAPROTAX / FUNGuild / KEGG modules) with hierarchical fallback and gap analysis."""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path

from taxfunc_curator.taxonomy import CuratedTaxon, SynonymRule


@dataclass(frozen=True)
class FunctionalTrait:
    taxon_name: str
    match_rank: str  # "species" | "genus"
    source_db: str
    trait_code: str
    trait_name: str
    category: str
    kegg_module: str


@dataclass(frozen=True)
class TaxonFunctionLink:
    record_id: str
    species: str
    genus: str
    marker: str
    trait_code: str
    trait_name: str
    category: str
    source_db: str
    kegg_module: str
    annotation_level: str  # "species_exact" | "genus_fallback"


def load_functional_traits(
    tsv_path: Path,
    synonym_rules: dict[str, SynonymRule] | None = None,
    resolve_synonyms: bool = True,
) -> list[FunctionalTrait]:
    """Load functional/ecological trait definitions from TSV, optionally normalizing legacy species names."""
    rules = synonym_rules or {}
    traits: list[FunctionalTrait] = []
    with tsv_path.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            t_name = row["taxon_name"].strip()
            rank = row["match_rank"].strip().lower()
            if resolve_synonyms and rank == "species" and t_name.lower() in rules:
                t_name = rules[t_name.lower()].modern_species
            traits.append(
                FunctionalTrait(
                    taxon_name=t_name,
                    match_rank=rank,
                    source_db=row["source_db"].strip(),
                    trait_code=row["trait_code"].strip(),
                    trait_name=row["trait_name"].strip(),
                    category=row["category"].strip(),
                    kegg_module=row.get("kegg_module", "").strip(),
                )
            )
    return traits


def map_taxa_to_functions(
    taxa: list[CuratedTaxon],
    traits: list[FunctionalTrait],
) -> tuple[list[TaxonFunctionLink], list[CuratedTaxon]]:
    """Map curated taxa to functional traits using exact species match first, then genus-level fallback."""
    species_index: dict[str, list[FunctionalTrait]] = {}
    genus_index: dict[str, list[FunctionalTrait]] = {}

    for tr in traits:
        key = tr.taxon_name.lower()
        if tr.match_rank == "species":
            species_index.setdefault(key, []).append(tr)
        elif tr.match_rank == "genus":
            genus_index.setdefault(key, []).append(tr)

    links: list[TaxonFunctionLink] = []
    unannotated: list[CuratedTaxon] = []

    for tx in taxa:
        matched_species = species_index.get(tx.species.lower(), [])
        if matched_species:
            for tr in matched_species:
                links.append(
                    TaxonFunctionLink(
                        record_id=tx.record_id,
                        species=tx.species,
                        genus=tx.genus,
                        marker=tx.marker,
                        trait_code=tr.trait_code,
                        trait_name=tr.trait_name,
                        category=tr.category,
                        source_db=tr.source_db,
                        kegg_module=tr.kegg_module,
                        annotation_level="species_exact",
                    )
                )
            continue

        matched_genus = genus_index.get(tx.genus.lower(), [])
        if matched_genus:
            for tr in matched_genus:
                links.append(
                    TaxonFunctionLink(
                        record_id=tx.record_id,
                        species=tx.species,
                        genus=tx.genus,
                        marker=tx.marker,
                        trait_code=tr.trait_code,
                        trait_name=tr.trait_name,
                        category=tr.category,
                        source_db=tr.source_db,
                        kegg_module=tr.kegg_module,
                        annotation_level="genus_fallback",
                    )
                )
        else:
            unannotated.append(tx)

    return links, unannotated


def compute_coverage_stats(taxa: list[CuratedTaxon], links: list[TaxonFunctionLink]) -> dict:
    """Compute overall and per-marker functional annotation coverage metrics."""
    annotated_ids = {lk.record_id for lk in links}
    species_exact_ids = {lk.record_id for lk in links if lk.annotation_level == "species_exact"}
    genus_fallback_ids = {lk.record_id for lk in links if lk.annotation_level == "genus_fallback"}

    total = len(taxa)
    by_marker: dict[str, dict[str, float | int]] = {}
    for mk in sorted({t.marker for t in taxa}):
        mk_taxa = [t for t in taxa if t.marker == mk]
        mk_ann = sum(1 for t in mk_taxa if t.record_id in annotated_ids)
        by_marker[mk] = {
            "total": len(mk_taxa),
            "annotated": mk_ann,
            "coverage_pct": round(100.0 * mk_ann / len(mk_taxa), 1) if mk_taxa else 0.0,
        }

    return {
        "total_taxa": total,
        "annotated_taxa": len(annotated_ids),
        "unannotated_taxa": total - len(annotated_ids),
        "species_exact_taxa": len(species_exact_ids),
        "genus_fallback_taxa": len(genus_fallback_ids),
        "coverage_pct": round(100.0 * len(annotated_ids) / total, 1) if total else 0.0,
        "by_marker": by_marker,
    }
