"""Export curated SQLite releases to production bioinformatics formats (DADA2, QIIME2, and Functional TSV)."""

from __future__ import annotations

import csv
import sqlite3
from pathlib import Path


def export_release_artifacts(db_path: Path, out_dir: Path, release_tag: str) -> dict[str, Path]:
    """Export DADA2 assignTaxonomy FASTA (per marker), QIIME2 taxonomy TSV + FASTA, and curated functional TSV."""
    out_dir.mkdir(parents=True, exist_ok=True)
    conn = sqlite3.connect(db_path)
    conn.row_factory = sqlite3.Row
    outputs: dict[str, Path] = {}

    try:
        taxa_seqs = conn.execute(
            """
            SELECT t.*, s.sequence, s.length, s.gc_content
            FROM taxa t
            JOIN sequences s ON s.record_id = t.record_id
            ORDER BY t.marker, t.species
            """
        ).fetchall()

        # 1. DADA2 assignTaxonomy FASTA (split by marker: 16S and ITS)
        for marker in ("16S", "ITS"):
            subset = [r for r in taxa_seqs if r["marker"] == marker]
            if not subset:
                continue
            dada2_path = out_dir / f"dada2_{marker.lower()}_{release_tag}.fasta"
            lines = []
            for r in subset:
                header = ";".join(
                    [r["kingdom"], r["phylum"], r["tax_class"], r["tax_order"], r["family"], r["genus"], r["species"]]
                ) + ";"
                lines.append(f">{header}\n{r['sequence']}")
            dada2_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
            outputs[f"dada2_{marker.lower()}"] = dada2_path

        # 2. QIIME2 taxonomy TSV + sequences FASTA
        q2_tax_path = out_dir / f"qiime2_taxonomy_{release_tag}.tsv"
        q2_fasta_path = out_dir / f"qiime2_sequences_{release_tag}.fasta"
        with q2_tax_path.open("w", encoding="utf-8", newline="") as fh:
            writer = csv.writer(fh, delimiter="\t")
            writer.writerow(["Feature ID", "Taxon"])
            fasta_lines = []
            for r in taxa_seqs:
                k_pref = "k__" if r["kingdom"].lower() == "fungi" else "d__"
                sp_clean = r["species"].replace(" ", "_")
                q2_str = (
                    f"{k_pref}{r['kingdom']}; p__{r['phylum']}; c__{r['tax_class']}; "
                    f"o__{r['tax_order']}; f__{r['family']}; g__{r['genus']}; s__{sp_clean}"
                )
                writer.writerow([r["record_id"], q2_str])
                fasta_lines.append(f">{r['record_id']}\n{r['sequence']}")
        q2_fasta_path.write_text("\n".join(fasta_lines) + "\n", encoding="utf-8")
        outputs["qiime2_taxonomy"] = q2_tax_path
        outputs["qiime2_fasta"] = q2_fasta_path

        # 3. Curated Taxon -> Functional Annotation TSV (directly consumed by downstream microbiome pipelines / Repo 1)
        func_path = out_dir / f"taxon_functional_annotations_{release_tag}.tsv"
        func_rows = conn.execute(
            """
            SELECT
                t.record_id, t.marker, t.ncbi_taxid, t.kingdom, t.phylum,
                t.family, t.genus, t.species, t.original_species, t.was_renamed,
                COALESCE(ft.trait_code, 'UNANNOTATED') AS trait_code,
                COALESCE(ft.trait_name, 'Unannotated') AS trait_name,
                COALESCE(ft.category, 'unannotated') AS category,
                COALESCE(ft.source_db, 'none') AS source_db,
                COALESCE(ft.kegg_module, '') AS kegg_module,
                COALESCE(tfm.annotation_level, 'none') AS annotation_level
            FROM taxa t
            LEFT JOIN taxon_function_map tfm ON tfm.record_id = t.record_id
            LEFT JOIN functional_traits ft ON ft.trait_code = tfm.trait_code
            ORDER BY t.marker, category, t.species
            """
        ).fetchall()
        with func_path.open("w", encoding="utf-8", newline="") as fh:
            writer = csv.writer(fh, delimiter="\t")
            if func_rows:
                writer.writerow(func_rows[0].keys())
                for r in func_rows:
                    writer.writerow([r[k] for k in r.keys()])
        outputs["functional_tsv"] = func_path

    finally:
        conn.close()

    return outputs
