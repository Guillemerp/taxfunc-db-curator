"""Unit and end-to-end integration tests for taxfunc-db-curator."""

from __future__ import annotations

import sqlite3
from pathlib import Path

from taxfunc_curator.cli import run_build
from taxfunc_curator.database import query_taxon
from taxfunc_curator.diff_report import generate_diff_report
from taxfunc_curator.fasta_qc import run_fasta_qc
from taxfunc_curator.functional import compute_coverage_stats, load_functional_traits, map_taxa_to_functions
from taxfunc_curator.taxonomy import curate_taxonomy, load_synonym_rules, parse_lineage_string

REPO_ROOT = Path(__file__).resolve().parents[1]


def test_fasta_qc_rejects_anomalies(tmp_path: Path) -> None:
    good_seq = "ACGT" * 100  # 400 bp
    bad_n_seq = ("N" * 40) + ("ACGT" * 90)  # 10% N
    short_seq = "ACGT" * 20  # 80 bp
    bad_char_seq = ("ACGT" * 80) + "XXX" + ("ACGT" * 20)

    fasta = tmp_path / "sample.fasta"
    fasta.write_text(
        "\n".join(
            [
                f">REC1|16S Good 16S\n{good_seq}",
                f">REC2_DUP|16S Exact duplicate\n{good_seq}",
                f">REC3_N|ITS High N\n{bad_n_seq}",
                f">REC4_SHORT|16S Short fragment\n{short_seq}",
                f">REC5_BAD|16S Invalid chars\n{bad_char_seq}",
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    passed, issues = run_fasta_qc(fasta, max_ambiguous_rate=0.02)
    assert [r.record_id for r in passed] == ["REC1|16S"]
    rule_codes = {i.rule_code for i in issues}
    assert rule_codes == {"DUPLICATE_SEQUENCE", "HIGH_AMBIGUOUS_N", "LENGTH_OUT_OF_BOUNDS", "INVALID_IUPAC"}


def test_taxonomy_normalization_and_synonyms(tmp_path: Path) -> None:
    parsed = parse_lineage_string("k__Bacteria; p__Bacillota; c__Bacilli; o__Lactobacillales; f__Incertae_Sedis; g__Lactobacillus; s__Lactobacillus_plantarum")
    assert parsed["kingdom"] == "Bacteria"
    assert parsed["family"] == "Unclassified"
    assert parsed["species"] == "Lactobacillus plantarum"

    syn_path = REPO_ROOT / "data" / "reference" / "synonym_rules.tsv"
    rules = load_synonym_rules(syn_path)
    assert "lactobacillus plantarum" in rules
    assert rules["lactobacillus plantarum"].modern_species == "Lactiplantibacillus plantarum"
    assert rules["candida zemplinina"].modern_species == "Starmerella bacillaris"

    tax_tsv = tmp_path / "tax.tsv"
    tax_tsv.write_text(
        "record_id\tmarker\tncbi_taxid\traw_taxonomy\tsource_db\n"
        "R1|16S\t16S\t1590\td__Bacteria;p__Bacillota;c__Bacilli;o__Lactobacillales;f__Lactobacillaceae;g__Lactobacillus;s__Lactobacillus_plantarum\tSILVA_raw\n"
        "R2|ITS\tITS\t1247836\tk__Fungi;p__Ascomycota;c__Saccharomycetes;o__Saccharomycetales;f__Saccharomycetales_incertae_sedis;g__Candida;s__Candida_zemplinina\tUNITE_raw\n",
        encoding="utf-8",
    )
    curated, issues = curate_taxonomy(tax_tsv, {"R1|16S", "R2|ITS"}, synonym_rules=rules, apply_synonyms=True)
    by_id = {c.record_id: c for c in curated}
    assert by_id["R1|16S"].species == "Lactiplantibacillus plantarum"
    assert by_id["R1|16S"].genus == "Lactiplantibacillus"
    assert by_id["R1|16S"].was_renamed is True
    assert by_id["R2|ITS"].species == "Starmerella bacillaris"
    assert sum(1 for i in issues if i.rule_code == "SYNONYM_UPDATED") == 2


def test_functional_mapping_species_and_genus_fallback(tmp_path: Path) -> None:
    tax_tsv = tmp_path / "tax.tsv"
    tax_tsv.write_text(
        "record_id\tmarker\tncbi_taxid\traw_taxonomy\tsource_db\n"
        "R1|16S\t16S\t294\td__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Pseudomonadales;f__Pseudomonadaceae;g__Pseudomonas;s__Pseudomonas_fluorescens\tSILVA\n"
        "R2|16S\t16S\t300\td__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Pseudomonadales;f__Pseudomonadaceae;g__Pseudomonas;s__Pseudomonas_unknown\tSILVA\n",
        encoding="utf-8",
    )
    curated, _ = curate_taxonomy(tax_tsv, {"R1|16S", "R2|16S"})
    traits = load_functional_traits(REPO_ROOT / "data" / "raw" / "v2_update" / "functional_annotations_v2.tsv")
    links, unannotated = map_taxa_to_functions(curated, traits)

    assert len(unannotated) == 0
    by_id = {lk.record_id: lk for lk in links}
    assert by_id["R1|16S"].annotation_level == "species_exact"
    assert by_id["R2|16S"].annotation_level == "genus_fallback"
    cov = compute_coverage_stats(curated, links)
    assert cov["coverage_pct"] == 100.0


def test_end_to_end_v1_to_v2_build_query_export_and_diff(tmp_path: Path) -> None:
    syn_path = REPO_ROOT / "data" / "reference" / "synonym_rules.tsv"

    res_v1 = run_build(
        fasta=REPO_ROOT / "data" / "raw" / "v1_legacy" / "amplicon_ref_v1.fasta",
        taxonomy=REPO_ROOT / "data" / "raw" / "v1_legacy" / "taxonomy_v1.tsv",
        functional=REPO_ROOT / "data" / "raw" / "v1_legacy" / "functional_annotations_v1.tsv",
        out_dir=tmp_path / "v1.0",
        release_tag="v1.0",
        synonyms=syn_path,
        apply_synonyms=False,
    )
    res_v2 = run_build(
        fasta=REPO_ROOT / "data" / "raw" / "v2_update" / "amplicon_ref_v2.fasta",
        taxonomy=REPO_ROOT / "data" / "raw" / "v2_update" / "taxonomy_v2.tsv",
        functional=REPO_ROOT / "data" / "raw" / "v2_update" / "functional_annotations_v2.tsv",
        out_dir=tmp_path / "v2.0",
        release_tag="v2.0",
        synonyms=syn_path,
        apply_synonyms=True,
    )

    assert res_v1["passed_qc"] == 26
    assert res_v1["rejected_qc"] == 7
    assert res_v2["passed_qc"] == 32
    assert res_v2["rejected_qc"] == 5
    assert res_v2["coverage"]["coverage_pct"] > res_v1["coverage"]["coverage_pct"]
    assert res_v2["coverage"]["coverage_pct"] == 100.0

    # Verify foreign-key integrity and synonym-aware SQLite querying
    v2_db = Path(res_v2["db_path"])
    conn = sqlite3.connect(v2_db)
    assert conn.execute("PRAGMA foreign_key_check;").fetchall() == []
    conn.close()

    # Querying by LEGACY name "Lactobacillus plantarum" must still resolve to Lactiplantibacillus plantarum!
    hits = query_taxon(v2_db, "Lactobacillus plantarum")
    assert len(hits) == 1
    assert hits[0]["species"] == "Lactiplantibacillus plantarum"
    assert hits[0]["was_renamed"] == 1

    # Verify DADA2, QIIME2, and Functional TSV exports exist and follow expected syntax
    dada2_16s = Path(res_v2["exports"]["dada2_16s"]).read_text(encoding="utf-8")
    assert ">Bacteria;" in dada2_16s
    qiime_tax = Path(res_v2["exports"]["qiime2_taxonomy"]).read_text(encoding="utf-8")
    assert "Feature ID\tTaxon" in qiime_tax
    assert "k__Fungi;" in qiime_tax and "d__Bacteria;" in qiime_tax
    func_tsv = Path(res_v2["exports"]["functional_tsv"]).read_text(encoding="utf-8")
    assert "Metschnikowia pulcherrima" in func_tsv

    # Verify automated diff report & figures
    diff_res = generate_diff_report(
        v1_db=Path(res_v1["db_path"]),
        v2_db=v2_db,
        report_path=tmp_path / "audit.md",
        figures_dir=tmp_path / "figs",
    )
    assert diff_res["added_count"] == 6
    assert diff_res["renamed_count"] == 7
    assert (tmp_path / "audit.md").exists()
    assert (tmp_path / "figs" / "fig1_functional_coverage_v1_v2.png").exists()
    assert (tmp_path / "figs" / "fig2_curation_audit_summary.png").exists()
