"""Automated version audit and diff report generator (v1.0 -> v2.0) with visual summary figures."""

from __future__ import annotations

import sqlite3
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def _load_release_snapshot(db_path: Path) -> dict:
    conn = sqlite3.connect(db_path)
    conn.row_factory = sqlite3.Row
    try:
        meta = dict(conn.execute("SELECT * FROM db_releases LIMIT 1").fetchone())
        taxa = [dict(r) for r in conn.execute("SELECT * FROM taxa ORDER BY marker, species").fetchall()]
        qa_rows = [dict(r) for r in conn.execute("SELECT * FROM qa_audit_log").fetchall()]
        links = [
            dict(r)
            for r in conn.execute(
                """
                SELECT t.record_id, t.marker, t.species, t.genus, ft.trait_code, ft.trait_name,
                       ft.category, ft.kegg_module, tfm.annotation_level
                FROM taxon_function_map tfm
                JOIN taxa t ON t.record_id = tfm.record_id
                JOIN functional_traits ft ON ft.trait_code = tfm.trait_code
                """
            ).fetchall()
        ]
        return {"meta": meta, "taxa": taxa, "qa": qa_rows, "links": links}
    finally:
        conn.close()


def generate_diff_report(
    v1_db: Path,
    v2_db: Path,
    report_path: Path,
    figures_dir: Path | None = None,
) -> dict:
    """Compare two curated SQLite releases and produce a Markdown audit report and optional summary plots."""
    s1 = _load_release_snapshot(v1_db)
    s2 = _load_release_snapshot(v2_db)

    taxa1_by_id = {t["record_id"]: t for t in s1["taxa"]}
    taxa2_by_id = {t["record_id"]: t for t in s2["taxa"]}

    added_ids = sorted(set(taxa2_by_id) - set(taxa1_by_id))
    removed_ids = sorted(set(taxa1_by_id) - set(taxa2_by_id))
    shared_ids = sorted(set(taxa1_by_id) & set(taxa2_by_id))

    renamed_between_versions = []
    for rid in shared_ids:
        sp1 = taxa1_by_id[rid]["species"]
        sp2 = taxa2_by_id[rid]["species"]
        if sp1 != sp2:
            renamed_between_versions.append((rid, taxa2_by_id[rid]["marker"], sp1, sp2, taxa2_by_id[rid]["ncbi_taxid"]))

    ann1 = {lk["record_id"] for lk in s1["links"]}
    ann2 = {lk["record_id"] for lk in s2["links"]}
    newly_annotated_shared = sorted((ann2 - ann1) & set(shared_ids))

    unannotated_v2 = [t for t in s2["taxa"] if t["record_id"] not in ann2]

    def marker_cov(snap: dict, marker: str) -> tuple[int, int, float]:
        sub = [t for t in snap["taxa"] if t["marker"] == marker]
        ann_set = {lk["record_id"] for lk in snap["links"] if lk["marker"] == marker}
        n_ann = sum(1 for t in sub if t["record_id"] in ann_set)
        return n_ann, len(sub), (100.0 * n_ann / len(sub) if sub else 0.0)

    c1_16s = marker_cov(s1, "16S")
    c2_16s = marker_cov(s2, "16S")
    c1_its = marker_cov(s1, "ITS")
    c2_its = marker_cov(s2, "ITS")

    # Build Markdown Audit Report
    lines = [
        f"# Database Release Audit & Diff Report (`{s1['meta']['release_tag']}` → `{s2['meta']['release_tag']}`)",
        "",
        "> Automated audit comparing curated taxonomic & functional microbiome database releases (16S rRNA + ITS).",
        "",
        "## 1. Executive Summary",
        "",
        "| Metric | `" + s1["meta"]["release_tag"] + "` (Baseline) | `" + s2["meta"]["release_tag"] + "` (Updated) | Delta |",
        "| :--- | :---: | :---: | :---: |",
        f"| Raw FASTA entries ingested | {s1['meta']['raw_fasta_count']} | {s2['meta']['raw_fasta_count']} | {s2['meta']['raw_fasta_count'] - s1['meta']['raw_fasta_count']:+d} |",
        f"| Curated records passing QC | {s1['meta']['passed_qc_count']} | {s2['meta']['passed_qc_count']} | {s2['meta']['passed_qc_count'] - s1['meta']['passed_qc_count']:+d} |",
        f"| Rejected anomalies (QA blocked) | {s1['meta']['rejected_qc_count']} | {s2['meta']['rejected_qc_count']} | {s2['meta']['rejected_qc_count'] - s1['meta']['rejected_qc_count']:+d} |",
        f"| Functional annotation coverage (Overall) | {s1['meta']['functional_coverage_pct']:.1f}% | **{s2['meta']['functional_coverage_pct']:.1f}%** | **+{s2['meta']['functional_coverage_pct'] - s1['meta']['functional_coverage_pct']:.1f} pp** |",
        f"| Functional coverage — 16S (Bacteria) | {c1_16s[0]}/{c1_16s[1]} ({c1_16s[2]:.1f}%) | {c2_16s[0]}/{c2_16s[1]} ({c2_16s[2]:.1f}%) | +{c2_16s[2] - c1_16s[2]:.1f} pp |",
        f"| Functional coverage — ITS (Fungi/Yeasts) | {c1_its[0]}/{c1_its[1]} ({c1_its[2]:.1f}%) | {c2_its[0]}/{c2_its[1]} ({c2_its[2]:.1f}%) | +{c2_its[2] - c1_its[2]:.1f} pp |",
        f"| Taxonomic reclassifications tracked (`v1` → `v2`) | — | **{len(renamed_between_versions)}** | — |",
        "",
        "## 2. Taxonomic Reclassifications & Nomenclature Updates",
        "",
        "| Record ID | Marker | Legacy Name (`v1.0`) | Updated Name (`v2.0`) | NCBI TaxID |",
        "| :--- | :---: | :--- | :--- | :---: |",
    ]
    for rid, mk, sp1, sp2, taxid in renamed_between_versions:
        lines.append(f"| `{rid}` | {mk} | *{sp1}* | ***{sp2}*** | `{taxid}` |")

    lines += [
        "",
        f"## 3. Newly Added Reference Taxa ({len(added_ids)})",
        "",
        "| Record ID | Marker | Species | Family | NCBI TaxID |",
        "| :--- | :---: | :--- | :--- | :---: |",
    ]
    for rid in added_ids:
        t = taxa2_by_id[rid]
        lines.append(f"| `{rid}` | {t['marker']} | *{t['species']}* | {t['family']} | `{t['ncbi_taxid']}` |")

    lines += [
        "",
        f"## 4. Existing Taxa Gaining Functional Annotation in `{s2['meta']['release_tag']}` ({len(newly_annotated_shared)})",
        "",
        "| Record ID | Marker | Species | Category | KEGG Module |",
        "| :--- | :---: | :--- | :--- | :---: |",
    ]
    links2_by_id = {lk["record_id"]: lk for lk in s2["links"]}
    for rid in newly_annotated_shared:
        lk = links2_by_id[rid]
        lines.append(f"| `{rid}` | {lk['marker']} | *{lk['species']}* | `{lk['category']}` | `{lk['kegg_module']}` |")

    lines += [
        "",
        f"## 5. QA Rejections Blocked Before Production (`{s2['meta']['release_tag']}`)",
        "",
        "| Record ID | Rule Code | Severity | Detail |",
        "| :--- | :--- | :---: | :--- |",
    ]
    for q in s2["qa"]:
        if q["severity"] in {"REJECTED", "NORMALIZED"}:
            lines.append(f"| `{q['record_id']}` | `{q['rule_code']}` | {q['severity']} | {q['detail']} |")

    lines += [
        "",
        f"## 6. Remaining Functional Gaps (`{len(unannotated_v2)}` taxa)",
        "",
    ]
    if not unannotated_v2:
        lines.append("All curated reference taxa in this release have verified species- or genus-level functional annotations.")
    else:
        for t in unannotated_v2:
            lines.append(f"- `{t['record_id']}` (*{t['species']}*, {t['marker']})")

    report_path.parent.mkdir(parents=True, exist_ok=True)
    report_path.write_text("\n".join(lines) + "\n", encoding="utf-8")

    # Optional visual summary figures for README
    if figures_dir is not None:
        figures_dir.mkdir(parents=True, exist_ok=True)
        _plot_coverage_and_categories(s1, s2, c1_16s[2], c2_16s[2], c1_its[2], c2_its[2], figures_dir)
        _plot_qa_summary(s1, s2, len(renamed_between_versions), len(added_ids), figures_dir)

    return {
        "added_count": len(added_ids),
        "removed_count": len(removed_ids),
        "renamed_count": len(renamed_between_versions),
        "newly_annotated_shared": len(newly_annotated_shared),
        "v1_coverage_pct": s1["meta"]["functional_coverage_pct"],
        "v2_coverage_pct": s2["meta"]["functional_coverage_pct"],
        "report_path": str(report_path),
    }


def _plot_coverage_and_categories(
    s1: dict,
    s2: dict,
    c1_16s: float,
    c2_16s: float,
    c1_its: float,
    c2_its: float,
    figures_dir: Path,
) -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.5, 4.8), dpi=200)
    fig.patch.set_facecolor("white")

    # Panel A: Functional Coverage v1 -> v2
    labels = ["Overall DB", "16S (Bacteria)", "ITS (Fungi/Yeasts)"]
    v1_vals = [s1["meta"]["functional_coverage_pct"], c1_16s, c1_its]
    v2_vals = [s2["meta"]["functional_coverage_pct"], c2_16s, c2_its]
    x = range(len(labels))
    w = 0.34

    bars1 = ax1.bar([i - w / 2 for i in x], v1_vals, width=w, label="v1.0 (Legacy)", color="#94A3B8", edgecolor="#475569")
    bars2 = ax1.bar([i + w / 2 for i in x], v2_vals, width=w, label="v2.0 (Curated)", color="#0F766E", edgecolor="#115E59")
    for b in bars1:
        ax1.text(b.get_x() + b.get_width() / 2, b.get_height() + 2, f"{b.get_height():.1f}%", ha="center", va="bottom", fontsize=9, color="#334155")
    for b in bars2:
        ax1.text(b.get_x() + b.get_width() / 2, b.get_height() + 2, f"{b.get_height():.1f}%", ha="center", va="bottom", fontsize=9, fontweight="bold", color="#0F766E")

    ax1.set_xticks(list(x))
    ax1.set_xticklabels(labels, fontsize=10)
    ax1.set_ylim(0, 116)
    ax1.set_ylabel("Functional Annotation Coverage (%)", fontsize=10)
    ax1.set_title("A. Functional Annotation Gain (v1.0 → v2.0)", fontsize=11, fontweight="bold", pad=10)
    ax1.legend(frameon=False, loc="upper right")
    ax1.spines[["top", "right"]].set_visible(False)

    # Panel B: Functional Category Distribution in v2.0
    cat_counts: dict[str, int] = {}
    for lk in s2["links"]:
        cat = lk["category"].replace("_", " ").title()
        cat_counts[cat] = cat_counts.get(cat, 0) + 1
    cats_sorted = sorted(cat_counts.items(), key=lambda kv: kv[1])
    cat_names = [k for k, _ in cats_sorted]
    cat_vals = [v for _, v in cats_sorted]

    palette = ["#1D4ED8" if ("Soil" in n or "Plant" in n) else "#7C3AED" for n in cat_names]
    bars = ax2.barh(cat_names, cat_vals, color=palette, alpha=0.88)
    for b in bars:
        ax2.text(b.get_width() + 0.15, b.get_y() + b.get_height() / 2, str(int(b.get_width())), va="center", fontsize=9, fontweight="bold", color="#1E293B")

    ax2.set_xlabel("Curated Taxa Count (v2.0)", fontsize=10)
    ax2.set_xlim(0, max(cat_vals) + 1.8)
    ax2.set_title("B. Agro-Soil (Blue) vs. Wine/Food (Purple) Traits", fontsize=11, fontweight="bold", pad=10)
    ax2.spines[["top", "right"]].set_visible(False)

    plt.tight_layout()
    plt.savefig(figures_dir / "fig1_functional_coverage_v1_v2.png", bbox_inches="tight")
    plt.close(fig)


def _plot_qa_summary(
    s1: dict,
    s2: dict,
    n_renamed: int,
    n_added: int,
    figures_dir: Path,
) -> None:
    fig, ax = plt.subplots(figsize=(9.5, 4.2), dpi=200)
    fig.patch.set_facecolor("white")

    metrics = [
        "Curated Taxa\n(v1.0)",
        "Curated Taxa\n(v2.0)",
        "QA Anomalies\nBlocked (v1+v2)",
        "Legacy Synonyms\nUpdated (v1→v2)",
        "New Reference\nTaxa Added",
    ]
    values = [
        s1["meta"]["passed_qc_count"],
        s2["meta"]["passed_qc_count"],
        s1["meta"]["rejected_qc_count"] + s2["meta"]["rejected_qc_count"],
        n_renamed,
        n_added,
    ]
    colors = ["#64748B", "#0F766E", "#DC2626", "#D97706", "#2563EB"]
    bars = ax.bar(metrics, values, color=colors, width=0.55)
    for b in bars:
        ax.text(b.get_x() + b.get_width() / 2, b.get_height() + 0.8, str(int(b.get_height())), ha="center", va="bottom", fontsize=10, fontweight="bold", color="#0F172A")

    ax.set_ylim(0, max(values) + 7)
    ax.set_ylabel("Record Count", fontsize=10)
    ax.set_title("Database Curation Pipeline Audit Summary (Real NCBI RefSeq 16S + ITS Panel)", fontsize=11.5, fontweight="bold", pad=12)
    ax.spines[["top", "right"]].set_visible(False)

    plt.tight_layout()
    plt.savefig(figures_dir / "fig2_curation_audit_summary.png", bbox_inches="tight")
    plt.close(fig)
