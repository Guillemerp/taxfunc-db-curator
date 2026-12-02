"""Command-line interface for taxfunc-db-curator."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from taxfunc_curator.database import build_sqlite_release, query_taxon
from taxfunc_curator.diff_report import generate_diff_report
from taxfunc_curator.exporters import export_release_artifacts
from taxfunc_curator.fasta_qc import parse_fasta, run_fasta_qc
from taxfunc_curator.functional import compute_coverage_stats, load_functional_traits, map_taxa_to_functions
from taxfunc_curator.taxonomy import curate_taxonomy, load_synonym_rules


def run_build(
    fasta: Path,
    taxonomy: Path,
    functional: Path,
    out_dir: Path,
    release_tag: str,
    synonyms: Path | None = None,
    apply_synonyms: bool = True,
    max_ambiguous_rate: float = 0.02,
) -> dict:
    """Execute end-to-end curation: FASTA QC -> Taxonomy normalization -> Functional mapping -> SQLite -> Exports."""
    raw_count = len(parse_fasta(fasta))
    passed_fasta, fasta_issues = run_fasta_qc(fasta, max_ambiguous_rate=max_ambiguous_rate)
    valid_ids = {f.record_id for f in passed_fasta}

    syn_rules = load_synonym_rules(synonyms)
    curated_taxa, tax_issues = curate_taxonomy(
        taxonomy,
        valid_record_ids=valid_ids,
        synonym_rules=syn_rules,
        apply_synonyms=apply_synonyms,
    )

    traits = load_functional_traits(functional, synonym_rules=syn_rules, resolve_synonyms=apply_synonyms)
    links, unannotated = map_taxa_to_functions(curated_taxa, traits)
    cov_stats = compute_coverage_stats(curated_taxa, links)

    all_issues = fasta_issues + tax_issues
    db_path = out_dir / f"taxfunc_{release_tag}.sqlite"
    build_sqlite_release(
        db_path=db_path,
        release_tag=release_tag,
        fasta_records=passed_fasta,
        curated_taxa=curated_taxa,
        synonym_rules=syn_rules,
        traits=traits,
        links=links,
        qa_issues=all_issues,
        raw_fasta_count=raw_count,
        coverage_pct=cov_stats["coverage_pct"],
    )

    export_paths = export_release_artifacts(db_path, out_dir / "exports", release_tag)
    return {
        "release_tag": release_tag,
        "db_path": str(db_path),
        "raw_fasta_count": raw_count,
        "passed_qc": len(passed_fasta),
        "rejected_qc": sum(1 for i in all_issues if i.severity == "REJECTED"),
        "synonyms_applied": sum(1 for t in curated_taxa if t.was_renamed),
        "coverage": cov_stats,
        "unannotated_species": [t.species for t in unannotated],
        "exports": {k: str(v) for k, v in export_paths.items()},
    }


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="taxfunc-curator",
        description="Curate, validate, version-audit, and export taxonomic & functional microbiome databases (16S/ITS).",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    # build
    p_build = sub.add_parser("build", help="Run full QC, taxonomic curation, functional mapping, SQLite build & export.")
    p_build.add_argument("--fasta", type=Path, required=True)
    p_build.add_argument("--taxonomy", type=Path, required=True)
    p_build.add_argument("--functional", type=Path, required=True)
    p_build.add_argument("--synonyms", type=Path, default=None)
    p_build.add_argument("--no-synonyms", action="store_true", help="Do not apply synonym rules (baseline legacy build).")
    p_build.add_argument("--release", required=True, help="Release tag, e.g. v1.0 or v2.0")
    p_build.add_argument("--out-dir", type=Path, required=True)

    # query
    p_query = sub.add_parser("query", help="Query a curated SQLite release by taxon, synonym, or functional category.")
    p_query.add_argument("--db", type=Path, required=True)
    p_query.add_argument("--term", required=True)

    # diff
    p_diff = sub.add_parser("diff", help="Generate automated Markdown audit diff & plots between two SQLite releases.")
    p_diff.add_argument("--v1-db", type=Path, required=True)
    p_diff.add_argument("--v2-db", type=Path, required=True)
    p_diff.add_argument("--out-report", type=Path, required=True)
    p_diff.add_argument("--figures-dir", type=Path, default=None)

    # run-demo
    p_demo = sub.add_parser("run-demo", help="Run the bundled v1.0 -> v2.0 agricultural & wine 16S/ITS demo.")
    p_demo.add_argument("--repo-root", type=Path, default=Path("."))

    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)

    if args.command == "build":
        summary = run_build(
            fasta=args.fasta,
            taxonomy=args.taxonomy,
            functional=args.functional,
            out_dir=args.out_dir,
            release_tag=args.release,
            synonyms=args.synonyms,
            apply_synonyms=not args.no_synonyms,
        )
        print(json.dumps(summary, indent=2))
        return 0

    if args.command == "query":
        hits = query_taxon(args.db, args.term)
        print(json.dumps(hits, indent=2))
        return 0

    if args.command == "diff":
        summary = generate_diff_report(args.v1_db, args.v2_db, args.out_report, args.figures_dir)
        print(json.dumps(summary, indent=2))
        return 0

    if args.command == "run-demo":
        root = args.repo_root.resolve()
        syn_path = root / "data" / "reference" / "synonym_rules.tsv"
        res_v1 = run_build(
            fasta=root / "data" / "raw" / "v1_legacy" / "amplicon_ref_v1.fasta",
            taxonomy=root / "data" / "raw" / "v1_legacy" / "taxonomy_v1.tsv",
            functional=root / "data" / "raw" / "v1_legacy" / "functional_annotations_v1.tsv",
            out_dir=root / "data" / "releases" / "v1.0",
            release_tag="v1.0",
            synonyms=syn_path,
            apply_synonyms=False,
        )
        res_v2 = run_build(
            fasta=root / "data" / "raw" / "v2_update" / "amplicon_ref_v2.fasta",
            taxonomy=root / "data" / "raw" / "v2_update" / "taxonomy_v2.tsv",
            functional=root / "data" / "raw" / "v2_update" / "functional_annotations_v2.tsv",
            out_dir=root / "data" / "releases" / "v2.0",
            release_tag="v2.0",
            synonyms=syn_path,
            apply_synonyms=True,
        )
        diff_res = generate_diff_report(
            v1_db=Path(res_v1["db_path"]),
            v2_db=Path(res_v2["db_path"]),
            report_path=root / "data" / "releases" / "release_audit_v1_to_v2.md",
            figures_dir=root / "figures",
        )
        print(json.dumps({"v1": res_v1, "v2": res_v2, "diff": diff_res}, indent=2))
        return 0

    return 1


if __name__ == "__main__":
    raise SystemExit(main())
