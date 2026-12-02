# TaxFunc DB Curator — Taxonomic & Functional Microbiome Database Pipeline

[![CI — TaxFunc DB Curator](https://github.com/Guillemerp/taxfunc-db-curator/actions/workflows/ci.yml/badge.svg)](https://github.com/Guillemerp/taxfunc-db-curator/actions/workflows/ci.yml)
[![Python 3.11 | 3.12](https://img.shields.io/badge/Python-3.11%20%7C%203.12-3776AB?logo=python&logoColor=white)](https://www.python.org/)
[![SQLite](https://img.shields.io/badge/Storage-SQLite%20Relational-003B57?logo=sqlite&logoColor=white)](https://www.sqlite.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)

> **Reproducible Python CLI pipeline for curating, validating, version-auditing (`v1.0 → v2.0`), and exporting taxonomic & functional 16S rRNA and ITS microbiome reference databases — built for agricultural soil, vineyard, and wine/agri-food metagenomics.**

<details>
<summary><strong>🇪🇸 Resumen Ejecutivo (Español)</strong></summary>

En entornos productivos de metagenómica agrícola y agroalimentaria (como el análisis de microbioma de suelos, viñedos y fermentaciones), mantener actualizadas las **bases de datos taxonómicas y funcionales** plantea retos críticos que raramente se cubren en tutoriales académicos:

- **Calidad de secuencias de referencia:** entradas duplicadas, fragmentos truncados, caracteres no-IUPAC y secuencias incluso en NCBI RefSeq con exceso de bases ambiguas (`N` > 2 %).
- **Deriva taxonómica y sinónimos:** reclasificaciones modernas (p. ej. la división del género *Lactobacillus* en *Lactiplantibacillus* / *Levilactobacillus*, *Bacillus megaterium* → *Priestia megaterium*, *Pseudomonas stutzeri* → *Stutzerimonas stutzeri*, *Candida zemplinina* → *Starmerella bacillaris*, *Dekkera bruxellensis* → *Brettanomyces bruxellensis*) que rompen la continuidad de informes históricos si no se versionan con tablas de sinónimos y `NCBI TaxID`.
- **Huecos de anotación funcional:** taxones relevantes sin vínculo claro a funciones agronómicas (fijación de N, solubilización de P, PGPB, biocontrol, fitopatógenos) ni enológicas/alimentarias (fermentación maloláctica, bioprotección sin sulfitos, deterioro acético o fenólico).

**`taxfunc-db-curator`** automatiza todo el ciclo de curación sobre un panel real de secuencias **16S e ITS descargadas de NCBI**, generando una **base de datos relacional SQLite** validada con integridad referencial, exportaciones listas para **DADA2**, **QIIME2** y pipelines downstream (consumida directamente por [`food-microbiome-16s-its`](https://github.com/Guillemerp/food-microbiome-16s-its)), un **informe automático de auditoría `diff v1.0 → v2.0`** y verificación continua con **`pytest` + GitHub Actions**.

</details>

---

## Architecture & Data Flow

```mermaid
flowchart LR
    A["Raw Reference Inputs\nFASTA (16S + ITS)\nTaxonomy TSV\nFunctional Traits TSV"] --> B["1. FASTA QC Engine\nIUPAC · Length Bounds\nN% <= 2% · SHA-256 Dedup"]
    B --> C["2. Taxonomy Normalizer\n7-Rank Standardization\nSynonym Resolution\nHierarchy Conflict Audit"]
    C --> D["3. Functional Mapper\nFAPROTAX · FUNGuild · KEGG\nSpecies Exact -> Genus Fallback\nCoverage Gap Analysis"]
    D --> E["4. Normalized SQLite DB\ntaxa · sequences · synonyms\nfunctional_traits · qa_audit_log"]
    E --> F["Production Exports\nDADA2 assignTaxonomy FASTA\nQIIME2 TSV + FASTA\nTaxon->Function TSV"]
    E --> G["Version Diff Engine\nrelease_audit_v1_to_v2.md\nVisual Audit Charts"]
```

---

## Real-World Audit Results (`v1.0 → v2.0` on NCBI 16S + ITS Panel)

Using 34 real reference sequences fetched from **NCBI RefSeq/GenBank** (20 bacterial 16S rRNA + 14 fungal/yeast ITS spanning agricultural soil PGPB, plant pathogens, biocontrol agents, and wine fermentation/spoilage microbes) plus realistic raw QA anomalies:

| Audit Metric | `v1.0` (Legacy Baseline) | `v2.0` (Curated Update) | Delta |
| :--- | :---: | :---: | :---: |
| Raw FASTA entries ingested | 33 | 37 | `+4` |
| Curated records passing QC | 26 | **32** | **`+6`** |
| QA anomalies blocked before production | 7 | 5 | `-2` |
| **Overall functional annotation coverage** | 76.9% | **100.0%** | **`+23.1 pp`** |
| 16S (Bacteria) functional coverage | 13/16 (81.2%) | **18/18 (100.0%)** | `+18.8 pp` |
| ITS (Fungi/Yeasts) functional coverage | 7/10 (70.0%) | **14/14 (100.0%)** | `+30.0 pp` |
| Legacy taxonomic reclassifications tracked | — | **7** | — |

> **Real NCBI RefSeq QC catch:** Without any artificial modification, our `HIGH_AMBIGUOUS_N` rule (`> 2% N`) flagged two genuine NCBI RefSeq Targeted Loci 16S entries (`NR_118976.1` at **6.24% N** and `NR_118978.1` at **3.48% N**), alongside exact SHA-256 duplicates (`DUP_0001|16S`) and truncated fragments (`SHORT_0003|16S`, 115 bp). Full details are logged in [data/releases/release_audit_v1_to_v2.md](data/releases/release_audit_v1_to_v2.md).

### Visual Audit Highlights

![Functional Annotation Gain and Domain Breakdown](figures/fig1_functional_coverage_v1_v2.png)

![Database Curation Pipeline Audit Summary](figures/fig2_curation_audit_summary.png)

---

## Key Features

- **Marker-Aware FASTA QC (`fasta_qc.py`):** Enforces marker-specific length thresholds (`16S: 250–2,200 bp`, `ITS: 200–1,800 bp`), IUPAC compliance, maximum ambiguous `N` rate, and exact **SHA-256 sequence deduplication**.
- **7-Rank Taxonomic Standardization & Synonym Resolution (`taxonomy.py`):** Harmonizes mixed `d__`/`k__` prefixes, converts `Incertae_Sedis`/`unclassified` placeholders, detects genus-to-family hierarchy conflicts, and applies curated modern reclassifications (*Lactobacillus* split, *Priestia*, *Stutzerimonas*, *Starmerella bacillaris*, *Brettanomyces bruxellensis*, *Botrytis cinerea*) while preserving `original_species` and `ncbi_taxid` traceability.
- **Hierarchical Functional Mapping (`functional.py`):** Maps taxa to agricultural & wine/food ecological traits (FAPROTAX, FUNGuild, KEGG modules) using **exact species matching first** and **genus-level fallback** with explicit `annotation_level` provenance.
- **Normalized SQLite Storage (`database.py`):** 7-table schema (`db_releases`, `taxa`, `taxonomic_synonyms`, `sequences`, `functional_traits`, `taxon_function_map`, `qa_audit_log`) verified via `PRAGMA foreign_key_check`. Querying by a legacy name (e.g., `"Lactobacillus plantarum"`) transparently resolves to its modern entry (*Lactiplantibacillus plantarum*).
- **Multi-Pipeline Production Exports (`exporters.py`):**
  - `dada2_16s_<release>.fasta` & `dada2_its_<release>.fasta` (`assignTaxonomy` format)
  - `qiime2_taxonomy_<release>.tsv` & `qiime2_sequences_<release>.fasta`
  - `taxon_functional_annotations_<release>.tsv` *(directly consumed by [`food-microbiome-16s-its`](https://github.com/Guillemerp/food-microbiome-16s-its))*
- **Automated Version Diff & CI (`diff_report.py`, `tests/`):** Produces [release_audit_v1_to_v2.md](data/releases/release_audit_v1_to_v2.md) and summary PNG charts, continuously verified by `pytest` across Python 3.11 and 3.12 on GitHub Actions.

---

## Quickstart & CLI Usage

```bash
# 1. Install in editable mode with dev dependencies
pip install -e ".[dev]"

# 2. Run automated unit & integration tests
pytest -v

# 3. Reproduce the complete v1.0 -> v2.0 curation, SQLite builds, exports & audit diff
taxfunc-curator run-demo --repo-root .

# 4. Query the curated SQLite database using either modern OR legacy synonym names
taxfunc-curator query --db data/releases/v2.0/taxfunc_v2.0.sqlite --term "Lactobacillus plantarum"
taxfunc-curator query --db data/releases/v2.0/taxfunc_v2.0.sqlite --term "soil_pgpb"
```

### Example Synonym-Aware Query Output

```json
[
  {
    "record_id": "NR_117813.1|16S",
    "marker": "16S",
    "ncbi_taxid": 1590,
    "genus": "Lactiplantibacillus",
    "species": "Lactiplantibacillus plantarum",
    "original_species": "Lactobacillus plantarum",
    "was_renamed": 1,
    "length": 1466,
    "gc_content": 0.5116,
    "trait_code": "MLF_BIOPROT",
    "trait_name": "Malolactic fermentation & bacteriocin bioprotection",
    "category": "wine_bioprotection",
    "kegg_module": "M00001",
    "annotation_level": "species_exact"
  }
]
```

---

## Repository Structure

```text
taxfunc-db-curator/
├── .github/workflows/ci.yml              # GitHub Actions CI (pytest + CLI smoke test on Py 3.11 & 3.12)
├── data/
│   ├── reference/                        # Real NCBI fetched panel cache & curated synonym_rules.tsv
│   ├── raw/v1_legacy/                    # Legacy 16S/ITS FASTA, messy taxonomy & sparse functional table
│   ├── raw/v2_update/                    # Updated 16S/ITS FASTA, expanded taxa & curated functional table
│   └── releases/                         # Versioned SQLite DBs, DADA2/QIIME2/TSV exports & diff audit
├── figures/                              # Auto-generated audit charts embedded above
├── scripts/fetch_ncbi_reference_panel.py # Reproducible NCBI E-utilities data acquisition script
├── src/taxfunc_curator/                  # Modular Python package (CLI, QC, taxonomy, functional, SQLite, diff)
├── tests/test_curator.py                 # Unit & end-to-end integration tests (pytest)
├── pyproject.toml
├── LICENSE
└── README.md
```

---

## Ecosystem Connection

The curated `taxon_functional_annotations_v2.0.tsv` table exported by this repository is consumed directly by my companion R + Quarto wine microbiome project, **[`food-microbiome-16s-its`](https://github.com/Guillemerp/food-microbiome-16s-its)**, connecting database engineering (Python/SQLite) with downstream 16S/ITS microbial ecology analysis (R/DADA2/phyloseq).
