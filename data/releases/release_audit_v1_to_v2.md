# Database Release Audit & Diff Report (`v1.0` → `v2.0`)

> Automated audit comparing curated taxonomic & functional microbiome database releases (16S rRNA + ITS).

## 1. Executive Summary

| Metric | `v1.0` (Baseline) | `v2.0` (Updated) | Delta |
| :--- | :---: | :---: | :---: |
| Raw FASTA entries ingested | 33 | 37 | +4 |
| Curated records passing QC | 26 | 32 | +6 |
| Rejected anomalies (QA blocked) | 7 | 5 | -2 |
| Functional annotation coverage (Overall) | 76.9% | **100.0%** | **+23.1 pp** |
| Functional coverage — 16S (Bacteria) | 13/16 (81.2%) | 18/18 (100.0%) | +18.8 pp |
| Functional coverage — ITS (Fungi/Yeasts) | 7/10 (70.0%) | 14/14 (100.0%) | +30.0 pp |
| Taxonomic reclassifications tracked (`v1` → `v2`) | — | **7** | — |

## 2. Taxonomic Reclassifications & Nomenclature Updates

| Record ID | Marker | Legacy Name (`v1.0`) | Updated Name (`v2.0`) | NCBI TaxID |
| :--- | :---: | :--- | :--- | :---: |
| `NR_044704.2|16S` | 16S | *Lactobacillus brevis* | ***Levilactobacillus brevis*** | `1580` |
| `NR_103934.2|16S` | 16S | *Pseudomonas stutzeri* | ***Stutzerimonas stutzeri*** | `96563` |
| `NR_117813.1|16S` | 16S | *Lactobacillus plantarum* | ***Lactiplantibacillus plantarum*** | `1590` |
| `PV138123.1|ITS` | ITS | *Botryotinia fuckeliana* | ***Botrytis cinerea*** | `40559` |
| `PZ544175.1|ITS` | ITS | *Candida zemplinina* | ***Starmerella bacillaris*** | `1247836` |
| `QB206964.1|ITS` | ITS | *Dekkera bruxellensis* | ***Brettanomyces bruxellensis*** | `5007` |
| `QB382509.1|16S` | 16S | *Bacillus megaterium* | ***Priestia megaterium*** | `1404` |

## 3. Newly Added Reference Taxa (6)

| Record ID | Marker | Species | Family | NCBI TaxID |
| :--- | :---: | :--- | :--- | :---: |
| `NR_040879.1|16S` | 16S | *Nitrosomonas europaea* | Nitrosomonadaceae | `915` |
| `NR_119100.1|16S` | 16S | *Azospirillum brasilense* | Azospirillaceae | `192` |
| `PV092686.1|ITS` | ITS | *Torulaspora delbrueckii* | Saccharomycetaceae | `4950` |
| `PZ575180.1|ITS` | ITS | *Metschnikowia pulcherrima* | Metschnikowiaceae | `27326` |
| `PZ690152.1|ITS` | ITS | *Lachancea thermotolerans* | Saccharomycetaceae | `381046` |
| `QB387224.1|ITS` | ITS | *Trichoderma harzianum* | Hypocreaceae | `5544` |

## 4. Existing Taxa Gaining Functional Annotation in `v2.0` (6)

| Record ID | Marker | Species | Category | KEGG Module |
| :--- | :---: | :--- | :--- | :---: |
| `NR_044704.2|16S` | 16S | *Levilactobacillus brevis* | `wine_spoilage` | `M00004` |
| `NR_112534.1|16S` | 16S | *Gluconobacter oxydans* | `wine_spoilage` | `M00004` |
| `NR_115654.1|16S` | 16S | *Pediococcus damnosus* | `wine_spoilage` | `M00549` |
| `PZ544175.1|ITS` | ITS | *Starmerella bacillaris* | `wine_fermentation` | `M00001` |
| `QB380022.1|ITS` | ITS | *Pichia kluyveri* | `wine_fermentation` | `M00021` |
| `QB394352.1|ITS` | ITS | *Alternaria alternata* | `plant_pathogen` | `M00549` |

## 5. QA Rejections Blocked Before Production (`v2.0`)

| Record ID | Rule Code | Severity | Detail |
| :--- | :--- | :---: | :--- |
| `NR_118976.1|16S` | `HIGH_AMBIGUOUS_N` | REJECTED | Ambiguous N fraction 6.24% exceeds limit 2.00% (93/1491 bp) |
| `NR_118978.1|16S` | `HIGH_AMBIGUOUS_N` | REJECTED | Ambiguous N fraction 3.48% exceeds limit 2.00% (48/1381 bp) |
| `DUP_0001|16S` | `DUPLICATE_SEQUENCE` | REJECTED | Exact sequence duplicate of PX246268.1|16S (SHA-256: 773b50acb744...) |
| `LOWQ_N_0002|ITS` | `HIGH_AMBIGUOUS_N` | REJECTED | Ambiguous N fraction 12.47% exceeds limit 2.00% (45/361 bp) |
| `SHORT_0003|16S` | `LENGTH_OUT_OF_BOUNDS` | REJECTED | Length 115 bp outside [250, 2200] bp for marker 16S |
| `NR_117813.1|16S` | `SYNONYM_UPDATED` | NORMALIZED | Resolved legacy taxon 'Lactobacillus plantarum' -> 'Lactiplantibacillus plantarum' (TaxID 1590) |
| `QB382509.1|16S` | `SYNONYM_UPDATED` | NORMALIZED | Resolved legacy taxon 'Bacillus megaterium' -> 'Priestia megaterium' (TaxID 1404) |
| `PZ544175.1|ITS` | `SYNONYM_UPDATED` | NORMALIZED | Resolved legacy taxon 'Candida zemplinina' -> 'Starmerella bacillaris' (TaxID 1247836) |

## 6. Remaining Functional Gaps (`0` taxa)

All curated reference taxa in this release have verified species- or genus-level functional annotations.
