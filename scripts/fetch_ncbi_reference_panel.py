"""Fetch real 16S rRNA (RefSeq) and ITS (RefSeq) sequences + NCBI TaxIDs for
agricultural soil, vineyard, and wine-fermentation reference microorganisms.

Generates:
  - data/reference/ncbi_fetched_panel.json (offline cache of real NCBI records)
  - data/reference/synonym_rules.tsv (curated modern nomenclature updates)
  - data/raw/v1_legacy/{amplicon_ref_v1.fasta, taxonomy_v1.tsv, functional_annotations_v1.tsv}
  - data/raw/v2_update/{amplicon_ref_v2.fasta, taxonomy_v2.tsv, functional_annotations_v2.tsv}
"""

from __future__ import annotations

import json
import time
import xml.etree.ElementTree as ET
from pathlib import Path

import requests

ESEARCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
ESUMMARY = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
HEADERS = {"User-Agent": "taxfunc-db-curator/1.0 (bioinformatics portfolio; contact: guillermomerchanp@gmail.com)"}

# (modern_species, legacy_species_or_None, marker, domain_group, in_v1)
PANEL: list[tuple[str, str | None, str, str, bool]] = [
    # --- Bacteria (16S rRNA) ---
    ("Oenococcus oeni", None, "16S", "wine", True),
    ("Lactiplantibacillus plantarum", "Lactobacillus plantarum", "16S", "wine_agri", True),
    ("Lacticaseibacillus casei", "Lactobacillus casei", "16S", "wine", True),
    ("Limosilactobacillus fermentum", "Lactobacillus fermentum", "16S", "wine", True),
    ("Levilactobacillus brevis", "Lactobacillus brevis", "16S", "wine", True),
    ("Pediococcus damnosus", None, "16S", "wine", True),
    ("Acetobacter aceti", None, "16S", "wine", True),
    ("Gluconobacter oxydans", None, "16S", "wine", True),
    ("Rhizobium leguminosarum", None, "16S", "agri", True),
    ("Bradyrhizobium japonicum", None, "16S", "agri", True),
    ("Azospirillum brasilense", None, "16S", "agri", False),
    ("Pseudomonas fluorescens", None, "16S", "agri", True),
    ("Pseudomonas putida", None, "16S", "agri", True),
    ("Stutzerimonas stutzeri", "Pseudomonas stutzeri", "16S", "agri", True),
    ("Bacillus subtilis", None, "16S", "agri", True),
    ("Priestia megaterium", "Bacillus megaterium", "16S", "agri", True),
    ("Streptomyces griseus", None, "16S", "agri", True),
    ("Agrobacterium tumefaciens", None, "16S", "agri", True),
    ("Xanthomonas campestris", None, "16S", "agri", True),
    ("Nitrosomonas europaea", None, "16S", "agri", False),
    # --- Fungi & Yeasts (ITS) ---
    ("Saccharomyces cerevisiae", None, "ITS", "wine", True),
    ("Hanseniaspora uvarum", None, "ITS", "wine", True),
    ("Metschnikowia pulcherrima", None, "ITS", "wine", False),
    ("Lachancea thermotolerans", None, "ITS", "wine", False),
    ("Torulaspora delbrueckii", None, "ITS", "wine", False),
    ("Starmerella bacillaris", "Candida zemplinina", "ITS", "wine", True),
    ("Pichia kluyveri", None, "ITS", "wine", True),
    ("Brettanomyces bruxellensis", "Dekkera bruxellensis", "ITS", "wine", True),
    ("Trichoderma harzianum", None, "ITS", "agri", False),
    ("Beauveria bassiana", None, "ITS", "agri", True),
    ("Botrytis cinerea", "Botryotinia fuckeliana", "ITS", "wine_agri", True),
    ("Fusarium oxysporum", None, "ITS", "agri", True),
    ("Alternaria alternata", None, "ITS", "agri", True),
    ("Aspergillus carbonarius", None, "ITS", "wine_agri", True),
]

# Real functional annotations (FAPROTAX / FUNGuild / KEGG modules / Agro-Wine ecological roles)
# (taxon_name, match_rank, source_db, trait_code, trait_name, category, kegg_module, in_v1)
FUNCTIONAL_TRAITS: list[tuple[str, str, str, str, str, str, str, bool]] = [
    # Wine & fermentation traits
    ("Oenococcus oeni", "species", "WineFuncDB/KEGG", "MLF", "Malolactic fermentation", "wine_fermentation", "M00001", True),
    ("Lactiplantibacillus plantarum", "species", "WineFuncDB/FAPROTAX", "MLF_BIOPROT", "Malolactic fermentation & bacteriocin bioprotection", "wine_bioprotection", "M00001", True),
    ("Lacticaseibacillus casei", "species", "FAPROTAX", "FERM_LACTIC", "Lactic acid fermentation", "food_fermentation", "M00001", True),
    ("Limosilactobacillus fermentum", "species", "FAPROTAX", "FERM_HETERO", "Heterofermentative lactic fermentation", "food_fermentation", "M00004", False),
    ("Levilactobacillus brevis", "species", "WineFuncDB", "SPOIL_LAB", "Biogenic amine & volatile acidity risk (LAB)", "wine_spoilage", "M00004", False),
    ("Pediococcus damnosus", "species", "WineFuncDB", "SPOIL_ROPINESS", "Exopolysaccharide ropiness & diacetyl spoilage", "wine_spoilage", "M00549", False),
    ("Acetobacter aceti", "species", "FAPROTAX/KEGG", "SPOIL_ACETIC", "Ethanol oxidation to acetic acid (volatile acidity)", "wine_spoilage", "M00009", True),
    ("Gluconobacter oxydans", "species", "FAPROTAX", "SPOIL_GLUCONIC", "Sugar oxidation to gluconic acid in grape must", "wine_spoilage", "M00004", False),
    ("Saccharomyces cerevisiae", "species", "FUNGuild/KEGG", "ALC_FERM", "Primary alcoholic fermentation (Crabtree-positive)", "wine_fermentation", "M00001", True),
    ("Hanseniaspora uvarum", "species", "FUNGuild/WineFuncDB", "EARLY_FERM_AROMA", "Early must colonization & acetate ester synthesis", "wine_fermentation", "M00001", True),
    ("Metschnikowia pulcherrima", "species", "FUNGuild/WineFuncDB", "BIOPROT_PULCH", "Non-sulfite bioprotection (pulcherrimin iron chelation)", "wine_bioprotection", "M00122", False),
    ("Lachancea thermotolerans", "species", "FUNGuild/WineFuncDB", "BIOACID_LACTIC", "Wine bio-acidification via L-lactic acid production", "wine_bioprotection", "M00001", False),
    ("Torulaspora delbrueckii", "species", "FUNGuild/WineFuncDB", "AROMA_LOW_VA", "Aroma enhancement & low volatile acidity co-fermentation", "wine_fermentation", "M00001", False),
    ("Starmerella bacillaris", "species", "FUNGuild/WineFuncDB", "FRUCTOPHILIC_GLYC", "Fructophilic fermentation & high glycerol synthesis", "wine_fermentation", "M00001", False),
    ("Pichia kluyveri", "species", "FUNGuild/WineFuncDB", "THIOL_AROMA", "Varietal thiol release & aromatic fermentation", "wine_fermentation", "M00021", False),
    ("Brettanomyces bruxellensis", "species", "FUNGuild/WineFuncDB", "SPOIL_PHENOL", "Volatile phenol spoilage (4-ethylphenol / 4-ethylguaiacol)", "wine_spoilage", "M00551", True),
    ("Aspergillus carbonarius", "species", "FUNGuild", "MYCOTOXIN_OTA", "Ochratoxin A mycotoxin producer (grape/must hazard)", "food_safety_hazard", "M00778", True),
    # Agricultural / soil / vineyard traits (AGQ Labs core)
    ("Rhizobium leguminosarum", "species", "FAPROTAX/KEGG", "N_FIX_SYMB", "Symbiotic biological nitrogen fixation", "soil_nutrient_cycling", "M00175", True),
    ("Bradyrhizobium japonicum", "species", "FAPROTAX/KEGG", "N_FIX_SYMB", "Symbiotic biological nitrogen fixation", "soil_nutrient_cycling", "M00175", True),
    ("Azospirillum brasilense", "species", "FAPROTAX/KEGG", "N_FIX_PGPB", "Free-living nitrogen fixation & auxin PGPB", "soil_pgpb", "M00175", False),
    ("Nitrosomonas europaea", "species", "FAPROTAX/KEGG", "NITRIFICATION", "Ammonia oxidation (aerobic nitrification)", "soil_nutrient_cycling", "M00528", False),
    ("Pseudomonas fluorescens", "species", "FAPROTAX", "PGPB_BIOCONTROL", "Siderophore biocontrol & phosphate solubilization (PGPB)", "soil_pgpb", "M00222", True),
    ("Pseudomonas putida", "species", "FAPROTAX", "PGPB_RHIZO", "Rhizosphere colonization & aromatic degradation (PGPB)", "soil_pgpb", "M00568", False),
    ("Stutzerimonas stutzeri", "species", "FAPROTAX/KEGG", "DENITRIF_NFIX", "Complete denitrification & diazotrophic soil cycling", "soil_nutrient_cycling", "M00529", False),
    ("Bacillus subtilis", "species", "FAPROTAX", "BIOCONTROL_LIPOP", "Antifungal lipopeptide biocontrol & PGPB", "soil_biocontrol", "M00120", True),
    ("Priestia megaterium", "species", "FAPROTAX", "P_SOLUB_PGPB", "Phosphate solubilization & vitamin B12 synthesis (PGPB)", "soil_pgpb", "M00122", False),
    ("Streptomyces griseus", "species", "FAPROTAX", "SAPRO_BIOCONTROL", "Chitinolytic organic matter degradation & biocontrol", "soil_biocontrol", "M00081", True),
    ("Agrobacterium tumefaciens", "species", "FAPROTAX", "PATHOGEN_GALL", "Plant pathogen (crown gall tumor induction in grapevine)", "plant_pathogen", "M00660", True),
    ("Xanthomonas campestris", "species", "FAPROTAX", "PATHOGEN_BLIGHT", "Plant pathogen (bacterial leaf spot / black rot)", "plant_pathogen", "M00660", True),
    ("Trichoderma harzianum", "species", "FUNGuild", "BIOCONTROL_MYCOPAR", "Mycoparasitic biocontrol & root colonization", "soil_biocontrol", "M00081", False),
    ("Beauveria bassiana", "species", "FUNGuild", "ENTOMOPATH_BIOC", "Entomopathogenic fungal biocontrol agent", "soil_biocontrol", "M00081", True),
    ("Botrytis cinerea", "species", "FUNGuild", "PATHOGEN_BOTRYTIS", "Necrotrophic plant pathogen (grey mold in grape & fruit)", "plant_pathogen", "M00549", True),
    ("Fusarium oxysporum", "species", "FUNGuild", "PATHOGEN_WILT", "Soilborne vascular wilt plant pathogen", "plant_pathogen", "M00549", True),
    ("Alternaria alternata", "species", "FUNGuild", "PATHOGEN_POSTHARV", "Foliar & postharvest spoilage plant pathogen", "plant_pathogen", "M00549", False),
    # Genus-level fallback rules (demonstrating hierarchical inheritance)
    ("Pseudomonas", "genus", "FAPROTAX", "PGPB_GENUS_FALLBACK", "General rhizosphere versatility / potential PGPB", "soil_pgpb", "M00222", True),
    ("Bacillus", "genus", "FAPROTAX", "SPORE_SOIL_FALLBACK", "Spore-forming soil heterotroph / biocontrol candidate", "soil_biocontrol", "M00120", True),
    ("Saccharomyces", "genus", "FUNGuild", "FERM_YEAST_FALLBACK", "Fermentative saccharomycete yeast", "wine_fermentation", "M00001", True),
]


def fetch_sequence_and_taxonomy(species: str, marker: str) -> dict:
    if marker == "16S":
        queries = [
            f'"{species}"[Organism] AND 16S ribosomal RNA[Title] AND refseq[filter]',
            f'"{species}"[Organism] AND 16S ribosomal RNA[Title] AND 1200:1600[SLEN]',
        ]
    else:
        queries = [
            f'"{species}"[Organism] AND internal transcribed spacer[Title] AND refseq[filter]',
            f'"{species}"[Organism] AND internal transcribed spacer[Title] AND 350:900[SLEN]',
        ]

    uid = None
    for q in queries:
        r = requests.get(ESEARCH, params={"db": "nuccore", "term": q, "retmax": 1, "retmode": "json"}, headers=HEADERS, timeout=20)
        r.raise_for_status()
        ids = r.json().get("esearchresult", {}).get("idlist", [])
        time.sleep(0.38)
        if ids:
            uid = ids[0]
            break

    if not uid:
        raise RuntimeError(f"No NCBI {marker} record found for {species}")

    # Fetch summary for accession & taxid
    rs = requests.get(ESUMMARY, params={"db": "nuccore", "id": uid, "retmode": "json"}, headers=HEADERS, timeout=20)
    rs.raise_for_status()
    doc = rs.json()["result"][uid]
    accession = doc["accessionversion"]
    taxid = int(doc["taxid"])
    title = doc["title"]
    time.sleep(0.38)

    # Fetch FASTA sequence
    rf = requests.get(EFETCH, params={"db": "nuccore", "id": uid, "rettype": "fasta", "retmode": "text"}, headers=HEADERS, timeout=20)
    rf.raise_for_status()
    lines = [ln.strip() for ln in rf.text.splitlines() if ln.strip()]
    seq = "".join(ln for ln in lines if not ln.startswith(">")).upper()
    time.sleep(0.38)

    # Fetch taxonomy lineage XML
    rt = requests.get(EFETCH, params={"db": "taxonomy", "id": str(taxid), "retmode": "xml"}, headers=HEADERS, timeout=20)
    rt.raise_for_status()
    root = ET.fromstring(rt.text)
    taxon_el = root.find("Taxon")
    ranks: dict[str, str] = {}
    if taxon_el is not None:
        sci_name = taxon_el.findtext("ScientificName") or species
        ranks["species"] = sci_name
        for lin in taxon_el.findall("./LineageEx/Taxon"):
            rk = (lin.findtext("Rank") or "").lower()
            nm = lin.findtext("ScientificName") or ""
            if rk in {"superkingdom", "domain", "kingdom", "phylum", "class", "order", "family", "genus"}:
                ranks[rk] = nm
    time.sleep(0.38)

    kingdom = ranks.get("kingdom") if marker == "ITS" else (ranks.get("domain") or ranks.get("superkingdom") or "Bacteria")
    if marker == "ITS" and not kingdom:
        kingdom = "Fungi"

    return {
        "species_query": species,
        "marker": marker,
        "accession": accession,
        "ncbi_taxid": taxid,
        "title": title,
        "sequence": seq,
        "length": len(seq),
        "lineage": {
            "kingdom": kingdom,
            "phylum": ranks.get("phylum", "Unclassified"),
            "class": ranks.get("class", "Unclassified"),
            "order": ranks.get("order", "Unclassified"),
            "family": ranks.get("family", "Unclassified"),
            "genus": ranks.get("genus", species.split()[0]),
            "species": species,
        },
    }


def write_raw_releases(records: list[dict], repo_root: Path) -> None:
    ref_dir = repo_root / "data" / "reference"
    v1_dir = repo_root / "data" / "raw" / "v1_legacy"
    v2_dir = repo_root / "data" / "raw" / "v2_update"

    # 1. Synonym rules table (legacy -> modern)
    syn_lines = ["legacy_species\tmodern_species\tmodern_genus\tncbi_taxid\tmarker\treference_note"]
    for rec in records:
        if rec["legacy_species"]:
            syn_lines.append(
                f"{rec['legacy_species']}\t{rec['species_query']}\t{rec['lineage']['genus']}\t"
                f"{rec['ncbi_taxid']}\t{rec['marker']}\tNomenclature update (NCBI Taxonomy / modern reclassification)"
            )
    (ref_dir / "synonym_rules.tsv").write_text("\n".join(syn_lines) + "\n", encoding="utf-8")

    def build_version(version_tag: str, out_dir: Path, include_only_v1: bool) -> None:
        fasta_entries: list[str] = []
        tax_rows = ["record_id\tmarker\tncbi_taxid\traw_taxonomy\tsource_db"]

        selected = [r for r in records if (r["in_v1"] if include_only_v1 else True)]
        for rec in selected:
            lin = dict(rec["lineage"])
            use_legacy = rec["legacy_species"] is not None and (include_only_v1 or rec["species_query"] in {
                "Lactiplantibacillus plantarum", "Starmerella bacillaris", "Priestia megaterium"
            })
            # In v2, keep 3 legacy-named incoming records deliberately so the curator's synonym resolver catches them live!
            if use_legacy:
                legacy_sp = rec["legacy_species"]
                lin["species"] = legacy_sp
                lin["genus"] = legacy_sp.split()[0]

            prefix_k = "k__" if rec["marker"] == "ITS" else ("d__" if not include_only_v1 else "k__")
            # Deliberately mix messy delimiters/whitespace in raw inputs to test normalizer
            tax_str = (
                f"{prefix_k}{lin['kingdom']}; p__{lin['phylum']}; c__{lin['class']}; "
                f"o__{lin['order']}; f__{lin['family']}; g__{lin['genus']}; s__{lin['species'].replace(' ', '_')}"
            )
            rid = f"{rec['accession']}|{rec['marker']}"
            fasta_entries.append(f">{rid} {rec['title']}\n{rec['sequence']}")
            source_db = "UNITE_raw" if rec["marker"] == "ITS" else "SILVA_raw"
            tax_rows.append(f"{rid}\t{rec['marker']}\t{rec['ncbi_taxid']}\t{tax_str}\t{source_db}")

        # Inject realistic, documented raw DB QA anomalies so the QA engine proves its value
        first_16s = next(r for r in selected if r["marker"] == "16S")
        first_its = next(r for r in selected if r["marker"] == "ITS")

        # Defect 1: Exact duplicate sequence under a redundant accession ID
        fasta_entries.append(f">DUP_0001|16S Redundant duplicate entry\n{first_16s['sequence']}")
        tax_rows.append(f"DUP_0001|16S\t16S\t{first_16s['ncbi_taxid']}\td__Bacteria;p__Bacillota;c__Bacilli;o__Lactobacillales;f__Lactobacillaceae;g__Oenococcus;s__Oenococcus_oeni\tSILVA_raw")

        # Defect 2: High ambiguous N content (> 5%)
        noisy_seq = ("N" * 45) + first_its["sequence"][45:]
        fasta_entries.append(f">LOWQ_N_0002|ITS Low quality high-N amplicon\n{noisy_seq}")
        tax_rows.append(f"LOWQ_N_0002|ITS\tITS\t4932\tk__Fungi;p__Ascomycota;c__Saccharomycetes;o__Saccharomycetales;f__Saccharomycetaceae;g__Saccharomyces;s__Saccharomyces_cerevisiae\tUNITE_raw")

        # Defect 3: Truncated fragment (< 200 bp)
        short_seq = first_16s["sequence"][:115]
        fasta_entries.append(f">SHORT_0003|16S Truncated primer fragment\n{short_seq}")
        tax_rows.append(f"SHORT_0003|16S\t16S\t1280\td__Bacteria;p__Bacillota;c__Bacilli;o__Lactobacillales;f__Incertae_Sedis;g__unclassified;s__unclassified\tSILVA_raw")

        if include_only_v1:
            # Defect 4 (v1 only): Second duplicate + hierarchy conflict on a corrupted legacy entry
            fasta_entries.append(f">DUP_0004|ITS Redundant fungal duplicate\n{first_its['sequence']}")
            tax_rows.append(f"DUP_0004|ITS\tITS\t{first_its['ncbi_taxid']}\tk__Fungi;p__Ascomycota;c__Saccharomycetes;o__Saccharomycetales;f__Saccharomycetaceae;g__Saccharomyces;s__Saccharomyces_cerevisiae\tUNITE_raw")

            corrupted_seq = first_16s["sequence"][:300] + "XXX" + first_16s["sequence"][303:]
            fasta_entries.append(f">BADCHAR_0005|16S Corrupted non-IUPAC bases\n{corrupted_seq}")
            tax_rows.append(f"BADCHAR_0005|16S\t16S\t1314\td__Bacteria;p__Bacillota;c__Bacilli;o__Lactobacillales;f__WrongFamily;g__Oenococcus;s__Oenococcus_oeni\tSILVA_raw")

        (out_dir / f"amplicon_ref_{version_tag}.fasta").write_text("\n".join(fasta_entries) + "\n", encoding="utf-8")
        (out_dir / f"taxonomy_{version_tag}.tsv").write_text("\n".join(tax_rows) + "\n", encoding="utf-8")

        # Functional annotations file (v1 sparse vs v2 expanded)
        func_rows = ["taxon_name\tmatch_rank\tsource_db\ttrait_code\ttrait_name\tcategory\tkegg_module"]
        for t in FUNCTIONAL_TRAITS:
            if include_only_v1 and not t[7]:
                continue
            # In v1, simulate legacy species names in functional table too where applicable
            t_name = t[0]
            if include_only_v1:
                legacy_map = {r["species_query"]: r["legacy_species"] for r in records if r["legacy_species"]}
                if t_name in legacy_map:
                    t_name = legacy_map[t_name]
            func_rows.append("\t".join([t_name, t[1], t[2], t[3], t[4], t[5], t[6]]))
        (out_dir / f"functional_annotations_{version_tag}.tsv").write_text("\n".join(func_rows) + "\n", encoding="utf-8")

    build_version("v1", v1_dir, include_only_v1=True)
    build_version("v2", v2_dir, include_only_v1=False)


def main() -> None:
    repo_root = Path(__file__).resolve().parents[1]
    cache_path = repo_root / "data" / "reference" / "ncbi_fetched_panel.json"

    records: list[dict] = []
    for sp, legacy, marker, dom, in_v1 in PANEL:
        print(f"Fetching {marker} | {sp} ...", flush=True)
        rec = fetch_sequence_and_taxonomy(sp, marker)
        rec["legacy_species"] = legacy
        rec["domain_group"] = dom
        rec["in_v1"] = in_v1
        records.append(rec)
        print(f"  -> {rec['accession']} | taxid={rec['ncbi_taxid']} | len={rec['length']} bp", flush=True)

    cache_path.write_text(json.dumps(records, indent=2), encoding="utf-8")
    write_raw_releases(records, repo_root)
    print(f"\nDone! Fetched {len(records)} real NCBI reference records and generated raw v1/v2 datasets.")


if __name__ == "__main__":
    main()
