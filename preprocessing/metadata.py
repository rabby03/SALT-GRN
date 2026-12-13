"""Sample/genotype metadata: parsing of GEO titles + curated, provenance-tagged genotype table.

Phenotype discipline: only Pokkali (classic salt-tolerance donor used as the tolerant
extreme in the Hossain et al. 2016 design) and Nipponbare (sensitive reference) are
labelled, and always with explicit provenance. All other genotypes are 'unknown'
unless a primary source retrieved by this pipeline states otherwise. Bangladeshi
variety names/origins are NEVER used to infer tolerance.
"""
import re
import pandas as pd

# Pattern from GSE79043 sample titles e.g. "Pokkali-0mM_rep1", "BRRI dhan29-120mM_rep2"
TITLE_RE = re.compile(r"^(?P<genotype>.+?)-(?P<conc>\d+)mM_rep(?P<rep>\d+)$")

def parse_sample_title(title):
    m = TITLE_RE.match(str(title).strip())
    if not m:
        return {"genotype": str(title), "salt_conc_mM": None, "replicate": None}
    return {"genotype": m.group("genotype"), "salt_conc_mM": int(m.group("conc")),
            "replicate": int(m.group("rep"))}

def build_sample_metadata(geo_df):
    df = geo_df.copy()
    parsed = df["title"].map(parse_sample_title)
    df["genotype"] = [p["genotype"] for p in parsed]
    df["salt_conc_mM"] = [p["salt_conc_mM"] for p in parsed]
    df["replicate"] = [p["replicate"] for p in parsed]
    df["treatment"] = df["salt_conc_mM"].map(lambda x: "salt" if (x or 0) > 0 else "control")
    df["tissue_std"] = df["tissue"].fillna("whole seedling")
    return df

# Curated genotype provenance for GSE79043 (Hossain et al. 2016, PMID 27200040).
# tolerance_classification deliberately 'unknown' where this pipeline has not
# retrieved primary phenotyping evidence.
GENOTYPE_CURATION = {
    "Pokkali": dict(species="Oryza sativa", subspecies="indica", origin="India (Kerala landrace)",
                    tolerance_classification="tolerant_extreme", tolerance_provenance="Classic salt-tolerance donor; tolerant extreme in Hossain et al. 2016 design (GEO GSE79043 summary: tolerant vs susceptible genotypes compared).",
                    is_bangladeshi=False),
    "Nipponbare": dict(species="Oryza sativa", subspecies="japonica", origin="Japan (reference cultivar)",
                       tolerance_classification="sensitive_reference", tolerance_provenance="Standard sensitive/reference japonica cultivar in Hossain et al. 2016 design.",
                       is_bangladeshi=False),
    "BRRI dhan29": dict(species="Oryza sativa", subspecies="indica", origin="Bangladesh (BRRI)",
                        tolerance_classification="unknown", tolerance_provenance="Bangladeshi variety present in GSE79043; no phenotype asserted by this pipeline (measured as one of 8 genotypes with continuous morpho-physiological traits in Hossain et al. 2016).",
                        is_bangladeshi=True),
    "PSBRc50": dict(species="Oryza sativa", subspecies="indica", origin="Philippines (IRRI)",
                   tolerance_classification="unknown", tolerance_provenance="Not asserted by this pipeline.", is_bangladeshi=False),
    "IR58": dict(species="Oryza sativa", subspecies="indica", origin="Philippines (IRRI)",
                tolerance_classification="unknown", tolerance_provenance="Not asserted by this pipeline.", is_bangladeshi=False),
    "Banikat": dict(species="Oryza sativa", subspecies="japonica", origin="per GSE79043 (japonica group)",
                    tolerance_classification="unknown", tolerance_provenance="Not asserted by this pipeline.", is_bangladeshi=False),
    "O. latifolia": dict(species="Oryza latifolia", subspecies="wild", origin="wild accession in GSE79043",
                         tolerance_classification="unknown", tolerance_provenance="Wild relative; not asserted by this pipeline.", is_bangladeshi=False),
    "O. Rufipogon": dict(species="Oryza rufipogon", subspecies="wild", origin="wild accession in GSE79043",
                         tolerance_classification="unknown", tolerance_provenance="Wild relative; not asserted by this pipeline.", is_bangladeshi=False),
}

BD_VARIETIES_TO_VERIFY = ["BRRI dhan29", "BRRI dhan47", "BRRI dhan67", "BRRI dhan97",
                          "BRRI dhan99", "Kutepatnai", "Charobalam"]

def build_genotype_metadata(sample_df, dataset="GSE79043", pmid="27200040"):
    rows = []
    for geno, sub in sample_df.groupby("genotype"):
        cur = GENOTYPE_CURATION.get(geno, {})
        rows.append({
            "genotype": geno,
            "species": cur.get("species", "Oryza sativa"),
            "subspecies_group": cur.get("subspecies", ""),
            "origin": cur.get("origin", ""),
            "country_origin": "Bangladesh" if cur.get("is_bangladeshi") else "",
            "is_bangladeshi_variety": bool(cur.get("is_bangladeshi", False)),
            "salt_tolerance_classification": cur.get("tolerance_classification", "unknown"),
            "tolerance_provenance": cur.get("tolerance_provenance", "unknown"),
            "supporting_publication_pmid": pmid,
            "dataset_accession": dataset,
            "salt_concentration_mM": sorted(set(sub["salt_conc_mM"].dropna().astype(int))),
            "exposure_duration": "48 h (stress imposed 13-14 d, sampled 16 d) per GEO protocol",
            "developmental_stage": "16-day-old whole seedling",
            "tissue": "whole seedling (root+shoot)",
            "n_samples": len(sub),
        })
    return pd.DataFrame(rows)

def bangladeshi_variety_table():
    """Varieties named in the brief: phenotype stays unknown unless verified elsewhere."""
    return pd.DataFrame([{
        "variety": v, "country_origin": "Bangladesh (per brief; verify)",
        "salt_tolerance_classification": "unknown",
        "phenotype_provenance": "NOT asserted in this pipeline run; literature search results recorded separately in novelty/validation outputs.",
        "in_GSE79043": v == "BRRI dhan29",
    } for v in BD_VARIETIES_TO_VERIFY])
