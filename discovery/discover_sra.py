"""SRA/BioProject lookup via NCBI e-utilities for a GEO accession's BioProject."""
import json, re
from utils import fetch

def bioproject_for_geo(gse_fields):
    rels = gse_fields.get("Series_relation", [])
    for r in rels:
        m = re.search(r"(PRJNA\d+)", r)
        if m: return m.group(1)
    return None

def sra_runs_for_bioproject(prjna, retmax=20):
    txt = fetch("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi",
                params={"db": "sra", "term": f"{prjna}[BioProject]", "retmax": retmax, "retmode": "json"},
                cache_key=f"sra_{prjna}")
    return json.loads(txt)["esearchresult"]["idlist"]
