"""Discover/verify GEO datasets via the canonical FTP family SOFT file.

Primary source: https://ftp.ncbi.nlm.nih.gov/geo/series/GSE79nnn/GSE79043/soft/GSE79043_family.soft.gz
(contains the series record and every sample record). The acc.cgi text view is
kept as a fallback but is currently captcha-blocked for some clients - failures
there are reported, not silently cached as data.
"""
import gzip, re
import pandas as pd
from utils import fetch, setup_logger
log = setup_logger("discover_geo")

def _soft_url(accession):
    digits = accession[3:]
    head = digits[:-3] if len(digits) > 3 else digits
    return f"https://ftp.ncbi.nlm.nih.gov/geo/series/{accession[:3]}{head}nnn/{accession}/soft/{accession}_family.soft.gz"

def _parse_blocks(text):
    """Yield (kind, fields dict of lists) for ^SERIES / ^SAMPLE blocks."""
    blocks, cur_kind, cur = [], None, None
    for line in text.splitlines():
        if line.startswith("^SERIES") or line.startswith("^SAMPLE") or line.startswith("^PLATFORM"):
            if cur is not None: blocks.append((cur_kind, cur))
            cur_kind, cur = line[1:].split("=")[0].strip(), {}
            continue
        if cur is not None and line.startswith("!") and "=" in line:
            k, v = line[1:].split("=", 1)
            cur.setdefault(k.strip(), []).append(v.strip())
        if line.startswith("!sample_table_begin"):
            cur = cur or {}
    if cur is not None: blocks.append((cur_kind, cur))
    return blocks

def _load_soft(accession):
    raw = fetch(_soft_url(accession), binary=True, cache_key=f"geo_soft_{accession}", timeout=120)
    text = gzip.decompress(raw).decode("utf-8", errors="replace")
    return _parse_blocks(text)

def get_series(accession="GSE79043"):
    blocks = _load_soft(accession)
    series_fields = {}
    sample_ids = []
    for kind, fields in blocks:
        if kind == "SERIES":
            series_fields = fields
        elif kind == "SAMPLE":
            accs = fields.get("Sample_geo_accession", [])
            if accs: sample_ids.append(accs[0])
    log.info("%s (FTP SOFT): %d samples", accession, len(sample_ids))
    return {"fields": series_fields, "sample_ids": sample_ids}

def get_sample_metadata(sample_ids=None, accession="GSE79043", max_samples=None):
    blocks = _load_soft(accession)
    rows = []
    for kind, f in blocks:
        if kind != "SAMPLE": continue
        gsm = (f.get("Sample_geo_accession") or [""])[0]
        if sample_ids is not None and gsm not in sample_ids: continue
        chars = {}
        for c in f.get("Sample_characteristics_ch1", []):
            if ":" in c:
                k, v = c.split(":", 1); chars[k.strip()] = v.strip()
        rows.append({
            "geo_accession": gsm, "dataset_accession": accession,
            "title": (f.get("Sample_title") or [""])[0],
            "organism": (f.get("Sample_organism_ch1") or [""])[0],
            "tissue": chars.get("tissue", ""), "age": chars.get("age", ""),
            "stress_level": chars.get("stress level", ""), "stress_duration": chars.get("stress duration", ""),
            "germplasm": chars.get("organism (germplasm accession)", ""),
            "source_name": (f.get("Sample_source_name_ch1") or [""])[0],
            "platform_id": (f.get("Sample_platform_id") or [""])[0],
            "supplementary_file": (f.get("Sample_supplementary_file") or [""])[0],
        })
        if max_samples and len(rows) >= max_samples: break
    return pd.DataFrame(rows)

def search_geo(term, retmax=20):
    """E-utilities esearch on GEO DataSets. Returns list of GSE accessions."""
    import json
    q = fetch("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi",
              params={"db": "gds", "term": term, "retmax": retmax, "retmode": "json"},
              cache_key="geo_search_" + re.sub(r"\W+", "_", term)[:60])
    ids = json.loads(q)["esearchresult"]["idlist"]
    if not ids: return []
    summ = fetch("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi",
                 params={"db": "gds", "id": ",".join(ids), "retmode": "json"},
                 cache_key="geo_summ_" + re.sub(r"\W+", "_", term)[:60])
    d = json.loads(summ)["result"]; out = []
    for i in ids:
        r = d.get(i, {})
        if str(r.get("gdstype", "")).startswith("GSE"):
            out.append({"accession": r.get("accession"), "title": r.get("title"),
                        "n_samples": r.get("n_samples"), "gpl": r.get("gpl"), "taxon": r.get("taxon")})
    return out
