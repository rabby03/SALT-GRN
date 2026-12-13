"""NCBI Gene cross-reference lookup by symbol (batched via eutils; cached).
Used as an independent identifier cross-check alongside STRING resolution."""
import json
from utils import fetch

def lookup_gene_symbols(symbols, taxid=39947):
    out = {}
    syms = list(symbols)
    for i in range(0, len(syms), 40):
        chunk = syms[i:i+40]
        term = " OR ".join(f"{s}[Gene Name]" for s in chunk) + f" AND txid{taxid}[Organism]"
        txt = fetch("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi",
                    params={"db": "gene", "term": term, "retmode": "json", "retmax": 500},
                    cache_key=f"mygene_{i}_{abs(hash(tuple(chunk)))%10**9}")
        ids = json.loads(txt)["esearchresult"]["idlist"]
        if not ids: continue
        summ = fetch("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi",
                     params={"db": "gene", "id": ",".join(ids), "retmode": "json"},
                     cache_key=f"mygene_summ_{i}_{abs(hash(tuple(ids)))%10**9}")
        d = json.loads(summ)["result"]
        for gid in ids:
            r = d.get(gid, {})
            if r.get("name") in chunk:
                out[r["name"]] = {"gene_id": gid, "description": r.get("description", ""),
                                  "chromosome": r.get("chromosome", "")}
    return out
