"""Literature novelty search via Europe PMC / PubMed e-utilities (real APIs, cached)."""
import json
from utils import fetch, setup_logger
log = setup_logger("literature")

def europepmc_search(query, page_size=10):
    txt = fetch("https://www.ebi.ac.uk/europepmc/webservices/rest/search",
                params={"query": query, "format": "json", "pageSize": page_size, "resultType": "core"},
                cache_key="epmc_" + __import__("hashlib").sha256(query.encode()).hexdigest()[:20])
    d = json.loads(txt)
    hits = []
    for r in d.get("resultList", {}).get("result", []):
        hits.append({"title": r.get("title"), "pmid": r.get("pmid"), "pmcid": r.get("pmcid"),
                     "doi": r.get("doi"), "year": r.get("pubYear"),
                     "abstract": (r.get("abstractText") or "")[:500]})
    return {"query": query, "hit_count": d.get("hitCount"), "hits": hits}

def pubmed_esummary(pmid):
    txt = fetch("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi",
                params={"db": "pubmed", "id": str(pmid), "retmode": "json"},
                cache_key=f"pm_{pmid}")
    return json.loads(txt)["result"][str(pmid)]
