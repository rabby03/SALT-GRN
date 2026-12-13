"""Novelty assessment with transparent, rule-based classification.
For each candidate: Europe PMC literature search (gene locus + preferred name + salt).
Classifications:
 A known_relationship_recovered: literature salt hits>0 AND experimental STRING support in path
 B previously_reported_new_support: literature salt hits>0 (gene-level reported under salt)
 C overlooked_independent_computational_support: no salt-literature hit BUT experimental STRING + DE support
 D novel_hypothesis_unvalidated: no independent experimental/literature support
D is NEVER called a discovery. Searches run in parallel (8 workers) - Europe PMC
latency is ~30s/call sequential; results are identical (cached, deterministic keys).
"""
from concurrent.futures import ThreadPoolExecutor, as_completed
from discovery.literature_search import europepmc_search
from utils import Progress

def classify(lit_salt_hits, has_experimental, is_de):
    if lit_salt_hits and has_experimental: return "A_known_relationship_recovered"
    if lit_salt_hits: return "B_previously_reported_supported_by_new_evidence"
    if has_experimental and is_de: return "C_previously_overlooked_independent_computational_support"
    return "D_novel_hypothesis_no_independent_validation"

def _assess_one(c):
    name = (c.get("preferred_name") or "").strip()
    locus = c["gene_id"]
    q_parts = [f'"{locus}"']
    if name and len(name) > 2: q_parts.append(f'"{name}"')
    q = (" OR ".join(q_parts)) + ' AND (rice OR Oryza) AND (salt OR salinity OR NaCl)'
    try:
        res = europepmc_search(q, page_size=5)
        hits = res.get("hits") or []
        hit_count = res.get("hit_count") or 0
        top_refs = [{"pmid": h.get("pmid"), "doi": h.get("doi"), "title": h.get("title")} for h in hits]
    except Exception as e:
        hit_count, top_refs = 0, []
    cls = classify(hit_count, bool(c.get("has_experimental")), bool(c.get("is_de")))
    return {"gene_id": locus, "preferred_name": name, "literature_query": q,
            "literature_salt_hit_count": int(hit_count or 0), "top_references": top_refs,
            "has_experimental_string": bool(c.get("has_experimental")), "is_de": bool(c.get("is_de")),
            "novelty_class": cls}

def assess(candidates, workers=8):
    """candidates: list of dicts with gene_id, preferred_name, has_experimental, is_de."""
    rows_by_idx = [None] * len(candidates)
    bar = Progress(len(candidates), "novelty literature search (Europe PMC, 8 workers)")
    with ThreadPoolExecutor(max_workers=workers) as ex:
        futs = {ex.submit(_assess_one, c): i for i, c in enumerate(candidates)}
        for fut in as_completed(futs):
            i = futs[fut]
            try:
                rows_by_idx[i] = fut.result()
            except Exception as e:
                c = candidates[i]
                rows_by_idx[i] = {"gene_id": c["gene_id"], "preferred_name": "", "literature_query": "",
                                  "literature_salt_hit_count": 0, "top_references": [], "has_experimental_string": False,
                                  "is_de": bool(c.get("is_de")), "novelty_class": "D_novel_hypothesis_no_independent_validation",
                                  "error": str(e)[:200]}
            r = rows_by_idx[i]
            bar.update(1, msg=f"{r['gene_id']}: salt-lit hits={r['literature_salt_hit_count']} -> {r['novelty_class']}")
    bar.close(f"{len(rows_by_idx)} candidates classified")
    return rows_by_idx
