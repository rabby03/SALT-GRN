"""STRING (Oryza sativa) integration: ID resolution + interaction partners with channels.

STRING API resolves MSU locus ids (Os01g...) for many genes and LOC_Os... for others;
both forms are tried. Species 4530 is served by STRING as 39947 (O. sativa Japonica) -
recorded explicitly. Scores preserved (0-1); channels: nscore(neighborhood), fscore(fusion),
pscore(cooccurrence/phylogenetic), ascore(coexpression), escore(experimental), dscore(database),
tscore(textmining). 'experimental' channel >= 0.7 is the only channel treated as
experimentally supported direct evidence; overall score alone = functional association.
"""
import hashlib, json
import pandas as pd
from utils import fetch, now_iso, setup_logger, Progress
log = setup_logger("string")

BASE = "https://string-db.org/api/json"

def resolve_ids(gene_ids, species=39947):
    """Batch-resolve via get_string_ids in chunks. Returns dict gene->row."""
    out = {}
    ids = list(gene_ids)
    for i in range(0, len(ids), 100):
        chunk = ids[i:i+100]
        txt = fetch(f"{BASE}/get_string_ids", params={"identifiers": "\r".join(chunk), "species": species, "limit": 1},
                    cache_key=f"string_resolve_{i}_{hashlib.sha256(chr(44).join(chunk).encode()).hexdigest()[:12]}")
        for r in json.loads(txt):
            out[r["queryItem"]] = r
    return out

def interaction_partners(identifier, species=39947, required_score=0.4, limit=10):
    txt = fetch(f"{BASE}/interaction_partners",
                params={"identifiers": identifier, "species": species,
                        "required_score": required_score, "limit": limit},
                cache_key=f"string_partners_{identifier}_{required_score}_{limit}")
    return json.loads(txt)

def get_string_network(seed_genes, score_threshold=0.7, max_partners=10, species=39947):
    """Returns (interactions_df, resolved_df, errors). Partners fetched per seed,
    filtered to score>=threshold (STRING-side filtering at 0.4 floor then re-filtered)."""
    errors = []
    resolved = resolve_ids(seed_genes, species)
    rows = []; seen = set()
    bar = Progress(len(seed_genes), f"STRING partners (score>={score_threshold}, max {max_partners}/seed)")
    for gene in seed_genes:
        ident = None
        for cand in [gene, "LOC_" + gene]:
            if cand in resolved:
                ident = cand; break
        if ident is None:
            bar.update(1, msg=f"{gene}: UNRESOLVED in STRING (retained as unmapped)")
            continue
        try:
            partners = interaction_partners(ident, species, required_score=0.4, limit=max_partners)
        except Exception as e:
            errors.append({"gene": gene, "error": str(e)}); continue
        for p in partners:
            if p.get("score", 0) < score_threshold:
                continue
            key = tuple(sorted([p["stringId_A"], p["stringId_B"]]))
            if key in seen: continue
            seen.add(key)
            rows.append({
                "string_id_a": p["stringId_A"], "string_id_b": p["stringId_B"],
                "preferred_name_a": p.get("preferredName_A", ""), "preferred_name_b": p.get("preferredName_B", ""),
                "score": p.get("score"), "neighborhood": p.get("nscore"), "fusion": p.get("fscore"),
                "cooccurrence": p.get("pscore"), "coexpression": p.get("ascore"),
                "experimental": p.get("escore"), "database": p.get("dscore"), "textmining": p.get("tscore"),
                "seed_gene": gene, "evidence_source": "STRING v12 API",
                "evidence_category": "experimental_direct" if (p.get("escore") or 0) >= 0.7 else "functional_association",
                "retrieval_timestamp": now_iso(),
            })
        bar.update(1, msg=f"{gene}: interactions so far={len(rows)}")
    bar.close(f"{len(rows)} unique interactions >= {score_threshold}")
    inter = pd.DataFrame(rows)
    res_df = pd.DataFrame([{"gene_id": g, "string_id": (resolved.get(g) or resolved.get("LOC_" + g, {})).get("stringId", ""),
                            "preferred_name": (resolved.get(g) or resolved.get("LOC_" + g, {})).get("preferredName", ""),
                            "annotation": (resolved.get(g) or resolved.get("LOC_" + g, {})).get("annotation", "")}
                           for g in seed_genes])
    return inter, res_df, errors
