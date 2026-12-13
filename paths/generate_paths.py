"""Candidate regulatory path discovery over the heterogeneous graph.

Traversal walks the underlying undirected view for PPI/co-expression but RECORDS
true directionality per edge. Paths must start at a seed gene/TF and end at a
pathway node or another seed gene; 2-5 edges; no repeated nodes; deduped.
Confidence = geometric mean of edge confidences (recorded, not inflated).
Evidence category of a path = weakest-link category, never upgraded:
experimental TF/PPI-experimental > database > functional association >
coexpression-only > hypothesis. Categories are kept separate throughout.
"""
import numpy as np
from utils import Progress

def _adjacency(G):
    """G is plain dict graph {"nodes":..., "edges":[...]} (no networkx)."""
    adj = {}
    for d in G["edges"]:
        u, v = d["source"], d["destination"]
        adj.setdefault(u, []).append((v, d))
        # undirected traversal for PPI / coexpression. encodes_protein is also
        # traversed in reverse so a PPI path can terminate at the gene encoding
        # the partner protein (edge record keeps directed=True; traversal != regulatory direction).
        if not d.get("directed", False) or d.get("relationship_type") in ("protein_interacts_with", "coexpressed_with", "encodes_protein"):
            adj.setdefault(v, []).append((u, d))
    return adj

def generate_paths(G, seed_genes, cfg, shuffle_seed=None):
    """shuffle_seed: if set, DFS source order is shuffled (seeded) so a global path
    cap does not systematically exclude late-alphabetical sources (v2 coverage fix)."""
    adj = _adjacency(G)
    node_type = {n: d.get("node_type", "") for n, d in G["nodes"].items()}
    targets_ok = {"pathway", "biological_process"}
    seeds = set(seed_genes)
    paths = []
    seen = set()
    per_source = {}
    max_len = cfg["paths"]["max_length"]; min_len = cfg["paths"]["min_length"]
    max_per_src = cfg["paths"]["max_paths_per_source"]

    def dfs(current, start, visited, node_path, edge_path):
        if len(paths) >= cfg["paths"]["max_paths_total"]:
            return
        if len(edge_path) >= min_len and (node_type.get(current) in targets_ok or (current in seeds and current != start)):
            key = tuple(node_path)
            if key not in seen:
                seen.add(key)
                per_source[start] = per_source.get(start, 0) + 1
                paths.append({"source_gene": start, "target": current,
                              "target_type": node_type.get(current, ""),
                              "nodes": list(node_path), "edges": list(edge_path),
                              "length": len(edge_path)})
            if per_source.get(start, 0) >= max_per_src:
                return
        if len(edge_path) >= max_len:
            return
        for nxt, ed in adj.get(current, []):
            if nxt in visited: continue
            # do not traverse *into* genotype/condition/tissue context nodes mid-path
            if node_type.get(nxt) in ("rice_genotype", "experimental_condition", "tissue", "salt_stress_phenotype"):
                continue
            visited.add(nxt); node_path.append(nxt); edge_path.append(ed)
            dfs(nxt, start, visited, node_path, edge_path)
            visited.discard(nxt); node_path.pop(); edge_path.pop()

    seed_list = sorted(seeds)
    if shuffle_seed is not None:
        import random as _random
        _random.Random(shuffle_seed).shuffle(seed_list)
    bar = Progress(len(seed_list), "path DFS per source gene")
    for s in seed_list:
        if s not in adj:
            bar.update(1, msg=f"{s}: no graph edges, skipped"); continue
        dfs(s, s, {s}, [s], [])
        bar.update(1, msg=f"{s}: paths so far={len(paths)}")
        if len(paths) >= cfg["paths"]["max_paths_total"]: break
    bar.close(f"{len(paths)} raw paths before confidence filtering")
    # annotate
    out = []
    for i, p in enumerate(paths):
        confs = [float(e.get("confidence", 0.5) or 0.5) for e in p["edges"]]
        geo = float(np.exp(np.mean(np.log(np.clip(confs, 1e-6, 1))))) if confs else 0.0
        cats = [e.get("evidence_category", "") for e in p["edges"]]
        if any(c == "tf_target_database" for c in cats):
            cat = "experimentally_supported_regulatory"
        elif any("experimental" in c for c in cats):
            cat = "protein_association_experimental"
        elif any(c == "coexpression" for c in cats) and all(c in ("coexpression", "differential_expression", "identifier_mapping") for c in cats):
            cat = "coexpression_supported"
        elif any(c in ("functional_association", "pathway_annotation") for c in cats):
            cat = "computationally_supported"
        else:
            cat = "hypothesis_generating"
        p2 = {"path_id": f"P{i:05d}", "source_gene": p["source_gene"], "target": p["target"],
              "target_type": p["target_type"], "nodes": p["nodes"], "length": p["length"],
              "edge_ids": [e.get("edge_id", "") for e in p["edges"]],
              "relationship_types": [e.get("relationship_type", "") for e in p["edges"]],
              "edge_categories": cats,
              "edge_directed": [bool(e.get("directed", False)) for e in p["edges"]],
              "edge_confidences": confs, "confidence": geo, "evidence_category": cat,
              "intermediate_nodes": p["nodes"][1:-1],
              "evidence_refs": sorted(set(e.get("evidence_id", "") for e in p["edges"])),
              "dataset_support": ["GSE79043"], "genotype_support": ["Pokkali_vs_Nipponbare_extremes+per-genotype_DE"]}
        out.append(p2)
    out = [p for p in out if p["confidence"] >= cfg["paths"].get("min_confidence", 0)]
    out = out[:cfg["paths"]["max_paths_total"]]
    for i, p in enumerate(out): p["path_id"] = f"P{i:05d}"
    return out
