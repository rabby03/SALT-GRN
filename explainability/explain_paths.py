"""Path-level explanations grounded in actual graph evidence.
Primary method: edge/node ablation on the trained GNN (score drop when the
edge's relationship contribution is removed via feature ablation proxy:
zero the path features derived from that edge class + attention inspection).
Attention is reported as supplementary only. No invented genes/citations:
every statement traces to nodes/edges/evidence ids in the graph."""
import numpy as np

def ablate_path_features(paths, X, model_scores, scorer, feature_names):
    """scorer(X_matrix)->scores for arbitrary feature matrix. For each top path,
    ablate each edge-position by zeroing STRING/coexpr features is ill-defined per-edge;
    instead ablate intermediate NODE contribution = set path's node-embedding path to
    pooled mean is model-internal. Here we do feature-group ablation per path
    (transcriptomics/string/topology/evidence) via scorer re-evaluation."""
    from paths.path_features import FEATURE_GROUPS
    idx = {f: i for i, f in enumerate(feature_names)}
    out = []
    top = np.argsort(-model_scores)[:20]
    for i in top:
        base = float(model_scores[i])
        drops = {}
        for group, feats in FEATURE_GROUPS.items():
            X2 = X.copy()
            for f in feats:
                if f in idx: X2[i, idx[f]] = 0.0
            s2 = scorer(X2)
            drops[group] = base - float(s2[i])
        p = paths[i]
        out.append({
            "path_id": p["path_id"], "source_gene": p["source_gene"], "target": p["target"],
            "nodes": p["nodes"], "relationship_types": p["relationship_types"],
            "evidence_category": p["evidence_category"], "evidence_refs": p["evidence_refs"],
            "confidence_geomean": p["confidence"], "model_score": base,
            "ablation_drops": drops,
            "dominant_feature_group": max(drops, key=drops.get) if drops else "",
            "explanation": (f"Path {p['path_id']}: {' -> '.join(p['nodes'])} "
                            f"[{'; '.join(p['relationship_types'])}]; evidence category {p['evidence_category']}; "
                            f"score {base:.3f}; largest ablation drop from '{max(drops, key=drops.get) if drops else ''}' group. "
                            f"This is a computational prioritization, not causal proof."),
        })
    return out
