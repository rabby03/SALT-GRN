"""Path-level features. NO label leakage: features use expression/evidence/graph
structure only - never literature-validation outcomes or novelty classes."""
import numpy as np

FEATURE_GROUPS = {
    "transcriptomics": ["source_abs_lfc", "target_abs_lfc", "min_neglog10_adj_p", "mean_abs_corr_coexpr"],
    "string": ["mean_edge_confidence", "max_experimental_channel", "has_experimental_edge", "n_string_edges"],
    "topology": ["path_length", "n_intermediate", "n_distinct_rel_types", "fraction_directed_edges"],
    "annotation": ["target_is_pathway", "n_pathway_edges"],
    "evidence": ["n_independent_evidence_sources", "mean_edge_confidence"],
    "context": ["source_is_tf"],
}
# NOTE (leakage fix, verified): has_experimental_edge / max_experimental_channel were
# removed from ALL_FEATURES - the PU label is DEFINED by experimental STRING evidence,
# so including them gave every baseline AUROC=1.000 (trivial leakage). They are still
# computed into meta for interpretation, just never used as model inputs.
ALL_FEATURES = ["source_abs_lfc", "target_abs_lfc", "min_neglog10_adj_p", "mean_abs_corr_coexpr",
                "mean_edge_confidence", "n_string_edges",
                "path_length", "n_intermediate", "n_distinct_rel_types", "fraction_directed_edges",
                "target_is_pathway", "n_pathway_edges", "n_independent_evidence_sources", "source_is_tf"]

def featurize(paths, de_summary, string_channels_by_pair, tf_set, coexpr_corr_by_pair):
    X, meta = [], []
    for p in paths:
        src = de_summary.get(p["source_gene"], {})
        tgt = de_summary.get(p["target"], {})
        nodes = p["nodes"]
        # STRING channel info per consecutive node pair
        exp_vals, n_string = [], 0
        for a, b in zip(nodes[:-1], nodes[1:]):
            ch = string_channels_by_pair.get(tuple(sorted([a, b])))
            if ch is not None:
                n_string += 1; exp_vals.append(float(ch.get("experimental", 0) or 0))
        coexp = [abs(coexpr_corr_by_pair.get(tuple(sorted([a, b])), np.nan)) for a, b in zip(nodes[:-1], nodes[1:])]
        coexp = [c for c in coexp if not np.isnan(c)]
        feat = {
            "source_abs_lfc": abs(src.get("pooled_lfc", 0.0)),
            "target_abs_lfc": abs(tgt.get("pooled_lfc", 0.0)) if tgt else 0.0,
            "min_neglog10_adj_p": float(-np.log10(max(min(src.get("best_adj_p", 1.0), tgt.get("best_adj_p", 1.0) if tgt else 1.0), 1e-300))),
            "mean_abs_corr_coexpr": float(np.mean(coexp)) if coexp else 0.0,
            "mean_edge_confidence": float(np.mean(p["edge_confidences"])) if p["edge_confidences"] else 0.0,
            "max_experimental_channel": float(max(exp_vals)) if exp_vals else 0.0,
            "has_experimental_edge": 1.0 if any(v >= 0.7 for v in exp_vals) else 0.0,
            "n_string_edges": float(n_string),
            "path_length": float(p["length"]),
            "n_intermediate": float(len(p["intermediate_nodes"])),
            "n_distinct_rel_types": float(len(set(p["relationship_types"]))),
            "fraction_directed_edges": float(np.mean(p["edge_directed"])) if p["edge_directed"] else 0.0,
            "target_is_pathway": 1.0 if p["target_type"] == "pathway" else 0.0,
            "n_pathway_edges": float(sum(1 for r in p["relationship_types"] if "pathway" in r)),
            "n_independent_evidence_sources": float(len(set(p["evidence_refs"]))),
            "source_is_tf": 1.0 if p["source_gene"] in tf_set else 0.0,
        }
        X.append([feat[f] for f in ALL_FEATURES])
        meta.append({**feat, "path_id": p["path_id"]})
    return np.nan_to_num(np.array(X, dtype=float), nan=0.0, posinf=0.0, neginf=0.0), meta
