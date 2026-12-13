"""Artifact-based verification for the scientific audit (no new model training).
Recomputes every checkable number from saved outputs and compares to manuscript
claims; near-duplicate path analysis; manifest checksum verification."""
import sys, json, hashlib, itertools
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import numpy as np, pandas as pd, torch
from utils import ROOT, phase, phase_done, Progress, write_json
from training.splits import gene_disjoint_split
from scipy.stats import hypergeom

OUT = ROOT/"experiments/v3/results"; OUT.mkdir(parents=True, exist_ok=True)

def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for c in iter(lambda: f.read(1 << 20), b""): h.update(c)
    return h.hexdigest()

def main():
    t = phase("Audit verification | recompute from artifacts (no training)")
    V = {}
    # graph
    nodes = pd.read_csv(ROOT/"data/networks/heterogeneous_graph_nodes.csv")
    edges = pd.read_csv(ROOT/"data/networks/heterogeneous_graph_edges.csv")
    V["nodes"] = len(nodes); V["edges"] = len(edges)
    V["nodes_by_type"] = nodes.node_type.value_counts().to_dict()
    V["edges_by_type"] = edges.relationship_type.value_counts().to_dict()
    V["edges_by_category"] = edges.evidence_category.value_counts().to_dict()
    # paths
    paths = json.loads((ROOT/"data/processed/candidate_paths.json").read_text())
    V["n_paths"] = len(paths)
    V["path_categories"] = pd.Series([p["evidence_category"] for p in paths]).value_counts().to_dict()
    V["n_sources"] = len(set(p["source_gene"] for p in paths))
    V["path_length_dist"] = pd.Series([p["length"] for p in paths]).value_counts().sort_index().to_dict()
    V["n_directed_edge_rows"] = int(edges.directed.astype(str).str.lower().isin(["true", "1"]).sum()) if edges.directed.dtype == object else int(edges.directed.sum())
    V["directed_by_reltype"] = edges.groupby("relationship_type")["directed"].apply(lambda s: int(s.astype(str).str.lower().isin(["true", "True", "1"]).sum()) if s.dtype == object else int(s.sum())).to_dict() if len(edges) else {}
    # dataset splits reconstruction
    ds = torch.load(ROOT/"data/processed/candidate_path_dataset.pt", weights_only=False)
    X, y = ds["X"], ds["y"]
    src = [p["source_gene"] for p in paths]
    tr, te = gene_disjoint_split(src, y, seed=42)
    V["split42"] = {"found_matches_saved_dataset_order": [p["path_id"] for p in paths] == ds["path_ids"],
                    "n_train": int(len(tr)), "n_test": int(len(te)),
                    "n_train_pos": int(y[tr].sum()), "n_test_pos": int(y[te].sum()),
                    "source_overlap": sorted(set(np.array(src)[tr]) & set(np.array(src)[te]))}
    # reverse + near-duplicate analysis on split42
    train_seqs = {tuple(paths[i]["nodes"]) for i in tr}
    V["reverse_in_test"] = int(sum(1 for i in te if tuple(reversed(paths[i]["nodes"])) in train_seqs))
    V["exact_dup_in_test"] = int(sum(1 for i in te if tuple(paths[i]["nodes"]) in train_seqs))
    # near-duplicates: same (source,target) with Jaccard(intermediate sets) >= 0.8, cross-split pairs sampled
    from collections import defaultdict
    by_pair = defaultdict(list)
    for i, p in enumerate(paths):
        by_pair[(p["source_gene"], p["target"])].append(i)
    tr_set, te_set = set(tr.tolist()), set(te.tolist())
    near_cross = 0; near_total_pairs = 0
    bar = Progress(len(by_pair), "near-duplicate (same source-target, Jaccard>=0.8) cross-split pairs")
    for k, idxs in by_pair.items():
        if len(idxs) < 2: continue
        for a, b in itertools.combinations(idxs, 2):
            near_total_pairs += 1
            sa, sb = set(paths[a]["intermediate_nodes"]), set(paths[b]["intermediate_nodes"])
            jac = len(sa & sb) / max(len(sa | sb), 1)
            if jac >= 0.8 and ((a in tr_set and b in te_set) or (b in tr_set and a in te_set)):
                near_cross += 1
        bar.update(1)
    bar.close(f"cross-split near-dup pairs={near_cross}")
    V["near_duplicate_cross_split_pairs_Jaccard>=0.8"] = int(near_cross)
    V["same_source_target_pairs_total"] = int(near_total_pairs)
    # DE counts
    de = pd.read_csv(ROOT/"data/processed/differential_expression.csv")
    V["de_pooled_sig"] = int(de[(de.comparison == "all_genotypes_pooled: salt_vs_control")].adj_p_value.lt(0.05).sum()) if (de.comparison == "all_genotypes_pooled: salt_vs_control").any() else None
    V["de_per_genotype_sig"] = de[de.comparison.str.contains("salt_vs_control")].groupby("comparison")["adj_p_value"].apply(lambda s: int((s < 0.05).sum())).to_dict()
    # cross-dataset overlap recompute
    de2 = pd.read_csv(ROOT/"reports/tables/gse331250_differential_expression.csv")
    pooled1 = de[(de.comparison == "all_genotypes_pooled: salt_vs_control")]
    bg = set(pooled1.gene_id) & set(de2.gene_id)
    sig1 = set(pooled1.loc[pooled1.adj_p_value < 0.05, "gene_id"]) & bg
    ov = {}
    for geno, sub in de2.groupby("genotype"):
        sig2 = set(sub.loc[sub.adj_p_value < 0.05, "gene_id"]) & bg
        inter = sig1 & sig2
        ov[geno] = {"n_sig2": len(sig2), "overlap": len(inter),
                    "p": float(hypergeom.sf(len(inter)-1, len(bg), len(sig1), len(sig2))) if sig2 else None}
    V["cross_dataset_overlap_recomputed"] = ov
    V["cross_bg"] = len(bg); V["cross_sig1"] = len(sig1)
    # metrics from saved tables
    ev = pd.read_csv(ROOT/"reports/tables/evaluation_metrics.csv")
    V["metrics_saved"] = ev[["model", "AUROC_PU", "AUPRC_PU"]].to_dict("records")
    ms = pd.read_csv(ROOT/"experiments/results/multiseed_baselines.csv")
    agg = ms.groupby("model")[["AUROC_PU", "AUPRC_PU"]].agg(["mean", "std"]).round(4)
    V["multiseed_means"] = [{"model": str(m),
                             "AUROC_mean": float(agg.loc[m, ("AUROC_PU", "mean")]), "AUROC_std": float(agg.loc[m, ("AUROC_PU", "std")]),
                             "AUPRC_mean": float(agg.loc[m, ("AUPRC_PU", "mean")]), "AUPRC_std": float(agg.loc[m, ("AUPRC_PU", "std")])}
                            for m in agg.index]
    # manifest checksum verification
    man = json.loads((ROOT/"REPRODUCIBILITY_MANIFEST.json").read_text())
    chk = {}
    for rel, info in man.get("checksums_sha256", {}).items():
        p = ROOT/rel
        chk[rel] = ("missing" if not p.exists() else ("match" if sha256(p) == info["sha256"] else "MISMATCH"))
    V["checksum_status"] = chk
    V["n_checksum_match"] = sum(1 for v in chk.values() if v == "match")
    V["n_checksum_total"] = len(chk)
    write_json(V, "experiments/v3/results/verification_recompute.json")
    print("nodes", V["nodes"], "edges", V["edges"], "paths", V["n_paths"], "sources", V["n_sources"], flush=True)
    print("split42:", V["split42"], flush=True)
    print("reverse:", V["reverse_in_test"], "exactdup:", V["exact_dup_in_test"], "near_cross:", V["near_duplicate_cross_split_pairs_Jaccard>=0.8"], flush=True)
    print("checksums:", V["n_checksum_match"], "/", V["n_checksum_total"], flush=True)
    phase_done(t, "verification recompute complete -> experiments/v3/results/verification_recompute.json")
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
