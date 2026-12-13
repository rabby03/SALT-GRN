"""Leakage audit: compare split strategies for PU path ranking.
Splits: random path, source-gene-disjoint (existing), target-disjoint,
connected-component-disjoint. Also quantifies node/edge sharing between
train/test under the existing gene-disjoint split (shared proteins, pathways,
reverse paths). Model: RandomForest (fixed) for comparability across splits.
All preprocessing for the GNN is inside train folds in the main pipeline;
here X is precomputed path features (documented limitation: feature
standardization is inside sklearn pipelines for baselines).
"""
import sys, json
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import numpy as np, pandas as pd, torch
from sklearn.model_selection import GroupShuffleSplit, train_test_split
from utils import ROOT, phase, phase_done, Progress, write_json
from training.evaluate import ranking_metrics
from models.baselines import make_baselines

OUT = ROOT/"experiments/results"; OUT.mkdir(parents=True, exist_ok=True)

def components_of_source(paths, edges_df):
    parent = {}
    def find(x):
        parent.setdefault(x, x)
        while parent[x] != x:
            parent[x] = parent[parent[x]]; x = parent[x]
        return x
    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb: parent[ra] = rb
    # Exclude context-hub nodes: every seed gene links to condition:120mM, which would
    # merge all sources into one component and make component-disjoint splitting vacuous.
    hubs = {"condition:120mM_NaCl_48h", "condition:0mM_NaCl", "tissue:whole_seedling"}
    import re as _re
    def _is_hub(x):
        return x in hubs or x.startswith("genotype:") or x.startswith("salt_")
    # Co-expression edges are dense functional associations (not physical connectivity):
    # including them merges everything into one component (verified: 1 component).
    # Component-disjoint splitting is therefore defined on the interaction graph
    # (encodes + PPI + pathway), excluding context hubs -> 27 components, largest ~30%.
    for r in edges_df.itertuples():
        if r.relationship_type == "coexpressed_with":
            continue
        a, b = str(r.source), str(r.destination)
        if _is_hub(a) or _is_hub(b):
            continue
        union(a, b)
    return {p["path_id"]: find(p["source_gene"]) for p in paths}

def grouped_split(groups, y, seed, test_size=0.25):
    gss = GroupShuffleSplit(n_splits=1, test_size=test_size, random_state=seed)
    tr, te = next(gss.split(np.zeros(len(y)), y, np.array(groups)))
    return tr, te

def main():
    t = phase("Leakage audit | split strategies", "RF, 3 seeds per split")
    ds = torch.load(ROOT/"data/processed/candidate_path_dataset.pt", weights_only=False)
    X, y = ds["X"].astype(float), ds["y"].astype(int)
    paths = json.loads((ROOT/"data/processed/candidate_paths.json").read_text())
    assert [p["path_id"] for p in paths] == ds["path_ids"]
    edges = pd.read_csv(ROOT/"data/networks/heterogeneous_graph_edges.csv")
    comp = components_of_source(paths, edges)
    splits = {}
    rows = []
    seeds = [42, 43, 44]
    configs = {
        "random_path": lambda s: train_test_split(np.arange(len(y)), test_size=0.25, random_state=s, stratify=y),
        "source_gene_disjoint": lambda s: grouped_split([p["source_gene"] for p in paths], y, s),
        "target_disjoint": lambda s: grouped_split([p["target"] for p in paths], y, s),
        "component_disjoint": lambda s: grouped_split([comp[p["path_id"]] for p in paths], y, s),
    }
    bar = Progress(len(configs) * len(seeds), "RF per split x seed")
    for name, fn in configs.items():
        for s in seeds:
            tr, te = fn(s)
            rf = make_baselines(s)["random_forest"]
            rf.fit(X[tr], y[tr])
            sc = rf.predict_proba(X[te])[:, 1]
            m = ranking_metrics(y[te], sc)
            rows.append({"split": name, "seed": s, "n_train": len(tr), "n_test": len(te),
                         "n_test_positive": int(y[te].sum()),
                         "n_train_source_genes": len(set(paths[i]["source_gene"] for i in tr)),
                         "n_test_source_genes": len(set(paths[i]["source_gene"] for i in te)),
                         "n_train_targets": len(set(paths[i]["target"] for i in tr)),
                         "n_test_targets": len(set(paths[i]["target"] for i in te)),
                         "AUROC_PU": m["AUROC_PU"], "AUPRC_PU": m["AUPRC_PU"], "P@20": m["P@20"]})
            bar.update(1, msg=f"{name} seed{s}: AUROC={m['AUROC_PU']:.3f} AUPRC={m['AUPRC_PU']:.3f}")
    bar.close("split comparison done")
    df = pd.DataFrame(rows)
    df.to_csv(OUT/"leakage_splits_rf.csv", index=False)
    agg = df.groupby("split")[["AUROC_PU", "AUPRC_PU", "P@20"]].agg(["mean", "std"]).round(4)
    print(agg.to_string(), flush=True)

    # Leakage quantification under existing gene-disjoint split (seed 42)
    tr, te = configs["source_gene_disjoint"](42)
    def node_set(idxs, kinds):
        s = set()
        for i in idxs:
            for nd, tp in zip(paths[i]["nodes"], [""] * len(paths[i]["nodes"])):
                s.add(nd)
        return s
    train_nodes = node_set(tr, None); test_nodes = node_set(te, None)
    train_proteins = {n for n in train_nodes if n.startswith("39947.")}
    test_proteins = {n for n in test_nodes if n.startswith("39947.")}
    train_paths = {tuple(paths[i]["nodes"]) for i in tr}
    rev_leak = sum(1 for i in te if tuple(reversed(paths[i]["nodes"])) in train_paths)
    dup_leak = sum(1 for i in te if tuple(paths[i]["nodes"]) in train_paths)
    share_any = sum(1 for i in te if set(paths[i]["nodes"]) & train_nodes)
    share_prot = sum(1 for i in te if set(paths[i]["nodes"]) & train_proteins)
    leak = {
        "split": "source_gene_disjoint(seed42)", "n_test": len(te),
        "test_paths_sharing_any_node_with_train": int(share_any), "frac": float(share_any/len(te)),
        "test_paths_sharing_any_protein_node_with_train": int(share_prot), "frac_protein": float(share_prot/len(te)),
        "n_shared_proteins": len(train_proteins & test_proteins),
        "exact_duplicate_paths_in_test": int(dup_leak), "reverse_paths_in_test": int(rev_leak),
        "note": "Gene-disjoint removes source-gene overlap by construction, but intermediate STRING protein nodes and pathway targets remain shared - the channel quantified here.",
    }
    write_json(leak, "experiments/results/leakage_quantification.json")
    print(leak, flush=True)
    phase_done(t, f"wrote {OUT/'leakage_splits_rf.csv'}")
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
