"""Multi-seed baselines (mean±sd over 3 gene-disjoint splits), RF feature-group
ablations, GNN architecture variants (homogeneous / no-attention / confidence-
weighted / no-STRING edges), and bootstrap CIs on the gene-disjoint test set.
Original pipeline outputs are preserved; results go to experiments/results/.
"""
import sys, json, copy
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import numpy as np, pandas as pd, torch
from utils import ROOT, load_yaml, phase, phase_done, Progress, write_json
from training.splits import gene_disjoint_split
from training.evaluate import ranking_metrics
from models.baselines import make_baselines
from paths.path_features import FEATURE_GROUPS, ALL_FEATURES

OUT = ROOT/"experiments/results"

def boot_ci(y_true, scores, n=1000, seed=0):
    rng = np.random.default_rng(seed)
    vals = []
    idx = np.arange(len(y_true))
    for _ in range(n):
        b = rng.choice(idx, size=len(idx), replace=True)
        if len(set(y_true[b])) < 2: continue
        from sklearn.metrics import roc_auc_score
        vals.append(roc_auc_score(y_true[b], scores[b]))
    return float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))

def main():
    t = phase("Multi-seed baselines + ablations + GNN variants")
    ds = torch.load(ROOT/"data/processed/candidate_path_dataset.pt", weights_only=False)
    X, y = ds["X"].astype(float), ds["y"].astype(int)
    paths = json.loads((ROOT/"data/processed/candidate_paths.json").read_text())
    src = [p["source_gene"] for p in paths]
    cfg = load_yaml("config/thresholds.yaml")

    # 1) baselines across 3 gene-disjoint splits
    rows = []
    splits = {s: gene_disjoint_split(src, y, seed=s) for s in [42, 43, 44]}
    bar = Progress(5 * 3, "baselines x split seeds")
    for s, (tr, te) in splits.items():
        for name, mdl in make_baselines(42).items():
            mdl.fit(X[tr], y[tr])
            sc = mdl.predict_proba(X[te])[:, 1] if hasattr(mdl, "predict_proba") else mdl.decision_function(X[te])
            m = ranking_metrics(y[te], sc)
            rows.append({"model": name, "split_seed": s, "AUROC_PU": m["AUROC_PU"], "AUPRC_PU": m["AUPRC_PU"], "P@20": m["P@20"]})
            bar.update(1, msg=f"{name} split{s}: {m['AUROC_PU']:.3f}/{m['AUPRC_PU']:.3f}")
    bar.close("baselines done")
    base_df = pd.DataFrame(rows)
    base_df.to_csv(OUT/"multiseed_baselines.csv", index=False)
    print(base_df.groupby("model")[["AUROC_PU", "AUPRC_PU"]].agg(["mean", "std"]).round(3).to_string(), flush=True)

    # 2) RF feature-group ablations (split 42) incl. coexpression/KEGG groups
    tr, te = splits[42]
    extra_groups = dict(FEATURE_GROUPS)
    extra_groups["coexpression"] = ["mean_abs_corr_coexpr"]
    extra_groups["kegg_annotation"] = ["target_is_pathway", "n_pathway_edges"]
    arows = []
    bar = Progress(len(extra_groups), "RF feature-group ablations")
    for group, feats in extra_groups.items():
        Xa = X.copy()
        for f in feats:
            if f in ALL_FEATURES: Xa[:, ALL_FEATURES.index(f)] = 0.0
        rf = make_baselines(42)["random_forest"]; rf.fit(Xa[tr], y[tr])
        sc = rf.predict_proba(Xa[te])[:, 1]
        m = ranking_metrics(y[te], sc)
        arows.append({"ablation": f"rf_without_{group}", "AUROC_PU": m["AUROC_PU"], "AUPRC_PU": m["AUPRC_PU"], "P@20": m["P@20"]})
        bar.update(1, msg=f"without_{group}: {m['AUROC_PU']:.3f}/{m['AUPRC_PU']:.3f}")
    bar.close("RF ablations done")
    pd.DataFrame(arows).to_csv(OUT/"rf_ablations_multiseed.csv", index=False)

    # 3) GNN variants (split 42, tuned config as reference)
    from training.train import train_gnn
    payload = torch.load(ROOT/"data/networks/heterogeneous_graph.pt", weights_only=False)
    variants = [
        ("hetero_rgcn_tuned", {}, ()),
        ("homogeneous_gcn", {"homogeneous": True}, ()),
        ("no_path_attention", {"use_attention": False}, ()),
        ("edge_confidence_weighted", {"use_edge_confidence": True}, ()),
        ("no_string_edges", {}, ("protein_interacts_with",)),
        ("no_coexpr_edges", {}, ("coexpressed_with",)),
    ]
    grows = []
    bar = Progress(len(variants), "GNN variants (split42)")
    for name, over, excl in variants:
        c = copy.deepcopy(cfg); c["model"].update(over)
        res = train_gnn(payload, paths, X, y, tr, te, c, seed=42, exclude_rels=excl)
        m = res["test_metrics"]
        ci = boot_ci(y[te], res["scores"][te]) if name == "hetero_rgcn_tuned" else (np.nan, np.nan)
        grows.append({"variant": name, "AUROC_PU": m["AUROC_PU"], "AUPRC_PU": m["AUPRC_PU"], "P@20": m.get("P@20", np.nan),
                      "AUROC_bootCI_lo": ci[0], "AUROC_bootCI_hi": ci[1]})
        bar.update(1, msg=f"{name}: {m['AUROC_PU']:.3f}/{m['AUPRC_PU']:.3f}")
    bar.close("GNN variants done")
    gdf = pd.DataFrame(grows); gdf.to_csv(OUT/"gnn_variants.csv", index=False)
    print(gdf.to_string(index=False), flush=True)
    # RF bootstrap CI same test set for comparison
    rf = make_baselines(42)["random_forest"]; rf.fit(X[tr], y[tr])
    lo, hi = boot_ci(y[te], rf.predict_proba(X[te])[:, 1])
    write_json({"rf_AUROC_bootCI": [lo, hi], "note": "1000 bootstrap resamples of gene-disjoint test (split42); PU labels - CI reflects test sampling, not label validity"},
               "experiments/results/bootstrap_ci.json")
    phase_done(t, "multi-seed evaluation complete")
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
