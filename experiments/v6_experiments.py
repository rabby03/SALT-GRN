"""SALT-GRN v6: expanded paired splits (45-47), PU sensitivity, hub-bias, complexity.
Existing data/configs only; PU labels unchanged; outputs to experiments/v6/.
"""
import sys, json, copy, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import numpy as np, pandas as pd, torch
from scipy.stats import spearmanr, mannwhitneyu
from sklearn.model_selection import StratifiedKFold
from utils import ROOT, load_yaml, phase, phase_done, Progress, write_json, now_iso
from training.splits import gene_disjoint_split
from training.evaluate import ranking_metrics
from models.baselines import make_baselines

OUT = ROOT/"experiments/v6"; RES = OUT/"results"; PRED = OUT/"predictions"; SM = OUT/"split_manifest"
for d in [RES, PRED, SM]: d.mkdir(parents=True, exist_ok=True)

def cluster_boot(y, s, groups, n=500, seed=0):
    from sklearn.metrics import roc_auc_score
    rng = np.random.default_rng(seed); ug = np.unique(groups)
    gidx = {g: np.where(groups == g)[0] for g in ug}; vals = []
    for _ in range(n):
        pick = rng.choice(ug, size=len(ug), replace=True)
        idx = np.concatenate([gidx[g] for g in pick])
        if len(set(y[idx])) < 2: continue
        vals.append(roc_auc_score(y[idx], s[idx]))
    return (float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))) if vals else (np.nan, np.nan)

def main():
    t = phase("v6 | expanded splits 45-47 (paired, identical for all models)")
    ds = torch.load(ROOT/"data/processed/candidate_path_dataset.pt", weights_only=False)
    X, y = ds["X"].astype(float), ds["y"].astype(int)
    paths = json.loads((ROOT/"data/processed/candidate_paths.json").read_text())
    path_ids = [p["path_id"] for p in paths]
    src = np.array([p["source_gene"] for p in paths])
    payload = torch.load(ROOT/"data/networks/heterogeneous_graph.pt", weights_only=False)
    cfg = load_yaml("config/thresholds.yaml")
    rows = []; timing = {}
    bar = Progress(3 * 4, "expanded splits x models")
    for s in [45, 46, 47]:
        tr, te = gene_disjoint_split(src, y, seed=s)
        pd.DataFrame({"path_id": [path_ids[i] for i in te], "partition": "test"}).to_csv(SM/f"split{s}_test_paths.csv", index=False)
        pd.DataFrame({"path_id": [path_ids[i] for i in tr], "partition": "train"}).to_csv(SM/f"split{s}_train_paths.csv", index=False)
        write_json({"split_seed": s, "n_train": int(len(tr)), "n_test": int(len(te)),
                    "n_test_positive": int(y[te].sum()), "n_test_source_genes": int(len(set(src[te]))),
                    "source_overlap": sorted(set(src[tr]) & set(src[te]))}, f"experiments/v6/split_manifest/split{s}_summary.json")
        for name in ["random_forest", "xgboost", "hist_gradient_boosting"]:
            t0 = time.time(); mdl = make_baselines(s)[name]; mdl.fit(X[tr], y[tr]); t_fit = time.time() - t0
            t0 = time.time(); sc = mdl.predict_proba(X[te])[:, 1]; t_pred = time.time() - t0
            timing.setdefault(name, []).append((t_fit, t_pred))
            pd.DataFrame({"path_id": [path_ids[i] for i in te], "y_pu": y[te], "score": sc, "source_gene": src[te]}).to_csv(PRED/f"split{s}_{name}.csv", index=False)
            m = ranking_metrics(y[te], sc); lo, hi = cluster_boot(y[te], sc, src[te], seed=s)
            rows.append({"split_seed": s, "model": name, "AUROC_PU": m["AUROC_PU"], "AUPRC_PU": m["AUPRC_PU"],
                         "P@20": m["P@20"], "recall@20": m["recall@20"], "AUROC_CI_lo": lo, "AUROC_CI_hi": hi,
                         "n_test": len(te), "n_test_positive": int(y[te].sum()), "train_time_s": round(t_fit, 3), "predict_time_s": round(t_pred, 4)})
            bar.update(1, msg=f"s{s} {name}: {m['AUROC_PU']:.3f}")
        from training.train import train_gnn
        t0 = time.time()
        res = train_gnn(payload, paths, X, y, tr, te, cfg, seed=s)
        t_gnn = time.time() - t0
        sc = res["scores"][te]
        pd.DataFrame({"path_id": [path_ids[i] for i in te], "y_pu": y[te], "score": sc, "source_gene": src[te]}).to_csv(PRED/f"split{s}_hetero_rgcn.csv", index=False)
        m = res["test_metrics"]; lo, hi = cluster_boot(y[te], sc, src[te], seed=s)
        rows.append({"split_seed": s, "model": "hetero_rgcn", "AUROC_PU": m["AUROC_PU"], "AUPRC_PU": m["AUPRC_PU"],
                     "P@20": m["P@20"], "recall@20": m["recall@20"], "AUROC_CI_lo": lo, "AUROC_CI_hi": hi,
                     "n_test": len(te), "n_test_positive": int(y[te].sum()), "train_time_s": round(t_gnn, 2), "predict_time_s": np.nan})
        timing.setdefault("hetero_rgcn", []).append((t_gnn, np.nan))
        bar.update(1, msg=f"s{s} hetero_rgcn: {m['AUROC_PU']:.3f}")
    bar.close("expanded splits done")
    newdf = pd.DataFrame(rows); newdf.to_csv(RES/"expanded_splits_45_47.csv", index=False)
    # combined 6-split summary with v4 (42-44)
    v4 = pd.read_csv(ROOT/"experiments/v4/r1_paired_results.csv")
    comb = pd.concat([v4[["split_seed", "model", "AUROC_PU", "AUPRC_PU", "P@20"]].assign(protocol="v4"),
                      newdf[["split_seed", "model", "AUROC_PU", "AUPRC_PU", "P@20"]].assign(protocol="v6")], ignore_index=True)
    comb.to_csv(RES/"combined_6split_results.csv", index=False)
    summ = comb.groupby("model")[["AUROC_PU", "AUPRC_PU"]].agg(["mean", "std"]).round(4)
    print(summ.to_string(), flush=True)
    # paired diffs on new splits (GNN - baseline), cluster bootstrap
    diffs = []
    for s in [45, 46, 47]:
        g = pd.read_csv(PRED/f"split{s}_hetero_rgcn.csv").set_index("path_id")
        for base in ["random_forest", "xgboost", "hist_gradient_boosting"]:
            b = pd.read_csv(PRED/f"split{s}_{base}.csv").set_index("path_id")
            common = g.index.intersection(b.index)
            from sklearn.metrics import roc_auc_score as _ras
            yy = g.loc[common, "y_pu"].values; groups = g.loc[common, "source_gene"].values
            rng = np.random.default_rng(s); ug = np.unique(groups); gidx = {gg: np.where(groups == gg)[0] for gg in ug}
            vals = []
            for _ in range(500):
                pick = rng.choice(ug, size=len(ug), replace=True); idx = np.concatenate([gidx[gg] for gg in pick])
                if len(set(yy[idx])) < 2: continue
                vals.append(_ras(yy[idx], g.loc[common, "score"].values[idx]) - _ras(yy[idx], b.loc[common, "score"].values[idx]))
            diffs.append({"split_seed": s, "comparison": f"hetero_rgcn_minus_{base}",
                          "AUROC_diff": float(_ras(yy, g.loc[common, "score"].values) - _ras(yy, b.loc[common, "score"].values)),
                          "diff_CI_lo": float(np.percentile(vals, 2.5)), "diff_CI_hi": float(np.percentile(vals, 97.5))})
    pd.DataFrame(diffs).to_csv(RES/"paired_diffs_45_47.csv", index=False)

    # model complexity
    sd = torch.load(ROOT/"data/processed/best_model.pt", weights_only=False)
    gnn_params = int(sum(v.numel() for v in sd.values() if hasattr(v, "numel"))) if isinstance(sd, dict) else -1
    comp_rows = []
    for name in ["random_forest", "xgboost", "hist_gradient_boosting", "hetero_rgcn"]:
        sub = newdf[newdf.model == name]
        comp_rows.append({"model": name, "mean_train_time_s": float(sub.train_time_s.mean()) if len(sub) else np.nan,
                          "mean_predict_time_s": float(sub.predict_time_s.mean()) if len(sub) and sub.predict_time_s.notna().any() else np.nan,
                          "parameter_count": gnn_params if name == "hetero_rgcn" else np.nan,
                          "complexity_note": {"random_forest": "300 trees (sklearn defaults otherwise)", "xgboost": "200 trees depth4 (make_baselines)", "hist_gradient_boosting": "sklearn defaults", "hetero_rgcn": "state-dict tensor parameter count from best_model.pt (h128 tuned config)"}.get(name, "")})
    pd.DataFrame(comp_rows).to_csv(RES/"model_complexity.csv", index=False)

    # PU prior uncertainty (bootstrap over positives in Elkan-Noto CV)
    phase_done(t, "expanded splits + complexity done")
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
