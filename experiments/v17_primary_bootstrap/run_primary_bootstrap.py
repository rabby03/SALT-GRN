"""Paired source-gene cluster bootstrap on the FINAL primary protocol:
Hetero-RGCN (primary GNN) vs XGBoost/HistGB/RF, and joint-HGT vs Hetero-RGCN,
six reverse-excluded splits, from saved predictions (no retraining).
Same method as v14 (2000 cluster-bootstrap replicates, seed 20261213).
"""
import sys, json
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent))
import numpy as np, pandas as pd, torch
from utils import ROOT, phase, phase_done, Progress, write_json
from training.splits import gene_disjoint_split
from training.evaluate import ranking_metrics

NBOOT = 2000

def load_scores(path):
    return pd.read_csv(path).set_index("path_id")["score"]

def pred_path(model, s):
    if model in ("xgboost", "hist_gradient_boosting", "random_forest"):
        return (ROOT/f"experiments/v4/r1_predictions/split{s}_{model}.csv") if s <= 44 else (ROOT/f"experiments/v6/predictions/split{s}_{model}.csv")
    if model == "hetero_rgcn":
        return (ROOT/f"experiments/v4/r1_predictions/split{s}_hetero_rgcn.csv") if s <= 44 else (ROOT/f"experiments/v6/predictions/split{s}_hetero_rgcn.csv")
    if model == "hgt_joint":
        return ROOT/f"experiments/v12_hgt_attention/predictions/split{s}_hgt_joint.csv"
    raise ValueError(model)

def main():
    t = phase("v17 primary-protocol paired bootstrap (R-GCN vs trees; joint-HGT vs R-GCN)")
    out = ROOT/"experiments/v17_primary_bootstrap"; out.mkdir(parents=True, exist_ok=True)
    ds = torch.load(ROOT/"data/processed/candidate_path_dataset.pt", weights_only=False)
    y = ds["y"].astype(int)
    paths = json.load(open(ROOT/"data/processed/candidate_paths.json"))
    src = np.array([p["source_gene"] for p in paths]); pids = [p["path_id"] for p in paths]
    seqs = [tuple(p["nodes"]) for p in paths]
    rng = np.random.default_rng(20261213)
    MODELS = ["hetero_rgcn", "xgboost", "hist_gradient_boosting", "random_forest", "hgt_joint"]
    splits_data = {}
    for s in range(42, 48):
        tr, te = gene_disjoint_split(src, y, seed=s)
        train_seqs = set(seqs[i] for i in tr)
        te_r = np.array([i for i in te if tuple(reversed(seqs[i])) not in train_seqs])
        keep = [pids[i] for i in te_r]
        sc = {m: np.array([load_scores(pred_path(m, s)).loc[k] for k in keep], dtype=float) for m in MODELS}
        groups = {}
        for pos, gi in enumerate(te_r): groups.setdefault(src[gi], []).append(pos)
        splits_data[s] = {"y": y[te_r], "scores": sc, "groups": [(g, np.array(ix)) for g, ix in groups.items()]}
        print(f"split{s}: n={len(te_r)} pos={int(y[te_r].sum())} clusters={len(groups)}", flush=True)
    def boot_idx(glist):
        pick = rng.integers(0, len(glist), size=len(glist))
        return np.concatenate([glist[i][1] for i in pick])
    comparisons = [("hetero_rgcn", "xgboost"), ("hetero_rgcn", "hist_gradient_boosting"),
                   ("hetero_rgcn", "random_forest"), ("hgt_joint", "hetero_rgcn")]
    rows = []; summary = {}
    bar = Progress(len(comparisons), "primary bootstrap comparisons")
    for enc, base in comparisons:
        per_split = {}
        for s in range(42, 48):
            d = splits_data[s]; dd = []
            for b in range(NBOOT):
                ix = boot_idx(d["groups"]); yy = d["y"][ix]
                if yy.sum() == 0 or yy.sum() == len(yy): continue
                me = ranking_metrics(yy, d["scores"][enc][ix]); mb = ranking_metrics(yy, d["scores"][base][ix])
                dd.append((me["AUROC_PU"] - mb["AUROC_PU"], me["AUPRC_PU"] - mb["AUPRC_PU"]))
            dd = np.array(dd)
            per_split[s] = {"dAUROC_mean": float(dd[:,0].mean()), "dAUROC_ci": [float(np.percentile(dd[:,0],2.5)), float(np.percentile(dd[:,0],97.5))],
                            "dAUPRC_mean": float(dd[:,1].mean()), "dAUPRC_ci": [float(np.percentile(dd[:,1],2.5)), float(np.percentile(dd[:,1],97.5))]}
            rows.append({"encoder": enc, "baseline": base, "split": s, "dAUROC_mean": per_split[s]["dAUROC_mean"],
                         "dAUROC_ci_lo": per_split[s]["dAUROC_ci"][0], "dAUROC_ci_hi": per_split[s]["dAUROC_ci"][1],
                         "dAUPRC_mean": per_split[s]["dAUPRC_mean"], "dAUPRC_ci_lo": per_split[s]["dAUPRC_ci"][0], "dAUPRC_ci_hi": per_split[s]["dAUPRC_ci"][1]})
        agg = []
        for b in range(NBOOT):
            da, dp = [], []
            for s in range(42, 48):
                d = splits_data[s]; ix = boot_idx(d["groups"]); yy = d["y"][ix]
                if yy.sum() == 0 or yy.sum() == len(yy): continue
                me = ranking_metrics(yy, d["scores"][enc][ix]); mb = ranking_metrics(yy, d["scores"][base][ix])
                da.append(me["AUROC_PU"] - mb["AUROC_PU"]); dp.append(me["AUPRC_PU"] - mb["AUPRC_PU"])
            if len(da) == 6: agg.append((np.mean(da), np.mean(dp)))
        agg = np.array(agg)
        summary[f"{enc}_vs_{base}"] = {"mean_dAUROC": float(agg[:,0].mean()), "mean_dAUROC_ci95": [float(np.percentile(agg[:,0],2.5)), float(np.percentile(agg[:,0],97.5))],
                                       "mean_dAUPRC": float(agg[:,1].mean()), "mean_dAUPRC_ci95": [float(np.percentile(agg[:,1],2.5)), float(np.percentile(agg[:,1],97.5))],
                                       "per_split": {str(k): v for k, v in per_split.items()}}
        bar.update(1, msg=f"{enc} vs {base}: dAUROC {agg[:,0].mean():+.4f} CI {summary[f'{enc}_vs_{base}']['mean_dAUROC_ci95']}")
    bar.close("primary bootstrap done")
    pd.DataFrame(rows).to_csv(out/"primary_bootstrap_per_split.csv", index=False)
    write_json({"comparisons": summary, "n_boot": NBOOT, "seed": 20261213,
                "note": "Reverse-excluded primary protocol, six splits, saved predictions only."},
               "experiments/v17_primary_bootstrap/summary.json")
    for k, v in summary.items():
        print(k, "dAUROC", round(v["mean_dAUROC"],4), [round(x,3) for x in v["mean_dAUROC_ci95"]], "dAUPRC", round(v["mean_dAUPRC"],4), [round(x,3) for x in v["mean_dAUPRC_ci95"]], flush=True)
    phase_done(t, "primary bootstrap complete")
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
