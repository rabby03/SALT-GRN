"""Paired source-gene cluster bootstrap for exploratory encoders vs XGBoost/HistGB.

Uses SAVED per-path predictions only (no retraining):
  XGBoost/HistGB: v4 r1_predictions (42-44) + v6 predictions (45-47)
  HGT per-rel:    v11 predictions; HGT joint: v12 predictions; GGNN: v13 predictions
Reverse-excluded primary protocol per split (same filter as v10/v11/v12/v13 scripts).
Within each split, test source genes are resampled with replacement (all their test
paths retained); AUROC_PU/AUPRC_PU differences (encoder - tree) computed per replicate.
Reported: per-split 95% CIs and the across-split mean-difference CI (resampling clusters
within every split simultaneously, then averaging the six split differences).
2000 replicates, seed 20261213.
"""
import sys, json, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent))
import numpy as np, pandas as pd, torch
from utils import ROOT, phase, phase_done, write_json
from training.splits import gene_disjoint_split
from training.evaluate import ranking_metrics

NBOOT = 2000

def load_scores(path):
    d = pd.read_csv(path)
    return d.set_index("path_id")["score"]

def main():
    t = phase("v14 paired cluster bootstrap (exploratory encoders vs trees, saved predictions)")
    out = ROOT/"experiments/v14_bootstrap"; out.mkdir(parents=True, exist_ok=True)
    ds = torch.load(ROOT/"data/processed/candidate_path_dataset.pt", weights_only=False)
    y = ds["y"].astype(int)
    paths = json.load(open(ROOT/"data/processed/candidate_paths.json"))
    src = np.array([p["source_gene"] for p in paths]); pids = [p["path_id"] for p in paths]
    seqs = [tuple(p["nodes"]) for p in paths]
    rng = np.random.default_rng(20261213)
    # collect per-split reverse-excluded test data + scores for each model
    def pred_path(model, s):
        if model == "xgboost": return (ROOT/f"experiments/v4/r1_predictions/split{s}_xgboost.csv") if s <= 44 else (ROOT/f"experiments/v6/predictions/split{s}_xgboost.csv")
        if model == "hist_gradient_boosting": return (ROOT/f"experiments/v4/r1_predictions/split{s}_hist_gradient_boosting.csv") if s <= 44 else (ROOT/f"experiments/v6/predictions/split{s}_hist_gradient_boosting.csv")
        if model == "hgt_perrel": return ROOT/f"experiments/v11_hgt/predictions/split{s}_hgt.csv"
        if model == "hgt_joint": return ROOT/f"experiments/v12_hgt_attention/predictions/split{s}_hgt_joint.csv"
        if model == "ggnn": return ROOT/f"experiments/v13_ggnn/predictions/split{s}_ggnn.csv"
        raise ValueError(model)
    MODELS = ["xgboost", "hist_gradient_boosting", "hgt_perrel", "hgt_joint", "ggnn"]
    splits_data = {}
    for s in range(42, 48):
        tr, te = gene_disjoint_split(src, y, seed=s)
        train_seqs = set(seqs[i] for i in tr)
        te_r = np.array([i for i in te if tuple(reversed(seqs[i])) not in train_seqs])
        keep = [pids[i] for i in te_r]
        sc = {}
        for m in MODELS:
            ser = load_scores(pred_path(m, s))
            sc[m] = np.array([ser.loc[k] for k in keep], dtype=float)
        groups = {}
        for pos, gi in enumerate(te_r):
            groups.setdefault(src[gi], []).append(pos)
        glist = [(g, np.array(ix)) for g, ix in groups.items()]
        splits_data[s] = {"idx": te_r, "y": y[te_r], "scores": sc, "groups": glist}
        print(f"split{s}: n_test_rev={len(te_r)} pos={int(y[te_r].sum())} clusters={len(glist)}", flush=True)
    def boot_indices(glist, rng):
        pick = rng.integers(0, len(glist), size=len(glist))
        return np.concatenate([glist[i][1] for i in pick])
    comparisons = [("hgt_joint", "xgboost"), ("hgt_joint", "hist_gradient_boosting"),
                   ("hgt_perrel", "xgboost"), ("ggnn", "xgboost"), ("hgt_joint", "hgt_perrel")]
    rows = []; summary = {}
    for enc, base in comparisons:
        # across-split mean difference bootstrap
        mean_diffs = {"AUROC_PU": [], "AUPRC_PU": []}
        per_split = {}
        for s in range(42, 48):
            d = splits_data[s]; glist = d["groups"]; dd = []
            for b in range(NBOOT):
                ix = boot_indices(glist, rng)
                yy = d["y"][ix]
                if yy.sum() == 0 or yy.sum() == len(yy): continue
                me = ranking_metrics(yy, d["scores"][enc][ix]); mb = ranking_metrics(yy, d["scores"][base][ix])
                dd.append((me["AUROC_PU"] - mb["AUROC_PU"], me["AUPRC_PU"] - mb["AUPRC_PU"]))
            dd = np.array(dd)
            per_split[s] = {"dAUROC_mean": float(dd[:,0].mean()), "dAUROC_ci": [float(np.percentile(dd[:,0],2.5)), float(np.percentile(dd[:,0],97.5))],
                            "dAUPRC_mean": float(dd[:,1].mean()), "dAUPRC_ci": [float(np.percentile(dd[:,1],2.5)), float(np.percentile(dd[:,1],97.5))]}
            rows.append({"encoder": enc, "baseline": base, "split": s, **per_split[s],
                         "dAUROC_ci_lo": per_split[s]["dAUROC_ci"][0], "dAUROC_ci_hi": per_split[s]["dAUROC_ci"][1],
                         "dAUPRC_ci_lo": per_split[s]["dAUPRC_ci"][0], "dAUPRC_ci_hi": per_split[s]["dAUPRC_ci"][1]})
            print(f"{enc} vs {base} split{s}: dAUROC {per_split[s]['dAUROC_mean']:+.4f} {per_split[s]['dAUROC_ci']} | dAUPRC {per_split[s]['dAUPRC_mean']:+.4f} {per_split[s]['dAUPRC_ci']}", flush=True)
        # across-split mean-difference CI (stratified cluster resample)
        agg = []
        for b in range(NBOOT):
            da, dp = [], []
            for s in range(42, 48):
                d = splits_data[s]; ix = boot_indices(d["groups"], rng); yy = d["y"][ix]
                if yy.sum() == 0 or yy.sum() == len(yy): continue
                me = ranking_metrics(yy, d["scores"][enc][ix]); mb = ranking_metrics(yy, d["scores"][base][ix])
                da.append(me["AUROC_PU"] - mb["AUROC_PU"]); dp.append(me["AUPRC_PU"] - mb["AUPRC_PU"])
            if len(da) == 6: agg.append((np.mean(da), np.mean(dp)))
        agg = np.array(agg)
        summary[f"{enc}_vs_{base}"] = {
            "mean_dAUROC_across_splits": float(agg[:,0].mean()), "mean_dAUROC_ci95": [float(np.percentile(agg[:,0],2.5)), float(np.percentile(agg[:,0],97.5))],
            "mean_dAUPRC_across_splits": float(agg[:,1].mean()), "mean_dAUPRC_ci95": [float(np.percentile(agg[:,1],2.5)), float(np.percentile(agg[:,1],97.5))],
            "nboot_kept": int(len(agg)), "per_split": {str(k): v for k, v in per_split.items()}}
        print(f"==> {enc} vs {base}: mean dAUROC {agg[:,0].mean():+.4f} CI {summary[f'{enc}_vs_{base}']['mean_dAUROC_ci95']} | mean dAUPRC {agg[:,1].mean():+.4f} CI {summary[f'{enc}_vs_{base}']['mean_dAUPRC_ci95']}", flush=True)
    pd.DataFrame(rows).to_csv(out/"paired_bootstrap_per_split.csv", index=False)
    write_json({"comparisons": summary, "n_boot": NBOOT, "seed": 20261213,
                "note": "Source-gene cluster bootstrap within each reverse-excluded test split; saved predictions only, no retraining."},
               "experiments/v14_bootstrap/summary.json")
    phase_done(t, "paired bootstrap complete")
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
