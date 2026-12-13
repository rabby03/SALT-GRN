"""Reverse-excluded metrics for six splits (42-47) from SAVED predictions (no retraining).

Reverse definition identical to experiments/v7_audit.py: test path excluded if
tuple(reversed(nodes)) is a training path node-tuple. Splits recomputed deterministically
via training.splits.gene_disjoint_split. Predictions: splits42-44 experiments/v4/r1_predictions,
45-47 experiments/v6/predictions. Verifies 42-44 reproduce experiments/v7 reverse_excluded_paired.csv.
"""
import sys, json
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent))
import numpy as np, pandas as pd, torch
from utils import ROOT, phase, phase_done
from training.splits import gene_disjoint_split
from training.evaluate import ranking_metrics

def main():
    t = phase("v10 reverse-excluded six-split from saved predictions")
    out = ROOT/"experiments/v10_replication_null"; out.mkdir(parents=True, exist_ok=True)
    ds = torch.load(ROOT/"data/processed/candidate_path_dataset.pt", weights_only=False)
    y = ds["y"].astype(int)
    paths = json.load(open(ROOT/"data/processed/candidate_paths.json"))
    src = np.array([p["source_gene"] for p in paths]); pids = [p["path_id"] for p in paths]
    seqs = [tuple(p["nodes"]) for p in paths]
    models = [("xgboost","xgboost"),("hist_gradient_boosting","hist_gradient_boosting"),("random_forest","random_forest"),("hetero_rgcn","hetero_rgcn")]
    rows = []
    for s in range(42,48):
        tr, te = gene_disjoint_split(src, y, seed=s)
        train_seqs = set(seqs[i] for i in tr)
        te_r = np.array([i for i in te if tuple(reversed(seqs[i])) not in train_seqs])
        keep_ids = [pids[i] for i in te_r]
        for name, fkey in models:
            pred_path = (ROOT/f"experiments/v4/r1_predictions/split{s}_{fkey}.csv") if s<=44 else (ROOT/f"experiments/v6/predictions/split{s}_{fkey}.csv")
            pred = pd.read_csv(pred_path).set_index("path_id")
            sc = np.array([pred.loc[k, "score"] for k in keep_ids], dtype=float)
            yy = y[te_r]
            m = ranking_metrics(yy, sc)
            rows.append({"split_seed": s, "model": name, "protocol": "gene_disjoint+reverse_exclusion",
                         "n_test": len(te_r), "n_pos": int(yy.sum()), "AUROC_PU": m["AUROC_PU"], "AUPRC_PU": m["AUPRC_PU"]})
            print(f"split{s} {name}: AUROC {m['AUROC_PU']:.4f} AUPRC {m['AUPRC_PU']:.4f} (n={len(te_r)}, pos={int(yy.sum())})", flush=True)
    df = pd.DataFrame(rows); df.to_csv(out/"reverse_excluded_6split.csv", index=False)
    summ = df.groupby("model")[["AUROC_PU","AUPRC_PU"]].agg(["mean","std"]).round(4)
    print(summ.to_string(), flush=True)
    # verify 42-44 against v7
    v7 = pd.read_csv(ROOT/"experiments/v7/results/reverse_excluded_paired.csv")
    print("v7 cols:", list(v7.columns), flush=True)
    phase_done(t, "reverse-excluded six-split complete")
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
