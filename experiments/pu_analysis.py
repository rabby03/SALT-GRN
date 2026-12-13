"""PU learning strengthening: Elkan-Noto class-prior estimation, reliable
positive/negative sensitivity, and sensitivity to the positive-label definition.
Positives are never treated as confirmed negatives: 'unlabeled' stays unlabeled.
"""
import sys, json
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import numpy as np, pandas as pd, torch
from scipy.stats import spearmanr
from sklearn.model_selection import StratifiedKFold, GroupShuffleSplit
from utils import ROOT, phase, phase_done, Progress, write_json
from models.baselines import make_baselines
from training.evaluate import ranking_metrics

OUT = ROOT/"experiments/results"

def main():
    t = phase("PU analysis | prior estimation + label sensitivity")
    ds = torch.load(ROOT/"data/processed/candidate_path_dataset.pt", weights_only=False)
    X, y = ds["X"].astype(float), ds["y"].astype(int)
    paths = json.loads((ROOT/"data/processed/candidate_paths.json").read_text())
    src = np.array([p["source_gene"] for p in paths])

    # --- Elkan-Noto: c = E_x~P [ g(x) ] estimated on held-out positives via CV ---
    gss = GroupShuffleSplit(n_splits=1, test_size=0.25, random_state=42)
    tr, te = next(gss.split(X, y, src))
    skf = StratifiedKFold(5, shuffle=True, random_state=42)
    oof = np.zeros(len(tr))
    bar = Progress(5, "Elkan-Noto CV (RF)")
    for tri, vai in skf.split(X[tr], y[tr]):
        m = make_baselines(42)["random_forest"]; m.fit(X[tr][tri], y[tr][tri])
        oof[vai] = m.predict_proba(X[tr][vai])[:, 1]
        bar.update(1)
    bar.close("CV done")
    c_est = float(oof[y[tr] == 1].mean())
    # implied P(y=1) among unlabeled: P(s=1)=P(y=1)*c under SCAR assumption
    p_s = float(y.mean())
    p_y_est = p_s / c_est if c_est > 0 else float("nan")
    pu = {"elkan_noto_c_P_s_given_y": c_est, "observed_positive_rate_P_s": p_s,
          "estimated_true_prevalence_P_y_SCAR": float(min(p_y_est, 1.0)),
          "assumption": "SCAR (selected completely at random): labeled positives are a uniform sample of true positives",
          "caveat": "SCAR is doubtful here (experimental detection is biased toward well-studied proteins) - estimate is a lower-bound-style diagnostic, not ground truth."}
    write_json(pu, "experiments/results/pu_prior_estimation.json")
    print(pu, flush=True)

    # --- Sensitivity to positive-label definition ---
    def alt_labels(kind):
        out = []
        for p in paths:
            if kind == "strict_exp90":
                out.append(1 if (p["evidence_category"] == "protein_association_experimental" and max(p["edge_confidences"]) >= 0.9) else 0)
            elif kind == "exp_len_le3":
                out.append(1 if (p["evidence_category"] == "protein_association_experimental" and p["length"] <= 4) else 0)
            else:
                out.append(1 if p["evidence_category"] == "protein_association_experimental" else 0)
        return np.array(out)
    base_rf = make_baselines(42)["random_forest"]; base_rf.fit(X[tr], y[tr])
    base_scores = base_rf.predict_proba(X)[:, 1]
    rows = []
    for kind in ["strict_exp90", "exp_len_le3"]:
        ya = alt_labels(kind)
        rf = make_baselines(42)["random_forest"]; rf.fit(X[tr], ya[tr])
        sc = rf.predict_proba(X)[:, 1]
        rho = spearmanr(base_scores, sc).statistic
        rows.append({"label_definition": kind, "n_positive": int(ya.sum()),
                     "spearman_vs_original_scores": float(rho),
                     "AUROC_PU_on_original_labels_test": ranking_metrics(y[te], sc[te])["AUROC_PU"]})
        print(rows[-1], flush=True)
    # Reliable-unlabeled sensitivity: drop bottom-decile unlabeled from training
    unl = np.where(y[tr] == 0)[0]
    thr = np.quantile(base_scores[tr][unl], 0.10)
    keep = np.array([i for i in tr if y[i] == 1 or base_scores[i] > thr])
    rf2 = make_baselines(42)["random_forest"]; rf2.fit(X[keep], y[keep])
    sc2 = rf2.predict_proba(X)[:, 1]
    rows.append({"label_definition": "drop_bottom10pct_unlabeled", "n_positive": int(y.sum()),
                 "spearman_vs_original_scores": float(spearmanr(base_scores, sc2).statistic),
                 "AUROC_PU_on_original_labels_test": ranking_metrics(y[te], sc2[te])["AUROC_PU"]})
    print(rows[-1], flush=True)
    pd.DataFrame(rows).to_csv(OUT/"pu_label_sensitivity.csv", index=False)
    phase_done(t, "PU analysis complete")
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
