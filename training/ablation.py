"""Feature-group ablation (RF) - real implementation used for ablation_results."""
import numpy as np
from models.baselines import make_baselines
from training.evaluate import ranking_metrics
from paths.path_features import FEATURE_GROUPS

def feature_group_ablation(X, feature_names, y, tr_idx, te_idx, seed=42):
    rows = []
    for group, feats in FEATURE_GROUPS.items():
        Xa = X.copy()
        for f in feats:
            if f in feature_names: Xa[:, feature_names.index(f)] = 0.0
        rf = make_baselines(seed)["random_forest"]; rf.fit(Xa[tr_idx], y[tr_idx])
        s = rf.predict_proba(Xa)[:, 1]
        rows.append({"ablation": f"without_{group}", **ranking_metrics(y[te_idx], s[te_idx])})
    return rows
