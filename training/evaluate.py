"""Metrics. PU caveat: 'negatives' are UNLABELED, so AUROC/AUPRC measure
positive-vs-unlabeled discrimination, not true classification accuracy."""
import numpy as np
from sklearn.metrics import roc_auc_score, average_precision_score, precision_recall_fscore_support, balanced_accuracy_score

def ranking_metrics(y_true, scores, ks=(5, 10, 20, 50)):
    order = np.argsort(-np.asarray(scores)); y = np.asarray(y_true)[order]
    out = {}
    npos = int(np.sum(y_true))
    for k in ks:
        kk = min(k, len(y))
        out[f"P@{k}"] = float(y[:kk].mean()) if kk else 0.0
        out[f"recall@{k}"] = float(y[:kk].sum() / max(npos, 1))
    ranks = np.where(np.asarray(y_true)[order] == 1)[0]
    out["MRR"] = float(np.mean(1.0 / (ranks + 1))) if len(ranks) else 0.0
    # NDCG@K (binary relevance)
    for k in ks:
        kk = min(k, len(y))
        dcg = float(np.sum(y[:kk] / np.log2(np.arange(2, kk + 2))))
        ideal = float(np.sum(np.ones(min(kk, npos)) / np.log2(np.arange(2, min(kk, npos) + 2))))
        out[f"NDCG@{k}"] = dcg / ideal if ideal else 0.0
    try:
        out["AUROC_PU"] = float(roc_auc_score(y_true, scores))
        out["AUPRC_PU"] = float(average_precision_score(y_true, scores))
    except Exception:
        out["AUROC_PU"] = out["AUPRC_PU"] = float("nan")
    return out

def classify_metrics(y_true, y_pred):
    p, r, f1, _ = precision_recall_fscore_support(y_true, y_pred, average="binary", zero_division=0)
    try: ba = balanced_accuracy_score(y_true, y_pred)
    except Exception: ba = float("nan")
    return {"precision_PU": float(p), "recall_PU": float(r), "f1_PU": float(f1), "balanced_accuracy_PU": float(ba)}
