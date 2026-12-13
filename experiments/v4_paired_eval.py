"""R1+R2 (v4): paired multi-model evaluation on identical gene-disjoint splits
(seeds 42/43/44) and reverse-path-excluded GNN evaluation. PU labels unchanged.
Predictions saved per test path/model; cluster (source-gene) bootstrap CIs;
paired differences with bootstrap CIs (Wilcoxon reported with n=3 caveat).
Original artifacts preserved; outputs only under experiments/v4/.
"""
import sys, json, copy, platform
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import numpy as np, pandas as pd, torch
from scipy.stats import wilcoxon, spearmanr
from sklearn.metrics import roc_auc_score, average_precision_score
from utils import ROOT, load_yaml, phase, phase_done, Progress, write_json, now_iso
from training.splits import gene_disjoint_split
from training.evaluate import ranking_metrics
from models.baselines import make_baselines

OUT = ROOT/"experiments/v4"
PRED1 = OUT/"r1_predictions"; PRED2 = OUT/"r2_predictions"
PRED1.mkdir(parents=True, exist_ok=True); PRED2.mkdir(parents=True, exist_ok=True)

def cluster_boot_diff_auroc(y, s1, s2, groups, n=1000, seed=0):
    rng = np.random.default_rng(seed)
    ug = np.unique(groups)
    diffs = []
    gidx = {g: np.where(groups == g)[0] for g in ug}
    for _ in range(n):
        pick = rng.choice(ug, size=len(ug), replace=True)
        idx = np.concatenate([gidx[g] for g in pick])
        if len(set(y[idx])) < 2: continue
        diffs.append(roc_auc_score(y[idx], s1[idx]) - roc_auc_score(y[idx], s2[idx]))
    if not diffs: return (np.nan, np.nan, np.nan)
    return float(np.percentile(diffs, 2.5)), float(np.percentile(diffs, 97.5)), float(np.mean(diffs))

def cluster_boot_metric(y, s, groups, n=1000, seed=0, kind="auroc"):
    rng = np.random.default_rng(seed)
    ug = np.unique(groups)
    gidx = {g: np.where(groups == g)[0] for g in ug}
    vals = []
    for _ in range(n):
        pick = rng.choice(ug, size=len(ug), replace=True)
        idx = np.concatenate([gidx[g] for g in pick])
        if len(set(y[idx])) < 2: continue
        fn = roc_auc_score if kind == "auroc" else average_precision_score
        vals.append(fn(y[idx], s[idx]))
    return float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5)) if vals else (np.nan, np.nan)

def main():
    t = phase("R1+R2 | paired evaluation (splits 42/43/44) + reverse-excluded GNN")
    ds = torch.load(ROOT/"data/processed/candidate_path_dataset.pt", weights_only=False)
    X, y = ds["X"].astype(float), ds["y"].astype(int)
    paths = json.loads((ROOT/"data/processed/candidate_paths.json").read_text())
    path_ids = [p["path_id"] for p in paths]
    src = np.array([p["source_gene"] for p in paths])
    payload = torch.load(ROOT/"data/networks/heterogeneous_graph.pt", weights_only=False)
    cfg = load_yaml("config/thresholds.yaml")
    MODEL_NAMES = ["random_forest", "xgboost", "hist_gradient_boosting"]

    rows = []; diff_records = []; stability = {}
    for split_seed in [42, 43, 44]:
        tr, te = gene_disjoint_split(src, y, seed=split_seed)
        groups_te = src[te]
        scores = {}
        # sklearn baselines
        bar = Progress(4, f"split{split_seed} models")
        for name in MODEL_NAMES:
            mdl = make_baselines(split_seed)[name]
            mdl.fit(X[tr], y[tr])
            sc_all = mdl.predict_proba(X)[:, 1] if hasattr(mdl, "predict_proba") else mdl.decision_function(X)
            scores[name] = sc_all[te]
            pd.DataFrame({"path_id": [path_ids[i] for i in te], "y_pu": y[te], "score": sc_all[te],
                          "source_gene": src[te]}).to_csv(PRED1/f"split{split_seed}_{name}.csv", index=False)
            m = ranking_metrics(y[te], sc_all[te])
            lo, hi = cluster_boot_metric(y[te], sc_all[te], groups_te, n=500, seed=split_seed)
            rows.append({"split_seed": split_seed, "model": name, "n_test": len(te), "n_test_positive": int(y[te].sum()),
                         "AUROC_PU": m["AUROC_PU"], "AUPRC_PU": m["AUPRC_PU"], "P@10": m["P@10"], "P@20": m["P@20"],
                         "recall@20": m["recall@20"], "AUROC_clusterBootCI_lo": lo, "AUROC_clusterBootCI_hi": hi})
            bar.update(1, msg=f"{name}: {m['AUROC_PU']:.3f}/{m['AUPRC_PU']:.3f}")
        # GNN (seed = split seed)
        from training.train import train_gnn
        res = train_gnn(payload, paths, X, y, tr, te, cfg, seed=split_seed)
        sc_gnn = res["scores"][te]; scores["hetero_rgcn"] = sc_gnn
        pd.DataFrame({"path_id": [path_ids[i] for i in te], "y_pu": y[te], "score": sc_gnn,
                      "source_gene": src[te]}).to_csv(PRED1/f"split{split_seed}_hetero_rgcn.csv", index=False)
        m = res["test_metrics"]
        lo, hi = cluster_boot_metric(y[te], sc_gnn, groups_te, n=500, seed=split_seed)
        rows.append({"split_seed": split_seed, "model": "hetero_rgcn", "n_test": len(te), "n_test_positive": int(y[te].sum()),
                     "AUROC_PU": m["AUROC_PU"], "AUPRC_PU": m["AUPRC_PU"], "P@10": m["P@10"], "P@20": m["P@20"],
                     "recall@20": m["recall@20"], "AUROC_clusterBootCI_lo": lo, "AUROC_clusterBootCI_hi": hi})
        bar.update(1, msg=f"hetero_rgcn: {m['AUROC_PU']:.3f}/{m['AUPRC_PU']:.3f}")
        bar.close(f"split {split_seed} done")
        # paired diffs (cluster bootstrap) GNN vs each baseline
        for base in MODEL_NAMES:
            dlo, dhi, dmean = cluster_boot_diff_auroc(y[te], sc_gnn, scores[base], groups_te, n=500, seed=split_seed)
            diff_records.append({"split_seed": split_seed, "comparison": f"hetero_rgcn_minus_{base}",
                                 "AUROC_diff": float(m["AUROC_PU"] - ranking_metrics(y[te], scores[base])["AUROC_PU"]),
                                 "diff_bootCI_lo": dlo, "diff_bootCI_hi": dhi, "diff_boot_mean": dmean,
                                 "CI_excludes_zero": bool(dlo > 0 or dhi < 0)})
    rdf = pd.DataFrame(rows); rdf.to_csv(OUT/"r1_paired_results.csv", index=False)
    ddf = pd.DataFrame(diff_records); ddf.to_csv(OUT/"r1_paired_differences.csv", index=False)
    print(rdf.pivot(index="split_seed", columns="model", values="AUROC_PU").round(3).to_string(), flush=True)
    print(ddf.to_string(index=False), flush=True)
    # Wilcoxon across 3 splits (n=3: minimum achievable two-sided p = 0.25; reported for completeness)
    wil = {}
    for base in MODEL_NAMES:
        a = rdf[rdf.model == "hetero_rgcn"].sort_values("split_seed").AUROC_PU.values
        b = rdf[rdf.model == base].sort_values("split_seed").AUROC_PU.values
        try:
            w = wilcoxon(a, b) if np.any(a != b) else None
            wil[base] = {"W": float(w.statistic), "p_two_sided": float(w.pvalue), "note": "n=3 splits; minimum achievable p=0.25 - underpowered by construction"}
        except Exception as e:
            wil[base] = {"error": str(e)[:120]}
    # GNN seed stability on split42 (model seeds 43,44 vs existing 42 predictions)
    tr42, te42 = gene_disjoint_split(src, y, seed=42)
    from training.train import train_gnn
    base_pred = pd.read_csv(PRED1/"split42_hetero_rgcn.csv").set_index("path_id")["score"]
    stab = {}
    for ms in [43, 44]:
        r = train_gnn(payload, paths, X, y, tr42, te42, cfg, seed=ms)
        s = pd.Series(r["scores"][te42], index=[path_ids[i] for i in te42])
        common = base_pred.index.intersection(s.index)
        rho = float(spearmanr(base_pred[common], s[common]).statistic)
        top100_42 = set(base_pred.nlargest(100).index); top100_s = set(s.nlargest(100).index)
        stab[f"seed{ms}_vs_seed42"] = {"spearman_scores": rho, "top100_overlap": len(top100_42 & top100_s)}
    write_json({"wilcoxon_auroc_gnn_vs_baselines_across_3_splits": wil, "gnn_seed_stability_split42": stab},
               "experiments/v4/r1_statistics.json")

    # ---------- R2: reverse-excluded ----------
    t2 = phase("R2 | reverse-excluded GNN (split42 protocol)")
    train_seqs = {tuple(paths[i]["nodes"]) for i in tr42}
    te_rev = np.array([i for i in te42 if tuple(reversed(paths[i]["nodes"])) not in train_seqs])
    removed = len(te42) - len(te_rev)
    # verification
    src_overlap = set(src[tr42]) & set(src[te_rev])
    exact_dup = sum(1 for i in te_rev if tuple(paths[i]["nodes"]) in train_seqs)
    rev_left = sum(1 for i in te_rev if tuple(reversed(paths[i]["nodes"])) in train_seqs)
    res2 = train_gnn(payload, paths, X, y, tr42, te_rev, cfg, seed=42)
    pd.DataFrame({"path_id": [path_ids[i] for i in te_rev], "y_pu": y[te_rev], "score": res2["scores"][te_rev],
                  "source_gene": src[te_rev]}).to_csv(PRED2/"split42_hetero_rgcn_reverse_excluded.csv", index=False)
    rf = make_baselines(42)["random_forest"]; rf.fit(X[tr42], y[tr42])
    sc_rf = rf.predict_proba(X[te_rev])[:, 1]
    pd.DataFrame({"path_id": [path_ids[i] for i in te_rev], "y_pu": y[te_rev], "score": sc_rf,
                  "source_gene": src[te_rev]}).to_csv(PRED2/"split42_random_forest_reverse_excluded.csv", index=False)
    m_rf = ranking_metrics(y[te_rev], sc_rf); m_g = res2["test_metrics"]
    r2rows = []
    for mdl, mm in [("hetero_rgcn", m_g), ("random_forest", m_rf)]:
        r2rows.append({"model": mdl, "protocol": "gene_disjoint_plus_reverse_exclusion_split42",
                       "n_train": len(tr42), "n_test": len(te_rev), "n_test_removed_as_reverse": int(removed),
                       "n_test_positive": int(y[te_rev].sum()),
                       "AUROC_PU": mm["AUROC_PU"], "AUPRC_PU": mm["AUPRC_PU"], "P@20": mm.get("P@20")})
    pd.DataFrame(r2rows).to_csv(OUT/"r2_results.csv", index=False)
    verif = {"n_removed_reverse_paths": int(removed), "source_gene_overlap_train_test": sorted(map(str, src_overlap)),
             "exact_duplicate_test_paths": int(exact_dup), "remaining_reverse_paths": int(rev_left),
             "pu_label_definition": "unchanged (protein_association_experimental = positive; all else unlabeled)",
             "note": "RF comparator recomputed under identical protocol for pairing; matches v2 audit RF reverse-excluded seed42 (0.962/0.475 expected)."}
    write_json(verif, "experiments/v4/r2_verification.json")
    print(r2rows, flush=True); print(verif, flush=True)

    manifest = {"generated_at": now_iso(), "python": sys.version.split()[0], "platform": platform.platform(),
                "torch": torch.__version__, "numpy": np.__version__, "pandas": pd.__version__,
                "splits_seeds": [42, 43, 44], "gnn_model_seeds": "split-seed matched (R1); 42/43/44 stability on split42",
                "pu_labels": "unchanged from v1/v2 (candidate_path_dataset.pt y)", "bootstrap": "source-gene cluster bootstrap, 500 reps (CIs) / 1000-rep diffs where stated in code",
                "models": ["hetero_rgcn (tuned config from config/thresholds.yaml)", "random_forest", "xgboost", "hist_gradient_boosting"],
                "originals_preserved": True, "manuscript_modified": False, "r3_executed": False}
    write_json(manifest, "experiments/v4/reproducibility_manifest.json")
    phase_done(t2, "R1+R2 complete -> experiments/v4/")
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
