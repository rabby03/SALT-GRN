"""Stages 2-3 (v6 cycle): cultivated-only meta-analysis, PU entanglement ranking stability,
leakage compile. Existing artifacts only; no new model architectures; PU labels unchanged."""
import sys, json
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import numpy as np, pandas as pd, torch
from scipy.stats import spearmanr, chi2
from utils import ROOT, phase, phase_done, Progress, write_json

OUT = ROOT/"experiments/v6"
for d in ["cultivated_only", "label_entanglement", "leakage_audit", "independent_replication", "candidate_prioritization", "causal_audit", "final_audit"]:
    (OUT/d).mkdir(parents=True, exist_ok=True)

def meta_ivw(rows):
    """Fixed-effect inverse-variance meta-analysis from per-genotype log2FC + SE."""
    lfc = np.array([r.log2fc for r in rows]); se = np.array([r.std_error for r in rows], dtype=float)
    se = np.where((se <= 0) | ~np.isfinite(se), np.nanmedian(se[np.isfinite(se) & (se > 0)]) if np.any(np.isfinite(se) & (se > 0)) else 1.0, se)
    w = 1.0 / se**2
    pooled = float(np.sum(w * lfc) / np.sum(w)); se_p = float(np.sqrt(1.0 / np.sum(w)))
    z = pooled / se_p
    from scipy.stats import norm
    p = float(2 * norm.sf(abs(z)))
    Q = float(np.sum(w * (lfc - pooled)**2)); dfree = len(rows) - 1
    I2 = float(max(0.0, (Q - dfree) / Q * 100)) if Q > 0 else 0.0
    return pooled, se_p, p, Q, dfree, I2

def main():
    t = phase("v6 Stage2-3 | cultivated meta-analysis + entanglement stability + leakage compile")
    de = pd.read_csv(ROOT/"data/processed/differential_expression.csv")
    per = de[de.comparison.str.contains("salt_vs_control") & (de.genotype != "all")]
    WILD = {"Oryza latifolia", "Oryza rufipogon"}
    # --- Stage 2: meta-analysis all-genotype and cultivated-only ---
    cult = per[~per.genotype.isin(WILD)]
    rows = []
    for g, sub in cult.groupby("gene_id"):
        if len(sub) < 3: continue
        pooled, se_p, p, Q, dfree, I2 = meta_ivw(list(sub.itertuples()))
        from utils import bh_fdr
        rows.append({"gene_id": g, "meta_log2FC_cultivated": pooled, "meta_SE": se_p, "meta_p": p,
                     "Q": Q, "df": dfree, "I2_percent": I2, "n_genotypes": len(sub),
                     "direction_consistent": bool(np.all(np.sign(sub.log2fc) == np.sign(pooled)))})
    mdf = pd.DataFrame(rows)
    from utils import bh_fdr
    mdf["meta_FDR_BH"] = bh_fdr(mdf.meta_p.values)
    mdf.to_csv(OUT/"cultivated_only/meta_analysis_results.csv", index=False)
    # per-genotype effect sizes (cultivated) for candidates + all genes file
    eff = per.copy()
    eff.to_csv(OUT/"cultivated_only/genotype_effect_sizes.csv", index=False)
    cand = ["Os01g0642200", "Os02g0612900", "Os08g0133100", "Os01g0759200"]
    stab = []
    cult_pooled = pd.read_csv(ROOT/"experiments/v7/results/cultivated_only_pooled_de.csv").set_index("gene_id") if (ROOT/"experiments/v7/results/cultivated_only_pooled_de.csv").exists() else None
    for g in cand:
        sub_c = cult[cult.gene_id == g]; sub_a = per[per.gene_id == g]
        _, _, _, Qc, dfc, I2c = meta_ivw(list(sub_c.itertuples())) if len(sub_c) >= 2 else (np.nan,)*6
        _, _, _, Qa, dfa, I2a = meta_ivw(list(sub_a.itertuples())) if len(sub_a) >= 2 else (np.nan,)*6
        stab.append({"gene_id": g,
                     "cultivated_meta_log2FC": float(mdf.loc[mdf.gene_id == g, "meta_log2FC_cultivated"].iloc[0]) if g in set(mdf.gene_id) else np.nan,
                     "cultivated_meta_FDR": float(mdf.loc[mdf.gene_id == g, "meta_FDR_BH"].iloc[0]) if g in set(mdf.gene_id) else np.nan,
                     "heterogeneity_I2_cultivated_pct": I2c, "Q_cultivated": Qc,
                     "heterogeneity_I2_all_pct": I2a,
                     "cultivated_pooled_log2FC_v7": float(cult_pooled.loc[g, "log2fc"]) if cult_pooled is not None and g in cult_pooled.index else np.nan,
                     "cultivated_pooled_FDR_v7": float(cult_pooled.loc[g, "adj_p_value"]) if cult_pooled is not None and g in cult_pooled.index else np.nan,
                     "direction_all_genotypes": ";".join(f"{r.genotype}:{r.log2fc:+.2f}" for r in sub_a.itertuples())})
    pd.DataFrame(stab).to_csv(OUT/"cultivated_only/candidate_stability.csv", index=False)
    het = {"n_genes_meta_cultivated": int(len(mdf)), "n_meta_FDR05_cultivated": int((mdf.meta_FDR_BH < 0.05).sum()),
           "median_I2_cultivated_pct": float(mdf.I2_percent.median()),
           "note": "Fixed-effect IVW meta-analysis of per-genotype moderated-t log2FC/SE (cultivated genotypes only, n=6). n=3/group per genotype; heterogeneity estimates are descriptive with wide uncertainty. Cultivated-only pooled moderated-t (v7) gave 0 FDR genes; IVW meta-analysis is a second, complementary estimator - both reported, neither replaces the other."}
    write_json(het, "experiments/v6/cultivated_only/heterogeneity_results.json")
    print(het, flush=True)

    # --- Stage 3: entanglement ranking stability (RF scores per config, split42) ---
    ds = torch.load(ROOT/"data/processed/candidate_path_dataset.pt", weights_only=False)
    X, y = ds["X"].astype(float), ds["y"].astype(int)
    from paths.path_features import ALL_FEATURES
    from training.splits import gene_disjoint_split
    from models.baselines import make_baselines
    paths = json.loads((ROOT/"data/processed/candidate_paths.json").read_text())
    src = np.array([p["source_gene"] for p in paths]); path_ids = [p["path_id"] for p in paths]
    fidx = {f: i for i, f in enumerate(ALL_FEATURES)}
    CONF = {
        "original": ALL_FEATURES,
        "minus_n_string_edges": [f for f in ALL_FEATURES if f != "n_string_edges"],
        "minus_direct_string": [f for f in ALL_FEATURES if f not in ("n_string_edges", "mean_edge_confidence")],
        "minus_label_defining": [f for f in ALL_FEATURES if f not in ("n_string_edges", "mean_edge_confidence", "fraction_directed_edges", "n_distinct_rel_types", "n_independent_evidence_sources")],
        "expression_only": ["source_abs_lfc", "target_abs_lfc", "min_neglog10_adj_p"],
        "expression_plus_coexpr": ["source_abs_lfc", "target_abs_lfc", "min_neglog10_adj_p", "mean_abs_corr_coexpr"],
    }
    tr, te = gene_disjoint_split(src, y, seed=42)
    scores_by_cfg = {}
    rows = []
    bar = Progress(len(CONF), "ranking stability configs (RF split42)")
    for name, feats in CONF.items():
        cols = [fidx[f] for f in feats]
        rf = make_baselines(42)["random_forest"]; rf.fit(X[tr][:, cols], y[tr])
        sc = rf.predict_proba(X[te][:, cols])[:, 1]
        scores_by_cfg[name] = sc
        from training.evaluate import ranking_metrics
        m = ranking_metrics(y[te], sc)
        rows.append({"config": name, "n_features": len(feats), "AUROC_PU": m["AUROC_PU"], "AUPRC_PU": m["AUPRC_PU"], "P@20": m["P@20"]})
        bar.update(1, msg=f"{name}: {m['AUROC_PU']:.3f}")
    bar.close("configs done")
    # stability vs original
    base = scores_by_cfg["original"]
    base_ids = [path_ids[i] for i in te]
    base_top = {k: set(np.array(base_ids)[np.argsort(-base)[:k]]) for k in [20, 50, 100]}
    stab_rows = []
    for name, sc in scores_by_cfg.items():
        rho = float(spearmanr(base, sc).statistic)
        entry = {"config": name, "spearman_vs_original": rho}
        for k in [20, 50, 100]:
            topk = set(np.array(base_ids)[np.argsort(-sc)[:k]])
            entry[f"top{k}_overlap_vs_original"] = len(topk & base_top[k])
        stab_rows.append(entry)
    pd.DataFrame(stab_rows).to_csv(OUT/"label_entanglement/rank_correlation.csv", index=False)
    pd.DataFrame(rows).to_csv(OUT/"label_entanglement/pu_ablation_results.csv", index=False)
    # candidate-level (source gene) rank stability: rank genes by max path score per config
    gene_rank_rows = []
    for name, sc in scores_by_cfg.items():
        s = pd.Series(sc, index=base_ids)
        gene_scores = {}
        for i, pid in enumerate(base_ids):
            g = paths[[p["path_id"] for p in paths].index(pid)]["source_gene"] if False else src[te][i]
            gene_scores[g] = max(gene_scores.get(g, -1), float(sc[i]))
        for g, v in gene_scores.items():
            gene_rank_rows.append({"config": name, "gene_id": g, "max_path_score": v})
    gr = pd.DataFrame(gene_rank_rows)
    piv = gr.pivot(index="gene_id", columns="config", values="max_path_score")
    piv.to_csv(OUT/"label_entanglement/candidate_ranking_stability.csv")
    print(piv.corr(method="spearman").round(3).to_string(), flush=True)
    phase_done(t, "stage2-3 analyses complete")
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
