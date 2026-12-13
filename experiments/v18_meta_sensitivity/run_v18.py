"""v18: (1) random-effects (DerSimonian-Laird) meta-analysis across 10 cultivated cohorts
(6 discovery cultivated genotypes + 4 validation genotypes), per gene effect=log2FC, se=std_error;
(2) composite regulator-score weight sensitivity (top-20 overlap under alternative weightings);
(3) prevalence-normalised AUPRC lift for primary + exploratory models (reverse-excluded, saved csvs).
All from existing artifacts; no new data.
"""
import sys, json
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent))
import numpy as np, pandas as pd
from scipy.stats import norm
from utils import ROOT, phase, phase_done, write_json, bh_fdr

WILD = {"Oryza latifolia", "Oryza rufipogon"}

def dl_meta(Y, SE):
    """Y,SE: (G,K) arrays with NaN for missing. Returns pooled, se, p, tau2, k."""
    K = np.isfinite(Y).sum(1)
    W = np.where(np.isfinite(Y) & np.isfinite(SE) & (SE > 0), 1.0 / np.where(SE > 0, SE, np.nan) ** 2, 0.0)
    Y0 = np.where(np.isfinite(Y), Y, 0.0)
    sw = W.sum(1); sw2 = (W ** 2).sum(1)
    mu_fe = np.where(sw > 0, (W * Y0).sum(1) / np.where(sw > 0, sw, 1), np.nan)
    Q = (W * (Y0 - mu_fe[:, None]) ** 2).sum(1)
    denom = sw - np.where(sw > 0, sw2 / np.where(sw > 0, sw, 1), 0)
    tau2 = np.where(denom > 0, np.maximum(0.0, (Q - (K - 1)) / np.where(denom > 0, denom, 1)), 0.0)
    Ws = np.where(np.isfinite(Y) & np.isfinite(SE) & (SE > 0), 1.0 / (np.where(SE > 0, SE, np.nan) ** 2 + tau2[:, None]), 0.0)
    sws = Ws.sum(1)
    pooled = np.where(sws > 0, (Ws * Y0).sum(1) / np.where(sws > 0, sws, 1), np.nan)
    se_p = np.where(sws > 0, np.sqrt(1.0 / np.where(sws > 0, sws, 1)), np.nan)
    p = 2 * norm.sf(np.abs(pooled / se_p))
    return pooled, se_p, p, tau2, K

def main():
    t = phase("v18 meta-analysis + weight sensitivity + prevalence lift")
    out = ROOT/"experiments/v18_meta_sensitivity"; out.mkdir(parents=True, exist_ok=True)
    disc = pd.read_csv(ROOT/"data/processed/differential_expression.csv")
    val = pd.read_csv(ROOT/"reports/tables/gse331250_differential_expression.csv")
    dper = disc[disc.comparison.str.contains("salt_vs_control") & (disc.genotype != "all") & (~disc.genotype.isin(WILD))]
    cohorts = []  # (label, series log2fc indexed gene, series se)
    for geno, sub in dper.groupby("genotype"):
        cohorts.append((f"disc:{geno}", sub.set_index("gene_id")["log2fc"], sub.set_index("gene_id")["std_error"]))
    for geno, sub in val.groupby("genotype"):
        cohorts.append((f"val:{geno}", sub.set_index("gene_id")["log2fc"], sub.set_index("gene_id")["std_error"]))
    genes = sorted(set.intersection(*[set(c[1].index) for c in cohorts])) if cohorts else []
    # require genes present in all cohorts for clean DL (intersection)
    print(f"cohorts={len(cohorts)} genes in all cohorts={len(genes)}", flush=True)
    Y = np.column_stack([c[1].loc[genes].values.astype(float) for c in cohorts])
    SE = np.column_stack([c[2].loc[genes].values.astype(float) for c in cohorts])
    pooled, se_p, p, tau2, K = dl_meta(Y, SE)
    fdr = bh_fdr(np.where(np.isnan(p), 1.0, p))
    mdf = pd.DataFrame({"gene_id": genes, "meta_log2FC": pooled, "meta_SE": se_p, "meta_p": p, "meta_FDR_BH": fdr, "tau2": tau2, "k": K})
    mdf = mdf.sort_values("meta_p")
    mdf.to_csv(out/"cross_dataset_meta_analysis.csv", index=False)
    cand = ["Os01g0642200", "Os02g0612900", "Os08g0133100", "Os01g0759200"]
    msig = mdf[mdf.meta_FDR_BH < 0.05].reset_index(drop=True)
    cand_info = {}
    for g in cand:
        if g in set(mdf.gene_id):
            r = mdf[mdf.gene_id == g].iloc[0]
            rank_p = int(np.where(mdf.gene_id.values == g)[0][0]) + 1
            cand_info[g] = {"meta_log2FC": float(r.meta_log2FC), "meta_FDR": float(r.meta_FDR_BH), "rank_by_p_all": rank_p,
                            "n_meta_FDR05": int(len(msig)),
                            "frac_of_meta_sig_by_p": None}
    # correlation cultivated-only discovery mean vs validation mean (reviewer 5)
    disc_cult_mean = dper.groupby("gene_id")["log2fc"].mean()
    val_mean = val.groupby("gene_id")["log2fc"].mean()
    jj = disc_cult_mean.index.intersection(val_mean.index)
    from scipy.stats import pearsonr, spearmanr
    r_cult = float(pearsonr(disc_cult_mean.loc[jj], val_mean.loc[jj]).statistic)
    rho_cult = float(spearmanr(disc_cult_mean.loc[jj], val_mean.loc[jj]).statistic)
    # ---- composite weight sensitivity ----
    regs = pd.read_csv(ROOT/"reports/candidate_regulators/candidate_master_regulators.csv")
    def z(s):
        s = s.astype(float); return (s - s.mean()) / (s.std() if s.std() > 0 else 1)
    comp = {"consistency": z(regs.cross_genotype_consistency), "lfc": z(regs.mean_abs_log2fc_salt),
            "maxscore": z(regs.max_path_model_score.fillna(0)), "topdecile": z(regs.n_top_decile_paths),
            "kegg": z(regs.n_kegg_pathways), "tf": regs.is_tf_planttfdb.astype(float),
            "exp": regs.has_experimental_path.astype(float)}
    variants = {
        "original_weights": {"consistency": .25, "lfc": .15, "maxscore": .20, "topdecile": .15, "kegg": .10, "tf": .10, "exp": .05},
        "equal_weights": {k: 1/7 for k in comp},
        "DE_only": {"consistency": .5, "lfc": .5, "maxscore": 0, "topdecile": 0, "kegg": 0, "tf": 0, "exp": 0},
        "path_only": {"consistency": 0, "lfc": 0, "maxscore": .5, "topdecile": .3, "kegg": .1, "tf": .05, "exp": .05},
        "no_DE_renormalised": {"consistency": 0, "lfc": 0, "maxscore": .333, "topdecile": .25, "kegg": .167, "tf": .167, "exp": .083}}
    orig_top20 = set(regs.sort_values("regulator_score", ascending=False).head(20).gene_id) if "regulator_score" in regs.columns else set(regs.head(20).gene_id)
    sens = {}
    for name, w in variants.items():
        score = sum(w[k] * comp[k] for k in comp)
        order = regs.assign(score=score).sort_values("score", ascending=False)
        top20 = order.head(20).gene_id.tolist()
        sens[name] = {"top20_overlap_with_original": int(len(set(top20) & orig_top20)),
                      "tier1_ranks": {g: (int(np.where(order.gene_id.values == g)[0][0]) + 1 if g in set(order.gene_id) else None) for g in cand[:3]}}
    # ---- prevalence-normalised AUPRC lift ----
    lift_files = {"hetero_rgcn_trees": ROOT/"experiments/v10_replication_null/reverse_excluded_6split.csv",
                  "hgt_perrel": ROOT/"experiments/v11_hgt/hgt_6split_results.csv",
                  "hgt_joint": ROOT/"experiments/v12_hgt_attention/hgt_joint_6split_results.csv",
                  "ggnn": ROOT/"experiments/v13_ggnn/ggnn_6split_results.csv"}
    lift = {}
    for key, fp in lift_files.items():
        d = pd.read_csv(fp); d = d[d.protocol.str.contains("reverse")]
        d = d.assign(prev=d.n_pos / d.n_test, lift=(d.AUPRC_PU - d.n_pos / d.n_test) / (1 - d.n_pos / d.n_test))
        lift[key] = {m: [float(g.lift.mean()), float(g.lift.std())] for m, g in d.groupby("model")}
    summ = {"meta": {"n_genes_all_cohorts": len(genes), "n_cohorts": len(cohorts), "cohorts": [c[0] for c in cohorts],
                      "n_meta_FDR05": int(len(msig)), "candidates": cand_info,
                      "cultivated_only_discovery_vs_validation_pearson_r": r_cult, "spearman_rho": rho_cult},
            "weight_sensitivity": sens, "prevalence_normalised_AUPRC_lift_mean_sd": lift,
            "note": "DL random-effects meta across 6 cultivated discovery + 4 validation cohorts (genes present in all). Lift=(AUPRC-prev)/(1-prev) per split, reverse-excluded."}
    write_json(summ, "experiments/v18_meta_sensitivity/summary.json")
    print(json.dumps(summ, indent=1)[:4500], flush=True)
    phase_done(t, "v18 analyses complete")
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
