"""Cross-check of custom moderated-t DE against limma-style empirical Bayes (Smyth 2004 fitFDist).

R limma unavailable in this environment (conda-forge unreachable, verified 2026-12-13);
this is an independent Python reimplementation of limma's squeezeVar/fitFDist moment
estimator on the identical cell-means design and expression matrix. It is NOT R limma output.

Design: genotype x treatment cell means (16 cells, discovery GSE79043, 46 samples).
Residual df d = 46-16 = 30. fitFDist moments on log(s2):
  e = log(s2) - digamma(d/2) + log(d/2); trigamma(d0/2) = var(e) - trigamma(d/2); solve d0.
  s0^2 = exp(mean(e) + digamma(d0/2) - log(d0/2)).
Posterior variance s2_tilde = (d0*s0^2 + d*s2)/(d0+d), df_total = d+d0 (as in limma eBayes).
Contrasts reuse preprocessing.differential_expression._contrast/_pooled_effect with the
limma-style s2_tilde, so only the variance-moderation estimator differs from the manuscript.
"""
import sys, json
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent))
import numpy as np, pandas as pd
from scipy import stats
from scipy.special import digamma, polygamma
from scipy.optimize import brentq
from utils import ROOT, phase, phase_done, bh_fdr, write_json
from preprocessing.differential_expression import _contrast, _pooled_effect, _moderated_variance

def trigamma(x): return polygamma(1, x)

def fit_fdist(s2, d):
    ok = np.isfinite(s2) & (s2 > 0)
    z = np.log(s2[ok])
    e = z - digamma(d/2.0) + np.log(d/2.0)
    emean = float(np.mean(e))
    evar = float(np.var(e, ddof=1) - trigamma(d/2.0))
    if evar <= 0:
        return float("inf"), float(np.exp(emean))
    # solve trigamma(d0/2) = evar
    f = lambda x: trigamma(x) - evar
    lo, hi = 1e-6, 1.0
    while f(hi) > 0 and hi < 1e7: hi *= 2
    x = brentq(f, lo, hi)
    d0 = float(2*x)
    s0sq = float(np.exp(emean + digamma(x) - np.log(x)))
    return d0, s0sq

def main():
    t = phase("v8 limma-style eBayes cross-check (Smyth2004 fitFDist reimplementation)")
    out = ROOT/"experiments/v8_limma_comparison"; out.mkdir(parents=True, exist_ok=True)
    expr_df = pd.read_csv(ROOT/"data/processed/gene_expression_matrix.csv", index_col=0)
    meta_all = pd.read_csv(ROOT/"data/processed/sample_metadata.csv")
    meta = meta_all.set_index("geo_accession").loc[list(expr_df.columns)].reset_index()
    expr = expr_df.values.astype(float); genes = expr_df.index.values
    cells = (meta.genotype + "|" + meta.treatment).values
    # residual s2 under cell-means (same as manuscript _moderated_variance internals)
    resid = expr.copy(); d_total = 0
    for c in np.unique(cells):
        idx = np.where(cells == c)[0]
        resid[:, idx] -= np.nanmean(expr[:, idx], axis=1, keepdims=True)
        d_total += max(len(idx)-1, 0)
    d = float(max(d_total, 1))
    with np.errstate(all="ignore"):
        s2 = np.nansum(resid**2, axis=1) / d
    d0, s0sq = fit_fdist(s2, d)
    if np.isinf(d0):
        s2_tilde = np.full_like(s2, s0sq); df_total = d + 1e6
    else:
        s2_tilde = (d0*s0sq + d*s2) / (d0 + d); df_total = d + d0
    print(f"fitFDist: residual df d={d}, estimated prior df d0={d0:.3f}, s0^2={s0sq:.5f}", flush=True)
    # pooled contrast (limma-style)
    pooled_lim = _pooled_effect(expr, meta, genes, s2_tilde, df_total)
    # per-genotype contrasts for candidates
    rows = []
    colnames = list(expr_df.columns)
    for geno, sub in meta.groupby("genotype"):
        salt = [colnames.index(g) for g in sub.loc[sub.treatment=="salt","geo_accession"]]
        ctrl = [colnames.index(g) for g in sub.loc[sub.treatment=="control","geo_accession"]]
        if len(salt)>=2 and len(ctrl)>=2:
            lfc, se, p = _contrast(expr, salt, ctrl, s2_tilde, df_total)
            q = bh_fdr(p)
            rows.append(pd.DataFrame({"gene_id":genes,"log2fc":lfc,"p_value":p,"adj_p_value":q,"genotype":geno}))
    per_lim = pd.concat(rows, ignore_index=True)
    pooled_lim.to_csv(out/"limma_style_pooled_de.csv", index=False)
    per_lim.to_csv(out/"limma_style_per_genotype_de.csv", index=False)
    # manuscript results
    de = pd.read_csv(ROOT/"data/processed/differential_expression.csv")
    man_pool = de[de.comparison=="all_genotypes_pooled: salt_vs_control"].set_index("gene_id")
    lim_pool = pooled_lim.set_index("gene_id")
    common = man_pool.index.intersection(lim_pool.index)
    n_man = int((man_pool.loc[common,"adj_p_value"]<0.05).sum()); n_lim = int((lim_pool.loc[common,"adj_p_value"]<0.05).sum())
    both = set(man_pool.index[(man_pool.adj_p_value<0.05)&man_pool.index.isin(common)]) & set(lim_pool.index[(lim_pool.adj_p_value<0.05)&lim_pool.index.isin(common)])
    cor_t = float(np.corrcoef(-np.log10(man_pool.loc[common,"p_value"].clip(lower=1e-300)),
                              -np.log10(lim_pool.loc[common,"p_value"].clip(lower=1e-300)))[0,1])
    cand = ["Os01g0642200","Os02g0612900","Os08g0133100","Os01g0759200"]
    cand_rows = []
    man_per = de[de.comparison.str.contains("salt_vs_control") & (de.genotype!="all")]
    for g in cand:
        cand_rows.append({"gene_id":g,
            "manuscript_pooled_log2FC": float(man_pool.loc[g,"log2fc"]), "manuscript_pooled_FDR": float(man_pool.loc[g,"adj_p_value"]),
            "limma_style_pooled_log2FC": float(lim_pool.loc[g,"log2fc"]), "limma_style_pooled_FDR": float(lim_pool.loc[g,"adj_p_value"]),
            "manuscript_discovery_genotypes_FDR05": int(len(man_per[(man_per.gene_id==g)&(man_per.adj_p_value<0.05)])),
            })
    pd.DataFrame(cand_rows).to_csv(out/"candidate_comparison.csv", index=False)
    summ = {"method": "Python reimplementation of limma fitFDist/squeezeVar (Smyth 2004); R limma unavailable (conda-forge unreachable)",
            "residual_df": d, "estimated_prior_df_d0": None if np.isinf(d0) else d0, "s0_squared": s0sq,
            "n_genes_common": int(len(common)),
            "n_pooled_FDR05_manuscript_d0eq6_median": n_man,
            "n_pooled_FDR05_limma_style_fitFDist": n_lim,
            "n_overlap_FDR05": int(len(both)),
            "pearson_neglog10p_manuscript_vs_limma_style": cor_t,
            "note": "Same expression matrix, cell-means design and contrasts; only variance moderation estimator differs (fixed d0=6 toward median vs estimated d0 toward s0^2)."}
    write_json(summ, "experiments/v8_limma_comparison/summary.json")
    print(json.dumps(summ, indent=1), flush=True)
    print(pd.DataFrame(cand_rows).to_string(), flush=True)
    phase_done(t, "limma-style cross-check complete")
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
