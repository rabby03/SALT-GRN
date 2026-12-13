"""Differential expression for GSE79043 (microarray, log2 processed signal).

Method: per-gene cell-means factorial model (genotype x treatment, 16 cells).
Per-gene residual variances are moderated by empirical-Bayes-style shrinkage
toward the genome-wide median variance (s2_tilde = (d*s2 + d0*s0^2)/(d+d0),
d0=6 prior df, stated approximation to limma's squeezeVar) - necessary because
per-genotype n=3 Welch tests have essentially no BH power (verified: 0-1 FDR
genes/genotype unmoderated despite dozens of p<0.001). Contrasts:
per-genotype salt-vs-control, Pokkali-vs-Nipponbare (extreme pair, provenance-tagged),
genotype-blocked pooled salt effect (OLS), genotype x treatment interaction screen.
BH-FDR throughout. n=3/group caveat carried downstream.
"""
import numpy as np
import pandas as pd
from scipy import stats
from utils import bh_fdr

PRIOR_DF = 6.0

def _moderated_variance(expr, cells):
    """cells: array of cell labels per sample. Returns (s2_tilde, df_total)."""
    resid = expr.copy().astype(float)
    d_total = 0
    for c in np.unique(cells):
        idx = np.where(cells == c)[0]
        resid[:, idx] -= np.nanmean(expr[:, idx], axis=1, keepdims=True)
        d_total += max(len(idx) - 1, 0)
    with np.errstate(all="ignore"):
        d = max(d_total, 1)
        s2 = np.nansum(resid**2, axis=1) / d
    s0 = float(np.nanmedian(s2))
    s2_tilde = (d * s2 + PRIOR_DF * s0) / (d + PRIOR_DF)
    return s2_tilde, d + PRIOR_DF

def _contrast(expr, idx_a, idx_b, s2_tilde, df_total):
    a, b = expr[:, idx_a], expr[:, idx_b]
    lfc = np.nanmean(a, axis=1) - np.nanmean(b, axis=1)
    se = np.sqrt(s2_tilde * (1.0 / len(idx_a) + 1.0 / len(idx_b)))
    with np.errstate(all="ignore"):
        t = lfc / np.maximum(se, 1e-300)
        p = 2 * stats.t.sf(np.abs(t), df_total)
    return lfc, se, p

def _frame(genes, lfc, se, p, label, direction_ref):
    q = bh_fdr(p)
    return pd.DataFrame({
        "gene_id": genes, "log2fc": lfc, "std_error": se, "p_value": p, "adj_p_value": q,
        "comparison": label,
        "direction": np.where(lfc > 0, "up_" + direction_ref, "down_" + direction_ref),
        "significant_fdr05": q < 0.05,
    })

def run_all_comparisons(gene_df, sample_meta):
    genes = gene_df.index.values
    expr = gene_df.values.astype(float)
    colnames = list(gene_df.columns)
    meta = sample_meta.set_index("geo_accession").loc[colnames].reset_index()
    cells = (meta.genotype + "|" + meta.treatment).values
    s2_tilde, df_total = _moderated_variance(expr, cells)
    out = []
    for geno, sub in meta.groupby("genotype"):
        salt = [colnames.index(g) for g in sub.loc[sub.treatment == "salt", "geo_accession"]]
        ctrl = [colnames.index(g) for g in sub.loc[sub.treatment == "control", "geo_accession"]]
        if len(salt) >= 2 and len(ctrl) >= 2:
            lfc, se, p = _contrast(expr, salt, ctrl, s2_tilde, df_total)
            d = _frame(genes, lfc, se, p, f"{geno}: salt_vs_control", "in_salt")
            d["genotype"] = geno
            out.append(d)
    def idx(geno, trt):
        return [colnames.index(g) for g in meta.loc[(meta.genotype == geno) & (meta.treatment == trt), "geo_accession"]]
    for trt in ["salt", "control"]:
        a, b = idx("Pokkali", trt), idx("Nipponbare", trt)
        if a and b:
            lfc, se, p = _contrast(expr, a, b, s2_tilde, df_total)
            d = _frame(genes, lfc, se, p, f"Pokkali_vs_Nipponbare_{trt}", "in_Pokkali")
            d["genotype"] = "Pokkali_vs_Nipponbare"; out.append(d)
    # pooled genotype-blocked salt effect (OLS per gene: expr ~ genotype dummies + treatment)
    pooled = _pooled_effect(expr, meta, genes, s2_tilde, df_total)
    if pooled is not None: out.append(pooled)
    inter = _interaction(gene_df, meta)
    if inter is not None: out.append(inter)
    de = pd.concat(out, ignore_index=True)
    de["dataset_accession"] = "GSE79043"; de["tissue"] = "whole seedling"
    de.attrs["method"] = "moderated t (variance shrinkage d0=6 toward median), BH-FDR"
    return de

def _pooled_effect(expr, meta, genes, s2_tilde, df_total):
    genos = sorted(meta.genotype.unique())
    treat = (meta.treatment == "salt").astype(float).values
    cols = [np.ones(len(meta)), treat]
    for g in genos[1:]:
        cols.append((meta.genotype == g).astype(float).values)
    X = np.column_stack(cols)
    XtX_inv = np.linalg.pinv(X.T @ X)
    beta = XtX_inv @ X.T @ expr.T
    b = beta[1]; se = np.sqrt(s2_tilde * XtX_inv[1, 1])
    with np.errstate(all="ignore"):
        p = 2 * stats.t.sf(np.abs(b / np.maximum(se, 1e-300)), df_total)
    d = _frame(genes, b, se, p, "all_genotypes_pooled: salt_vs_control", "in_salt")
    d["genotype"] = "all"; return d

def _interaction(gene_df, meta):
    try:
        genos = sorted(meta.genotype.unique())
        treat = (meta.treatment == "salt").astype(float).values
        cols = [np.ones(len(meta)), treat]; names = ["int", "treat"]
        for g in genos[1:]:
            cols.append((meta.genotype == g).astype(float).values); names.append(f"geno_{g}")
        for g in genos[1:]:
            cols.append((meta.genotype == g).astype(float).values * treat); names.append(f"inter_{g}")
        X = np.column_stack(cols); Y = gene_df.values.astype(float)
        XtX_inv = np.linalg.pinv(X.T @ X); beta = XtX_inv @ X.T @ Y.T
        resid = Y.T - X @ beta; dof = max(len(meta) - X.shape[1], 1)
        sigma2 = np.sum(resid**2, axis=0) / dof
        inter_idx = [i for i, n in enumerate(names) if n.startswith("inter_")]
        ts = np.abs(beta[inter_idx] / np.sqrt(np.outer(XtX_inv[inter_idx, inter_idx].diagonal(), sigma2) + 1e-300))
        p = 2 * stats.t.sf(ts.max(axis=0), dof)
        genes = gene_df.index.values; q = bh_fdr(p)
        return pd.DataFrame({"gene_id": genes, "log2fc": beta[names.index("treat")],
                             "std_error": np.sqrt(XtX_inv[names.index("treat"), names.index("treat")] * sigma2),
                             "p_value": p, "adj_p_value": q,
                             "comparison": "genotype_x_treatment_interaction", "direction": "interaction_screen",
                             "significant_fdr05": q < 0.05, "genotype": "all"})
    except Exception:
        return None

def summarize(de):
    return de.groupby("comparison")["significant_fdr05"].agg(["sum", "count"]).reset_index()

def conserved_genes(de, fdr=0.05):
    per = de[de.comparison.str.contains("salt_vs_control") & (de.genotype != "all")].copy()
    if per.empty: return pd.DataFrame(columns=["gene_id", "n_sig", "n_tested", "mean_lfc", "frac_up"])
    per["sig"] = per.adj_p_value < fdr
    g = per.groupby("gene_id").agg(n_sig=("sig", "sum"), n_tested=("sig", "count"),
                                   mean_lfc=("log2fc", "mean"),
                                   frac_up=("direction", lambda x: float((x.str.startswith("up")).mean()))).reset_index()
    thresh = np.maximum(2, g.n_tested // 2)
    g = g[g.n_sig >= thresh]
    return g.sort_values("n_sig", ascending=False)
