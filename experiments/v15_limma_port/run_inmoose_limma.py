"""Real limma via validated Python port (inmoose 0.9.1) — cross-check of custom moderated-t DE.

Designs (identical expression matrix data/processed/gene_expression_matrix.csv):
  pooled:    X = [intercept, salt, genotype dummies (7)] -> salt coefficient (genotype-blocked)
  per-genotype: cell-means X (16 cells) + contrasts salt-control within each genotype.
eBayes default (trend=False, robust=False as inof limma defaults), BH via topTable.
Compares against manuscript custom estimator (d0=6 median prior) and v8 fitFDist reimplementation.
inmoose is a Python port of Bioconductor limma (not R itself); labelled as such.
"""
import sys, json, inspect
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent))
import numpy as np, pandas as pd
from utils import ROOT, phase, phase_done, write_json
import inmoose.limma as L

def main():
    t = phase("v15 inmoose limma port cross-check")
    out = ROOT/"experiments/v15_limma_port"; out.mkdir(parents=True, exist_ok=True)
    expr = pd.read_csv(ROOT/"data/processed/gene_expression_matrix.csv", index_col=0)
    meta = pd.read_csv(ROOT/"data/processed/sample_metadata.csv").set_index("geo_accession").loc[list(expr.columns)].reset_index()
    print("expr", expr.shape, "meta", len(meta), flush=True)
    lmFit = L.lmfit.lmFit
    eBayes = L.ebayes.eBayes
    topTable = L.toptable.topTable
    # contrasts module candidates
    cmod = L.contrasts
    print("contrasts module:", [x for x in dir(cmod) if not x.startswith("_")], flush=True)
    contrastsFit = getattr(cmod, "contrastsFit", None) or getattr(cmod, "contrasts_fit", None)
    # ---- pooled genotype-blocked design ----
    genos = sorted(meta.genotype.unique())
    treat = (meta.treatment == "salt").astype(float).values
    cols = [np.ones(len(meta)), treat]
    names = ["int", "salt"]
    for g in genos[1:]:
        cols.append((meta.genotype == g).astype(float).values); names.append(f"geno_{g}")
    Xp = pd.DataFrame(np.column_stack(cols), columns=names)
    fit_p = lmFit(expr, design=Xp.astype(float))
    fit_p = eBayes(fit_p)
    try:
        res_p = topTable(fit_p, coef="column1", number=np.inf, sort_by="P")
    except Exception:
        res_p = topTable(fit_p, coef=2, number=np.inf, sort_by="P")
    if isinstance(res_p, pd.DataFrame):
        pooled = res_p.copy()
    else:
        pooled = pd.DataFrame(res_p)
    pooled.to_csv(out/"inmoose_limma_pooled_de.csv")
    print("pooled cols:", list(pooled.columns), "rows:", len(pooled), flush=True)
    # ---- cell-means per-genotype contrasts ----
    cells = sorted((meta.genotype + "|" + meta.treatment).unique())
    Xc = np.zeros((len(meta), len(cells)))
    for j, c in enumerate(cells):
        Xc[(meta.genotype + "|" + meta.treatment).values == c, j] = 1.0
    fit_c = eBayes(lmFit(expr, design=Xc))
    per_rows = []
    man = pd.read_csv(ROOT/"data/processed/differential_expression.csv")
    cand = ["Os01g0642200", "Os02g0612900", "Os08g0133100", "Os01g0759200"]
    if contrastsFit is not None:
        for geno in genos:
            lab = np.zeros(len(cells))
            lab[cells.index(f"{geno}|salt")] = 1.0; lab[cells.index(f"{geno}|control")] = -1.0
            lab_df = pd.DataFrame({f"{geno}_salt_vs_control": lab}, index=list(fit_c.coefficients.columns))
            fit2 = contrastsFit(fit_c, lab_df)
            fit2 = eBayes(fit2)
            try: rr = topTable(fit2, coef=f"{geno}_salt_vs_control", number=np.inf, sort_by="P")
            except Exception: rr = topTable(fit2, number=np.inf, sort_by="P")
            rr = rr if isinstance(rr, pd.DataFrame) else pd.DataFrame(rr)
            rr = rr.copy(); rr["gene_id"] = rr.index; rr["genotype"] = geno; per_rows.append(rr)
        per = pd.concat(per_rows, ignore_index=True); per.to_csv(out/"inmoose_limma_per_genotype_de.csv", index=False)
    # ---- cell-means average contrast (matches manuscript variance model) ----
    lab_avg = np.zeros(len(cells))
    for c in cells: lab_avg[cells.index(c)] = (1/8 if c.endswith("salt") else -1/8)
    lab_df = pd.DataFrame({"avg_salt_vs_control": lab_avg}, index=list(fit_c.coefficients.columns))
    fit_avg = eBayes(contrastsFit(fit_c, lab_df))
    res_avg = topTable(fit_avg, coef="avg_salt_vs_control", number=np.inf, sort_by="P")
    res_avg.to_csv(out/"inmoose_limma_cellmeans_avg_de.csv")
    print("cellmeans-avg cols:", list(res_avg.columns), "nFDR:", int((res_avg["adj_pvalue"] < 0.05).sum()), flush=True)
    # ---- comparisons ----
    def getcol(df, *names):
        for n in names:
            if n in df.columns: return n
    pcol = getcol(pooled, "adj_pvalue", "adj.P.Val", "adj_p_value", "adj.p.val", "FDR")
    lcol = getcol(pooled, "log2FoldChange", "logFC", "log2fc")
    tcol = getcol(pooled, "stat", "t", "T")
    pooled_idx = pooled.copy()  # index already gene IDs from topTable
    man_pool = man[man.comparison == "all_genotypes_pooled: salt_vs_control"].set_index("gene_id")
    common = [g for g in man_pool.index if g in pooled_idx.index]
    n_man = int((man_pool.loc[common, "adj_p_value"] < 0.05).sum())
    n_lim = int((pooled_idx.loc[common, pcol] < 0.05).sum())
    both = len(set(man_pool.index[(man_pool.adj_p_value < 0.05)]) & set(pooled_idx.index[(pooled_idx[pcol] < 0.05)]))
    # correlation of t statistics / -log10p if available
    corr_t = None
    if tcol is not None:
        # manuscript t approx from log2fc/std_error
        t_man = (man_pool.loc[common, "log2fc"] / man_pool.loc[common, "std_error"]).values.astype(float)
        t_lim = pooled_idx.loc[common, tcol].values.astype(float)
        ok = np.isfinite(t_man) & np.isfinite(t_lim)
        corr_t = float(np.corrcoef(t_man[ok], t_lim[ok])[0, 1])
    cand_rows = []
    for g in cand:
        if g in pooled_idx.index:
            cand_rows.append({"gene_id": g, "manuscript_pooled_FDR": float(man_pool.loc[g, "adj_p_value"]),
                              "inmoose_limma_pooled_FDR": float(pooled_idx.loc[g, pcol]),
                              "manuscript_log2FC": float(man_pool.loc[g, "log2fc"]),
                              "inmoose_logFC": float(pooled_idx.loc[g, lcol]) if lcol else None})
    pd.DataFrame(cand_rows).to_csv(out/"candidate_comparison.csv", index=False)
    summ = {"method": "inmoose 0.9.1 (Python port of Bioconductor limma), eBayes defaults",
            "n_genes_common": len(common), "n_pooled_FDR05_manuscript_custom_d0eq6": n_man,
            "n_pooled_FDR05_inmoose_limma": n_lim, "n_overlap": int(both),
            "pearson_t_manuscript_vs_limma": corr_t,
            "candidates": cand_rows,
            "note": "Same expression matrix. Pooled design: intercept+salt+genotype dummies. Per-genotype: cell-means contrasts. inmoose is a validated Python port, not R limma itself."}
    # cell-means average-contrast comparison vs manuscript
    man_pool2 = man[man.comparison == "all_genotypes_pooled: salt_vs_control"].set_index("gene_id")
    common2 = [g for g in man_pool2.index if g in res_avg.index]
    t_man2 = (man_pool2.loc[common2, "log2fc"] / man_pool2.loc[common2, "std_error"]).values.astype(float)
    t_lim2 = res_avg.loc[common2, "stat"].values.astype(float)
    summ["cellmeans_avg_contrast"] = {
        "df_prior": float(fit_c.df_prior), "s2_prior": float(fit_c.s2_prior),
        "n_FDR05_inmoose_limma_cellmeans_avg": int((res_avg["adj_pvalue"] < 0.05).sum()),
        "n_manuscript_305_subset_of_limma": int(len(set(man_pool2.index[man_pool2.adj_p_value < 0.05]) & set(res_avg.index[res_avg.adj_pvalue < 0.05]))),
        "pearson_t_manuscript_vs_limma_cellmeans": float(np.corrcoef(t_man2, t_lim2)[0, 1]),
        "candidates_FDR": {g: float(res_avg.loc[g, "adj_pvalue"]) for g in cand if g in res_avg.index},
        "note": "Equal-weight average of per-genotype salt-control cell-mean contrasts; variance from cell-means fit (matches manuscript moderation model). Additive genotype-blocked limma (interaction in residual) gives 56 FDR genes - pooled significance depends on variance model; see report in manuscript §3/§4.1."}
    write_json(summ, "experiments/v15_limma_port/summary.json")
    print(json.dumps(summ, indent=1)[:3500], flush=True)
    phase_done(t, "inmoose limma complete")
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
