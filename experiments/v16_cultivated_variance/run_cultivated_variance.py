"""Cultivated-only variance sensitivity (reviewer Issue 5).

Re-estimates cell-means residual variances and the median prior using ONLY cultivated
samples (36 samples, 12 cells, residual df 24), then computes the genotype-blocked
pooled salt effect on cultivated samples with that moderated variance (d0=6 fixed,
as primary). Tests whether the cultivated-only pooled null is partly a variance-
contamination artefact of wild-relative samples vs a power effect. Quantile
normalization is NOT redone from raw probes (gene matrix already normalized across
all 46 samples); this sensitivity isolates the variance-estimation stage only.
"""
import sys, json
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent))
import numpy as np, pandas as pd
from utils import ROOT, phase, phase_done, write_json
from preprocessing.differential_expression import _moderated_variance, _pooled_effect

WILD = {"Oryza latifolia", "Oryza rufipogon"}

def main():
    t = phase("v16 cultivated-only variance sensitivity")
    out = ROOT/"experiments/v16_cultivated_variance"; out.mkdir(parents=True, exist_ok=True)
    expr_df = pd.read_csv(ROOT/"data/processed/gene_expression_matrix.csv", index_col=0)
    meta_all = pd.read_csv(ROOT/"data/processed/sample_metadata.csv")
    meta = meta_all.set_index("geo_accession").loc[list(expr_df.columns)].reset_index()
    cult_mask = ~meta.genotype.isin(WILD)
    meta_c = meta[cult_mask].reset_index(drop=True)
    expr_c = expr_df[meta_c.geo_accession.tolist()]
    cells_c = (meta_c.genotype + "|" + meta_c.treatment).values
    s2_tilde, df_total = _moderated_variance(expr_c.values.astype(float), cells_c)
    pooled_c = _pooled_effect(expr_c.values.astype(float), meta_c, expr_c.index.values, s2_tilde, df_total)
    pooled_c.to_csv(out/"cultivated_only_variance_pooled_de.csv", index=False)
    man = pd.read_csv(ROOT/"data/processed/differential_expression.csv")
    man_pool = man[man.comparison == "all_genotypes_pooled: salt_vs_control"].set_index("gene_id")
    cult_prev = pd.read_csv(ROOT/"experiments/v7/results/cultivated_only_pooled_de.csv").set_index("gene_id")
    n_cultvar = int((pooled_c.adj_p_value < 0.05).sum())
    cand = ["Os01g0642200", "Os02g0612900", "Os08g0133100", "Os01g0759200"]
    pc = pooled_c.set_index("gene_id")
    rows = []
    for g in cand:
        rows.append({"gene_id": g, "log2FC_cultivar": float(pc.loc[g, "log2fc"]), "FDR_cultivar": float(pc.loc[g, "adj_p_value"]),
                     "FDR_all46_variance": float(man_pool.loc[g, "adj_p_value"]),
                     "FDR_cultivatedPrev_all46var": float(cult_prev.loc[g, "adj_p_value"]) if g in cult_prev.index else None})
    pd.DataFrame(rows).to_csv(out/"candidate_comparison.csv", index=False)
    summ = {"n_samples_cultivated": int(len(meta_c)), "n_cells": int(len(np.unique(cells_c))), "df_total": float(df_total),
            "n_pooled_FDR05_cultivated_variance": n_cultvar,
            "n_pooled_FDR05_cultivated_prev_all46_variance": 0,
            "candidates": rows,
            "note": "Variance + median prior re-estimated on cultivated samples only (within-cell residuals); coefficients from genotype-blocked OLS on cultivated samples. Quantile normalization across all 46 samples NOT redone (isolates variance stage)."}
    # previous cultivated-only count from v7 summary
    try:
        v7s = json.load(open(ROOT/"experiments/v7/results/cultivated_only_summary.json"))
        summ["n_pooled_FDR05_cultivated_prev_all46_variance"] = int(v7s.get("n_sig_cultivated_only_excl_both_wild", 0))
    except Exception as e:
        print("v7 summary read failed:", e, flush=True)
    write_json(summ, "experiments/v16_cultivated_variance/summary.json")
    print(json.dumps(summ, indent=1)[:2500], flush=True)
    phase_done(t, "cultivated-only variance sensitivity complete")
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
