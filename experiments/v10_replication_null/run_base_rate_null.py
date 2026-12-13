"""Replication base rates and empirical nulls for candidate replication (reviewer Major 2).

Question: is 5/20 candidates replicating (FDR<0.05, concordant) in >=1 validation genotype,
and 3 genes in >=2, greater than expected for random genes / random pooled-DE genes /
model-ranked (top-20 regulator) genes? Empirical nulls by seeded sampling (no new data):
discovery pooled DE (data/processed/differential_expression.csv) + full GSE331250 DE
(reports/tables/gse331250_differential_expression.csv) + 20-gene candidate matrix.
Replication definition (identical to manuscript tiers): validation genotype FDR<0.05 AND
sign(log2FC_val) == sign(discovery pooled log2FC).
"""
import sys, json
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent))
import numpy as np, pandas as pd
from utils import ROOT, phase, phase_done, write_json

def main():
    t = phase("v10 replication base-rate / empirical nulls")
    out = ROOT/"experiments/v10_replication_null"; out.mkdir(parents=True, exist_ok=True)
    disc = pd.read_csv(ROOT/"data/processed/differential_expression.csv")
    pooled = disc[disc.comparison == "all_genotypes_pooled: salt_vs_control"][["gene_id","log2fc","adj_p_value"]]
    val = pd.read_csv(ROOT/"reports/tables/gse331250_differential_expression.csv")
    print("validation DE columns:", list(val.columns), flush=True)
    print(val.groupby(val.columns[3] if len(val.columns)>3 else val.columns[0]).size().head() if False else "", flush=True)
    # normalize column names
    colmap = {c.lower(): c for c in val.columns}
    gcol = colmap.get("genotype") or colmap.get("comparison")
    val = val.rename(columns={colmap.get("gene_id","gene_id"):"gene_id"})
    if "log2fc" not in val.columns:
        for k in ["log2FC","logfc","log2_fold_change"]:
            if k in val.columns: val = val.rename(columns={k:"log2fc"})
    if "adj_p_value" not in val.columns:
        for k in ["adj_p","padj","fdr","adj.p.value"]:
            if k in val.columns: val = val.rename(columns={k:"adj_p_value"})
    genos = sorted(val[gcol].astype(str).unique())
    print("validation genotypes:", genos, "rows:", len(val), flush=True)
    sign = pooled.set_index("gene_id")["log2fc"]
    def rep_counts(genes):
        """returns dict gene->n genotypes replicated (FDR<0.05 concordant)"""
        res = {}
        vsub = val[val.gene_id.isin(genes)]
        for g in genes:
            if g not in sign.index: res[g] = np.nan; continue
            s = np.sign(sign.loc[g]); n = 0; seen = 0
            for geno in genos:
                row = vsub[(vsub.gene_id==g) & (vsub[gcol].astype(str)==geno)]
                if len(row):
                    seen += 1
                    r = row.iloc[0]
                    if float(r["adj_p_value"]) < 0.05 and np.sign(float(r["log2fc"])) == s: n += 1
            res[g] = n if seen == len(genos) else np.nan
        return res
    universe = [g for g in pooled.gene_id if g in set(val.gene_id)]
    pooled305 = pooled.loc[pooled.adj_p_value < 0.05, "gene_id"].tolist()
    cm = pd.read_csv(ROOT/"experiments/v6/results/candidate_evidence_matrix.csv")
    cand20 = cm.gene_id.tolist()
    regs = pd.read_csv(ROOT/"reports/candidate_regulators/candidate_master_regulators.csv")
    top20 = regs.head(20).gene_id.tolist() if "gene_id" in regs.columns else []
    def summarize(name, genes):
        rc = rep_counts(genes)
        arr = np.array([rc[g] for g in genes if not (isinstance(rc[g], float) and np.isnan(rc[g]))], dtype=float)
        return {"set": name, "n": int(len(arr)),
                "frac_ge1": float((arr>=1).mean()) if len(arr) else None,
                "frac_ge2": float((arr>=2).mean()) if len(arr) else None,
                "frac_ge3": float((arr>=3).mean()) if len(arr) else None,
                "n_ge1": int((arr>=1).sum()), "n_ge2": int((arr>=2).sum())}
    rows = [summarize("all_universe_genes_with_pooled_estimate", universe),
            summarize("discovery_pooled_DE_305", pooled305),
            summarize("candidate_matrix_20", cand20),
            summarize("model_top20_regulators", top20)]
    # Tier1 focus genes
    focus = ["Os01g0642200","Os02g0612900","Os08g0133100"]
    rows.append(summarize("tier1_focus_3", focus))
    # empirical nulls: random 20 from universe / from pooled305 (seeded)
    rng = np.random.default_rng(20261213)
    rc_all = rep_counts(universe)
    arr_all = np.array([rc_all[g] for g in universe], dtype=float)
    pool_arr = np.array([rc_all[g] for g in pooled305 if g in rc_all and not np.isnan(rc_all[g])], dtype=float)
    def null_draw(arr, k=20, ndraw=20000):
        idx = rng.integers(0, len(arr), size=(ndraw, k))
        drawn = arr[idx]
        return {"frac_ge1_mean": float((drawn>=1).mean()), "n_ge1_mean": float((drawn>=1).sum(1).mean()),
                "n_ge1_p95": float(np.percentile((drawn>=1).sum(1), 95)),
                "n_ge2_mean": float((drawn>=2).sum(1).mean())}
    obs = rows[2]
    null_univ = null_draw(arr_all); null_pool = null_draw(pool_arr)
    # empirical p: fraction of null draws (random 20 from pooled305) with >= observed n_ge1 and n_ge2
    idx = rng.integers(0, len(pool_arr), size=(20000,20)); drawn = pool_arr[idx]
    p_ge1 = float(((drawn>=1).sum(1) >= obs["n_ge1"]).mean()); p_ge2 = float(((drawn>=2).sum(1) >= obs["n_ge2"]).mean())
    summ = {"sets": rows,
            "null_random20_from_universe": null_univ,
            "null_random20_from_pooled305": null_pool,
            "empirical_p_vs_pooled305_null": {"P(n_ge1 >= observed)": p_ge1, "P(n_ge2 >= observed)": p_ge2},
            "per_genotype_replication_among_pooled305": {},
            "note": "Replication = GSE331250 FDR<0.05 with sign concordant to discovery pooled direction, per genotype (4 genotypes). Candidate selection (20 genes from top-20 regulator ranking + focus genes) is not random sampling; nulls quantify base rates, they do not validate the selection procedure. 20 candidates x 4 genotypes multiplicity is reflected in the empirical draws."}
    for geno in genos:
        key = geno.split(":")[-1]
        vsub = val[val[gcol].astype(str)==geno].set_index("gene_id")
        hits = 0; tot = 0
        for g in pooled305:
            if g in vsub.index and not np.isnan(sign.loc[g]):
                tot += 1
                r = vsub.loc[g]
                if float(r["adj_p_value"]) < 0.05 and np.sign(float(r["log2fc"])) == np.sign(sign.loc[g]): hits += 1
        summ["per_genotype_replication_among_pooled305"][key] = {"n_replicated": hits, "n_pooled305_with_validation": tot, "frac": hits/tot if tot else None}
    write_json(summ, "experiments/v10_replication_null/base_rate_null.json")
    print(json.dumps(summ, indent=1)[:4000], flush=True)
    pd.DataFrame(rows).to_csv(out/"base_rate_sets.csv", index=False)
    phase_done(t, "base-rate nulls complete")
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
