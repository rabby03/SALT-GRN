"""Replication base rates / empirical nulls — vectorized version (supersedes slow loop script).

Replication definition identical to manuscript tiers: GSE331250 per-genotype FDR<0.05 AND
sign concordant with discovery pooled log2FC. Matrix ops only.
"""
import sys, json
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent))
import numpy as np, pandas as pd
from utils import ROOT, phase, phase_done, write_json

def main():
    t = phase("v10 base-rate nulls (vectorized)")
    out = ROOT/"experiments/v10_replication_null"; out.mkdir(parents=True, exist_ok=True)
    disc = pd.read_csv(ROOT/"data/processed/differential_expression.csv")
    pooled = disc[disc.comparison == "all_genotypes_pooled: salt_vs_control"][["gene_id","log2fc","adj_p_value"]].set_index("gene_id")
    val = pd.read_csv(ROOT/"reports/tables/gse331250_differential_expression.csv")
    print("val cols:", list(val.columns), "rows:", len(val), flush=True)
    # identify columns robustly
    def find(*names):
        for n in names:
            for c in val.columns:
                if c.lower() == n.lower(): return c
    gcol = find("genotype", "comparison", "contrast")
    lcol = find("log2fc", "log2FC".lower(), "logfc")
    acol = find("adj_p_value", "adj_p", "padj", "fdr")
    genos = sorted(val[gcol].astype(str).unique())
    print("genos:", genos, "cols:", gcol, lcol, acol, flush=True)
    # replication matrix: genes x genotypes -> bool replicated (only genes with pooled estimate)
    genes = np.array(sorted(set(pooled.index) & set(val.gene_id)))
    sign = np.sign(pooled.loc[genes, "log2fc"].values.astype(float))
    rep = np.zeros((len(genes), len(genos)), dtype=bool)
    present = np.zeros_like(rep)
    gidx = {g: i for i, g in enumerate(genes)}
    for j, geno in enumerate(genos):
        sub = val[val[gcol].astype(str) == geno]
        gi = sub.gene_id.map(gidx)
        ok = gi.notna()
        idx = gi[ok].astype(int).values
        present[idx, j] = True
        concord = np.sign(sub[lcol].values[ok.values].astype(float)) == sign[idx]
        sig = sub[acol].values[ok.values].astype(float) < 0.05
        rep[idx, j] = concord & sig
    nrep = rep.sum(1).astype(float)
    nrep[~present.all(1)] = np.nan
    pooled305 = np.array([g for g in genes if pooled.loc[g, "adj_p_value"] < 0.05])
    idx305 = np.array([gidx[g] for g in pooled305])
    cm = pd.read_csv(ROOT/"experiments/v6/results/candidate_evidence_matrix.csv")
    cand20 = cm.gene_idtolist() if False else cm.gene_id.tolist()
    regs = pd.read_csv(ROOT/"reports/candidate_regulators/candidate_master_regulators.csv")
    top20 = regs.head(20).gene_id.tolist()
    def summarize(name, glist):
        arr = np.array([nrep[gidx[g]] for g in glist if g in gidx and not np.isnan(nrep[gidx[g]])], dtype=float)
        return {"set": name, "n": int(len(arr)), "n_ge1": int((arr >= 1).sum()), "n_ge2": int((arr >= 2).sum()),
                "n_ge3": int((arr >= 3).sum()), "frac_ge1": float((arr >= 1).mean()) if len(arr) else None,
                "frac_ge2": float((arr >= 2).mean()) if len(arr) else None}
    rows = [summarize("all_universe", genes.tolist()), summarize("discovery_pooled_DE_305", pooled305.tolist()),
            summarize("candidate_matrix_20", cand20), summarize("model_top20_regulators", top20),
            summarize("tier1_focus_3", ["Os01g0642200", "Os02g0612900", "Os08g0133100"])]
    rng = np.random.default_rng(20261213)
    arr_all = nrep[~np.isnan(nrep)]; arr_pool = nrep[idx305]; arr_pool = arr_pool[~np.isnan(arr_pool)]
    def null_stats(arr, k=20, ndraw=20000):
        idx = rng.integers(0, len(arr), size=(ndraw, k)); d = arr[idx]
        return {"n_ge1_mean": float((d >= 1).sum(1).mean()), "n_ge1_p95": float(np.percentile((d >= 1).sum(1), 95)),
                "n_ge2_mean": float((d >= 2).sum(1).mean()), "frac_ge1_mean": float((d >= 1).mean())}
    obs = rows[2]
    idx = rng.integers(0, len(arr_pool), size=(20000, 20)); d = arr_pool[idx]
    summ = {"sets": rows,
            "per_genotype_frac_of_pooled305_replicated": {genos[j]: float(rep[idx305, j].mean()) for j in range(len(genos))},
            "per_genotype_frac_of_universe_replicated": {genos[j]: float(rep[~np.isnan(nrep), j].mean()) for j in range(len(genos))},
            "null_random20_from_universe": null_stats(arr_all),
            "null_random20_from_pooled305": null_stats(arr_pool),
            "empirical_p_vs_pooled305_null_random20": {
                "P(n_ge1>=observed)": float(((d >= 1).sum(1) >= obs["n_ge1"]).mean()),
                "P(n_ge2>=observed)": float(((d >= 2).sum(1) >= obs["n_ge2"]).mean())},
            "note": "Replication = validation FDR<0.05 concordant with discovery pooled sign, per genotype. Candidate set was selected by composite regulator score (not random sampling); nulls quantify base rates incl. 20x4 multiplicity, they do not validate selection."}
    write_json(summ, "experiments/v10_replication_null/base_rate_null.json")
    pd.DataFrame(rows).to_csv(out/"base_rate_sets.csv", index=False)
    print(json.dumps(summ, indent=1), flush=True)
    phase_done(t, "base-rate nulls (fast) complete")
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
