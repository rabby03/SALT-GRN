"""Candidate evidence table v2 + causal-evidence hierarchy.
Per top-20 regulator: GSE79043 pooled DE, GSE331250 per-genotype DE with
effect-size consistency (Spearman of log2fc across the 4 validation genotypes
vs pooled direction is degenerate for a single gene - instead: mean validation
log2fc, sign concordance count, FDR replication count), STRING experimental
support, novelty class, and a transparent confidence category:
  Tier1: replicated FDR in >=2 validation genotypes, concordant direction
  Tier2: replicated in 1 genotype, concordant
  Tier3: direction-concordant in >=3 genotypes but no FDR replication
  Tier4: insufficient/discordant evidence (hypothesis only)
Causal hierarchy: PC edges graded by bootstrap frequency (from pipeline run)
and alpha-sensitivity membership.
"""
import sys, json
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import numpy as np, pandas as pd
from scipy.stats import spearmanr
from utils import ROOT, phase, phase_done

def main():
    t = phase("Candidate evidence v2 + causal hierarchy")
    regs = pd.read_csv(ROOT/"reports/candidate_regulators/candidate_master_regulators.csv").head(20)
    nov = pd.read_csv(ROOT/"reports/candidate_regulators/novelty_assessment.csv").set_index("gene_id")
    de1 = pd.read_csv(ROOT/"data/processed/differential_expression.csv")
    pooled = de1[de1.comparison == "all_genotypes_pooled: salt_vs_control"].set_index("gene_id")
    de2 = pd.read_csv(ROOT/"reports/tables/gse331250_differential_expression.csv")
    si = pd.read_csv(ROOT/"data/processed/string_interactions.csv")
    gm = pd.read_csv(ROOT/"data/processed/gene_metadata.csv").set_index("gene_id")
    rows = []
    for _, r in regs.iterrows():
        g = r["gene_id"]
        p1 = pooled.loc[g] if g in pooled.index else None
        s2 = de2[de2.gene_id == g]
        sign1 = np.sign(p1["log2fc"]) if p1 is not None else 0
        conc = int((np.sign(s2.log2fc) == sign1).sum()) if len(s2) else 0
        nrep = int(((s2.adj_p_value < 0.05) & (np.sign(s2.log2fc) == sign1)).sum()) if len(s2) else 0
        acc = str(gm.loc[g, "string_id"]).split(".")[-1] if g in gm.index and isinstance(gm.loc[g].get("string_id"), str) else ""
        ssub = si[(si.string_id_a.str.endswith(acc)) | (si.string_id_b.str.endswith(acc))] if acc else pd.DataFrame()
        n_exp = int((ssub.experimental >= 0.7).sum()) if len(ssub) else 0
        if nrep >= 2 and conc >= 3: tier = "Tier1_replicated_multi_genotype"
        elif nrep == 1: tier = "Tier2_replicated_single_genotype"
        elif conc >= 3: tier = "Tier3_direction_only"
        else: tier = "Tier4_insufficient_or_discordant"
        rows.append({
            "gene_id": g, "regulator_rank": int(r["rank"]), "regulator_score": float(r["regulator_score"]),
            "preferred_name": gm.loc[g, "preferred_name"] if g in gm.index else "",
            "gse79043_pooled_log2fc": float(p1["log2fc"]) if p1 is not None else np.nan,
            "gse79043_pooled_FDR": float(p1["adj_p_value"]) if p1 is not None else np.nan,
            "gse331250_mean_log2fc": float(s2.log2fc.mean()) if len(s2) else np.nan,
            "gse331250_min_FDR": float(s2.adj_p_value.min()) if len(s2) else np.nan,
            "gse331250_direction_concordant_genotypes": conc,
            "gse331250_FDR_replicated_genotypes": nrep,
            "n_string_experimental_partners": n_exp,
            "novelty_class": nov.loc[g, "novelty_class"] if g in nov.index else "",
            "confidence_category": tier,
        })
    out = pd.DataFrame(rows).sort_values(["confidence_category", "regulator_rank"])
    out.to_csv(ROOT/"experiments/results/candidate_evidence_v2.csv", index=False)
    print(out[["gene_id", "confidence_category", "gse331250_FDR_replicated_genotypes"]].to_string(index=False), flush=True)

    # causal hierarchy
    causal = pd.read_csv(ROOT/"reports/tables/causal_hypotheses.csv")
    sens = pd.read_csv(ROOT/"experiments/results/../results/causal_alpha_sensitivity.csv") if (ROOT/"experiments/results/causal_alpha_sensitivity.csv").exists() else \
           pd.read_csv(ROOT/"reports/tables/causal_alpha_sensitivity.csv") if (ROOT/"reports/tables/causal_alpha_sensitivity.csv").exists() else pd.DataFrame()
    def sens_alpha(g1, g2):
        if not len(sens): return ""
        m = sens[((sens.gene_a == g1) & (sens.gene_b == g2)) | ((sens.gene_a == g2) & (sens.gene_b == g1))]
        return ";".join(str(a) for a in sorted(m.alpha.unique()))
    h = []
    for _, r in causal.iterrows():
        bf = float(r["bootstrap_freq"])
        tier = "CausalTier1_stable_bootstrap>=0.8" if bf >= 0.8 else ("CausalTier2_moderate_0.5-0.8" if bf >= 0.5 else "CausalTier3_weak_<0.5")
        h.append({"gene_a": r["gene_a"], "gene_b": r["gene_b"], "bootstrap_freq": bf,
                  "alphas_present_topDE_vars": sens_alpha(r["gene_a"], r["gene_b"]), "evidence_tier": tier,
                  "interpretation": "undirected hypothesis - NOT confirmed causation"})
    pd.DataFrame(h).to_csv(ROOT/"experiments/results/causal_hierarchy.csv", index=False)
    phase_done(t, "evidence v2 + causal hierarchy written")
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
