"""Validate top regulators/paths from the GSE79043 pipeline against independent
GSE331250 DE (per genotype). Replication = FDR<0.05 in GSE331250 with log2fc
sign concordant to the GSE79043 pooled salt-vs-control direction for that gene.
Path nodes that are proteins are mapped to genes via STRING resolution
(gene_metadata string_id); unmapped partner proteins are reported, not dropped.
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import numpy as np
import pandas as pd
from utils import ROOT, write_json, phase, phase_done, Progress

def main():
    t = phase("Validate top candidates in GSE331250", "regulators + top 100 paths")
    regs = pd.read_csv(ROOT/"reports/candidate_regulators/candidate_master_regulators.csv").head(20)
    nov = pd.read_csv(ROOT/"reports/candidate_regulators/novelty_assessment.csv")
    nov_map = nov.set_index("gene_id")["novelty_class"].to_dict() if len(nov) else {}
    paths_rank = pd.read_csv(ROOT/"reports/candidate_regulators/candidate_path_ranking.csv").head(100)
    de1 = pd.read_csv(ROOT/"data/processed/differential_expression.csv")
    pooled1 = de1[de1.comparison == "all_genotypes_pooled: salt_vs_control"].set_index("gene_id")
    de2 = pd.read_csv(ROOT/"reports/tables/gse331250_differential_expression.csv")
    gm = pd.read_csv(ROOT/"data/processed/gene_metadata.csv")
    prot2gene = {}
    for _, r in gm.dropna(subset=["string_id"]).iterrows():
        prot2gene[str(r["string_id"])] = r["gene_id"]

    def gene_replication(gene, bar=None, label=""):
        if gene not in pooled1.index or gene not in de2.gene_id.values:
            return {"gene_id": gene, "in_gse79043_pooled": gene in pooled1.index, "in_gse331250": gene in set(de2.gene_id),
                    "n_genotypes_replicated": 0, "replicated_genotypes": "", "mean_log2fc_gse331250": np.nan,
                    "direction_concordant_genotypes": 0}
        ref_sign = np.sign(pooled1.loc[gene, "log2fc"])
        sub = de2[de2.gene_id == gene]
        reps, conc = [], 0
        for _, r in sub.iterrows():
            if np.sign(r["log2fc"]) == ref_sign:
                conc += 1
                if r["adj_p_value"] < 0.05:
                    reps.append(r["genotype"])
        return {"gene_id": gene, "in_gse79043_pooled": True, "in_gse331250": True,
                "gse79043_pooled_log2fc": float(pooled1.loc[gene, "log2fc"]),
                "n_genotypes_replicated": len(reps), "replicated_genotypes": ";".join(reps),
                "direction_concordant_genotypes": int(conc), "n_genotypes_tested": int(len(sub)),
                "mean_log2fc_gse331250": float(sub.log2fc.mean())}

    # --- regulators ---
    rows = []
    bar = Progress(len(regs), "top-20 regulator replication")
    for _, r in regs.iterrows():
        rep = gene_replication(r["gene_id"])
        rep.update({"rank": int(r["rank"]), "regulator_score": float(r["regulator_score"]),
                    "novelty_class": nov_map.get(r["gene_id"], ""),
                    "verdict": "replicated_independent" if rep["n_genotypes_replicated"] >= 1 else "not_replicated_at_FDR05"})
        rows.append(rep); bar.update(1, msg=f"{r['gene_id']}: replicated in {rep['n_genotypes_replicated']} genotypes")
    bar.close(f"{sum(1 for x in rows if x['n_genotypes_replicated']>=1)}/20 regulators replicated")
    reg_out = pd.DataFrame(rows)
    reg_out.to_csv(ROOT/"reports/tables/top_regulator_gse331250_replication.csv", index=False)

    # --- paths (top 100) ---
    import json as _json
    all_paths = _json.loads((ROOT/"data/processed/candidate_paths.json").read_text())
    pmap = {p["path_id"]: p for p in all_paths}
    prows = []
    bar = Progress(len(paths_rank), "top-100 path replication")
    for _, r in paths_rank.iterrows():
        p = pmap.get(r["path_id"])
        if p is None: continue
        genes_in_path = []
        unmapped = 0
        for nd in p["nodes"]:
            if nd in prot2gene: genes_in_path.append(prot2gene[nd])
            elif nd.startswith("Os") or nd.startswith("osa"): genes_in_path.append(nd) if nd.startswith("Os") else None
            elif "." in nd: unmapped += 1  # STRING protein id without seed-gene mapping
        genes_in_path = sorted(set(genes_in_path))
        n_rep = 0; det = []
        for g in genes_in_path:
            rep = gene_replication(g)
            if rep["n_genotypes_replicated"] >= 1: n_rep += 1
            det.append(f"{g}:{'R' if rep['n_genotypes_replicated']>=1 else '-'}")
        prows.append({"path_id": r["path_id"], "source_gene": r["source_gene"], "target": r["target"],
                      "evidence_category": r["evidence_category"], "model_score": float(r["model_score"]),
                      "n_mapped_genes_in_path": len(genes_in_path), "n_unmapped_protein_nodes": unmapped,
                      "n_genes_replicated_in_gse331250": n_rep,
                      "fraction_genes_replicated": (n_rep / len(genes_in_path)) if genes_in_path else np.nan,
                      "gene_replication_detail": ";".join(det)})
        bar.update(1, msg=f"{r['path_id']}: {n_rep}/{len(genes_in_path)} genes replicated")
    bar.close(f"{len(prows)} top paths scored")
    path_out = pd.DataFrame(prows)
    path_out.to_csv(ROOT/"reports/tables/top_path_gse331250_replication.csv", index=False)

    summary = {
        "n_top20_regulators_replicated": int((reg_out.n_genotypes_replicated >= 1).sum()),
        "replicated_regulators": reg_out.loc[reg_out.n_genotypes_replicated >= 1, "gene_id"].tolist(),
        "mean_fraction_top100_path_genes_replicated": float(path_out.fraction_genes_replicated.mean()) if len(path_out) else None,
        "paths_all_mapped_genes_replicated": int(((path_out.fraction_genes_replicated == 1.0)).sum()) if len(path_out) else 0,
        "note": "Replication = GSE331250 FDR<0.05 with sign concordant to GSE79043 pooled salt direction, in >=1 of FL478/Hassawi/Nonabokra/IR29.",
        "caveat": "Partner proteins without STRING seed-gene mapping cannot be gene-checked; counted separately as unmapped.",
    }
    write_json(summary, "reports/tables/top_candidate_gse331250_validation.json")
    print(summary, flush=True)
    phase_done(t, "scorecards written to reports/tables/")
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
