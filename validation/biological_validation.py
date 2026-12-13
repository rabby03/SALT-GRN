"""Master-regulator prioritization (multi-criteria, NOT degree-only) + biological validation tables."""
import numpy as np
import pandas as pd

def rank_regulators(seed_genes, de, string_inter, paths, path_scores, tf_families, kegg_seed):
    # per-gene aggregates
    salt_de = de[de.comparison.str.contains("salt_vs_control")] if de is not None and len(de) else pd.DataFrame()
    tf_set = set(tf_families["gene_id"]) if tf_families is not None and len(tf_families) else set()
    # map string protein -> gene for seed genes
    rows = []
    pw_by_gene = {}
    if kegg_seed is not None and len(kegg_seed):
        pw_by_gene = kegg_seed.groupby("gene_id")["pathway_id"].apply(lambda x: sorted(set(x))).to_dict()
    for g in seed_genes:
        sub = salt_de[salt_de.gene_id == g] if len(salt_de) else pd.DataFrame()
        n_sig = int((sub.adj_p_value < 0.05).sum()) if len(sub) else 0
        n_test = int(len(sub))
        mean_abs_lfc = float(sub.log2fc.abs().mean()) if len(sub) else 0.0
        # paths from this gene
        pidx = [i for i, p in enumerate(paths) if p["source_gene"] == g]
        top_path = float(max([path_scores[i] for i in pidx])) if pidx else 0.0
        n_top_paths = int(sum(1 for i in pidx if path_scores[i] >= np.quantile(path_scores, 0.9))) if pidx and len(path_scores) else 0
        has_exp = any("experimental" in paths[i]["evidence_category"] for i in pidx) if pidx else False
        consistency = n_sig / max(n_test, 1)
        rows.append({"gene_id": g, "is_tf_planttfdb": g in tf_set,
                     "tf_family": (tf_families.loc[tf_families.gene_id == g, "tf_family"].iloc[0] if g in tf_set and len(tf_families) else ""),
                     "n_genotypes_de_sig": n_sig, "n_genotypes_tested": n_test, "cross_genotype_consistency": consistency,
                     "mean_abs_log2fc_salt": mean_abs_lfc, "n_candidate_paths": len(pidx),
                     "n_top_decile_paths": n_top_paths, "max_path_model_score": top_path,
                     "has_experimental_path": has_exp, "n_kegg_pathways": len(pw_by_gene.get(g, [])),
                     "kegg_pathways": ";".join(pw_by_gene.get(g, [])[:10])})
    df = pd.DataFrame(rows)
    if df.empty: return df
    def z(s): 
        s = s.astype(float); return (s - s.mean()) / (s.std() if s.std() > 0 else 1)
    df["regulator_score"] = (0.25 * z(df["cross_genotype_consistency"]) + 0.15 * z(df["mean_abs_log2fc_salt"])
                             + 0.20 * z(df["max_path_model_score"]) + 0.15 * z(df["n_top_decile_paths"])
                             + 0.10 * z(df["n_kegg_pathways"]) + 0.10 * df["is_tf_planttfdb"].astype(float)
                             + 0.05 * df["has_experimental_path"].astype(float))
    df = df.sort_values("regulator_score", ascending=False).reset_index(drop=True)
    df["rank"] = np.arange(1, len(df) + 1)
    df["status"] = "candidate_regulator_NOT_experimentally_confirmed"
    return df
