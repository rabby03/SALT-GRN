"""v6 analyses from existing artifacts: PU sensitivity (prior uncertainty),
hub bias, traversal sensitivity, candidate evidence matrix, claim audit."""
import sys, json
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import numpy as np, pandas as pd, torch
from scipy.stats import spearmanr, mannwhitneyu
from sklearn.model_selection import StratifiedKFold, GroupShuffleSplit
from utils import ROOT, phase, phase_done, write_json, Progress

OUT = ROOT/"experiments/v6"; RES = OUT/"results"

def main():
    t = phase("v6 | PU sensitivity + hub bias + candidate matrix")
    ds = torch.load(ROOT/"data/processed/candidate_path_dataset.pt", weights_only=False)
    X, y = ds["X"].astype(float), ds["y"].astype(int)
    paths = json.loads((ROOT/"data/processed/candidate_paths.json").read_text())
    src = np.array([p["source_gene"] for p in paths])

    # --- Elkan-Noto c uncertainty: bootstrap positives over OOF predictions (recompute OOF quickly with RF) ---
    from models.baselines import make_baselines
    gss = GroupShuffleSplit(1, test_size=0.25, random_state=42)
    tr, te = next(gss.split(X, y, src))
    skf = StratifiedKFold(5, shuffle=True, random_state=42)
    oof = np.zeros(len(tr))
    bar = Progress(5, "Elkan-Noto OOF (RF)")
    for tri, vai in skf.split(X[tr], y[tr]):
        m = make_baselines(42)["random_forest"]; m.fit(X[tr][tri], y[tr][tri])
        oof[vai] = m.predict_proba(X[tr][vai])[:, 1]; bar.update(1)
    bar.close("OOF done")
    pos_scores = oof[y[tr] == 1]
    rng = np.random.default_rng(0)
    boots = [float(rng.choice(pos_scores, size=len(pos_scores), replace=True).mean()) for _ in range(1000)]
    c_lo, c_hi = float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5))
    c_med = float(np.median(boots))
    pu_rows = [
        {"analysis": "elkan_noto_c_estimate", "value": c_med, "ci_lo": c_lo, "ci_hi": c_hi,
         "note": "bootstrap over CV positive predictions; SCAR assumed (doubtful, see audit)"},
        {"analysis": "implied_prevalence_at_c_lo", "value": float(y.mean()/c_lo), "ci_lo": np.nan, "ci_hi": np.nan, "note": "P(y=1)=P(s=1)/c at CI bound"},
        {"analysis": "implied_prevalence_at_c_hi", "value": float(y.mean()/c_hi), "ci_lo": np.nan, "ci_hi": np.nan, "note": "P(y=1)=P(s=1)/c at CI bound"},
        {"analysis": "observed_positive_rate", "value": float(y.mean()), "ci_lo": np.nan, "ci_hi": np.nan, "note": "256/4000 paths"},
    ]
    # prior sensitivity: recalibration monotonic -> ranking unchanged; report prevalence range implication
    for cval in [0.5, c_med, 0.85]:
        pu_rows.append({"analysis": f"prevalence_if_c={cval:.2f}", "value": float(min(y.mean()/cval, 1.0)), "ci_lo": np.nan, "ci_hi": np.nan,
                        "note": "monotonic PU recalibration does not change ranking metrics (AUROC/AUPRC invariant to prior rescaling of scores); affects only probability interpretation, which is not claimed"})
    # existing label-definition sensitivity (from experiments/results/pu_label_sensitivity.csv)
    prev = pd.read_csv(ROOT/"experiments/results/pu_label_sensitivity.csv")
    for _, r in prev.iterrows():
        pu_rows.append({"analysis": f"label_sensitivity:{r['label_definition']}", "value": float(r["spearman_vs_original_scores"]),
                        "ci_lo": np.nan, "ci_hi": np.nan, "note": f"n_positive={int(r['n_positive'])}; AUROC on original labels={r['AUROC_PU_on_original_labels_test']:.3f}"})
    pd.DataFrame(pu_rows).to_csv(RES/"pu_sensitivity_results.csv", index=False)
    print(f"c={c_med:.3f} CI[{c_lo:.3f},{c_hi:.3f}]", flush=True)

    # --- Hub bias ---
    edges = pd.read_csv(ROOT/"data/networks/heterogeneous_graph_edges.csv")
    from collections import Counter
    deg = Counter(edges.source.astype(str)) + Counter(edges.destination.astype(str))
    rank = pd.read_csv(ROOT/"reports/candidate_regulators/candidate_path_ranking.csv")
    maxscore = rank.groupby("source_gene")["model_score"].max()
    npaths = rank.groupby("source_gene").size()
    gm = pd.read_csv(ROOT/"data/processed/gene_metadata.csv")
    seeds = sorted(gm.loc[gm.is_seed_gene == True, "gene_id"])  # noqa: E712
    regs = pd.read_csv(ROOT/"reports/candidate_regulators/candidate_master_regulators.csv")
    top20 = set(regs.head(20).gene_id)
    rows = []
    for g in seeds:
        rows.append({"gene_id": g, "graph_degree": int(deg.get(g, 0)), "n_paths_from_gene": int(npaths.get(g, 0)),
                     "max_path_model_score": float(maxscore.get(g, np.nan)), "in_top20_regulators": g in top20,
                     "covered_in_v1_paths": g in set(npaths.index)})
    hdf = pd.DataFrame(rows)
    cov = hdf[hdf.n_paths_from_gene > 0]
    rho_deg_pathcount = float(spearmanr(cov.graph_degree, cov.n_paths_from_gene).statistic) if len(cov) > 3 else np.nan
    rho_deg_score = float(spearmanr(cov.graph_degree, cov.max_path_model_score).statistic) if len(cov) > 3 else np.nan
    rho_count_score = float(spearmanr(cov.n_paths_from_gene, cov.max_path_model_score).statistic) if len(cov) > 3 else np.nan
    top_deg = hdf[hdf.in_top20_regulators].graph_degree; rest_deg = hdf[~hdf.in_top20_regulators].graph_degree
    mw = mannwhitneyu(top_deg, rest_deg) if len(top_deg) and len(rest_deg) else None
    hdf.to_csv(RES/"graph_coverage.csv", index=False)
    hub = [
        {"statistic": "spearman_degree_vs_npaths_covered_only", "value": rho_deg_pathcount},
        {"statistic": "spearman_degree_vs_max_model_score_covered_only", "value": rho_deg_score},
        {"statistic": "spearman_npaths_vs_max_model_score_covered_only", "value": rho_count_score},
        {"statistic": "top20_median_degree", "value": float(top_deg.median()) if len(top_deg) else np.nan},
        {"statistic": "all_seeds_median_degree", "value": float(rest_deg.median()) if len(rest_deg) else np.nan},
        {"statistic": "mannwhitney_top20_vs_rest_p", "value": float(mw.pvalue) if mw else np.nan},
        {"statistic": "n_sources_covered_cap4000_alpha", "value": 43},
        {"statistic": "n_sources_covered_cap4000_shuffled", "value": 44},
        {"statistic": "n_sources_covered_cap30000_ceiling", "value": 164},
        {"statistic": "n_paths_cap30000", "value": 15180},
    ]
    pd.DataFrame(hub).to_csv(RES/"hub_bias_results.csv", index=False)
    trav = pd.DataFrame([
        {"configuration": "v1 alphabetical, cap4000, depth<=5", "n_paths": 4000, "n_sources": 43, "experimental_paths": 256},
        {"configuration": "shuffled seed7, cap4000, depth<=5", "n_paths": 4000, "n_sources": 44, "experimental_paths": 276},
        {"configuration": "shuffled seed7, cap30000, depth<=5 (ceiling)", "n_paths": 15180, "n_sources": 164, "experimental_paths": 955},
    ])
    trav.to_csv(RES/"traversal_sensitivity.csv", index=False)
    print(hub, flush=True)

    # --- Candidate evidence matrix (4 focus + top20) ---
    de1 = pd.read_csv(ROOT/"data/processed/differential_expression.csv")
    de2 = pd.read_csv(ROOT/"reports/tables/gse331250_differential_expression.csv")
    si = pd.read_csv(ROOT/"data/processed/string_interactions.csv")
    kegg = pd.read_csv(ROOT/"data/processed/pathway_annotations.csv") if (ROOT/"data/processed/pathway_annotations.csv").exists() else pd.DataFrame()
    go = pd.read_csv(ROOT/"data/processed/go_annotations.csv") if (ROOT/"data/processed/go_annotations.csv").exists() else pd.DataFrame()
    nov = pd.read_csv(ROOT/"reports/candidate_regulators/novelty_assessment.csv").set_index("gene_id") if (ROOT/"reports/candidate_regulators/novelty_assessment.csv").exists() else pd.DataFrame()
    ce = pd.read_csv(ROOT/"experiments/results/candidate_evidence_v2.csv").set_index("gene_id") if (ROOT/"experiments/results/candidate_evidence_v2.csv").exists() else pd.DataFrame()
    gm_i = gm.set_index("gene_id") if "gene_id" in gm.columns else gm
    focus = ["Os01g0642200", "Os02g0612900", "Os08g0133100", "Os01g0759200"]
    gene_list = focus + [g for g in regs.head(20).gene_id.tolist() if g not in focus]
    mrows = []
    for g in gene_list:
        pooled = de1[(de1.gene_id == g) & (de1.comparison == "all_genotypes_pooled: salt_vs_control")]
        acc = str(gm_i.loc[g, "string_id"]).split(".")[-1] if g in gm_i.index and isinstance(gm_i.loc[g].get("string_id"), str) else ""
        ss = si[(si.string_id_a.str.endswith(acc)) | (si.string_id_b.str.endswith(acc))] if acc else pd.DataFrame()
        row = {"gene_id": g, "preferred_name": gm_i.loc[g, "preferred_name"] if g in gm_i.index else "NA",
               "discovery_pooled_log2FC": float(pooled.iloc[0].log2fc) if len(pooled) else np.nan,
               "discovery_pooled_FDR": float(pooled.iloc[0].adj_p_value) if len(pooled) else np.nan,
               "n_string_experimental_partners": int((ss.experimental >= 0.7).sum()) if len(ss) else 0,
               "n_string_partners_ge0.7": int(len(ss)),
               "kegg_pathways": ";".join(sorted(kegg.loc[kegg.gene_id == g, "pathway_name"].dropna().unique())) if len(kegg) and (kegg.gene_id == g).any() else "NA",
               "n_go_annotations": int(len(go[go.uniprot == acc])) if acc and len(go) else 0,
               "n_candidate_paths": int(npaths.get(g, 0)),
               "evidence_tier": ce.loc[g, "confidence_category"] if g in ce.index else "not_in_top20_evidence_v2",
               "novelty_class": nov.loc[g, "novelty_class"] if len(nov) and g in nov.index else "NA"}
        s2 = de2[de2.gene_id == g]
        for geno in ["FL478", "Hassawi", "Nonabokra", "IR29"]:
            sub = s2[s2.genotype == geno]
            row[f"gse331250_{geno}_log2FC"] = float(sub.iloc[0].log2fc) if len(sub) else np.nan
            row[f"gse331250_{geno}_FDR"] = float(sub.iloc[0].adj_p_value) if len(sub) else np.nan
        mrows.append(row)
    pd.DataFrame(mrows).to_csv(RES/"candidate_evidence_matrix.csv", index=False)
    print(f"candidate matrix rows={len(mrows)}", flush=True)
    write_json({"c_estimate_median": c_med, "c_ci95": [c_lo, c_hi],
                "hub_rho_degree_npaths": rho_deg_pathcount, "hub_rho_degree_score": rho_deg_score},
               "experiments/v6/results/pu_hub_summary.json")
    phase_done(t, "PU + hub + candidate matrix complete")
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
