"""v7 (review response): cultivated-only DE, genome-wide replication correlations,
heterogeneity, reverse-excluded paired evaluation on splits 42-44 (all models).
Existing data only; PU labels unchanged; outputs to experiments/v7/."""
import sys, json, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import numpy as np, pandas as pd, torch
from scipy.stats import pearsonr, spearmanr
from utils import ROOT, load_yaml, phase, phase_done, Progress, write_json
from preprocessing.differential_expression import _moderated_variance, _contrast, _frame, _pooled_effect
from training.splits import gene_disjoint_split
from training.evaluate import ranking_metrics
from models.baselines import make_baselines

OUT = ROOT/"experiments/v7"; RES = OUT/"results"; PRED = OUT/"predictions"
RES.mkdir(parents=True, exist_ok=True); PRED.mkdir(parents=True, exist_ok=True)
WILD = {"Oryza latifolia", "Oryza rufipogon"}

def main():
    t = phase("v7 | cultivated-only DE + replication stats + reverse-excluded paired")
    gene_df = pd.read_csv(ROOT/"data/processed/gene_expression_matrix.csv", index_col=0)
    meta_all = pd.read_csv(ROOT/"data/processed/sample_metadata.csv").set_index("geo_accession")
    de1 = pd.read_csv(ROOT/"data/processed/differential_expression.csv")
    de2 = pd.read_csv(ROOT/"reports/tables/gse331250_differential_expression.csv")

    # E1 cultivated-only pooled DE (exclude wild relatives from samples)
    keep_cols = [c for c in gene_df.columns if meta_all.loc[c, "genotype"] not in WILD]
    meta_c = meta_all.loc[keep_cols].reset_index()
    expr_c = gene_df[keep_cols].values.astype(float)
    cells_c = (meta_c.genotype + "|" + meta_c.treatment).values
    s2, dfree = _moderated_variance(expr_c, cells_c)
    pooled_cult = _pooled_effect(expr_c, meta_c, gene_df.index.values, s2, dfree)
    pooled_cult.to_csv(RES/"cultivated_only_pooled_de.csv", index=False)
    pooled_all = de1[de1.comparison == "all_genotypes_pooled: salt_vs_control"]
    sig_all = set(pooled_all.loc[pooled_all.adj_p_value < 0.05, "gene_id"])
    sig_cult = set(pooled_cult.loc[pooled_cult.adj_p_value < 0.05, "gene_id"])
    # also latifolia-excluded but rufipogon-included variant for attribution
    keep2 = [c for c in gene_df.columns if meta_all.loc[c, "genotype"] != "Oryza latifolia"]
    meta2 = meta_all.loc[keep2].reset_index()
    s2b, dfb = _moderated_variance(gene_df[keep2].values.astype(float), (meta2.genotype + "|" + meta2.treatment).values)
    pooled_nolat = _pooled_effect(gene_df[keep2].values.astype(float), meta2, gene_df.index.values, s2b, dfb)
    sig_nolat = set(pooled_nolat.loc[pooled_nolat.adj_p_value < 0.05, "gene_id"])
    e1 = {"n_sig_all8_genotypes": len(sig_all), "n_sig_excl_latofolia_only": len(sig_nolat),
          "n_sig_cultivated_only_excl_both_wild": len(sig_cult),
          "overlap_cultivated_with_all": len(sig_all & sig_cult),
          "jaccard_cultivated_vs_all": len(sig_all & sig_cult) / max(len(sig_all | sig_cult), 1),
          "candidate_genes_cultivated_only": {}}
    for g in ["Os01g0642200", "Os02g0612900", "Os08g0133100", "Os01g0759200"]:
        r1 = pooled_all[pooled_all.gene_id == g]; r2 = pooled_cult[pooled_cult.gene_id == g]
        e1["candidate_genes_cultivated_only"][g] = {
            "all8_log2FC": float(r1.iloc[0].log2fc) if len(r1) else None, "all8_FDR": float(r1.iloc[0].adj_p_value) if len(r1) else None,
            "cultivated_log2FC": float(r2.iloc[0].log2fc) if len(r2) else None, "cultivated_FDR": float(r2.iloc[0].adj_p_value) if len(r2) else None}
    write_json(e1, "experiments/v7/results/cultivated_only_summary.json")
    print(e1, flush=True)

    # E4 genome-wide correlations + unconditional concordance
    pooled = pooled_all.set_index("gene_id")
    mean2 = de2.groupby("gene_id").log2fc.mean()
    common = pooled.index.intersection(mean2.index)
    rows = [{"scope": "all_common_genes", "n": int(len(common)),
             "pearson": float(pearsonr(pooled.loc[common, "log2fc"], mean2[common]).statistic),
             "spearman": float(spearmanr(pooled.loc[common, "log2fc"], mean2[common]).statistic),
             "sign_agreement_unconditional": float((np.sign(pooled.loc[common, "log2fc"]) == np.sign(mean2[common])).mean())}]
    sigdisc = pooled[pooled.adj_p_value < 0.05].index.tolist()
    rows.append({"scope": "discovery_significant_only", "n": len(sigdisc),
                 "pearson": float(pearsonr(pooled.loc[sigdisc, "log2fc"], mean2.loc[sigdisc]).statistic),
                 "spearman": float(spearmanr(pooled.loc[sigdisc, "log2fc"], mean2.loc[sigdisc]).statistic),
                 "sign_agreement_unconditional": float((np.sign(pooled.loc[sigdisc, "log2fc"]) == np.sign(mean2.loc[sigdisc])).mean())})
    for geno in ["FL478", "Hassawi", "Nonabokra", "IR29"]:
        s = de2[de2.genotype == geno].set_index("gene_id")
        cc = pooled.index.intersection(s.index)
        rows.append({"scope": f"per_genotype_{geno}", "n": int(len(cc)),
                     "pearson": float(pearsonr(pooled.loc[cc, "log2fc"], s.loc[cc, "log2fc"]).statistic),
                     "spearman": float(spearmanr(pooled.loc[cc, "log2fc"], s.loc[cc, "log2fc"]).statistic),
                     "sign_agreement_unconditional": float((np.sign(pooled.loc[cc, "log2fc"]) == np.sign(s.loc[cc, "log2fc"])).mean())})
    pd.DataFrame(rows).to_csv(RES/"genomewide_replication_correlations.csv", index=False)
    print(rows[0], flush=True)

    # E5 heterogeneity: per-gene sd of per-genotype log2FC (discovery, cultivated only vs all)
    per = de1[de1.comparison.str.contains("salt_vs_control") & (de1.genotype != "all")]
    het = per.groupby("gene_id").log2fc.agg(["std", "mean", "count"]).rename(columns={"std": "sd_log2FC_across_genotypes", "mean": "mean_log2FC", "count": "n_genotypes"})
    het_cult = per[~per.genotype.isin(WILD)].groupby("gene_id").log2fc.agg(["std", "mean"]).rename(columns={"std": "sd_cultivated", "mean": "mean_cultivated"})
    het = het.join(het_cult)
    for g in ["Os01g0642200", "Os02g0612900", "Os08g0133100", "Os01g0759200"]:
        if g in het.index:
            het.loc[g, "candidate"] = True
    het.reset_index().to_csv(RES/"genotype_heterogeneity.csv", index=False)

    # E3 reverse-excluded paired evaluation splits 42-44 (RF/XGB/HistGB + GNN)
    ds = torch.load(ROOT/"data/processed/candidate_path_dataset.pt", weights_only=False)
    X, y = ds["X"].astype(float), ds["y"].astype(int)
    paths = json.loads((ROOT/"data/processed/candidate_paths.json").read_text())
    path_ids = [p["path_id"] for p in paths]; src = np.array([p["source_gene"] for p in paths])
    payload = torch.load(ROOT/"data/networks/heterogeneous_graph.pt", weights_only=False)
    cfg = load_yaml("config/thresholds.yaml")
    rrows = []
    bar = Progress(3 * 4, "reverse-excluded paired splits 42-44")
    for s in [42, 43, 44]:
        tr, te = gene_disjoint_split(src, y, seed=s)
        train_seqs = {tuple(paths[i]["nodes"]) for i in tr}
        te_r = np.array([i for i in te if tuple(reversed(paths[i]["nodes"])) not in train_seqs])
        for name in ["random_forest", "xgboost", "hist_gradient_boosting"]:
            mdl = make_baselines(s)[name]; mdl.fit(X[tr], y[tr])
            sc = mdl.predict_proba(X[te_r])[:, 1]
            pd.DataFrame({"path_id": [path_ids[i] for i in te_r], "y_pu": y[te_r], "score": sc, "source_gene": src[te_r]}).to_csv(PRED/f"split{s}_{name}_reverse_excluded.csv", index=False)
            m = ranking_metrics(y[te_r], sc)
            rrows.append({"split_seed": s, "model": name, "protocol": "gene_disjoint+reverse_exclusion",
                          "n_test": len(te_r), "n_test_positive": int(y[te_r].sum()), "AUROC_PU": m["AUROC_PU"], "AUPRC_PU": m["AUPRC_PU"], "P@20": m["P@20"]})
            bar.update(1, msg=f"s{s} {name}: {m['AUROC_PU']:.3f}")
        from training.train import train_gnn
        res = train_gnn(payload, paths, X, y, tr, te_r, cfg, seed=s)
        pd.DataFrame({"path_id": [path_ids[i] for i in te_r], "y_pu": y[te_r], "score": res["scores"][te_r], "source_gene": src[te_r]}).to_csv(PRED/f"split{s}_hetero_rgcn_reverse_excluded.csv", index=False)
        m = res["test_metrics"]
        rrows.append({"split_seed": s, "model": "hetero_rgcn", "protocol": "gene_disjoint+reverse_exclusion",
                      "n_train": len(tr), "n_test": len(te_r), "n_test_positive": int(y[te_r].sum()),
                      "AUROC_PU": m["AUROC_PU"], "AUPRC_PU": m["AUPRC_PU"], "P@20": m.get("P@20")})
        bar.update(1, msg=f"s{s} hetero_rgcn: {m['AUROC_PU']:.3f}")
    bar.close("reverse-excluded paired done")
    rdf = pd.DataFrame(rrows); rdf.to_csv(RES/"reverse_excluded_paired.csv", index=False)
    print(rdf.groupby("model")[["AUROC_PU", "AUPRC_PU"]].mean().round(3).to_string(), flush=True)
    phase_done(t, "v7 analyses complete")
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
