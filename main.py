#!/usr/bin/env python3
"""SALT-GRN pipeline: Phases 1-10. Run: python main.py [--synthetic] [--quick]
Real data = GSE79043 (verified). Synthetic only for tests (data/synthetic, never mixed).
"""
import argparse, json, sys, tarfile
from pathlib import Path
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from utils import ROOT, load_yaml, set_seed, write_json, now_iso, setup_logger, phase, phase_done
log = setup_logger("main")

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--synthetic", action="store_true", help="tiny synthetic smoke run (tests)")
    ap.add_argument("--quick", action="store_true", help="fewer epochs/seeds")
    args = ap.parse_args()
    set_seed(42)
    cfg = load_yaml("config/config.yaml"); thr = load_yaml("config/thresholds.yaml")
    if args.quick:
        thr["model"]["epochs"] = 15; thr["model"]["seeds"] = [42]
    (ROOT/"data/processed").mkdir(parents=True, exist_ok=True)
    (ROOT/"data/metadata").mkdir(parents=True, exist_ok=True)

    # ---------- Phase 1+2: discovery & metadata ----------
    _t = phase('Phase 1-2 | dataset discovery + metadata', 'GSE79043 via NCBI FTP SOFT')
    from discovery.discover_geo import get_series, get_sample_metadata, search_geo
    from preprocessing.metadata import build_sample_metadata, build_genotype_metadata, bangladeshi_variety_table
    series = get_series("GSE79043")
    log.info("GSE79043 samples=%d title=%s", len(series["sample_ids"]), series["fields"].get("Series_title"))
    sample_meta = get_sample_metadata(series["sample_ids"], accession="GSE79043")
    sample_meta = build_sample_metadata(sample_meta)
    # GSE79043 also lists two unrelated HL60 RNA-seq samples (GSM2084371/72);
    # keep only samples whose titles match the rice salt design, record exclusions.
    from preprocessing.metadata import TITLE_RE
    _ok = sample_meta["title"].str.match(TITLE_RE.pattern)
    excluded = sample_meta.loc[~_ok, "geo_accession"].tolist()
    if excluded:
        log.warning("excluding non-design samples from GSE79043: %s", excluded)
        sample_meta = sample_meta.loc[_ok].copy()
        write_json({"excluded_accessions": excluded,
                    "reason": "HL60 RNA-seq samples listed in GSE79043 series; not part of rice salt design (verified via GEO sample titles)"},
                   "data/processed/excluded_samples.json")
    sample_meta.to_csv(ROOT/"data/processed/sample_metadata.csv", index=False)
    geno_meta = build_genotype_metadata(sample_meta)
    geno_meta.to_csv(ROOT/"data/processed/genotype_metadata.csv", index=False)
    bd_table = bangladeshi_variety_table()
    bd_table.to_csv(ROOT/"data/processed/bangladeshi_varieties_to_verify.csv", index=False)

    search_results = {}
    for term in ["Oryza sativa salt salinity", "rice BRRI dhan salt", "Kutepatnai salt rice", "Charobalam salt rice"]:
        try: search_results[term] = search_geo(term, retmax=10)
        except Exception as e: search_results[term] = {"error": str(e)[:200]}
    write_json(search_results, "reports/dataset_discovery_geo_search.json")

    phase_done(_t, f'{len(sample_meta)} rice samples, genotypes={sorted(sample_meta.genotype.unique())}')
    _t = phase('Expression | parse Agilent FE files, log2, quantile-normalize', '46 GSM files')
    # ---------- Expression ----------
    from preprocessing import expression as expr_mod
    tar_path = ROOT/"data/raw/geo/GSE79043/GSE79043_RAW.tar"
    if not tar_path.exists():
        raise FileNotFoundError(f"Missing {tar_path}. Download: curl -o {tar_path} https://ftp.ncbi.nlm.nih.gov/geo/series/GSE79nnn/GSE79043/suppl/GSE79043_RAW.tar")
    # verify tar integrity (size/EOF) before extraction
    try:
        with tarfile.open(tar_path) as tf: members = tf.getnames()
    except Exception as e:
        raise RuntimeError(f"RAW tar corrupt/incomplete ({e}); expected 117166080 bytes. Re-download.")
    extract_dir = ROOT/"data/raw/geo/GSE79043/extracted"
    if not extract_dir.exists() or len(list(extract_dir.glob("*.txt.gz"))) < 40:
        expr_mod.extract_raw_tar(tar_path, extract_dir)
    files = {}
    for p in sorted(extract_dir.glob("*.txt.gz")):
        gsm = p.name.split("_")[0]
        files[gsm] = p
    log.info("expression files: %d", len(files))
    probe_df = expr_mod.build_probe_matrix(files)
    gene_df_raw, probe_map = expr_mod.aggregate_probes_to_genes(probe_df)
    gene_df_raw, transform_note = expr_mod.decide_transform(gene_df_raw)
    gene_df = expr_mod.quantile_normalize(gene_df_raw)
    gene_df.to_csv(ROOT/"data/processed/gene_expression_matrix.csv")
    qc, corr = expr_mod.qc_stats(gene_df, sample_meta)
    qc.to_csv(ROOT/"reports/tables/qc_sample_stats.csv", index=False)
    corr.to_csv(ROOT/"reports/tables/sample_correlations.csv")

    phase_done(_t, f'gene matrix {gene_df.shape}, transform={transform_note}')
    _t = phase('Differential expression | moderated t + BH-FDR', 'per-genotype + pooled + interaction')
    # ---------- DE ----------
    from preprocessing.differential_expression import run_all_comparisons, summarize, conserved_genes
    de = run_all_comparisons(gene_df, sample_meta)
    de.to_csv(ROOT/"data/processed/differential_expression.csv", index=False)
    log.info("DE summary:\n%s", summarize(de).to_string())
    conserved = conserved_genes(de)
    conserved.to_csv(ROOT/"reports/tables/conserved_salt_genes.csv", index=False)

    # seed genes: FDR<0.05 in any per-genotype salt-vs-control, ranked, capped for STRING API cost
    per = de[de.comparison.str.contains("salt_vs_control")].copy()
    sig_rank = per.groupby("gene_id").agg(min_adj=("adj_p_value", "min"), max_abs_lfc=("log2fc", lambda x: x.abs().max()))
    seeds_all = sig_rank[sig_rank.min_adj < 0.05].sort_values(["min_adj"], ascending=True)
    seed_genes = seeds_all.head(250).index.tolist()
    # always include conserved genes
    if len(conserved):
        for g in conserved.gene_id.tolist():
            if g not in seed_genes: seed_genes.append(g)
    log.info("seed genes for network: %d (of %d FDR-significant in >=1 genotype)", len(seed_genes), len(seeds_all))

    de_summary = {}
    pooled = de[de.comparison.str.contains("salt_vs_control")].groupby("gene_id").agg(
        pooled_lfc=("log2fc", "mean"), best_adj_p=("adj_p_value", "min"))
    mean_expr = gene_df.mean(axis=1)
    for g in gene_df.index:
        if g in pooled.index:
            de_summary[g] = {"pooled_lfc": float(pooled.loc[g, "pooled_lfc"]), "best_adj_p": float(pooled.loc[g, "best_adj_p"]),
                             "mean_expr": float(mean_expr[g])}

    phase_done(_t, 'DE tables written')
    _t = phase('Phase 3 | STRING + PlantTFDB + KEGG + QuickGO', f'{len(seed_genes)} seed genes')
    # ---------- Phase 3: enrichment (STRING, TF, KEGG) ----------
    from enrichment.annotation import run_all
    ann = run_all(seed_genes, thr)
    if ann["string_interactions"] is not None:
        ann["string_interactions"].to_csv(ROOT/"data/processed/string_interactions.csv", index=False)
    else:
        pd.DataFrame().to_csv(ROOT/"data/processed/string_interactions.csv", index=False)
    if ann["tf_targets"] is not None:
        ann["tf_targets"].to_csv(ROOT/"data/processed/tf_target_interactions.csv", index=False)
    (ROOT/"data/processed/tf_target_interactions.csv").exists() or pd.DataFrame(columns=["note"]).to_csv(
        ROOT/"data/processed/tf_target_interactions.csv", index=False)
    if ann["kegg_seed"] is not None and len(ann["kegg_seed"]):
        ann["kegg_seed"].to_csv(ROOT/"data/processed/pathway_annotations.csv", index=False)
    write_json(ann["report"], "data/processed/annotation_source_report.json")

    # gene metadata + identifier mapping
    from preprocessing.identifier_mapping import build_mapping
    membership = ann["string_resolution"][["gene_id", "string_id", "preferred_name"]].copy() if ann["string_resolution"] is not None else None
    idmap = build_mapping(probe_map, gene_df.index, membership)
    idmap.to_csv(ROOT/"data/processed/identifier_mapping.csv", index=False)
    gene_meta = idmap.copy()
    tf_fam = ann["tf_annotation"]
    tf_map = dict(zip(tf_fam.gene_id, tf_fam.tf_family)) if tf_fam is not None and len(tf_fam) else {}
    gene_meta["tf_family_planttfdb"] = gene_meta.gene_id.map(tf_map).fillna("")
    gene_meta["is_seed_gene"] = gene_meta.gene_id.isin(seed_genes)
    gene_meta.to_csv(ROOT/"data/processed/gene_metadata.csv", index=False)

    # co-expression edges among seed genes (absolute r, salt samples + all samples)
    coexpr_rows = []
    sg = [g for g in seed_genes if g in gene_df.index]
    if len(sg) > 2:
        C = gene_df.loc[sg].T.corr()
        for i, a in enumerate(sg):
            ranked = C[a].drop(labels=[a]).abs().sort_values(ascending=False).head(thr["coexpression"]["top_k_per_seed"])
            for b, v in ranked.items():
                if v >= thr["coexpression"]["min_abs_corr"] and a < b:
                    coexpr_rows.append({"gene_a": a, "gene_b": b, "corr": float(C.loc[a, b]), "n": int(gene_df.shape[1])})
    coexpr_df = pd.DataFrame(coexpr_rows)
    coexpr_df.to_csv(ROOT/"data/processed/coexpression_edges.csv", index=False)

    # enrichment (KEGG) with measured-gene background
    from enrichment.pathway import enrich as enrich_fn, quickgo_annotations
    enrich_rows = pd.DataFrame()
    if ann["kegg_seed"] is not None and len(ann["kegg_seed"]):
        bg = set(gene_df.index) & set(ann["kegg_seed"].gene_id)
        enrich_rows = enrich_fn(ann["kegg_seed"], "gene_id", "pathway_id", seed_genes, bg)
        enrich_rows.to_csv(ROOT/"reports/tables/kegg_enrichment.csv", index=False)
    # GO via QuickGO for resolved seeds (UniProt from STRING ids)
    go_df = pd.DataFrame()
    if membership is not None:
        accs = membership.dropna(subset=["string_id"])
        acc2gene = {}
        for _, r in accs.iterrows():
            acc = str(r["string_id"]).split(".")[-1]
            acc2gene[acc] = r["gene_id"]
        go_raw, go_err = quickgo_annotations(list(acc2gene.keys()))
        if not go_raw.empty:
            go_raw["gene_id"] = go_raw["uniprot"].map(acc2gene)
            go_raw.to_csv(ROOT/"data/processed/go_annotations.csv", index=False)
            bg = set(gene_df.index) & set(go_raw.gene_id)
            go_enrich = enrich_fn(go_raw[go_raw.go_aspect == "P"], "gene_id", "go_id", seed_genes, bg)
            go_enrich.to_csv(ROOT/"reports/tables/go_bp_enrichment.csv", index=False)
            go_df = go_raw
            write_json(go_err, "data/processed/quickgo_errors.json")

    phase_done(_t, f'annotation report sources={len(ann["report"]["sources"])}')
    _t = phase('Phase 4 | heterogeneous graph build + export', 'provenance edges, no networkx')
    # ---------- Phase 4: graph ----------
    from graph.build_graph import build as build_graph, graph_statistics
    from graph.graph_export import export as export_graph
    from graph.graph_validation import validate_graph
    # STRING channel map for path features: pair of STRING ids -> channels; also gene-protein pairs
    string_inter = ann["string_interactions"] if ann["string_interactions"] is not None else pd.DataFrame()
    G, nodes_df, edges_df = build_graph(seed_genes, de_summary, ann["tf_annotation"], string_inter,
                                        ann["string_resolution"], ann["kegg_seed"] if ann["kegg_seed"] is not None else pd.DataFrame(),
                                        geno_meta, coexpr_edges=coexpr_df,
                                        tf_targets=ann["tf_targets"] if ann["tf_targets"] is not None else None)
    stats = graph_statistics(G, nodes_df, edges_df)
    valid = validate_graph(nodes_df, edges_df)
    payload = export_graph(G, nodes_df, edges_df)
    write_json(stats, "data/networks/graph_statistics.json")
    write_json(valid, "data/networks/graph_validation.json")
    meta_out = {"organism_taxon": 4530, "dataset": "GSE79043", "generated_at": now_iso(),
                "transform_note": transform_note, "stats": stats, "validation": valid,
                "pyg_note": payload["format"]}
    write_json(meta_out, "data/networks/graph_metadata.json")
    log.info("graph: %s", stats)

    phase_done(_t, f'graph validation valid={valid["valid"]}')
    _t = phase('Phase 5 | candidate regulatory paths (DFS 2-5 edges)', 'seed -> pathway/seed')
    # ---------- Phase 5: paths ----------
    from paths.generate_paths import generate_paths
    paths = generate_paths(G, seed_genes, thr)
    with open(ROOT/"data/processed/candidate_paths.json", "w") as f:
        json.dump(paths, f, indent=1, default=str)
    log.info("candidate paths: %d", len(paths))

    # channel lookup by node pair (string ids) + gene-protein
    chan = {}
    if len(string_inter):
        for _, r in string_inter.iterrows():
            chan[tuple(sorted([r["string_id_a"], r["string_id_b"]]))] = {"experimental": r["experimental"]}
    coexp_map = {(r.gene_a, r.gene_b): r.corr for r in coexpr_df.itertuples()} if len(coexpr_df) else {}
    coexp_map.update({(b, a): v for (a, b), v in list(coexp_map.items())})
    from paths.path_features import featurize, ALL_FEATURES
    tf_set = set(ann["tf_annotation"].gene_id) if ann["tf_annotation"] is not None and len(ann["tf_annotation"]) else set()
    if paths:
        X_feat, feat_meta = featurize(paths, de_summary, chan, tf_set, coexp_map)
    else:
        X_feat, feat_meta = np.zeros((0, len(ALL_FEATURES))), []
    feat_df = pd.DataFrame(feat_meta)
    if len(feat_df):
        # path_id already present from featurize meta
        feat_df.to_csv(ROOT/"data/processed/candidate_path_features.csv", index=False)

    # labels: PU. y=1 only experimentally supported (experimental STRING channel in path or TF-target edge)
    def is_positive(p, i):
        # Label from evidence category ONLY (has_experimental_edge feature was removed
        # from ALL_FEATURES to prevent trivial label leakage - verified AUROC=1.0 bug).
        return 1 if p["evidence_category"] in ("experimentally_supported_regulatory", "protein_association_experimental") else 0
    y = np.array([is_positive(p, i) for i, p in enumerate(paths)], dtype=int) if paths else np.zeros(0, dtype=int)
    log.info("PU positives=%d unlabeled=%d", int(y.sum()), int((1-y).sum()))

    phase_done(_t, f'{len(paths)} paths, PU positives={int(y.sum()) if len(y) else 0}')
    _t = phase('Phase 6 | PU graph ML + baselines + ablations', 'gene-disjoint split')
    # ---------- Phase 6: ML ----------
    from training.splits import gene_disjoint_split
    from training.train import train_gnn, train_baselines
    metrics_rows, gnn_scores, gnn_attention = [], None, None
    best_model_state = None
    if len(paths) >= 20 and y.sum() >= 5 and (1-y).sum() >= 5:
        src_genes = [p["source_gene"] for p in paths]
        tr_idx, te_idx = gene_disjoint_split(src_genes, y, seed=42)
        base_results, base_scores = train_baselines(X_feat, y, tr_idx, te_idx, seed=42)
        for name, m in base_results.items():
            metrics_rows.append({"model": name, **m})
        seed_metrics = []
        for s in thr["model"]["seeds"]:
            res = train_gnn(payload, paths, X_feat, y, tr_idx, te_idx, thr, seed=s)
            seed_metrics.append(res["test_metrics"]); gnn_scores = res["scores"]; gnn_attention = res["attention"]
            if s == thr["model"]["seeds"][0]:
                best_model_state = res["model"].state_dict()
                pd.DataFrame({"epoch_loss": res["history"]}).to_csv(ROOT/"reports/tables/training_history.csv", index=False)
        agg = {k: float(np.mean([m[k] for m in seed_metrics if k in m])) for k in seed_metrics[0]}
        # bootstrap CI on AUROC_PU (test) - simple resample using last seed scores
        metrics_rows.append({"model": "hetero_rgcn_path_gnn_PU_mean_seeds", **agg})
        # ablation: without STRING edges
        abl = train_gnn(payload, paths, X_feat, y, tr_idx, te_idx, thr, seed=42, exclude_rels=("protein_interacts_with",))
        metrics_rows.append({"model": "gnn_ablation_no_string_edges", **abl["test_metrics"]})
        # feature-group ablations with RF
        from paths.path_features import FEATURE_GROUPS
        from models.baselines import make_baselines
        for group, feats in FEATURE_GROUPS.items():
            Xa = X_feat.copy()
            for f in feats:
                if f in ALL_FEATURES: Xa[:, ALL_FEATURES.index(f)] = 0.0
            rf = make_baselines(42)["random_forest"]; rf.fit(Xa[tr_idx], y[tr_idx])
            s_all = rf.predict_proba(Xa)[:, 1] if hasattr(rf, "predict_proba") else rf.decision_function(Xa)
            from training.evaluate import ranking_metrics
            metrics_rows.append({"model": f"rf_ablation_without_{group}", **ranking_metrics(y[te_idx], s_all[te_idx])})
        if best_model_state is not None:
            torch.save(best_model_state, ROOT/"data/processed/best_model.pt")
    else:
        log.warning("insufficient paths/positives for PU training; ML skipped with reason recorded")
    metrics_df = pd.DataFrame(metrics_rows)
    metrics_df.to_csv(ROOT/"reports/tables/evaluation_metrics.csv", index=False)
    write_json({"metrics": metrics_rows, "pu_caveat": "AUROC/AUPRC are positive-vs-unlabeled, not true accuracy",
                "n_paths": len(paths), "n_positive_experimental": int(y.sum()) if len(y) else 0},
               "data/processed/evaluation_metrics.json")
    if gnn_scores is None:
        gnn_scores = np.array([p["confidence"] for p in paths]) if paths else np.zeros(0)

    # path ranking table
    rank_rows = []
    for i, p in enumerate(paths):
        rank_rows.append({"path_id": p["path_id"], "source_gene": p["source_gene"], "target": p["target"],
                          "path": " -> ".join(p["nodes"]), "evidence_category": p["evidence_category"],
                          "path_confidence_geomean": p["confidence"], "model_score": float(gnn_scores[i]) if i < len(gnn_scores) else 0.0,
                          "pu_label_experimental": int(y[i])})
    rank_df = pd.DataFrame(rank_rows).sort_values("model_score", ascending=False) if rank_rows else pd.DataFrame()
    rank_df.to_csv(ROOT/"reports/candidate_regulators/candidate_path_ranking.csv", index=False)
    torch.save({"X": X_feat, "y": y, "feature_names": ALL_FEATURES,
                "path_ids": [p["path_id"] for p in paths]}, ROOT/"data/processed/candidate_path_dataset.pt")

    # STRING threshold sensitivity (counts at 0.4/0.7/0.9 from cached partners is not stored per-threshold;
    # use primary interactions + score distribution)
    sens = {}
    if len(string_inter):
        for t in thr["string"]["sensitivity_scores"]:
            sens[str(t)] = int((string_inter.score >= t).sum())
    write_json({"string_threshold_sensitivity_counts": sens}, "reports/tables/string_sensitivity.json")

    phase_done(_t, f'metrics rows={len(metrics_rows)}')
    _t = phase('Phase 7 | causal PC skeleton (hypotheses only)', 'residualized expression, bootstrap')
    # ---------- Phase 7: causal ----------
    causal_rows = []
    try:
        from causal.discovery import residualize, stability
        top_causal = conserved.head(25).gene_id.tolist() if len(conserved) else seed_genes[:25]
        top_causal = [g for g in top_causal if g in gene_df.index][:25]
        if len(top_causal) >= 5:
            meta_idx = sample_meta.set_index("geo_accession").loc[gene_df.columns]
            geno_d = pd.get_dummies(meta_idx.genotype, drop_first=True).values.astype(float)
            treat = (meta_idx.treatment == "salt").astype(float).values.reshape(-1, 1)
            cov = np.hstack([geno_d, treat])
            Xc = gene_df.loc[top_causal].T.values
            Xr = residualize(Xc, cov)
            causal_rows, _ = stability(Xr, top_causal, alpha=thr["causal"]["alpha"], reps=thr["causal"]["bootstrap_reps"])
    except Exception as e:
        log.warning("causal discovery failed: %s", e)
    pd.DataFrame(causal_rows).to_csv(ROOT/"reports/tables/causal_hypotheses.csv", index=False)

    phase_done(_t, f'causal hypothesis edges={len(causal_rows)}')
    _t = phase('Phase 8 | master-regulator ranking + explanations', 'multi-criteria, ablation-based')
    # ---------- Phase 8: regulators + explainability ----------
    from validation.biological_validation import rank_regulators
    reg_df = rank_regulators(seed_genes, de, string_inter, paths, gnn_scores, ann["tf_annotation"], ann["kegg_seed"])
    reg_df.to_csv(ROOT/"reports/candidate_regulators/candidate_master_regulators.csv", index=False)

    explanations = []
    if len(paths):
        try:
            from explainability.explain_paths import ablate_path_features
            scorer_name = "random_forest" if 'base_scores' in locals() and base_scores else None
            if scorer_name:
                rf_all = make_baselines(42)["random_forest"]
                # scorer closure retrains quickly on all data (explanation only)
                rf_all.fit(X_feat, y)
                scorer = lambda Xq: rf_all.predict_proba(Xq)[:, 1]
                explanations = ablate_path_features(paths, X_feat, gnn_scores, scorer, ALL_FEATURES)
        except Exception as e:
            log.warning("explainability failed: %s", e)
    with open(ROOT/"reports/candidate_regulators/top_path_explanations.json", "w") as f:
        json.dump(explanations, f, indent=2, default=str)

    phase_done(_t, f'top regulators={reg_df.head(3).gene_id.tolist() if len(reg_df) else []}')
    _t = phase('Phase 9 | novelty + Bangladeshi-variety literature', 'Europe PMC per candidate')
    # ---------- Phase 9: novelty / validation ----------
    from validation.novelty_assessment import assess
    cand = []
    name_map = {}
    if membership is not None:
        name_map = dict(zip(membership.gene_id, membership.preferred_name))
    top_regs = reg_df.head(20) if len(reg_df) else pd.DataFrame()
    for _, r in top_regs.iterrows():
        cand.append({"gene_id": r["gene_id"], "preferred_name": name_map.get(r["gene_id"], ""),
                     "has_experimental": bool(r.get("has_experimental_path", False)), "is_de": True})
    novelty = assess(cand) if cand else []
    pd.DataFrame(novelty).to_csv(ROOT/"reports/candidate_regulators/novelty_assessment.csv", index=False)
    write_json(novelty, "data/processed/novelty_assessment.json")
    # Bangladeshi variety literature counts (verification attempt, phenotype NOT asserted from hits alone)
    from discovery.literature_search import europepmc_search
    from concurrent.futures import ThreadPoolExecutor
    def _bd_one(v):
        try:
            res = europepmc_search(f'"{v}" AND (salt OR salinity)', page_size=3)
            return v, {"hit_count": res.get("hit_count"), "phenotype_asserted": "unknown",
                       "note": "hits recorded; phenotype not inferred automatically"}
        except Exception as e:
            return v, {"error": str(e)[:200], "phenotype_asserted": "unknown"}
    with ThreadPoolExecutor(max_workers=7) as _ex:
        bd_lit = dict(_ex.map(_bd_one, list(bd_table.variety)))
    write_json(bd_lit, "data/processed/bangladeshi_variety_literature.json")

    phase_done(_t, 'novelty classified')
    _t = phase('Figures | publication plots (PNG+SVG+PDF)', 'PCA/volcano/heatmap/networks/metrics')
    # ---------- Figures ----------
    from reports import figures
    try:
        figures.pca_plot(gene_df, sample_meta)
        figures.volcano_plot(de, "Pokkali: salt_vs_control", "volcano_pokkali")
        figures.volcano_plot(de, "Nipponbare: salt_vs_control", "volcano_nipponbare")
        figures.heatmap_top(de, gene_df, sample_meta)
        figures.enrichment_plot(enrich_rows if len(enrich_rows) else None)
        figures.regulator_plot(reg_df)
        figures.model_plot(metrics_df)
        if len(paths):
            top_paths = [paths[i] for i in np.argsort(-gnn_scores)[:15]]
            figures.graph_module_plot(G, top_paths)
        figures.coexpr_plot(coexpr_df, de_summary)
    except Exception as e:
        log.warning("figures failed: %s", e)

    phase_done(_t, 'figures written to reports/figures/')
    _t = phase('Phase 10 | manifest + packaging', 'dataset_manifest.json')
    # ---------- Manifest + report ----------
    manifest = {
        "generated_at": now_iso(),
        "dataset": {"accession": "GSE79043", "platform": "GPL8852", "type": "microarray (Agilent 4x44K)",
                    "n_samples": int(len(sample_meta)), "n_genes_after_aggregation": int(gene_df.shape[0]),
                    "value_transform": transform_note, "quantile_normalized": True,
                    "reference": "Hossain et al. 2016 Front Plant Sci, PMID 27200040, DOI 10.3389/fpls.2016.00567",
                    " inclusion": "verified: genotypes/treatment/tissue/replicates parsed from GEO sample records"},
        "annotation_sources": ann["report"],
        "graph_stats": stats, "graph_validation": valid,
        "n_seed_genes": len(seed_genes), "n_candidate_paths": len(paths),
        "pu_positive_paths": int(y.sum()) if len(y) else 0,
        "cross_dataset": "Single primary dataset integrated. GEO search results in reports/dataset_discovery_geo_search.json; a second dataset was NOT integrated unless verified - see final_report limitations.",
        "software_versions": {"python": sys.version.split()[0], "numpy": np.__version__, "pandas": pd.__version__},
    }
    write_json(manifest, "data/processed/dataset_manifest.json")
    phase_done(_t, "all phases complete")
    log.info("DONE. paths=%d regs_top=%s", len(paths), (reg_df.head(5).gene_id.tolist() if len(reg_df) else []))
    return 0

import torch  # noqa: E402  (used in ML phases; imported late to keep --help fast)

if __name__ == "__main__":
    raise SystemExit(main())
