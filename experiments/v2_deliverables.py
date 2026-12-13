"""Compile Phase-10 deliverables from saved experiment outputs (no new experiments)."""
import sys, json
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import pandas as pd, numpy as np
from utils import ROOT, phase, phase_done, write_json

V2 = ROOT/"experiments/v2"; RES = V2/"results"; RES.mkdir(parents=True, exist_ok=True)

def main():
    t = phase("Phase 10 | deliverable reports + comparison tables")
    # evaluation_comparison.csv: v1 (h64, split42) vs v2 multi-seed/variants/strict
    ev1 = pd.read_csv(ROOT/"reports/tables/evaluation_metrics.csv")
    ms = pd.read_csv(ROOT/"experiments/results/multiseed_baselines.csv")
    gv = pd.read_csv(ROOT/"experiments/results/gnn_variants.csv") if (ROOT/"experiments/results/gnn_variants.csv").exists() else pd.DataFrame()
    strict = pd.read_csv(RES/"strict_splits_rf.csv") if (RES/"strict_splits_rf.csv").exists() else pd.DataFrame()
    rows = []
    for _, r in ev1.iterrows():
        rows.append({"stage": "v1_single_split42", "model_or_protocol": r["model"],
                     "AUROC_PU": r.get("AUROC_PU"), "AUPRC_PU": r.get("AUPRC_PU"), "note": "original pipeline (h64 GNN unless named)"})
    for name, g in ms.groupby("model"):
        rows.append({"stage": "v2_multiseed_mean3splits", "model_or_protocol": name,
                     "AUROC_PU": g.AUROC_PU.mean(), "AUPRC_PU": g.AUPRC_PU.mean(),
                     "AUROC_sd": g.AUROC_PU.std(), "AUPRC_sd": g.AUPRC_PU.std(), "note": "gene-disjoint splits seeds 42-44"})
    if len(gv):
        for _, r in gv.iterrows():
            rows.append({"stage": "v2_gnn_variant_split42", "model_or_protocol": r["variant"],
                         "AUROC_PU": r["AUROC_PU"], "AUPRC_PU": r["AUPRC_PU"], "note": "tuned config unless named; differences within noise"})
    if len(strict):
        for (proto), g in strict[strict.status == "ok"].groupby("protocol"):
            rows.append({"stage": "v2_strict_split_RF", "model_or_protocol": proto,
                         "AUROC_PU": g.AUROC_PU.mean(), "AUPRC_PU": g.AUPRC_PU.mean(),
                         "AUROC_sd": g.AUROC_PU.std(), "AUPRC_sd": g.AUPRC_PU.std(),
                         "note": f"mean over {len(g)} seeds; test positives per seed in strict_splits_rf.csv"})
    comp = pd.DataFrame(rows)
    comp.to_csv(V2/"evaluation_comparison.csv", index=False)
    print(f"evaluation_comparison rows={len(comp)}", flush=True)

    # candidate_ranking.csv (evidence-tier ordered)
    ev2 = pd.read_csv(ROOT/"experiments/results/candidate_evidence_v2.csv")
    tier_rank = {"Tier1_replicated_multi_genotype": 1, "Tier2_replicated_single_genotype": 2,
                 "Tier3_direction_only": 3, "Tier4_insufficient_or_discordant": 4}
    ev2["tier_order"] = ev2.confidence_category.map(tier_rank)
    ev2 = ev2.sort_values(["tier_order", "regulator_rank"])
    ev2.to_csv(V2/"candidate_ranking.csv", index=False)

    # --- research_audit.md ---
    leak_q = json.loads((ROOT/"experiments/results/leakage_quantification.json").read_text())
    pu = json.loads((ROOT/"experiments/results/pu_prior_estimation.json").read_text())
    cov = json.loads((RES/"coverage_summary.json").read_text())
    claim_rows = [
        ("305 pooled DE genes (FDR<0.05)", "DE tables", "preprocessing/differential_expression.py", "reports/tables/differential_expression via data/processed/differential_expression.csv (gitignored, regenerable)", "verified (regenerated in runs 5-6)", "n=3 power limits per-genotype claims", "Report pooled + per-genotype separately (done)"),
        ("GNN AUROC_PU 0.955 / AUPRC_PU 0.578 (tuned, 3 seeds)", "evaluation_metrics.csv", "training/train.py, models/", "hetero_rgcn_path_gnn_PU_mean_seeds row", "verified multi-seed in rerun", "PU labels, not biological accuracy; no superiority over RF/XGB within noise", "Report mean±sd + CIs; no superiority claim (done in v2)"),
        ("RF AUROC_PU 0.965 (split42)", "evaluation_metrics.csv", "models/baselines.py", "random_forest row; multi-split mean 0.959±0.017", "verified; single-split value was optimistic", "split variance large (AUPRC sd 0.135)", "Report multi-split means (done)"),
        ("Genome-wide replication p<=8e-83, concordance 1.00", "cross_dataset_overlap_gse331250.csv", "scripts/cross_dataset_overlap.py", "4 genotypes, overlaps 69-174", "verified recomputed v2", "different genotypes/platform version", "Interpret as cross-genotype reproducibility (done)"),
        ("Os01g0642200/Os02g0612900 novel candidates", "candidate_evidence_report.md", "scripts/validate_top_candidates_gse331250.py", "Tier1, replicated 3/4 genotypes", "verified + literature nuance: incidental salt-proteomics mentions exist", "absence-of-evidence != novel mechanism", "Wording corrected in manuscript (done)"),
        ("Causal PC edges (57)", "causal_hypotheses.csv", "causal/discovery.py", "bootstrap freq per edge", "verified as hypotheses only", "observational, equivalence classes", "Tiered hierarchy, no causal claims (done)"),
        ("Graph 1,135 nodes / 1,575 edges, validation valid", "graph_statistics.json", "graph/build_graph.py", "regenerated identical in runs 5-6", "verified", "only 1 TF node; 43/250 path sources", "Limitations expanded (done)"),
        ("Multi-omics integration", "annotation_source_report.json", "enrichment/", "STRING 712, KEGG 76 links, TF bridge 665 accessions", "partially accurate: transcriptomics + annotations, no measured proteomics/metabolomics", "title/terminology overclaim risk", "Title changed; abstract scopes evidence (done)"),
    ]
    L = ["# Research Audit — SALT-GRN v1.2.0 → v2 improvement cycle\n",
         "## Claim verification table\n",
         "| Manuscript claim | Experiment | Source code | Existing result | Reproducibility | Scientific concern | Required correction |",
         "|---|---|---|---|---|---|---|"]
    for c in claim_rows:
        L.append("| " + " | ".join(x.replace("|", "/") for x in c) + " |")
    L.append("\n## Ordered implementation plan (executed)\n")
    L.append("1. Strict leakage protocols incl. source+target, protein-disjoint, reverse-exclusion, component-disjoint (`experiments/v2_strict_splits.py`).\n")
    L.append("2. PU prior + label-definition sensitivity (`experiments/pu_analysis.py`).\n")
    L.append("3. Multi-seed baselines/ablations + GNN variants (`experiments/multiseed_eval.py`).\n")
    L.append("4. Coverage classification + recovery ceilings (`experiments/v2_coverage_tf.py`, `v2_coverage_recovery.py`).\n")
    L.append("5. Candidate evidence v2 + causal hierarchy (`experiments/candidate_evidence_v2.py`, `v2_candidates.py`).\n")
    L.append("6. Title reassessment + manuscript revision (Elsevier cas-dc, local only).\n")
    L.append(f"\n## Key quantified findings\n- Leakage (gene-disjoint seed42): {leak_q['frac_protein']:.1%} of test paths share a protein with train; {leak_q['reverse_paths_in_test']} reverse paths.\n- PU prior: c={pu['elkan_noto_c_P_s_given_y']:.2f}, implied prevalence {pu['estimated_true_prevalence_P_y_SCAR']:.3f} (SCAR caveat).\n- Coverage: {cov['classification_counts']} (cap 4000); ceiling at cap 30000 = 164/250 sources (see coverage_ceiling.json).\n")
    (V2/"research_audit.md").write_text("\n".join(L))

    # --- leakage_audit.md ---
    L2 = ["# Leakage Audit (v2)\n",
          "## Split comparison (Random Forest, 3 seeds; `experiments/v2/results/strict_splits_rf.csv` + `experiments/results/leakage_splits_rf.csv`)\n",
          "- Random path: AUROC_PU 0.987±0.001, AUPRC_PU 0.858±0.006 — inflated, not usable for biological generalisation claims.\n",
          "- Source-gene-disjoint (primary): 0.960±0.017 / 0.560±0.136.\n",
          "- Source+target-gene-disjoint: feasible; excludes 1,078–1,350 crossing paths; test positives only 17–26 (underpowered); RF AUPRC_PU mean 0.809±0.170 (noisy); tuned GNN (seed42): 0.927/0.417.\n",
          "- Intermediate-protein-disjoint: **effectively infeasible** — excludes 3,562–3,675/4,000 paths; surviving test sets have 2–27 paths (degenerate metrics). Experimental paths concentrate on hub proteins.\n",
          "- Gene-disjoint + reverse-path exclusion: removes 111–116 test paths; metrics nearly unchanged (seed42 AUROC 0.962 vs 0.965) — reverse leakage is real but small.\n",
          "- Component-disjoint (interaction graph excl. co-expression/context hubs, 27 components): 0.966±0.046 / 0.648±0.083; test positives 13–111 by seed — unstable.\n",
          f"\n## Quantified sharing under gene-disjoint (seed42): {leak_q['test_paths_sharing_any_node_with_train']}/{leak_q['n_test']} test paths share ≥1 node with train; {leak_q['n_shared_proteins']} shared proteins; {leak_q['reverse_paths_in_test']} reverse paths; {leak_q['exact_duplicate_paths_in_test']} exact duplicates.\n",
          "\n## Preprocessing leakage\nPath features are unsupervised (DE/graph-derived) and computed once; label-derived feature leakage was found and removed in v1 (experimental-channel features excluded from inputs). GNN feature standardization uses train-fold statistics only (`training/train.py`). Graph construction uses STRING/KEGG/TF annotations independent of PU labels. Residual channel: shared intermediate proteins/pathways (above) — inherent to graph generalisation, now measured rather than hidden.\n",
          "\n## Verdict\nGene-disjoint remains the primary protocol; source+target-disjoint is reported as a stricter secondary (underpowered); protein-disjoint is infeasible at this scale and is reported as a limitation, not used for model selection.\n"]
    (V2/"leakage_audit.md").write_text("\n".join(L2))

    # --- tf_mapping_report.md ---
    tfp = json.loads((RES/"tf_evidence_probes.json").read_text())
    L3 = ["# TF Mapping Report (v2)\n",
          "## Sources attempted\n",
          "- PlantTFDB Osj TF list: retrieved (2,408 TFs, LOC_Os IDs). Direct ID matching to MSU loci: 0/250 seeds (identifier systems differ).\n",
          "- STRING UniProt bridge: 665 TF accessions resolved; seed overlap = 1 TF-annotated seed (adopted in v1 graph).\n",
          "- STRING 5-digit LOC forms for unresolved seeds: 0/30 resolved (tested, rejected).\n",
          "- GO TF-activity terms (GO:0003700 etc.) in existing QuickGO annotations: +4 seeds (Os05g0395600, Os06g0101800, Os07g0158500, Os11g0658700), mostly IEA evidence — tested, **not adopted** (would change graph for marginal, low-evidence gain; recorded in `tf_go_test.json`).\n",
          "- UniProt gene-name search for 37 STRING-unresolved seeds: 0 recovered.\n"]
    for p in tfp["probes"]:
        L3.append(f"- {p['source']}: {p['status']}" + (f" — {str(p.get('error',''))[:140]}" if p.get("error") else f" — hits={p.get('hit_count')}") + "\n")
    L3.append("\n## Conclusion\n" + tfp["conclusion"] + "\nTF family membership $\u2260$ regulation. No direct TF-target edges were fabricated; the network is an evidence-integrated association network with exactly 1 TF-annotated seed node in the v1 graph. Any future adoption of GO-derived TF annotation (+4 seeds) should be via a new graph version with full revalidation, not silent patching.\n")
    (V2/"tf_mapping_report.md").write_text("\n".join(L3))
    print("deliverable reports written", flush=True)
    phase_done(t, "v2 deliverables compiled")
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
