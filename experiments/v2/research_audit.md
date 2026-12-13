# Research Audit — SALT-GRN v1.2.0 → v2 improvement cycle

## Claim verification table

| Manuscript claim | Experiment | Source code | Existing result | Reproducibility | Scientific concern | Required correction |
|---|---|---|---|---|---|---|
| 305 pooled DE genes (FDR<0.05) | DE tables | preprocessing/differential_expression.py | reports/tables/differential_expression via data/processed/differential_expression.csv (gitignored, regenerable) | verified (regenerated in runs 5-6) | n=3 power limits per-genotype claims | Report pooled + per-genotype separately (done) |
| GNN AUROC_PU 0.955 / AUPRC_PU 0.578 (tuned, 3 seeds) | evaluation_metrics.csv | training/train.py, models/ | hetero_rgcn_path_gnn_PU_mean_seeds row | verified multi-seed in rerun | PU labels, not biological accuracy; no superiority over RF/XGB within noise | Report mean±sd + CIs; no superiority claim (done in v2) |
| RF AUROC_PU 0.965 (split42) | evaluation_metrics.csv | models/baselines.py | random_forest row; multi-split mean 0.959±0.017 | verified; single-split value was optimistic | split variance large (AUPRC sd 0.135) | Report multi-split means (done) |
| Genome-wide replication p<=8e-83, concordance 1.00 | cross_dataset_overlap_gse331250.csv | scripts/cross_dataset_overlap.py | 4 genotypes, overlaps 69-174 | verified recomputed v2 | different genotypes/platform version | Interpret as cross-genotype reproducibility (done) |
| Os01g0642200/Os02g0612900 novel candidates | candidate_evidence_report.md | scripts/validate_top_candidates_gse331250.py | Tier1, replicated 3/4 genotypes | verified + literature nuance: incidental salt-proteomics mentions exist | absence-of-evidence != novel mechanism | Wording corrected in manuscript (done) |
| Causal PC edges (57) | causal_hypotheses.csv | causal/discovery.py | bootstrap freq per edge | verified as hypotheses only | observational, equivalence classes | Tiered hierarchy, no causal claims (done) |
| Graph 1,135 nodes / 1,575 edges, validation valid | graph_statistics.json | graph/build_graph.py | regenerated identical in runs 5-6 | verified | only 1 TF node; 43/250 path sources | Limitations expanded (done) |
| Multi-omics integration | annotation_source_report.json | enrichment/ | STRING 712, KEGG 76 links, TF bridge 665 accessions | partially accurate: transcriptomics + annotations, no measured proteomics/metabolomics | title/terminology overclaim risk | Title changed; abstract scopes evidence (done) |

## Ordered implementation plan (executed)

1. Strict leakage protocols incl. source+target, protein-disjoint, reverse-exclusion, component-disjoint (`experiments/v2_strict_splits.py`).

2. PU prior + label-definition sensitivity (`experiments/pu_analysis.py`).

3. Multi-seed baselines/ablations + GNN variants (`experiments/multiseed_eval.py`).

4. Coverage classification + recovery ceilings (`experiments/v2_coverage_tf.py`, `v2_coverage_recovery.py`).

5. Candidate evidence v2 + causal hierarchy (`experiments/candidate_evidence_v2.py`, `v2_candidates.py`).

6. Title reassessment + manuscript revision (Elsevier cas-dc, local only).


## Key quantified findings
- Leakage (gene-disjoint seed42): 23.2% of test paths share a protein with train; 116 reverse paths.
- PU prior: c=0.68, implied prevalence 0.094 (SCAR caveat).
- Coverage: {'no_STRING_partner_at_threshold': 102, 'traversal_restriction_cap_or_endpoint_rule': 52, 'covered_in_paths': 43, 'identifier_mapping_failure': 35, 'insufficient_graph_connectivity': 18} (cap 4000); ceiling at cap 30000 = 164/250 sources (see coverage_ceiling.json).
