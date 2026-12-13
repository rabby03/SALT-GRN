# Model comparison analysis (v6 Phase 6; paired 6-split results in results/combined_6split_results.csv)

## Performance (mean ± sd over six gene-disjoint splits 42–47, identical splits per model)
| Model | AUROC_PU | AUPRC_PU |
|---|---|---|
| XGBoost | 0.961 ± 0.014 | 0.598 ± 0.089 |
| HistGradientBoosting | 0.963 ± 0.013 | 0.615 ± 0.095 |
| Random Forest | 0.956 ± 0.016 | 0.567 ± 0.107 |
| Hetero-RGCN (tuned) | 0.944 ± 0.025 | 0.476 ± 0.107 |

Tree ensembles lead on multi-split means; the GNN is last on both metrics with the largest variance. Paired per-split differences (v4, splits 42–44) were negative on splits 42/43 (split43 CIs exclude zero vs all baselines) and near zero on split 44; v6 splits 45–47 preserve the ordering (see paired_diffs_45_47.csv). **No GNN superiority is claimed anywhere.**

## Complexity & cost (results/model_complexity.csv)
- Hetero-RGCN: state-dict parameter count from `best_model.pt`; training ~40–90 s/split (150 epochs, full-batch message passing on 1,135-node graph); inference is a single forward pass.
- RF: 300 trees; XGBoost: 200 trees depth 4; HistGB: sklearn defaults. Fit/predict wall-times per split are recorded in `expanded_splits_45_47.csv` (tabular models: seconds; GNN dominates cost by ~two orders of magnitude).

## Sensitivity to graph structure
Removing PPI edges, co-expression edges, path attention, or confidence weighting changes GNN performance within noise (v4 variants AUROC_PU 0.945–0.956); homogeneous GCN ≈ hetero R-GCN. Graph learning therefore contributes **provenance and interpretable path structure, not predictive lift**, on this graph/feature set. Removing STRING *features* (tabular) hurts more than removing STRING *edges* (GNN) — the signal lives in path-level evidence counts, which the graph encodes redundantly via co-expression topology.

## Verdict
Preserve the negative result. The GNN remains in the manuscript as an evaluated approach whose failure to beat trees is itself a finding about label-adjacent feature saturation on small evidence graphs.
