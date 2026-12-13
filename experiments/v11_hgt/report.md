# HGT trial (v11) — results

Heterogeneous Graph Transformer encoder (`models/hgt.py`, pure PyTorch, per-relation
softmax simplification disclosed in code) + unchanged attention PathEncoder.
Protocol identical to primary comparison: gene-disjoint splits 42–47, model seed =
split seed, train-only standardization, PU loss (pos_weight capped 20), 150 epochs,
hidden 128 / 4 heads / 2 layers, AdamW lr 0.002 wd 1e-4. No tuning sweep for HGT
(matched R-GCN budget; R-GCN had sweep + nested selection, so if anything this
favours the R-GCN). Predictions saved per split (`predictions/`).

## Reverse-excluded primary protocol (mean ± sd, 6 splits)

| Model | AUROC_PU | AUPRC_PU |
|---|---|---|
| XGBoost | 0.960 ± 0.014 | 0.569 ± 0.111 |
| HistGradientBoosting | 0.960 ± 0.014 | 0.569 ± 0.135 |
| **HGT (new)** | **0.952 ± 0.019** | **0.563 ± 0.111** |
| Random Forest | 0.953 ± 0.017 | 0.516 ± 0.107 |
| Hetero-RGCN (manuscript GNN) | 0.946 ± 0.025 | 0.468 ± 0.092 |

## Paired differences (HGT minus comparator, reverse-excluded, per-split means)

- vs XGBoost: dAUROC −0.008, dAUPRC −0.006 (mixed signs across splits)
- vs HistGradientBoosting: dAUROC −0.008, dAUPRC −0.005
- vs Random Forest: dAUROC −0.001, dAUPRC +0.047
- vs Hetero-RGCN: dAUROC +0.006, dAUPRC +0.096 (AUPRC positive on all 6 splits: +0.024…+0.184)

## Interpretation

HGT improves over the manuscript's R-GCN, consistently on AUPRC_PU, and essentially
ties the tree ensembles' leading pair on AUPRC_PU (0.563 vs 0.569) while remaining
below them on AUROC_PU. It does **not** outperform XGBoost/HistGradientBoosting on
either metric (paired differences negative on both, mixed by split), so the
manuscript's central negative result — graph models do not beat tree ensembles on
this PU task — survives the stronger architecture. Caveats unchanged: the task is
label-reconstruction of STRING-defined positives (circularity/entaglement results
apply to HGT equally; HGT reads the same label-defining edges), PU metrics are not
biological accuracy, and no HGT hyperparameter sweep was run.
