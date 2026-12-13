# GGNN trial (v13) — results

Gated Graph Neural Network encoder (`models/ggnn.py`, pure PyTorch): weight-tied
per-relation message transforms, GRUCell state update, 4 propagation steps,
LayerNorm output; unchanged attention PathEncoder head. Identical protocol to
v11 HGT trial (gene-disjoint splits 42–47, seed = split seed, train-only
standardization, PU loss, 150 epochs, hidden 128, AdamW lr 0.002 wd 1e-4, no
tuning sweep). Predictions saved per split (`predictions/`).

## Reverse-excluded primary protocol (mean ± sd, 6 splits)

| Model | AUROC_PU | AUPRC_PU |
|---|---|---|
| XGBoost | 0.960 ± 0.014 | 0.569 ± 0.111 |
| HistGradientBoosting | 0.960 ± 0.014 | 0.569 ± 0.135 |
| HGT (v11, per-relation softmax) | 0.952 ± 0.019 | 0.563 ± 0.111 |
| **GGNN (new)** | **0.948 ± 0.025** | **0.528 ± 0.140** |
| Random Forest | 0.953 ± 0.017 | 0.516 ± 0.107 |
| Hetero-RGCN (manuscript GNN) | 0.946 ± 0.025 | 0.468 ± 0.092 |

## Paired differences (GGNN minus comparator, reverse-excluded means)

- vs XGBoost: dAUROC −0.012, dAUPRC −0.041 (mixed signs by split)
- vs Hetero-RGCN: dAUROC +0.003, dAUPRC +0.061 (AUPRC positive on 5/6 splits)
- vs HGT (v11): dAUROC −0.003, dAUPRC −0.035

## Interpretation

GGNN sits between the R-GCN and HGT: gating (GRU update, weight-tied propagation)
improves over mean-aggregation R-GCN on AUPRC_PU but does not reach HGT's
attention-based aggregation, and still does not beat the tree ensembles on either
metric. The manuscript's negative result (graph models ≤ tree ensembles on this
circular PU task) is unchanged across R-GCN, GGNN and HGT. Caveats from v11 report
apply unchanged (label reconstruction task, no tuning sweep).
