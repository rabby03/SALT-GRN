# HGT with joint attention layers (v12) — results

True HGT joint softmax: one softmax over ALL incoming edges per destination/head
(v11 used per-relation softmax), meta-relation Q/K/V projections, learnable
mu_rel priors, edge-type embeddings, residual+LayerNorm (2 layers, 4 heads,
hidden 128); unchanged attention PathEncoder (`use_attention=True`).
Identical protocol/budget to v11/v13 (splits 42–47, seed = split seed, 150 epochs,
lr 0.002, no tuning sweep). Predictions in `predictions/`.

## Reverse-excluded primary protocol (mean ± sd, 6 splits)

| Model | AUROC_PU | AUPRC_PU |
|---|---|---|
| XGBoost | 0.960 ± 0.014 | 0.569 ± 0.111 |
| HistGradientBoosting | 0.960 ± 0.014 | 0.569 ± 0.135 |
| **HGT joint attention (new)** | **0.957 ± 0.024** | **0.595 ± 0.175** |
| HGT per-relation softmax (v11) | 0.952 ± 0.019 | 0.563 ± 0.111 |
| GGNN (v13) | 0.948 ± 0.025 | 0.528 ± 0.140 |
| Random Forest | 0.953 ± 0.017 | 0.516 ± 0.107 |
| Hetero-RGCN | 0.946 ± 0.025 | 0.468 ± 0.092 |

## Paired differences (joint HGT minus comparator, reverse-excluded)

- vs XGBoost: dAUROC −0.003 (3+/3− by split), dAUPRC +0.026 (signs +,−,−,+,−,+)
- vs HistGradientBoosting: dAUROC −0.003, dAUPRC +0.027 (sign-inconsistent)
- vs R-GCN: dAUROC +0.011, dAUPRC +0.128 (5/6 splits positive on AUPRC)
- vs HGT per-relation: dAUROC +0.005, dAUPRC +0.032 (mixed)
- vs GGNN: dAUROC +0.008, dAUPRC +0.067 (mixed)

## Interpretation

Joint attention gives the highest mean AUPRC_PU but with by far the largest
split variance (sd 0.175; per-split range 0.37–0.80) and sign-inconsistent paired
differences against both leading tree ensembles, while AUROC_PU remains below
them. This is not robust superiority over tree ensembles and must not be claimed
as such. It does confirm that attention/gating encoders (HGT > GGNN > R-GCN on
AUPRC_PU means) improve over the manuscript's R-GCN encoder on this circular PU
task. All v11 caveats apply (label reconstruction, no tuning sweep, PU metrics
are not biological accuracy).
