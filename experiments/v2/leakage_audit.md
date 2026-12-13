# Leakage Audit (v2)

## Split comparison (Random Forest, 3 seeds; `experiments/v2/results/strict_splits_rf.csv` + `experiments/results/leakage_splits_rf.csv`)

- Random path: AUROC_PU 0.987±0.001, AUPRC_PU 0.858±0.006 — inflated, not usable for biological generalisation claims.

- Source-gene-disjoint (primary): 0.960±0.017 / 0.560±0.136.

- Source+target-gene-disjoint: feasible; excludes 1,078–1,350 crossing paths; test positives only 17–26 (underpowered); RF AUPRC_PU mean 0.809±0.170 (noisy); tuned GNN (seed42): 0.927/0.417.

- Intermediate-protein-disjoint: **effectively infeasible** — excludes 3,562–3,675/4,000 paths; surviving test sets have 2–27 paths (degenerate metrics). Experimental paths concentrate on hub proteins.

- Gene-disjoint + reverse-path exclusion: removes 111–116 test paths; metrics nearly unchanged (seed42 AUROC 0.962 vs 0.965) — reverse leakage is real but small.

- Component-disjoint (interaction graph excl. co-expression/context hubs, 27 components): 0.966±0.046 / 0.648±0.083; test positives 13–111 by seed — unstable.


## Quantified sharing under gene-disjoint (seed42): 1119/1119 test paths share ≥1 node with train; 73 shared proteins; 116 reverse paths; 0 exact duplicates.


## Preprocessing leakage
Path features are unsupervised (DE/graph-derived) and computed once; label-derived feature leakage was found and removed in v1 (experimental-channel features excluded from inputs). GNN feature standardization uses train-fold statistics only (`training/train.py`). Graph construction uses STRING/KEGG/TF annotations independent of PU labels. Residual channel: shared intermediate proteins/pathways (above) — inherent to graph generalisation, now measured rather than hidden.


## Verdict
Gene-disjoint remains the primary protocol; source+target-disjoint is reported as a stricter secondary (underpowered); protein-disjoint is infeasible at this scale and is reported as a limitation, not used for model selection.
