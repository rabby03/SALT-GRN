# Paired Evaluation Report — R1 + R2 (experiments/v4, 2026-12-13)

Protocol: identical gene-disjoint splits (seeds 42/43/44) for hetero R-GCN (tuned config),
Random Forest, XGBoost, HistGradientBoosting. PU labels unchanged from v1/v2.
Predictions saved per test path (`r1_predictions/`, `r2_predictions/`).
Bootstrap: source-gene cluster resampling (500 reps for CIs/diffs), reflecting that paths
sharing a source gene are correlated observations. Original artifacts untouched.

## Verified (unchanged from v1/v2, reconfirmed here)
- RF reverse-excluded comparator reproduces the v2 audit value exactly (AUROC_PU 0.9624, AUPRC_PU 0.4746, split42 protocol).
- Split construction, label definitions, and leakage counts match v3 verification.

## Newly measured (R1, paired identical splits)
Mean ± sd across splits 42/43/44:

| Model | AUROC_PU | AUPRC_PU |
|---|---|---|
| XGBoost | 0.965 ± 0.008 | 0.605 ± 0.088 |
| Random Forest | 0.960 ± 0.017 | 0.560 ± 0.135 (split42 bootstrap CI for AUROC [0.950, 0.979] from v2) |
| HistGradientBoosting | 0.961 ± 0.004 | 0.557 ± 0.058 |
| Hetero R-GCN (tuned) | 0.951 ± 0.027 | 0.506 ± 0.152 |

Per-split AUROC_PU: GNN 0.948 / 0.925 / 0.979 (splits 42/43/44) vs XGBoost 0.960 / 0.961 / 0.974.

**Paired differences (GNN − baseline), cluster-bootstrap 95% CIs:**
- vs RF: split42 −0.017 [−0.060, 0.027]; split43 −0.016 [−0.023, −0.003] (excludes 0); split44 +0.006 [−0.018, 0.058].
- vs XGBoost: split42 −0.012 [−0.049, 0.028]; split43 −0.037 [−0.052, −0.004] (excludes 0); split44 +0.004 [−0.017, 0.057].
- vs HistGB: split42 −0.010 [−0.047, 0.024]; split43 −0.034 [−0.045, −0.006] (excludes 0); split44 +0.014 [−0.013, 0.070].
- Wilcoxon across 3 splits: p = 0.50–0.75 (minimum achievable 0.25 at n=3 — underpowered; reported for completeness, not as evidence).
- GNN seed stability (split42): Spearman ρ = 0.71 (seed43) / 0.84 (seed44) vs seed42; top-100 overlap 85/100 in both cases.

## R2: reverse-path-excluded evaluation (split42 protocol)
116 reverse test paths removed; verified: 0 remaining reverse paths, 0 exact duplicates, 0 source-gene overlap, PU definition unchanged.
- Hetero R-GCN: AUROC_PU 0.952, AUPRC_PU 0.547, P@20 0.60.
- Random Forest (identical protocol): AUROC_PU 0.962, AUPRC_PU 0.475, P@20 0.55.
Reverse-path leakage therefore does not explain the GNN–baseline gap; on this protocol the GNN leads on AUPRC/P@20 and trails on AUROC — mixed, within CIs of the R1 diffs.

## Statistical uncertainty & limitations
- Only 3 outer splits exist (43 distinct source genes in the path dataset); split-level inference is fundamentally weak — CIs above are dominated by which source genes land in test (test positives 35–81 across splits).
- Cluster bootstrap accounts for within-source correlation but cannot create information about unseen source genes; that generalisation gap is the dominant uncertainty.
- PU labels: all metrics are positive-vs-unlabeled discrimination under the SCAR-doubtful experimental-support definition (see v2 audit); none is biological accuracy.
- GNN variance across splits/seeds (AUPRC sd 0.152) exceeds tree baselines — partly optimization variance on a small graph.

## Verdict on the manuscript's methodological contribution
**Not supported as a superiority claim; supported as a framework claim.** Paired evaluation shows the tuned hetero R-GCN does **not** outperform XGBoost/RF/HistGB on identical splits (significantly below them on split43; indistinguishable on splits 42/44). The defensible methodological contribution is the *evaluation and evidence framework* — provenance-aware graph construction, leakage quantification, PU-aware metrics, and independent-dataset replication — not GNN predictive superiority. Manuscript wording ("comparable to Random Forest") should be revised to reflect multi-split means (GNN below tree ensembles on average) before submission. No manuscript changes were made in this cycle, per instructions.

## Files
`r1_paired_results.csv`, `r1_paired_differences.csv`, `r1_statistics.json`, `r2_results.csv`, `r2_verification.json`,
`r1_predictions/` (12 files), `r2_predictions/` (2 files), `reproducibility_manifest.json`. Script: `experiments/v4_paired_eval.py`.
