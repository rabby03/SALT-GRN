# PU learning audit (v6 Phase 2)

## Task definition (unchanged)
Positives = paths containing an experimental-channel STRING edge (`protein_association_experimental`, 256/4,000). All other paths are **unlabeled**, never biological negatives. Metrics are positive-vs-unlabeled discrimination (AUROC_PU/AUPRC_PU), not biological accuracy or P(salt tolerance).

## SCAR assessment
Elkan–Noto c = 0.685 (bootstrap 95% CI [0.650, 0.723] over CV positive predictions, v6). Implied true prevalence P(y=1) = 0.064/c ∈ [0.089, 0.098]. SCAR is **doubtful**: experimental STRING detection is biased toward well-studied, highly connected proteins, so labeled positives are not a uniform sample of true positives. The estimate is therefore a diagnostic bound, not a calibrated prior, and no probability claims are made from it. Monotonic PU recalibration by 1/c does not change ranking metrics; it changes only probability interpretation, which the manuscript does not use.

## Sensitivity (from `pu_sensitivity_results.csv`, v5/v6)
- Strict experimental threshold (≥0.9): identical positive set (256) — insensitive on this axis.
- Short-path positives (length ≤4, n=45): Spearman ρ = 0.44 vs original scores — positive-set definition matters materially.
- Reliable-unlabeled filtering (drop bottom decile): ρ = 0.04 — unlabeled-set handling strongly perturbs rankings.
- Conclusion: PU rankings are assumption-sensitive; every comparative claim in the manuscript is therefore paired (identical splits/labels) and framed as discrimination under stated definitions.

## Composition
Positives concentrate on hub-connected GBP paths from 43 sources; prevalence varies by split (test positives 17–81 across v2/v4/v6 splits), so cross-split metric comparisons must not be pooled naively — paired within-split differences are the valid unit (v4/v6 paired_statistics).
