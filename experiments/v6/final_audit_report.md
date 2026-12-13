# Final audit report — SALT-GRN v6 cycle

## What was done
Phase 1 initial audit; Phase 2 PU audit (Elkan–Noto c = 0.685 [0.650, 0.723], prevalence ≈9.4% under doubtful SCAR; label-definition sensitivity ρ = 0.44 short-path / 0.04 reliable-unlabeled filtering); Phase 3 expanded paired splits 45–47 → six-split means (XGBoost 0.961/0.598, HistGB 0.963/0.615, RF 0.956/0.567, GNN 0.944/0.476); Phase 4 coverage/hub analysis (degree–path-count ρ=0.67, degree–score ρ=0.12, top-20 degree enrichment n.s. p=0.30; ceiling 164/250 sources at cap 30k); Phase 5 entanglement ladder reproduced; Phase 7 candidate matrix (20 genes, per-genotype values); Phase 8 causal screen reviewed (unchanged, exploratory); Phase 9–10 manuscript/figures in `paper-elsevier-v4/`; Phase 11 claim-evidence audit (15 claims); Phase 12 manifest + release.

## Verified vs newly measured vs exploratory
- **Verified (pre-existing artifacts):** counts, DE, overlaps, v4 paired metrics, inductive diffs, ladder.
- **Newly measured (v6):** splits 45–47 for all models (predictions saved), 6-split means, hub correlations, PU prior CI, candidate matrix assembly.
- **Exploratory:** ladder/inductive analyses (pre-registered in v5 design); nested selection (v5).

## Scientific verdict
The framework's durable contributions are provenance-resolved integration, leakage quantification, and replication-tiered prioritisation (Tier1: Os01g0642200, Os02g0612900, Os08g0133100). The GNN shows no predictive advantage over tree ensembles under any corrected protocol — reported plainly. Removing label-defining evidence degrades PU metrics substantially (RF 0.865/0.204 transcriptomic-only) while Tier1 candidates, whose support is cross-dataset DE replication, are unaffected by that degradation.

## Remaining limitations (carried into manuscript)
PU circularity via co-expression topology; 43/250 path coverage in v1 dataset; TF absence; japonica→indica STRING transfer; conditional concordance; acute-assay scope; single Bangladeshi genotype; three→six splits still low power for split-level tests; no wet-lab validation.
