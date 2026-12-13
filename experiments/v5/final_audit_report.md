# Final Audit Report — SALT-GRN v5 (leakage, entanglement, inductive generalization)

## What was verified (newly measured, confirmatory)
1. **Inductive ≈ transductive.** With held-out nodes (test-only ∪ test source genes; 12–15 nodes/split) masked from training message passing, inductive GNN AUROC_PU differs from the saved transductive predictions by −0.004 / −0.001 / −0.017 (splits 42/43/44), all cluster-bootstrap CIs including zero. The transductive channel existed but does not inflate performance at this graph scale. MC-3 is resolved empirically; disclosure + inductive numbers should become primary in any revision.
2. **Feature–label entanglement is real and structured.** RF ladder (mean over 3 splits): original 0.960/0.560 → minus `n_string_edges` 0.966/0.611 (that feature is redundant) → minus direct STRING features 0.947/0.451 (`mean_edge_confidence` carries signal) → minus label-defining topology features 0.865/0.204. Single-feature AUROCs vs label: n_string_edges 0.935, n_distinct_rel_types 0.931, fraction_directed 0.900.
3. **Graph structure partially reconstructs the label without PPI edges.** GNN with PPI edges removed and STRING features excluded still reaches 0.951/0.553 (split42) — co-expression/encodes topology encodes much of the same connectivity that defines experimental paths. Removing STRING *evidence* from features is therefore not equivalent to removing it from the graph; both channels must be reported (now done).
4. **Hyperparameter selection bias quantified.** Nested inner-validation selection picks h64/lr2e-3/ep150 (inner 0.9328) over the test-selected h128 (0.9314); honest outer-test estimate 0.936/0.467 vs test-selected 0.948/0.533. Early stopping conferred nothing (best epoch = final).
5. **Comparative conclusion unchanged.** Tree ensembles remain above the GNN on multi-split means (v4 R1); v5 changes no ranking conclusion — it removes optimistic biases that previously flattered the GNN.

## Biological interpretation corrections (Phase 5 — recorded, manuscript not yet edited)
- STRING japonica (39947) → indica genotypes: ortholog-transfer assumption now explicit in audit; limitation for partner identity.
- No direct TF–target edges exist; TF prevalence is 1/250 seeds (UniProt bridge) — network is association-grade.
- Pathway evidence: 76 edges, enrichment non-significant (adj. p = 1.0); pathway-terminated paths are hypotheses.
- Concordance 1.00 is conditioned on joint significance (selection effect stated).
- CIPK30: salt-adjacent literature only (virus/GWAS hits retrieved) — family-level control, not direct salt evidence.
- "Regulator" retired for function-unknown genes; Tier1 candidates are replicated DE genes awaiting functional work.
- Bangladesh: only BRRI dhan29 in data; mechanisms are candidates for transfer, not landrace findings.

## Candid assessment: is the framework still scientifically useful without label-defining evidence?
**Yes — as a prioritisation and evaluation framework, not as a predictive model.** After removing STRING features and PPI edges, the GNN still ranks paths at 0.951/0.553 (split42) via co-expression/encoding topology, and RF retains 0.865/0.204 from transcriptomic features alone — i.e. there is label-adjacent signal in co-expression structure that is *not* the label definition itself, but it is weaker and must not be conflated with experimental support. The durable contributions are: (i) provenance-tracked evidence integration with honest edge semantics; (ii) leakage-quantified PU evaluation (now inductive-verified); (iii) independent replication tiers that survive every correction above (Os01g0642200, Os02g0612900, Os08g0133100). The GNN itself contributes nothing measurable beyond tabular baselines and should be presented as an architecture examined and found unnecessary — which is itself a useful, honest result. Removing label-defining evidence degrades metrics but does not dissolve the framework's biological output (Tier1 candidates are DE-replication-driven, not model-driven).

## Limitations of this v5 cycle
- Inductive masking removes test-only nodes; shared hub proteins (23% of test paths) remain in both partitions by necessity (they are training-path intermediates) — residual sharing quantified in v2/v4, not eliminated.
- Inner-validation selection used one inner split (seed 123); selection among near-tied configs (ΔAUROC 0.0014) is effectively arbitrary — reported as such.
- RF configs 4 and 5 share identical feature sets by construction (documented); their GNN variants differ by graph-edge exclusion.
- All PU metrics remain positive-vs-unlabeled discrimination under a doubtful SCAR assumption.
