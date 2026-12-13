# Feature-entanglement analysis (v6 Phase 5; from v5 ladder, experiments/v5/)

## Feature taxonomy
- **Direct label-defining:** `n_string_edges` (single-feature AUROC_PU 0.935), `mean_edge_confidence` (0.618) — counts/scores of the same STRING evidence that defines positives (experimental channel ≥0.7 on ≥1 edge).
- **Label-correlated topology:** `n_distinct_rel_types` (0.931), `fraction_directed_edges` (0.900), `n_independent_evidence_sources`, `path_length`/`n_intermediate` (0.734) — experimental paths are longer and more heterogeneous by construction.
- **Transcriptomic:** `source_abs_lfc`, `target_abs_lfc`, `min_neglog10_adj_p` (single-feature AUROCs 0.41–0.49, i.e. near-chance alone — they help only in combination).
- **Co-expression:** `mean_abs_corr_coexpr` (0.474 alone).
- **Annotation/context:** `target_is_pathway`/`n_pathway_edges` (0.480), `source_is_tf` (0.500).

## Ladder (RF means over splits 42/43/44; identical splits)
| Config | AUROC_PU | AUPRC_PU |
|---|---:|---:|
| Original (14 feats) | 0.960 | 0.560 |
| − n_string_edges | 0.966 | 0.611 |
| − direct STRING feats | 0.947 | 0.451 |
| − label-defining topology (= non-STRING only) | 0.865 | 0.204 |

Removing `n_string_edges` alone *improves* RF (redundant given topology correlates) — entanglement is distributed, not single-feature. Removing all label-adjacent features collapses ranking to the transcriptomic floor (0.865/0.204), which is the honest STRING-independent estimate. The GNN without PPI edges retains 0.951/0.553 (split42) via co-expression/encodes topology: graph structure partially reconstructs the label definition even when STRING edges are removed — disclosed, not presented as biological signal.

## Interpretation
Features are not "leakage" in the train/test sense (they are label-free at prediction time); they are *definitionally entangled* with the PU target. The manuscript therefore reports the ladder alongside every headline metric and bases candidate prioritisation on independent replication tiers, not model scores alone.
