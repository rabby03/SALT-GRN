# v5 Experiment Design — Leakage, Label-Entanglement and Inductive Generalization Audit

Pre-registered before execution (2026-12-13). Original artifacts untouched; PU label definition
unchanged (`protein_association_experimental` = positive, from `main.py:234-238`); no R3; no manuscript edits.

## Dependency record (inspected, Phase 0)
- Label: path category from `paths/generate_paths.py` — `protein_association_experimental` iff any edge `evidence_category` contains "experimental" (STRING `escore >= 0.7` in `enrichment/string.py`).
- Features (`paths/path_features.py` ALL_FEATURES, 14): STRING-derived = `mean_edge_confidence`, `n_string_edges`; STRING-correlated topology = `fraction_directed_edges`, `n_distinct_rel_types`, `n_independent_evidence_sources`, `path_length`/`n_intermediate` (experimental paths are longer: gene→protein→protein→gene→pathway).
- Transductive channel: `training/train.py forward_batch` passes the **full** edge_index to message passing every epoch; only the path batch is restricted to train indices.
- Label-adjacent feature AUROCs (recomputed in v3 review from saved dataset): n_string_edges 0.935, n_distinct_rel_types 0.931, fraction_directed_edges 0.900, mean_edge_confidence 0.618.

## Phase 1 — Feature-entanglement configs (RF, splits 42/43/44; GNN on split42 for config 4)
1. `original`: all 14 features.
2. `minus_n_string_edges`: drop `n_string_edges`.
3. `minus_direct_string`: drop `n_string_edges` + `mean_edge_confidence`.
4. `minus_label_defining`: config 3 + drop `fraction_directed_edges`, `n_distinct_rel_types`, `n_independent_evidence_sources`; for GNN also exclude `protein_interacts_with` edges from graph inputs.
5. `non_string_only`: transcriptomics + pathway + length features only (source_abs_lfc, target_abs_lfc, min_neglog10_adj_p, mean_abs_corr_coexpr, path_length, n_intermediate, target_is_pathway, n_pathway_edges, source_is_tf); GNN also without PPI edges.
Hypothesis (pre-registered): performance drops monotonically 1→5; residual performance in 5 estimates non-STRING signal. Either outcome is reportable; no threshold is set for "success".

## Phase 2 — Inductive evaluation (GNN, splits 42/43/44)
- Held-out nodes = test-only nodes ∪ test source genes. Training graph = edges with both endpoints outside held-out set. Weights trained only on train paths/graph.
- Scoring: frozen weights applied with full-graph inference forward (standard inductive inference: unseen nodes embed from their features/neighbourhoods at test time; weights never saw them in training). Also recorded: train-graph-only inference as a stricter variant if feasible without error.
- Comparator: saved transductive predictions (`experiments/v4/r1_predictions/split{42,43,44}_hetero_rgcn.csv`) — paired by path.

## Phase 3 — Hyperparameter-selection correction
- Audit: prior sweep (`gnn_tuning_sweep.csv`) selected h128/lr0.002/ep150 by split42 **test** AUROC. STRING 0.7 threshold and DE FDR 0.05 were a-priori literature/spec choices, not tuned on test.
- Correction: nested selection inside split42 train partition only — source-gene-disjoint inner validation split (seed 123), 3 candidate configs, selection by inner-val AUROC; early-stopping snapshot by inner-val AUROC evaluated every 10 epochs (best-epoch weights retained); outer test touched once with the selected config. RF/XGBoost/HistGB use library defaults (no tuning claimed).

## Phase 4 — Statistics
AUROC/AUPR mean±sd across splits; source-gene cluster bootstrap (500 reps) CIs; paired diffs (inductive−transductive, config comparisons) with cluster-bootstrap CIs; P@20 + recall@20; Wilcoxon only with n=3 caveat. Exploratory vs confirmatory labelled: configs 1–5 and inductive comparisons are confirmatory re-evaluations of pre-registered hypotheses above; inner-validation selection is the confirmatory protocol for the chosen config.

## Stop conditions
If inductive training cannot exclude held-out nodes without disconnecting the train graph (isolated train paths), stop Phase 2 and report infeasibility with counts — do not silently relax the protocol.
