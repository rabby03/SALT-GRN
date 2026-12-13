# Hyperparameter Selection Audit (v5, Phase 3)

## Prior procedures (as found)
| Decision | How it was made | Test involvement | Verdict |
|---|---|---|---|
| STRING threshold 0.70 | Taken from project brief a priori ("start with moderate 700/1000") | None | Acceptable (pre-specified) |
| DE FDR 0.05, moderated-t prior df 6 | Field-standard / stated approximation | None | Acceptable (documented) |
| GNN config h128/lr0.002/ep150 | Sweep scored on **split42 outer test** AUROC_PU (`gnn_tuning_sweep.csv`: 0.948 vs 0.913 orig) | **Yes — selection on test** | **Biased; corrected below** |
| RF/XGB/HistGB hyperparameters | Library defaults, never tuned | None | Acceptable (no claim) |
| Path caps (4000 total, 60/source), co-expression \|r\|≥0.85 top-5 | Fixed in config before modeling | None (unsupervised w.r.t. labels) | Acceptable, documented |

## Corrected protocol (executed in v5)
- Inner validation carved from split42 *training* partition only (source-gene-disjoint, seed 123; `inner_validation_selection.csv`).
- Candidates: orig h64/lr5e-3/ep60 → inner AUROC_PU 0.9267; tuned h128/lr2e-3/ep150 → 0.9314; mid h64/lr2e-3/ep150 → **0.9328 (selected)**.
- Early-stopping snapshot (selected config, full train42, inner-val AUROC every 10 epochs): best epoch **149** (final epoch) at inner AUROC 0.979 — i.e. no early-stopping benefit; training length was not the binding factor.
- Outer test (split42 test) evaluated **once** with selected config + snapshot: AUROC_PU 0.936, AUPRC_PU 0.467.
- Interpretation: test-selected tuned config reported 0.948/0.533 on the same outer test; the honest nested estimate is 0.936/0.467. Selection bias ≈ +0.012 AUROC / +0.066 AUPRC on split42. The multi-split paired evaluation (v4, R1) already bounds the GNN below tree ensembles regardless of config, so this correction does not change any comparative conclusion — it removes the optimistic bias from the record.

## Preserved
Original sweep artifacts untouched (`reports/tables/gnn_tuning_sweep.csv`); `config/thresholds.yaml` still contains the tuned defaults with a comment recording their test-selected origin — future runs should use the nested protocol above and label any test-selected config as exploratory.
