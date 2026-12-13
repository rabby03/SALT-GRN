# Phase 1 — Initial audit (v6)

## Inventory inspected
Code (`preprocessing/ enrichment/ graph/ paths/ models/ training/ causal/ validation/ scripts/`),
configs (`config/*.yaml`), processed data (`data/processed/`, `data/networks/`), checkpoints
(`data/processed/best_model.pt`, h128 tuned config), predictions (`experiments/v4/r1_predictions/`,
`experiments/v5/predictions/`), manifests (`REPRODUCIBILITY_MANIFEST.json` + v2/v4/v5 sub-manifests),
manuscripts (`paper-elsevier/`, `paper-elsevier-v2/`, `paper-elsevier-v3/final|improved|revised/`).
Note: an external reorganization renamed the latest working copy to `paper-elsevier-v3/revised/`
(TikZ graphical-abstract source `graphical_abstract.tex` was not carried over — documented gap;
compiled GA PDF retained in `figures/`).

## Verified findings (artifact-recomputed in v3/v4/v5 cycles, rechecked here)
- Graph 1,135 nodes / 1,575 edges (7 edge types sum exactly); paths 4,000 = 256/866/2,878; 43/250 sources.
- DE: 305 pooled FDR genes; per-genotype O. sativa 0–5.
- Paired multi-split (v4): XGBoost leads; GNN below tree ensembles on mean.
- Inductive ≈ transductive (v5); entanglement ladder (v5); nested selection bias +0.012 AUROC (v5).
- Cross-dataset overlaps identical on recomputation (69/108/117/174; p ≤ 8×10⁻⁸³).
- Manifest checksums 19/19 at v1.3.0 packaging.

## Unverified / missing artifacts
- Per-path prediction files for the original v1 single-split baselines (only aggregate metrics saved in `evaluation_metrics.csv`); v4 paired predictions supersede them.
- GNN checkpoints per seed/split (single `best_model.pt` from tuned rerun only).
- TikZ graphical-abstract source (lost in external rename; PDF retained, manuscript embeds PDF).
- PlantRegMap TF-target table (unreachable in all attempts); GO TF-activity adoption not in graph.

## Inconsistencies found (this cycle)
1. XGBoost AUPRC_PU 0.605 (v4 paired protocol) vs 0.600 (older fixed-model-seed multiseed) — resolved as protocol difference, v4 authoritative (see NUMBER_VERIFICATION in manuscript dir).
2. RF AUPRC_PU SD 0.135 (older protocol) vs 0.129 (v4 paired) — manuscript Table 1 corrected in v4 revision.
3. Springer draft (`sn-article-template/`) retains superseded title — deprecated, local only.

## Statistical concerns carried forward
Three outer splits (v4) → six in v6; cluster bootstrap over ≤13 test source genes/split; PU SCAR doubt; selection-on-test in original sweep (corrected by nested protocol in v5).

## Biological interpretation concerns
STRING japonica→indica transfer; TF absence; pathway sparsity (enrichment n.s.); conditional concordance; CIPK30 control rationale; acute-assay scope; single Bangladeshi genotype.

## Experiments possible with existing data (executed in v6)
Expanded paired splits 45–47 (all models, identical splits); PU prior uncertainty; hub-bias correlations; traversal ceilings (precomputed v2); candidate matrix assembly.

## Experiments requiring additional data (not executed)
Balanced-cap path regeneration + full retrain (R3, separate version); third-dataset RNA-seq reprocessing; any wet-lab validation; direct TF-target retrieval (source unreachable).
