# SALT-GRN Scientific Validation Audit (v3) — 2026-12-13

Scope: artifact-based verification of every manuscript claim against saved outputs/code.
No new model training was launched for this audit; recomputation used saved CSV/JSON/PT
artifacts only (`experiments/v3_verify.py` → `experiments/v3/results/verification_recompute.json`).
Manuscript audited: `paper-elsevier/manuscript.tex` (Elsevier cas-dc, local-only).
Original results preserved; this audit is additive.

## 1. Verified results (recomputed from artifacts, exact matches)

| Claim | Recomputed | Status |
|---|---|---|
| Graph 1,135 nodes / 1,575 edges | 1135 / 1575; types: 830 protein, 249 gene, 42 pathway, 1 TF, 8 genotype, 2 condition, 2 phenotype, 1 tissue | ✅ exact |
| STRING 712 PPI, 213 experimental-channel | 712 `protein_interacts_with`; 213 `experimental_direct`; PPI directed rows = 0 | ✅ exact |
| 4,000 paths; 256 PU positives; 43 sources | 4000 paths; categories: experimental 256, computational 866, co-expression 2878; sources = 43 | ✅ counts; ⚠ category split in manuscript stale (see §2) |
| Gene-disjoint split42 (2881 train / 1119 test; 201/55 positives; zero source overlap) | reconstructed identically from `candidate_path_dataset.pt` + `training/splits.py` | ✅ exact |
| Reverse-path leakage 116; exact duplicates 0 | recomputed 116 / 0 | ✅ exact |
| Near-duplicate cross-split pairs (same source–target, intermediate Jaccard ≥0.8) | **0** (1,916 same-pair combinations checked) | ✅ new negative finding |
| Pooled DE 305 FDR genes; per-genotype O. sativa 0–5, O. latifolia 1,052 | identical from `differential_expression.csv` | ✅ exact |
| Cross-dataset overlaps (FL478 69, Hassawi 108, Nonabokra 117, IR29 174; p ≤ 8×10⁻⁸³) | recomputed identical hypergeometric p-values; background 29,923, sig1 = 305 | ✅ exact |
| GNN tuned 0.955/0.578 (3-seed mean, split42); original h64 0.918/0.257 | `evaluation_metrics.csv`: 0.955463/0.578465; prev_h64 backup: 0.917749/0.257351 | ✅ exact (rounding) |
| RF split42 0.965/0.538 | `evaluation_metrics.csv` random_forest row identical | ✅ exact |
| Manifest checksums | 19/19 SHA-256 match current files | ✅ |
| TF-annotated seed nodes = 1 | `transcription_factor` node count = 1 | ✅ |
| Directionality discipline | directed rows: encodes 213, pathway 76, DE-assoc 250, phenotype 2; PPI 0, co-expression 0 | ✅ |

## 2. Incorrect / stale / unsupported claims

| # | Claim (location) | Finding | Severity / correction |
|---|---|---|---|
| C1 | "520 computationally supported, and 3,238 co-expression-supported" (Results § graph) | Current artifacts: **866 computational, 2,878 co-expression** (numbers date from the pre-KEGG-pathway graph). Experimental count 256 is correct in both. | **Incorrect (stale).** Correct to 866/2,878 in manuscript revision; no experiment needed. |
| C2 | Model table mixes protocols: baselines = single split42, GNN = 3-seed mean on split42; text elsewhere cites multi-split means | Values are individually correct but the table juxtaposes different estimators. | **Misleading presentation.** Revision must use one protocol per table (multi-split mean±sd) or label estimators explicitly. |
| C3 | "comparable to Random Forest" (abstract/results) | Split42: GNN AUPRC 0.578 > RF 0.538; across 3 splits RF mean AUPRC 0.560±0.135, XGBoost 0.600±0.088, GNN multi-split **not measured** (only split42, 3 model seeds). | **Unsupported as a multi-split claim.** Requires paired multi-split GNN rerun (see §3 R1) before any comparative wording beyond split42. |
| C4 | Title/abstract historical "Causal Multi-Omics" (superseded title in repo history; current tex title is leakage-aware) | Already corrected in current tex; Springer draft + final_research_report.md still carry old title. | **Stale artifacts.** Mark Springer draft deprecated or regenerate; do not submit it. |
| C5 | "Multi-omics" (repo/report titles) | Evidence = transcriptomics + annotation-derived interactions; no measured proteomics/metabolomics. | Already scoped in Elsevier tex; propagate scoping to `reports/final_report/final_research_report.md` on next regeneration. |
| C6 | Candidate novelty wording for Os01g0642200/Os02g0612900 ("no prior salt literature" in earlier drafts) | Targeted searches find incidental mentions in salt-context proteomic surveys (PMID 36186007; 30696055; 30097040-series). No dedicated salt-function study found. | **Overstated in earlier artifacts**; Elsevier tex already corrected. Ensure final report §11c matches. |
| C7 | Path-category percentages anywhere derived from 520/3,238 | Same staleness as C1. | Correct alongside C1. |

No fabricated results were found; all discrepancies are staleness/presentation, not invented numbers. Every headline number traced to artifacts matched exactly.

## 3. Experiments requiring reruns (prioritized; none run in this audit phase)

| ID | Experiment | Why | Est. cost | Priority |
|---|---|---|---|---|
| R1 | Paired GNN vs RF/XGBoost/HistGB on identical splits (42/43/44) with saved per-path predictions; paired tests (Wilcoxon on per-split AUROC/AUPRC) + bootstrap CIs per model | C3: no paired multi-split GNN data exists; superiority/comparability claims need it | ~5 min compute (GNN ~40 s/config) | **P1** |
| R2 | Reverse-excluded + source/target-disjoint **GNN** (RF done in v2; GNN only source+target seed42 done: 0.927/0.417) | Consistency of leakage conclusions across model classes | ~2×40 s | P1 |
| R3 | Balanced path regeneration at cap 30,000 (164 sources, 955 experimental paths) + full retrain/revalidation as v3 dataset | Coverage ceiling shows cap, not biology, limits sources; PQ: does ranking change? | ~10 min pipeline + revalidation | P2 (new version, not overwrite) |
| R4 | Protein-disjoint evaluation | **Infeasible** (2–27 surviving test paths) — do not rerun; report as limitation (already done) | — | closed |
| R5 | TF annotation adoption (+4 GO seeds) as graph v3 variant | Marginal gain, mostly IEA evidence; only with R3 full regeneration | with R3 | P3 |
| R6 | Paired bootstrap CIs for GNN (have split42 only: [0.929, 0.963]) | Extend to multi-split in R1 outputs | with R1 | P1 (bundled) |

## 4. Prioritized improvement roadmap
1. **R1+R2** (paired multi-split evaluation) → then manuscript table/wording correction (C1–C3).
2. **R3** balanced-path v3 dataset + retrain + revalidate top candidates (only if R1 supports pursuing).
3. Manuscript finalisation after R1 (not before, per instructions).
4. Wet-lab follow-up of Tier1 candidates per dossier (external, not computational).

## 5. New files/scripts in this audit
- Created: `experiments/v3_verify.py`, `experiments/v3/results/verification_recompute.json`, this report.
- Proposed (not yet created): `experiments/v3_paired_eval.py` (R1/R2/R6), `experiments/v3_paths_balanced.py` (R3).

## 6. Status by objective
- **Completed:** artifact verification of graph/paths/splits/metrics/DE/overlaps/checksums; near-duplicate analysis (0 cross-split); claim-vs-artifact table; leakage re-quantification.
- **Incomplete:** paired multi-split GNN-vs-baseline statistics (R1); GNN on reverse-excluded split (R2).
- **Proposed:** balanced-cap path regeneration (R3); GO-TF adoption only within R3; manuscript rewrite after R1.

## 7. Notes on preprocessing leakage
Path features are unsupervised (DE/graph-derived) and computed once; GNN standardization uses train-fold statistics (`training/train.py`). The remaining channels — shared intermediate proteins (23% of test paths), reverse paths (116), shared pathway targets — are inherent graph structure and are now quantified (`experiments/results/leakage_quantification.json`, `experiments/v2/results/strict_splits_*`). Near-duplicate intermediates across the split42 partition: none at Jaccard ≥0.8.
