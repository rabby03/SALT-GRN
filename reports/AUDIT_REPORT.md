# SALT-GRN Scientific Audit — Improvement Cycle v2 (2026-12-13)

Scope: independent verification of the v1.0 results against code/artifacts, leakage audit,
PU strengthening, multi-seed re-evaluation, GNN-variant ablations, TF-coverage tests,
candidate evidence re-grading, and causal robustness. Original pipeline outputs are preserved;
all new experiments live under `experiments/` (scripts + `experiments/results/`).

## Verdicts on the 10 audited weaknesses

### 1. STRING associations ≠ regulation — CONFIRMED (terminology), FIXED in reporting
STRING edges are stored as `protein_interacts_with` (undirected) with per-channel scores; only the experimental channel ≥0.7 is labelled `experimental_direct`. Paths containing them are `protein_association_experimental`, never "regulatory". Revised manuscript/report wording enforces this. No directed regulatory edges are derived from STRING anywhere in code (verified in `graph/build_graph.py`).

### 2. Co-expression ≠ direction — CONFIRMED by design, retained
Co-expression edges are undirected (`coexpressed_with`, `directed=False`, enforced by `graph_validation.py` test). 3,238/4,000 paths are co-expression-supported and are labelled as such; they are never upgraded to regulatory claims. New ablation: removing co-expression *features* does not hurt RF (AUPRC 0.538→0.567) — co-expression features are dispensable, co-expression edges mainly serve path connectivity reporting.

### 3. DE ≠ causality — CONFIRMED; causal claims demoted
PC-skeleton edges are now graded into a hierarchy (`experiments/results/causal_hierarchy.csv`): Tier1 bootstrap ≥0.8, Tier2 0.5–0.8, Tier3 <0.5 — all explicitly "undirected hypothesis, NOT confirmed causation". Permutation control (top-DE vars): 17 real edges vs 2.6 permuted at α=0.01; α-sensitivity 10/17/22 edges at α=0.001/0.01/0.05. No causal language remains in claims.

### 4. PU metrics ≠ biological accuracy — CONFIRMED; reframed + prior estimated
All metrics renamed AUROC_PU/AUPRC_PU (universe = unlabeled). Elkan–Noto CV estimate: c = P(s=1|y=1) ≈ 0.68, implied true prevalence ≈ 9.4% under SCAR (observed labeled rate 6.4%), with explicit SCAR-doubt caveat (`experiments/results/pu_prior_estimation.json`). Sensitivity: rankings are stable to the experimental-score threshold (identical labels at ≥0.9) but **unstable** to positive-set definition (short-path-only positives: Spearman ρ=0.44 vs original) and to reliable-unlabeled filtering (ρ=0.04). Report both as limitations.

### 5. Leakage beyond gene-disjoint — CONFIRMED, quantified (`experiments/leakage_splits.py`)
- Random path split inflates RF AUPRC_PU to 0.858 vs 0.560 (mean) under gene-disjoint — the original gene-disjoint choice was correct and material.
- Under gene-disjoint (seed42): **100%** of test paths share ≥1 node with train; **23.2%** share an intermediate STRING protein (73 shared proteins); **116 reverse paths** of test paths appear in train. Exact duplicate paths: 0.
- Target-disjoint is *easier* (AUPRC 0.857) — targets (pathways) generalize; source-gene disjointness is the binding constraint.
- Component-disjoint (interaction graph excl. co-expression/context hubs; 27 components): AUPRC 0.648±0.083 but test-positive counts vary 13–111 by component assignment — unstable, reported with that caveat.
- **Additional finding:** the 4,000-path cap + alphabetical DFS order means paths cover only **43 of 250 seed sources**. Regulator ranks for uncovered seeds rest on DE-only criteria. Documented; per-source caps added in v2 code (counter-based) — regenerating paths with fair coverage is future work, not silently substituted.

### 6. Only 1 TF node — CONFIRMED, root-caused, tested alternatives
PlantTFDB japonica IDs (LOC_OsXXgNNNNN, 5-digit) do not textually match MSU loci (7-digit). Tested bridges: direct strip (0/250), STRING UniProt bridge (665 TF accessions resolved → 1 seed), LOC 5-digit STRING resolution (0/30 sampled), GO TF-activity terms in existing QuickGO annotations (+4 seeds: Os05g0395600, Os06g0101800, Os07g0158500, Os11g0658700). GO gain is marginal and mostly IEA (computational) evidence; **recorded in `experiments/results/tf_go_test.json`, not adopted** (preserves original experiment). TF-annotation sparsity is now a stated limitation with quantified attempts.

### 7. PC skeleton = equivalence-class hypotheses — CONFIRMED (see #3)
No orientation is claimed anywhere; bootstrap + permutation + α-sensitivity now accompany every causal statement.

### 8. Validation dataset differences — CONFIRMED, handled by design
GSE331250 differs in genotypes (FL478/Hassawi/Nonabokra/IR29 vs GSE79043's 8) and platform version (GPL6864 vs GPL8852), but shares tissue (whole seedling), dose (120 mM) and duration (48 h). Replication is therefore interpreted as cross-genotype reproducibility, not same-experiment confirmation. Two initially considered candidates were verified and excluded (GSE33015 = Arabidopsis; GSE133480/GSE210952 = empty series matrices).

### 9. "Multi-omics" terminology — PARTIALLY CONFIRMED, corrected in manuscript
Evidence is transcriptomics + curated annotation-derived interaction data (STRING/KEGG/TFDB/GO), not independently measured proteomics/metabolomics. Revised manuscript states this explicitly; title retained for continuity with a clarifying subtitle sentence in abstract/text. No proteomic dataset is implied.

### 10. Bangladeshi relevance — CONFIRMED gap, now explicit
GSE79043 includes BRRI dhan29 (Bangladesh) among 8 genotypes; other Bangladeshi varieties named in the brief are absent from the dataset. Their phenotypes remain `unknown` (literature hit counts recorded: dhan29 57, dhan47 27, dhan67 17, dhan97 6, dhan99 6, Kutepatnai 2, Charobalam 2 — hits never converted to phenotypes). Claims are now scoped: mechanisms discovered in this genotype panel are *candidates for* Bangladeshi germplasm transfer, with BRRI dhan29 DE included per-genotype in the dossier.

## Improved workflow (v2, additive — v1 outputs preserved)
1. Leakage-audited splits (gene-disjoint primary; component-disjoint secondary).
2. PU prior estimation + label-definition sensitivity reported alongside every PU metric.
3. Multi-seed baselines (XGBoost mean AUROC_PU 0.965±0.008 / AUPRC_PU 0.600±0.088 across 3 gene-disjoint splits; RF 0.959±0.017 / 0.560±0.135) with bootstrap CIs (RF AUROC CI [0.950, 0.979] on split42).
4. GNN variants: homogeneous GCN, no-path-attention, confidence-weighted edges, no-STRING/coexpr edges — **all within noise of the tuned hetero model** (AUROC_PU 0.945–0.956); no architectural superiority is claimed. STRING *features* (not graph edges) carry the RF signal (ablation AUPRC 0.538→0.255).
5. Evidence-tiered candidates (`candidate_evidence_v2.csv`): Tier1 = Os01g0642200, Os02g0612900, Os08g0133100 (FDR-replicated in ≥2 validation genotypes, direction-concordant); Tier2 = Os03g0663400, Os03g0168200; Tier3 = direction-only (incl. CIPK30 control); Tier4 = Os01g0348600-concentrated top paths (source gene itself non-replicating).
6. Causal hierarchy with bootstrap tiers (see #3).

## Original vs improved — what changed, what did not
| Aspect | v1 (original) | v2 (this audit) |
|---|---|---|
| Primary split | gene-disjoint (seed42) | retained; leakage quantified (23% protein sharing, 116 reverse paths) |
| PU metrics | single-seed point estimates | multi-split mean±sd; bootstrap CIs; prior c≈0.68 |
| GNN claim | tuned config best | all variants within noise; no superiority claim |
| TF nodes | 1 | still 1 in graph (alternatives tested, documented, not adopted) |
| Candidates | model score ranking | evidence tiers; Os01g0642200/Os02g0612900 Tier1 |
| Causal | 57 skeleton edges | tiered by bootstrap stability; permutation-controlled |
| DE replication | genome-wide overlap | unchanged (verified), now per-candidate effect tables |

## Reproducibility
New experiments: `experiments/{leakage_splits,pu_analysis,multiseed_eval,candidate_evidence_v2}.py`, configs in `config/thresholds.yaml` (tuned defaults), seeds recorded per script, results in `experiments/results/` (8 CSV/JSON artifacts). Model-code additions are backward-compatible flags (`use_attention`, `use_edge_confidence`, `homogeneous`) with unit tests. Original outputs under `data/`, `reports/` (except appended report sections) and the v1.0.0 release are untouched.
