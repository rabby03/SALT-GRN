# Leakage audit (v6 Phase 3)

## Protocols and what is held out
| Protocol | Held out | Result summary |
|---|---|---|
| Random path | random paths (genes/proteins shared) | RF AUPR-PU 0.858±0.006 — inflated, not usable |
| Source-gene-disjoint (primary) | source genes | RF 0.560±0.136 (3 splits, v2) / 0.560±0.129 (v4 paired) |
| Target-gene-disjoint | target genes (pathway targets shared) | RF AUROC 0.987 — easier; targets generalise |
| Source+target-disjoint | both endpoint gene sets; crossing paths excluded (1,078–1,350) | feasible but underpowered (17–26 test positives); GNN split42 0.927/0.417 |
| Intermediate-protein-disjoint | protein partition; path usable only if all proteins in-partition | **infeasible**: 3,562–3,675/4,000 excluded; surviving tests 2–27 paths |
| Component-disjoint (interaction graph excl. co-expression/context hubs) | 27 molecular components | AUROC 0.966±0.046 / AUPR 0.648±0.083, unstable (13–111 test positives) |
| + Reverse exclusion | reverse paths removed from test | 111–116 removed; RF metrics ≈ unchanged; GNN 0.952/0.547 (v4 R2) |
| Inductive (v5) | held-out nodes masked from training message passing | diffs vs transductive −0.004/−0.001/−0.017, CIs include 0 |

## Quantified residual channels (gene-disjoint split42)
- Test paths sharing ≥1 node with train: 100% (via shared pathways/proteins/target genes).
- Sharing ≥1 intermediate protein: 23.2% (73 shared proteins).
- Reverse paths in test: 116 (removed in R2 protocol; metrics barely move).
- Exact duplicates: 0. Near-duplicates (same source–target, intermediate Jaccard ≥0.8) cross-split: 0 (v3 audit).
- Source-gene overlap: 0 by construction (all protocols except random).

## Verdict
Source-gene-disjoint remains primary; source+target is a stricter secondary (underpowered); protein-disjoint is infeasible and reported as limitation; reverse exclusion is cheap insurance and now standard. No protocol was selected by metric favourability.
