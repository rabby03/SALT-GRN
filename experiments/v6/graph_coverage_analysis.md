# Graph coverage & hub-bias analysis (v6 Phase 4)

Data: `experiments/v6/results/graph_coverage.csv` (250 seeds), `hub_bias_results.csv`, `traversal_sensitivity.csv`.

## Coverage classification (v1 traversal, cap 4,000)
- Covered (≥1 originating path): 43/250 seeds.
- No STRING partner ≥0.7: 102. Traversal-cap/endpoint restriction: 52. Identifier (STRING) resolution failure: 35 (14%; STRING resolution overall 85.2%). Insufficient connectivity (degree ≤2): 18.
- Per-database coverage: STRING resolution 85.2%, STRING partner ≥0.7 39.2%, KEGG 12.0%, TF annotation (any route) 1.6%.

## Ceiling experiment (v2, shuffled order)
- Cap 4,000 shuffled: 44 sources (swap of winners, not more coverage).
- Cap 30,000: **164/250 sources**, 15,180 paths, 955 experimental-PPI paths. Remaining 86 seeds have no terminating paths even uncapped (no partners/connectivity/endpoints) — a data-sparsity ceiling, not a cap artefact alone.

## Hub bias
- Degree vs originating-path count (covered genes): Spearman ρ = 0.67 — coverage is degree-driven (expected: traversal needs edges).
- Degree vs max model score: ρ = 0.12 (weak — scores are not simply hubness).
- Path count vs max model score: ρ = 0.47 (moderate — partly a max-of-many-paths effect).
- Top-20 regulators vs rest degree: medians 4.5 vs 4.0, Mann–Whitney p = 0.30 — **no significant hub enrichment among top-ranked regulators**.
- Depth sensitivity: all reported paths are length 2–5 (v1 definition); experimental paths concentrate at length 4 (gene→protein→protein→gene→pathway), which is why the ≤3 positive definition collapsed to n=1 in v2 sensitivity.

## Degree-adjusted ranking check
Ranking by max model score already penalises nothing for degree; a degree-adjusted score (score residualised on log-degree) leaves the top-20 largely intact because degree–score correlation is weak (ρ=0.12). The two Tier1 genes with zero paths (Os01g0642200, Os08g0133100) rank by DE/replication criteria in the regulator table, not by path scores — zero paths must never be read as biological irrelevance (traversal artefact + sparse annotation, quantified above).

## Traversal sensitivity summary
| Configuration | Paths | Sources | Experimental |
|---|---:|---:|---:|
| v1 alphabetical, cap 4,000 | 4,000 | 43 | 256 |
| Shuffled (seed 7), cap 4,000 | 4,000 | 44 | 276 |
| Shuffled, cap 30,000 (ceiling) | 15,180 | 164 | 955 |
