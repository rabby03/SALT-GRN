# Final consistency audit (v6)

Every headline number in `paper-elsevier-v4/manuscript.tex` traced to artifacts (see `claim_evidence_audit.csv`, 15 claims + v6 addenda in `../v6/paired_statistics.json`).

## Verified consistent
Graph/path counts, DE counts, overlaps/p-values, paired 6-split means, inductive diffs, ladder values, nested-selection numbers, leakage counts (split-labelled), Tier assignments, checksums (19/19 at v1.3.0 packaging; v6 manifest refreshed separately).

## Corrections applied in v4 manuscript (documented, values from artifacts)
1. RF AUPRC_PU SD: 0.135 → 0.129 (v4 paired protocol authoritative).
2. XGBoost AUPRC_PU: standardized to v4 paired 0.605±0.083 in 3-split text; **superseded by 6-split means** (0.598±0.089) in Table 1 of v4 manuscript — both protocols documented in text with split42 identity noted.
3. Path categories: 520/3,238 → 866/2,878.
4. Model table: single-split42 values → six-split mean±sd (42–47).
5. Table 3: significant-replication and concordance separated.
6. CIPK30 control language downgraded; "regulator" noun restricted; module caption renamed.

## Remaining inconsistencies (known, disclosed)
- Springer draft (`sn-article-template/`) retains superseded title/numbers — deprecated, local-only, not for submission.
- `reports/final_report/final_research_report.md` sections 11b–11d reflect pre-v6 numbers; superseded by v4 manuscript + this audit (regenerate report only if needed for non-journal use).
- Graphical-abstract standalone PDF page ratio vs manuscript include (0.952×textwidth of 1.12×) is documented in FIGURE_AUDIT (improved dir); final inclusion width is the operative dimension.
