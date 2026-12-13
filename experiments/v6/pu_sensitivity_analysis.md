# PU sensitivity analysis (summary of pu_sensitivity_results.csv)

- Elkan–Noto labeling probability c = 0.685, bootstrap 95% CI [0.650, 0.723] (v6, 1,000 bootstrap resamples of CV positive scores).
- Implied prevalence under SCAR: 9.4% (range 8.9–9.8% across CI) vs observed labeled rate 6.4% (256/4,000). SCAR doubtful (detection bias toward hub proteins) — treat as diagnostic only.
- Label-definition sensitivity (RF, split42, from v5 audit): strict_exp90 identical (ρ=1.00); short-path positives (n=45) ρ=0.44, AUROC vs original labels 0.545; reliable-unlabeled filtering ρ=0.04, AUROC 0.827.
- Prior sensitivity: recalibration by 1/c is monotonic and cannot change AUROC/AUPR/ranking; it would only affect probability calibration, which is not claimed anywhere (scores used solely for ranking).
- Cross-population comparability: positive prevalence and source-gene composition differ across splits (test positives 17–111 depending on protocol); metrics are comparable only paired within identical splits/protocols. The v6 six-split paired design (experiments/v6/results/combined_6split_results.csv) is the authoritative comparison set.
