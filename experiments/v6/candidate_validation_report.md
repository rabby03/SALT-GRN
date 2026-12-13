# Candidate validation report (v6 Phase 7)

Full evidence matrix: `results/candidate_evidence_matrix.csv` (20 genes: 4 focus + top-20 union).
Per-gene dossiers: `paper-elsevier-v3/final/CANDIDATE_EVIDENCE_DOSSIER.md` and
`experiments/v2/candidate_evidence_report.md`. This report summarises the verification.

## Focus genes — verified values (both datasets, per-genotype lfc/FDR in matrix CSV)
- **Os01g0642200** (down): discovery pooled −1.14 (FDR 4.2×10⁻³); GSE331250 FDR-replicated in Hassawi (−1.54), IR29 (−2.68), Nonabokra (−1.69); direction 4/4; STRING experimental partners 0; originating paths 0 (traversal cap). Tier1 by replication only — no network support claimed.
- **Os02g0612900** (up): discovery +1.17 (FDR 1.1×10⁻²); replicated FL478 (+1.75), Hassawi (+1.73), Nonabokra (+1.97); direction 4/4; STRING experimental partners 0; 76 originating paths, **0 experimental-PPI category** (computational/co-expression only — paths are correlated neighbourhood re-descriptions, not 76 confirmations).
- **Os08g0133100** (up): discovery +1.35 (FDR 2.8×10⁻³); replicated IR29 (+1.54), Nonabokra (+1.99); direction 3/4 (Hassawi −0.07 n.s.); STRING experimental partners 0; paths 0. Meets Tier1 rule (≥2 genotypes) with weaker replication than the two 3/4 genes — ranked below them for follow-up.
- **Os01g0759200/CIPK30**: discovery −0.41 (n.s.); validation direction 3/4, FDR-replicated 0/4; 1 experimental STRING partner (0.90). Role: CIPK-family contextual comparator only. Retrieved hits concern virus tolerance (PMID 29225594) and elemental-accumulation GWAS (PMID 42115526) — neither demonstrates salt tolerance for OsCIPK30; family-level inference (e.g. Arabidopsis CIPK24/SOS2) does not transfer automatically.

## Replication vs network support (key discrepancy, preserved)
Top model-ranked paths concentrate on Os01g0348600 (Tier4: 1/4 concordant, 0 FDR-replicated), while Tier1 replicated genes have limited/no graph support. Genome-wide overlap (69–174 genes/genotype, p ≤ 8×10⁻⁸³, concordance 1.00 conditioned on joint significance) establishes programme-level reproducibility only. Candidate-level FDR replication is the prioritisation criterion; expression replication ≠ functional validation for any gene.

## Novelty wording (verified)
No dedicated functional study directly establishing a role in rice salt tolerance was identified for Os01g0642200/Os02g0612900 in the searches performed (incidental salt-proteomics mentions: PMID 36186007; 30696055; 30097068). Absence of retrieved evidence is not proof of biological novelty.
