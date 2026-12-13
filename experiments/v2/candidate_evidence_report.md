# Candidate Evidence Report (v2 audit)
Genes: Os01g0642200, Os02g0612900, Os08g0133100 (Tier1 cross-dataset replicated) and Os01g0759200/CIPK30 (literature positive control). All numbers from saved outputs; literature searches are Europe PMC queries recorded verbatim.

## Os01g0642200
- **Identity:** STRING 39947.Q5VNW4; preferred name Q5VNW4_ORYSJ; chromosome 1.0; TF family: nan
- **GSE79043 pooled:** log2fc=-1.14, FDR=4.20e-03
- **GSE79043 per-genotype (salt vs control):** BRRIdhan 29 -1.73 (FDR 6.3e-01); Banikat +0.43 (FDR 1.0e+00); IR58 -2.07 (FDR 4.1e-01); Nipponbare +1.38 (FDR 1.0e+00); Oryza latifolia -2.74 (FDR 1.0e-03); Oryza rufipogon -2.33 (FDR 5.4e-02); PSBRc50 -1.78 (FDR 9.9e-01); Pokkali -0.59 (FDR 1.0e+00)
- **GSE331250 per-genotype:** FL478 -0.84 (FDR 4.0e-01); Hassawi -1.54 (FDR 6.2e-03); IR29 -2.68 (FDR 8.6e-06); Nonabokra -1.69 (FDR 2.9e-03)
- **Direction concordance:** 4/4 genotypes concordant with GSE79043 pooled direction
- **STRING partners (n=0 at >=0.70):** none
- **Graph neighborhood:** degree 2 edges; types: {'encodes_protein': 1, 'gene_associated_with_salt_response': 1}
- **Literature (salt-specific):** query `"Os01g0642200" AND (rice OR Oryza) AND (salt OR salinity OR NaCl)` -> 1 hits; top: Integrated analysis of transcriptome and metabolome reveals molecular mechanisms (PMID 36186007)
- **Literature (general-function):** query `"Os01g0642200" AND (rice OR Oryza)` -> 2 hits; top: Integrated analysis of transcriptome and metabolome reveals molecular mechanisms (PMID 36186007); An ecological network approach for detecting and validating influential organism (PMID 37702717)
- **Upstream/downstream support:** upstream = STRING experimental partners listed above (association, undirected — direction NOT established); downstream = KEGG memberships and top model paths in `candidate_path_ranking.csv`. No direct TF-target evidence exists for these genes in the retrieved sources.

## Os02g0612900
- **Identity:** STRING 39947.Q6K623; preferred name Q6K623_ORYSJ; chromosome 2.0; TF family: nan
- **GSE79043 pooled:** log2fc=1.17, FDR=1.12e-02
- **GSE79043 per-genotype (salt vs control):** BRRIdhan 29 +1.27 (FDR 8.9e-01); Banikat -0.86 (FDR 1.0e+00); IR58 +1.31 (FDR 7.1e-01); Nipponbare -0.03 (FDR 1.0e+00); Oryza latifolia +3.26 (FDR 2.9e-03); Oryza rufipogon +1.14 (FDR 8.8e-01); PSBRc50 +1.55 (FDR 9.9e-01); Pokkali +1.80 (FDR 1.0e+00)
- **GSE331250 per-genotype:** FL478 +1.75 (FDR 1.3e-02); Hassawi +1.73 (FDR 7.7e-03); IR29 +0.70 (FDR 2.9e-01); Nonabokra +1.97 (FDR 2.6e-03)
- **Direction concordance:** 4/4 genotypes concordant with GSE79043 pooled direction
- **STRING partners (n=0 at >=0.70):** none
- **GO terms:** GO:0000302; GO:0005737; GO:0006629; GO:0006950
- **Graph neighborhood:** degree 4 edges; types: {'coexpressed_with': 2, 'encodes_protein': 1, 'gene_associated_with_salt_response': 1}
- **Literature (salt-specific):** query `"Os02g0612900" AND (rice OR Oryza) AND (salt OR salinity OR NaCl)` -> 2 hits; top: iTRAQ-Based Protein Profiling and Biochemical Analysis of Two Contrasting Rice G (PMID 30696055); Comparative proteomic analysis of QTL CTS-12 derived from wild rice (Oryza rufip (PMID 30097068)
- **Literature (general-function):** query `"Os02g0612900" AND (rice OR Oryza)` -> 2 hits; top: Comparative proteomic analysis of QTL CTS-12 derived from wild rice (Oryza rufip (PMID 30097068); iTRAQ-Based Protein Profiling and Biochemical Analysis of Two Contrasting Rice G (PMID 30696055)
- **Upstream/downstream support:** upstream = STRING experimental partners listed above (association, undirected — direction NOT established); downstream = KEGG memberships and top model paths in `candidate_path_ranking.csv`. No direct TF-target evidence exists for these genes in the retrieved sources.

## Os08g0133100
- **Identity:** STRING nan; preferred name nan; chromosome 8.0; TF family: nan
- **GSE79043 pooled:** log2fc=1.35, FDR=2.77e-03
- **GSE79043 per-genotype (salt vs control):** BRRIdhan 29 +1.12 (FDR 8.9e-01); Banikat +0.19 (FDR 1.0e+00); IR58 +1.83 (FDR 4.9e-01); Nipponbare +1.01 (FDR 1.0e+00); Oryza latifolia +4.40 (FDR 5.1e-06); Oryza rufipogon -0.02 (FDR 1.0e+00); PSBRc50 +1.96 (FDR 9.9e-01); Pokkali +0.34 (FDR 1.0e+00)
- **GSE331250 per-genotype:** FL478 +0.91 (FDR 5.2e-01); Hassawi -0.07 (FDR 1.0e+00); IR29 +1.54 (FDR 1.5e-02); Nonabokra +1.99 (FDR 4.1e-03)
- **Direction concordance:** 3/4 genotypes concordant with GSE79043 pooled direction
- **Graph neighborhood:** degree 1 edges; types: {'gene_associated_with_salt_response': 1}
- **Literature (salt-specific):** query `"Os08g0133100" AND (rice OR Oryza) AND (salt OR salinity OR NaCl)` -> 0 hits; top: none
- **Literature (general-function):** query `"Os08g0133100" AND (rice OR Oryza)` -> 0 hits; top: none
- **Upstream/downstream support:** upstream = STRING experimental partners listed above (association, undirected — direction NOT established); downstream = KEGG memberships and top model paths in `candidate_path_ranking.csv`. No direct TF-target evidence exists for these genes in the retrieved sources.

## Os01g0759200
- **Identity:** STRING 39947.Q5JLQ9; preferred name CIPK30; chromosome 1.0; TF family: nan
- **GSE79043 pooled:** log2fc=-0.41, FDR=3.28e-01
- **GSE79043 per-genotype (salt vs control):** BRRIdhan 29 -0.22 (FDR 1.0e+00); Banikat -0.83 (FDR 9.6e-01); IR58 +0.25 (FDR 9.9e-01); Nipponbare +0.25 (FDR 1.0e+00); Oryza latifolia -2.90 (FDR 1.9e-03); Oryza rufipogon +0.66 (FDR 1.0e+00); PSBRc50 -0.48 (FDR 1.0e+00); Pokkali +0.12 (FDR 1.0e+00)
- **GSE331250 per-genotype:** FL478 -0.32 (FDR 9.7e-01); Hassawi +0.38 (FDR 8.3e-01); IR29 -0.00 (FDR 1.0e+00); Nonabokra -0.02 (FDR 1.0e+00)
- **Direction concordance:** 3/4 genotypes concordant with GSE79043 pooled direction
- **STRING partners (n=3 at >=0.70):** 39947.Q6K3D4 score=0.90 exp=0.708; 39947.Q7EYM9 score=0.79 exp=0.671; 39947.Q10E16 score=0.78 exp=0.437
- **GO terms:** GO:0004672; GO:0004674; GO:0005524; GO:0007165; GO:0106310
- **Graph neighborhood:** degree 6 edges; types: {'coexpressed_with': 4, 'encodes_protein': 1, 'gene_associated_with_salt_response': 1}
- **Literature (salt-specific):** query `"Os01g0759200" AND (rice OR Oryza) AND (salt OR salinity OR NaCl)` -> 2 hits; top: GWAS and Candidate Gene Prediction of Elemental Accumulation Traits in Rice Usin (PMID 42115526); Overexpression of <i>OsCIPK30</i> Enhances Plant Tolerance to <i>Rice stripe vir (PMID 29225594)
- **Literature (general-function):** query `"Os01g0759200" AND (rice OR Oryza)` -> 2 hits; top: GWAS and Candidate Gene Prediction of Elemental Accumulation Traits in Rice Usin (PMID 42115526); Overexpression of <i>OsCIPK30</i> Enhances Plant Tolerance to <i>Rice stripe vir (PMID 29225594)
- **Upstream/downstream support:** upstream = STRING experimental partners listed above (association, undirected — direction NOT established); downstream = KEGG memberships and top model paths in `candidate_path_ranking.csv`. No direct TF-target evidence exists for these genes in the retrieved sources.

## Verdicts
- **Os01g0642200 / Os02g0612900 remain the strongest novel candidates**: FDR-replicated, direction-concordant in 3/4 independent genotypes each, pooled-DE significant in GSE79043, only incidental mentions in salt-context proteomic surveys (see per-gene literature lines; no dedicated salt-function study of either locus was found — absence of a dedicated study is not proof of novel mechanism).
- **Os08g0133100**: Tier1 by replication (2 genotypes) — credible third candidate.
- **CIPK30**: literature-supported positive control; direction-concordant 3/4 but not FDR-replicated in GSE331250 — retain as control, not as discovery.
