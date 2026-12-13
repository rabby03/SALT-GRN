# Causal Multi-Omics Graph Learning for Discovering Salt-Tolerance Gene Regulatory Networks in Bangladeshi Rice Varieties

**Authors:** TBD  
**Affiliations:** TBD  
**Draft status:** computational results from public data only; no new wet-lab data. Category-D candidates are hypotheses.

## Abstract

Salinity threatens rice production in coastal Bangladesh. We processed the public transcriptome GSE79043 (46 samples, 8 genotypes including BRRI dhan29, 0/120 mM NaCl), integrated STRING protein associations with evidence channels, PlantTFDB TF families (UniProt-bridged), KEGG pathways (NCBI OSNPB-alias bridge) and co-expression into a provenance-aware heterogeneous graph (1,135 nodes, 1,575 edges), and discovered 4,000 candidate regulatory paths. A heterogeneous R-GCN path model trained under positive-unlabeled learning with gene-disjoint evaluation reached AUROC_PU 0.955 / AUPRC_PU 0.578, comparable to Random Forest (0.965/0.538). Genome-wide DE replicated strongly in the independent dataset GSE331250 (overlap hypergeometric p ≤ 8×10⁻⁸³ in every genotype, direction concordance 1.00). Two novel candidates, Os01g0642200 and Os02g0612900, replicate at FDR<0.05 in 3/4 independent genotypes despite no prior salt literature; CIPK30 (Os01g0759200) serves as a known positive control. All other candidates are graded hypotheses pending experimental validation.

## Introduction
Rice feeds half the world; salinity affects ~20% of irrigated land and is expanding in coastal Bangladesh. Tolerance is polygenic and genotype-dependent. Prior transcriptomic profiling (GSE79043; Hossain et al., 2016) established salt-responsive programs across diverse genotypes including the Bangladeshi variety BRRI dhan29, but regulatory structure — which regulators drive which targets through which intermediates — remains largely unresolved. Here we integrate transcriptomics with protein-interaction, TF-family, pathway and co-expression evidence into a typed graph, discover candidate regulatory paths, and validate them in an independent experiment, keeping evidence categories (DE, co-expression, protein association, pathway membership, experimentally-supported interaction) strictly separate.

## Results

### Differential expression
Moderated-t analysis (variance shrinkage from the full factorial model) identified 305 pooled FDR<0.05 salt-responsive genes in GSE79043; per-genotype power at n=3 is low in *O. sativa* (0–5 FDR genes) versus 1,052 in wild *O. rufipogon/latifolia* relatives, a heterogeneity retained in all downstream per-genotype analyses.

### Heterogeneous graph
1135 nodes (protein:830, gene:249, pathway:42, rice_genotype:8, salt_stress_phenotype:2, experimental_condition:2, transcription_factor:1, tissue:1) and 1575 edges (protein_interacts_with:712, coexpressed_with:322, gene_associated_with_salt_response:250, encodes_protein:213, gene_in_pathway:76, genotype_exhibits_phenotype:2), validated for provenance completeness and directionality discipline (STRING/co-expression undirected; no fabricated TF–target edges — PlantRegMap was unreachable and is recorded as a source failure).

### Path-level model (positive-unlabeled, gene-disjoint)
Metrics are positive-vs-unlabeled discrimination, not true accuracy (unlabeled paths are not confirmed negatives).

| model | AUROC_PU | AUPRC_PU |
| --- | --- | --- |
| logistic_regression | 0.9045283663704716 | 0.2100992486138535 |
| random_forest | 0.965029049897471 | 0.5376110580137831 |
| hist_gradient_boosting | 0.9582023239917976 | 0.5035495274955024 |
| mlp | 0.946701982228298 | 0.3583537702804397 |
| xgboost | 0.959765892002734 | 0.5214413289914794 |
| hetero_rgcn_path_gnn_PU_mean_seeds | 0.955462519936204 | 0.5784651868211 |
| gnn_ablation_no_string_edges | 0.9558441558441558 | 0.5774718075759641 |
| rf_ablation_without_transcriptomics | 0.9177118933697882 | 0.424165046441141 |

### Candidate regulators
| rank | gene_id | cross_genotype_consistency | n_candidate_paths | has_experimental_path | regulator_score |
| --- | --- | --- | --- | --- | --- |
| 1 | Os01g0348600 | 0.1111111111111111 | 181 | True | 2.520600391105748 |
| 2 | Os02g0580500 | 0.1111111111111111 | 81 | True | 1.400205491380904 |
| 3 | Os03g0663400 | 0.2222222222222222 | 0 | False | 1.201337851210025 |
| 4 | Os01g0759200 | 0.1111111111111111 | 127 | True | 1.1848828605166517 |
| 5 | Os01g0248400 | 0.1111111111111111 | 149 | True | 1.1700935519049285 |
| 6 | Os02g0208700 | 0.2222222222222222 | 103 | True | 1.090378270567815 |
| 7 | Os03g0168200 | 0.2222222222222222 | 0 | False | 1.0752086409340054 |
| 8 | Os01g0273900 | 0.2222222222222222 | 126 | True | 1.043216207591048 |
| 9 | Os01g0251000 | 0.2222222222222222 | 34 | False | 0.9911623630955796 |
| 10 | Os01g0107000 | 0.1111111111111111 | 133 | True | 0.9406442480083712 |

All candidates carry status `candidate_regulator_NOT_experimentally_confirmed`.

### Independent replication (GSE331250)
| genotype_gse331250 | n_sig_gse331250 | overlap_genes | hypergeom_p | direction_concordance |
| --- | --- | --- | --- | --- |
| FL478 | 228 | 69 | 8.0783876988033e-83 | 1.0 |
| Hassawi | 608 | 108 | 1.8832253026603962e-104 | 1.0 |
| IR29 | 1693 | 174 | 2.3272644205292042e-135 | 1.0 |
| Nonabokra | 459 | 117 | 5.235702962091384e-134 | 1.0 |

6/20 (previous h64 ranking) and 5/20 (tuned ranking) top regulators replicate at FDR<0.05 in ≥1 GSE331250 genotype; Os01g0642200 and Os02g0612900 replicate in 3/4 genotypes and are prioritized for experiments (see priority dossier).

### Novelty
Of the top-20 regulators, 1 is a known relationship recovered (CIPK30), 8 have independent computational support without salt literature, and 11 remain unvalidated hypotheses (class D).

## Discussion
The genome-wide salt DE signal replicates almost perfectly across two independent experiments (direction concordance 1.00 on all overlapping genes), but model-top paths do not transfer at individual-gene FDR level — ranking by graph models preferentially surfaces connected hubs whose own DE is modest. The two cross-dataset-replicated novel regulators are therefore the most defensible new candidates. Limitations: single primary microarray dataset at n=3; PU training without validated negatives; sparse TF annotation (1/250 seeds via UniProt bridge; PlantRegMap unavailable); observational causal screen (17 PC edges vs 2.6 permuted) reported only as undirected hypotheses. Experimental follow-up (qRT-PCR, ion phenotyping, CRISPR) is designed in the accompanying dossier but not performed here.

## Methods (summary)
GEO SOFT metadata verification and Agilent FE parsing (probe→locus median aggregation, log₂, quantile normalization); moderated-t DE with BH-FDR; STRING v12 API (taxon 39947, all evidence channels, experimental ≥0.7 flagged); PlantTFDB Osj TF families bridged via STRING UniProt accessions; KEGG osa via NCBI OSNPB-alias GeneID mapping; QuickGO by UniProt accession; heterogeneous dict-graph with per-edge provenance; DFS path discovery (2–5 edges); pure-PyTorch hetero R-GCN + attention path encoder (PU training, gene-disjoint splits, 3 seeds); PC-skeleton causal screen on residualized expression with bootstrap/permutation checks; Europe PMC novelty search. Full reproducibility details, checksums and versions: `REPRODUCIBILITY_MANIFEST.json`.

## References
1. Hossain MR et al. (2016) Front Plant Sci 7:567. PMID 27200040. DOI 10.3389/fpls.2016.00567. (GSE79043)
2. NCBI GEO GSE331250 (Agilent GPL6864 rice salinity; FL478/Hassawi/Nonabokra/IR29). Independent validation dataset.
3. STRING database v12 (string-db.org), Oryza sativa taxon 39947.
4. PlantTFDB Osj TF list (planttfdb.gao-lab.org). 5. KEGG (rest.kegg.jp), osa pathways. 6. QuickGO / EBI GOA. 7. Europe PMC.
