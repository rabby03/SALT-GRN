# Experimental Follow-up Prioritization Dossier
Priority candidates selected by: (i) cross-dataset DE replication in independent GSE331250, (ii) regulator score, (iii) novelty class. CIPK30 included as literature positive control. All statements trace to pipeline outputs listed per section; no new experimental results are claimed.

## Os01g0642200
- **Identity:** STRING 39947.Q5VNW4, preferred name Q5VNW4_ORYSJ, chromosome 1.0, TF family (PlantTFDB bridge): not annotated (PlantTFDB bridge)
- **Regulator rank:** 14 (score 0.82); candidate paths 0; experimental path support: False; cross-genotype DE consistency (GSE79043): 0.22
- **Novelty class:** D_novel_hypothesis_no_independent_validation; Europe PMC salt-lit hits: 0; top refs: []
- **GSE331250 replication:** 3 genotype(s) at FDR<0.05 concordant (Hassawi;IR29;Nonabokra), direction-concordant 4/4

**GSE79043 DE (salt vs control):**
- BRRIdhan 29: salt_vs_control: log2fc=-1.73, FDR=6.32e-01
- Banikat: salt_vs_control: log2fc=0.43, FDR=1.00e+00
- IR58: salt_vs_control: log2fc=-2.07, FDR=4.08e-01
- Nipponbare: salt_vs_control: log2fc=1.38, FDR=1.00e+00
- Oryza latifolia: salt_vs_control: log2fc=-2.74, FDR=1.02e-03
- Oryza rufipogon: salt_vs_control: log2fc=-2.33, FDR=5.38e-02
- PSBRc50: salt_vs_control: log2fc=-1.78, FDR=9.88e-01
- Pokkali: salt_vs_control: log2fc=-0.59, FDR=1.00e+00
- all_genotypes_pooled: salt_vs_control: log2fc=-1.14, FDR=4.20e-03

**GSE331250 DE (independent):**
- FL478: log2fc=-0.84, FDR=4.01e-01
- Hassawi: log2fc=-1.54, FDR=6.18e-03
- IR29: log2fc=-2.68, FDR=8.61e-06
- Nonabokra: log2fc=-1.69, FDR=2.88e-03

**STRING interactions (this gene's protein):**
- none >=0.70

**Suggested experimental follow-up (design only, no results claimed):**
1. qRT-PCR confirmation of salt response (0/120 mM NaCl, 0/6/24/48 h) in Pokkali + Nipponbare (and BRRI dhan29 if available), whole seedling/root/shoot separately.
2. Na⁺/K⁺ content phenotyping (shoot/root ICP-OES or flame photometry) under the same regime.
3. Genetic perturbation (CRISPR knockout and/or overexpression in Nipponbare background) followed by salt-survival, biomass and ion-homeostasis assays vs empty-vector control.
4. If STRING experimental partners exist, co-IP/Y2H validation of the top experimental partner interaction.

## Os02g0612900
- **Identity:** STRING 39947.Q6K623, preferred name Q6K623_ORYSJ, chromosome 2.0, TF family (PlantTFDB bridge): not annotated (PlantTFDB bridge)
- **Regulator rank:** 18 (score 0.72); candidate paths 76; experimental path support: False; cross-genotype DE consistency (GSE79043): 0.22
- **Novelty class:** D_novel_hypothesis_no_independent_validation; Europe PMC salt-lit hits: 0; top refs: []
- **GSE331250 replication:** 3 genotype(s) at FDR<0.05 concordant (FL478;Hassawi;Nonabokra), direction-concordant 4/4

**GSE79043 DE (salt vs control):**
- BRRIdhan 29: salt_vs_control: log2fc=1.27, FDR=8.94e-01
- Banikat: salt_vs_control: log2fc=-0.86, FDR=9.99e-01
- IR58: salt_vs_control: log2fc=1.31, FDR=7.08e-01
- Nipponbare: salt_vs_control: log2fc=-0.03, FDR=1.00e+00
- Oryza latifolia: salt_vs_control: log2fc=3.26, FDR=2.88e-03
- Oryza rufipogon: salt_vs_control: log2fc=1.14, FDR=8.75e-01
- PSBRc50: salt_vs_control: log2fc=1.55, FDR=9.88e-01
- Pokkali: salt_vs_control: log2fc=1.80, FDR=1.00e+00
- all_genotypes_pooled: salt_vs_control: log2fc=1.17, FDR=1.12e-02

**GSE331250 DE (independent):**
- FL478: log2fc=1.75, FDR=1.35e-02
- Hassawi: log2fc=1.73, FDR=7.75e-03
- IR29: log2fc=0.70, FDR=2.92e-01
- Nonabokra: log2fc=1.97, FDR=2.57e-03

**STRING interactions (this gene's protein):**
- none >=0.70

**GO terms (QuickGO, n=4):** GO:0000302; GO:0005737; GO:0006629; GO:0006950

**Top model-ranked paths from this gene:**
- P03633: Os02g0612900 -> Os03g0663400 -> Os04g0440000 -> Os02g0196600 -> osa04016 [computationally_supported] score=0.000
- P03636: Os02g0612900 -> Os03g0663400 -> Os04g0440000 -> Os02g0196600 -> Os06g0608500 -> osa03272 [computationally_supported] score=0.000
- P03635: Os02g0612900 -> Os03g0663400 -> Os04g0440000 -> Os02g0196600 -> Os06g0608500 -> osa03250 [computationally_supported] score=0.000
- P03637: Os02g0612900 -> Os03g0663400 -> Os04g0440000 -> Os02g0196600 -> Os06g0608500 -> osa04144 [computationally_supported] score=0.000
- P03692: Os02g0612900 -> Os03g0663400 -> Os04g0440000 -> Os03g0854400 -> Os10g0167700 -> Os03g0267800 [coexpression_supported] score=0.000

**Suggested experimental follow-up (design only, no results claimed):**
1. qRT-PCR confirmation of salt response (0/120 mM NaCl, 0/6/24/48 h) in Pokkali + Nipponbare (and BRRI dhan29 if available), whole seedling/root/shoot separately.
2. Na⁺/K⁺ content phenotyping (shoot/root ICP-OES or flame photometry) under the same regime.
3. Genetic perturbation (CRISPR knockout and/or overexpression in Nipponbare background) followed by salt-survival, biomass and ion-homeostasis assays vs empty-vector control.
4. If STRING experimental partners exist, co-IP/Y2H validation of the top experimental partner interaction.

## Os01g0759200
- **Identity:** STRING 39947.Q5JLQ9, preferred name CIPK30, chromosome 1.0, TF family (PlantTFDB bridge): not annotated (PlantTFDB bridge)
- **Regulator rank:** 4 (score 1.18); candidate paths 127; experimental path support: True; cross-genotype DE consistency (GSE79043): 0.11
- **Novelty class:** A_known_relationship_recovered; Europe PMC salt-lit hits: 2; top refs: [{'pmid': '36293306', 'doi': '10.3390/ijms232012451', 'title': 'The OsCBL8-OsCIPK17 Module Regulates Seedling Growth and Confers Resistance to Heat and Drought in Rice.'}, {'pmid': '28507554', 'doi': '10.3389/fpls.2017.00647', 'title': 'Large Differences in Gene Expression Responses to Drought and H
- **GSE331250 replication:** 0 genotype(s) at FDR<0.05 concordant (nan), direction-concordant 3/4

**GSE79043 DE (salt vs control):**
- BRRIdhan 29: salt_vs_control: log2fc=-0.22, FDR=1.00e+00
- Banikat: salt_vs_control: log2fc=-0.83, FDR=9.56e-01
- IR58: salt_vs_control: log2fc=0.25, FDR=9.92e-01
- Nipponbare: salt_vs_control: log2fc=0.25, FDR=1.00e+00
- Oryza latifolia: salt_vs_control: log2fc=-2.90, FDR=1.92e-03
- Oryza rufipogon: salt_vs_control: log2fc=0.66, FDR=1.00e+00
- PSBRc50: salt_vs_control: log2fc=-0.48, FDR=1.00e+00
- Pokkali: salt_vs_control: log2fc=0.12, FDR=1.00e+00
- all_genotypes_pooled: salt_vs_control: log2fc=-0.41, FDR=3.28e-01

**GSE331250 DE (independent):**
- FL478: log2fc=-0.32, FDR=9.70e-01
- Hassawi: log2fc=0.38, FDR=8.28e-01
- IR29: log2fc=-0.00, FDR=1.00e+00
- Nonabokra: log2fc=-0.02, FDR=1.00e+00

**STRING interactions (this gene's protein):**
- 39947.Q6K3D4 (Q6K3D4_ORYSJ): score=0.90, experimental=0.708, database=0.669, coexpr=0.077, textmining=0.0
- 39947.Q7EYM9 (Q7EYM9_ORYSJ): score=0.79, experimental=0.671, database=0.309, coexpr=0.0, textmining=0.147
- 39947.Q10E16 (Q10E16_ORYSJ): score=0.78, experimental=0.437, database=0.49, coexpr=0.0, textmining=0.154

**GO terms (QuickGO, n=7):** GO:0004672; GO:0004674; GO:0005524; GO:0007165; GO:0106310

**Top model-ranked paths from this gene:**
- P01852: Os01g0759200 -> 39947.Q5JLQ9 -> 39947.Q6K3D4 -> 39947.Q5SNE1 -> Os01g0187400 -> Os03g0310400 [protein_association_experimental] score=0.999
- P01851: Os01g0759200 -> 39947.Q5JLQ9 -> 39947.Q6K3D4 -> 39947.Q5SNE1 -> Os01g0187400 -> Os06g0136000 [protein_association_experimental] score=0.999
- P01849: Os01g0759200 -> 39947.Q5JLQ9 -> 39947.Q6K3D4 -> 39947.Q5SNE1 -> Os01g0187400 -> Os03g0410300 [protein_association_experimental] score=0.999
- P01848: Os01g0759200 -> 39947.Q5JLQ9 -> 39947.Q6K3D4 -> 39947.Q5SNE1 -> Os01g0187400 -> Os12g0147800 [protein_association_experimental] score=0.999
- P01854: Os01g0759200 -> 39947.Q5JLQ9 -> 39947.Q6K3D4 -> 39947.Q5ZCK5 -> Os01g0135700 [protein_association_experimental] score=0.999

**Suggested experimental follow-up (design only, no results claimed):**
1. qRT-PCR confirmation of salt response (0/120 mM NaCl, 0/6/24/48 h) in Pokkali + Nipponbare (and BRRI dhan29 if available), whole seedling/root/shoot separately.
2. Na⁺/K⁺ content phenotyping (shoot/root ICP-OES or flame photometry) under the same regime.
3. Genetic perturbation (CRISPR knockout and/or overexpression in Nipponbare background) followed by salt-survival, biomass and ion-homeostasis assays vs empty-vector control.
4. If STRING experimental partners exist, co-IP/Y2H validation of the top experimental partner interaction.

## Prioritization rationale (summary)
- **Os01g0642200 & Os02g0612900:** replicated at FDR in 3/4 independent genotypes with concordant direction; novelty-D (no salt literature hit) → now the highest-value *new* candidates; proceed to qPCR + perturbation.
- **CIPK30 (Os01g0759200):** novelty-A positive control (known salt-signaling literature, 2 Europe PMC hits); not FDR-replicated in GSE331250 — use as assay positive control, not as a novel claim.
- Deprioritize: Os01g0251000 (direction-discordant 0/4 in GSE331250); top model paths from Os01g0348600 (source gene itself non-replicating).
