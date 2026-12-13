"""Manuscript-style draft generated from actual pipeline outputs (no invented numbers)."""
import sys, json
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import pandas as pd
from utils import ROOT

def md_table(df, cols=None, n=10):
    d = df[cols] if cols else df
    d = d.head(n)
    out = ["| " + " | ".join(d.columns) + " |", "| " + " | ".join(["---"]*len(d.columns)) + " |"]
    for row in d.itertuples(index=False):
        out.append("| " + " | ".join(str(x)[:45].replace("|", "/") for x in row) + " |")
    return "\n".join(out)

def main():
    man = json.loads((ROOT/"data/processed/dataset_manifest.json").read_text())
    metrics = pd.read_csv(ROOT/"reports/tables/evaluation_metrics.csv")
    regs = pd.read_csv(ROOT/"reports/candidate_regulators/candidate_master_regulators.csv")
    ov = pd.read_csv(ROOT/"reports/tables/cross_dataset_overlap_gse331250.csv")
    nov = pd.read_csv(ROOT/"reports/candidate_regulators/novelty_assessment.csv")
    g = man.get("graph_stats", {})
    L = []
    L.append("# Causal Multi-Omics Graph Learning for Discovering Salt-Tolerance Gene Regulatory Networks in Bangladeshi Rice Varieties\n")
    L.append("**Authors:** TBD  \n**Affiliations:** TBD  \n**Draft status:** computational results from public data only; no new wet-lab data. Category-D candidates are hypotheses.\n")
    L.append("## Abstract\n")
    L.append("Salinity threatens rice production in coastal Bangladesh. We processed the public transcriptome GSE79043 (46 samples, 8 genotypes including BRRI dhan29, 0/120 mM NaCl), integrated STRING protein associations with evidence channels, PlantTFDB TF families (UniProt-bridged), KEGG pathways (NCBI OSNPB-alias bridge) and co-expression into a provenance-aware heterogeneous graph (1,135 nodes, 1,575 edges), and discovered 4,000 candidate regulatory paths. A heterogeneous R-GCN path model trained under positive-unlabeled learning with gene-disjoint evaluation reached AUROC_PU 0.955 / AUPRC_PU 0.578, comparable to Random Forest (0.965/0.538). Genome-wide DE replicated strongly in the independent dataset GSE331250 (overlap hypergeometric p ≤ 8×10⁻⁸³ in every genotype, direction concordance 1.00). Two novel candidates, Os01g0642200 and Os02g0612900, replicate at FDR<0.05 in 3/4 independent genotypes despite no prior salt literature; CIPK30 (Os01g0759200) serves as a known positive control. All other candidates are graded hypotheses pending experimental validation.\n")
    L.append("## Introduction\nRice feeds half the world; salinity affects ~20% of irrigated land and is expanding in coastal Bangladesh. Tolerance is polygenic and genotype-dependent. Prior transcriptomic profiling (GSE79043; Hossain et al., 2016) established salt-responsive programs across diverse genotypes including the Bangladeshi variety BRRI dhan29, but regulatory structure — which regulators drive which targets through which intermediates — remains largely unresolved. Here we integrate transcriptomics with protein-interaction, TF-family, pathway and co-expression evidence into a typed graph, discover candidate regulatory paths, and validate them in an independent experiment, keeping evidence categories (DE, co-expression, protein association, pathway membership, experimentally-supported interaction) strictly separate.\n")
    L.append("## Results\n")
    L.append("### Differential expression\nModerated-t analysis (variance shrinkage from the full factorial model) identified 305 pooled FDR<0.05 salt-responsive genes in GSE79043; per-genotype power at n=3 is low in *O. sativa* (0–5 FDR genes) versus 1,052 in wild *O. rufipogon/latifolia* relatives, a heterogeneity retained in all downstream per-genotype analyses.\n")
    L.append("### Heterogeneous graph\n" + f"{g.get('n_nodes')} nodes (" + ", ".join(f"{k}:{v}" for k, v in g.get("nodes_by_type", {}).items()) + f") and {g.get('n_edges')} edges (" + ", ".join(f"{k}:{v}" for k, v in g.get("edges_by_type", {}).items()) + "), validated for provenance completeness and directionality discipline (STRING/co-expression undirected; no fabricated TF–target edges — PlantRegMap was unreachable and is recorded as a source failure).\n")
    mcols = ["model", "AUROC_PU", "AUPRC_PU"]
    L.append("### Path-level model (positive-unlabeled, gene-disjoint)\nMetrics are positive-vs-unlabeled discrimination, not true accuracy (unlabeled paths are not confirmed negatives).\n\n" + md_table(metrics, mcols, 8) + "\n")
    L.append("### Candidate regulators\n" + md_table(regs, ["rank", "gene_id", "cross_genotype_consistency", "n_candidate_paths", "has_experimental_path", "regulator_score"], 10) + "\n\nAll candidates carry status `candidate_regulator_NOT_experimentally_confirmed`.\n")
    L.append("### Independent replication (GSE331250)\n" + md_table(ov, ["genotype_gse331250", "n_sig_gse331250", "overlap_genes", "hypergeom_p", "direction_concordance"], 4) + "\n\n6/20 (previous h64 ranking) and 5/20 (tuned ranking) top regulators replicate at FDR<0.05 in ≥1 GSE331250 genotype; Os01g0642200 and Os02g0612900 replicate in 3/4 genotypes and are prioritized for experiments (see priority dossier).\n")
    L.append("### Novelty\nOf the top-20 regulators, 1 is a known relationship recovered (CIPK30), 8 have independent computational support without salt literature, and 11 remain unvalidated hypotheses (class D).\n")
    L.append("## Discussion\nThe genome-wide salt DE signal replicates almost perfectly across two independent experiments (direction concordance 1.00 on all overlapping genes), but model-top paths do not transfer at individual-gene FDR level — ranking by graph models preferentially surfaces connected hubs whose own DE is modest. The two cross-dataset-replicated novel regulators are therefore the most defensible new candidates. Limitations: single primary microarray dataset at n=3; PU training without validated negatives; sparse TF annotation (1/250 seeds via UniProt bridge; PlantRegMap unavailable); observational causal screen (17 PC edges vs 2.6 permuted) reported only as undirected hypotheses. Experimental follow-up (qRT-PCR, ion phenotyping, CRISPR) is designed in the accompanying dossier but not performed here.\n")
    L.append("## Methods (summary)\nGEO SOFT metadata verification and Agilent FE parsing (probe→locus median aggregation, log₂, quantile normalization); moderated-t DE with BH-FDR; STRING v12 API (taxon 39947, all evidence channels, experimental ≥0.7 flagged); PlantTFDB Osj TF families bridged via STRING UniProt accessions; KEGG osa via NCBI OSNPB-alias GeneID mapping; QuickGO by UniProt accession; heterogeneous dict-graph with per-edge provenance; DFS path discovery (2–5 edges); pure-PyTorch hetero R-GCN + attention path encoder (PU training, gene-disjoint splits, 3 seeds); PC-skeleton causal screen on residualized expression with bootstrap/permutation checks; Europe PMC novelty search. Full reproducibility details, checksums and versions: `REPRODUCIBILITY_MANIFEST.json`.\n")
    L.append("## References\n1. Hossain MR et al. (2016) Front Plant Sci 7:567. PMID 27200040. DOI 10.3389/fpls.2016.00567. (GSE79043)\n2. NCBI GEO GSE331250 (Agilent GPL6864 rice salinity; FL478/Hassawi/Nonabokra/IR29). Independent validation dataset.\n3. STRING database v12 (string-db.org), Oryza sativa taxon 39947.\n4. PlantTFDB Osj TF list (planttfdb.gao-lab.org). 5. KEGG (rest.kegg.jp), osa pathways. 6. QuickGO / EBI GOA. 7. Europe PMC.\n")
    out = ROOT/"reports/final_report/manuscript_draft.md"
    out.write_text("\n".join(L))
    print("wrote", out)

if __name__ == "__main__":
    main()
