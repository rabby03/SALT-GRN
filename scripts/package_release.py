"""Build release bundle: CITATION.cff, reproducibility manifest (versions+checksums),
artifact inventory, and SALT-GRN_release.zip (raw downloads/cache excluded, documented)."""
import hashlib, json, sys, zipfile
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import numpy, pandas, scipy, sklearn, matplotlib, torch
from utils import ROOT, now_iso, phase, phase_done

EXCLUDE_PREFIXES = ("data/raw/", ".git", "__pycache__", "sn-article-template/", "els-cas-templates(2)/", "paper-elsevier", "paper-elsevier-v2/", "paper-elsevier-v3/", "paper-elsevier-v4/")  # paper files stay local-only, never in repo/release zip
EXCLUDE_FILES = {"reports/final_report/manuscript_draft.md"}
KEY_ARTIFACTS = [
    "data/processed/dataset_manifest.json", "data/processed/differential_expression.csv",
    "data/processed/gene_expression_matrix.csv", "data/processed/sample_metadata.csv",
    "data/processed/genotype_metadata.csv", "data/processed/identifier_mapping.csv",
    "data/processed/string_interactions.csv", "data/processed/pathway_annotations.csv",
    "data/processed/candidate_paths.json", "data/processed/candidate_path_features.csv",
    "data/networks/heterogeneous_graph.pt", "data/networks/graph_statistics.json",
    "reports/candidate_regulators/candidate_master_regulators.csv",
    "reports/candidate_regulators/candidate_path_ranking.csv",
    "reports/candidate_regulators/priority_followup_dossier.md",
    "reports/tables/evaluation_metrics.csv", "reports/tables/gnn_tuning_sweep.csv",
    "reports/tables/cross_dataset_overlap_gse331250.csv",
    "reports/final_report/final_research_report.md",
]

def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

def main():
    t = phase("Package release | CITATION + manifest + zip")
    checksums = {}
    for rel in KEY_ARTIFACTS:
        p = ROOT/rel
        if p.exists():
            checksums[rel] = {"sha256": sha256(p), "bytes": p.stat().st_size}
    citation = """cff-version: 1.2.0
title: "SALT-GRN: Causal Multi-Omics Graph Learning for Discovering Salt-Tolerance Gene Regulatory Networks in Bangladeshi Rice Varieties"
message: "Please cite the SALT-GRN software and the primary dataset paper (Hossain et al. 2016, PMID 27200040)"
authors:
  - name: "SALT-GRN contributors (TBD)"
version: "1.0.0"
date-released: "2026-12-13"
license: "MIT (code); data subject to source database terms (NCBI GEO, STRING, KEGG, QuickGO)"
keywords: ["rice", "salinity", "gene regulatory network", "graph neural network", "Oryza sativa", "Bangladesh"]
references:
  - title: "Trait Specific Expression Profiling of Salt Stress Responsive Genes in Diverse Rice Genotypes as Determined by Modified Significance Analysis of Microarrays"
    authors: [{family: Hossain, given: MR}, {family: Bassel, given: GW}, {family: Pritchard, given: J}, {family: Sharma, given: GP}, {family: Ford-Lloyd, given: BV}]
    year: 2016
    journal: "Frontiers in Plant Science"
    doi: "10.3389/fpls.2016.00567"
    identifiers: [{type: pubmed, value: "27200040"}]
"""
    (ROOT/"CITATION.cff").write_text(citation)
    manifest = {
        "release": "SALT-GRN 1.0.0", "generated_at": now_iso(),
        "python": sys.version.split()[0],
        "libraries": {"numpy": numpy.__version__, "pandas": pandas.__version__, "scipy": scipy.__version__,
                      "scikit-learn": sklearn.__version__, "matplotlib": matplotlib.__version__, "torch": torch.__version__},
        "random_seed": 42,
        "torch_geometric": "not used (pure-PyTorch hetero R-GCN; graph exported as plain dict)",
        "networkx": "not used (dict graph + numpy layout)",
        "primary_dataset": {"accession": "GSE79043", "platform": "GPL8852", "pmid": "27200040", "doi": "10.3389/fpls.2016.00567",
                            "download": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE79nnn/GSE79043/suppl/GSE79043_RAW.tar"},
        "validation_dataset": {"accession": "GSE331250", "platform": "GPL6864",
                               "download": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE331nnn/GSE331250/suppl/GSE331250_RAW.tar"},
        "excluded_raw_downloads_note": "data/raw/** (GEO tars, extracted FE files, API cache) excluded from zip; re-download via URLs above; API cache regenerates automatically.",
        "checksums_sha256": checksums,
        "config_files": ["config/config.yaml", "config/datasets.yaml", "config/thresholds.yaml"],
        "improvement_experiments_v2": {
            "scripts": ["experiments/v2_strict_splits.py", "experiments/v2_coverage_tf.py", "experiments/v2_coverage_recovery.py",
                        "experiments/v2_candidates.py", "experiments/v2_deliverables.py",
                        "experiments/leakage_splits.py", "experiments/pu_analysis.py", "experiments/multiseed_eval.py", "experiments/candidate_evidence_v2.py"],
            "deliverables": ["experiments/v2/research_audit.md", "experiments/v2/leakage_audit.md", "experiments/v2/tf_mapping_report.md",
                             "experiments/v2/candidate_evidence_report.md", "experiments/v2/evaluation_comparison.csv",
                             "experiments/v2/candidate_ranking.csv", "experiments/v2/figures/candidate_modules_v2.pdf"],
            "original_outputs_preserved": True,
            "paper_files_local_only": ["paper-elsevier/", "sn-article-template/", "els-cas-templates(2)/", "reports/final_report/manuscript_draft.md"],
        },
    }
    (ROOT/"REPRODUCIBILITY_MANIFEST.json").write_text(json.dumps(manifest, indent=2))
    # zip
    zpath = ROOT/"SALT-GRN_release.zip"
    n_inside = 0
    with zipfile.ZipFile(zpath, "w", zipfile.ZIP_DEFLATED) as z:
        for p in sorted(ROOT.rglob("*")):
            if not p.is_file(): continue
            rel = str(p.relative_to(ROOT))
            if any(rel.startswith(x) for x in EXCLUDE_PREFIXES): continue
            if rel in EXCLUDE_FILES: continue
            if "__pycache__" in rel or rel.endswith(".pyc"): continue
            if rel == "SALT-GRN_release.zip": continue
            z.write(p, f"SALT-GRN/{rel}"); n_inside += 1
    print(f"zip: {zpath} ({zpath.stat().st_size/1e6:.1f} MB, {n_inside} files)", flush=True)
    phase_done(t, f"manifest checksums={len(checksums)} artifacts")
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
