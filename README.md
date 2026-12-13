# SALT-GRN

Causal Multi-Omics Graph Learning for Discovering Salt-Tolerance Gene Regulatory Networks in Bangladeshi Rice Varieties.

## Install
```bash
conda env create -f environment.yml && conda activate salt-grn
# or: pip install -r requirements.txt
```

## Data (verified primary dataset)
GSE79043 (Hossain et al. 2016, PMID 27200040) is downloaded by the pipeline
metadata fetchers; the 117 MB expression archive must be present once:
```bash
mkdir -p data/raw/geo/GSE79043
curl -o data/raw/geo/GSE79043/GSE79043_RAW.tar \
  https://ftp.ncbi.nlm.nih.gov/geo/series/GSE79nnn/GSE79043/suppl/GSE79043_RAW.tar
```

## Run (all phases 1-10)
```bash
python3 -u main.py            # full run with live progress bars + debug text per phase
                              # (STRING/KEGG/QuickGO/EuropePMC are cached in data/raw/cache)
python3 -u main.py --quick    # fewer epochs/seeds (smoke)
python scripts/generate_report.py
python -m pytest tests/ -q
python scripts/make_synthetic.py   # synthetic fixture for tests ONLY (never mixed with results)
```

## Outputs
- `data/processed/` dataset_manifest.json, sample/genotype metadata, expression matrix,
  DE table, identifier mapping, STRING/TF/pathway tables, candidate paths + features + dataset (.pt)
- `data/networks/` heterogeneous_graph.pt + nodes/edges CSV + metadata/statistics/validation JSON
- `reports/tables/` metrics, ablations, enrichment, causal hypotheses
- `reports/candidate_regulators/` regulator ranking, path ranking, explanations, novelty
- `reports/figures/` PNG+SVG+PDF figures; `reports/final_report/final_research_report.md`

## Implementation notes
- **No networkx**: the heterogeneous graph is a plain dict (`nodes`/`edges`) with
  hand-written traversal, component counting and a numpy Fruchterman–Reingold
  layout for figures. The GNN is pure PyTorch (PyG optional).
- Progress bars (`utils.Progress`) + phase banners show live debug text for
  GSM parsing, STRING partners, QuickGO, path DFS, GNN epochs, causal bootstrap
  and novelty searches.
- Identifier bridges (all verified against live APIs, failures recorded in
  `data/processed/annotation_source_report.json`): MSU locus → STRING UniProt
  accession → NCBI GeneID (UniProt xref) → KEGG; PlantTFDB LOC_Os ids → STRING
  UniProt accessions → seed-gene TF families. Direct NCBI `[Gene Name]` symbol
  search and QuickGO `xrefs=` were verified to return nothing and are not used.

## Release bundle
`SALT-GRN_release.zip` (built by `scripts/package_release.py`) contains code,
configs, processed outputs, graph/paths, reports/figures, `CITATION.cff`, and
`REPRODUCIBILITY_MANIFEST.json` (library versions + SHA-256 checksums of 19 key
artifacts). Raw GEO downloads and the API cache under `data/raw/` are excluded;
re-fetch URLs are in the manifest. Manuscript draft:
`reports/final_report/manuscript_draft.md` (generated from outputs by
`scripts/write_manuscript.py`).

## Scientific constraints honoured
DE ≠ regulation; co-expression ≠ regulation; STRING association ≠ direct regulation;
attention ≠ causality; unknown interactions are NOT negatives (PU learning);
no invented Bangladeshi-variety phenotypes; no fabricated TF–target edges
(PlantRegMap failure is recorded); category-D novelty = hypothesis only.
