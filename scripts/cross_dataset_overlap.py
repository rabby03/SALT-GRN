"""Cross-dataset validation: GSE331250 (independent Agilent rice salinity dataset,
FL478/Hassawi/Nonabokra/IR29, 0/120mM, 48h whole seedling) vs GSE79043 DE.
Same FE file format/probe IDs, so probe->locus aggregation is identical.
DE per genotype via moderated t (same method as primary), overlap by hypergeometric
test + direction concordance. GSE33015 was excluded after verification: it is an
Arabidopsis root-meristem dataset, not rice salinity (see cross_dataset_attempt.json).
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import numpy as np
import pandas as pd
from scipy.stats import hypergeom
from utils import ROOT, write_json, phase, phase_done, Progress
from preprocessing.expression import parse_gsm_file, aggregate_probes_to_genes, decide_transform, quantile_normalize, extract_raw_tar
from preprocessing.differential_expression import _moderated_variance, _contrast, _frame
from discovery.discover_geo import _load_soft

def main():
    t = phase("Cross-dataset GSE331250 | parse FE files + DE + overlap vs GSE79043")
    tar = ROOT/"data/raw/geo/GSE331250/GSE331250_RAW.tar"
    ext = ROOT/"data/raw/geo/GSE331250/extracted"
    if not ext.exists() or len(list(ext.glob("*.txt.gz"))) < 20:
        extract_raw_tar(tar, ext)
    files = {p.name.split("_")[0]: p for p in sorted(ext.glob("GSM*.txt.gz"))}
    print(f"FE files: {len(files)}", flush=True)
    cols = {}
    bar = Progress(len(files), "parsing GSE331250 FE files")
    for gsm, p in sorted(files.items()):
        cols[gsm] = dict(parse_gsm_file(p)); bar.update(1, msg=gsm)
    bar.close("parsed")
    probe_df = pd.DataFrame(cols)
    gene_raw, _ = aggregate_probes_to_genes(probe_df)
    gene_df, note = decide_transform(gene_raw)
    gene_df = quantile_normalize(gene_df)
    print(f"gene matrix {gene_df.shape}, transform={note}", flush=True)

    # sample design from GEO SOFT titles (FL478_120mM_r1 etc.)
    blocks = _load_soft("GSE331250")
    meta = []
    for kind, f in blocks:
        if kind != "SAMPLE": continue
        gsm = f["Sample_geo_accession"][0]
        title = f["Sample_title"][0]
        geno = title.split("_")[0]
        trt = "salt" if "120mM" in title else "control"
        meta.append({"geo_accession": gsm, "genotype": geno, "treatment": trt, "title": title})
    meta = pd.DataFrame(meta).set_index("geo_accession").loc[gene_df.columns].reset_index().rename(columns={"index": "geo_accession"})
    if "geo_accession" not in meta.columns:  # reset naming fallback
        meta = meta.rename(columns={meta.columns[0]: "geo_accession"})
    cells = (meta.genotype + "|" + meta.treatment).values
    s2, dfree = _moderated_variance(gene_df.values.astype(float), cells)
    out = []
    for geno, sub in meta.groupby("genotype"):
        salt = [list(gene_df.columns).index(g) for g in sub.loc[sub.treatment == "salt", "geo_accession"]]
        ctrl = [list(gene_df.columns).index(g) for g in sub.loc[sub.treatment == "control", "geo_accession"]]
        lfc, se, p = _contrast(gene_df.values.astype(float), salt, ctrl, s2, dfree)
        d = _frame(gene_df.index.values, lfc, se, p, f"{geno}: salt_vs_control", "in_salt")
        d["genotype"] = geno; out.append(d)
    de2 = pd.concat(out, ignore_index=True)
    de2.to_csv(ROOT/"reports/tables/gse331250_differential_expression.csv", index=False)

    de1 = pd.read_csv(ROOT/"data/processed/differential_expression.csv")
    pooled1 = de1[de1.comparison == "all_genotypes_pooled: salt_vs_control"]
    rows = []
    bg = set(gene_df.index) & set(pooled1.gene_id)
    sig1 = set(pooled1.loc[pooled1.adj_p_value < 0.05, "gene_id"]) & bg
    lfc1 = pooled1.set_index("gene_id")["log2fc"]
    for geno, sub in de2.groupby("genotype"):
        sig2 = set(sub.loc[sub.adj_p_value < 0.05, "gene_id"]) & bg
        inter = sig1 & sig2
        # direction concordance on overlap (using pooled1 lfc sign vs this genotype lfc sign)
        lfc2 = sub.set_index("gene_id")["log2fc"]
        conc = np.mean([np.sign(lfc1[g]) == np.sign(lfc2[g]) for g in inter]) if inter else np.nan
        pval = hypergeom.sf(len(inter) - 1, len(bg), len(sig1), len(sig2)) if sig2 else np.nan
        rows.append({"genotype_gse331250": geno, "n_sig_gse331250": len(sig2), "n_sig_gse79043_pooled": len(sig1),
                     "background_genes": len(bg), "overlap_genes": len(inter), "hypergeom_p": float(pval),
                     "direction_concordance": float(conc) if inter else None,
                     "overlap_gene_list": ";".join(sorted(inter)[:50])})
        print(rows[-1], flush=True)
    ov = pd.DataFrame(rows)
    ov.to_csv(ROOT/"reports/tables/cross_dataset_overlap_gse331250.csv", index=False)
    meta_out = {"dataset": "GSE331250", "design": "FL478/Hassawi/Nonabokra/IR29 whole seedling 0/120mM 48h, Agilent GPL6864 FE files",
                "excluded_candidates": [
                    {"accession": "GSE33015", "reason": "Verified via GEO SOFT: Arabidopsis thaliana root meristem (PHABULOSA), not rice salinity"},
                    {"accession": "GSE133480/GSE210952", "reason": "Empty series matrices (RNA-seq, data in SRA only) - not integrated"}],
                "transform_gse331250": note, "overlap": rows}
    write_json(meta_out, "reports/tables/cross_dataset_gse331250.json")
    phase_done(t, f"overlap rows={len(rows)}")
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
