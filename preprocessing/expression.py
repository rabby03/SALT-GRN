"""Parse GSE79043 RAW.tar microarray files, probe->gene aggregation, quantile normalization, QC."""
import gzip, io, tarfile
from pathlib import Path
import numpy as np
import pandas as pd
from utils import ROOT, setup_logger, Progress
log = setup_logger("expression")

def extract_raw_tar(tar_path, out_dir):
    out_dir = Path(out_dir); out_dir.mkdir(parents=True, exist_ok=True)
    members = []
    with tarfile.open(tar_path) as tf:
        for m in tf.getmembers():
            if m.isfile():
                tf.extract(m, out_dir); members.append(m.name)
    log.info("extracted %d files from tar", len(members))
    return members

def parse_gsm_file(path):
    """Parse Agilent FeatureExtractor txt.gz (GSE79043 RAW files).

    Format: sections with TYPE / FEATURES|STATS|FEPARAMS header lines then DATA lines.
    In the FEATURES section we take ProbeName + gProcessedSignal, ControlType==0 only
    (excludes GE_BrightCorner/DarkCorner spike-in controls). Falls back to GEO
    ID_REF/VALUE table format if present.
    """
    rows = []
    opener = gzip.open if str(path).endswith(".gz") else open
    header = None; idx_probe = idx_val = idx_ctrl = None; in_features = False
    with opener(path, "rt", errors="replace") as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith("!sample_table_begin"):
                in_features = True; header = ["ID_REF", "VALUE"]; continue
            if line.startswith("FEATURES\t"):
                in_features = True
                header = line.split("\t")[1:]
                try:
                    idx_probe = header.index("ProbeName"); idx_val = header.index("gProcessedSignal")
                    idx_ctrl = header.index("ControlType")
                except ValueError:
                    in_features = False
                continue
            if line.startswith(("TYPE\t", "STATS\t", "FEPARAMS\t")) and not line.startswith("FEATURES"):
                in_features = False; header = None; continue
            if line.startswith("DATA\t") and in_features and header:
                parts = line.split("\t")[1:]
                if idx_probe is not None:
                    if len(parts) <= max(idx_probe, idx_val): continue
                    if idx_ctrl is not None and len(parts) > idx_ctrl and parts[idx_ctrl].strip() not in ("0", "0.0"):
                        continue
                    try: rows.append((parts[idx_probe], float(parts[idx_val])))
                    except ValueError: pass
                elif len(parts) >= 2:
                    try: rows.append((parts[0], float(parts[1])))
                    except ValueError: pass
    return rows

def build_probe_matrix(files):
    """files: dict sample_id(GSM) -> path. Returns probe x sample DataFrame."""
    cols = {}
    items = sorted(files.items())
    bar = Progress(len(items), "parsing GSM expression files")
    for gsm, p in items:
        rows = parse_gsm_file(p)
        cols[gsm] = dict(rows)
        bar.update(1, msg=f"{gsm}: {len(rows)} probes")
        log.info("%s: %d probes", gsm, len(rows))
    bar.close(f"{len(items)} files parsed")
    df = pd.DataFrame(cols)
    return df

def probe_to_locus(probe_id):
    """'Os01g0532600|mRNA|AJ491820|CDS+3'UTR' -> 'Os01g0532600'. Retains original in mapping table."""
    return str(probe_id).split("|")[0].strip()

def aggregate_probes_to_genes(probe_df):
    loci = [probe_to_locus(p) for p in probe_df.index]
    d = probe_df.copy(); d.index = loci
    gene = d.groupby(level=0).median()
    mapping = pd.DataFrame({"probe_id": probe_df.index, "locus_id_msU": loci}).drop_duplicates()
    return gene, mapping

def quantile_normalize(df):
    X = df.values.astype(float)
    order = np.argsort(X, axis=0)
    ranks = np.empty_like(order)
    for j in range(X.shape[1]):
        ranks[order[:, j], j] = np.arange(X.shape[0])
    sorted_vals = np.sort(X, axis=0)
    mean_by_rank = sorted_vals.mean(axis=1)
    out = mean_by_rank[ranks]
    return pd.DataFrame(out, index=df.index, columns=df.columns)

def decide_transform(df):
    """GEO GSE79043 VALUEs are processed signal intensities that already contain
    <=0 values (log-like/normalized). Never log-transform such data. If all
    values >=0 and max large, apply log2(x+1) and say so."""
    vals = df.values
    if np.nanmin(vals) <= 0 or np.nanmax(vals) < 50:
        return df, "none_already_normalized_values_used_as_provided"
    return np.log2(df.clip(lower=0) + 1), "log2(x+1)_applied"

def qc_stats(gene_df, sample_meta):
    rows = []
    for gsm in gene_df.columns:
        v = gene_df[gsm].values
        rows.append({"geo_accession": gsm, "n_missing": int(np.isnan(v).sum()),
                     "mean": float(np.nanmean(v)), "median": float(np.nanmedian(v)),
                     "sd": float(np.nanstd(v))})
    qc = pd.DataFrame(rows).merge(sample_meta, on="geo_accession", how="left")
    # duplicate detection: identical columns
    dup = gene_df.T.duplicated().sum()
    qc.attrs["duplicate_columns"] = int(dup)
    corr = gene_df.corr(method="pearson")
    return qc, corr
