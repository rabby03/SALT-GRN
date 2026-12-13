"""PlantTFDB Oryza sativa japonica (Osj) TF list (family annotation, LOC_Os* ids)
and PlantRegMap TF-target attempt. Per-source failures are returned, never hidden.
TF-target edges are ONLY created from a retrieved TF-target file; TF family
membership alone never creates a TF->target edge.
"""
import gzip, io
import pandas as pd
from utils import fetch, setup_logger
log = setup_logger("plant_tf")

TFDB_URL = "https://planttfdb.gao-lab.org/download/TF_list/Osj_TF_list.txt.gz"
REGMAP_CANDIDATES = [
    "https://plantregmap.cbi.pku.edu.cn/download/RegulatoryNetwork/Osa.regulatory_network.txt.gz",
    "https://plantregmap.cbi.pku.edu.cn/download.php?species=Osa",
]

def download_tf_list():
    raw = fetch(TFDB_URL, binary=True, cache_key="planttfdb_osj_tf_list", timeout=60)
    text = gzip.decompress(raw).decode("utf-8", errors="replace")
    df = pd.read_csv(io.StringIO(text), sep="\t")
    # Gene_ID like LOC_Os01g04750 -> canonical locus Os01g04750
    df["gene_id"] = df["Gene_ID"].str.replace("LOC_", "", regex=False)
    return df[["gene_id", "Gene_ID", "Family"]].rename(columns={"Family": "tf_family", "Gene_ID": "tfdb_gene_id"})

def try_tf_targets():
    """Attempt PlantRegMap. Returns (df_or_None, error_report_list)."""
    errors = []
    for url in REGMAP_CANDIDATES:
        try:
            raw = fetch(url, binary=True, cache_key="plantregmap_tftarget", timeout=45, retries=1)
            if raw[:2] == b"\x1f\x8b":
                text = gzip.decompress(raw).decode("utf-8", errors="replace")
            else:
                text = raw.decode("utf-8", errors="replace")
            if "\t" in text[:2000] and len(text) > 1000:
                return pd.read_csv(io.StringIO(text), sep="\t"), errors
            errors.append({"source": "PlantRegMap", "url": url, "error": "response not a TF-target table"})
        except Exception as e:
            errors.append({"source": "PlantRegMap", "url": url, "error": str(e)[:300]})
    return None, errors

def get_tf_annotation(cache_only_on_failure=True):
    report = []
    try:
        tf = download_tf_list()
        report.append({"source": "PlantTFDB Osj TF list", "status": "ok", "n_tf": len(tf)})
    except Exception as e:
        tf = pd.DataFrame(columns=["gene_id", "tfdb_gene_id", "tf_family"])
        report.append({"source": "PlantTFDB Osj TF list", "status": "failed", "error": str(e)[:300]})
    targets, errs = try_tf_targets()
    report.append({"source": "PlantRegMap TF-target", "status": "ok" if targets is not None else "failed",
                   "n": 0 if targets is None else len(targets)})
    report.extend(errs)
    return tf, targets, report


def tf_uniprot_bridge(tf_df, species=39947):
    """Bridge PlantTFDB LOC_Os ids -> UniProt accessions via STRING resolution.
    PlantTFDB japonica Gene_IDs (LOC_Os01g04750-style) do NOT textually equal MSU
    locus ids (Os01g0475000-style), so direct string matching fails (verified:
    0/250 seed overlap). STRING resolves LOC_Os ids to UniProt accessions, and
    seed genes resolve to the same accessions - that is the documented bridge.
    Returns dict accession -> tf_family."""
    from enrichment.string import resolve_ids
    if tf_df is None or len(tf_df) == 0: return {}
    loc_ids = tf_df["tfdb_gene_id"].dropna().unique().tolist()
    resolved = resolve_ids(loc_ids, species)
    fam_by_loc = dict(zip(tf_df["tfdb_gene_id"], tf_df["tf_family"]))
    out = {}
    for loc, r in resolved.items():
        sid = str(r.get("stringId", ""))
        if sid:
            acc = sid.split(".")[-1]
            if loc in fam_by_loc: out[acc] = fam_by_loc[loc]
    return out
