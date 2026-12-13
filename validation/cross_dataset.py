"""Cross-dataset attempt: fetch a second dataset's series matrix if publicly
available and compute salt-vs-control DE overlap. Any failure is recorded -
integration only happens on verified parse. GSE33015 (candidate in config)
is attempted; its design (IR29/FL478) differs from GSE79043, so overlap is
interpreted as cross-genotype reproducibility, not same-experiment replication.
"""
import gzip, io
import numpy as np
import pandas as pd
from scipy import stats
from utils import fetch, bh_fdr, setup_logger
log = setup_logger("cross_dataset")

SERIES_MATRIX = "https://ftp.ncbi.nlm.nih.gov/geo/series/{prefix}/{acc}/matrix/{acc}_series_matrix.txt.gz"

def _prefix(acc):
    # GEO series nn numbering: GSE33015 -> GSE33nnn
    digits = acc[3:]
    head = digits[:-3] if len(digits) > 3 else digits
    return f"{acc[:3]}{head}nnn"

def fetch_series_matrix(accession):
    url = SERIES_MATRIX.format(prefix=_prefix(accession), acc=accession)
    raw = fetch(url, binary=True, cache_key=f"series_matrix_{accession}", timeout=120)
    text = gzip.decompress(raw).decode("utf-8", errors="replace")
    return text

def parse_series_matrix(text):
    sample_chars, in_table, header, rows = [], False, None, []
    for line in text.splitlines():
        if line.startswith("!Sample_") and "=" in line:
            k, v = line.split("=", 1)
            sample_chars.append((k.strip(), v.strip().strip('"')))
        if line.startswith("!series_matrix_table_begin"):
            in_table = True; continue
        if line.startswith("!series_matrix_table_end"):
            break
        if in_table:
            parts = line.strip().strip('"').split('\t')
            if header is None:
                header = [p.strip('"') for p in parts]; continue
            rows.append(parts)
    df = pd.DataFrame(rows, columns=header) if rows and header else pd.DataFrame()
    if not df.empty:
        idcol = df.columns[0]
        df[idcol] = df[idcol].str.split("|").str[0]
        for c in df.columns[1:]:
            df[c] = pd.to_numeric(df[c], errors="coerce")
        df = df.groupby(idcol).median(numeric_only=True)
    meta = pd.DataFrame(sample_chars).pivot_table(index=None, columns=0, values=1, aggfunc=lambda x: x) if sample_chars else pd.DataFrame()
    return df, sample_chars

def attempt_second_dataset(accession="GSE33015"):
    report = {"accession": accession, "status": "not_attempted"}
    try:
        text = fetch_series_matrix(accession)
        expr, _chars = parse_series_matrix(text)
        if expr.empty:
            report["status"] = "failed_parse"; return None, report
        report["status"] = "series_matrix_parsed"; report["shape"] = list(expr.shape)
        return expr, report
    except Exception as e:
        report["status"] = "failed_fetch"; report["error"] = str(e)[:300]
        log.warning("second dataset %s unavailable: %s", accession, e)
        return None, report
