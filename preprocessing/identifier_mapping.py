"""Identifier mapping. GSE79043 probes carry MSU-style locus ids (Os01g0532600).
Canonical id in this project = locus id unchanged; STRING/UniProt lookups try
the locus, then LOC_<locus>. Unmapped genes are retained and flagged, never dropped.
"""
import pandas as pd

def build_mapping(probe_mapping_df, gene_expression_index, string_membership=None):
    genes = pd.Series(sorted(set(gene_expression_index)), name="gene_id")
    m = pd.DataFrame({"gene_id": genes})
    m["canonical_id"] = m["gene_id"]
    m["msu_locus"] = m["gene_id"]
    m["rap_db_id"] = ""  # not resolved by an MSU<->RAP mapping file in this run; explicitly empty, not fabricated
    m["loc_prefix_id"] = "LOC_" + m["gene_id"]
    m["chromosome"] = m["gene_id"].str.extract(r"^Os(\d+)g")[0]
    if string_membership is not None:
        m = m.merge(string_membership, on="gene_id", how="left")
        m["mapped_in_string"] = m["string_id"].notna() & (m["string_id"] != "")
    else:
        m["mapped_in_string"] = False
    # probe provenance
    probes = probe_mapping_df.groupby("locus_id_msU")["probe_id"].agg(lambda x: ";".join(sorted(set(x)))).rename("probe_ids")
    m = m.merge(probes, left_on="gene_id", right_index=True, how="left")
    return m
