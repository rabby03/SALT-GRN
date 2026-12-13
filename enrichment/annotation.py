"""Orchestrates annotation sources with per-source error reporting (never silent)."""
from enrichment import string as string_mod
from enrichment import plant_tf, pathway as pathway_mod

def run_all(seed_genes, thresholds):
    report = {"sources": [], "retrieved_at": None}
    from utils import now_iso
    report["retrieved_at"] = now_iso()
    errors = []
    # STRING
    try:
        inter, res_df, errs = string_mod.get_string_network(
            seed_genes, score_threshold=thresholds["string"]["primary_score"],
            max_partners=thresholds["string"]["max_partners_per_seed"])
        errors.extend(errs)
        report["sources"].append({"source": "STRING", "status": "ok", "n_interactions": len(inter), "n_resolved": int((res_df.string_id != "").sum())})
    except Exception as e:
        inter = res_df = None
        report["sources"].append({"source": "STRING", "status": "failed", "error": str(e)[:300]})
    # TF annotation
    tf_df, tf_targets, tf_report = plant_tf.get_tf_annotation()
    report["sources"].extend(tf_report)
    # KEGG
    kegg = pathway_mod.kegg_pathways()
    report["sources"].append({"source": "KEGG osa", "status": "ok", "n_gene_pathway_links": len(kegg)})
    # KEGG bridge: seed MSU locus -> OSNPB alias -> NCBI GeneID -> KEGG osa.
    # (Verified: NCBI [Gene Name]/plain searches and UniProt trEMBL GeneID xrefs
    # both yielded ~0 mappings for seed genes; OSNPB aliases mapped 7/8 sampled.)
    gene2gid = pathway_mod.map_symbols_to_geneids(seed_genes)
    inv = {v: k for k, v in gene2gid.items()}
    kegg_seed = kegg[kegg.ncbi_gene_id.isin(inv.keys())].copy()
    if not kegg_seed.empty:
        kegg_seed["gene_id"] = kegg_seed["ncbi_gene_id"].map(inv)
    report["sources"].append({"source": "NCBI OSNPB-alias GeneID bridge (for KEGG)", "status": "ok",
                              "n_mapped_seed_genes": len(gene2gid),
                              "n_seed_kegg_links": int(len(kegg_seed))})
    # gene->UniProt accession (for TF bridge below)
    gene2acc = {}
    if res_df is not None:
        for _, r in res_df.iterrows():
            sid = str(r.get("string_id", "") or "")
            if sid and sid != "nan": gene2acc[r["gene_id"]] = sid.split(".")[-1]
    # TF bridge: PlantTFDB LOC ids -> UniProt accessions -> seed genes
    try:
        acc2fam = plant_tf.tf_uniprot_bridge(tf_df)
        bridge_rows = [{"gene_id": g, "tfdb_gene_id": "", "tf_family": acc2fam[gene2acc[g]]}
                       for g in seed_genes if g in gene2acc and gene2acc[g] in acc2fam]
        if bridge_rows:
            import pandas as _pd
            bridge_df = _pd.DataFrame(bridge_rows)
            tf_df = _pd.concat([tf_df, bridge_df], ignore_index=True)
            tf_df = tf_df.drop_duplicates(subset=["gene_id"], keep="first")
        report["sources"].append({"source": "PlantTFDB UniProt bridge", "status": "ok",
                                  "n_seed_tf_via_bridge": len(bridge_rows),
                                  "n_tf_uniprot_accessions": len(acc2fam)})
    except Exception as e:
        report["sources"].append({"source": "PlantTFDB UniProt bridge", "status": "failed", "error": str(e)[:300]})
    return {"string_interactions": inter, "string_resolution": res_df,
            "tf_annotation": tf_df, "tf_targets": tf_targets,
            "kegg_links_all": kegg, "kegg_seed": kegg_seed,
            "report": report, "errors": errors}
