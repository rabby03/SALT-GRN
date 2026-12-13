"""Heterogeneous graph construction with full edge provenance.

Canonical entity resolution: genes keyed by MSU locus (Os01g...); proteins keyed by
STRING/UniProt id; a gene that is a TF keeps ONE node (type=transcription_factor,
role includes gene) - no duplicate entities for alternate DB ids.
Directionality: TF->target and gene->pathway directed; STRING PPI undirected
(stored once, traversal may walk either way but edge record says undirected);
co-expression undirected. No fabricated direction.
"""
import pandas as pd
# NOTE: no networkx - graph is a plain dict {"nodes": {id: attrs}, "edges": [edge dicts]}
# (lightweight, picklable, and sufficient for traversal/statistics).

def build(seed_genes, de_summary, tf_families, string_inter, string_resolution,
          kegg_seed, sample_genotypes_meta, coexpr_edges=None, tf_targets=None):
    nodes = {}  # id -> attrs
    def add_node(nid, ntype, **attrs):
        if nid not in nodes:
            nodes[nid] = {"node_id": nid, "node_type": ntype, **attrs}
        return nid
    edges = []
    def add_edge(src, dst, rel, directed, confidence, evidence_source, evidence_id, category, prov=""):
        edges.append({"source": src, "destination": dst, "relationship_type": rel,
                      "directed": bool(directed), "confidence": confidence,
                      "evidence_source": evidence_source, "evidence_id": evidence_id,
                      "evidence_category": category, "provenance": prov})

    res = {}
    if string_resolution is not None:
        for _, r in string_resolution.iterrows():
            res[r["gene_id"]] = r
    tf_map = dict(zip(tf_families["gene_id"], tf_families["tf_family"])) if tf_families is not None and len(tf_families) else {}

    # Gene / TF nodes
    for g in sorted(set(seed_genes)):
        is_tf = g in tf_map
        ds = de_summary.get(g, {}) if de_summary else {}
        add_node(g, "transcription_factor" if is_tf else "gene",
                 is_tf=is_tf, tf_family=tf_map.get(g, ""),
                 mean_expression=ds.get("mean_expr", 0.0), pooled_salt_log2fc=ds.get("pooled_lfc", 0.0),
                 best_adj_p=ds.get("best_adj_p", 1.0), is_de_seed=True,
                 preferred_name=(res[g]["preferred_name"] if g in res else ""),
                 string_id=(res[g]["string_id"] if g in res else ""))
        # gene encodes protein (its STRING protein)
        if g in res and str(res[g]["string_id"]).strip():
            pid = res[g]["string_id"]
            add_node(pid, "protein", preferred_name=res[g]["preferred_name"], is_seed_protein=True)
            add_edge(g, pid, "encodes_protein", True, 1.0, "STRING_DB resolution (UniProt accession in STRING id)", pid, "identifier_mapping", "gene locus -> STRING protein id")

    # STRING PPI edges + intermediate protein nodes (partners not in seed set)
    if string_inter is not None:
        for _, r in string_inter.iterrows():
            for pid, pname in [(r["string_id_a"], r["preferred_name_a"]), (r["string_id_b"], r["preferred_name_b"])]:
                add_node(pid, "protein", preferred_name=pname, is_seed_protein=False)
            add_edge(r["string_id_a"], r["string_id_b"], "protein_interacts_with", False,
                     float(r["score"]), "STRING", f"{r['string_id_a']}-{r['string_id_b']}", r["evidence_category"],
                     f"channels: exp={r['experimental']} db={r['database']} coexpr={r['coexpression']} text={r['textmining']} neigh={r['neighborhood']} fusion={r['fusion']} coocc={r['cooccurrence']}; seed={r['seed_gene']}")
            # link protein back to seed gene when seed's string id matches
            if str(res.get(r["seed_gene"], {}).get("string_id", "")) == r["string_id_a"]:
                pass  # encodes edge already added

    # TF-target edges only if a real TF-target table was retrieved
    if tf_targets is not None and len(tf_targets):
        for _, r in tf_targets.iterrows():
            add_edge(str(r.iloc[0]), str(r.iloc[1]), "tf_regulates", True, 0.8, "PlantRegMap", str(r.iloc[0]), "tf_target_database", "")

    # Pathway nodes + membership
    if kegg_seed is not None and len(kegg_seed):
        for _, r in kegg_seed.iterrows():
            pid = r["pathway_id"]
            add_node(pid, "pathway", pathway_name=r["pathway_name"])
            add_edge(r["gene_id"], pid, "gene_in_pathway", True, 0.8, "KEGG osa (via NCBI GeneID mapping)", pid, "pathway_annotation", f"KEGG {r['pathway_id']}")

    # Co-expression edges (undirected, NOT regulatory)
    if coexpr_edges is not None:
        for _, r in coexpr_edges.iterrows():
            add_edge(r["gene_a"], r["gene_b"], "coexpressed_with", False, float(abs(r["corr"])),
                     "GSE79043 expression correlation (this pipeline)", f"{r['gene_a']}-{r['gene_b']}", "coexpression", f"r={r['corr']:.3f} n={r['n']}")

    # Context nodes: genotypes, conditions, tissue, phenotypes (labelled only)
    for _, r in sample_genotypes_meta.iterrows():
        gid = f"genotype:{r['genotype']}"
        add_node(gid, "rice_genotype", origin=r.get("origin", ""), is_bangladeshi=bool(r.get("is_bangladeshi_variety", False)))
        cls = str(r.get("salt_tolerance_classification", "unknown"))
        if cls in ("tolerant_extreme", "sensitive_reference"):
            phen = "salt_tolerant_extreme" if cls == "tolerant_extreme" else "salt_sensitive_reference"
            add_node(phen, "salt_stress_phenotype", classification=cls)
            add_edge(gid, phen, "genotype_exhibits_phenotype", True, 1.0, "Hossain et al. 2016 (PMID 27200040) design", phen, "curated_phenotype", str(r.get("tolerance_provenance", "")))
    add_node("condition:0mM_NaCl", "experimental_condition", salt_mM=0)
    add_node("condition:120mM_NaCl_48h", "experimental_condition", salt_mM=120, duration_h=48)
    add_node("tissue:whole_seedling", "tissue", tissue="whole seedling (16 d)")

    # DE association edges: seed gene associated with salt response (dataset-level, undirected-ish directed gene->condition is wrong; use gene->phenotype-context)
    # Represent as gene --associated_with_salt_response--> condition:120mM (directed: association direction gene->condition is annotation, category explicit)
    for g in sorted(set(seed_genes)):
        ds = (de_summary or {}).get(g, {})
        if ds.get("best_adj_p", 1.0) < 0.05:
            add_edge(g, "condition:120mM_NaCl_48h", "gene_associated_with_salt_response", True,
                     float(1 - ds["best_adj_p"]), "GSE79043 DE (this pipeline)", "GSE79043", "differential_expression",
                     f"pooled_log2fc={ds.get('pooled_lfc',0):.3f}")

    for i, e in enumerate(edges):
        e["edge_id"] = f"E{i:06d}"
        if e["source"] not in nodes: nodes[e["source"]] = {"node_id": e["source"], "node_type": "protein", "is_seed_protein": False}
        if e["destination"] not in nodes: nodes[e["destination"]] = {"node_id": e["destination"], "node_type": "pathway"}
    nodes_df = pd.DataFrame(list(nodes.values()))
    edges_df = pd.DataFrame(edges)
    G = {"nodes": nodes, "edges": edges}
    return G, nodes_df, edges_df

def _count_components(nodes, edges):
    adj = {n: set() for n in nodes}
    for e in edges:
        if e["source"] in adj and e["destination"] in adj:
            adj[e["source"]].add(e["destination"]); adj[e["destination"]].add(e["source"])
    seen, comps = set(), 0
    for n in adj:
        if n in seen: continue
        comps += 1; stack = [n]
        while stack:
            u = stack.pop()
            if u in seen: continue
            seen.add(u); stack.extend(adj[u] - seen)
    return comps

def graph_statistics(G, nodes_df, edges_df):
    stats = {
        "n_nodes": len(G["nodes"]), "n_edges": len(G["edges"]),
        "nodes_by_type": nodes_df["node_type"].value_counts().to_dict() if len(nodes_df) else {},
        "edges_by_type": edges_df["relationship_type"].value_counts().to_dict() if len(edges_df) else {},
        "edges_by_category": edges_df["evidence_category"].value_counts().to_dict() if len(edges_df) else {},
        "n_directed_edges": int(edges_df["directed"].sum()) if len(edges_df) else 0,
        "weakly_connected_components": _count_components(G["nodes"], G["edges"]),
    }
    return stats
