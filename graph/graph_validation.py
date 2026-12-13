"""Graph validation: provenance completeness, undirected-rel violations, dangling edges."""
def validate_graph(nodes_df, edges_df):
    issues = []
    node_ids = set(nodes_df["node_id"]) if len(nodes_df) else set()
    if len(edges_df):
        missing = edges_df[~edges_df["source"].isin(node_ids) | ~edges_df["destination"].isin(node_ids)]
        if len(missing): issues.append({"type": "dangling_edge", "n": len(missing)})
        bad = edges_df[edges_df["evidence_source"].isna() | (edges_df["evidence_source"] == "")]
        if len(bad): issues.append({"type": "missing_provenance", "n": len(bad)})
        # directed regulatory claims must not originate from coexpression
        bad2 = edges_df[(edges_df["relationship_type"] == "coexpressed_with") & (edges_df["directed"] == True)]
        if len(bad2): issues.append({"type": "coexpression_directed_violation", "n": len(bad2)})
    return {"issues": issues, "valid": len(issues) == 0,
            "n_nodes": len(nodes_df), "n_edges": len(edges_df)}
