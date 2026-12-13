"""Path structural validation: no repeated nodes, length bounds, endpoints exist."""
def validate_paths(paths, valid_node_ids=None):
    issues = []
    for p in paths:
        if len(p["nodes"]) != len(set(p["nodes"])):
            issues.append({"path_id": p["path_id"], "issue": "repeated_node"})
        if not (2 <= p["length"] <= 5):
            issues.append({"path_id": p["path_id"], "issue": "length_out_of_range"})
        if valid_node_ids is not None and any(n not in valid_node_ids for n in p["nodes"]):
            issues.append({"path_id": p["path_id"], "issue": "node_not_in_graph"})
    return {"n_paths": len(paths), "issues": issues, "valid": len(issues) == 0}
