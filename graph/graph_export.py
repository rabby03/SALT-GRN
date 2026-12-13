"""Export graph to CSV/JSON + PyTorch dict (node features encode DE/TF/degree; PyG-style fields
in a plain dict so no PyG dependency is required - loader in models/hetero_gnn.py consumes it)."""
import json
import numpy as np
import torch
from utils import ROOT, write_json

NODE_TYPES = ["gene", "transcription_factor", "protein", "pathway", "biological_process",
              "rice_genotype", "experimental_condition", "tissue", "salt_stress_phenotype"]

def node_feature_matrix(nodes_df):
    feats = []
    for _, r in nodes_df.iterrows():
        feats.append([
            float(r.get("mean_expression", 0) or 0),
            float(r.get("pooled_salt_log2fc", 0) or 0),
            float(-np.log10(max(float(r.get("best_adj_p", 1) or 1), 1e-300))),
            1.0 if r.get("is_tf", False) else 0.0,
            1.0 if r.get("is_de_seed", False) else 0.0,
            NODE_TYPES.index(r["node_type"]) if r["node_type"] in NODE_TYPES else 0,
        ])
    X = np.array(feats, dtype=np.float32) if feats else np.zeros((0, 6), dtype=np.float32)
    # Non-gene nodes have NaN for gene-specific columns (pandas fills missing keys with NaN;
    # NaN is truthy in Python so `or 0` does NOT replace it - verified bug causing GNN NaN loss).
    return np.nan_to_num(X, nan=0.0, posinf=0.0, neginf=0.0)

def export(G, nodes_df, edges_df, out_prefix="data/networks/heterogeneous_graph"):
    nodes_df.to_csv(ROOT / f"{out_prefix}_nodes.csv", index=False)
    edges_df.to_csv(ROOT / f"{out_prefix}_edges.csv", index=False)
    id2idx = {n: i for i, n in enumerate(nodes_df["node_id"])}
    rel_types = sorted(edges_df["relationship_type"].unique()) if len(edges_df) else []
    rel2idx = {r: i for i, r in enumerate(rel_types)}
    edge_index = torch.tensor([[id2idx.get(e["source"], 0) for e in edges_df.to_dict("records")],
                               [id2idx.get(e["destination"], 0) for e in edges_df.to_dict("records")]], dtype=torch.long) if len(edges_df) else torch.zeros((2, 0), dtype=torch.long)
    edge_type = torch.tensor([rel2idx[e] for e in edges_df["relationship_type"]], dtype=torch.long) if len(edges_df) else torch.zeros(0, dtype=torch.long)
    edge_conf = torch.tensor(edges_df["confidence"].fillna(0).astype(float).values, dtype=torch.float32) if len(edges_df) else torch.zeros(0)
    payload = {"node_ids": list(nodes_df["node_id"]), "node_types": list(nodes_df["node_type"]),
               "node_features": torch.tensor(node_feature_matrix(nodes_df)),
               "edge_index": edge_index, "edge_type": edge_type, "edge_confidence": edge_conf,
               "edge_id": list(edges_df["edge_id"]) if len(edges_df) else [],
               "relation_types": rel_types,
               "format": "plain-dict heterogeneous graph (PyG-compatible fields, no PyG dependency)"}
    torch.save(payload, ROOT / f"{out_prefix}.pt")
    return payload
