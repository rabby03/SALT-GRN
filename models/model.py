"""Full model: HeteroRGCN node encoder + path encoder. Output is a
plausibility/ranking score trained PU-style (positive vs unlabeled) -
explicitly NOT a causal probability."""
import torch
import torch.nn as nn
from models.hetero_gnn import HeteroRGCN
from models.path_encoder import PathEncoder
from graph.graph_export import NODE_TYPES

class PathGNN(nn.Module):
    def __init__(self, in_dim, hidden_dim, n_features, relation_names, path_hidden=64, dropout=0.3,
                 use_attention=True, use_edge_confidence=False):
        super().__init__()
        self.gnn = HeteroRGCN(in_dim, hidden_dim, len(NODE_TYPES), len(relation_names), relation_names, dropout=dropout)
        self.path_enc = PathEncoder(path_hidden, n_features, len(relation_names), dropout=dropout, use_attention=use_attention)
        self.hidden_dim = hidden_dim
        self.path_hidden = path_hidden
        self.use_edge_confidence = use_edge_confidence

    def forward(self, x, node_type_idx, edge_index, edge_type, path_node_idx, path_mask, path_edge_types, path_features, edge_weight=None):
        h = self.gnn(x, node_type_idx, edge_index, edge_type, edge_weight=edge_weight if self.use_edge_confidence else None)
        # project to path_hidden if different
        logit, w = self.path_enc(h, path_node_idx, path_mask, path_edge_types, path_features)
        return logit, w, h
