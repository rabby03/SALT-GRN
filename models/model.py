"""Full model: HeteroRGCN node encoder + path encoder. Output is a
plausibility/ranking score trained PU-style (positive vs unlabeled) -
explicitly NOT a causal probability."""
import torch
import torch.nn as nn
from models.hetero_gnn import HeteroRGCN
from models.path_encoder import PathEncoder
from graph.graph_export import NODE_TYPES

class PathGNN(nn.Module):
    def __init__(self, in_dim, hidden_dim, n_features, relation_names, path_hidden=64, dropout=0.3):
        super().__init__()
        self.gnn = HeteroRGCN(in_dim, hidden_dim, len(NODE_TYPES), len(relation_names), relation_names, dropout=dropout)
        self.path_enc = PathEncoder(path_hidden, n_features, len(relation_names), dropout=dropout)
        self.hidden_dim = hidden_dim
        self.path_hidden = path_hidden

    def forward(self, x, node_type_idx, edge_index, edge_type, path_node_idx, path_mask, path_edge_types, path_features):
        h = self.gnn(x, node_type_idx, edge_index, edge_type)
        # project to path_hidden if different
        logit, w = self.path_enc(h, path_node_idx, path_mask, path_edge_types, path_features)
        return logit, w, h
