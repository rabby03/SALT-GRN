"""Gated Graph Neural Network encoder (GGNN, Li et al. 2016), pure PyTorch.

Same interface as HeteroRGCN/HGTEncoder so the existing PathEncoder head is reused:
  forward(x, node_type_idx, edge_index, edge_type, edge_weight=None) -> node embeddings

GGNN hallmarks vs R-GCN/HGT:
  - propagation runs for T steps with WEIGHT TYING across steps (one parameter set
    reused every step, like an RNN unrolled in depth);
  - node state update is a GRU cell: the aggregated message is the GRU input and the
    previous node state is the GRU hidden state, so gates (update/reset) control how
    much neighbour information overwrites each node's own state;
  - per-relation message transforms A_rel (shared across steps), mean aggregation
    per destination (undirected relations get reverse edges, as in HeteroRGCN);
  - initial state h0 from node features + type embedding (with a learned linear
    readout applied at every step in the original; here h0 uses the same proj+type
    embedding as HeteroRGCN for comparability, final state is the embedding).
Edge confidence weighting is not used.
"""
import torch
import torch.nn as nn
import torch.nn.functional as F
from models.hetero_gnn import UNDIRECTED_RELS


class GGNNEncoder(nn.Module):
    def __init__(self, in_dim, hidden_dim, n_node_types, relation_names, n_steps=4, dropout=0.3):
        super().__init__()
        self.relations = relation_names
        self.n_steps = n_steps
        self.node_proj = nn.Linear(in_dim, hidden_dim)
        self.type_emb = nn.Embedding(n_node_types, hidden_dim)
        # weight-tied per-relation message transforms (shared across all steps)
        self.rel_linears = nn.ModuleList([nn.Linear(hidden_dim, hidden_dim) for _ in relation_names])
        self.gru = nn.GRUCell(hidden_dim, hidden_dim)
        self.norm = nn.LayerNorm(hidden_dim)
        self.dropout_p = dropout

    def _add_reverses(self, edge_index, edge_type):
        if edge_index.shape[1] == 0:
            return edge_index, edge_type
        src, dst = edge_index[0], edge_index[1]
        rev = [i for i, r in enumerate(self.relations) if r in UNDIRECTED_RELS]
        if not rev:
            return edge_index, edge_type
        rev_mask = torch.isin(edge_type, torch.tensor(rev, device=edge_type.device))
        return torch.stack([torch.cat([src, dst[rev_mask]]), torch.cat([dst, src[rev_mask]])]), \
            torch.cat([edge_type, edge_type[rev_mask]])

    def forward(self, x, node_type_idx, edge_index, edge_type, edge_weight=None):
        # edge_weight accepted for interface compatibility; GGNN here does not use it.
        h = F.relu(self.node_proj(x) + self.type_emb(node_type_idx))
        ei, et = self._add_reverses(edge_index, edge_type)
        if ei.shape[1]:
            src, dst = ei[0], ei[1]
            for _step in range(self.n_steps):
                agg = torch.zeros_like(h)
                deg = torch.zeros(h.shape[0], device=h.device)
                for ri, lin in enumerate(self.rel_linears):
                    m = et == ri
                    if bool(m.any()):
                        agg.index_add_(0, dst[m], lin(h[src[m]]))
                        deg.index_add_(0, dst[m], torch.ones(int(m.sum()), device=h.device))
                msg = agg / deg.clamp(min=1).unsqueeze(1)
                h = self.gru(msg, h)
                h = F.dropout(h, p=self.dropout_p, training=self.training)
        return self.norm(h)


class PathGNNGated(torch.nn.Module):
    """GGNN node encoder + existing attention PathEncoder (identical head to PathGNN/HGT)."""
    def __init__(self, in_dim, hidden_dim, n_features, relation_names, n_node_types,
                 path_hidden=64, n_steps=4, dropout=0.3, use_attention=True):
        super().__init__()
        from models.path_encoder import PathEncoder
        self.gnn = GGNNEncoder(in_dim, hidden_dim, n_node_types, relation_names,
                               n_steps=n_steps, dropout=dropout)
        self.path_enc = PathEncoder(path_hidden, n_features, len(relation_names),
                                    dropout=dropout, use_attention=use_attention)
        self.use_edge_confidence = False

    def forward(self, x, node_type_idx, edge_index, edge_type, path_node_idx, path_mask,
                path_edge_types, path_features, edge_weight=None):
        h = self.gnn(x, node_type_idx, edge_index, edge_type)
        logit, w = self.path_enc(h, path_node_idx, path_mask, path_edge_types, path_features)
        return logit, w, h
