"""Heterogeneous relational GCN in pure PyTorch (no PyG dependency).

Node encoder (features + type embedding) -> per-relation message passing
(R-GCN style, mean aggregation, both directions for undirected relations)
-> node embeddings. Consumes the plain-dict payload exported by graph_export.
"""
import torch
import torch.nn as nn
import torch.nn.functional as F

UNDIRECTED_RELS = {"protein_interacts_with", "coexpressed_with"}

class HeteroRGCN(nn.Module):
    def __init__(self, in_dim, hidden_dim, n_node_types, n_relations, relation_names, n_layers=2, dropout=0.3):
        super().__init__()
        self.node_proj = nn.Linear(in_dim, hidden_dim)
        self.type_emb = nn.Embedding(n_node_types, hidden_dim)
        self.relations = relation_names
        self.layers = nn.ModuleList()
        for _ in range(n_layers):
            self.layers.append(nn.ModuleList([nn.Linear(hidden_dim, hidden_dim) for _ in relation_names]))
        self.self_loops = nn.ModuleList([nn.Linear(hidden_dim, hidden_dim) for _ in range(n_layers)])
        self.dropout = dropout

    def forward(self, x, node_type_idx, edge_index, edge_type, rel_reverse_mask=None, edge_weight=None):
        h = F.relu(self.node_proj(x) + self.type_emb(node_type_idx))
        if edge_index.shape[1] > 0:
            src, dst = edge_index[0], edge_index[1]
            # add reverse edges for undirected relations
            rev = []
            for i, r in enumerate(self.relations):
                if r in UNDIRECTED_RELS:
                    rev.append(i)
            rev_mask = torch.isin(edge_type, torch.tensor(rev, device=edge_type.device)) if rev else torch.zeros_like(edge_type, dtype=torch.bool)
            src_all = torch.cat([src, dst[rev_mask]])
            dst_all = torch.cat([dst, src[rev_mask]])
            et_all = torch.cat([edge_type, edge_type[rev_mask]])
        else:
            src_all = dst_all = et_all = edge_index.new_empty(0)
        for li, rel_linears in enumerate(self.layers):
            agg = torch.zeros_like(h)
            deg = torch.zeros(h.shape[0], device=h.device)
            if src_all.shape[0]:
                w_all = edge_weight
                if w_all is not None and rev:
                    w_all = torch.cat([edge_weight, edge_weight[rev_mask]])
                for ri, lin in enumerate(rel_linears):
                    m = (et_all == ri)
                    if m.any():
                        msg = lin(h[src_all[m]])
                        if w_all is not None:  # evidence-confidence-aware weighting (ablatable)
                            msg = msg * w_all[m].unsqueeze(1)
                        agg.index_add_(0, dst_all[m], msg)
                        deg.index_add_(0, dst_all[m], torch.ones(m.sum(), device=h.device))
            deg = deg.clamp(min=1).unsqueeze(1)
            h = F.relu(agg / deg + self.self_loops[li](h))
            h = F.dropout(h, p=self.dropout, training=self.training)
        return h
