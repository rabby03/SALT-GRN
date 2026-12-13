"""Heterogeneous Graph Transformer (HGT, Hu et al. 2020) node encoder, pure PyTorch.

Same interface as HeteroRGCN (models/hetero_gnn.py) so the existing PathEncoder and
training loop can be reused unchanged:
  forward(x, node_type_idx, edge_index, edge_type, edge_weight=None) -> node embeddings

Faithful core of HGT:
  - node-type-specific input projections to a common hidden dimension;
  - per-relation (meta-relation) query/key/value projections, multi-head attention
    over incoming neighbours per destination node: per-relation softmax by default,
    or joint softmax across all relations when joint_softmax=True (true HGT);
  - learnable per-relation prior scalar (mu_rel) scaling attention logits;
  - edge-type embeddings added to messages;
  - residual connections + LayerNorm between layers.
Undirected relations (protein_interacts_with, coexpressed_with) get reverse edges,
mirroring HeteroRGCN. Edge confidence weighting is not used (HGT has no such term;
the ablatable use_edge_confidence flag of the R-GCN is not applicable here).
"""
import torch
import torch.nn as nn
import torch.nn.functional as F
from models.hetero_gnn import UNDIRECTED_RELS


class HGTLayer(nn.Module):
    def __init__(self, hidden_dim, n_relations, n_heads=4, dropout=0.3, joint_softmax=False):
        super().__init__()
        assert hidden_dim % n_heads == 0
        self.hidden_dim = hidden_dim
        self.n_heads = n_heads
        self.head_dim = hidden_dim // n_heads
        self.joint_softmax = joint_softmax
        self.q = nn.ModuleList([nn.Linear(hidden_dim, hidden_dim) for _ in range(n_relations)])
        self.k = nn.ModuleList([nn.Linear(hidden_dim, hidden_dim) for _ in range(n_relations)])
        self.v = nn.ModuleList([nn.Linear(hidden_dim, hidden_dim) for _ in range(n_relations)])
        self.out = nn.ModuleList([nn.Linear(hidden_dim, hidden_dim) for _ in range(n_relations)])
        self.edge_emb = nn.Embedding(n_relations, hidden_dim)
        self.mu_rel = nn.Parameter(torch.ones(n_relations))
        self.norm = nn.LayerNorm(hidden_dim)
        self.dropout_p = dropout

    def forward(self, h, src, dst, etype):
        agg = torch.zeros_like(h)
        if src.shape[0]:
            # per-relation Q/K/V and attention logits
            parts = []  # (ri, s_idx, d_idx, v, scores)
            for ri in range(len(self.q)):
                m = etype == ri
                if not bool(m.any()):
                    continue
                s_idx, d_idx = src[m], dst[m]
                q = self.q[ri](h[d_idx]).view(-1, self.n_heads, self.head_dim)
                k = self.k[ri](h[s_idx]).view(-1, self.n_heads, self.head_dim)
                v = self.v[ri](h[s_idx]).view(-1, self.n_heads, self.head_dim)
                scores = (q * k).sum(dim=-1) / (self.head_dim ** 0.5) * self.mu_rel[ri]
                parts.append((ri, s_idx, d_idx, v, scores.clamp(-20.0, 20.0)))
            if self.joint_softmax and parts:
                # true HGT: one softmax over ALL incoming edges per destination/head
                all_scores = torch.cat([p[4] for p in parts], dim=0)
                all_dst = torch.cat([p[2] for p in parts], dim=0)
                denom = torch.zeros(h.shape[0], self.n_heads, device=h.device)
                denom.index_add_(0, all_dst, torch.exp(all_scores))
                all_w = torch.exp(all_scores) / denom[all_dst].clamp(min=1e-12)
                weights, off = [], 0
                for ri, s_idx, d_idx, v, sc in parts:
                    weights.append(all_w[off:off + len(d_idx)]); off += len(d_idx)
            else:
                weights = []
                for ri, s_idx, d_idx, v, sc in parts:
                    w = torch.exp(sc)
                    denom = torch.zeros(h.shape[0], self.n_heads, device=h.device)
                    denom.index_add_(0, d_idx, w)
                    weights.append(w / denom[d_idx].clamp(min=1e-12))
            for (ri, s_idx, d_idx, v, sc), w in zip(parts, weights):
                # per-destination weighted sum per head, then concat heads
                weighted = torch.zeros(h.shape[0], self.n_heads, self.head_dim, device=h.device)
                weighted.index_add_(0, d_idx, w.unsqueeze(-1) * v)
                # per-relation output projection, applied only where this relation contributed
                contrib = self.out[ri](weighted.view(-1, self.hidden_dim))
                mask = torch.zeros(h.shape[0], 1, device=h.device)
                mask.index_add_(0, d_idx, torch.ones(len(d_idx), 1, device=h.device))
                contrib = contrib * (mask > 0).float() + self.edge_emb.weight[ri] * (mask > 0).float()
                agg = agg + contrib
        h = self.norm(h + F.dropout(agg, p=self.dropout_p, training=self.training))
        return h


class HGTEncoder(nn.Module):
    def __init__(self, in_dim, hidden_dim, n_node_types, relation_names, n_layers=2, n_heads=4, dropout=0.3, joint_softmax=False):
        super().__init__()
        self.relations = relation_names
        self.type_proj = nn.ModuleList([nn.Linear(in_dim, hidden_dim) for _ in range(n_node_types)])
        self.type_emb = nn.Embedding(n_node_types, hidden_dim)
        self.layers = nn.ModuleList([HGTLayer(hidden_dim, len(relation_names), n_heads=n_heads, dropout=dropout,
                                              joint_softmax=joint_softmax)
                                     for _ in range(n_layers)])
        self.n_layers = n_layers
        self.dropout_p = dropout

    def _add_reverses(self, edge_index, edge_type):
        if edge_index.shape[1] == 0:
            return edge_index, edge_type
        src, dst = edge_index[0], edge_index[1]
        rev = [i for i, r in enumerate(self.relations) if r in UNDIRECTED_RELS]
        if not rev:
            return edge_index, edge_type
        rev_mask = torch.isin(edge_type, torch.tensor(rev, device=edge_type.device))
        src_all = torch.cat([src, dst[rev_mask]])
        dst_all = torch.cat([dst, src[rev_mask]])
        et_all = torch.cat([edge_type, edge_type[rev_mask]])
        return torch.stack([src_all, dst_all]), et_all

    def forward(self, x, node_type_idx, edge_index, edge_type, edge_weight=None):
        # edge_weight accepted for interface compatibility; HGT does not use it.
        h = torch.zeros(x.shape[0], self.layers[0].hidden_dim, device=x.device)
        for t in range(len(self.type_proj)):
            m = node_type_idx == t
            if bool(m.any()):
                h[m] = self.type_proj[t](x[m])
        h = F.relu(h + self.type_emb(node_type_idx))
        ei, et = self._add_reverses(edge_index, edge_type)
        src, dst = (ei[0], ei[1]) if ei.shape[1] else (ei.new_empty(0), ei.new_empty(0))
        for li, layer in enumerate(self.layers):
            h = layer(h, src, dst, et)
            if li < self.n_layers - 1:
                h = F.gelu(h)
        return h


class PathGNNHGT(torch.nn.Module):
    """HGT node encoder + existing attention PathEncoder (identical head to PathGNN)."""
    def __init__(self, in_dim, hidden_dim, n_features, relation_names, n_node_types,
                 path_hidden=64, n_heads=4, n_layers=2, dropout=0.3, use_attention=True, joint_softmax=False):
        super().__init__()
        from models.path_encoder import PathEncoder
        self.gnn = HGTEncoder(in_dim, hidden_dim, n_node_types, relation_names,
                              n_layers=n_layers, n_heads=n_heads, dropout=dropout,
                              joint_softmax=joint_softmax)
        self.joint_softmax = joint_softmax
        self.path_enc = PathEncoder(path_hidden, n_features, len(relation_names),
                                    dropout=dropout, use_attention=use_attention)
        self.use_edge_confidence = False

    def forward(self, x, node_type_idx, edge_index, edge_type, path_node_idx, path_mask,
                path_edge_types, path_features, edge_weight=None):
        h = self.gnn(x, node_type_idx, edge_index, edge_type)
        logit, w = self.path_enc(h, path_node_idx, path_mask, path_edge_types, path_features)
        return logit, w, h
