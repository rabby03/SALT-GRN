"""Path encoder: attention pooling over ordered node embeddings + edge-type
embeddings + numeric path features -> plausibility logit.
Attention weights are inspection aids ONLY (not causal evidence)."""
import torch
import torch.nn as nn
import torch.nn.functional as F

class PathEncoder(nn.Module):
    def __init__(self, hidden_dim, n_features, n_edge_types, dropout=0.3, use_attention=True):
        super().__init__()
        self.use_attention = use_attention
        self.edge_emb = nn.Embedding(max(n_edge_types, 1), hidden_dim)
        self.attn = nn.Linear(hidden_dim, 1)
        self.feat_mlp = nn.Sequential(nn.Linear(n_features, hidden_dim), nn.ReLU(), nn.Dropout(dropout))
        self.head = nn.Sequential(nn.Linear(hidden_dim * 2, hidden_dim), nn.ReLU(), nn.Dropout(dropout), nn.Linear(hidden_dim, 1))

    def forward(self, node_emb, path_node_idx, path_mask, path_edge_types, path_features):
        # path_node_idx: (B, L) padded; gather node embeddings along dim1
        emb = node_emb[path_node_idx]  # B,L,H
        if path_edge_types.shape[1] > 0:
            eemb = self.edge_emb(path_edge_types.clamp(min=0))  # B, L-1, H
            emb = emb[:, :-1] + eemb if eemb.shape[1] == emb.shape[1] - 1 else emb
        scores = self.attn(emb).squeeze(-1)
        scores = scores.masked_fill(~path_mask[:, :emb.shape[1]], -1e9)
        if self.use_attention:
            w = torch.softmax(scores, dim=1)
            pooled = (emb * w.unsqueeze(-1)).sum(dim=1)
        else:  # ablation: uniform mean pooling (attention weights are not explanations)
            w = path_mask[:, :emb.shape[1]].float()
            w = w / w.sum(dim=1, keepdim=True).clamp(min=1)
            pooled = (emb * w.unsqueeze(-1)).sum(dim=1)
        feat = self.feat_mlp(path_features)
        logit = self.head(torch.cat([pooled, feat], dim=1)).squeeze(-1)
        return logit, w
