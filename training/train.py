"""Train GNN path model (PU) + baselines, gene-disjoint split, multiple seeds for GNN."""
import numpy as np
import pandas as pd
import torch
import torch.nn.functional as F
from utils import setup_logger, Progress
from models.baselines import make_baselines
from training.evaluate import ranking_metrics, classify_metrics
log = setup_logger("train")

def pad_paths(paths, id2idx, rel2idx, max_len=6):
    B = len(paths)
    node_idx = np.zeros((B, max_len), dtype=np.int64)
    mask = np.zeros((B, max_len), dtype=bool)
    edge_types = np.zeros((B, max_len - 1), dtype=np.int64)
    for i, p in enumerate(paths):
        nodes = p["nodes"][:max_len]
        for j, nd in enumerate(nodes):
            node_idx[i, j] = id2idx.get(nd, 0); mask[i, j] = True
        for j, r in enumerate(p["relationship_types"][:max_len - 1]):
            edge_types[i, j] = rel2idx.get(r, 0)
    return (torch.tensor(node_idx), torch.tensor(mask), torch.tensor(edge_types))

def train_gnn(payload, paths, X_feat, y, tr_idx, te_idx, cfg, seed=42, exclude_rels=()):
    from models.model import PathGNN
    torch.manual_seed(seed); np.random.seed(seed)
    mcfg = cfg["model"]
    rel2idx = {r: i for i, r in enumerate(payload["relation_types"])}
    id2idx = {n: i for i, n in enumerate(payload["node_ids"])}
    from graph.graph_export import NODE_TYPES
    node_type_idx = torch.tensor([NODE_TYPES.index(t) if t in NODE_TYPES else 0 for t in payload["node_types"]], dtype=torch.long)
    ei, et = payload["edge_index"], payload["edge_type"]
    ew = payload.get("edge_confidence")
    if exclude_rels and ei.shape[1]:
        keep = torch.tensor([payload["relation_types"][t] not in exclude_rels for t in et.tolist()])
        ei, et = ei[:, keep], et[keep]
        if ew is not None: ew = ew[keep]
    pidx, pmask, pet = pad_paths(paths, id2idx, rel2idx)
    X = torch.tensor(np.nan_to_num(np.asarray(X_feat, dtype=float), nan=0.0, posinf=0.0, neginf=0.0), dtype=torch.float32)
    # standardize features using train stats
    mu, sd = X[tr_idx].mean(0), X[tr_idx].std(0)
    sd = torch.where(sd == 0, torch.ones_like(sd), sd)
    Xs = (X - mu) / sd
    y_t = torch.tensor(y, dtype=torch.float32)
    homogeneous = bool(mcfg.get("homogeneous", False))
    if homogeneous:  # single-relation GCN baseline (named as undirected rel so reverses are added)
        et = torch.zeros_like(et)
        pet = torch.zeros_like(pet)
        rel_names = ["protein_interacts_with"]
    else:
        rel_names = payload["relation_types"]
    model = PathGNN(payload["node_features"].shape[1], mcfg["hidden_dim"], X.shape[1],
                    rel_names, path_hidden=mcfg["path_hidden_dim"],
                    use_attention=bool(mcfg.get("use_attention", True)),
                    use_edge_confidence=bool(mcfg.get("use_edge_confidence", False)))
    opt = torch.optim.AdamW(model.parameters(), lr=mcfg["lr"], weight_decay=mcfg["weight_decay"])
    hist = []
    tr_t = torch.tensor(tr_idx); te_t = torch.tensor(te_idx)
    def forward_batch(idx):
        return model(payload["node_features"], node_type_idx, ei, et,
                     pidx[idx], pmask[idx], pet[idx], Xs[idx], edge_weight=ew)
    bar = Progress(mcfg["epochs"], f"GNN training seed={seed} loss")
    for epoch in range(mcfg["epochs"]):
        model.train(); opt.zero_grad()
        # full-batch graph forward (graph is modest), path batch = train paths
        logit, _, _ = forward_batch(tr_t)
        wpos = float((y_t[tr_t] == 0).sum() / max((y_t[tr_t] == 1).sum(), 1))
        loss = F.binary_cross_entropy_with_logits(logit, y_t[tr_t], pos_weight=torch.tensor(min(wpos, 20.0)))
        loss.backward()
        torch.nn.utils.clip_grad_norm_(model.parameters(), 5.0)
        opt.step()
        hist.append(float(loss.item()))
        bar.update(1, msg=f"loss={hist[-1]:.4f}")
        if epoch % 10 == 0: log.info("seed %d epoch %d loss %.4f", seed, epoch, hist[-1])
    bar.close(f"final loss {hist[-1]:.4f}")
    model.eval()
    with torch.no_grad():
        logit_tr, _, _ = forward_batch(tr_t)
        logit_te, attn, _ = forward_batch(te_t)
        logit_all, _, _ = model(payload["node_features"], node_type_idx, ei, et, pidx, pmask, pet, Xs, edge_weight=ew)
    scores_all = torch.sigmoid(logit_all).numpy()
    metrics_te = ranking_metrics(y[te_idx], torch.sigmoid(logit_te).numpy())
    metrics_te.update(classify_metrics(y[te_idx], (torch.sigmoid(logit_te).numpy() > 0.5).astype(int)))
    _, attn_all, _ = model(payload["node_features"], node_type_idx, ei, et, pidx, pmask, pet, Xs, edge_weight=ew)
    return {"model": model, "scores": scores_all, "test_metrics": metrics_te,
            "history": hist, "attention": attn_all.detach().numpy(), "feat_mu_sd": (mu, sd)}

def train_baselines(X, y, tr_idx, te_idx, seed=42):
    results, scores_store = {}, {}
    for name, mdl in make_baselines(seed).items():
        mdl.fit(X[tr_idx], y[tr_idx])
        if hasattr(mdl, "predict_proba"):
            s_all = mdl.predict_proba(X)[:, 1]
        else:
            s_all = mdl.decision_function(X)
        m = ranking_metrics(y[te_idx], s_all[te_idx])
        try: m.update(classify_metrics(y[te_idx], mdl.predict(X[te_idx])))
        except Exception: pass
        results[name] = m; scores_store[name] = s_all
        log.info("baseline %s AUROC_PU=%.3f AUPRC_PU=%.3f", name, m.get("AUROC_PU", float("nan")), m.get("AUPRC_PU", float("nan")))
    return results, scores_store
