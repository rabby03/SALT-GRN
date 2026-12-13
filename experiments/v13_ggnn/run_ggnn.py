"""GGNN (gated graph neural network, GRU propagation) trial — experiments/v13_ggnn.

Same protocol as the primary comparison: gene-disjoint splits 42-47, model seed = split
seed, train-only feature standardization, PU loss (pos_weight capped at 20, as in
training/train.py), 150 epochs full-batch, hidden 128 (4 heads, 2 layers), AdamW
lr 0.002 wd 1e-4 — matched to the tuned R-GCN configuration's budget. Reported both
with and without reverse-path exclusion (primary = reverse-excluded, zipped node tuples
reversed as in experiments/v7_audit.py). No retraining of baselines/R-GCN: their saved
predictions are reused for the comparison table. This is an exploratory architecture
trial requested after review; it does not replace the manuscript's primary comparison
unless pre-declared here — results are reported whichever way they fall.
"""
import sys, json, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent))
import numpy as np, pandas as pd, torch
import torch.nn.functional as F
from utils import ROOT, phase, phase_done, Progress, write_json
from training.splits import gene_disjoint_split
from training.evaluate import ranking_metrics
from training.train import pad_paths
from graph.graph_export import NODE_TYPES
from models.ggnn import PathGNNGated

EPOCHS = 150; LR = 0.002; WD = 1e-4; HIDDEN = 128; HEADS = 4; LAYERS = 2

def main():
    t = phase("v13 GGNN trial (6 gene-disjoint splits, PU training)")
    out = ROOT/"experiments/v13_ggnn"; out.mkdir(parents=True, exist_ok=True)
    (out/"predictions").mkdir(exist_ok=True)
    payload = torch.load(ROOT/"data/networks/heterogeneous_graph.pt", weights_only=False)
    ds = torch.load(ROOT/"data/processed/candidate_path_dataset.pt", weights_only=False)
    X = np.nan_to_num(ds["X"].astype(float), nan=0.0, posinf=0.0, neginf=0.0)
    y = ds["y"].astype(int)
    paths = json.load(open(ROOT/"data/processed/candidate_paths.json"))
    src = np.array([p["source_gene"] for p in paths]); pids = [p["path_id"] for p in paths]
    seqs = [tuple(p["nodes"]) for p in paths]
    rel2idx = {r: i for i, r in enumerate(payload["relation_types"])}
    id2idx = {n: i for i, n in enumerate(payload["node_ids"])}
    node_type_idx = torch.tensor([NODE_TYPES.index(t) if t in NODE_TYPES else 0 for t in payload["node_types"]], dtype=torch.long)
    node_X = torch.tensor(np.nan_to_num(np.asarray(payload["node_features"], dtype=float), nan=0.0, posinf=0.0, neginf=0.0), dtype=torch.float32)
    ei, et = payload["edge_index"], payload["edge_type"]
    pidx, pmask, pet = pad_paths(paths, id2idx, rel2idx)
    print(f"graph: {node_X.shape[0]} nodes x {node_X.shape[1]} feats, {ei.shape[1]} edges, rels={payload['relation_types']}", flush=True)
    rows = []
    for s in range(42, 48):
        torch.manual_seed(s); np.random.seed(s)
        tr, te = gene_disjoint_split(src, y, seed=s)
        train_seqs = set(seqs[i] for i in tr)
        te_rev = np.array([i for i in te if tuple(reversed(seqs[i])) not in train_seqs])
        mu = X[tr].mean(0); sd = X[tr].std(0); sd = np.where(sd == 0, 1.0, sd)
        Xs = torch.tensor((X - mu) / sd, dtype=torch.float32)
        y_t = torch.tensor(y, dtype=torch.float32)
        model = PathGNNGated(node_X.shape[1], HIDDEN, X.shape[1], payload["relation_types"],
                           n_node_types=len(NODE_TYPES), path_hidden=HIDDEN, n_steps=4,
                           dropout=0.3, use_attention=True)
        opt = torch.optim.AdamW(model.parameters(), lr=LR, weight_decay=WD)
        tr_t = torch.tensor(tr); te_t = torch.tensor(te)
        wpos = min(float((y[tr] == 0).sum() / max((y[tr] == 1).sum(), 1)), 20.0)
        bar = Progress(EPOCHS, f"GGNN split{s} loss")
        t0 = time.time()
        for ep in range(EPOCHS):
            model.train(); opt.zero_grad()
            logit, _, _ = model(node_X, node_type_idx, ei, et, pidx[tr_t], pmask[tr_t], pet[tr_t], Xs[tr_t])
            loss = F.binary_cross_entropy_with_logits(logit, y_t[tr_t], pos_weight=torch.tensor(wpos))
            loss.backward(); torch.nn.utils.clip_grad_norm_(model.parameters(), 5.0); opt.step()
            bar.update(1, msg=f"loss={float(loss):.4f}")
        bar.close(f"split{s} final loss {float(loss):.4f} ({time.time()-t0:.0f}s)")
        model.eval()
        with torch.no_grad():
            sc_all = torch.sigmoid(model(node_X, node_type_idx, ei, et, pidx, pmask, pet, Xs)[0]).numpy()
        pd.DataFrame({"path_id": pids, "y_pu": y, "score": sc_all, "source_gene": src}).to_csv(out/f"predictions/split{s}_ggnn.csv", index=False)
        for proto, idx in [("gene_disjoint", te), ("gene_disjoint+reverse_exclusion", te_rev)]:
            m = ranking_metrics(y[idx], sc_all[idx])
            rows.append({"split_seed": s, "model": "ggnn", "protocol": proto, "n_test": len(idx),
                         "n_pos": int(y[idx].sum()), "AUROC_PU": m["AUROC_PU"], "AUPRC_PU": m["AUPRC_PU"]})
            print(f"split{s} {proto}: AUROC {m['AUROC_PU']:.4f} AUPRC {m['AUPRC_PU']:.4f}", flush=True)
    df = pd.DataFrame(rows); df.to_csv(out/"ggnn_6split_results.csv", index=False)
    summ = {}
    for proto, g in df.groupby("protocol"):
        summ[proto] = {c: [float(g[c].mean()), float(g[c].std())] for c in ["AUROC_PU", "AUPRC_PU"]}
    # baselines/R-GCN reverse-excluded six-split for comparison (from v10 artifact)
    base = pd.read_csv(ROOT/"experiments/v10_replication_null/reverse_excluded_6split.csv")
    hgt = pd.read_csv(ROOT/"experiments/v11_hgt/hgt_6split_results.csv")
    hgt = hgt[hgt.protocol.str.contains("reverse")].groupby("model")[["AUROC_PU","AUPRC_PU"]].agg(["mean","std"]).round(4)
    comp = pd.concat([base.groupby("model")[["AUROC_PU","AUPRC_PU"]].agg(["mean","std"]), hgt])
    comp = comp.round(4)
    print("GGNN means:", json.dumps(summ, indent=1), flush=True)
    print("Baselines/R-GCN reverse-excluded six-split means:\n", comp.to_string(), flush=True)
    write_json({"hgt_means": summ, "config": {"hidden": HIDDEN, "heads": HEADS, "layers": LAYERS,
                "epochs": EPOCHS, "lr": LR, "wd": WD, "seed_protocol": "model seed = split seed 42-47", "n_steps": 4},
                "note": "GGNN: weight-tied per-relation transforms, GRUCell update, 4 propagation steps; path attention ON; edge confidence unused. Exploratory trial; report whichever way it falls."},
               "experiments/v13_ggnn/summary.json")
    phase_done(t, "GGNN trial complete")
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
