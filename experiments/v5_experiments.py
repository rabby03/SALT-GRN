"""SALT-GRN v5: feature-entanglement ladder, inductive evaluation, nested selection.
Preserves originals; outputs only to experiments/v5/. PU labels unchanged.
"""
import sys, json, copy
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import numpy as np, pandas as pd, torch
import torch.nn.functional as F
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score, average_precision_score
from utils import ROOT, load_yaml, phase, phase_done, Progress, write_json, now_iso
from training.splits import gene_disjoint_split
from training.evaluate import ranking_metrics
from models.baselines import make_baselines
from paths.path_features import ALL_FEATURES

OUT = ROOT/"experiments/v5"; RES = OUT/"results"; RES.mkdir(parents=True, exist_ok=True)
PRED = OUT/"predictions"; PRED.mkdir(parents=True, exist_ok=True)
CFG = load_yaml("config/thresholds.yaml")

def cluster_boot_ci(y, s, groups, n=500, seed=0):
    rng = np.random.default_rng(seed); ug = np.unique(groups)
    gidx = {g: np.where(groups == g)[0] for g in ug}; vals = []
    for _ in range(n):
        pick = rng.choice(ug, size=len(ug), replace=True)
        idx = np.concatenate([gidx[g] for g in pick])
        if len(set(y[idx])) < 2: continue
        vals.append(roc_auc_score(y[idx], s[idx]))
    return (float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))) if vals else (np.nan, np.nan)

def cluster_boot_diff(y, s1, s2, groups, n=500, seed=0):
    rng = np.random.default_rng(seed); ug = np.unique(groups)
    gidx = {g: np.where(groups == g)[0] for g in ug}; vals = []
    for _ in range(n):
        pick = rng.choice(ug, size=len(ug), replace=True)
        idx = np.concatenate([gidx[g] for g in pick])
        if len(set(y[idx])) < 2: continue
        vals.append(roc_auc_score(y[idx], s1[idx]) - roc_auc_score(y[idx], s2[idx]))
    return (float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))) if vals else (np.nan, np.nan)

# ---------------- custom trainer (inductive masking + early-stop snapshots) ----------------
def train_custom(payload, paths, X_feat, y, tr_idx, cfg, seed=42, heldout_nodes=None,
                 val_idx=None, early_stop=False, exclude_rels=()):
    from models.model import PathGNN
    from training.train import pad_paths
    from graph.graph_export import NODE_TYPES
    torch.manual_seed(seed); np.random.seed(seed)
    mcfg = cfg["model"]
    rel2idx = {r: i for i, r in enumerate(payload["relation_types"])}
    id2idx = {n: i for i, n in enumerate(payload["node_ids"])}
    node_type_idx = torch.tensor([NODE_TYPES.index(t) if t in NODE_TYPES else 0 for t in payload["node_types"]], dtype=torch.long)
    ei_full, et_full = payload["edge_index"], payload["edge_type"]
    ew_full = payload.get("edge_confidence")
    node_ids = payload["node_ids"]
    if heldout_nodes:
        keep_nodes = torch.tensor([n not in heldout_nodes for n in node_ids])
        emask = keep_nodes[ei_full[0]] & keep_nodes[ei_full[1]]
    else:
        emask = torch.ones(ei_full.shape[1], dtype=torch.bool)
    if exclude_rels and ei_full.shape[1]:
        keep_rel = torch.tensor([payload["relation_types"][t] not in exclude_rels for t in et_full.tolist()])
        emask = emask & keep_rel
    ei_tr, et_tr = ei_full[:, emask], et_full[emask]
    ew_tr = ew_full[emask] if ew_full is not None else None
    pidx, pmask, pet = pad_paths(paths, id2idx, rel2idx)
    X = torch.tensor(np.nan_to_num(np.asarray(X_feat, dtype=float), nan=0.0, posinf=0.0, neginf=0.0), dtype=torch.float32)
    mu, sd = X[tr_idx].mean(0), X[tr_idx].std(0); sd = torch.where(sd == 0, torch.ones_like(sd), sd)
    Xs = (X - mu) / sd
    y_t = torch.tensor(y, dtype=torch.float32)
    rel_names = payload["relation_types"]
    model = PathGNN(payload["node_features"].shape[1], mcfg["hidden_dim"], X.shape[1], rel_names,
                    path_hidden=mcfg["path_hidden_dim"], use_attention=bool(mcfg.get("use_attention", True)),
                    use_edge_confidence=bool(mcfg.get("use_edge_confidence", False)))
    opt = torch.optim.AdamW(model.parameters(), lr=mcfg["lr"], weight_decay=mcfg["weight_decay"])
    tr_t = torch.tensor(tr_idx)
    def fwd(idx, ei, et, ew):
        return model(payload["node_features"], node_type_idx, ei, et, pidx[idx], pmask[idx], pet[idx], Xs[idx], edge_weight=ew)
    best_state, best_val, best_ep = None, -1.0, None
    pos_w = float((y_t[tr_t] == 0).sum() / max((y_t[tr_t] == 1).sum(), 1))
    epochs = int(mcfg["epochs"])
    bar = Progress(epochs, f"custom GNN seed={seed} heldout={len(heldout_nodes) if heldout_nodes else 0}")
    for ep in range(epochs):
        model.train(); opt.zero_grad()
        logit, _, _ = fwd(tr_t, ei_tr, et_tr, ew_tr)
        loss = F.binary_cross_entropy_with_logits(logit, y_t[tr_t], pos_weight=torch.tensor(min(pos_w, 20.0)))
        loss.backward(); torch.nn.utils.clip_grad_norm_(model.parameters(), 5.0); opt.step()
        if early_stop and val_idx is not None and (ep % 10 == 0 or ep == epochs - 1):
            model.eval()
            with torch.no_grad():
                lv, _, _ = fwd(torch.tensor(val_idx), ei_full, et_full, ew_full)
                va = roc_auc_score(y[val_idx], torch.sigmoid(lv).numpy()) if len(set(y[val_idx])) == 2 else 0.0
            if va > best_val:
                best_val = va; best_ep = ep
                best_state = {k: v.detach().clone() for k, v in model.state_dict().items()}
            model.train()
        bar.update(1, msg=f"loss={float(loss.item()):.3f}" + (f" valAUROC={best_val:.3f}@ep{best_ep}" if early_stop else ""))
    bar.close("custom training done")
    if early_stop and best_state is not None:
        model.load_state_dict(best_state)
        print(f"early-stop snapshot: epoch {best_ep}, inner-val AUROC {best_val:.3f}", flush=True)
    model.eval()
    def predict_full(idx):
        with torch.no_grad():
            lg, _, _ = fwd(torch.tensor(idx), ei_full, et_full, ew_full)
        return torch.sigmoid(lg).numpy()
    return {"model": model, "predict_full": predict_full, "best_epoch": best_ep, "best_val_auroc": best_val,
            "n_train_edges": int(ei_tr.shape[1]), "n_full_edges": int(ei_full.shape[1])}

def main():
    t = phase("v5 Phase 1 | feature-entanglement ladder (RF x3 splits; GNN split42 for graph configs)")
    ds = torch.load(ROOT/"data/processed/candidate_path_dataset.pt", weights_only=False)
    X, y = ds["X"].astype(float), ds["y"].astype(int)
    fidx = {f: i for i, f in enumerate(ALL_FEATURES)}
    paths = json.loads((ROOT/"data/processed/candidate_paths.json").read_text())
    path_ids = [p["path_id"] for p in paths]
    src = np.array([p["source_gene"] for p in paths])
    payload = torch.load(ROOT/"data/networks/heterogeneous_graph.pt", weights_only=False)
    CONFIGS = {
        "1_original": [],
        "2_minus_n_string_edges": ["n_string_edges"],
        "3_minus_direct_string": ["n_string_edges", "mean_edge_confidence"],
        "4_minus_label_defining": ["n_string_edges", "mean_edge_confidence", "fraction_directed_edges", "n_distinct_rel_types", "n_independent_evidence_sources"],
        "5_non_string_only": [f for f in ALL_FEATURES if f not in
                              ["n_string_edges", "mean_edge_confidence", "fraction_directed_edges", "n_distinct_rel_types", "n_independent_evidence_sources"]],
    }
    rows = []
    bar = Progress(5 * 3, "RF entanglement configs x splits")
    for cname, drop in CONFIGS.items():
        keep_cols = [fidx[f] for f in ALL_FEATURES if f not in drop] if cname != "5_non_string_only" else [fidx[f] for f in CONFIGS["5_non_string_only"]]
        # for non-string-only, drop list is actually keep-list stored above
        Xc = X[:, keep_cols] if cname == "5_non_string_only" else X[:, [fidx[f] for f in ALL_FEATURES if f not in drop]]
        for s in [42, 43, 44]:
            tr, te = gene_disjoint_split(src, y, seed=s)
            rf = make_baselines(s)["random_forest"]; rf.fit(Xc[tr], y[tr])
            sc = rf.predict_proba(Xc[te])[:, 1]
            m = ranking_metrics(y[te], sc)
            rows.append({"config": cname, "model": "random_forest", "split_seed": s, "n_features": int(Xc.shape[1]),
                         "AUROC_PU": m["AUROC_PU"], "AUPRC_PU": m["AUPRC_PU"], "P@20": m["P@20"]})
            bar.update(1, msg=f"{cname} s{s}: {m['AUROC_PU']:.3f}/{m['AUPRC_PU']:.3f}")
    bar.close("RF ladder done")
    rdf = pd.DataFrame(rows)
    rdf.to_csv(RES/"feature_entanglement_rf.csv", index=False)
    print(rdf.groupby("config")[["AUROC_PU", "AUPRC_PU"]].mean().round(3).to_string(), flush=True)

    # GNN configs 4/5 on split42: feature subset + no PPI edges in graph
    from training.train import train_gnn
    tr42, te42 = gene_disjoint_split(src, y, seed=42)
    grows = []
    for cname, drop, excl in [
        ("4_minus_label_defining_gnn_noPPIedges", CONFIGS["4_minus_label_defining"], ("protein_interacts_with",)),
        ("5_non_string_only_gnn_noPPIedges", None, ("protein_interacts_with",)),
    ]:
        if cname.startswith("5"):
            cols = [fidx[f] for f in CONFIGS["5_non_string_only"]]
        else:
            cols = [fidx[f] for f in ALL_FEATURES if f not in drop]
        res = train_gnn(payload, paths, X[:, cols], y, tr42, te42, CFG, seed=42, exclude_rels=excl)
        m = res["test_metrics"]
        grows.append({"config": cname, "model": "hetero_rgcn", "split_seed": 42, "n_features": len(cols),
                      "AUROC_PU": m["AUROC_PU"], "AUPRC_PU": m["AUPRC_PU"], "P@20": m.get("P@20")})
        print(grows[-1], flush=True)
    pd.DataFrame(rows + grows).to_csv(RES/"feature_entanglement_all.csv", index=False)

    # ---------- Phase 2: inductive ----------
    t2 = phase("v5 Phase 2 | inductive GNN (held-out nodes masked in training)")
    irows = []
    bar = Progress(3, "inductive splits")
    for s in [42, 43, 44]:
        tr, te = gene_disjoint_split(src, y, seed=s)
        train_nodes = set()
        for i in tr: train_nodes.update(paths[i]["nodes"])
        test_nodes = set()
        for i in te: test_nodes.update(paths[i]["nodes"])
        heldout = (test_nodes - train_nodes) | set(src[te].tolist())
        out = train_custom(payload, paths, X, y, tr, CFG, seed=s, heldout_nodes=heldout)
        sc_te = out["predict_full"](te)
        m = ranking_metrics(y[te], sc_te)
        lo, hi = cluster_boot_ci(y[te], sc_te, src[te], n=500, seed=s)
        # paired vs saved transductive predictions (v4)
        pred_t = pd.read_csv(ROOT/f"experiments/v4/r1_predictions/split{s}_hetero_rgcn.csv").set_index("path_id")
        common = [path_ids[i] for i in te]
        sc_tr = pred_t.loc[common, "score"].values
        dlo, dhi = cluster_boot_diff(y[te], sc_te, sc_tr, src[te], n=500, seed=s)
        pd.DataFrame({"path_id": common, "y_pu": y[te], "score_inductive": sc_te, "score_transductive_v4": sc_tr,
                      "source_gene": src[te]}).to_csv(PRED/f"inductive_split{s}.csv", index=False)
        irows.append({"split_seed": s, "model": "hetero_rgcn_inductive",
                      "n_heldout_nodes": len(heldout), "n_train_edges": out["n_train_edges"], "n_full_edges": out["n_full_edges"],
                      "AUROC_PU": m["AUROC_PU"], "AUPRC_PU": m["AUPRC_PU"], "P@20": m["P@20"], "recall@20": m["recall@20"],
                      "AUROC_CI_lo": lo, "AUROC_CI_hi": hi,
                      "transductive_AUROC_PU": float(roc_auc_score(y[te], sc_tr)),
                      "paired_diff_ind_minus_trans": float(m["AUROC_PU"] - roc_auc_score(y[te], sc_tr)),
                      "diff_CI_lo": dlo, "diff_CI_hi": dhi})
        bar.update(1, msg=f"split{s}: inductive {m['AUROC_PU']:.3f} vs transductive {irows[-1]['transductive_AUROC_PU']:.3f}")
    bar.close("inductive done")
    idf = pd.DataFrame(irows); idf.to_csv(RES/"inductive_results.csv", index=False)
    print(idf.to_string(index=False), flush=True)

    # ---------- Phase 3: nested selection on split42 ----------
    t3 = phase("v5 Phase 3 | inner-validation selection (outer test touched once)")
    tr42, te42 = gene_disjoint_split(src, y, seed=42)
    inner_tr_rel, inner_val_rel = gene_disjoint_split(src[tr42], y[tr42], seed=123, test_size=0.25)
    inner_tr, inner_val = tr42[inner_tr_rel], tr42[inner_val_rel]
    cand_cfgs = {
        "orig_h64_lr5e-3_ep60": {"hidden_dim": 64, "path_hidden_dim": 64, "lr": 0.005, "epochs": 60},
        "tuned_h128_lr2e-3_ep150": {"hidden_dim": 128, "path_hidden_dim": 128, "lr": 0.002, "epochs": 150},
        "mid_h64_lr2e-3_ep150": {"hidden_dim": 64, "path_hidden_dim": 64, "lr": 0.002, "epochs": 150},
    }
    sel_rows = []; best_name, best_val = None, -1
    from training.train import train_gnn
    for name, over in cand_cfgs.items():
        c = copy.deepcopy(CFG); c["model"].update(over)
        r = train_gnn(payload, paths, X, y, inner_tr, inner_val, c, seed=42)
        va = r["test_metrics"]["AUROC_PU"]
        sel_rows.append({"config": name, "inner_val_AUROC_PU": va, "inner_val_AUPRC_PU": r["test_metrics"]["AUPRC_PU"]})
        print(sel_rows[-1], flush=True)
        if va > best_val: best_val, best_name = va, name
    # early-stopping snapshot run for selected config (full train42, inner val for snapshot)
    cbest = copy.deepcopy(CFG); cbest["model"].update(cand_cfgs[best_name])
    out_es = train_custom(payload, paths, X, y, tr42, cbest, seed=42, val_idx=inner_val, early_stop=True)
    sc_te = out_es["predict_full"](te42)
    m_es = ranking_metrics(y[te42], sc_te)
    pd.DataFrame(sel_rows).to_csv(RES/"inner_validation_selection.csv", index=False)
    sel = {"selected_config": best_name, "inner_val_AUROC_PU": float(best_val),
           "early_stop_best_epoch": out_es["best_epoch"], "early_stop_inner_val_AUROC": float(out_es["best_val_auroc"]),
           "outer_test_AUROC_PU": float(m_es["AUROC_PU"]), "outer_test_AUPRC_PU": float(m_es["AUPRC_PU"]),
           "protocol": "selection on inner-validation only (seed123, inside split42 train); outer test (split42 test) evaluated once with selected config + early-stop snapshot",
           "prior_procedure_audit": "v1 sweep selected h128 config by split42 OUTER test AUROC (gnn_tuning_sweep.csv); STRING 0.7 threshold and DE FDR 0.05 were a-priori, not test-tuned."}
    write_json(sel, "experiments/v5/results/hyperparameter_selection.json")
    print(sel, flush=True)
    phase_done(t3, "nested selection complete")
    phase_done(t, "v5 experiments complete")
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
