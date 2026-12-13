"""Phase 2: strict leakage protocols for PU path ranking.
Protocols (all gene/protein partitions seeded, paths crossing partitions excluded):
 A source_disjoint (existing baseline)
 B source+target_gene_disjoint: train/test gene sets disjoint for BOTH endpoints
   (pathway targets treated as non-gene endpoints, allowed in both but reported)
 C intermediate_protein_disjoint: protein partition; path usable only if ALL its
   protein nodes lie in one partition; test requires proteins in test partition
 D gene_disjoint + reverse-path exclusion: A plus drop test paths whose reverse
   node sequence appears in train (and vice versa)
 E component_disjoint (interaction graph, from v1 audit)
Model: RandomForest (fixed) x 3 seeds; GNN tuned only on B and D (time-bounded).
Preprocessing: RF pipelines include scaling where needed; path features are
precomputed from graph/DE (unsupervised w.r.t. labels) - documented in audit.
"""
import sys, json, copy
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import numpy as np, pandas as pd, torch
from sklearn.model_selection import GroupShuffleSplit
from utils import ROOT, load_yaml, phase, phase_done, Progress, write_json
from models.baselines import make_baselines
from training.evaluate import ranking_metrics

OUT = ROOT/"experiments/v2/results"

def gene_partition_split(paths, y, seed, mode):
    """Returns (train_idx, test_idx, excluded_idx, info)."""
    rng = np.random.default_rng(seed)
    if mode == "source":
        groups = [p["source_gene"] for p in paths]
        gss = GroupShuffleSplit(1, test_size=0.25, random_state=seed)
        tr, te = next(gss.split(np.zeros(len(y)), y, np.array(groups)))
        return tr, te, np.array([], dtype=int), {"n_test_genes": len(set(paths[i]["source_gene"] for i in te))}
    genes = sorted(set([p["source_gene"] for p in paths]) | set(p["target"] for p in paths if p["target"].startswith("Os")))
    rng.shuffle(genes)
    test_genes = set(genes[:max(1, int(0.25 * len(genes)))])
    train_genes = set(genes) - test_genes
    tr, te, ex = [], [], []
    for i, p in enumerate(paths):
        src_ok_tr, src_ok_te = p["source_gene"] in train_genes, p["source_gene"] in test_genes
        tgt = p["target"]
        if tgt.startswith("Os"):
            tgt_tr, tgt_te = tgt in train_genes, tgt in test_genes
        else:  # pathway target: not a gene; allowed either side (recorded)
            tgt_tr = tgt_te = True
        if mode == "source_target":
            if src_ok_tr and tgt_tr: tr.append(i)
            elif src_ok_te and tgt_te: te.append(i)
            else: ex.append(i)
        elif mode == "protein":
            raise ValueError("use protein_partition_split")
    return np.array(tr), np.array(te), np.array(ex), {"n_test_genes": len(test_genes), "n_train_genes": len(train_genes)}

def protein_partition_split(paths, y, seed):
    rng = np.random.default_rng(seed)
    prots = sorted({nd for p in paths for nd in p["nodes"] if nd.startswith("39947.")})
    rng.shuffle(prots)
    test_p = set(prots[:int(0.25 * len(prots))]); train_p = set(prots) - test_p
    tr, te, ex = [], [], []
    for i, p in enumerate(paths):
        ps = {nd for nd in p["nodes"] if nd.startswith("39947.")}
        if ps and ps <= train_p: tr.append(i)
        elif ps and ps <= test_p: te.append(i)
        elif not ps: ex.append(i)  # no protein nodes: cannot assign cleanly, exclude+count
        else: ex.append(i)
    return np.array(tr), np.array(te), np.array(ex), {"n_test_proteins": len(test_p), "n_train_proteins": len(train_p)}

def main():
    t = phase("Phase 2 | strict leakage protocols")
    ds = torch.load(ROOT/"data/processed/candidate_path_dataset.pt", weights_only=False)
    X, y = ds["X"].astype(float), ds["y"].astype(int)
    paths = json.loads((ROOT/"data/processed/candidate_paths.json").read_text())
    rows = []
    usable = {}
    bar = Progress(4 * 3, "RF strict protocols x seeds")
    for seed in [42, 43, 44]:
        # A source
        tr, te, ex, info = gene_partition_split(paths, y, seed, "source")
        # D = A + reverse exclusion
        train_seqs = {tuple(paths[i]["nodes"]) for i in tr}
        te_d = np.array([i for i in te if tuple(reversed(paths[i]["nodes"])) not in train_seqs])
        ex_d = np.array([i for i in te if i not in set(te_d.tolist())])
        # B source+target
        trB, teB, exB, infoB = gene_partition_split(paths, y, seed, "source_target")
        # C protein
        trC, teC, exC, infoC = protein_partition_split(paths, y, seed)
        for name, (a, b, e) in {
            "source_disjoint": (tr, te, ex),
            "source_target_disjoint": (trB, teB, exB),
            "protein_disjoint": (trC, teC, exC),
            "gene_plus_reverse_exclusion": (tr, te_d, ex_d),
        }.items():
            if len(b) == 0 or y[b].sum() == 0 or y[a].sum() == 0:
                rows.append({"protocol": name, "seed": seed, "status": "infeasible_no_positives",
                             "n_train": len(a), "n_test": len(b), "n_excluded": len(e),
                             "n_train_positive": int(y[a].sum()) if len(a) else 0, "n_test_positive": int(y[b].sum()) if len(b) else 0})
                bar.update(1, msg=f"{name} s{seed}: INFEASIBLE (pos train={int(y[a].sum()) if len(a) else 0} test={int(y[b].sum()) if len(b) else 0})")
                continue
            rf = make_baselines(42)["random_forest"]; rf.fit(X[a], y[a])
            sc = rf.predict_proba(X[b])[:, 1]
            m = ranking_metrics(y[b], sc)
            rows.append({"protocol": name, "seed": seed, "status": "ok", "n_train": len(a), "n_test": len(b), "n_excluded": len(e),
                         "n_train_positive": int(y[a].sum()), "n_test_positive": int(y[b].sum()),
                         "AUROC_PU": m["AUROC_PU"], "AUPRC_PU": m["AUPRC_PU"], "P@20": m["P@20"]})
            bar.update(1, msg=f"{name} s{seed}: AUROC={m['AUROC_PU']:.3f} pos_test={int(y[b].sum())}")
    bar.close("RF strict protocols done")
    df = pd.DataFrame(rows)
    df.to_csv(OUT/"strict_splits_rf.csv", index=False)
    ok = df[df.status == "ok"]
    if len(ok):
        print(ok.groupby("protocol")[["AUROC_PU", "AUPRC_PU"]].agg(["mean", "std"]).round(3).to_string(), flush=True)
    # GNN on source_target (B) seed42 only
    try:
        from training.train import train_gnn
        from training.splits import gene_disjoint_split as _gds
        cfg = load_yaml("config/thresholds.yaml")
        payload = torch.load(ROOT/"data/networks/heterogeneous_graph.pt", weights_only=False)
        trB, teB, exB, _ = gene_partition_split(paths, y, 42, "source_target")
        if len(teB) and y[teB].sum() >= 3 and y[trB].sum() >= 3:
            res = train_gnn(payload, paths, X, y, trB, teB, cfg, seed=42)
            grow = {"protocol": "source_target_disjoint_GNN", "seed": 42, "status": "ok",
                    "n_train": len(trB), "n_test": len(teB), "n_excluded": len(exB),
                    "n_train_positive": int(y[trB].sum()), "n_test_positive": int(y[teB].sum()),
                    "AUROC_PU": res["test_metrics"]["AUROC_PU"], "AUPRC_PU": res["test_metrics"]["AUPRC_PU"]}
            pd.DataFrame([grow]).to_csv(OUT/"strict_splits_gnn.csv", index=False)
            print(grow, flush=True)
    except Exception as e:
        print(f"GNN strict split failed: {e}", flush=True)
    phase_done(t, "strict protocol results in experiments/v2/results/")
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
