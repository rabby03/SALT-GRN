"""Publication figures: PNG + SVG + PDF for each."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from pathlib import Path
from utils import ROOT

FIGDIR = ROOT / "reports/figures"

def save(fig, name):
    FIGDIR.mkdir(parents=True, exist_ok=True)
    for ext in ["png", "svg", "pdf"]:
        fig.savefig(FIGDIR / f"{name}.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)

def pca_plot(gene_df, sample_meta, name="pca_samples"):
    from sklearn.decomposition import PCA
    X = gene_df.T.values
    mask = ~np.isnan(X).any(axis=1)
    X = X[mask]; ids = gene_df.columns[mask]
    Xc = X - X.mean(axis=0)
    p = PCA(n_components=2).fit_transform(Xc)
    meta = sample_meta.set_index("geo_accession").loc[ids]
    fig, ax = plt.subplots(figsize=(7, 5))
    for geno in sorted(meta.genotype.unique()):
        for trt, mk in [("control", "o"), ("salt", "s")]:
            sel = (meta.genotype == geno) & (meta.treatment == trt)
            if sel.sum():
                ax.scatter(p[sel.values, 0], p[sel.values, 1], marker=mk, label=f"{geno} {trt}", s=60)
    ax.set_xlabel("PC1"); ax.set_ylabel("PC2"); ax.set_title("PCA of GSE79043 samples (all probes aggregated to genes)")
    ax.legend(fontsize=6, ncol=2); ax.grid(alpha=0.3)
    save(fig, name)
    return p

def volcano_plot(de, comparison_substr, name="volcano"):
    d = de[de.comparison.str.contains(comparison_substr, regex=False)].copy()
    if d.empty: return
    d["nlp"] = -np.log10(d.adj_p_value.clip(lower=1e-300))
    fig, ax = plt.subplots(figsize=(7, 5))
    sig = d.adj_p_value < 0.05
    ax.scatter(d.loc[~sig, "log2fc"], d.loc[~sig, "nlp"], s=4, c="grey", alpha=0.5, label="FDR>=0.05")
    ax.scatter(d.loc[sig, "log2fc"], d.loc[sig, "nlp"], s=6, c="crimson", alpha=0.7, label="FDR<0.05")
    ax.axhline(-np.log10(0.05), ls="--", c="k", lw=0.8); ax.axvline(0, c="k", lw=0.8)
    ax.set_xlabel("log2 fold change (log-like intensity difference)"); ax.set_ylabel("-log10 FDR")
    ax.set_title(f"Volcano: {comparison_substr}"); ax.legend(); ax.grid(alpha=0.3)
    save(fig, name)

def heatmap_top(de, gene_df, sample_meta, n=40, name="heatmap_top_de"):
    d = de[de.comparison.str.contains("salt_vs_control")]
    top = d.groupby("gene_id")["adj_p_value"].min().nsmallest(n).index.tolist()
    top = [g for g in top if g in gene_df.index]
    if not top: return
    X = gene_df.loc[top]
    # z-score rows
    Xz = (X - X.mean(axis=1).values[:, None]) / (X.std(axis=1).values[:, None] + 1e-9)
    fig, ax = plt.subplots(figsize=(10, 8))
    im = ax.imshow(Xz.values, aspect="auto", cmap="RdBu_r", vmin=-3, vmax=3)
    ax.set_yticks(range(len(top))); ax.set_yticklabels(top, fontsize=6)
    cols = list(X.columns)
    meta = sample_meta.set_index("geo_accession").loc[cols]
    ax.set_xticks(range(len(cols)))
    ax.set_xticklabels([f"{r.genotype}\n{r.treatment}" for r in meta.itertuples()], fontsize=5, rotation=90)
    ax.set_title(f"Top {len(top)} DE genes across genotypes (row z-score)")
    fig.colorbar(im, ax=ax, shrink=0.8)
    save(fig, name)

def enrichment_plot(enrich_df, name="enrichment_top"):
    if enrich_df is None or len(enrich_df) == 0: return
    d = enrich_df.head(15).copy()
    d = d.sort_values("adj_p_value")
    fig, ax = plt.subplots(figsize=(9, 5))
    ax.barh([t[:60] for t in d.term], -np.log10(d.adj_p_value.clip(lower=1e-300)), color="steelblue")
    ax.set_xlabel("-log10 FDR"); ax.set_title("Top enriched terms (KEGG, background=annotated measured genes)")
    ax.grid(alpha=0.3, axis="x")
    save(fig, name)

def regulator_plot(reg_df, name="master_regulator_ranking"):
    if reg_df is None or len(reg_df) == 0: return
    d = reg_df.head(20)
    fig, ax = plt.subplots(figsize=(8, 6))
    ax.barh(d.gene_id[::-1], d.regulator_score[::-1], color="seagreen")
    ax.set_xlabel("Multi-criteria regulator score (z-composite)")
    ax.set_title("Top 20 candidate regulators (not experimentally confirmed)")
    ax.grid(alpha=0.3, axis="x")
    save(fig, name)

def model_plot(metrics_df, name="model_performance"):
    if metrics_df is None or len(metrics_df) == 0: return
    d = metrics_df.copy()
    fig, ax = plt.subplots(figsize=(8, 5))
    x = np.arange(len(d))
    ax.bar(x - 0.2, d.get("AUROC_PU", 0), width=0.4, label="AUROC (P vs U)")
    ax.bar(x + 0.2, d.get("AUPRC_PU", 0), width=0.4, label="AUPRC (P vs U)")
    ax.set_xticks(x); ax.set_xticklabels(d.model, rotation=20, ha="right", fontsize=7)
    ax.set_ylabel("score"); ax.set_title("Gene-disjoint test: positive-vs-unlabeled discrimination\n(not true accuracy - unlabeled are not confirmed negatives)")
    ax.axhline(0.5, ls="--", c="k", lw=0.8); ax.legend(); ax.grid(alpha=0.3, axis="y")
    save(fig, name)

def _fr_layout(node_list, edge_pairs, seed=42, iters=120):
    """Lightweight Fruchterman-Reingold layout in numpy (no networkx)."""
    rng = np.random.default_rng(seed)
    n = len(node_list)
    if n == 0: return {}
    idx = {node: i for i, node in enumerate(node_list)}
    pos = rng.normal(size=(n, 2))
    k = np.sqrt(1.0 / max(n, 1)) * 2.0
    pairs = [(idx[a], idx[b]) for a, b in edge_pairs if a in idx and b in idx]
    for it in range(iters):
        temp = 0.5 * (1 - it / iters) + 0.01
        disp = np.zeros_like(pos)
        diff = pos[:, None, :] - pos[None, :, :]
        dist = np.linalg.norm(diff, axis=2) + 1e-9
        repulsion = diff / (dist[:, :, None] ** 2 + 1e-9) * (k ** 2)
        np.fill_diagonal(dist, 1.0)
        disp += repulsion.sum(axis=1)
        for a, b in pairs:
            d = pos[a] - pos[b]; dist_ab = np.linalg.norm(d) + 1e-9
            force = d / dist_ab * (dist_ab ** 2 / k - k)
            disp[a] -= force; disp[b] += force
        norm = np.linalg.norm(disp, axis=1, keepdims=True) + 1e-9
        pos += (disp / norm) * np.minimum(norm, temp)
    return {node: pos[i] for i, node in enumerate(node_list)}

def _draw_graph(ax, node_list, edge_pairs, pos, node_color_map=None, node_size=220, font_size=6):
    for a, b in edge_pairs:
        if a in pos and b in pos:
            ax.plot([pos[a][0], pos[b][0]], [pos[a][1], pos[b][1]], c="grey", lw=0.7, alpha=0.6, zorder=1)
    for node in node_list:
        x, y = pos[node]
        c = node_color_map.get(node, "grey") if node_color_map else "grey"
        ax.scatter([x], [y], s=node_size, c=c, zorder=2, edgecolors="k", linewidths=0.4)
        ax.text(x, y, str(node)[:22], fontsize=font_size, ha="center", va="center", zorder=3)
    ax.set_axis_off()

def graph_module_plot(G, top_paths, name="candidate_module_network"):
    """G is plain dict graph {"nodes":..., "edges":[...]}."""
    nodes = []
    seen = set()
    for p in top_paths[:15]:
        for nd in p["nodes"]:
            if nd not in seen: seen.add(nd); nodes.append(nd)
    node_set = set(nodes)
    pairs = [(e["source"], e["destination"]) for e in G["edges"]
             if e["source"] in node_set and e["destination"] in node_set]
    pos = _fr_layout(nodes, pairs)
    colors = {"gene": "salmon", "transcription_factor": "purple", "protein": "skyblue", "pathway": "lightgreen"}
    cmap = {n: colors.get(G["nodes"].get(n, {}).get("node_type", ""), "grey") for n in nodes}
    fig, ax = plt.subplots(figsize=(10, 8))
    _draw_graph(ax, nodes, pairs, pos, cmap)
    ax.set_title("Top candidate regulatory module (top 15 paths by model score)")
    save(fig, name)

def coexpr_plot(coexpr_edges, de_summary, name="coexpression_network"):
    if coexpr_edges is None or len(coexpr_edges) == 0: return
    pairs, nodes, seen = [], [], set()
    for _, r in coexpr_edges.head(200).iterrows():
        pairs.append((r.gene_a, r.gene_b))
        for nd in (r.gene_a, r.gene_b):
            if nd not in seen: seen.add(nd); nodes.append(nd)
    pos = _fr_layout(nodes, pairs)
    fig, ax = plt.subplots(figsize=(9, 7))
    _draw_graph(ax, nodes, pairs, pos, node_size=120)
    ax.set_title("Co-expression network (top |r| edges among seed genes; NOT regulatory edges)")
    save(fig, name)
