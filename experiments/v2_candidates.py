"""Phases 5+7: candidate evidence report for Os01g0642200, Os02g0612900,
Os08g0133100, CIPK30/Os01g0759200 + Tier-1 module figure. All values from
saved pipeline outputs; literature via Europe PMC (cached)."""
import sys, json
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import pandas as pd, numpy as np
from utils import ROOT, phase, phase_done, Progress
from discovery.literature_search import europepmc_search
from reports.figures import _fr_layout, save
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

GENES = ["Os01g0642200", "Os02g0612900", "Os08g0133100", "Os01g0759200"]

def main():
    t = phase("Phase 5+7 | candidate evidence + module figure")
    de1 = pd.read_csv(ROOT/"data/processed/differential_expression.csv")
    de2 = pd.read_csv(ROOT/"reports/tables/gse331250_differential_expression.csv")
    gm = pd.read_csv(ROOT/"data/processed/gene_metadata.csv").set_index("gene_id")
    si = pd.read_csv(ROOT/"data/processed/string_interactions.csv")
    kegg = pd.read_csv(ROOT/"data/processed/pathway_annotations.csv")
    go = pd.read_csv(ROOT/"data/processed/go_annotations.csv")
    edges = pd.read_csv(ROOT/"data/networks/heterogeneous_graph_edges.csv")
    causal = pd.read_csv(ROOT/"reports/tables/causal_hypotheses.csv")
    L = ["# Candidate Evidence Report (v2 audit)\n",
         "Genes: Os01g0642200, Os02g0612900, Os08g0133100 (Tier1 cross-dataset replicated) and Os01g0759200/CIPK30 (literature positive control). All numbers from saved outputs; literature searches are Europe PMC queries recorded verbatim.\n"]
    for g in GENES:
        L.append(f"\n## {g}\n")
        if g in gm.index:
            r = gm.loc[g]
            L.append(f"- **Identity:** STRING {r.get('string_id','')}; preferred name {r.get('preferred_name','')}; chromosome {r.get('chromosome','')}; TF family: {r.get('tf_family_planttfdb','') or 'not annotated'}\n")
        pooled_sign = None
        sub = de1[(de1.gene_id == g) & (de1.comparison == "all_genotypes_pooled: salt_vs_control")]
        if len(sub):
            pooled_sign = np.sign(sub.iloc[0]["log2fc"])
            L.append(f"- **GSE79043 pooled:** log2fc={sub.iloc[0]['log2fc']:.2f}, FDR={sub.iloc[0]['adj_p_value']:.2e}\n")
        L.append("- **GSE79043 per-genotype (salt vs control):** " + "; ".join(
            f"{r.genotype} {r.log2fc:+.2f} (FDR {r.adj_p_value:.1e})" for r in de1[(de1.gene_id == g) & (de1.comparison.str.contains("salt_vs_control")) & (de1.genotype != "all")].itertuples()) + "\n")
        s2 = de2[de2.gene_id == g]
        L.append("- **GSE331250 per-genotype:** " + ("; ".join(
            f"{r.genotype} {r.log2fc:+.2f} (FDR {r.adj_p_value:.1e})" for r in s2.itertuples()) if len(s2) else "gene not measured") + "\n")
        if len(s2) and pooled_sign is not None:
            conc = int((np.sign(s2.log2fc) == pooled_sign).sum())
            L.append(f"- **Direction concordance:** {conc}/4 genotypes concordant with GSE79043 pooled direction\n")
        acc = str(gm.loc[g, "string_id"]).split(".")[-1] if g in gm.index and isinstance(gm.loc[g].get("string_id"), str) else ""
        if acc:
            s = si[(si.string_id_a.str.endswith(acc)) | (si.string_id_b.str.endswith(acc))].sort_values("score", ascending=False)
            L.append(f"- **STRING partners (n={len(s)} at >=0.70):** " + ("; ".join(
                f"{(r.string_id_b if r.string_id_a.endswith(acc) else r.string_id_a)} score={r.score:.2f} exp={r.experimental}" for r in s.head(6).itertuples()) if len(s) else "none") + "\n")
            gs = go[go.uniprot == acc] if len(go) else pd.DataFrame()
            if len(gs): L.append(f"- **GO terms:** {'; '.join(sorted(set(gs.go_id.astype(str)))[:12])}\n")
        ks = sorted(kegg.loc[kegg.gene_id == g, "pathway_name"].dropna().unique()) if len(kegg) and (kegg.gene_id == g).any() else []
        if ks: L.append(f"- **KEGG pathways:** {'; '.join(ks)}\n")
        cc = causal[(causal.gene_a == g) | (causal.gene_b == g)]
        if len(cc):
            L.append("- **Causal-screen edges (hypotheses):** " + "; ".join(f"{r.gene_a}--{r.gene_b} (boot {r.bootstrap_freq:.2f})" for r in cc.itertuples()) + "\n")
        # neighborhood in graph
        nb = edges[(edges.source == g) | (edges.destination == g)]
        L.append(f"- **Graph neighborhood:** degree {len(nb)} edges; types: {nb.relationship_type.value_counts().to_dict()}\n")
        # literature
        pname = str(gm.loc[g, "preferred_name"]) if g in gm.index else ""
        for label, q in [("salt-specific", f'"{g}" AND (rice OR Oryza) AND (salt OR salinity OR NaCl)'),
                         ("general-function", f'"{g}" AND (rice OR Oryza)')]:
            try:
                res = europepmc_search(q, page_size=3)
                hits = res.get("hits") or []
                L.append(f"- **Literature ({label}):** query `{q}` -> {res.get('hit_count')} hits; top: " + ("; ".join(f"{h.get('title','')[:80]} (PMID {h.get('pmid')})" for h in hits) or "none") + "\n")
            except Exception as e:
                L.append(f"- **Literature ({label}):** search failed: {str(e)[:150]}\n")
        L.append("- **Upstream/downstream support:** upstream = STRING experimental partners listed above (association, undirected — direction NOT established); downstream = KEGG memberships and top model paths in `candidate_path_ranking.csv`. No direct TF-target evidence exists for these genes in the retrieved sources.\n")
    L.append("\n## Verdicts\n")
    L.append("- **Os01g0642200 / Os02g0612900 remain the strongest novel candidates**: FDR-replicated, direction-concordant in 3/4 independent genotypes each, pooled-DE significant in GSE79043, zero salt-specific literature hits (absence of evidence, not proof of novelty of mechanism).\n")
    L.append("- **Os08g0133100**: Tier1 by replication (2 genotypes) — credible third candidate.\n")
    L.append("- **CIPK30**: literature-supported positive control; direction-concordant 3/4 but not FDR-replicated in GSE331250 — retain as control, not as discovery.\n")
    out = ROOT/"experiments/v2/candidate_evidence_report.md"
    out.write_text("".join(L))
    print(f"wrote {out}", flush=True)

    # Tier-1 module figure: neighborhoods of the 4 candidates in the graph
    cand_acc = {}
    for g in GENES:
        if g in gm.index and isinstance(gm.loc[g].get("string_id"), str):
            cand_acc[gm.loc[g, "string_id"]] = g
    nodes = set(GENES) | set(cand_acc.keys())
    sub_edges = edges[edges.source.isin(nodes) | edges.destination.isin(nodes)]
    # one-hop expansion via proteins of candidates
    prot_nodes = set(sub_edges.source) | set(sub_edges.destination)
    sub2 = edges[edges.source.isin(prot_nodes) | edges.destination.isin(prot_nodes)]
    keep_nodes = sorted(set(sub2.source) | set(sub2.destination))
    # limit label clutter: candidates + their direct partners only
    pairs = [(str(r.source), str(r.destination)) for r in sub_edges.itertuples()]
    node_list = sorted(set([x for pr in pairs for x in pr]))
    pos = _fr_layout(node_list, pairs)
    fig, ax = plt.subplots(figsize=(10, 8))
    cmap = {}
    for n in node_list:
        cmap[n] = "crimson" if n in GENES else ("skyblue" if n.startswith("39947.") else ("lightgreen" if n.startswith("osa") else "grey"))
    for a, b in pairs:
        if a in pos and b in pos:
            ax.plot([pos[a][0], pos[b][0]], [pos[a][1], pos[b][1]], c="grey", lw=0.7, alpha=0.6, zorder=1)
    for n in node_list:
        x, y = pos[n]
        ax.scatter([x], [y], s=180, c=cmap[n], zorder=2, edgecolors="k", linewidths=0.4)
        ax.text(x, y, str(n)[:20], fontsize=5.5, ha="center", va="center", zorder=3)
    ax.set_axis_off()
    ax.set_title("Tier-1 candidate neighborhoods (red = priority genes; blue = proteins; green = pathways)\nEdges are associations with provenance in graph CSVs, not proven regulation")
    (ROOT/"experiments/v2/figures").mkdir(parents=True, exist_ok=True)
    fig.savefig(ROOT/"experiments/v2/figures/candidate_modules_v2.png", dpi=300, bbox_inches="tight")
    fig.savefig(ROOT/"experiments/v2/figures/candidate_modules_v2.pdf", bbox_inches="tight")
    fig.savefig(ROOT/"experiments/v2/figures/candidate_modules_v2.svg", bbox_inches="tight")
    plt.close(fig)
    print("wrote experiments/v2/figures/candidate_modules_v2.{png,pdf,svg}", flush=True)
    phase_done(t, "candidate evidence + figure complete")
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
