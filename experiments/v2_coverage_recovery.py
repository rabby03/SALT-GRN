"""Phase 3 recovery experiments (v2 only; v1 artifacts untouched):
1) Balanced traversal: shuffled DFS source order (seed 7) under same caps ->
   how many of 250 seeds gain paths vs alphabetical order (43)?
2) UniProt gene-name search for the 35 STRING-unresolved seeds.
"""
import sys, json
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import pandas as pd, requests
from utils import ROOT, load_yaml, phase, phase_done, write_json, Progress

def main():
    t = phase("Coverage recovery | balanced traversal + UniProt search")
    gm = pd.read_csv(ROOT/"data/processed/gene_metadata.csv")
    seeds = sorted(gm.loc[gm.is_seed_gene == True, "gene_id"])  # noqa: E712
    nodes = pd.read_csv(ROOT/"data/networks/heterogeneous_graph_nodes.csv")
    edges = pd.read_csv(ROOT/"data/networks/heterogeneous_graph_edges.csv")
    for e in [edges]:
        pass
    G = {"nodes": {r.node_id: {"node_type": r.node_type} for r in nodes.itertuples()},
         "edges": edges.to_dict("records")}
    for e in G["edges"]:
        v = e.get("directed")
        e["directed"] = str(v).lower() in ("true", "1") if isinstance(v, str) else bool(v)
    from paths.generate_paths import generate_paths
    thr = load_yaml("config/thresholds.yaml")
    paths_v2 = generate_paths(G, seeds, thr, shuffle_seed=7)
    src_v2 = sorted(set(p["source_gene"] for p in paths_v2))
    old = json.loads((ROOT/"data/processed/candidate_paths.json").read_text())
    src_v1 = sorted(set(p["source_gene"] for p in old))
    rec = {"v1_sources": len(src_v1), "v2_sources_shuffled": len(src_v2),
           "newly_covered_sources": sorted(set(src_v2) - set(src_v1)),
           "lost_sources": sorted(set(src_v1) - set(src_v2)),
           "v2_n_paths": len(paths_v2),
           "v2_category_counts": pd.Series([p["evidence_category"] for p in paths_v2]).value_counts().to_dict()}
    write_json(rec, "experiments/v2/results/coverage_recovery_traversal.json")
    with open(ROOT/"experiments/v2/results/candidate_paths_v2_shuffled.json", "w") as f:
        json.dump(paths_v2, f, indent=1, default=str)
    print(rec, flush=True)

    # UniProt gene-name search for STRING-unresolved seeds
    unres = gm[(gm.is_seed_gene == True) & (gm.string_id.isna() | (gm.string_id == ""))].gene_id.tolist()  # noqa: E712
    hits = {}
    bar = Progress(len(unres), "UniProt gene search for unresolved seeds")
    for g in unres:
        try:
            r = requests.get("https://rest.uniprot.org/uniprotkb/search",
                             params={"query": f"gene:{g} AND organism_id:39947", "fields": "accession,gene_names", "size": 3, "format": "tsv"},
                             timeout=30)
            lines = [l for l in r.text.splitlines() if l and not l.startswith("Entry")]
            accs = [l.split("\t")[0] for l in lines]
            if accs: hits[g] = accs
        except Exception:
            pass
        bar.update(1, msg=f"{g}: {'HIT '+str(hits.get(g)) if g in hits else 'no hit'}")
    bar.close(f"UniProt recovered {len(hits)}/{len(unres)}")
    write_json({"unresolved_seeds": unres, "uniprot_gene_search_hits": hits,
                "n_recovered": len(hits),
                "note": "Hits are candidate identifier mappings requiring verification before graph adoption (not adopted in v2 graph)."},
               "experiments/v2/results/uniprot_recovery.json")
    phase_done(t, "coverage recovery experiments complete")
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
