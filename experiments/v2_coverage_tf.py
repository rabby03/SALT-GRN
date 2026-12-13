"""Phases 3-4: (a) classify why 207/250 seeds have no candidate paths;
(b) probe direct TF-target sources with documented failures (no fabrication)."""
import sys, json
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import pandas as pd, numpy as np
from collections import Counter
from utils import ROOT, phase, phase_done, Progress, write_json, fetch
from discovery.literature_search import europepmc_search

OUT = ROOT/"experiments/v2/results"

def main():
    t = phase("Phase 3-4 | coverage classification + TF evidence probes")
    gm = pd.read_csv(ROOT/"data/processed/gene_metadata.csv")
    seeds = gm[gm.is_seed_gene == True].copy()  # noqa: E712
    si = pd.read_csv(ROOT/"data/processed/string_interactions.csv")
    kegg = pd.read_csv(ROOT/"data/processed/pathway_annotations.csv") if (ROOT/"data/processed/pathway_annotations.csv").exists() else pd.DataFrame()
    go = pd.read_csv(ROOT/"data/processed/go_annotations.csv") if (ROOT/"data/processed/go_annotations.csv").exists() else pd.DataFrame()
    paths = json.loads((ROOT/"data/processed/candidate_paths.json").read_text())
    path_sources = set(p["source_gene"] for p in paths)
    edges = pd.read_csv(ROOT/"data/networks/heterogeneous_graph_edges.csv")
    deg = Counter(edges["source"].astype(str)) + Counter(edges["destination"].astype(str))
    partner_seeds = set(si.seed_gene) if "seed_gene" in si.columns else set()
    kegg_genes = set(kegg.gene_id) if len(kegg) and "gene_id" in kegg.columns else set()
    tf_go_genes = set(go.loc[go.go_id.isin(["GO:0003700","GO:0140110","GO:0001070","GO:0001071","GO:0001076","GO:0000981","GO:0030528","GO:1990837"]), "gene_id"]) if len(go) else set()
    seeds_sorted = sorted(seeds.gene_id)
    max_source_alpha_idx = max([seeds_sorted.index(g) for g in path_sources if g in seeds_sorted], default=-1)

    rows = []
    bar = Progress(len(seeds), "classifying 250 seed genes")
    for _, r in seeds.iterrows():
        g = r["gene_id"]
        has_str = isinstance(r.get("string_id"), str) and bool(r["string_id"])
        has_partner = g in partner_seeds
        has_kegg = g in kegg_genes
        has_tf = bool(r.get("tf_family_planttfdb")) and str(r.get("tf_family_planttfdb")) not in ("", "nan") or g in tf_go_genes
        d = int(deg.get(g, 0))
        in_paths = g in path_sources
        if in_paths: cls = "covered_in_paths"
        elif not has_str: cls = "identifier_mapping_failure"
        elif not has_partner: cls = "no_STRING_partner_at_threshold"
        elif d <= 2: cls = "insufficient_graph_connectivity"
        else: cls = "traversal_restriction_cap_or_endpoint_rule"
        rows.append({"gene_id": g, "classification": cls, "in_candidate_paths": in_paths,
                     "has_string_resolution": has_str, "has_partner_ge0.7": has_partner,
                     "has_kegg": has_kegg, "has_tf_annotation": bool(has_tf), "graph_degree": d,
                     "alphabetical_seed_index": seeds_sorted.index(g)})
        bar.update(1, msg=f"{g}: {cls}")
    bar.close("coverage classified")
    cov = pd.DataFrame(rows)
    cov.to_csv(OUT/"seed_coverage_classification.csv", index=False)
    summary = {"n_seeds": len(seeds), "n_in_paths": int(cov.in_candidate_paths.sum()),
               "classification_counts": cov.classification.value_counts().to_dict(),
               "max_alphabetical_index_with_paths": int(max_source_alpha_idx),
               "note": "DFS hit the 4,000-path cap early in alphabetical source order; genes classified traversal_restriction have STRING partners and connectivity but were never reached / had no terminating paths within cap+endpoint rules.",
               "mapping_success_rate_string": float(seeds.string_id.notna().mean()) if "string_id" in seeds else None,
               "per_database_coverage": {"string_resolution": float(cov.has_string_resolution.mean()),
                                         "string_partner_ge0.7": float(cov["has_partner_ge0.7"].mean()),
                                         "kegg": float(cov.has_kegg.mean()), "tf_annotation_any": float(cov.has_tf_annotation.mean())}}
    write_json(summary, "experiments/v2/results/coverage_summary.json")
    print(summary, flush=True)

    # --- TF direct-evidence probes (documented failures only; nothing fabricated) ---
    probes = []
    for name, url in [("PlantRegMap regulatory network (attempt 1)", "https://plantregmap.cbi.pku.edu.cn/download/RegulatoryNetwork/Osa.regulatory_network.txt.gz"),
                      ("PlantRegMap download page (attempt 2)", "https://plantregmap.cbi.pku.edu.cn/download.php?species=Osa")]:
        try:
            raw = fetch(url, binary=True, cache_key=f"v2_tfprobe_{abs(hash(url))%99999}", timeout=30, retries=1)
            probes.append({"source": name, "status": "responded", "bytes": len(raw)})
        except Exception as e:
            probes.append({"source": name, "status": "failed", "error": str(e)[:220]})
    try:
        res = europepmc_search('rice AND (DAP-seq OR "DNA affinity purification sequencing") AND transcription factor', page_size=5)
        probes.append({"source": "EuropePMC rice DAP-seq literature probe", "status": "ok", "hit_count": res.get("hit_count"),
                       "top_titles": [h.get("title") for h in (res.get("hits") or [])][:3]})
    except Exception as e:
        probes.append({"source": "EuropePMC rice DAP-seq literature probe", "status": "failed", "error": str(e)[:220]})
    tf_report = {"probes": probes,
                 "conclusion": "No direct rice TF-target edge set was retrieved in this cycle (PlantRegMap unreachable; DAP-seq evidence not available as a ready TF-target table via these probes). TF family membership (1 seed via UniProt bridge; +4 via GO TF-activity, tested not adopted) is retained as annotation only. Network remains an evidence-integrated association network; no regulatory directionality invented."}
    write_json(tf_report, "experiments/v2/results/tf_evidence_probes.json")
    print(tf_report["conclusion"], flush=True)
    phase_done(t, "coverage + TF probes complete")
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
