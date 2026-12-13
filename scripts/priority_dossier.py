"""Experimental follow-up prioritization dossier for 3 priority genes:
Os01g0642200 + Os02g0612900 (cross-dataset replicated, novelty D->independent support)
+ Os01g0759200/CIPK30 (literature positive control, novelty A).
Synthesizes ONLY existing pipeline outputs - no new claims invented.
"""
import sys, json
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import pandas as pd
from utils import ROOT, phase, phase_done

GENES = ["Os01g0642200", "Os02g0612900", "Os01g0759200"]

def main():
    t = phase("Priority dossier | Os01g0642200, Os02g0612900, CIPK30(Os01g0759200)")
    de1 = pd.read_csv(ROOT/"data/processed/differential_expression.csv")
    de2 = pd.read_csv(ROOT/"reports/tables/gse331250_differential_expression.csv")
    gm = pd.read_csv(ROOT/"data/processed/gene_metadata.csv").set_index("gene_id")
    si = pd.read_csv(ROOT/"data/processed/string_interactions.csv")
    kegg = pd.read_csv(ROOT/"data/processed/pathway_annotations.csv") if (ROOT/"data/processed/pathway_annotations.csv").exists() else pd.DataFrame()
    go = pd.read_csv(ROOT/"data/processed/go_annotations.csv") if (ROOT/"data/processed/go_annotations.csv").exists() else pd.DataFrame()
    nov = pd.read_csv(ROOT/"reports/candidate_regulators/novelty_assessment.csv").set_index("gene_id")
    regs = pd.read_csv(ROOT/"reports/candidate_regulators/candidate_master_regulators.csv").set_index("gene_id")
    rep = pd.read_csv(ROOT/"reports/tables/top_regulator_gse331250_replication.csv").set_index("gene_id")
    causal = pd.read_csv(ROOT/"reports/tables/causal_hypotheses.csv")
    paths = json.loads((ROOT/"data/processed/candidate_paths.json").read_text())
    rank = pd.read_csv(ROOT/"reports/candidate_regulators/candidate_path_ranking.csv")

    acc2gene = {}
    if "string_id" in gm.columns:
        for g, r in gm.iterrows():
            if isinstance(r.get("string_id"), str) and r["string_id"]:
                acc2gene[r["string_id"].split(".")[-1]] = g

    L = ["# Experimental Follow-up Prioritization Dossier\n",
         "Priority candidates selected by: (i) cross-dataset DE replication in independent GSE331250, (ii) regulator score, (iii) novelty class. CIPK30 included as literature positive control. All statements trace to pipeline outputs listed per section; no new experimental results are claimed.\n"]
    for g in GENES:
        L.append(f"\n## {g}\n")
        if g in gm.index:
            r = gm.loc[g]
            _tf = r.get('tf_family_planttfdb', '')
            _tf = _tf if isinstance(_tf, str) and _tf.strip() else 'not annotated (PlantTFDB bridge)'
            L.append(f"- **Identity:** STRING {r.get('string_id','')}, preferred name {r.get('preferred_name','')}, chromosome {r.get('chromosome','')}, TF family (PlantTFDB bridge): {_tf}\n")
        if g in regs.index:
            r = regs.loc[g]
            L.append(f"- **Regulator rank:** {int(r['rank'])} (score {r['regulator_score']:.2f}); candidate paths {int(r['n_candidate_paths'])}; experimental path support: {bool(r['has_experimental_path'])}; cross-genotype DE consistency (GSE79043): {r['cross_genotype_consistency']:.2f}\n")
        if g in nov.index:
            r = nov.loc[g]
            L.append(f"- **Novelty class:** {r['novelty_class']}; Europe PMC salt-lit hits: {int(r['literature_salt_hit_count'])}; top refs: {str(r.get('top_references',''))[:300]}\n")
        if g in rep.index:
            r = rep.loc[g]
            L.append(f"- **GSE331250 replication:** {int(r['n_genotypes_replicated'])} genotype(s) at FDR<0.05 concordant ({r.get('replicated_genotypes','')}), direction-concordant {int(r['direction_concordant_genotypes'])}/4\n")
        # DE tables
        L.append("\n**GSE79043 DE (salt vs control):**\n")
        sub = de1[(de1.gene_id == g) & (de1.comparison.str.contains("salt_vs_control"))]
        for _, r in sub.iterrows():
            L.append(f"- {r['comparison']}: log2fc={r['log2fc']:.2f}, FDR={r['adj_p_value']:.2e}\n")
        L.append("\n**GSE331250 DE (independent):**\n")
        sub2 = de2[de2.gene_id == g]
        for _, r in sub2.iterrows():
            L.append(f"- {r['genotype']}: log2fc={r['log2fc']:.2f}, FDR={r['adj_p_value']:.2e}\n")
        # STRING partners
        acc = str(gm.loc[g, "string_id"]).split(".")[-1] if g in gm.index and isinstance(gm.loc[g].get("string_id"), str) else None
        L.append("\n**STRING interactions (this gene's protein):**\n")
        if acc:
            s = si[(si.string_id_a.str.endswith(acc)) | (si.string_id_b.str.endswith(acc))].sort_values("score", ascending=False)
            for _, r in s.head(10).iterrows():
                partner = r["string_id_b"] if r["string_id_a"].endswith(acc) else r["string_id_a"]
                pname = r["preferred_name_b"] if r["string_id_a"].endswith(acc) else r["preferred_name_a"]
                L.append(f"- {partner} ({pname}): score={r['score']:.2f}, experimental={r['experimental']}, database={r['database']}, coexpr={r['coexpression']}, textmining={r['textmining']}\n")
            if not len(s): L.append("- none >=0.70\n")
        # KEGG / GO
        if len(kegg) and "gene_id" in kegg.columns:
            ks = sorted(kegg.loc[kegg.gene_id == g, "pathway_name"].dropna().unique()) if (kegg.gene_id == g).any() else []
            if ks: L.append(f"\n**KEGG pathways:** {'; '.join(ks)}\n")
        if len(go) and acc:
            gs = go[go.uniprot == acc]
            if len(gs):
                terms = sorted(set(gs.go_id.astype(str)))
                L.append(f"\n**GO terms (QuickGO, n={len(gs)}):** {'; '.join(terms[:15])}\n")
        # causal
        cc = causal[(causal.gene_a == g) | (causal.gene_b == g)]
        if len(cc):
            L.append("\n**Causal-screen edges (hypotheses only, undirected):**\n")
            for _, r in cc.iterrows():
                L.append(f"- {r['gene_a']} — {r['gene_b']} (bootstrap freq {r['bootstrap_freq']:.2f})\n")
        # top paths from this source
        tp = rank[rank.source_gene == g].head(5)
        if len(tp):
            L.append("\n**Top model-ranked paths from this gene:**\n")
            for _, r in tp.iterrows():
                L.append(f"- {r['path_id']}: {r['path']} [{r['evidence_category']}] score={r['model_score']:.3f}\n")
        # suggested experiments (generic, grounded in design of source datasets)
        L.append("\n**Suggested experimental follow-up (design only, no results claimed):**\n")
        L.append("1. qRT-PCR confirmation of salt response (0/120 mM NaCl, 0/6/24/48 h) in Pokkali + Nipponbare (and BRRI dhan29 if available), whole seedling/root/shoot separately.\n")
        L.append("2. Na⁺/K⁺ content phenotyping (shoot/root ICP-OES or flame photometry) under the same regime.\n")
        L.append("3. Genetic perturbation (CRISPR knockout and/or overexpression in Nipponbare background) followed by salt-survival, biomass and ion-homeostasis assays vs empty-vector control.\n")
        L.append("4. If STRING experimental partners exist, co-IP/Y2H validation of the top experimental partner interaction.\n")
    L.append("\n## Prioritization rationale (summary)\n")
    L.append("- **Os01g0642200 & Os02g0612900:** replicated at FDR in 3/4 independent genotypes with concordant direction; novelty-D (no salt literature hit) → now the highest-value *new* candidates; proceed to qPCR + perturbation.\n")
    L.append("- **CIPK30 (Os01g0759200):** novelty-A positive control (known salt-signaling literature, 2 Europe PMC hits); not FDR-replicated in GSE331250 — use as assay positive control, not as a novel claim.\n")
    L.append("- Deprioritize: Os01g0251000 (direction-discordant 0/4 in GSE331250); top model paths from Os01g0348600 (source gene itself non-replicating).\n")
    out = ROOT/"reports/candidate_regulators/priority_followup_dossier.md"
    out.write_text("".join(L))
    print(f"wrote {out}", flush=True)
    phase_done(t, "dossier complete")
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
