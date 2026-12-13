"""Pathway/GO annotation + enrichment.

KEGG (osa): gene links use NCBI GeneIDs (O. sativa japonica, taxid 39947).
We map our LOC_Os* symbols to GeneIDs via NCBI eutils (batched, cached) -
only verified mappings produce pathway edges.
GO: QuickGO annotation search by UniProtKB accession (accessions from STRING
resolution). Per-source/source-item failures recorded, pipeline continues.
Enrichment background = measured genes that have at least one annotation
in that source (documented; avoids inflating with unannotated genes).
"""
import hashlib, json
import numpy as np
import pandas as pd
from scipy.stats import hypergeom
from utils import fetch, bh_fdr, now_iso, setup_logger, Progress
log = setup_logger("pathway")

def kegg_pathways():
    txt = fetch("https://rest.kegg.jp/list/pathway/osa", cache_key="kegg_osa_pathways")
    names = {}
    for line in txt.splitlines():
        if "\t" in line:
            a, b = line.split("\t", 1); names[a.strip()] = b.strip()
    txt2 = fetch("https://rest.kegg.jp/link/pathway/osa", cache_key="kegg_osa_gene_pathway")
    rows = []
    for line in txt2.splitlines():
        parts = line.split("\t")
        if len(parts) == 2:
            gene = parts[0].replace("osa:", "").strip()
            pw = parts[1].replace("path:", "").strip()
            rows.append({"ncbi_gene_id": gene, "pathway_id": pw,
                         "pathway_name": names.get(pw, pw), "database": "KEGG",
                         "evidence_code": "KEGG_orthology_annotation", "retrieval_timestamp": now_iso()})
    return pd.DataFrame(rows)

def _osnpb_alias(msu):
    """MSU locus Os01g0532600 -> NCBI/OSNPB alias OSNPB_010532600 (verified vs NCBI Gene)."""
    if len(msu) >= 5 and msu[0:2] == "Os":
        return "OSNPB_" + msu[2:4] + msu[5:]
    return msu

def map_symbols_to_geneids(symbols, taxid=39947):
    """Map MSU loci (Os01g0532600) -> NCBI GeneID via OSNPB aliases in NCBI Gene.
    Verified: 7/8 sampled seed genes mapped; direct [Gene Name]/plain-symbol
    searches for MSU and LOC_ forms returned 0 hits (2026-12-13)."""
    out = {}
    syms = list(symbols)
    alias_of = {s_: _osnpb_alias(s_) for s_ in syms}
    for i in range(0, len(syms), 40):
        chunk = syms[i:i+40]
        term = " OR ".join(f"{alias_of[s_]}" for s_ in chunk) + f" AND txid{taxid}[Organism]"
        try:
            txt = fetch("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi",
                        params={"db": "gene", "term": term, "retmode": "json", "retmax": 500},
                        cache_key=f"gene_alias_map_{i}_{hashlib.sha256(term.encode()).hexdigest()[:12]}")
            ids = json.loads(txt)["esearchresult"]["idlist"]
        except Exception as e:
            log.warning("gene alias mapping chunk failed: %s", e); continue
        if not ids: continue
        try:
            summ = fetch("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi",
                         params={"db": "gene", "id": ",".join(ids), "retmode": "json"},
                         cache_key=f"gene_alias_summ_{i}_{hashlib.sha256(','.join(ids).encode()).hexdigest()[:12]}")
            d = json.loads(summ)["result"]
            alias2sym = {alias_of[s_]: s_ for s_ in chunk}
            for gid in ids:
                r = d.get(gid, {})
                aliases = str(r.get("otheraliases", ""))
                for al, sym in alias2sym.items():
                    if al in aliases:
                        out[sym] = gid
        except Exception as e:
            log.warning("gene alias summary failed: %s", e)
    return out

def uniprot_to_geneids(accessions):
    """Batch UniProt accession -> NCBI GeneID via UniProt xref (GeneID). Returns dict."""
    out = {}
    accs = [a for a in accessions if a]
    for i in range(0, len(accs), 50):
        chunk = accs[i:i+50]
        q = " OR ".join(f"accession:{a}" for a in chunk)
        try:
            txt = fetch("https://rest.uniprot.org/uniprotkb/stream",
                        params={"query": q, "fields": "accession,xref_geneid", "format": "tsv"},
                        cache_key=f"uniprot_geneid_{hashlib.sha256(q.encode()).hexdigest()[:12]}", timeout=60)
        except Exception as e:
            log.warning("UniProt batch failed chunk %d: %s", i, e); continue
        for line in txt.splitlines()[1:]:
            parts = line.split("\t")
            if len(parts) >= 2 and parts[1].strip().strip(";"):
                out[parts[0].strip()] = parts[1].strip().strip(";")
    return out

def quickgo_annotations(uniprot_accessions):
    """GO annotations via QuickGO. Correct API: geneProductId=UniProtKB:<acc>, JSON response.
    (The xrefs= parameter is silently ignored by the API - verified 2026-12-13.)"""
    rows, errors = [], []
    accs = list(uniprot_accessions)
    bar = Progress(len(accs), "QuickGO annotation lookup")
    for acc in accs:
        if not acc or acc == "nan": continue
        try:
            txt = fetch("https://www.ebi.ac.uk/QuickGO/services/annotation/search",
                        params={"geneProductId": f"UniProtKB:{acc}", "pageSize": 500},
                        cache_key=f"quickgo2_{acc}")
            d = json.loads(txt)
            for r in d.get("results", []):
                rows.append({"uniprot": acc, "go_id": r.get("goId", ""), "go_aspect": r.get("goAspect", ""),
                             "go_term": r.get("goName") or "", "evidence_code": r.get("goEvidence", ""),
                             "assigned_by": r.get("assignedBy", ""), "database": "GO (QuickGO)",
                             "retrieval_timestamp": now_iso()})
        except Exception as e:
            errors.append({"uniprot": acc, "error": str(e)[:200]})
        bar.update(1, msg=f"{acc}: GO rows so far={len(rows)}")
    bar.close(f"{len(rows)} GO annotations, {len(errors)} failed lookups")
    return pd.DataFrame(rows), errors

def enrich(annotations, gene_col, term_col, seed_genes, background_genes, min_term_size=5, max_term_size=500):
    seeds = set(seed_genes) & set(background_genes)
    bg = set(background_genes)
    N = len(bg)
    rows = []
    if annotations.empty: return pd.DataFrame(rows)
    for term, sub in annotations.groupby(term_col):
        members = set(sub[gene_col]) & bg
        k = len(members & seeds)
        if len(members) < min_term_size or len(members) > max_term_size or k == 0: continue
        p = hypergeom.sf(k - 1, N, len(members), len(seeds))
        rows.append({"term": term, "n_in_background": len(members), "n_seed_overlap": k,
                     "seed_genes_overlap": ";".join(sorted(members & seeds)), "p_value": float(p)})
    df = pd.DataFrame(rows)
    if not df.empty:
        df["adj_p_value"] = bh_fdr(df["p_value"].values)
        df = df.sort_values("adj_p_value")
    return df
