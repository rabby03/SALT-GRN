import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import numpy as np
import pandas as pd

def test_title_parsing():
    from preprocessing.metadata import parse_sample_title
    p = parse_sample_title("BRRI dhan29-120mM_rep2")
    assert p["genotype"] == "BRRI dhan29" and p["salt_conc_mM"] == 120 and p["replicate"] == 2
    p2 = parse_sample_title("Pokkali-0mM_rep1")
    assert p2["treatment"] if "treatment" in p2 else True
    assert p2["salt_conc_mM"] == 0

def test_bh():
    from utils import bh_fdr
    q = bh_fdr([0.01, 0.04, 0.03, 0.005])
    assert len(q) == 4 and q.min() <= 0.04

def test_path_validation():
    from paths.path_validation import validate_paths
    good = [{"path_id": "P0", "nodes": ["A", "B", "C"], "length": 2}]
    bad = [{"path_id": "P1", "nodes": ["A", "B", "A"], "length": 2}]
    assert validate_paths(good)["valid"] is True
    assert validate_paths(bad)["valid"] is False

def test_gene_disjoint_split():
    from training.splits import gene_disjoint_split
    genes = ["G1"] * 10 + ["G2"] * 10 + ["G3"] * 10 + ["G4"] * 10
    y = np.array([0, 1] * 20)
    tr, te = gene_disjoint_split(genes, y, test_size=0.25, seed=1)
    assert not (set(np.array(genes)[tr]) & set(np.array(genes)[te]))

def test_pc_skeleton_recovers_chain():
    from causal.discovery import pc_skeleton
    rng = np.random.default_rng(0)
    n = 200
    x = rng.normal(size=n); yv = x + rng.normal(scale=0.3, size=n); z = yv + rng.normal(scale=0.3, size=n)
    X = np.column_stack([x, yv, z])
    edges, _ = pc_skeleton(X, alpha=0.01)
    assert (0, 1) in edges and (1, 2) in edges

def test_model_forward():
    import torch
    from models.model import PathGNN
    m = PathGNN(in_dim=6, hidden_dim=16, n_features=5, relation_names=["r1", "r2"], path_hidden=16)
    x = torch.randn(10, 6); nt = torch.zeros(10, dtype=torch.long)
    ei = torch.tensor([[0, 1, 2], [1, 2, 3]]); et = torch.tensor([0, 1, 0])
    pidx = torch.tensor([[0, 1, 2, 0], [3, 2, 1, 0]]); pmask = torch.tensor([[1, 1, 1, 0], [1, 1, 1, 0]], dtype=torch.bool)
    pet = torch.zeros(2, 3, dtype=torch.long); pf = torch.randn(2, 5)
    logit, w, h = m(x, nt, ei, et, pidx, pmask, pet, pf)
    assert logit.shape == (2,) and h.shape == (10, 16)

def test_graph_no_coexpression_direction():
    from graph.build_graph import build
    G, nodes, edges = build(seed_genes=["Os01g0000001"], de_summary={},
                            tf_families=pd.DataFrame(columns=["gene_id", "tf_family"]),
                            string_inter=pd.DataFrame(), string_resolution=pd.DataFrame(columns=["gene_id", "string_id", "preferred_name"]),
                            kegg_seed=pd.DataFrame(),
                            sample_genotypes_meta=pd.DataFrame([{"genotype": "Pokkali", "origin": "", "is_bangladeshi_variety": False, "salt_tolerance_classification": "unknown"}]),
                            coexpr_edges=pd.DataFrame([{"gene_a": "Os01g0000001", "gene_b": "Os01g0000002", "corr": 0.9, "n": 48}]))
    ce = edges[edges.relationship_type == "coexpressed_with"]
    assert len(ce) == 1 and not bool(ce.iloc[0]["directed"])

def test_gnn_variant_flags_forward():
    import torch
    from models.model import PathGNN
    for kwargs in [dict(use_attention=False), dict(use_edge_confidence=True)]:
        m = PathGNN(in_dim=6, hidden_dim=16, n_features=5, relation_names=["protein_interacts_with", "coexpressed_with"], path_hidden=16, **kwargs)
        x = torch.randn(10, 6); nt = torch.zeros(10, dtype=torch.long)
        ei = torch.tensor([[0, 1, 2], [1, 2, 3]]); et = torch.tensor([0, 1, 0])
        pidx = torch.tensor([[0, 1, 2, 0], [3, 2, 1, 0]]); pmask = torch.tensor([[1, 1, 1, 0], [1, 1, 1, 0]], dtype=torch.bool)
        pet = torch.zeros(2, 3, dtype=torch.long); pf = torch.randn(2, 5)
        ew = torch.rand(3)
        logit, w, h = m(x, nt, ei, et, pidx, pmask, pet, pf, edge_weight=ew)
        assert logit.shape == (2,) and torch.isfinite(logit).all()
    # homogeneous: single relation, zeroed path edge types
    m = PathGNN(in_dim=6, hidden_dim=16, n_features=5, relation_names=["protein_interacts_with"], path_hidden=16)
    logit, w, h = m(torch.randn(10, 6), torch.zeros(10, dtype=torch.long), torch.tensor([[0,1],[1,2]]),
                    torch.tensor([0,0]), torch.tensor([[0,1,2,0]]), torch.tensor([[1,1,1,0]],dtype=torch.bool),
                    torch.zeros(2,3,dtype=torch.long), torch.randn(2,5))
    assert logit.shape == (2,)

def test_synthetic_dataset():
    p = Path(__file__).resolve().parent.parent / "data" / "synthetic" / "synthetic_expression.csv"
    assert p.exists(), "synthetic fixture missing (run scripts/make_synthetic.py)"
    df = pd.read_csv(p, index_col=0)
    assert df.shape[0] >= 20 and df.shape[1] >= 6
