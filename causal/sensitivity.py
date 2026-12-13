"""Causal sensitivity: edge stability across alpha levels (uses discovery.py)."""
from causal.discovery import pc_skeleton

def alpha_sensitivity(X_resid, genes, alphas=(0.001, 0.01, 0.05)):
    rows = []
    for a in alphas:
        edges, _ = pc_skeleton(X_resid, alpha=a)
        for i, j in edges:
            rows.append({"alpha": a, "gene_a": genes[i], "gene_b": genes[j],
                         "orientation": "undirected_equivalence_class"})
    return rows
