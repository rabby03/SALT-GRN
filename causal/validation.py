"""Causal validation helpers: permutation (shuffle samples) negative control.
If PC skeleton on permuted data yields similar edge density, real edges are not trusted."""
import numpy as np
from causal.discovery import pc_skeleton

def permutation_control(X_resid, alpha=0.01, reps=5, seed=1):
    rng = np.random.default_rng(seed)
    real, _ = pc_skeleton(X_resid, alpha=alpha)
    perm_counts = []
    for _ in range(reps):
        Xp = X_resid.copy()
        for j in range(Xp.shape[1]):
            Xp[:, j] = rng.permutation(Xp[:, j])
        e, _ = pc_skeleton(Xp, alpha=alpha)
        perm_counts.append(len(e))
    return {"real_n_edges": len(real), "permuted_n_edges_mean": float(np.mean(perm_counts)) if perm_counts else None,
            "interpretation": "compare densities; small-n PC edges remain hypotheses regardless"}
