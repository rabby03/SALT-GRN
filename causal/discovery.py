"""PC-style causal discovery (skeleton, Fisher-z partial correlation) on candidate
gene expression, with genotype/treatment effects regressed out first (residuals).
Assumptions (explicit): causal sufficiency within the measured set after residualization,
faithfulness, acyclicity, Gaussian-ish partial correlations. n=48, ~25 vars:
conditioning capped at 2. Output = undirected skeleton + bootstrap stability;
orientation is NOT claimed (equivalence class unresolved) except where v-structures
are unambiguous - we report none as confirmed. These are hypotheses, not causes.
"""
import itertools
import numpy as np
from scipy import stats
from utils import Progress

def _fisher_z_p(corr_partial, n, k):
    r = np.clip(corr_partial, -0.999, 0.999)
    z = 0.5 * np.log((1 + r) / (1 - r)) * np.sqrt(max(n - k - 3, 1))
    return 2 * stats.norm.sf(abs(z))

def _partial_corr(C, i, j, S):
    if not S:
        return C[i, j]
    idx = [i, j] + list(S)
    sub = C[np.ix_(idx, idx)]
    try:
        P = np.linalg.pinv(sub)
    except np.linalg.LinAlgError:
        return C[i, j]
    return -P[0, 1] / np.sqrt(max(P[0, 0] * P[1, 1], 1e-300))

def pc_skeleton(X, alpha=0.01, max_cond=2):
    n, p = X.shape
    C = np.corrcoef(X.T)
    adj = {i: set(j for j in range(p) if j != i) for i in range(p)}
    for level in range(0, max_cond + 1):
        changed = False
        for i in range(p):
            for j in list(adj[i]):
                if j not in adj[i]: continue
                neigh = list(adj[i] - {j})
                if len(neigh) < level: continue
                for S in itertools.combinations(neigh, level):
                    r = _partial_corr(C, i, j, S)
                    if _fisher_z_p(r, n, level) > alpha:
                        adj[i].discard(j); adj[j].discard(i); changed = True; break
        if not changed: break
    edges = sorted({tuple(sorted((i, j))) for i in range(p) for j in adj[i]})
    return edges, adj

def residualize(X, covariates):
    """Regress out covariate matrix (with intercept)."""
    D = np.column_stack([np.ones(len(X)), covariates])
    beta, *_ = np.linalg.lstsq(D, X, rcond=None)
    return X - D @ beta

def stability(X_resid, genes, alpha=0.01, reps=20, seed=42, frac=0.8):
    rng = np.random.default_rng(seed)
    n = X_resid.shape[0]
    counts = {}
    base_edges, _ = pc_skeleton(X_resid, alpha=alpha)
    bar = Progress(reps, "causal PC bootstrap stability")
    for r in range(reps):
        idx = rng.choice(n, size=int(n * frac), replace=False)
        e, _ = pc_skeleton(X_resid[idx], alpha=alpha)
        for pair in e:
            counts[pair] = counts.get(pair, 0) + 1
        bar.update(1, msg=f"rep {r + 1}: {len(e)} edges")
    bar.close(f"{len(counts)} distinct edges seen across reps")
    rows = []
    for (i, j), c in counts.items():
        rows.append({"gene_a": genes[i], "gene_b": genes[j], "bootstrap_freq": c / reps,
                     "in_full_skeleton": (i, j) in base_edges or (j, i) in base_edges,
                     "orientation": "undirected_equivalence_class",
                     "interpretation": "hypothesis_only_NOT_confirmed_causal"})
    return rows, base_edges
