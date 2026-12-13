"""Synthetic smoke-test fixture ONLY (never mixed with real results)."""
import numpy as np, pandas as pd
from pathlib import Path
rng = np.random.default_rng(7)
genes = [f"Os{i:02d}g{1000000+j*7:07d}" for i in range(1, 6) for j in range(8)]
samples = [f"SYN_{g}_{t}_{r}" for g in ["TOL", "SEN"] for t in ["ctrl", "salt"] for r in range(3)]
X = rng.normal(5, 1, size=(len(genes), len(samples)))
X[:6, 3:6] += 2.0  # salt genes in first genotype block (samples 3-5 are TOL salt)
X[:6, 9:12] += 1.0
out = Path(__file__).resolve().parent.parent / "data/synthetic"
out.mkdir(parents=True, exist_ok=True)
pd.DataFrame(X, index=genes, columns=samples).to_csv(out/"synthetic_expression.csv")
print("wrote", out/"synthetic_expression.csv", X.shape)
