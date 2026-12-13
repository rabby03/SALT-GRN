"""Gene-disjoint splits: source genes in test never appear in train.
Also dataset-disjoint is n/a with one primary dataset (documented limitation)."""
import numpy as np
from sklearn.model_selection import GroupShuffleSplit

def gene_disjoint_split(source_genes, y, test_size=0.25, seed=42):
    groups = np.array(source_genes)
    gss = GroupShuffleSplit(n_splits=1, test_size=test_size, random_state=seed)
    tr, te = next(gss.split(np.zeros(len(y)), y, groups))
    overlap = set(groups[tr]) & set(groups[te])
    assert not overlap, "gene leakage in split!"
    return tr, te
