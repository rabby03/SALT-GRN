"""Save/load path-level dataset (.pt) with feature names + PU labels."""
import torch

def save_dataset(X, y, feature_names, path_ids, path):
    torch.save({"X": X, "y": y, "feature_names": feature_names, "path_ids": path_ids}, path)

def load_dataset(path):
    return torch.load(path, weights_only=False)
