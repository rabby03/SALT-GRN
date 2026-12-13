"""Sklearn baselines on path features (PU task: experimentally-supported=1 vs unlabeled=0)."""
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import RandomForestClassifier, HistGradientBoostingClassifier
from sklearn.neural_network import MLPClassifier
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline

def make_baselines(seed=42):
    models = {
        "logistic_regression": make_pipeline(StandardScaler(), LogisticRegression(max_iter=1000, random_state=seed)),
        "random_forest": RandomForestClassifier(n_estimators=300, random_state=seed, n_jobs=-1, class_weight="balanced_subsample"),
        "hist_gradient_boosting": HistGradientBoostingClassifier(random_state=seed),
        "mlp": make_pipeline(StandardScaler(), MLPClassifier(hidden_layer_sizes=(128, 64), max_iter=300, random_state=seed)),
    }
    try:
        from xgboost import XGBClassifier
        models["xgboost"] = XGBClassifier(n_estimators=200, max_depth=4, learning_rate=0.08, subsample=0.9, eval_metric="logloss", random_state=seed)
    except Exception:
        pass  # recorded by caller via model list actually trained
    return models
