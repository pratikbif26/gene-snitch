"""Shared training-data loading and scoring. "Normal" is the class being found (y = 1)."""
import numpy as np
import pandas as pd
from sklearn.base import clone
from sklearn.metrics import average_precision_score, roc_curve
from sklearn.model_selection import StratifiedGroupKFold


def load(which):
    """Samples and raw counts for "train" or "test". Only step 10 may ask for "test"."""
    split = pd.read_csv("results/split.tsv", sep="\t")
    samples = pd.read_csv("results/samples.tsv", sep="\t").merge(split, on="patient_id")
    samples = samples[samples["set"] == which].reset_index(drop=True)
    counts = pd.read_parquet("results/clean_counts.parquet").loc[samples["file_id"]]
    y = (samples["label"] == "normal").astype(int).to_numpy()
    return samples, counts, y


def cross_validate(model, X, y, groups):
    """Each sample is scored by a model that never saw its patient.

    Returns (out-of-fold probability of normal, PR-AUC of each fold).
    """
    folds = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=42)
    scores, fold_scores = np.full(len(y), np.nan), []
    for train, held in folds.split(X, y, groups):
        assert not set(groups[train]) & set(groups[held]), "patient on both sides"
        fitted = clone(model).fit(X.iloc[train], y[train])
        scores[held] = fitted.predict_proba(X.iloc[held])[:, 1]
        fold_scores.append(average_precision_score(y[held], scores[held]))
    return scores, np.array(fold_scores)


def best_threshold(y, scores):
    """Cut-off with the highest average of sensitivity and specificity (decision D5)."""
    tumours_missed, normals_found, cuts = roc_curve(y, scores, drop_intermediate=False)
    best = int(np.argmax(normals_found - tumours_missed))
    # Halfway to the next lower score, so the cut does not sit on a sample.
    below = cuts[best + 1] if best + 1 < len(cuts) else cuts[best]
    return float((cuts[best] + below) / 2)


def measures(y, scores, threshold):
    called_normal = scores >= threshold
    return {"sensitivity": float((~called_normal[y == 0]).mean()),
            "specificity": float(called_normal[y == 1].mean()),
            "pr_auc": float(average_precision_score(y, scores)),
            "tumours_missed": int(called_normal[y == 0].sum()),
            "normals_missed": int((~called_normal[y == 1]).sum())}
