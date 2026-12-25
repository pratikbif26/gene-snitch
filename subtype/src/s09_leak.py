"""Step 9A: shuffle the labels and retrain. Good scores on random labels would reveal a leak."""
import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from sklearn.base import clone
from sklearn.metrics import average_precision_score

from common import RECEPTORS, folds, load_train
from s08_train import candidates, rare_column

SHUFFLES, LIMIT = 20, 0.05


def one_shuffle(model, X, rare, patients, seed):
    shuffled = np.random.default_rng(seed).permutation(rare)
    ap, nonzero = [], 0
    for train, held in folds(shuffled):
        assert not set(patients[train]) & set(patients[held]), "patient on both sides"
        fitted = clone(model).fit(X.iloc[train], shuffled[train])
        nonzero += bool(np.any(fitted[-1].coef_ != 0))
        ap.append(average_precision_score(shuffled[held], fitted.predict_proba(X.iloc[held])[:, rare_column(fitted)]))
    return np.mean(ap), nonzero


def main():
    models = {c: m for name, c, m in candidates() if name == "LASSO"}
    info = pd.read_csv("results/samples_labels.tsv", sep="\t")
    assert not set(info.loc[info["set"] == "train", "patient_id"]) & set(info.loc[info["set"] == "test", "patient_id"])
    rows = []
    for check, c in [("main", 0.01), ("extra", 0.1)]:
        for r in RECEPTORS:
            X, rare, patients = load_train(r)
            out = Parallel(n_jobs=4)(delayed(one_shuffle)(models[c], X, rare, patients, seed)
                                     for seed in range(SHUFFLES))
            ap = np.array([a for a, _ in out])
            rows.append({"check": check, "C": c, "receptor": r, "rare_share": rare.mean(), "mean_pr_auc": ap.mean(),
                         "min": ap.min(), "max": ap.max(), "limit": rare.mean() + LIMIT,
                         "passed": bool(ap.mean() <= rare.mean() + LIMIT),
                         "fits_with_weights": sum(n for _, n in out), "fits": 5 * SHUFFLES})
            print(rows[-1], flush=True)
    table = pd.DataFrame(rows)
    table.to_csv("results/shuffled.tsv", sep="\t", index=False)
    print(table.round(3).to_string(index=False))
    print("ALL PASSED" if table["passed"].all() else "FAILED")


if __name__ == "__main__":
    main()
