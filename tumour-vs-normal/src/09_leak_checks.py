"""Try to catch cheating: with shuffled labels the model should learn nothing. Training data only.

Run from the project folder. `--self-test` checks the method on made-up data.
"""
import sys

import joblib
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression

from evaluate import cross_validate, load

REPEATS = 10


def shuffled_scores(model, X, y, groups, repeats, first=0):
    rows = []
    for seed in range(first, first + repeats):
        shuffled = np.random.default_rng(seed).permutation(y)
        folds = cross_validate(model, X, shuffled, groups)[1]
        rows.append({"shuffle": seed, "pr_auc": folds.mean()})
        print(f"shuffle {seed}: PR-AUC {folds.mean():.3f}", flush=True)
    return pd.DataFrame(rows)


def self_test():
    y = np.r_[np.zeros(180), np.ones(20)].astype(int)
    X, groups = pd.DataFrame({"f": y.astype(float)}), np.arange(200).astype(str)
    assert cross_validate(LogisticRegression(), X, y, groups)[1].mean() == 1
    assert shuffled_scores(LogisticRegression(), X, y, groups, 5)["pr_auc"].mean() < 0.25
    print("self-test passed")


def main():
    split = pd.read_csv("results/split.tsv", sep="\t")
    overlap = set(split.loc[split["set"] == "train", "patient_id"]) & set(
        split.loc[split["set"] == "test", "patient_id"])
    print(f"patients in both train and test: {len(overlap)}; listed twice: {split['patient_id'].duplicated().sum()}")
    samples, counts, y = load("train")
    model = joblib.load("results/model.joblib")["model"]
    extra = "--extra" in sys.argv  # 50 more shuffles, with new seeds
    table = shuffled_scores(model, counts, y, samples["patient_id"].to_numpy(),
                            50 if extra else REPEATS, REPEATS if extra else 0)
    table.to_csv("results/shuffled_extra.tsv" if extra else "results/shuffled.tsv", sep="\t", index=False)
    print(f"runs: {len(table)}; at 0.207 or higher: {(table['pr_auc'].round(3) >= 0.207).sum()}")
    print(f"shuffled PR-AUC: mean {table['pr_auc'].mean():.3f}, range "
          f"{table['pr_auc'].min():.3f} to {table['pr_auc'].max():.3f}; "
          f"share of normals {y.mean():.3f}")


if __name__ == "__main__":
    self_test() if "--self-test" in sys.argv else main()
