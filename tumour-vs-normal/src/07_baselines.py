"""Simple methods that a real model has to beat. Training data only.

Run from the project folder. `--self-test` checks the scoring on made-up data.
"""
import sys
from importlib import import_module

import numpy as np
import pandas as pd
from sklearn.dummy import DummyClassifier
from sklearn.feature_selection import SelectKBest, f_classif
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

from evaluate import best_threshold, cross_validate, load, measures
from preprocess import make_preprocessor, shared_gene_ids

FEW_GENES = 10  # fixed before seeing any result


def logistic():
    return LogisticRegression(class_weight="balanced", max_iter=5000)


def cell_mix_table(counts):
    batch = import_module("05_batch_cellmix")
    genes = pd.read_csv("results/genes.tsv", sep="\t")
    return batch.cell_scores(batch.log_cpm(counts), genes)


def baselines(counts):
    """Name -> (model, the table it learns from)."""
    return {
        "always tumour": (DummyClassifier(strategy="most_frequent"), counts.iloc[:, :1]),
        "cell mix only": (make_pipeline(StandardScaler(), logistic()), cell_mix_table(counts)),
        f"{FEW_GENES} genes": (make_pipeline(make_preprocessor(shared_gene_ids(counts.columns)),
                                             SelectKBest(f_classif, k=FEW_GENES), logistic()), counts),
    }


def self_test():
    y = np.array([0, 0, 0, 1, 1])
    scores = np.array([0.1, 0.2, 0.3, 0.8, 0.9])
    cut = best_threshold(y, scores)
    assert 0.3 < cut < 0.8
    result = measures(y, scores, cut)
    assert result["sensitivity"] == result["specificity"] == result["pr_auc"] == 1
    always = measures(y, np.zeros(5), 0.5)
    assert always["sensitivity"] == 1 and always["specificity"] == 0 and always["pr_auc"] == 0.4
    x = pd.DataFrame({"f": np.r_[np.zeros(40), np.ones(10)]})
    labels, groups = np.r_[np.zeros(40), np.ones(10)].astype(int), np.arange(50).astype(str)
    assert cross_validate(logistic(), x, labels, groups)[1].min() == 1
    print("self-test passed")


def main():
    samples, counts, y = load("train")
    groups = samples["patient_id"].to_numpy()
    rows = []
    for name, (model, table) in baselines(counts).items():
        scores, folds = cross_validate(model, table, y, groups)
        cut = 0.5 if name == "always tumour" else best_threshold(y, scores)
        rows.append({"model": name, **measures(y, scores, cut), "pr_auc": folds.mean(),
                     "pr_auc_sd": folds.std(ddof=1), "threshold": cut})
    table = pd.DataFrame(rows)
    table.to_csv("results/baselines.tsv", sep="\t", index=False)
    print(f"training: {(y == 0).sum()} tumours, {y.sum()} normals")
    print(table.round(3).to_string(index=False))


if __name__ == "__main__":
    self_test() if "--self-test" in sys.argv else main()
