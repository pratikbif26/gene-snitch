"""Turn raw counts into model-ready numbers, as one scikit-learn Pipeline.

Run from the project folder. `--self-test` checks that test data cannot change anything learned.
"""
import gzip
import re
import sys

import numpy as np
import pandas as pd
from sklearn.base import BaseEstimator, TransformerMixin
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import FunctionTransformer, StandardScaler

ANNOTATION = "data/tables/recount3_G026.gtf.gz"


def bare_id(gene_id):
    return gene_id.split(".")[0]


def shared_gene_ids(our_ids, annotation=ANNOTATION):
    """Our gene IDs that also exist in the validation study's gene list. Names only."""
    with gzip.open(annotation, "rt") as handle:
        theirs = {bare_id(m.group(1)) for line in handle
                  if (m := re.search(r'gene_id "([^"]+)"', line)) and "_PAR_Y" not in m.group(1)}
    shared = [g for g in our_ids if "_PAR_Y" not in g and bare_id(g) in theirs]
    assert len({bare_id(g) for g in shared}) == len(shared), "duplicate gene IDs"
    return shared


def log_cpm(counts, gene_ids):
    """Counts per million over the shared genes, then log2. Uses one sample at a time."""
    values = counts[gene_ids].to_numpy(dtype=np.float32)
    return np.log2(values / values.sum(axis=1, keepdims=True) * 1e6 + 1)


class LowGeneFilter(TransformerMixin, BaseEstimator):
    """Keep genes with CPM >= 1 in at least 10% of the training samples (decision D4)."""

    def fit(self, X, y=None):
        # log2(CPM + 1) >= 1 is the same as CPM >= 1.
        self.keep_ = (X >= 1).mean(axis=0) >= 0.10
        return self

    def transform(self, X):
        return X[:, self.keep_]


def make_preprocessor(gene_ids):
    return Pipeline([
        ("cpm", FunctionTransformer(log_cpm, kw_args={"gene_ids": gene_ids})),
        ("filter", LowGeneFilter()),
        ("scale", StandardScaler()),
    ])


def self_test():
    train = pd.DataFrame({"a": [10, 20, 30], "b": [90, 80, 70], "c": [0, 0, 0], "other": [5, 5, 5]})
    pipe = make_preprocessor(["a", "b", "c"]).fit(train)
    assert pipe["filter"].keep_.tolist() == [True, True, False]
    mean = pipe["scale"].mean_.copy()
    pipe.transform(pd.DataFrame({"a": [1], "b": [1], "c": [10**6], "other": [0]}))
    assert np.array_equal(mean, pipe["scale"].mean_) and pipe["filter"].keep_.sum() == 2
    assert np.allclose(pipe.transform(train).mean(axis=0), 0, atol=1e-5)
    print("self-test passed")


def main():
    split = pd.read_csv("results/split.tsv", sep="\t")
    samples = pd.read_csv("results/samples.tsv", sep="\t").merge(split, on="patient_id")
    train = samples.loc[samples["set"] == "train", "file_id"]
    counts = pd.read_parquet("results/clean_counts.parquet").loc[train]
    shared = shared_gene_ids(counts.columns)
    out = make_preprocessor(shared).fit_transform(counts)
    print(f"genes: {counts.shape[1]:,} in our data, {len(shared):,} shared with validation, "
          f"{out.shape[1]:,} kept after the low-activity filter")
    print(f"training table: {out.shape[0]} x {out.shape[1]:,}; missing values: {np.isnan(out).sum()}")


if __name__ == "__main__":
    self_test() if "--self-test" in sys.argv else main()
