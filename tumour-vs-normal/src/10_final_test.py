"""Score the frozen model and the baselines on the locked test patients, ONCE.

Run from the project folder. `--self-test` uses made-up data. `--rehearse` runs the whole
path on training samples and saves nothing. With no option it uses the test set.
"""
import sys
from importlib import import_module
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
from scipy.stats import binomtest
from sklearn.metrics import average_precision_score

from evaluate import load, measures

SCORES = Path("results/test_scores.tsv")
RESAMPLES = 2000


def patient_resamples(patients, n, seed=42):
    """Row numbers for n resamples that draw whole patients, with replacement."""
    rows = list(pd.Series(np.arange(len(patients))).groupby(np.asarray(patients)).indices.values())
    rng = np.random.default_rng(seed)
    for _ in range(n):
        yield np.concatenate([rows[i] for i in rng.integers(len(rows), size=len(rows))])


def score(y, scores, threshold, resamples):
    result = measures(y, scores, threshold)
    boot = []
    for pick in resamples:
        truth, p = y[pick], scores[pick]
        called = p >= threshold
        boot.append([(~called[truth == 0]).mean(), called[truth == 1].mean(),
                     average_precision_score(truth, p)])
    low, high = np.percentile(boot, [2.5, 97.5], axis=0)
    for i, name in enumerate(["sensitivity", "specificity", "pr_auc"]):
        result[f"{name}_low"], result[f"{name}_high"] = low[i], high[i]
    for name, total, missed in [("sensitivity", (y == 0).sum(), result["tumours_missed"]),
                                ("specificity", (y == 1).sum(), result["normals_missed"])]:
        exact = binomtest(int(total - missed), int(total)).proportion_ci(method="exact")
        result[f"{name}_exact_low"], result[f"{name}_exact_high"] = exact.low, exact.high
    return result


def self_test():
    y = np.array([0, 0, 0, 0, 1, 1])
    patients = ["a", "b", "c", "d", "a", "b"]
    draws = list(patient_resamples(patients, 200))
    for pick in draws:  # a patient's samples are drawn together
        assert (pick == 0).sum() == (pick == 4).sum()
    draws = [d for d in draws if y[d].any()]
    result = score(y, np.array([0.1, 0.2, 0.3, 0.9, 0.8, 0.95]), 0.5, draws)
    assert result["sensitivity"] == 0.75 and result["specificity"] == 1
    assert result["tumours_missed"] == 1 and result["normals_missed"] == 0
    assert result["sensitivity_low"] < 0.75 < result["sensitivity_high"]
    assert result["specificity_low"] == 1 and result["specificity_exact_low"] < 0.5
    print("self-test passed")


def main(which):
    if which == "test" and SCORES.exists():
        sys.exit(f"{SCORES} exists: the test set has already been used.")
    base = import_module("07_baselines")
    _, train_counts, train_y = load("train")
    samples, counts, y = load(which)
    if which == "test":
        assert (y == 0).sum() == 328 and y.sum() == 34, "unexpected test set size"

    saved = joblib.load("results/model.joblib")
    cuts = pd.read_csv("results/baselines.tsv", sep="\t").set_index("model")["threshold"]
    frozen = {"LASSO (final)": (saved["model"], counts, saved["threshold"])}
    held = base.baselines(counts)
    for name, (model, table) in base.baselines(train_counts).items():
        frozen[name] = (model.fit(table, train_y), held[name][1], cuts[name])

    draws = list(patient_resamples(samples["patient_id"], RESAMPLES if which == "test" else 20))
    predictions = samples[["file_id", "patient_id", "label"]].copy()
    rows = []
    for name, (model, table, cut) in frozen.items():
        predictions[name] = model.predict_proba(table)[:, 1]
        rows.append({"model": name, "threshold": cut,
                     **score(y, predictions[name].to_numpy(), cut, draws)})
    results = pd.DataFrame(rows)
    if which != "test":
        print(f"rehearsal ran: {len(results)} models, {results.shape[1]} columns, nothing saved")
        return
    results.to_csv(SCORES, sep="\t", index=False, mode="x")
    predictions.to_csv("results/test_predictions.tsv", sep="\t", index=False)
    print(f"test set: {(y == 0).sum()} tumours, {y.sum()} normals, {samples['patient_id'].nunique()} patients")
    for r in rows:
        print(f"\n{r['model']}: missed {r['tumours_missed']} tumours, {r['normals_missed']} normals")
        for m in ["sensitivity", "specificity", "pr_auc"]:
            exact = (f"  exact {r[m + '_exact_low']:.3f}-{r[m + '_exact_high']:.3f}"
                     if m != "pr_auc" else "")
            print(f"  {m:11s} {r[m]:.3f}  resampled {r[m + '_low']:.3f}-{r[m + '_high']:.3f}{exact}")


if __name__ == "__main__":
    if "--self-test" in sys.argv:
        self_test()
    else:
        main("train" if "--rehearse" in sys.argv else "test")
