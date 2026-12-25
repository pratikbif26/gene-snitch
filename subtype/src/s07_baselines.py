"""Step 7: the bar to beat, on training tumours only. `--self-test` uses made-up values."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score

from common import GENE, RECEPTORS, SIGN, best_cut, folds, load_train, measures, rare_of


def self_test():
    rare = np.array([0, 0, 0, 1, 1])
    assert best_cut([1, 2, 3, 4, 5], rare) == 3.5                       # perfect case
    assert best_cut([5, 4, 3, 2, 1], rare, sign=-1) == -2.5             # reversed gene direction
    # Kappa ties: the labels below give the same best kappa at two cut-offs; take the lower value.
    tied_values, tied_rare = [1, 2, 3, 4], np.array([0, 1, 0, 1])
    assert best_cut(tied_values, tied_rare) == 1.5 and best_cut(tied_values, 1 - tied_rare, sign=-1) == -1.5
    # ER: labels 1,1,1,1,0,0 (positive = common). One positive and no negative missed by the score.
    er = rare_of("er", [1, 1, 1, 1, 0, 0])
    m = measures("er", er, [0, 0, 0, 1, 1, 1], 0.5)
    assert (m["sensitivity"], m["specificity"], m["positives_missed"], m["negatives_missed"]) == (0.75, 1, 1, 0)
    assert np.isclose(m["kappa"], 2 / 3)  # observed 5/6, by chance 1/2
    # HER2: labels 1,1,0,0,0,0 (positive = rare).
    her2 = rare_of("her2", [1, 1, 0, 0, 0, 0])
    m = measures("her2", her2, [1, 0, 0, 0, 0, 0], 0.5)
    assert (m["sensitivity"], m["specificity"], m["positives_missed"], m["negatives_missed"]) == (0.5, 1, 1, 0)
    assert np.isclose(m["kappa"], 4 / 7)  # observed 5/6, by chance 11/18
    print("self-test passed")


def main():
    rows, cutoffs = [], {}
    for r in RECEPTORS:
        X, rare, _ = load_train(r)
        parts = folds(rare)
        gene = X[GENE[r]].to_numpy()
        score = SIGN[r] * gene
        cut = best_cut(gene, rare, SIGN[r])
        cutoffs[r] = {"single_gene": cut}

        held_call = np.full(len(rare), np.nan)
        for train, held in parts:
            fold_cut = best_cut(gene[train], rare[train], SIGN[r])
            held_call[held] = score[held] >= fold_cut
        ap = [average_precision_score(rare[held], score[held]) for _, held in parts]

        constant = np.zeros(len(rare))
        if rare.mean() > 0.5:  # the commonest answer is the rare one
            constant += 1
        rows.append({"receptor": r, "model": "commonest answer", "scored": "training",
                     **measures(r, rare, constant, 0.5),
                     "cv_pr_auc": np.mean([rare[held].mean() for _, held in parts]),
                     "cv_pr_auc_sd": np.std([rare[held].mean() for _, held in parts], ddof=1)})
        same = measures(r, rare, score, cut)
        rows.append({"receptor": r, "model": GENE[r], "scored": "same tumours as cut-off", **same,
                     "cv_pr_auc": np.mean(ap), "cv_pr_auc_sd": np.std(ap, ddof=1)})
        cross = measures(r, rare, held_call, 0.5)
        cross["pr_auc"] = same["pr_auc"]  # ranking does not depend on the cut-off
        rows.append({"receptor": r, "model": GENE[r], "scored": "cross-validated cut-off", **cross,
                     "cv_pr_auc": np.mean(ap), "cv_pr_auc_sd": np.std(ap, ddof=1)})
        print(f"{r}: {len(rare)} labelled training tumours, {int(rare.sum())} rare; "
              f"{GENE[r]} cut-off log2(FPKM+0.1) = {SIGN[r] * cut:.4f}")

    table = pd.DataFrame(rows)
    table.to_csv("results/baselines.tsv", sep="\t", index=False)
    Path("results/cutoffs.json").write_text(json.dumps(cutoffs, indent=1))
    print()
    print(table.round(3).to_string(index=False))


if __name__ == "__main__":
    self_test() if "--self-test" in sys.argv else main()
