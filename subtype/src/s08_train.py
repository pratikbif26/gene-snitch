"""Step 8: LASSO and random forest per receptor, training data only. `--self-test` checks the choice rule."""
import json
import sys
import warnings
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
import sklearn
from sklearn.base import clone
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

from common import GENE, RECEPTORS, SIGN, LowGeneFilter, best_cut, folds, load_train, measures

ROUNDING = 1e-9  # so that "exactly one SD" still counts as within one SD


def candidates():
    for c in [0.001, 0.00316, 0.01, 0.0316, 0.1, 0.316, 1.0]:
        yield "LASSO", c, make_pipeline(LowGeneFilter(), StandardScaler(), LogisticRegression(
            l1_ratio=1, solver="liblinear", C=c, class_weight="balanced", max_iter=5000, random_state=42))
    for leaf in [1, 5]:
        yield "random forest", leaf, make_pipeline(LowGeneFilter(), StandardScaler(), RandomForestClassifier(
            n_estimators=500, min_samples_leaf=leaf, class_weight="balanced", n_jobs=-1, random_state=42))


def choose(table):
    """Smallest C within one SD of the best LASSO; the forest only if clearly better."""
    lasso = table[table["model"] == "LASSO"]
    best = lasso.loc[lasso["pr_auc"].idxmax()]
    close = lasso[lasso["pr_auc"] >= best["pr_auc"] - best["pr_auc_sd"] - ROUNDING]
    pick = close["setting"].idxmin()
    forest = table[table["model"] == "random forest"]
    top = forest.loc[forest["pr_auc"].idxmax()]
    return top.name if top["pr_auc"] - table.loc[pick, "pr_auc"] > top["pr_auc_sd"] + ROUNDING else pick


def rare_column(model):
    return list(model.classes_).index(1)


def self_test():
    def table(forest):
        return pd.DataFrame({"model": ["LASSO"] * 3 + ["random forest"], "setting": [0.01, 0.1, 1, 1],
                             "pr_auc": [0.80, 0.93, 0.95, forest], "pr_auc_sd": [0.02] * 4})
    assert choose(table(0.94)) == 1  # 0.93 is exactly one SD below 0.95: counts as within
    assert choose(table(0.95)) == 1  # forest ahead by exactly one SD: not enough
    assert choose(table(0.99)) == 3
    constant = table(0.90)
    constant.loc[0, "pr_auc"] = average_precision_score([0, 0, 0, 1], [0.5] * 4)  # = rare share
    assert constant.loc[0, "pr_auc"] == 0.25 and choose(constant) == 1
    print("self-test passed")


def main():
    path = Path("results/cutoffs.json")
    cutoffs = json.loads(path.read_text())
    single = {r: cutoffs[r]["single_gene"] for r in RECEPTORS}
    print("scikit-learn", sklearn.__version__)
    everything, predictions = [], []
    for r in RECEPTORS:
        X, rare, patients = load_train(r)
        parts = folds(rare)
        rows, outs = [], []
        for name, setting, model in candidates():
            out, ap, warned = np.full(len(rare), np.nan), [], 0
            for train, held in parts:
                with warnings.catch_warnings(record=True) as caught:
                    warnings.simplefilter("always")
                    fitted = clone(model).fit(X.iloc[train], rare[train])
                warned += len(caught)
                out[held] = fitted.predict_proba(X.iloc[held])[:, rare_column(fitted)]
                ap.append(average_precision_score(rare[held], out[held]))
            rows.append({"receptor": r, "model": name, "setting": setting,
                         "pr_auc": np.mean(ap), "pr_auc_sd": np.std(ap, ddof=1), "warnings": warned})
            outs.append((model, out))
            print(f"done: {r} {name} {setting}", flush=True)
        table = pd.DataFrame(rows)
        pick = choose(table)
        table["chosen"] = table.index == pick
        model, out = outs[pick]
        assert len(np.unique(out)) > 1, f"{r}: the chosen model gives every tumour the same probability"
        cut = best_cut(out, rare)
        cut_scores = measures(r, rare, out, cut)
        cut_scores["pooled_pr_auc"] = cut_scores.pop("pr_auc")
        for key, value in {**cut_scores, "threshold": cut}.items():
            table.loc[pick, key] = value
        everything.append(table)
        chosen = table.loc[pick]
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            model.fit(X, rare)
        probability = model.predict_proba(X)[:, rare_column(model)]
        file = f"results/model_{r}.joblib"
        joblib.dump(model, file)
        assert np.allclose(joblib.load(file).predict_proba(X)[:, rare_column(model)], probability, rtol=0, atol=1e-9)
        cutoffs[r]["many_gene"] = chosen["threshold"]
        predictions.append(pd.DataFrame({"receptor": r, "patient_id": patients, "rare": rare, "probability": out}))

        keep = model[0].keep_
        print(f"\n{r}: chosen {chosen['model']} {chosen['setting']}, cut-off {chosen['threshold']:.4f}, "
              f"genes after filter {keep.sum():,}, warnings at final fit {len(caught)}")
        if chosen["model"] == "LASSO":
            coef = pd.Series(model[-1].coef_[0], index=X.columns[keep])
            used = coef[coef != 0].sort_values(key=abs, ascending=False)
            used.rename("weight").to_csv(f"results/genes_{r}.tsv", sep="\t", index_label="gene")
            print(f"  genes with a weight: {len(used)}; {GENE[r]} among them: {GENE[r] in used.index}")
            print("  positive weight pushes towards the rare answer:", used.head(20).round(3).to_dict())
        gene = X[GENE[r]].to_numpy()
        base = measures(r, rare, SIGN[r] * gene, single[r])
        print(f"  training kappa: many-gene (out-of-fold, slightly flattering) {chosen['kappa']:.3f}; "
              f"{GENE[r]} on same tumours as cut-off {base['kappa']:.3f}\n")

    result = pd.concat(everything, ignore_index=True)
    result.to_csv("results/cv_results.tsv", sep="\t", index=False)
    pd.concat(predictions).to_csv("results/oof_predictions.tsv", sep="\t", index=False)
    assert {r: cutoffs[r]["single_gene"] for r in RECEPTORS} == single
    path.write_text(json.dumps(cutoffs, indent=1))
    print(result[["receptor", "model", "setting", "pr_auc", "pr_auc_sd", "warnings", "chosen", "kappa",
                  "sensitivity", "specificity", "threshold"]].round(3).to_string(index=False, na_rep=""))


if __name__ == "__main__":
    self_test() if "--self-test" in sys.argv else main()
