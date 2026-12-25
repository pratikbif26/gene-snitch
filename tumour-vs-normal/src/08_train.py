"""Compare LASSO and random forest on training data, pick one, save it.

Run from the project folder. `--self-test` checks the choosing rule on made-up scores.
"""
import sys

import joblib
import pandas as pd
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import make_pipeline

from evaluate import best_threshold, cross_validate, load, measures
from preprocess import make_preprocessor, shared_gene_ids


def candidates(genes):
    for c in [0.001, 0.00316, 0.01, 0.0316, 0.1, 0.316, 1.0]:
        yield "LASSO", c, make_pipeline(make_preprocessor(genes), LogisticRegression(
            l1_ratio=1, solver="liblinear", C=c, class_weight="balanced",
            max_iter=5000, random_state=42))
    for leaf in [1, 5]:
        yield "random forest", leaf, make_pipeline(make_preprocessor(genes), RandomForestClassifier(
            n_estimators=500, min_samples_leaf=leaf, class_weight="balanced",
            n_jobs=-1, random_state=42))


ROUNDING = 1e-9  # so that "exactly one sd" still counts as within one sd


def choose(table):
    """Row number of the final model (decision D6: prefer the simpler one when close)."""
    lasso = table[table["model"] == "LASSO"]
    best = lasso.loc[lasso["pr_auc"].idxmax()]
    close = lasso[lasso["pr_auc"] >= best["pr_auc"] - best["pr_auc_sd"] - ROUNDING]
    pick = close["setting"].idxmin()  # smallest C = strictest = fewest genes
    forest = table[table["model"] == "random forest"]
    top = forest.loc[forest["pr_auc"].idxmax()]
    return top.name if top["pr_auc"] - table.loc[pick, "pr_auc"] > top["pr_auc_sd"] + ROUNDING else pick


def self_test():
    def table(forest):
        return pd.DataFrame({"model": ["LASSO"] * 3 + ["random forest"],
                             "setting": [0.01, 0.1, 1, 1],
                             "pr_auc": [0.80, 0.94, 0.95, forest],
                             "pr_auc_sd": [0.02] * 4})
    assert choose(table(0.96)) == 1 and choose(table(0.99)) == 3
    print("self-test passed")


def main():
    samples, counts, y = load("train")
    groups = samples["patient_id"].to_numpy()
    shared = shared_gene_ids(counts.columns)
    rows, scored = [], []
    for name, setting, model in candidates(shared):
        scores, folds = cross_validate(model, counts, y, groups)
        cut = best_threshold(y, scores)
        rows.append({"model": name, "setting": setting, **measures(y, scores, cut),
                     "pr_auc": folds.mean(), "pr_auc_sd": folds.std(ddof=1), "threshold": cut})
        scored.append((model, scores))
        print(f"done: {name} {setting}", flush=True)
    table = pd.DataFrame(rows)
    table.to_csv("results/cv_results.tsv", sep="\t", index=False)
    print(table.round(4).to_string(index=False))

    pick = choose(table)
    chosen, (model, scores) = table.loc[pick], scored[pick]
    model.fit(counts, y)
    joblib.dump({"model": model, "threshold": chosen["threshold"]}, "results/model.joblib")

    used = ""
    if chosen["model"] == "LASSO":
        used = f"Genes with a non-zero weight: {(model[-1].coef_ != 0).sum()}\n"
    site = samples["patient_id"].str.split("-").str[1] == "BH"
    by_site = ""
    for label, mask in [("site BH", site.to_numpy()), ("other sites", ~site.to_numpy())]:
        m = measures(y[mask], scores[mask], chosen["threshold"])
        by_site += (f"- {label}: sensitivity {m['sensitivity']:.3f} ({m['tumours_missed']} of "
                    f"{(y[mask] == 0).sum()} tumours missed), specificity {m['specificity']:.3f} "
                    f"({m['normals_missed']} of {y[mask].sum()} normals missed)\n")
    note = (f"# Final model (chosen before the test set was used)\n\n"
            f"Model: {chosen['model']}, setting {chosen['setting']}\n"
            f"Threshold on the probability of normal: {chosen['threshold']:.4f}\n"
            f"Cross-validation PR-AUC: {chosen['pr_auc']:.3f} (sd {chosen['pr_auc_sd']:.3f})\n"
            f"Sensitivity {chosen['sensitivity']:.3f}, specificity {chosen['specificity']:.3f}\n"
            f"{used}\nCross-validation errors by site:\n{by_site}")
    with open("notes/final_model.md", "w") as handle:
        handle.write(note)
    print("\n" + note)


if __name__ == "__main__":
    self_test() if "--self-test" in sys.argv else main()
