"""Steps 10-12: score the frozen models on one dataset, ONCE.

Run from subtype/:  score.py tcga | gse81538 | gse96058 | rehearsal | --self-test
`rehearsal` uses training tumours only. A real dataset is refused unless every frozen file is
unchanged and it has no score file yet.
"""
import gzip
import hashlib
import json
import sys
import tempfile
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
import sklearn

from common import GENE, RECEPTORS, SIGN, measures, rare_of
from s04_outside import FILES, parse_matrix

FROZEN = Path("results/frozen.json")
RESAMPLES, SEED = 2000, 42
PUBLISHED_MARK = {"er": 0.68, "pr": 0.54, "her2": 0.70}
METRICS = ["sensitivity", "specificity", "pr_auc", "kappa"]
AUTHORS = {"er": "er prediction sgc", "pr": "pgr prediction sgc", "her2": "her2 prediction sgc"}


def check_freeze(frozen=FROZEN):
    record = json.loads(Path(frozen).read_text())
    assert record["sklearn"] == sklearn.__version__, "scikit-learn version differs from the freeze"
    for path, digest in record["files"].items():
        assert hashlib.sha256(Path(path).read_bytes()).hexdigest() == digest, f"changed since freeze: {path}"
    return len(record["files"])


def refuse_if_scored(path):
    if Path(path).exists():
        sys.exit(f"{path} exists: this dataset has already been scored.")


def authors_calls():
    """GSE96058 authors' own single-gene calls (1 = receptor positive), by expression column."""
    parts = []
    for name in FILES["GSE96058"][0]:
        with gzip.open("data/" + name, "rt") as handle:
            parts.append(parse_matrix(handle))
    meta = pd.concat(parts, ignore_index=True).set_index("title")
    return meta[list(AUTHORS.values())].apply(pd.to_numeric)


def load(name):
    """Expression and labels, checked to be in the same order."""
    genes = Path("results/genes_shared.txt").read_text().split()
    if name in ("tcga", "rehearsal"):
        info = pd.read_csv("results/samples_labels.tsv", sep="\t")
        info = info[info["set"] == ("test" if name == "tcga" else "train")].reset_index(drop=True)
        X = pd.read_parquet(f"results/x_tcga_{'test' if name == 'tcga' else 'train'}.parquet")
        key = "file_id"
    else:
        info = pd.read_csv(f"results/{name}_labels.tsv", sep="\t")
        X = pd.read_parquet(f"results/x_{name}.parquet")
        key = "column"
        info["patient_id"] = info[key]
    assert X.columns.tolist() == genes, "gene order differs"
    assert X.index.tolist() == info[key].tolist(), "rows do not match labels"
    assert info["patient_id"].is_unique, "more than one tumour per patient"
    info["id"] = info[key]
    return X, info


def compare(receptor, rare, models, n_boot):
    """One row per model, with 95% ranges from the same resamples for every model.

    `models` maps name -> (score, threshold). Returns (rows, range of kappa gain many - single).
    """
    rows = {name: measures(receptor, rare, score, cut) for name, (score, cut) in models.items()}
    rng = np.random.default_rng(SEED)
    boot, one_class = {name: [] for name in models}, 0
    for _ in range(n_boot):  # one tumour per patient, so drawing rows draws patients
        pick = rng.integers(len(rare), size=len(rare))
        if rare[pick].min() == rare[pick].max():
            one_class += 1
            continue
        for name, (score, cut) in models.items():
            m = measures(receptor, rare[pick], score[pick], cut)
            boot[name].append([m[k] for k in METRICS])
    for name, values in boot.items():
        low, high = np.percentile(values, [2.5, 97.5], axis=0)
        for i, metric in enumerate(METRICS):
            rows[name][f"{metric}_low"], rows[name][f"{metric}_high"] = low[i], high[i]
        rows[name]["one_class_resamples"] = one_class
    gain = None
    if {"single gene", "many genes"} <= set(models):
        difference = np.array(boot["many genes"])[:, 3] - np.array(boot["single gene"])[:, 3]
        gain = [rows["many genes"]["kappa"] - rows["single gene"]["kappa"], *np.percentile(difference, [2.5, 97.5])]
    return rows, gain


def evaluate(dataset, X, info, models, cutoffs, authors=None, n_boot=RESAMPLES):
    """Return (score table, one row per tumour and receptor)."""
    scores, tumours = [], []
    for r in RECEPTORS:
        fitted = models[r]
        probability = fitted.predict_proba(X)[:, list(fitted.classes_).index(1)]
        single = SIGN[r] * X[GENE[r]].to_numpy(dtype=float)
        common_rare = cutoffs[r]["train_rare_share"] > 0.5
        all_models = {"commonest answer": (np.full(len(X), float(common_rare)), 0.5),
                      "single gene": (single, cutoffs[r]["single_gene"]),
                      "many genes": (probability, cutoffs[r]["many_gene"])}

        def add(subset, column, mask, chosen=all_models):
            use = mask & info[column].notna().to_numpy()
            if use.sum() == 0:
                return
            rare = rare_of(r, info.loc[use, column])
            picked = {name: (score[use], cut) for name, (score, cut) in chosen.items()}
            if rare.min() == rare.max():
                scores.append({"dataset": dataset, "receptor": r, "subset": subset, "model": "not scored: one class",
                               "n": len(rare), "n_rare": int(rare.sum())})
                return
            rows, gain = compare(r, rare, picked, n_boot)
            for name, row in rows.items():
                extra = {}
                if name == "many genes":
                    extra = {"kappa_gain": gain[0], "kappa_gain_low": gain[1], "kappa_gain_high": gain[2]}
                if dataset == "gse96058" and subset == "all" and name != "commonest answer":
                    extra["close_to_published"] = bool(row["kappa"] >= PUBLISHED_MARK[r])
                    if name == "many genes":
                        extra["worth_keeping"] = bool(gain[1] > 0)
                scores.append({"dataset": dataset, "receptor": r, "subset": subset, "model": name, **row, **extra})

        everyone = np.ones(len(X), bool)
        add("all", r, everyone)
        if r == "her2" and "borderline" in info:
            add("borderline HER2", r, (info["borderline"] == 1).to_numpy())
            add("not borderline", r, (info["borderline"] == 0).to_numpy())
        if f"{r}_10" in info:
            add("10% rule (secondary)", f"{r}_10", everyone)

        use = info[r].notna().to_numpy()
        rare = rare_of(r, info.loc[use, r])
        if authors is not None:
            call = authors.loc[info["id"], AUTHORS[r]].to_numpy()[use]
            known = ~np.isnan(call)
            row = measures(r, rare[known], rare_of(r, call[known]), 0.5)
            row.pop("pr_auc")  # a yes/no call has no ranking
            scores.append({"dataset": dataset, "receptor": r, "subset": "all",
                           "model": "authors' single gene (reference)", **row})

        table = pd.DataFrame({"id": info.loc[use, "id"].to_numpy(), "receptor": r, "rare": rare,
                              "gene_value": SIGN[r] * single[use], "single_call": (single[use] >= cutoffs[r]["single_gene"]).astype(int),
                              "probability": probability[use], "many_call": (probability[use] >= cutoffs[r]["many_gene"]).astype(int)})
        table["single_wrong"] = (table["single_call"] != table["rare"]).astype(int)
        table["many_wrong"] = (table["many_call"] != table["rare"]).astype(int)
        tumours.append(table)
    return pd.DataFrame(scores), pd.concat(tumours, ignore_index=True)


def frozen_models():
    models = {r: joblib.load(f"results/model_{r}.joblib") for r in RECEPTORS}
    cutoffs = json.loads(Path("results/cutoffs.json").read_text())
    train = pd.read_csv("results/samples_labels.tsv", sep="\t")
    train = train[train["set"] == "train"]
    for r in RECEPTORS:
        cutoffs[r]["train_rare_share"] = float(rare_of(r, train[r].dropna()).mean())
    return models, cutoffs


def self_test():
    from sklearn.linear_model import LogisticRegression

    class Model:  # many-gene stand-in: probability of rare from the first column
        def __init__(self, sign):
            self.sign, self.classes_ = sign, np.array([0, 1])

        def predict_proba(self, X):
            p = 1 / (1 + np.exp(-self.sign * (X.iloc[:, 0].to_numpy() - 2)))
            return np.column_stack([1 - p, p])

    assert LogisticRegression  # sklearn importable
    ids = [f"F{i}" for i in range(8)]
    X = pd.DataFrame({g: [0, 0, 1, 1, 3, 3, 4, 4] for g in ["ESR1", "PGR", "ERBB2"]}, index=ids)
    positive = [0, 0, 0, 0, 1, 1, 1, 1]
    info = pd.DataFrame({"id": ids, "er": positive, "pr": positive, "her2": positive,
                         "er_10": [0, 0, 0, 0, 0, 1, 1, 1], "pr_10": positive,
                         "borderline": [0, 0, 0, 1, 1, 0, 0, 0]})
    models = {"er": Model(-1), "pr": Model(-1), "her2": Model(1)}
    cutoffs = {r: {"single_gene": SIGN[r] * 2.0, "many_gene": 0.5, "train_rare_share": 0.2} for r in RECEPTORS}
    authors = pd.DataFrame({name: positive for name in AUTHORS.values()}, index=ids)
    scores, tumours = evaluate("gse96058", X, info, models, cutoffs, authors, n_boot=50)
    pick = scores.set_index(["receptor", "subset", "model"])
    for r in RECEPTORS:
        assert pick.loc[(r, "all", "single gene"), "kappa"] == 1
        assert pick.loc[(r, "all", "many genes"), "close_to_published"]
        assert not pick.loc[(r, "all", "many genes"), "worth_keeping"]  # no gain over the gene
        assert pick.loc[(r, "all", "commonest answer"), "kappa"] == 0
        assert pick.loc[(r, "all", "authors' single gene (reference)"), "kappa"] == 1
    assert pick.loc[("er", "10% rule (secondary)", "single gene"), "specificity"] == 0.8
    assert pick.loc[("her2", "borderline HER2", "single gene"), "n"] == 2
    assert len(tumours) == 24 and tumours["single_wrong"].sum() == 0

    folder = Path(tempfile.mkdtemp())
    (folder / "a.txt").write_text("one")
    record = {"sklearn": sklearn.__version__, "files": {str(folder / "a.txt"): hashlib.sha256(b"one").hexdigest()}}
    (folder / "frozen.json").write_text(json.dumps(record))
    assert check_freeze(folder / "frozen.json") == 1
    (folder / "a.txt").write_text("two")
    try:
        check_freeze(folder / "frozen.json")
    except AssertionError as error:
        print("changed file refused:", "changed since freeze" in str(error))
    else:
        raise AssertionError("changed file accepted")
    try:
        refuse_if_scored(folder / "a.txt")
    except SystemExit:
        print("existing score file refused: True")
    else:
        raise AssertionError("second scoring accepted")
    print("self-test passed")


def main(name):
    real = name != "rehearsal"
    assert name in ("tcga", "gse81538", "gse96058", "rehearsal")
    prefix = "" if real else "TEST_"
    score_file = Path(f"results/{prefix}scores_{name}.tsv")
    if real:
        print(f"freeze intact: {check_freeze()} files unchanged")
        refuse_if_scored(score_file)
    X, info = load(name)
    models, cutoffs = frozen_models()
    authors = authors_calls() if name == "gse96058" else None
    scores, tumours = evaluate(name, X, info, models, cutoffs, authors, n_boot=RESAMPLES if real else 50)
    tumours.to_csv(f"results/{prefix}predictions_{name}.tsv", sep="\t", index=False, mode="x" if real else "w")
    scores.to_csv(score_file, sep="\t", index=False, mode="x" if real else "w")
    print(f"{name}: {len(X)} tumours")
    show = [c for c in ["receptor", "subset", "model", "n", "n_rare", *METRICS, "positives_missed", "negatives_missed",
                        "kappa_gain", "kappa_gain_low", "kappa_gain_high", "close_to_published", "worth_keeping",
                        "one_class_resamples"] if c in scores]
    print(scores[show].round(3).to_string(index=False, na_rep=""))
    if not real:
        single = scores[(scores["model"] == "single gene") & (scores["subset"] == "all")]["kappa"].round(3).tolist()
        assert single == [0.871, 0.740, 0.640], f"does not reproduce step 7: {single}"
        print("reproduces step 7 single-gene training kappas")


if __name__ == "__main__":
    self_test() if "--self-test" in sys.argv else main(sys.argv[1])
