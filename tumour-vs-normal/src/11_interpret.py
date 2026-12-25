"""What did the saved model look at? Training data only; the model is not changed.

Run from the project folder. `--self-test` checks the importance calculation on made-up data.
"""
import json
import sys
import urllib.parse
import urllib.request
from importlib import import_module

import joblib
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, log_loss

from evaluate import load
from preprocess import bare_id, shared_gene_ids


def permutation_importance(model, X, y, repeats=30, seed=42):
    """How much worse the model gets when one column is shuffled between samples."""
    rng = np.random.default_rng(seed)
    base = model.predict_proba(X)[:, 1]
    rows = []
    for j in range(X.shape[1]):
        drops, losses = [], []
        for _ in range(repeats):
            shuffled = X.copy()
            shuffled[:, j] = rng.permutation(shuffled[:, j])
            p = model.predict_proba(shuffled)[:, 1]
            drops.append(average_precision_score(y, base) - average_precision_score(y, p))
            losses.append(log_loss(y, p) - log_loss(y, base))
        rows.append({"pr_auc_drop": np.mean(drops), "loss_rise": np.mean(losses)})
    return pd.DataFrame(rows)


def describe(ids):
    """Gene names and summaries from the public MyGene.info database."""
    body = urllib.parse.urlencode({"ids": ",".join(ids),
                                   "fields": "symbol,name,summary,type_of_gene,pathway.reactome"}).encode()
    with urllib.request.urlopen("https://mygene.info/v3/gene", body, timeout=120) as response:
        return {hit["query"]: hit for hit in json.load(response)}


def self_test():
    y = np.r_[np.zeros(50), np.ones(10)].astype(int)
    X = np.c_[y * 4.0, np.zeros(60)]
    table = permutation_importance(LogisticRegression().fit(X, y), X, y, repeats=5)
    assert table["pr_auc_drop"][0] > 0.3 and table["pr_auc_drop"][1] == 0
    print("self-test passed")


def main():
    samples, counts, y = load("train")
    model = joblib.load("results/model.joblib")["model"]
    shared = shared_gene_ids(counts.columns)
    pipe, classifier = model[0], model[-1]
    kept = np.array(shared)[pipe["filter"].keep_]
    used = np.flatnonzero(classifier.coef_[0])
    ids = kept[used]
    scaled = pipe.transform(counts)
    # Shuffle only the genes in use; the others have zero weight and cannot matter.
    small = LogisticRegression()
    small.coef_, small.intercept_, small.classes_ = (
        classifier.coef_[:, used], classifier.intercept_, classifier.classes_)
    assert np.allclose(small.predict_proba(scaled[:, used]), model.predict_proba(counts))
    importance = permutation_importance(small, scaled[:, used], y)

    batch = import_module("05_batch_cellmix")
    genes = pd.read_csv("results/genes.tsv", sep="\t").set_index("gene_id")
    logged_all = batch.log_cpm(counts)
    cells = batch.cell_scores(logged_all, genes.reset_index())
    logged = logged_all[ids]
    tumour = y == 0
    table = pd.DataFrame({"gene_id": ids, "name": genes.loc[ids, "gene_name"].to_numpy(),
                          "type": genes.loc[ids, "gene_type"].to_numpy(),
                          "weight": classifier.coef_[0][used],
                          "median_tumour": logged[tumour].median().to_numpy(),
                          "median_normal": logged[~tumour].median().to_numpy()})
    table = pd.concat([table, importance], axis=1)
    for cell in cells:
        table[f"r_{cell}"] = [logged.loc[tumour, g].corr(cells.loc[tumour, cell], method="spearman")
                              for g in ids]
    table = table.sort_values("weight", key=abs, ascending=False)
    table.to_csv("results/11_genes.tsv", sep="\t", index=False)
    print(table.drop(columns="gene_id").round(3).to_string(index=False))

    info = describe([bare_id(g) for g in table["gene_id"]])
    with open("results/11_gene_descriptions.json", "w") as handle:
        json.dump(info, handle, indent=1)
    for gene_id, name in zip(table["gene_id"], table["name"]):
        hit = info.get(bare_id(gene_id), {})
        print(f"\n## {name} | {hit.get('name', 'not found')} | {hit.get('type_of_gene', '')}")
        print(hit.get("summary", "(no summary)")[:600])


if __name__ == "__main__":
    self_test() if "--self-test" in sys.argv else main()
