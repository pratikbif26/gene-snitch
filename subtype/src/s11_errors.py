"""Count and list the errors from a saved predictions file. No new scoring. Usage: s11_errors.py gse81538"""
import sys

import pandas as pd

name = sys.argv[1]
table = pd.read_csv(f"results/predictions_{name}.tsv", sep="\t")
labels = pd.read_csv(f"results/{name}_labels.tsv", sep="\t").set_index("column") if name != "tcga" else \
    pd.read_csv("results/samples_labels.tsv", sep="\t").set_index("file_id")
errors = table[(table["single_wrong"] == 1) | (table["many_wrong"] == 1)].copy()
errors["who"] = "both"
errors.loc[errors["many_wrong"] == 0, "who"] = "single gene only"
errors.loc[errors["single_wrong"] == 0, "who"] = "many genes only"
positive = errors["rare"].where(errors["receptor"] == "her2", 1 - errors["rare"]) == 1
errors["kind"] = positive.map({True: "positive missed", False: "negative called positive"})
notes = []
for row in errors.itertuples():
    info = labels.loc[row.id]
    r = row.receptor
    if r != "her2" and f"{r}_10" in labels and info[r] == 1 and info[f"{r}_10"] == 0:
        notes.append("1-10% class")
    elif r == "her2" and "borderline" in labels and info["borderline"] == 1:
        notes.append("borderline HER2")
    else:
        notes.append("")
errors["note"] = notes
errors[["id", "receptor", "who", "kind", "note", "gene_value", "probability"]].to_csv(
    f"results/errors_{name}.tsv", sep="\t", index=False)
print("tumours wrong, by receptor:")
print(pd.crosstab([errors["receptor"], errors["who"]], errors["kind"]).to_string())
print("\nerrors that are in a doubtful class:")
print(pd.crosstab([errors["receptor"], errors["who"]], errors["note"].replace("", "other")).to_string())
