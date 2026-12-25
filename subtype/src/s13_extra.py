"""EXTRA, after the exams: how the four HER2-model genes read in each dataset. No labels, no new scores."""
import joblib
import pandas as pd

GENES = ["ERBB2", "STARD3", "MIEN1", "PGAP3"]
rows = []
for name, file in [("TCGA training", "tcga_train"), ("GSE81538", "gse81538"), ("GSE96058", "gse96058")]:
    X = pd.read_parquet(f"results/x_{file}.parquet", columns=GENES)
    for gene in GENES:
        low, median, high = X[gene].quantile([0.25, 0.5, 0.75])
        rows.append({"gene": gene, "dataset": name, "lower quarter": low, "median": median, "upper quarter": high})
table = pd.DataFrame(rows).sort_values("gene", kind="stable")
table.to_csv("results/extra_her2_shift.tsv", sep="\t", index=False)
print(table.round(2).to_string(index=False))

# How far each gene's median moves the model's log-odds, compared with TCGA training: weight x scaled shift.
model = joblib.load("results/model_her2.joblib")
genes = pd.read_parquet("results/x_tcga_train.parquet").columns[model[0].keep_]
scale = pd.Series(model[1].scale_, index=genes)[GENES]
weight = pd.Series(model[-1].coef_[0], index=genes)[GENES]
median = table.pivot(index="gene", columns="dataset", values="median").loc[GENES]
push = pd.DataFrame({name: (median[name] - median["TCGA training"]) / scale * weight
                     for name in ["GSE81538", "GSE96058"]})
push.insert(0, "weight", weight)
push.to_csv("results/extra_her2_push.tsv", sep="\t", index_label="gene")
print(push.round(3).to_string())
print("total push:", push[["GSE81538", "GSE96058"]].sum().round(3).to_dict())
