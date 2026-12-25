"""Summaries only: column names, field values and their counts, file shapes."""
import gzip
import io
import zipfile
import re
import pandas as pd

clin = pd.read_csv("data/clinical_patient_brca.txt", sep="\t", dtype=str)
print("clinical rows (incl. 2 extra header rows):", len(clin), "columns:", clin.shape[1])
print(clin.iloc[:2].filter(regex="er_status|pr_status|her2").columns.tolist())
for col in clin.columns:
    if col in ("er_status_by_ihc", "pr_status_by_ihc", "her2_status_by_ihc", "her2_fish_status",
               "her2_ihc_score"):
        print(col, clin[col].iloc[2:].value_counts(dropna=False).to_dict())

for name in ["GSE81538_series_matrix.txt.gz", "GSE96058-GPL11154_series_matrix.txt.gz",
             "GSE96058-GPL18573_series_matrix.txt.gz"]:
    print("\n==", name)
    with gzip.open("data/" + name, "rt") as handle:
        for line in handle:
            if line.startswith("!Sample_characteristics"):
                values = pd.Series(line.rstrip("\n").split("\t")[1:]).str.strip('"')
                keys = values.str.split(":").str[0].value_counts().index.tolist()
                top = values.value_counts()
                print(keys, "|", len(top), "distinct |", top.head(8).to_dict() if len(top) < 30 else "")
            elif line.startswith("!Sample_title"):
                t = pd.Series(line.rstrip("\n").split("\t")[1:]).str.strip('"')
                print("samples:", len(t), "| title examples:", t.head(3).tolist(), t.tail(2).tolist(),
                      "| replicates:", int(t.str.contains("repl").sum()))

print("\n== GSE81538 key")
with zipfile.ZipFile("data/GSE81538_pathology_consensus_key.xlsx") as z:
    for n in z.namelist():
        if n.endswith(("sharedStrings.xml",)) or re.search(r"sheet\d+\.xml$", n):
            print(n, re.findall(r"<(?:t|v)[^>]*>([^<]*)<", z.read(n).decode()))

for name in ["GSE81538_expression.csv.gz", "GSE96058_expression.csv.gz"]:
    head = pd.read_csv("data/" + name, nrows=2000, index_col=0)
    with gzip.open("data/" + name, "rt") as handle:
        rows = sum(1 for _ in handle) - 1
    print(f"\n== {name}: {rows} genes x {head.shape[1]} columns; gene examples {head.index[:5].tolist()}")
    print("columns:", head.columns[:3].tolist(), head.columns[-2:].tolist(),
          "| min", round(float(head.min().min()), 4), "max", round(float(head.max().max()), 2))
