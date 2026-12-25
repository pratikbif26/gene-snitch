"""Step 4: labels for the two Swedish studies, matched to expression columns by name.

Run from subtype/. Reads no expression values. `--self-test` uses made-up lines.
"""
import csv
import gzip
import hashlib
import sys
from pathlib import Path

import numpy as np
import pandas as pd

FILES = {"GSE81538": (["GSE81538_series_matrix.txt.gz"], "GSE81538_expression.csv.gz"),
         "GSE96058": (["GSE96058-GPL11154_series_matrix.txt.gz", "GSE96058-GPL18573_series_matrix.txt.gz"],
                      "GSE96058_expression.csv.gz")}
IHC = ["her2 ihc clinreading", "her2 ihc reading 2", "her2 ihc reading 3"]


def parse_matrix(lines):
    """One row per sample. Each characteristic is matched by its key, never by its row."""
    titles, accessions, fields = [], [], []
    for line in lines:
        if not line.startswith("!Sample_"):
            continue
        name, *values = [v.strip('"') for v in line.rstrip("\n").split("\t")]
        if name == "!Sample_title":
            titles = values
            fields = [{} for _ in values]
        elif name == "!Sample_geo_accession":
            accessions = values
        elif name == "!Sample_characteristics_ch1":
            for sample, entry in zip(fields, values, strict=True):
                if not entry:
                    continue
                key, value = entry.split(":", 1)
                assert key not in sample, f"{key} twice for one sample"
                sample[key] = value.strip()
    return pd.DataFrame(fields).assign(title=titles, accession=accessions)


def number(values):
    """Text to numbers. NA and empty stay missing; anything else unexpected is an error."""
    return pd.to_numeric(values.replace({"NA": np.nan, "": np.nan}))


def yes_no(values):
    out = number(values)
    assert out.dropna().isin([0, 1]).all(), "label is not 1, 0 or NA"
    return out


def cut_class(values, first_positive):
    """Consensus class 0-3 to 1/0: positive from class `first_positive` up."""
    out = number(values)
    assert out.dropna().isin([0, 1, 2, 3]).all(), "class outside 0-3"
    return (out >= first_positive).astype(float).where(out.notna())


def borderline(readings):
    """1 if the median of at least two HER2 stain readings is from 1.5 to 2.5."""
    values = readings.apply(number)
    assert values.stack().dropna().isin([0, 1, 2, 3]).all(), "HER2 reading outside 0-3"
    median = values.median(axis=1)
    return ((values.notna().sum(axis=1) >= 2) & median.between(1.5, 2.5)).astype(int)


def self_test():
    def row(name, values):
        return "\t".join([name] + [f'"{v}"' for v in values]) + "\n"
    table = parse_matrix([row("!Sample_title", ["F1", "F2", "F2repl"]),
                          row("!Sample_geo_accession", ["G1", "G2", "G3"]),
                          row("!Sample_characteristics_ch1", ["er status: 1", "nhg: G1", "er status: 0"]),
                          row("!Sample_characteristics_ch1", ["nhg: G2", "er status: NA", ""])])
    assert table["er status"].tolist() == ["1", "NA", "0"] and table["nhg"].tolist()[:2] == ["G2", "G1"]
    assert yes_no(table["er status"]).isna().tolist() == [False, True, False]
    assert table.loc[~table["title"].str.endswith("repl"), "title"].tolist() == ["F1", "F2"]
    classes = pd.Series(["0", "1", "2", "3"])
    assert cut_class(classes, 1).tolist() == [0, 1, 1, 1] and cut_class(classes, 2).tolist() == [0, 0, 1, 1]
    readings = pd.DataFrame([["2", "2", "3"], ["1", "2", "NA"], ["2", "NA", "NA"], ["3", "3", "2"]])
    assert borderline(readings).tolist() == [1, 1, 0, 0]
    print("self-test passed")


def columns_and_genes(name):
    """Header names and gene names of an expression file. Values are skipped."""
    with gzip.open("data/" + name, "rt", newline="") as handle:
        header = next(csv.reader(handle))[1:]
        genes = pd.Series([line.split(",", 1)[0].strip('"') for line in handle])
    return header, genes


def main():
    loaded = {}
    for study, (matrices, expression) in FILES.items():
        parts = []
        for name in matrices:
            with gzip.open("data/" + name, "rt") as handle:
                parts.append(parse_matrix(handle).assign(platform=name.split("_series")[0]))
        meta = pd.concat(parts, ignore_index=True)
        header, genes = columns_and_genes(expression)
        assert meta["title"].is_unique and pd.Index(header).is_unique
        assert set(header) == set(meta["title"]), "expression columns do not match sample titles"
        print(f"{study}: {len(header)} expression columns matched one to one by sample title")
        print(f"  genes {len(genes)}, repeated symbols {int(genes.duplicated().sum())}")
        assert {"ESR1", "PGR", "ERBB2"} <= set(genes), "receptor gene missing"
        print("  fields naming a patient or external ID:",
              [c for c in meta.columns if "patient" in c or "external id" in c])
        loaded[study] = meta
        for name in matrices + [expression]:
            digest = hashlib.sha256()
            with open("data/" + name, "rb") as handle:
                while chunk := handle.read(1 << 20):
                    digest.update(chunk)
            print(f"  sha256 {digest.hexdigest()}  {name}")

    meta = loaded["GSE81538"]
    assert len(meta) == 405
    for key, expected in [("er consensus", [82, 8, 11, 304]), ("pgr consensus", [117, 21, 83, 184]),
                          ("her2 consensus", [319, 86])]:
        assert number(meta[key]).value_counts().sort_index().tolist() == expected, key
    print("GSE81538 HER2 IHC reading values:", sorted(pd.unique(meta[IHC].values.ravel().astype(str))))
    small = pd.DataFrame({"column": meta["title"], "accession": meta["accession"],
                          "er": cut_class(meta["er consensus"], 1), "pr": cut_class(meta["pgr consensus"], 1),
                          "her2": yes_no(meta["her2 consensus"]), "er_10": cut_class(meta["er consensus"], 2),
                          "pr_10": cut_class(meta["pgr consensus"], 2), "borderline": borderline(meta[IHC])})

    meta = loaded["GSE96058"]
    replicate = meta["title"].str.endswith("repl")
    print("GSE96058 replicates dropped:", int(replicate.sum()))
    meta = meta[~replicate].reset_index(drop=True)
    assert int(replicate.sum()) == 136 and len(meta) == 3273 and meta["title"].is_unique
    for key in [c for c in meta.columns if "external id" in c]:
        ids = meta[key]
        print(f"GSE96058 {key}: {ids.nunique()} different of {len(ids)}; examples {ids.head(2).tolist()}")
    parts = meta["scan-b external id"].str.split(".", expand=True)
    for i, label in [(1, "second (C) part"), (2, "third (S) part")]:
        print(f"GSE96058 external ID {label}: {parts[i].nunique()} different of {len(parts)}")
    large = pd.DataFrame({"column": meta["title"], "accession": meta["accession"],
                          "er": yes_no(meta["er status"]), "pr": yes_no(meta["pgr status"]),
                          "her2": yes_no(meta["her2 status"]), "platform": meta["platform"]})

    shared = set(small["accession"]) & set(large["accession"])
    print("sample accessions in both studies:", len(shared))
    print("external IDs in both studies:",
          len(set(loaded["GSE81538"].get("scan-b external id", [])) & set(meta.get("scan-b external id", []))))
    assert not shared, "same sample in both studies"

    for study, table in [("GSE81538", small), ("GSE96058", large)]:
        table.to_csv(f"results/{study.lower()}_labels.tsv", sep="\t", index=False)
        print(f"\n{study}: {len(table)} tumours")
        for r in [c for c in ["er", "pr", "her2", "er_10", "pr_10"] if c in table]:
            print(f"  {r}: positive {int((table[r] == 1).sum())}, negative {int((table[r] == 0).sum())}, "
                  f"missing {int(table[r].isna().sum())}")
        if "borderline" in table:
            print("  borderline HER2:", int(table["borderline"].sum()))


if __name__ == "__main__":
    self_test() if "--self-test" in sys.argv else main()
