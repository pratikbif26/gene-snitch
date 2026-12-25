"""Step 6: the same genes and transform for TCGA train, TCGA test and both Swedish studies.

Values are prepared and checked only; nothing is compared with labels. `--self-test` uses made-up data.
"""
import csv
import glob
import gzip
import hashlib
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.pipeline import make_pipeline

from common import GENE, LowGeneFilter, by_symbol, read_fpkm, tcga_log, to_log

GEO = {"gse81538": "data/GSE81538_expression.csv.gz", "gse96058": "data/GSE96058_expression.csv.gz"}


def shared_genes(*lists):
    return sorted(set.intersection(*[set(x) for x in lists]))


def geo_symbols(path):
    with gzip.open(path, "rt") as handle:
        next(handle)
        return [line.split(",", 1)[0].strip('"') for line in handle]


def read_geo(path, columns, genes):
    """Samples x genes, as published (already log2(FPKM + 0.1)). Only the named columns."""
    name = pd.read_csv(path, nrows=0).columns[0]
    wanted = set(genes)
    chunks = pd.read_csv(path, usecols=[name, *columns], chunksize=4000,
                         dtype={c: np.float32 for c in columns})
    table = pd.concat(chunk[chunk[name].isin(wanted)] for chunk in chunks).set_index(name)
    assert table.index.is_unique, "repeated gene symbol"
    out = table.loc[genes, columns].T
    out.index.name, out.columns.name = "column", None
    return out


def check(table, genes):
    assert table.columns.tolist() == genes, "gene order differs"
    values = table.to_numpy()
    assert values.dtype == np.float32 and np.isfinite(values).all(), "bad type or missing values"
    assert values.min() >= to_log(0.0) - 1e-4, "below log2(0.1)"


def self_test():
    path = Path(tempfile.mkdtemp()) / "selftest_geo.csv"
    path.write_text(",F1,F1repl,F2\nB,1.5,9,2.5\nZ,0,0,0\nA,-3.3,9,4\n")
    genes = shared_genes(["B", "A", "Q"], ["Z", "B", "A"])
    assert genes == ["A", "B"]
    out = read_geo(path, ["F2", "F1"], genes)
    assert out.index.tolist() == ["F2", "F1"] and out.columns.tolist() == ["A", "B"]
    assert np.allclose(out.to_numpy(), [[4, 2.5], [-3.3, 1.5]])  # not logged again
    check(out, genes)
    rows = np.float32([[to_log(5), to_log(0)], [to_log(1), to_log(0)]])
    pipe = make_pipeline(LowGeneFilter()).fit(rows)  # gene 2 is active only in the row not fitted on
    assert pipe.transform(np.float32([[0, to_log(100)]])).shape == (1, 1)
    print("self-test passed")


def spot_check_geo(path, table, n=20):
    rng = np.random.default_rng(42)
    picks = [(table.index[rng.integers(len(table))], table.columns[rng.integers(table.shape[1])]) for _ in range(n)]
    wanted = {g for _, g in picks}
    with gzip.open(path, "rt", newline="") as handle:
        reader = csv.reader(handle)
        header = next(reader)
        rows = {row[0]: row for row in reader if row[0] in wanted}
    for column, gene in picks:
        assert abs(float(rows[gene][header.index(column)]) - table.at[column, gene]) < 1e-4, (column, gene)


def spot_check_tcga(file_ids, table, n=20):
    sheet = pd.read_csv(glob.glob("../data/tables/gdc_sample_sheet*.tsv")[0], sep="\t").set_index("File ID")
    rng = np.random.default_rng(42)
    for _ in range(n):
        file_id, gene = file_ids[rng.integers(len(file_ids))], table.columns[rng.integers(table.shape[1])]
        lines = (Path("../data") / file_id / sheet.at[file_id, "File Name"]).read_text().splitlines()
        header = next(line.split("\t") for line in lines if line.startswith("gene_id"))
        col = header.index("fpkm_unstranded")
        total = sum(float(p[col]) for p in (line.split("\t") for line in lines)
                    if len(p) > col and p[1] == gene and "_PAR_Y" not in p[0])
        assert abs(to_log(total) - table.at[file_id, gene]) < 1e-3, (file_id, gene)


def main():
    samples = pd.read_csv("results/samples_labels.tsv", sep="\t")
    first = samples["file_id"].iloc[0]
    sheet = pd.read_csv(glob.glob("../data/tables/gdc_sample_sheet*.tsv")[0], sep="\t").set_index("File ID")
    one = read_fpkm(Path("../data") / first / sheet.at[first, "File Name"])
    ours = by_symbol(np.zeros((1, len(one))), one["gene_id"], one["gene_name"]).columns.tolist()
    lists = {"tcga": ours, **{k: geo_symbols(v) for k, v in GEO.items()}}
    genes = shared_genes(*lists.values())
    for name, symbols in lists.items():
        print(f"{name}: {len(set(symbols)):,} symbols, {len(set(symbols)) - len(genes):,} not shared")
    print(f"shared genes: {len(genes):,}")
    assert set(GENE.values()) <= set(genes), "receptor gene not shared"
    Path("results/genes_shared.txt").write_text("\n".join(genes) + "\n")

    saved = []
    for part in ["train", "test"]:
        ids = samples.loc[samples["set"] == part, "file_id"].tolist()
        table = tcga_log(ids)[genes].astype(np.float32)
        assert len(table) == {"train": 765, "test": 328}[part] and table.index.tolist() == ids
        check(table, genes)
        spot_check_tcga(ids, table)
        table.to_parquet(f"results/x_tcga_{part}.parquet")
        saved.append(f"results/x_tcga_{part}.parquet")
        print(f"tcga {part}: {table.shape[0]} x {table.shape[1]:,}, 20 random values match")
    for study, path in GEO.items():
        columns = pd.read_csv(f"results/{study}_labels.tsv", sep="\t")["column"].tolist()
        table = read_geo(path, columns, genes)
        assert len(table) == {"gse81538": 405, "gse96058": 3273}[study] and table.index.tolist() == columns
        check(table, genes)
        spot_check_geo(path, table)
        table.to_parquet(f"results/x_{study}.parquet")
        saved.append(f"results/x_{study}.parquet")
        print(f"{study}: {table.shape[0]} x {table.shape[1]:,}, 20 random values match")

    print()
    for path in saved + ["results/genes_shared.txt", "results/samples_labels.tsv",
                         "results/gse81538_labels.tsv", "results/gse96058_labels.tsv"]:
        print(f"sha256 {hashlib.sha256(Path(path).read_bytes()).hexdigest()}  {path}")


if __name__ == "__main__":
    self_test() if "--self-test" in sys.argv else main()
