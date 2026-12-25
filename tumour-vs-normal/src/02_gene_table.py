"""Stack the per-sample count files into one table: rows = files, columns = genes.

Run from the project folder. `--self-test` checks the code on made-up files.
"""
import glob
import sys
from pathlib import Path

import numpy as np
import pandas as pd

GENE_COLUMNS = ["gene_id", "gene_name", "gene_type"]


def read_counts(path):
    """One sample's file without the four N_ summary rows."""
    table = pd.read_csv(path, sep="\t", comment="#", usecols=GENE_COLUMNS + ["unstranded"])
    return table[~table["gene_id"].str.startswith("N_")].reset_index(drop=True)


def build(sheet, data_dir):
    """Return (counts indexed by File ID, gene table)."""
    assert not sheet["File ID"].duplicated().any(), "duplicated File ID"
    genes, matrix = None, None
    for row, (file_id, name) in enumerate(zip(sheet["File ID"], sheet["File Name"])):
        table = read_counts(Path(data_dir) / file_id / name)
        if genes is None:
            genes = table[GENE_COLUMNS]
            matrix = np.zeros((len(sheet), len(genes)), dtype=np.int32)
        # Same genes in the same order, or the columns would be scrambled.
        assert table["gene_id"].equals(genes["gene_id"]), f"gene list differs: {file_id}"
        matrix[row] = table["unstranded"].to_numpy()
    counts = pd.DataFrame(matrix, index=pd.Index(sheet["File ID"], name="file_id"),
                          columns=genes["gene_id"].to_numpy())
    return counts, genes


def self_test():
    root = Path("test_data/gene_table")
    header = "# gene-model: test\ngene_id\tgene_name\tgene_type\tunstranded\n"
    for file_id, a, b in [("s1", 5, 0), ("s2", 7, 9)]:
        (root / file_id).mkdir(parents=True, exist_ok=True)
        (root / file_id / "c.tsv").write_text(
            f"{header}N_unmapped\t\t\t100\nG1\tA\tx\t{a}\nG2\tB\ty\t{b}\n")
    sheet = pd.DataFrame({"File ID": ["s2", "s1"], "File Name": ["c.tsv", "c.tsv"]})
    counts, genes = build(sheet, root)
    assert counts.loc["s1"].tolist() == [5, 0] and counts.loc["s2"].tolist() == [7, 9]
    assert genes["gene_name"].tolist() == ["A", "B"]
    print("self-test passed")


def main():
    sheet = pd.read_csv(glob.glob("data/tables/gdc_sample_sheet*.tsv")[0], sep="\t")
    counts, genes = build(sheet, "data")
    counts.to_parquet("results/counts.parquet")
    genes.to_csv("results/genes.tsv", sep="\t", index=False)

    saved = pd.read_parquet("results/counts.parquet")
    print(f"table: {saved.shape[0]} rows x {saved.shape[1]} genes")
    assert saved.shape == (1231, 60660), "size differs from the PDF"
    # Spot check: compare saved values with the original text, read a different way.
    rng = np.random.default_rng(42)
    for _ in range(20):
        row, col = rng.integers(len(sheet)), rng.integers(len(genes))
        file_id, name = sheet["File ID"].iloc[row], sheet["File Name"].iloc[row]
        gene = genes["gene_id"].iloc[col]
        lines = (Path("data") / file_id / name).read_text().splitlines()
        original = next(l.split("\t")[3] for l in lines if l.split("\t")[0] == gene)
        assert int(original) == saved.at[file_id, gene], (file_id, gene)
    print("20 random values match the original files")
    totals = saved.sum(axis=1)
    print(f"reads assigned to genes per sample: min {totals.min():,} "
          f"median {int(totals.median()):,} max {totals.max():,}")
    print(f"genes with zero reads in every sample: {(saved.max() == 0).sum()}")


if __name__ == "__main__":
    self_test() if "--self-test" in sys.argv else main()
