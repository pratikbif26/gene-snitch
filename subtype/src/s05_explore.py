"""Step 5: look for false clues in TRAINING tumours only. `--self-test` uses made-up values."""
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.decomposition import PCA

from common import GENE, RECEPTORS, by_symbol, tcga_log, to_log

COLOURS = ["#257de0", "#f47230", "#00b894", "#8e5bd9"]


def explained(values, groups):
    """Share of the variation in `values` explained by which group a sample is in (0 to 1)."""
    values, groups = pd.Series(np.asarray(values)), pd.Series(np.asarray(groups))
    means = values.groupby(groups).transform("mean")
    return 1 - ((values - means) ** 2).sum() / ((values - values.mean()) ** 2).sum()


def self_test():
    assert explained([1, 1, 5, 5], ["a", "a", "b", "b"]) == 1
    assert explained([1, 5, 1, 5], ["a", "a", "b", "b"]) == 0
    fpkm = by_symbol(np.array([[1.0, 2.0, 100.0]]), ["G1", "G2", "G3_PAR_Y"], ["X", "X", "X"])
    assert fpkm.columns.tolist() == ["X"] and fpkm.iloc[0, 0] == 3
    assert np.isclose(to_log(fpkm).iloc[0, 0], np.log2(3.1))
    print("self-test passed")


def main():
    samples = pd.read_csv("results/samples_labels.tsv", sep="\t")
    test_patients = set(samples.loc[samples["set"] == "test", "patient_id"])
    samples = samples[samples["set"] == "train"].reset_index(drop=True)
    assert len(samples) == 765 and not set(samples["patient_id"]) & test_patients
    old = pd.read_csv("../results/samples.tsv", sep="\t", usecols=["file_id", "aliquot_id"])
    samples = samples.merge(old, on="file_id", how="left", validate="1:1")
    samples["plate"] = samples["aliquot_id"].str.split("-").str[5]
    samples["hospital"] = samples["patient_id"].str.split("-").str[1]
    samples["preservation"] = samples.merge(
        pd.read_csv("../results/samples.tsv", sep="\t", usecols=["file_id", "preservation"]),
        on="file_id", how="left")["preservation"]

    logged = tcga_log(samples["file_id"].tolist())
    active = logged.loc[:, (logged >= to_log(1.0)).mean() >= 0.10]
    print(f"training tumours: {len(logged)} | gene symbols: {logged.shape[1]:,} | used for PCA: {active.shape[1]:,}")
    pca = PCA(n_components=5, random_state=42)
    pcs = pca.fit_transform(active.to_numpy())
    share = pca.explained_variance_ratio_
    print("share of total variation per PC:", share.round(3).tolist())

    fig, axes = plt.subplots(2, 2, figsize=(11, 9))
    for ax, column in zip(axes.flat, RECEPTORS + ["hospital"]):
        values = samples[column]
        order = list(values.value_counts().index[:4]) if column == "hospital" else [0, 1]
        other = ~values.isin(order)
        ax.scatter(*pcs[other.to_numpy(), :2].T, s=8, c="#c4c4c4",
                   label=f"{'other' if column == 'hospital' else 'missing'} ({other.sum()})")
        for name, colour in zip(order, COLOURS):
            mask = (values == name).to_numpy()
            text = name if column == "hospital" else ("negative", "positive")[name]
            ax.scatter(*pcs[mask, :2].T, s=10, c=colour, label=f"{text} ({mask.sum()})")
        ax.set(title=column.upper() if column != "hospital" else "Hospital (4 largest)",
               xlabel=f"PC1 ({share[0]:.0%})", ylabel=f"PC2 ({share[1]:.0%})")
        ax.legend(frameon=False, fontsize=8)
    fig.suptitle("PCA of 765 training tumours")
    fig.tight_layout()
    fig.savefig("figures/05_pca.png", dpi=130)

    rows = []
    for factor in RECEPTORS + ["hospital", "plate", "preservation"]:
        use = samples[factor].notna().to_numpy()
        groups = samples.loc[use, factor]
        row = {"factor": factor, "samples": int(use.sum()), "groups": groups.nunique(),
               "chance": (groups.nunique() - 1) / (use.sum() - 1)}
        row.update({f"PC{i + 1}": explained(pcs[use, i], groups) for i in range(5)})
        rows.append(row)
    table = pd.DataFrame(rows)
    table.to_csv("results/05_pc_factors.tsv", sep="\t", index=False)
    print("\nshare of each PC explained by each factor")
    print(table.round(2).to_string(index=False))

    print("\nlabels by the 6 largest hospitals (share of known that is the rare class)")
    large = samples["hospital"].value_counts().head(6).index
    rows = []
    for hospital in list(large) + ["all"]:
        part = samples if hospital == "all" else samples[samples["hospital"] == hospital]
        row = {"hospital": hospital, "tumours": len(part)}
        for r, rare in [("er", 0), ("pr", 0), ("her2", 1)]:
            known = part[r].dropna()
            row[f"{r}_rare"] = round(float((known == rare).mean()), 2)
            row[f"{r}_missing"] = int(part[r].isna().sum())
        row.update({f"her2_{s}": int((part["her2_source"] == s).sum()) for s in ["FISH", "IHC", "none"]})
        rows.append(row)
    table = pd.DataFrame(rows)
    table.to_csv("results/05_label_by_hospital.tsv", sep="\t", index=False)
    print(table.to_string(index=False))

    print("\njoin check: median log2(FPKM+0.1) of each receptor gene by its own label")
    fig, axes = plt.subplots(1, 3, figsize=(10, 4))
    for ax, r in zip(axes, RECEPTORS):
        values = logged[GENE[r]].to_numpy()
        groups = [values[(samples[r] == k).to_numpy()] for k in (0, 1)]
        ax.boxplot(groups, tick_labels=["negative", "positive"])
        ax.set(title=f"{GENE[r]} by {r.upper()} label", ylabel="log2(FPKM + 0.1)")
        print(f"{GENE[r]}: negative {np.median(groups[0]):.2f} (n={len(groups[0])}), "
              f"positive {np.median(groups[1]):.2f} (n={len(groups[1])})")
    fig.tight_layout()
    fig.savefig("figures/05_genes.png", dpi=130)


if __name__ == "__main__":
    self_test() if "--self-test" in sys.argv else main()
