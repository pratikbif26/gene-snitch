"""Look for false clues (batch, preservation, cell mix) in TRAINING samples only.

Run from the project folder. `--self-test` checks the calculations on made-up values.
"""
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.metrics import roc_auc_score

# Marker genes: genes mostly switched on in one kind of cell.
MARKERS = {
    "immune": ["PTPRC", "CD2", "CD3E", "CD19", "MS4A1", "CD68", "LYZ", "NKG7"],
    "stromal": ["COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "ACTA2"],
    "fat": ["ADIPOQ", "FABP4", "PLIN1", "LEP", "CIDEC"],
    "epithelial": ["EPCAM", "KRT8", "KRT18", "KRT19", "CDH1"],
}
COLOURS = ["#257de0", "#f47230", "#00b894"]


def log_cpm(counts):
    return np.log2(counts.div(counts.sum(axis=1), axis=0) * 1e6 + 1)


def cell_scores(logged, genes):
    """Average marker-gene activity per sample. Learns nothing from other samples."""
    scores = {}
    for cell, names in MARKERS.items():
        ids = genes.loc[genes["gene_name"].isin(names), "gene_id"]
        assert len(ids) == len(names), f"marker genes not found once each: {cell}"
        scores[cell] = logged[ids].mean(axis=1)
    return pd.DataFrame(scores)


def explained(values, groups):
    """Share of the variation in `values` explained by which group a sample is in (0 to 1)."""
    values, groups = pd.Series(np.asarray(values)), pd.Series(np.asarray(groups))
    means = values.groupby(groups).transform("mean")
    return 1 - ((values - means) ** 2).sum() / ((values - values.mean()) ** 2).sum()


def self_test():
    assert explained([1, 1, 5, 5], ["a", "a", "b", "b"]) == 1
    assert explained([1, 5, 1, 5], ["a", "a", "b", "b"]) == 0
    logged = log_cpm(pd.DataFrame({"g1": [1, 0], "g2": [1, 4]}))
    assert np.isclose(logged.loc[1, "g2"], np.log2(1e6 + 1)) and logged.loc[1, "g1"] == 0
    print("self-test passed")


def plot(samples, pcs, share):
    fig, axes = plt.subplots(2, 2, figsize=(11, 9))
    panels = [("label", "Label"), ("preservation", "Preservation"),
              ("plate", "Plate (3 largest)"), ("site", "Tissue source site (3 largest)")]
    for ax, (column, title) in zip(axes.flat, panels):
        if column == "label":
            order = ["tumor", "normal"]
        else:
            order = list(samples[column].value_counts().index[:3 if column in ("plate", "site") else 2])
        other = ~samples[column].isin(order)
        if other.any():
            ax.scatter(*pcs[other.to_numpy(), :2].T, s=9, c="#c4c4c4", label="other")
        for name, colour in zip(order, COLOURS):
            mask = (samples[column] == name).to_numpy()
            ax.scatter(*pcs[mask, :2].T, s=11, c=colour, label=f"{name} ({mask.sum()})")
        ax.set(title=title, xlabel=f"PC1 ({share[0]:.0%} of variation)",
               ylabel=f"PC2 ({share[1]:.0%})")
        ax.legend(frameon=False, fontsize=8)
        ax.spines[["top", "right"]].set_visible(False)
    fig.suptitle("PCA of training samples only")
    fig.tight_layout()
    fig.savefig("figures/05_pca.png", dpi=130)


def main():
    samples = pd.read_csv("results/samples.tsv", sep="\t")
    split = pd.read_csv("results/split.tsv", sep="\t")
    samples = samples[samples["patient_id"].isin(split.loc[split["set"] == "train", "patient_id"])]
    samples = samples.reset_index(drop=True)
    assert len(samples) == 844, "unexpected number of training samples"
    samples["plate"] = samples["aliquot_id"].str.split("-").str[5]
    samples["site"] = samples["patient_id"].str.split("-").str[1]

    counts = pd.read_parquet("results/clean_counts.parquet").loc[samples["file_id"]]
    genes = pd.read_csv("results/genes.tsv", sep="\t")
    cpm_ok = counts.div(counts.sum(axis=1), axis=0) * 1e6 >= 1
    logged = log_cpm(counts)
    active = logged.loc[:, cpm_ok.mean() >= 0.10]
    print(f"training samples: {len(samples)} | genes used for PCA: {active.shape[1]:,}")
    pca = PCA(n_components=5, random_state=42)
    pcs = pca.fit_transform(active.to_numpy(dtype=np.float32))
    share = pca.explained_variance_ratio_
    plot(samples, pcs, share)

    print("\nshare of each PC explained by each factor (tumour samples only for batch factors)")
    tumour = (samples["label"] == "tumor").to_numpy()
    rows = []
    for factor in ["label", "preservation", "plate", "site"]:
        use = np.ones(len(samples), bool) if factor == "label" else tumour
        groups = samples.loc[use, factor]
        row = {"factor": factor, "groups": groups.nunique(),
               "chance": (groups.nunique() - 1) / (use.sum() - 1)}
        row.update({f"PC{i + 1}": explained(pcs[use, i], groups) for i in range(5)})
        rows.append(row)
    table = pd.DataFrame(rows)
    table.to_csv("results/05_pc_factors.tsv", sep="\t", index=False)
    print(table.round(2).to_string(index=False))
    print("PC share of total variation:", share.round(3).tolist())

    print("\nlabel by batch")
    for factor in ["plate", "site", "preservation"]:
        cross = pd.crosstab(samples[factor], samples["label"])
        cross.to_csv(f"results/05_label_by_{factor}.tsv", sep="\t")
        mixed = cross["normal"] > 0
        print(f"{factor}: {len(cross)} groups, {mixed.sum()} contain normals; they hold "
              f"{cross.loc[mixed, 'tumor'].sum() / cross['tumor'].sum():.0%} of tumours; "
              f"3 largest sources of normals: {cross['normal'].nlargest(3).to_dict()}")

    scores = cell_scores(logged, genes)
    scores.insert(0, "file_id", samples["file_id"].to_numpy())
    scores.to_csv("results/05_cellmix_train.tsv", sep="\t", index=False)
    print("\ncell-mix scores: median by label, and how well each separates alone")
    for cell in MARKERS:
        values = scores[cell].to_numpy()
        auc = roc_auc_score(tumour, values)
        print(f"{cell:11s} tumour {np.median(values[tumour]):5.2f}  normal "
              f"{np.median(values[~tumour]):5.2f}  AUC {max(auc, 1 - auc):.2f}")


if __name__ == "__main__":
    self_test() if "--self-test" in sys.argv else main()
