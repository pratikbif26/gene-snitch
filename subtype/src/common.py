"""Loading and preparing expression, shared by later steps. Run scripts from subtype/."""
import glob
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.base import BaseEstimator, TransformerMixin
from sklearn.metrics import average_precision_score, cohen_kappa_score
from sklearn.model_selection import StratifiedKFold

RECEPTORS = ["er", "pr", "her2"]
GENE = {"er": "ESR1", "pr": "PGR", "her2": "ERBB2"}


def to_log(fpkm):
    """The GEO files are log2(FPKM + 0.1), so TCGA gets the same."""
    return np.log2(fpkm + 0.1)


def read_fpkm(path):
    table = pd.read_csv(path, sep="\t", comment="#", usecols=["gene_id", "gene_name", "fpkm_unstranded"])
    return table[~table["gene_id"].str.startswith("N_")].reset_index(drop=True)


def by_symbol(values, gene_ids, names):
    """Drop _PAR_Y copies, then add up FPKM of rows that share a gene symbol."""
    keep = ~pd.Series(gene_ids).str.contains("_PAR_Y").to_numpy()
    table = pd.DataFrame(values[:, keep], columns=np.asarray(names)[keep])
    return table.T.groupby(level=0).sum().T


def tcga_log(file_ids):
    """log2(FPKM + 0.1), rows = the given file IDs in that order, columns = gene symbols."""
    sheet = pd.read_csv(glob.glob("../data/tables/gdc_sample_sheet*.tsv")[0], sep="\t").set_index("File ID")
    genes, matrix = None, None
    for row, file_id in enumerate(file_ids):
        table = read_fpkm(Path("../data") / file_id / sheet.at[file_id, "File Name"])
        if genes is None:
            genes = table[["gene_id", "gene_name"]]
            matrix = np.zeros((len(file_ids), len(genes)), dtype=np.float32)
        assert table["gene_id"].equals(genes["gene_id"]), f"gene list differs: {file_id}"
        matrix[row] = table["fpkm_unstranded"].to_numpy()
    out = to_log(by_symbol(matrix, genes["gene_id"], genes["gene_name"]))
    out.index = pd.Index(file_ids, name="file_id")
    return out


class LowGeneFilter(TransformerMixin, BaseEstimator):
    """Keep genes with FPKM >= 1 in at least 10% of the samples it is fitted on."""

    def fit(self, X, y=None):
        # The tiny tolerance keeps FPKM exactly 1 on the right side after float32 rounding.
        self.keep_ = (np.asarray(X) >= to_log(1.0) - 1e-5).mean(axis=0) >= 0.10
        return self

    def transform(self, X):
        return np.asarray(X)[:, self.keep_]


# --- Shared by steps 7 to 12 ---------------------------------------------------
# "rare" is the answer being ranked: ER negative, PR negative, HER2 positive.
# A score is always higher for "more likely rare".

# cutoffs.json holds cut-offs on this "higher = rarer" score: the gene value is SIGN * cut-off.
SIGN = {"er": -1, "pr": -1, "her2": 1}  # direction of the receptor gene


def rare_of(receptor, labels):
    """1 for the rare answer. `labels` is 1 = receptor positive, 0 = negative."""
    labels = np.asarray(labels).astype(int)
    return labels if receptor == "her2" else 1 - labels


def load_train(receptor):
    """Training tumours that have this label. Cannot load test or outside data."""
    info = pd.read_csv("results/samples_labels.tsv", sep="\t")
    test_patients = set(info.loc[info["set"] == "test", "patient_id"])
    info = info[info["set"] == "train"]
    X = pd.read_parquet("results/x_tcga_train.parquet")
    assert X.index.tolist() == info["file_id"].tolist(), "rows do not line up"
    known = info[receptor].notna().to_numpy()
    patients = info.loc[known, "patient_id"].to_numpy()
    assert not set(patients) & test_patients, "test patient in training"
    return X[known], rare_of(receptor, info.loc[known, receptor]), patients


def folds(rare):
    splitter = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
    return list(splitter.split(np.zeros(len(rare)), rare))


def best_cut(values, rare, sign=1):
    """Threshold on sign * values with the highest kappa (rare if score >= threshold).

    Candidates are midpoints of neighbouring distinct values. Ties: the middle one, the lower
    value if there are two middles.
    """
    values = np.asarray(values, dtype=float)
    unique = np.unique(values)
    cuts = (unique[:-1] + unique[1:]) / 2
    kappas = np.array([cohen_kappa_score(rare, sign * values >= sign * cut) for cut in cuts])
    tied = np.flatnonzero(kappas >= kappas.max() - 1e-12)
    return float(sign * cuts[tied[(len(tied) - 1) // 2]])


def measures(receptor, rare, score, threshold):
    """Sensitivity = receptor-positive found; specificity = receptor-negative cleared."""
    rare = np.asarray(rare)
    called = np.asarray(score) >= threshold
    positive = rare == 1 if receptor == "her2" else rare == 0
    called_positive = called if receptor == "her2" else ~called
    return {"sensitivity": float(called_positive[positive].mean()),
            "specificity": float((~called_positive[~positive]).mean()),
            "pr_auc": float(average_precision_score(rare, score)),
            "kappa": float(cohen_kappa_score(rare, called)),
            "positives_missed": int((~called_positive[positive]).sum()),
            "negatives_missed": int(called_positive[~positive].sum()),
            "n": len(rare), "n_rare": int(rare.sum())}
