"""Run the frozen model on another lab's data (GSE58135, via recount3). No retraining.

Run from the project folder. `--check` compares genes and units and predicts nothing.
`--self-test` uses made-up data. With no option it scores the data ONCE.
"""
import sys
from importlib import import_module
from pathlib import Path

import joblib
import numpy as np
import pandas as pd

from evaluate import load
from preprocess import bare_id, log_cpm, shared_gene_ids

SUMS = "data/external/sra.gene_sums.SRP042620.G026.gz"
META = "data/external/sra.sra.SRP042620.MD.gz"
SCORES = Path("results/external_scores.tsv")


def group_of(attributes):
    """tumour / normal / None (left out), from the study's source_name."""
    source = dict(part.split(";;", 1) for part in attributes.split("|"))["source_name"]
    if source.endswith("Breast Cancer Primary Tumor"):
        return "tumor"
    if source.startswith("Uninvolved Breast Tissue Adjacent to"):
        return "normal"
    return None


def rename_to_ours(theirs, our_ids):
    """Their columns, matched by Ensembl ID without version and given our IDs. PAR_Y dropped."""
    theirs = theirs[[c for c in theirs.columns if "_PAR_Y" not in c]]
    theirs = theirs.rename(columns=bare_id)
    assert theirs.columns.is_unique, "duplicate genes in external data"
    missing = [g for g in our_ids if bare_id(g) not in theirs.columns]
    assert not missing, f"{len(missing)} shared genes missing from external data"
    out = theirs[[bare_id(g) for g in our_ids]]
    out.columns = our_ids
    return out


def load_external(our_ids):
    meta = pd.read_csv(META, sep="\t")
    meta["label"] = meta["sample_attributes"].map(group_of)
    sums = pd.read_csv(SUMS, sep="\t", comment="#").set_index("gene_id").T
    used = meta[meta["label"].notna()].reset_index(drop=True)
    return meta, used, rename_to_ours(sums.loc[used["external_id"]], our_ids)


def self_test():
    assert group_of("source_name;;ER+ Breast Cancer Primary Tumor|tissue;;x") == "tumor"
    assert group_of("source_name;;Uninvolved Breast Tissue Adjacent to TNBC Primary Tumor") == "normal"
    assert group_of("source_name;;Breast Cancer Cell Line") is None
    theirs = pd.DataFrame({"G2.1": [2], "G1.9": [1], "G1.9_PAR_Y": [7]})
    out = rename_to_ours(theirs, ["G1.3", "G2.4"])
    assert out.columns.tolist() == ["G1.3", "G2.4"] and out.iloc[0].tolist() == [1, 2]
    # CPM does not change when a whole sample is multiplied, e.g. by the read length.
    a = pd.DataFrame({"x": [3.0], "y": [7.0]})
    assert np.allclose(log_cpm(a, ["x", "y"]), log_cpm(a * 100, ["x", "y"]))
    print("self-test passed")


def check():
    """Compare genes and units. No model predictions, no comparison by label."""
    _, train_counts, _ = load("train")
    shared = shared_gene_ids(train_counts.columns)
    model = joblib.load("results/model.joblib")["model"]
    kept = np.array(shared)[model[0]["filter"].keep_]
    used = kept[model[-1].coef_[0] != 0]
    meta, samples, counts = load_external(shared)
    print(f"runs in study: {len(meta)}; used: {samples['label'].value_counts().to_dict()}; "
          f"left out: {meta['label'].isna().sum()}")
    print(f"shared genes found: {counts.shape[1]:,} of {len(shared):,}; model genes found: "
          f"{sum(g in counts.columns for g in used)} of {len(used)}")
    print("missing values:", int(counts.isna().sum().sum()), "| negative:", int((counts < 0).sum().sum()))
    ours, theirs = train_counts[shared].sum(axis=1), counts.sum(axis=1)
    print(f"total per sample, median: ours {ours.median():,.0f} reads; theirs {theirs.median():,.0f} "
          f"(ratio {theirs.median() / ours.median():.0f})")
    print("read layout:", samples["library_layout"].value_counts().to_dict(),
          "| spot length:", samples["spot_length"].value_counts().to_dict())
    a, b = log_cpm(train_counts, shared), log_cpm(counts, shared)
    on = model[0]["filter"].keep_
    ma, mb = np.median(a[:, on], axis=0), np.median(b[:, on], axis=0)
    print(f"{on.sum():,} genes used by the filter: correlation of median expression "
          f"{np.corrcoef(ma, mb)[0, 1]:.3f}; typical (median) difference {np.median(mb - ma):+.2f} log2 units")
    names = pd.read_csv("results/genes.tsv", sep="\t").set_index("gene_id")["gene_name"]
    idx = [shared.index(g) for g in used]
    table = pd.DataFrame({"gene": names.loc[used].to_numpy(),
                          "ours": np.median(a[:, idx], axis=0), "theirs": np.median(b[:, idx], axis=0),
                          "theirs_zero_share": (b[:, idx] == 0).mean(axis=0)})
    table["difference"] = table["theirs"] - table["ours"]
    print(table.round(2).to_string(index=False))
    by = pd.DataFrame({"gene": table["gene"], "weight": model[-1].coef_[0][model[-1].coef_[0] != 0]})
    for label, is_normal in [("tumor", False), ("normal", True)]:
        ours_m = (train_counts.index.isin(load("train")[0].query("label == @label")["file_id"]))
        by[f"{label}_ours"] = np.median(a[ours_m][:, idx], axis=0)
        by[f"{label}_theirs"] = np.median(b[(samples["label"] == label).to_numpy()][:, idx], axis=0)
    print("\nsame-group medians (positive weight pushes towards normal):")
    print(by.round(2).to_string(index=False))
    print("samples with identical titles:", int(samples["sample_title"].duplicated().sum()))
    print("title examples by group:", {g: t["sample_title"].head(6).tolist() for g, t in samples.groupby("label")})


def run_once():
    """Score the frozen model and the baselines. Baselines learn from TCGA training data only."""
    if SCORES.exists():
        sys.exit(f"{SCORES} exists: the external data has already been scored.")
    test = import_module("10_final_test")
    base = import_module("07_baselines")
    _, train_counts, train_y = load("train")
    shared = shared_gene_ids(train_counts.columns)
    _, samples, counts = load_external(shared)
    y = (samples["label"] == "normal").astype(int).to_numpy()
    assert (y == 0).sum() == 84 and y.sum() == 51, "unexpected group sizes"
    share = train_counts[shared].sum(axis=1) / train_counts.sum(axis=1)
    print(f"cell-mix baseline note: shared genes hold {share.min():.1%} to {share.max():.1%} of training reads")

    saved = joblib.load("results/model.joblib")
    cuts = pd.read_csv("results/baselines.tsv", sep="\t").set_index("model")["threshold"]
    frozen = {"LASSO (final)": (saved["model"], counts, saved["threshold"])}
    held = base.baselines(counts)
    for name, (model, table) in base.baselines(train_counts).items():
        frozen[name] = (model.fit(table, train_y), held[name][1], cuts[name])

    # No patient IDs in this study, so each sample is resampled on its own.
    draws = [d for d in test.patient_resamples(samples["external_id"], test.RESAMPLES)]
    predictions = samples[["external_id", "sample_title", "label"]].copy()
    rows = []
    for name, (model, table, cut) in frozen.items():
        predictions[name] = model.predict_proba(table)[:, 1]
        rows.append({"model": name, "threshold": cut,
                     **test.score(y, predictions[name].to_numpy(), cut, draws)})
    pd.DataFrame(rows).to_csv(SCORES, sep="\t", index=False, mode="x")
    predictions.to_csv("results/external_predictions.tsv", sep="\t", index=False)
    for r in rows:
        print(f"\n{r['model']}: missed {r['tumours_missed']} of 84 tumours, {r['normals_missed']} of 51 normals")
        for m in ["sensitivity", "specificity", "pr_auc"]:
            exact = (f"  exact {r[m + '_exact_low']:.3f}-{r[m + '_exact_high']:.3f}"
                     if m != "pr_auc" else "")
            print(f"  {m:11s} {r[m]:.3f}  resampled {r[m + '_low']:.3f}-{r[m + '_high']:.3f}{exact}")


if __name__ == "__main__":
    if "--self-test" in sys.argv:
        self_test()
    elif "--check" in sys.argv:
        check()
    else:
        run_once()
