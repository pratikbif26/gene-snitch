"""Step 3: TCGA tumours with their old train/test set and receptor labels. Run from subtype/."""
import hashlib
import sys
from pathlib import Path

import pandas as pd

SPLIT = Path("../results/split.tsv")
COLUMNS = ["file_id", "patient_id", "sample_id", "set", "er", "pr", "her2", "her2_source", "borderline", "group"]


def join(samples, split, labels):
    tumours = samples[samples["label"] == "tumor"]
    assert tumours["patient_id"].is_unique, "more than one tumour for a patient"
    assert split["patient_id"].is_unique, "patient on both sides"
    out = tumours.merge(split, on="patient_id", how="left", validate="1:1")
    assert out["set"].notna().all(), "tumour without a set"
    out = out.merge(labels, on="patient_id", how="left", validate="1:1", indicator="found")
    missing = out.loc[out["found"] == "left_only", "patient_id"].tolist()
    return out[COLUMNS], missing


def self_test():
    samples = pd.DataFrame({"file_id": ["f1", "f2", "f3"], "patient_id": ["a", "a", "b"],
                            "sample_id": ["s1", "s2", "s3"], "label": ["tumor", "normal", "tumor"]})
    split = pd.DataFrame({"patient_id": ["a", "b"], "set": ["train", "test"]})
    labels = pd.DataFrame({"patient_id": ["a"], "er": [1], "pr": [0], "her2": [0],
                           "her2_source": ["IHC"], "borderline": [0], "group": ["HR+ HER2 negative"]})
    out, missing = join(samples, split, labels)
    assert out["file_id"].tolist() == ["f1", "f3"] and missing == ["b"] and pd.isna(out["er"].iloc[1])
    try:
        join(samples, pd.DataFrame({"patient_id": ["a", "a", "b"], "set": ["train", "test", "test"]}), labels)
    except AssertionError:
        print("self-test passed")
    else:
        raise AssertionError("a patient on both sides was accepted")


def main():
    samples = pd.read_csv("../results/samples.tsv", sep="\t")
    out, missing = join(samples, pd.read_csv(SPLIT, sep="\t"),
                        pd.read_csv("results/tcga_labels.tsv", sep="\t"))
    sets = out["set"].value_counts().to_dict()
    print("tumours:", len(out), sets, "| without a clinical row:", missing)
    assert len(out) == 1093 and sets == {"train": 765, "test": 328}
    print("patients on both sides:", len(set(out.loc[out["set"] == "train", "patient_id"])
                                         & set(out.loc[out["set"] == "test", "patient_id"])))
    print("split.tsv sha256:", hashlib.sha256(SPLIT.read_bytes()).hexdigest())
    out.to_csv("results/samples_labels.tsv", sep="\t", index=False)
    for name, part in out.groupby("set"):
        print(f"\n{name}:")
        for r in ["er", "pr", "her2"]:
            print(f"  {r}: positive {int((part[r] == 1).sum())}, negative {int((part[r] == 0).sum())}, "
                  f"missing {int(part[r].isna().sum())}")
        print("  groups:", part["group"].value_counts(dropna=False).to_dict())
        print("  borderline:", int(part["borderline"].sum()))


if __name__ == "__main__":
    self_test() if "--self-test" in sys.argv else main()
