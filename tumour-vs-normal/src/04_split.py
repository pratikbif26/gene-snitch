"""Lock away 30% of patients for the final test. Refuses to redo an existing split.

Run from the project folder. `--self-test` checks the split on made-up patients.
"""
import sys
from pathlib import Path

import pandas as pd
from sklearn.model_selection import train_test_split

SPLIT = Path("results/split.tsv")


def split_patients(samples):
    """One row per patient: train or test. A patient's samples stay together."""
    has_normal = samples.groupby("patient_id")["label"].apply(lambda s: "normal" in set(s))
    train, test = train_test_split(has_normal.index.to_numpy(), test_size=0.3,
                                   stratify=has_normal, random_state=42)
    sets = {**dict.fromkeys(train, "train"), **dict.fromkeys(test, "test")}
    return pd.DataFrame({"patient_id": has_normal.index,
                         "set": [sets[p] for p in has_normal.index]})


def self_test():
    rows = [(f"P{i}", "tumor") for i in range(100)] + [(f"P{i}", "normal") for i in range(20)]
    samples = pd.DataFrame(rows, columns=["patient_id", "label"])
    split = split_patients(samples)
    assert split["patient_id"].is_unique and len(split) == 100
    merged = samples.merge(split, on="patient_id")
    assert ((merged["set"] == "test") & (merged["label"] == "normal")).sum() == 6
    assert split.equals(split_patients(samples.sample(frac=1, random_state=1)))
    print("self-test passed")


def main():
    if SPLIT.exists():
        sys.exit(f"{SPLIT} already exists and must never change.")
    samples = pd.read_csv("results/samples.tsv", sep="\t")
    split = split_patients(samples)
    split.to_csv(SPLIT, sep="\t", index=False)
    merged = samples.merge(split, on="patient_id", validate="many_to_one")
    print(pd.crosstab(merged["set"], merged["label"], margins=True))
    sides = merged.groupby("patient_id")["set"].nunique()
    print("patients on both sides:", (sides > 1).sum())


if __name__ == "__main__":
    self_test() if "--self-test" in sys.argv else main()
