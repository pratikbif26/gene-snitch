"""Step 2: ER, PR and HER2 labels for TCGA. Run from subtype/. `--self-test` uses made-up rows."""
import sys

import numpy as np
import pandas as pd

YES_NO = {"Positive": 1, "Negative": 0}
EXPECTED = {"HR+ HER2 negative": 608, "HER2 positive": 185, "triple negative": 161, "not enough results": 143}


def make_labels(clin):
    """One row per patient: er, pr, her2 (1, 0 or missing), which HER2 test, borderline, group."""
    fish = clin["her2_fish_status"].map(YES_NO)
    ihc = clin["her2_status_by_ihc"].map(YES_NO)
    out = pd.DataFrame({
        "patient_id": clin["bcr_patient_barcode"],
        "er": clin["er_status_by_ihc"].map(YES_NO),
        "pr": clin["pr_status_by_ihc"].map(YES_NO),
        "her2": fish.fillna(ihc),
        "her2_source": np.where(fish.notna(), "FISH", np.where(ihc.notna(), "IHC", "none")),
        "borderline": ((clin["her2_ihc_score"] == "2+") | (clin["her2_status_by_ihc"] == "Equivocal")).astype(int),
    })
    out["group"] = np.select(
        [out["her2"] == 1,
         (out["her2"] == 0) & ((out["er"] == 1) | (out["pr"] == 1)),
         (out["her2"] == 0) & (out["er"] == 0) & (out["pr"] == 0)],
        ["HER2 positive", "HR+ HER2 negative", "triple negative"], "not enough results")
    return out


def self_test():
    rows = [("a", "Positive", "Positive", "Negative", "Positive", "3+"),     # FISH overrides IHC
            ("b", "Negative", "Negative", "Negative", "Equivocal", "[Not Available]"),  # equivocal FISH -> IHC
            ("c", "Positive", "Negative", "Equivocal", "Indeterminate", "2+"),  # both unclear
            ("d", "Negative", "[Not Evaluated]", "Negative", "[Not Evaluated]", "1+")]  # PR missing
    clin = pd.DataFrame(rows, columns=["bcr_patient_barcode", "er_status_by_ihc", "pr_status_by_ihc",
                                       "her2_status_by_ihc", "her2_fish_status", "her2_ihc_score"])
    out = make_labels(clin)
    assert out["her2"].iloc[[0, 1, 3]].tolist() == [1, 0, 0] and np.isnan(out["her2"].iloc[2])
    assert out["her2_source"].tolist() == ["FISH", "IHC", "none", "IHC"]
    assert out["borderline"].tolist() == [0, 0, 1, 0]
    assert out["group"].tolist() == ["HER2 positive", "triple negative", "not enough results", "not enough results"]
    print("self-test passed")


def main():
    # Rows 1 and 2 under the header are extra header rows.
    clin = pd.read_csv("data/clinical_patient_brca.txt", sep="\t", dtype=str).iloc[2:].reset_index(drop=True)
    assert len(clin) == 1097 and clin["bcr_patient_barcode"].is_unique
    out = make_labels(clin)
    out.to_csv("results/tcga_labels.tsv", sep="\t", index=False)
    for r in ["er", "pr", "her2"]:
        print(r, {"positive": int((out[r] == 1).sum()), "negative": int((out[r] == 0).sum()),
                  "missing": int(out[r].isna().sum())})
    print("HER2 answer from:", out["her2_source"].value_counts().to_dict())
    print("\nFISH (rows) by IHC (columns):")
    print(pd.crosstab(clin["her2_fish_status"], clin["her2_status_by_ihc"]).to_string())
    both = clin["her2_fish_status"].isin(YES_NO) & clin["her2_status_by_ihc"].isin(YES_NO)
    print("clear FISH and clear IHC disagree:",
          int((clin.loc[both, "her2_fish_status"] != clin.loc[both, "her2_status_by_ihc"]).sum()), "of", int(both.sum()))
    print("borderline by final HER2:", out.loc[out["borderline"] == 1, "her2"].value_counts(dropna=False).to_dict())
    got = out["group"].value_counts().to_dict()
    print("\ngroups:", got, "\nexpected:", EXPECTED)
    print("MATCH" if got == EXPECTED else f"DIFFERENCE: { {k: got.get(k, 0) - v for k, v in EXPECTED.items()} }")


if __name__ == "__main__":
    self_test() if "--self-test" in sys.argv else main()
