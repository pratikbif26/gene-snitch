"""Apply the sample rules: drop metastatic and FFPE, one sample per patient and type.

Run from the project folder. `--self-test` checks the rules on made-up rows.
"""
import glob
import json
import sys
import time
import urllib.request
from pathlib import Path

import pandas as pd

ALIQUOTS = Path("data/tables/file_aliquots.tsv")


def fetch_aliquots(file_ids):
    """Ask the public GDC API which aliquot each count file came from."""
    body = json.dumps({
        "filters": {"op": "in", "content": {"field": "file_id", "value": list(file_ids)}},
        "fields": "file_id,associated_entities.entity_submitter_id",
        "size": len(file_ids),
    }).encode()
    request = urllib.request.Request("https://api.gdc.cancer.gov/files", body,
                                     {"Content-Type": "application/json"})
    for attempt in range(10):  # GDC drops connections now and then
        try:
            with urllib.request.urlopen(request, timeout=120) as response:
                hits = json.load(response)["data"]["hits"]
            break
        except OSError:
            if attempt == 9:
                raise
            time.sleep(10)
    assert all(len(h["associated_entities"]) == 1 for h in hits), "file with several aliquots"
    return pd.DataFrame({"File ID": [h["file_id"] for h in hits],
                         "aliquot_id": [h["associated_entities"][0]["entity_submitter_id"] for h in hits]})


def select(sheet):
    """Return (kept rows, excluded rows with a reason). Uses no expression values."""
    sheet = sheet.copy()
    sheet["reason"] = ""
    sheet.loc[sheet["Preservation Method"] == "FFPE", "reason"] = "FFPE"
    sheet.loc[sheet["Tumor Descriptor"] == "Metastatic", "reason"] = "metastatic"
    # Fixed rule, set before seeing expression: first by sample ID, then aliquot ID.
    eligible = sheet[sheet["reason"] == ""].sort_values(["Sample ID", "aliquot_id"])
    extra = eligible[eligible.duplicated(["Case ID", "Tissue Type"])].index
    sheet.loc[extra, "reason"] = "extra file for same patient and type"
    return sheet[sheet["reason"] == ""].drop(columns="reason"), sheet[sheet["reason"] != ""]


def check_barcodes(sheet):
    code = sheet["Sample ID"].str.split("-").str[3].str[:2]
    expected = sheet["Tumor Descriptor"].map(
        {"Primary": "01", "Metastatic": "06", "Not Applicable": "11"})
    assert (code == expected).all(), "barcode disagrees with label"
    assert ((sheet["Tissue Type"] == "Normal") == (code == "11")).all(), "tissue type disagrees"
    assert all(a.startswith(s) for a, s in zip(sheet["aliquot_id"], sheet["Sample ID"])), "aliquot mismatch"
    assert all(s.startswith(c) for s, c in zip(sheet["Sample ID"], sheet["Case ID"])), "patient mismatch"


def self_test():
    rows = [("f1", "P1", "P1-x-y-01A", "Tumor", "Primary", "OCT", "B"),
            ("f2", "P1", "P1-x-y-01A", "Tumor", "Primary", "OCT", "A"),
            ("f3", "P1", "P1-x-y-11A", "Normal", "Not Applicable", "OCT", "C"),
            ("f4", "P2", "P2-x-y-01A", "Tumor", "Primary", "FFPE", "D"),
            ("f5", "P2", "P2-x-y-01B", "Tumor", "Primary", "Unknown", "E"),
            ("f6", "P3", "P3-x-y-06A", "Tumor", "Metastatic", "OCT", "F")]
    sheet = pd.DataFrame(rows, columns=["File ID", "Case ID", "Sample ID", "Tissue Type",
                                        "Tumor Descriptor", "Preservation Method", "aliquot_id"])
    kept, excluded = select(sheet)
    assert sorted(kept["File ID"]) == ["f2", "f3", "f5"]
    assert dict(zip(excluded["File ID"], excluded["reason"])) == {
        "f1": "extra file for same patient and type", "f4": "FFPE", "f6": "metastatic"}
    print("self-test passed")


def main():
    sheet = pd.read_csv(glob.glob("data/tables/gdc_sample_sheet*.tsv")[0], sep="\t")
    if not ALIQUOTS.exists():
        fetch_aliquots(sheet["File ID"]).to_csv(ALIQUOTS, sep="\t", index=False)
    sheet = sheet.merge(pd.read_csv(ALIQUOTS, sep="\t"), on="File ID", how="left", validate="1:1")
    assert sheet["aliquot_id"].notna().all(), "files without an aliquot ID"
    check_barcodes(sheet)
    kept, excluded = select(sheet)

    counts = pd.read_parquet("results/counts.parquet")
    clean = counts.loc[kept["File ID"]]
    samples = pd.DataFrame({
        "file_id": kept["File ID"], "patient_id": kept["Case ID"],
        "sample_id": kept["Sample ID"], "aliquot_id": kept["aliquot_id"],
        "label": kept["Tissue Type"].str.lower(),
        "preservation": kept["Preservation Method"],
        "total_reads": clean.sum(axis=1).to_numpy()})
    assert not samples.duplicated(["patient_id", "label"]).any()

    clean.to_parquet("results/clean_counts.parquet")
    samples.to_csv("results/samples.tsv", sep="\t", index=False)
    excluded.to_csv("results/exclusions.tsv", sep="\t", index=False)

    print("excluded:", excluded["reason"].value_counts().to_dict())
    print("kept:", samples["label"].value_counts().to_dict(), "| patients:", samples["patient_id"].nunique())
    with_normal = set(samples.loc[samples["label"] == "normal", "patient_id"])
    with_tumor = set(samples.loc[samples["label"] == "tumor", "patient_id"])
    print("normals without a tumour from the same patient:", len(with_normal - with_tumor))
    print("preservation:", samples.groupby(["label", "preservation"]).size().to_dict())
    print(samples.groupby("label")["total_reads"].describe()[["min", "50%", "max"]].astype(int))
    assert samples["label"].value_counts().to_dict() == {"tumor": 1093, "normal": 113}, "counts differ from the PDF"


if __name__ == "__main__":
    self_test() if "--self-test" in sys.argv else main()
