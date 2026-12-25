"""Step 9C: record the SHA-256 of everything scoring depends on. Refuses to overwrite."""
import hashlib
import json
import re
from pathlib import Path

import pandas as pd
import sklearn

from common import RECEPTORS
from score import FILES, FROZEN

assert pd.read_csv("results/shuffled.tsv", sep="\t")["passed"].all(), "leak check did not pass"


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


paths = ([f"results/model_{r}.joblib" for r in RECEPTORS]
         + ["results/cutoffs.json", "src/common.py", "src/score.py", "src/s04_outside.py",
            "results/genes_shared.txt", "../results/split.tsv", "results/samples_labels.tsv",
            "results/x_tcga_train.parquet", "results/x_tcga_test.parquet", "results/x_gse81538.parquet",
            "results/x_gse96058.parquet", "results/gse81538_labels.tsv", "results/gse96058_labels.tsv"]
         + ["data/" + name for name in FILES["GSE96058"][0]])
files = {p: sha(p) for p in paths}
for digest, path in re.findall(r"^sha256 (\w+)  (\S+)$", Path("results/s06.log").read_text(), re.M):
    assert files.get(path, sha(path)) == digest, f"changed since step 6: {path}"
split = re.search(r"split.tsv sha256: (\w+)", Path("results/s03.log").read_text()).group(1)
assert files["../results/split.tsv"] == split, "split changed since step 3"
with open(FROZEN, "x") as handle:
    json.dump({"sklearn": sklearn.__version__, "files": files}, handle, indent=1)
print(f"frozen {len(files)} files; frozen.json sha256 {sha(FROZEN)}")
