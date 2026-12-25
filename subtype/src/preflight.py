"""Format check before step 10. Loads inputs and the authors' call fields; scores nothing."""
import sys

sys.path.insert(0, "src")
from score import authors_calls, check_freeze, load

for name in ["tcga", "gse81538", "gse96058"]:
    X, info = load(name)
    print(name, X.shape, info.shape)
calls = authors_calls()
tumours = load("gse96058")[1]["id"]
assert len(tumours) == 3273 and tumours.isin(calls.index).all() and calls.index.is_unique, "tumour names missing"
values = calls.loc[tumours].stack().dropna()
assert values.isin([0, 1]).all(), "call is not 0, 1 or missing"
print("authors' call fields present:", calls.columns.tolist())
print(f"all 3,273 tumour names present; values are 0, 1 or missing")
print(f"freeze intact: {check_freeze()} files unchanged")
