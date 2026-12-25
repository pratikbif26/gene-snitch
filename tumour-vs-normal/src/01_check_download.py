"""Check that every file in the GDC manifest was downloaded intact."""
import csv
import hashlib
import sys
from pathlib import Path


def check(manifest, data_dir):
    """Return (number of files in the manifest, list of problems)."""
    with open(manifest, newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    problems = []
    for row in rows:
        path = Path(data_dir) / row["id"] / row["filename"]
        if not path.is_file():
            problems.append((row["id"], "missing"))
        # MD5 is a fingerprint of the file's contents; any change alters it.
        elif hashlib.md5(path.read_bytes()).hexdigest() != row["md5"]:
            problems.append((row["id"], "damaged"))
    return len(rows), problems


if __name__ == "__main__":
    manifest, data_dir = sys.argv[1], sys.argv[2]
    total, problems = check(manifest, data_dir)
    missing = sum(1 for _, why in problems if why == "missing")
    print(f"in manifest: {total}")
    print(f"intact:      {total - len(problems)}")
    print(f"missing:     {missing}")
    print(f"damaged:     {len(problems) - missing}")
    sys.exit(1 if problems else 0)
