"""Download the TCGA clinical file and both GEO studies into data/. Skips files already there."""
import hashlib
import urllib.request
from pathlib import Path

GEO = "https://ftp.ncbi.nlm.nih.gov/geo/series/"
FILES = {
    "clinical_patient_brca.txt": "https://api.gdc.cancer.gov/data/8162d394-8b64-4da2-9f5b-d164c54b9608",
    "GSE81538_series_matrix.txt.gz": GEO + "GSE81nnn/GSE81538/matrix/GSE81538_series_matrix.txt.gz",
    "GSE81538_pathology_consensus_key.xlsx": GEO + "GSE81nnn/GSE81538/suppl/GSE81538_pathology_consensus_key.xlsx",
    "GSE81538_expression.csv.gz": GEO + "GSE81nnn/GSE81538/suppl/GSE81538_gene_expression_405_transformed.csv.gz",
    "GSE96058-GPL11154_series_matrix.txt.gz": GEO + "GSE96nnn/GSE96058/matrix/GSE96058-GPL11154_series_matrix.txt.gz",
    "GSE96058-GPL18573_series_matrix.txt.gz": GEO + "GSE96nnn/GSE96058/matrix/GSE96058-GPL18573_series_matrix.txt.gz",
    "GSE96058_expression.csv.gz": GEO + "GSE96nnn/GSE96058/suppl/GSE96058_gene_expression_3273_samples_and_136_replicates_transformed.csv.gz",
}
CLINICAL_MD5 = "f271f56d44b62d41bd6ddb0d26e525b4"

for name, url in FILES.items():
    path = Path("data") / name
    if not path.exists():
        part = path.with_name(name + ".part")
        with urllib.request.urlopen(url, timeout=300) as response, open(part, "wb") as out:
            expected, got = int(response.headers.get("Content-Length") or 0), 0
            while chunk := response.read(1 << 20):
                out.write(chunk)
                got += len(chunk)
        assert not expected or got == expected, f"{name}: {got} of {expected} bytes"
        part.rename(path)
    print(f"{name}: {path.stat().st_size:,} bytes", flush=True)

assert hashlib.md5(Path("data/clinical_patient_brca.txt").read_bytes()).hexdigest() == CLINICAL_MD5
print("clinical file matches GDC md5")
