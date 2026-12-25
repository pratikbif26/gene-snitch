# Breast tumour vs adjacent normal classifier

A learning project using public gene-activity data. **Not a diagnostic tool.** Results and limits are in [report.md](report.md), the plan in [PLAN.md](PLAN.md) and step-by-step lessons in `lessons/`.

## Limits in brief
Part of the success reflects cell mix such as fat. The "normal" samples are tissue next to tumours. The external data has only two breast cancer subtypes.

## Folders
| Folder | Holds |
|---|---|
| `src/` | One script per step |
| `results/` | Small result tables and the saved model |
| `figures/`, `notes/`, `lessons/` | Plot, written findings, lessons |
| `data/` | Downloads. Not in Git |

## Repeat the work
Run everything from the project folder. These steps have not been rehearsed on a fresh copy.

**1. Set up**
```bash
uv venv .venv --python 3.13
uv pip install --python .venv/bin/python -r requirements.txt
mkdir -p data/tables data/external results figures
```

**2. Move the saved results aside.** The split, test and external scripts refuse to overwrite their results.
```bash
mv results saved_results && mkdir results
```

**3. Download**
- Count files: get `gdc-client` from the GDC website, then `gdc-client download -m gdc_manifest*.txt -d data`. Rerun it if connections drop, and check with `.venv/bin/python src/01_check_download.py gdc_manifest*.txt data`.
- From portal.gdc.cancer.gov, the Sample Sheet, Clinical and Biospecimen files for the same 1,231 files. Put them in `data/tables/`.
- Gene list and external study:
```bash
base=https://recount-opendata.s3.amazonaws.com/recount3/release/human
curl -fL -o data/tables/recount3_G026.gtf.gz $base/annotations/gene_sums/human.gene_sums.G026.gtf.gz
curl -fL -o data/external/sra.gene_sums.SRP042620.G026.gz $base/data_sources/sra/gene_sums/20/SRP042620/sra.gene_sums.SRP042620.G026.gz
curl -fL -o data/external/sra.sra.SRP042620.MD.gz $base/data_sources/sra/metadata/20/SRP042620/sra.sra.SRP042620.MD.gz
```

**4. Run the scripts in order**
```bash
for s in 02_gene_table 03_clean_samples 04_split 05_batch_cellmix preprocess 07_baselines 08_train 09_leak_checks 10_final_test 11_interpret 12_external; do
  .venv/bin/python src/$s.py || break
done
.venv/bin/python src/09_leak_checks.py --extra
```
Every script in that loop also has a `--self-test` option that uses made-up data (`01_check_download.py` has none). Future-version warnings from scikit-learn are expected.
