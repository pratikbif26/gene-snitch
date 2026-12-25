# Receptor subtype: ER, PR and HER2 from gene activity

> ⚠️ **Not a medical test.** This is a learning project. Do not use it to make decisions about anyone's health. It repeats a known, published problem and discovers nothing new.

## The question

Doctors describe a breast tumour partly by three proteins: ER, PR and HER2. From how active the tumour's genes are (RNA-seq), can a model give the same yes/no answers as the lab? And does a model that uses a few genes do better than one gene per receptor (ESR1, PGR, ERBB2)?

## Data

| Dataset | Role | Tumours | Who gave the answers |
|---|---|---|---|
| TCGA-BRCA | training | 765 | hospital records |
| TCGA-BRCA | held-back test | 328 | hospital records |
| [GSE81538](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE81538) (Sweden) | outside test | 405 | three pathologists |
| [GSE96058](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96058) (Sweden) | outside test, everyday patients | 3,273 | routine records |

Not every tumour has all three answers. Only open data is used, and the raw downloads are not stored here.

## Method

- Gene values are log2(FPKM + 0.1), using the 17,158 genes all datasets share.
- **One gene:** a single cut-off on ESR1, PGR or ERBB2.
- **Few genes:** LASSO and random forest were compared by 5-fold cross-validation. LASSO was chosen for all three, using 4 (ER), 5 (PR) and 4 (HER2) genes.
- Filtering, scaling and cut-offs were learned from training data only.
- Success marks were written down before any score. Models and cut-offs were then frozen, and each test dataset was scored once.

## Results

Scores are **kappa**: agreement with the lab beyond chance. 1 is perfect, 0 is chance.

### Against the success marks (GSE96058)

A mark is the published one-gene kappa minus 0.05.

| Receptor | Published / mark | One gene | Few genes | Gain from few genes (95% range) | Keep few genes? |
|---|---|---|---|---|---|
| ER | 0.73 / 0.68 | 0.73 met | 0.73 met | +0.002 (-0.024 to +0.028) | no |
| PR | 0.59 / 0.54 | 0.59 met | 0.63 met | +0.044 (+0.008 to +0.079) | yes |
| HER2 | 0.75 / 0.70 | 0.69 **not met** | 0.23 **not met** | -0.458 (-0.494 to -0.425) | no |

- **ER:** one gene is enough.
- **PR:** the few-gene model was a little better. The gain was not clear on the two smaller test sets.
- **HER2 missed its mark.** ERBB2 alone scored 0.686 against 0.70.
- **The few-gene HER2 model failed and should not be used.** At its fixed cut-off it called 1,219 HER2-negative tumours positive on GSE96058 and 200 on GSE81538. It still ranked tumours fairly well, so the cut-off did not carry over to the other lab. Why is not proven.

### All three test sets

| Receptor | Model | TCGA held-back | GSE81538 | GSE96058 |
|---|---|---|---|---|
| ER | one gene | 0.78 | 0.82 | 0.73 |
| ER | few genes | 0.79 | 0.85 | 0.73 |
| PR | one gene | 0.59 | 0.74 | 0.59 |
| PR | few genes | 0.63 | 0.80 | 0.63 |
| HER2 | one gene | 0.66 | 0.75 | 0.69 |
| HER2 | few genes | 0.59 | 0.19 | 0.23 |

Sensitivity, specificity, PR-AUC, ranges, borderline HER2 and error counts are in the [full report](report.md). The rules are in [PLAN.md](PLAN.md).

## Limits

- The TCGA test patients had been used once before, in the tumour-vs-normal project. The Swedish sets are the stronger test.
- TCGA HER2 answers are imperfect: two lab methods disagree in 15 of 182 patients.
- A processing batch effect is present in the training data and was not corrected.
- Hospitals may call ER and PR positive at different levels (1% or 10%).
- Whether the two Swedish studies share patients could not be checked.
- The main shuffled-label check passed for an empty reason (no gene got a weight). A second, looser check is the real evidence against a leak.
- **Step 8 (training) crashed and was redone.** The strictest setting gave every tumour the same number, and the script searched for a cut-off anyway. Only the code was fixed; the settings and rules did not change.
- **The whole pipeline has not been rerun from scratch**, and installing from `requirements.txt` has not been tested.

## How to run it

You need Python 3.13 and [uv](https://docs.astral.sh/uv/). First download the TCGA files by following the [tumour-vs-normal project](../tumour-vs-normal/): these scripts read its `data/` folder and its `results/split.tsv` and `results/samples.tsv`.

From the top of the repository, link those two folders so the scripts can find them:

```bash
ln -s tumour-vs-normal/data data
ln -s tumour-vs-normal/results results
```

Then set up, move the saved results aside (scores and the freeze are never overwritten), and run in order:

```bash
cd subtype
uv venv .venv --python 3.13
uv pip install --python .venv/bin/python -r requirements.txt
source .venv/bin/activate
mv results results.saved
mkdir -p results data figures

python src/download.py
python src/inspect_files.py
python src/s02_labels.py  > results/s02.log
python src/s03_join.py    > results/s03.log
python src/s04_outside.py
python src/s05_explore.py
python src/s06_prepare.py > results/s06.log
python src/s07_baselines.py
python src/s08_train.py
python src/s09_leak.py
python src/freeze.py
python src/preflight.py
for d in tcga gse81538 gse96058; do
  python src/score.py $d
  python src/s11_errors.py $d
done
python src/s13_extra.py
python src/s13_report.py
```

The downloads are about 650 MB, on top of the TCGA files.
