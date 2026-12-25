# ER, PR and HER2 from breast tumour gene activity

A learning project. **Not a medical test.** This repeats a known, published problem; it discovers nothing new.

## The answer

**One gene per receptor matched the lab about as well as published for ER and PR, and just missed our HER2 mark. Using a few more genes helped slightly for PR, made no clear difference for ER, and failed for HER2 in both Swedish studies because its fixed cut-off did not carry over.**

Success was fixed before any score: kappa on the everyday patients (GSE96058) no more than 0.05 below the published one-gene result. Kappa is agreement with the lab beyond chance; 1 is perfect, 0 is chance.

| Receptor | Published / mark | One gene | Many genes | Gain from many genes (95% range) | Keep many genes? |
|---|---|---|---|---|---|
| ER | 0.73 / 0.68 | 0.73 met | 0.73 met | +0.002 (-0.024 to +0.028) | no |
| PR | 0.59 / 0.54 | 0.59 met | 0.63 met | +0.044 (+0.008 to +0.079) | yes |
| HER2 | 0.75 / 0.70 | 0.69 NOT met | 0.23 NOT met | -0.458 (-0.494 to -0.425) | no |

- **ER:** one gene (ESR1) is enough. It met the mark, and more genes added nothing clear.
- **PR:** both met the mark. The many-gene model met our rule for keeping it, with a small gain (+0.044). On the two smaller test sets the range of the gain included zero (TCGA -0.027 to +0.105; GSE81538 -0.006 to +0.124), though all three estimates favoured many genes. On GSE81538 the gain vanished under the 10% rule (0.000). Three receptors were tested with no correction for that.
- **HER2:** neither met the mark. The one-gene rule (ERBB2) fell just short (0.686 against 0.70). **The many-gene model failed**: at its fixed cut-off it called 1219 HER2-negative tumours positive on GSE96058 (kappa 0.23) and 200 on GSE81538 (kappa 0.19). It must not be used on another lab's data. The one-gene range (0.650 to 0.723) includes the mark, but the rule uses the single number, so it is not met.

**Nothing was skipped.** One step (training) failed once through a code fault and was redone once. The plan was revised once before any score, and one self-test in step 4 failed and was fixed before real data was read. Borderline HER2 cannot be shown for GSE96058, which has no HER2 stain score.

## Results by dataset

Sensitivity: share of receptor-positive tumours found. Specificity: share of negatives cleared. PR-AUC: how well the rarer answer (ER negative, PR negative, HER2 positive) is ranked. Brackets are 95% ranges from 2,000 patient resamples.

### TCGA held-out patients

| Receptor | Model | Tumours (rare) | Sensitivity | Specificity | PR-AUC | Kappa |
|---|---|---|---|---|---|---|
| ER | always guess | 313 (56) | 1.00 (1.00 to 1.00) | 0.00 (0.00 to 0.00) | 0.18 (0.14 to 0.22) | 0.00 (0.00 to 0.00) |
| ER | one gene | 313 (56) | 0.97 (0.95 to 0.99) | 0.79 (0.67 to 0.89) | 0.84 (0.73 to 0.93) | 0.78 (0.67 to 0.87) |
| ER | many genes | 313 (56) | 0.96 (0.94 to 0.98) | 0.82 (0.71 to 0.92) | 0.83 (0.72 to 0.94) | 0.79 (0.70 to 0.88) |
| PR | always guess | 312 (81) | 1.00 (1.00 to 1.00) | 0.00 (0.00 to 0.00) | 0.26 (0.21 to 0.31) | 0.00 (0.00 to 0.00) |
| PR | one gene | 312 (81) | 0.90 (0.86 to 0.94) | 0.68 (0.57 to 0.78) | 0.78 (0.68 to 0.87) | 0.59 (0.49 to 0.69) |
| PR | many genes | 312 (81) | 0.90 (0.85 to 0.93) | 0.74 (0.64 to 0.83) | 0.81 (0.73 to 0.88) | 0.63 (0.52 to 0.72) |
| HER2 | always guess | 285 (38) | 0.00 (0.00 to 0.00) | 1.00 (1.00 to 1.00) | 0.13 (0.09 to 0.18) | 0.00 (0.00 to 0.00) |
| HER2 | one gene | 285 (38) | 0.53 (0.37 to 0.69) | 1.00 (1.00 to 1.00) | 0.71 (0.57 to 0.83) | 0.66 (0.51 to 0.80) |
| HER2 | many genes | 285 (38) | 0.61 (0.45 to 0.77) | 0.96 (0.93 to 0.98) | 0.70 (0.57 to 0.83) | 0.59 (0.43 to 0.73) |

Gain from many genes: ER +0.016 (-0.021 to +0.058); PR +0.036 (-0.027 to +0.105); HER2 -0.071 (-0.179 to +0.040). Every range includes zero: no clear difference.

ERBB2 alone made 0 false alarms among 247 HER2-negative tumours, so its range reads 1.00 to 1.00. That is a limit of resampling, not proof of perfection.

### GSE81538, three pathologists

| Receptor | Model | Tumours (rare) | Sensitivity | Specificity | PR-AUC | Kappa |
|---|---|---|---|---|---|---|
| ER | always guess | 405 (82) | 1.00 (1.00 to 1.00) | 0.00 (0.00 to 0.00) | 0.20 (0.16 to 0.24) | 0.00 (0.00 to 0.00) |
| ER | one gene | 405 (82) | 0.96 (0.94 to 0.98) | 0.85 (0.77 to 0.92) | 0.93 (0.88 to 0.96) | 0.82 (0.74 to 0.88) |
| ER | many genes | 405 (82) | 0.96 (0.94 to 0.98) | 0.90 (0.83 to 0.96) | 0.94 (0.91 to 0.97) | 0.85 (0.78 to 0.91) |
| PR | always guess | 405 (117) | 1.00 (1.00 to 1.00) | 0.00 (0.00 to 0.00) | 0.29 (0.24 to 0.33) | 0.00 (0.00 to 0.00) |
| PR | one gene | 405 (117) | 0.91 (0.88 to 0.94) | 0.84 (0.77 to 0.90) | 0.85 (0.77 to 0.91) | 0.74 (0.66 to 0.81) |
| PR | many genes | 405 (117) | 0.95 (0.92 to 0.98) | 0.84 (0.77 to 0.90) | 0.92 (0.86 to 0.96) | 0.80 (0.73 to 0.86) |
| HER2 | always guess | 405 (86) | 0.00 (0.00 to 0.00) | 1.00 (1.00 to 1.00) | 0.21 (0.17 to 0.25) | 0.00 (0.00 to 0.00) |
| HER2 | one gene | 405 (86) | 0.86 (0.78 to 0.93) | 0.93 (0.90 to 0.96) | 0.91 (0.85 to 0.95) | 0.75 (0.67 to 0.83) |
| HER2 | many genes | 405 (86) | 0.98 (0.94 to 1.00) | 0.37 (0.32 to 0.43) | 0.93 (0.88 to 0.97) | 0.19 (0.14 to 0.24) |

This set holds more rare cases by design, so its PR-AUC is not comparable with the others.

**Secondary table:** ER and PR with the 1-10% class counted as negative.

| Receptor | Model | Tumours (rare) | Sensitivity | Specificity | PR-AUC | Kappa |
|---|---|---|---|---|---|---|
| ER | one gene | 405 (90) | 0.98 (0.96 to 0.99) | 0.84 (0.77 to 0.91) | 0.96 (0.92 to 0.98) | 0.85 (0.79 to 0.91) |
| ER | many genes | 405 (90) | 0.98 (0.96 to 0.99) | 0.89 (0.82 to 0.95) | 0.96 (0.93 to 0.99) | 0.88 (0.82 to 0.94) |
| PR | one gene | 405 (138) | 0.93 (0.90 to 0.96) | 0.76 (0.69 to 0.83) | 0.86 (0.80 to 0.92) | 0.71 (0.64 to 0.79) |
| PR | many genes | 405 (138) | 0.96 (0.93 to 0.98) | 0.72 (0.65 to 0.80) | 0.90 (0.85 to 0.95) | 0.71 (0.64 to 0.79) |

### GSE96058, everyday patients

| Receptor | Model | Tumours (rare) | Sensitivity | Specificity | PR-AUC | Kappa |
|---|---|---|---|---|---|---|
| ER | always guess | 3073 (241) | 1.00 (1.00 to 1.00) | 0.00 (0.00 to 0.00) | 0.08 (0.07 to 0.09) | 0.00 (0.00 to 0.00) |
| ER | one gene | 3073 (241) | 0.97 (0.96 to 0.98) | 0.81 (0.76 to 0.86) | 0.75 (0.69 to 0.81) | 0.73 (0.68 to 0.78) |
| ER | many genes | 3073 (241) | 0.96 (0.96 to 0.97) | 0.87 (0.83 to 0.91) | 0.75 (0.69 to 0.81) | 0.73 (0.69 to 0.78) |
| ER | authors' one gene | 3073 (241) | 0.98 | 0.75 | - | 0.73 |
| PR | always guess | 2940 (386) | 1.00 (1.00 to 1.00) | 0.00 (0.00 to 0.00) | 0.13 (0.12 to 0.14) | 0.00 (0.00 to 0.00) |
| PR | one gene | 2940 (386) | 0.92 (0.91 to 0.93) | 0.73 (0.68 to 0.77) | 0.64 (0.59 to 0.70) | 0.59 (0.55 to 0.63) |
| PR | many genes | 2940 (386) | 0.94 (0.93 to 0.94) | 0.74 (0.70 to 0.79) | 0.69 (0.64 to 0.74) | 0.63 (0.59 to 0.67) |
| PR | authors' one gene | 2940 (386) | 0.92 | 0.73 | - | 0.59 |
| HER2 | always guess | 3151 (420) | 0.00 (0.00 to 0.00) | 1.00 (1.00 to 1.00) | 0.13 (0.12 to 0.15) | 0.00 (0.00 to 0.00) |
| HER2 | one gene | 3151 (420) | 0.77 (0.73 to 0.81) | 0.95 (0.94 to 0.96) | 0.82 (0.78 to 0.85) | 0.69 (0.65 to 0.72) |
| HER2 | many genes | 3151 (420) | 0.95 (0.92 to 0.97) | 0.55 (0.53 to 0.57) | 0.84 (0.81 to 0.87) | 0.23 (0.21 to 0.25) |
| HER2 | authors' one gene | 3151 (420) | 0.66 | 0.99 | - | 0.75 |

**Reading GSE96058.** PR-AUC for ER is lower than on TCGA (0.75 against 0.83). Rare cases are fewer here (7.8% against 17.9%), which lowers PR-AUC by itself, so this is not simply a worse model. The authors' own calls are a reference, not a competitor: for HER2 they found fewer positives (66% against our 77%) with fewer false alarms (19 against 144).

## Borderline HER2

Tumours whose stain was borderline: score 2+ or 'equivocal' in TCGA; a middle reading of about 2 across the pathologists' readings in GSE81538.

| Dataset | Group | Model | Tumours (rare) | Sensitivity | Specificity | PR-AUC | Kappa |
|---|---|---|---|---|---|---|---|
| TCGA | borderline | one gene | 60 (7) | 0.43 (0.00 to 0.83) | 1.00 (1.00 to 1.00) | 0.67 (0.31 to 1.00) | 0.57 (0.00 to 0.90) |
| TCGA | borderline | many genes | 60 (7) | 0.57 (0.17 to 1.00) | 0.89 (0.80 to 0.96) | 0.67 (0.31 to 1.00) | 0.39 (0.05 to 0.69) |
| TCGA | not borderline | one gene | 225 (31) | 0.55 (0.37 to 0.74) | 1.00 (1.00 to 1.00) | 0.71 (0.55 to 0.84) | 0.68 (0.51 to 0.83) |
| TCGA | not borderline | many genes | 225 (31) | 0.61 (0.44 to 0.78) | 0.97 (0.95 to 0.99) | 0.71 (0.56 to 0.85) | 0.65 (0.47 to 0.79) |
| GSE81538 | borderline | one gene | 66 (15) | 0.67 (0.40 to 0.90) | 0.73 (0.60 to 0.85) | 0.48 (0.26 to 0.74) | 0.32 (0.08 to 0.55) |
| GSE81538 | borderline | many genes | 66 (15) | 1.00 (1.00 to 1.00) | 0.08 (0.02 to 0.15) | 0.64 (0.40 to 0.85) | 0.04 (0.01 to 0.09) |
| GSE81538 | not borderline | one gene | 339 (71) | 0.90 (0.83 to 0.97) | 0.97 (0.94 to 0.99) | 0.95 (0.91 to 0.99) | 0.86 (0.79 to 0.92) |
| GSE81538 | not borderline | many genes | 339 (71) | 0.97 (0.93 to 1.00) | 0.43 (0.37 to 0.49) | 0.96 (0.92 to 0.99) | 0.23 (0.17 to 0.29) |

## Which cases went wrong

Counts of wrong tumours. The tumour IDs are in `results/errors_*.tsv` and `predictions_*.tsv`.

| Dataset | Receptor | Wrong by | Positives missed | Negatives called positive |
|---|---|---|---|---|
| TCGA | ER | both | 8 | 10 |
| TCGA | ER | many genes only | 1 | 0 |
| TCGA | ER | single gene only | 0 | 2 |
| TCGA | HER2 | both | 15 | 0 |
| TCGA | HER2 | many genes only | 0 | 11 |
| TCGA | HER2 | single gene only | 3 | 0 |
| TCGA | PR | both | 20 | 19 |
| TCGA | PR | many genes only | 4 | 2 |
| TCGA | PR | single gene only | 2 | 7 |
| GSE81538 | ER | both | 10 | 7 |
| GSE81538 | ER | many genes only | 2 | 1 |
| GSE81538 | ER | single gene only | 2 | 5 |
| GSE81538 | HER2 | both | 2 | 23 |
| GSE81538 | HER2 | many genes only | 0 | 177 |
| GSE81538 | HER2 | single gene only | 10 | 0 |
| GSE81538 | PR | both | 12 | 11 |
| GSE81538 | PR | many genes only | 2 | 8 |
| GSE81538 | PR | single gene only | 13 | 8 |
| GSE96058 | ER | both | 76 | 31 |
| GSE96058 | ER | many genes only | 27 | 0 |
| GSE96058 | ER | single gene only | 6 | 14 |
| GSE96058 | HER2 | both | 22 | 144 |
| GSE96058 | HER2 | many genes only | 0 | 1075 |
| GSE96058 | HER2 | single gene only | 74 | 0 |
| GSE96058 | PR | both | 111 | 69 |
| GSE96058 | PR | many genes only | 54 | 30 |
| GSE96058 | PR | single gene only | 88 | 36 |

- TCGA: 10 wrong tumours are in the borderline HER2 group.
- GSE81538: 13 wrong tumours are in the 1-10% class group.
- GSE81538: 52 wrong tumours are in the borderline HER2 group.

## Extra, after the exams: why did HER2 fail?

Added after all scoring. It uses no labels and changes nothing. Median gene values, log2(FPKM + 0.1):

| Gene | TCGA training | GSE81538 | GSE96058 |
|---|---|---|---|
| ERBB2 | 5.14 | 6.12 | 5.90 |
| STARD3 | 3.15 | 4.27 | 3.91 |
| MIEN1 | 4.04 | 6.32 | 5.59 |
| PGAP3 | 3.76 | 4.44 | 3.98 |

How far each gene's shift pushes the many-gene model towards 'HER2 positive' (weight times shift of the scaled median; positive pushes up):

| Gene | Model weight | GSE81538 | GSE96058 |
|---|---|---|---|
| ERBB2 | 0.306 | +0.192 | +0.148 |
| STARD3 | 0.241 | +0.233 | +0.160 |
| MIEN1 | 0.064 | +0.112 | +0.076 |
| PGAP3 | 0.011 | +0.006 | +0.002 |
| Total |  | +0.543 | +0.386 |

The ranking stayed good while yes/no calls failed, which supports 'the cut-off did not carry over'. STARD3, ERBB2 and MIEN1 read higher in the Swedish sets and push the model's score towards 'positive', which fits the extra false alarms. Why they differ is still a guess: we did not test it.

## Limits

- The TCGA test patients were used once before, for tumour against normal. The Swedish sets are the stronger test.
- TCGA HER2 labels are imperfect: the DNA test and the stain disagree in 15 of 182 patients.
- The share of rare answers differs between training and test (HER2 positive 21.9% against 13.3%).
- Processing plate explains 56% of the third main direction of the training data. A batch effect is present and was not corrected.
- Hospitals may call ER and PR positive at 1% or at 10%. We chose 1%. The published study's cut-off is unconfirmed, and GSE96058 does not state the one behind its labels.
- Whether the two Swedish studies share patients could not be checked. Training used neither.
- The main shuffled-label check passed for an empty reason (no gene got a weight). The extra, looser check is the real evidence against a leak.
- ERBB2 made 0 false alarms in 247 on TCGA. That does not prove perfect specificity.
- The "many-gene" models use only 4 (ER), 5 (PR), 4 (HER2) genes.
- The published kappas were not checked against the paper's text, but were reproduced here from the authors' own calls in the GEO file.
- Lab and platform differences were not adjusted for, by rule.

## Method and how to rerun

Question: from the gene activity of a breast tumour, can a model give the lab's ER, PR and HER2 answers, and do many genes beat one?

- **Data:** TCGA-BRCA tumours (765 training, 328 test), GSE81538 (405), GSE96058 (3,273).
- **Labels:** ER and PR from the stain (positive or negative only). HER2 from the DNA test when clear, else the stain.
- **Numbers:** log2(FPKM + 0.1), 17,158 genes shared by all three; filter and scaling learned on training only.
- **Models:** one-gene cut-off; LASSO and random forest chosen by 5-fold cross-validation; cut-offs with the highest training kappa.
- **Freeze:** 18 files fingerprinted before scoring; each dataset scored once.

| Receptor | Gene | One-gene cut-off | Genes in the many-gene model (LASSO, C = 0.01) | Probability cut-off |
|---|---|---|---|---|
| ER | ESR1 | 1.946 | ESR1, AGR3, GATA3, CA12 | 0.647 |
| PR | PGR | -0.941 | PGR, AGR3, ESR1, DNALI1, DEGS2 | 0.563 |
| HER2 | ERBB2 | 6.817 | ERBB2, STARD3, MIEN1, PGAP3 | 0.564 |

Run from the `subtype/` folder, inside `.venv` (packages in `requirements.txt`: Python 3.13.13, scikit-learn 1.10.0, pandas 3.1.2, NumPy 2.5.5). It needs the old project's `data/` and `results/split.tsv` and `samples.tsv`. Create `data/`, `results/` and `figures/` first. Save each script's output to its log, for example `python src/s02_labels.py > results/s02.log`; the logs for steps 2, 3 and 6 are needed later. In order: `download.py`, `inspect_files.py`, `s02_labels.py`, `s03_join.py`, `s04_outside.py`, `s05_explore.py`, `s06_prepare.py`, `s07_baselines.py`, `s08_train.py`, `s09_leak.py`, `freeze.py`, `preflight.py`, `score.py tcga`, `score.py gse81538`, `score.py gse96058`, `s11_errors.py` (once each for `tcga`, `gse81538` and `gse96058`), `s13_extra.py`, `s13_report.py`. Before a rerun, **move** the old `results/` folder aside (do not delete it) and create a new empty one, because scores and the freeze are never overwritten.

**The step 8 failure:** the strictest LASSO gave every tumour the same probability and the script searched a cut-off for it. The fix computes a cut-off only for the chosen setting, as the plan says.
