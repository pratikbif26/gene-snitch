# ER / PR / HER2 from tumour RNA: rules and steps

Fixed on 25 December 2026, before any model or score. Source: `../Breast cancer subtype model plan.pdf`.

## Question
From the gene activity of a breast tumour, can a model give the same ER, PR and HER2 answers as the lab? Does a many-gene model do better than one gene per receptor (ESR1, PGR, ERBB2)?

## Real files compared with the PDF
| Item | PDF said | Files show | What we do |
|---|---|---|---|
| TCGA clinical file | May not be downloaded | Was missing. Fetched from GDC, md5 matches. 1,097 patients | `data/clinical_patient_brca.txt` |
| GSE expression units | "SCAN-B publishes FPKM" | "transformed" files, minimum -3.3219 = log2(0.1): log2(FPKM + 0.1) | Same transform on TCGA FPKM |
| GSE81538 size | 405 | 405 tumours, 18,802 genes | As is |
| GSE96058 size | 3,273 | 3,409 columns = 3,273 + 136 replicates (names end `repl`), 30,865 genes, two sequencers | Drop replicates |
| GSE81538 ER / PR | "Majority score of three pathologists" | Consensus in 4 classes: 0 negative, 1 = 1-10%, 2 = 11-50%, 3 = 51-100% | 0 negative; 1, 2, 3 positive. 1% is our chosen main rule, matching the ASCO/CAP reading in the key file. The key says 1-10% is negative in Sweden. The paper's cut-off is unconfirmed. TCGA hospitals may have used different cut-offs. A secondary table counts class 1 as negative (8 ER, 21 PR tumours); same single run at step 11, always reported, never replaces the main result |
| GSE81538 HER2 | Not checked | `her2 consensus` 0/1, plus three IHC readings and SISH (a DNA test) readings | Use consensus |
| GSE96058 labels | ER, PR, HER2 | `er status`, `pgr status`, `her2 status` = 1, 0 or NA. No HER2 IHC score | NA is missing. Borderline HER2 cannot be shown for this study. The cut-off behind the routine 1/0 labels is not stated in the file and may be the Swedish 10% |
| GSE96058 extra | Not mentioned | The file holds the authors' own single-gene calls | Reference only, read at step 12 |

Still to confirm: TCGA group counts (step 2). Possible source for a 1% threshold (unconfirmed): Brueffer et al. 2018, https://pmc.ncbi.nlm.nih.gov/articles/PMC7446376 (seen through a search summary, not the full text).

## Labels
- TCGA ER, PR: `er_status_by_ihc`, `pr_status_by_ihc`; only Positive or Negative, anything else missing.
- TCGA HER2: FISH if Positive or Negative, else IHC if Positive or Negative, else missing.
- Borderline HER2 (also reported separately): TCGA IHC score 2+ or IHC status Equivocal; GSE81538 median of the available IHC readings (at least two needed) from 1.5 to 2.5; otherwise not classed as borderline.
- Groups, only to check counts: HER2 positive; HR+ HER2 negative (ER or PR positive); triple negative; otherwise not enough results.
- PAM50 subtypes are never used as truth.

## Numbers
- TCGA `fpkm_unstranded`, transformed log2(FPKM + 0.1). Genes matched by symbol. `_PAR_Y` IDs dropped; TCGA rows sharing a symbol are summed in FPKM.
- Only genes present in TCGA and both GEO files (names only). If a GEO file repeats a symbol: undo the log, sum FPKM, redo the log, as for TCGA. Stop if ESR1, PGR or ERBB2 is missing from the shared genes.
- Low-gene filter (FPKM >= 1 in at least 10% of samples) and scaling are learned from training samples, inside each fold.
- No adjustment for lab or platform differences.

## Samples
- Tumours only, train/test patients from `../results/split.tsv` (seed 42). Each receptor uses the patients that have that label.
- The test patients were used once before, for tumour against normal. Their receptor labels were never used.

## Models (per receptor)
- The "rare class" is what is ranked: ER negative, PR negative, HER2 positive.
- Always guess the commonest answer.
- Single gene: ESR1, PGR or ERBB2 and one cut-off.
- LASSO (C = 0.001, 0.00316, 0.01, 0.0316, 0.1, 0.316, 1) and random forest (500 trees, smallest leaf 1 or 5), class-weighted.
- 5-fold stratified cross-validation, seed 42. Choice by mean fold PR-AUC: smallest C within one standard deviation of the best LASSO; forest only if it beats that LASSO by more than one standard deviation of the forest.
- One frozen many-gene model per receptor.

## Cut-off
The one with the highest kappa on training predictions. Candidates are midpoints between neighbouring distinct training values. If kappa ties, take the middle tied candidate (the lower one if even). The many-gene cut-off uses pooled out-of-fold predictions of the chosen setting, then applies unchanged to the model refitted on all training samples.

## Scores (each receptor, each dataset)
- Sensitivity = receptor-positive tumours found. Specificity = receptor-negative tumours cleared.
- PR-AUC for the rare class. Kappa. Error counts. 95% ranges from 2,000 patient resamples (seed 42).
- GSE81538 PR-AUC is not compared with the others (it has more rare cases by design).

## Success (fixed now)
- Close to published: point-estimate kappa on GSE96058, judged separately for the single-gene rule and the many-gene model, per receptor, both reported: >= 0.68 (ER), 0.54 (PR), 0.70 (HER2), that is published 0.73 / 0.59 / 0.75 minus 0.05. The 0.05 margin is our choice, not the PDF's.
- The many-gene model is worth keeping only if the 95% range of (its kappa - single-gene kappa) on GSE96058, resampled in pairs, is above zero.

## Leak check (fixed now)
20 label shuffles of each chosen model's cross-validation. Pass: mean PR-AUC <= share of the rare class + 0.05. No patient on both sides. If the shuffle check fails: STOP. Do not change the 0.05 limit or add shuffles.

## Freeze
After step 9, `results/frozen.json` stores SHA-256 hashes of the models, the cut-off file, `src/common.py`, `src/score.py`, the gene list, the split, and the prepared inputs and labels of all three test sets. `src/score.py` checks them and refuses to run if its score file exists. `score.py` is tested beforehand on training or made-up data only. If a run crashes before any score is shown or saved, the bug may be fixed, logged and re-frozen. Once any score is seen, there is no rerun.

## Steps
| # | Step | Script | Done when |
|---|---|---|---|
| 1 | Fix the rules | `src/download.py`, `src/inspect_files.py` | Rules written down |
| 2 | Get TCGA labels | `src/s02_labels.py` | Counts equal 608 / 185 / 161 / 143. If not, report the difference and stop; never change the label rule to make them match |
| 3 | Join and split | `src/s03_join.py` | No patient on both sides |
| 4 | Outside data | `src/s04_outside.py` | 405 and 3,273 samples |
| 5 | Explore training data | `src/s05_explore.py` | Note in `notes/` |
| 6 | Prepare numbers | `src/s06_prepare.py`, `src/common.py` | Same genes and transform everywhere |
| 7 | Baselines | `src/s07_baselines.py` | Training scores recorded |
| 8 | Train | `src/s08_train.py` | One model per receptor saved |
| 9 | Leak checks, freeze | `src/s09_leak.py` | Shuffled scores at chance; hashes written |
| 10 | TCGA test, once | `src/score.py tcga` | Scores saved |
| 11 | GSE81538, once | `src/score.py gse81538` | Errors listed and counted |
| 12 | GSE96058, once | `src/score.py gse96058` | Beside steps 10 and 11 |
| 13 | Report | `src/s13_report.py` | `report.md` |

