# Telling breast tumour from adjacent normal tissue using gene activity

A learning project. **This is not a diagnostic tool.**

## The question
From the gene activity of a piece of breast tissue (bulk RNA-seq), can a model tell a tumour from the normal-looking tissue next to it?

## Short answer
Yes, on the data tested. A model using 18 genes made very few mistakes on patients it had not seen, and still worked on another lab's samples. Part of that success comes from differences in the mix of cells, especially fat, so it does not show that the model detects cancer cells.

## Data
- Source: TCGA-BRCA from the GDC, Data Release 46.0 (10 August 2026). Gene counts (STAR, unstranded), open access.
- 1,231 count files, 60,660 genes.

| Left out | Files |
|---|---|
| Wax-preserved (FFPE) | 13 |
| Spread elsewhere (metastatic) | 7 |
| Extra tumour file for the same patient | 5 |

Kept: **1,093 tumours and 113 normals** from 1,093 patients. No outliers were removed. Where a patient had two tumour files, the first by sample ID and then aliquot ID was kept, a rule fixed before looking at gene values.

## Method
1. **Split by patient** (seed 42): 844 training samples (765 tumour, 79 normal) and 362 test samples (328 tumour, 34 normal).
2. **Preprocessing**, learned from training data only: keep genes also present in the validation study's gene list (57,562), convert to counts per million, take log2(CPM + 1), keep genes with CPM of at least 1 in at least 10% of training samples (18,257), and scale each gene.
3. **Model choice** by 5-fold cross-validation grouped by patient: LASSO logistic regression at 7 strengths and random forest at 2 settings, both class-weighted.
4. **Chosen model:** LASSO, C = 0.0316, 18 genes. A sample is called normal if its probability of normal is at least 0.6827. The strictest LASSO setting within one standard deviation of the best was taken. Random forest did not score higher.
5. **Baselines:** always say "tumour"; four cell-mix scores only (cut-off 0.682); 10 genes chosen inside each fold (cut-off 0.350).

**Measures.** Sensitivity is the share of tumours caught. Specificity is the share of normals cleared. PR-AUC treats "normal" as the class being looked for; 1 is perfect, and guessing scores about the share of normals.

## Results

### Cross-validation on training data (optimistic: used to choose)
| Model | Sensitivity | Specificity | PR-AUC |
|---|---|---|---|
| LASSO (final) | 0.993 | 1.000 | 0.994 |
| 10 genes | 0.978 | 0.987 | 0.972 |
| Cell mix only | 0.963 | 0.861 | 0.879 |
| Always tumour | 1.000 | 0.000 | 0.094 |

The other settings are listed in `results/cv_results.tsv`.

### Leak check
No patient was in both training and test. With shuffled labels, 60 repeats gave a mean PR-AUC of 0.122 (range 0.086 to 0.207), close to what pure guessing gives with this few normals. No sign of a leak. This checked the chosen model only, not the choice between models.

### Final test (used once) and external check (scored once)
External data: GSE58135, through recount3 (SRP042620): 84 tumours and 51 adjacent normals. No retraining, same cut-off.

95% ranges: exact for sensitivity and specificity, resampled for PR-AUC.

| Model | Data | Sensitivity | Specificity | PR-AUC |
|---|---|---|---|---|
| LASSO (final) | TCGA test | 0.994 (0.978-0.999) | 1.000 (0.897-1.000) | 1.000 (1.000-1.000) |
| | External | 1.000 (0.957-1.000) | 0.902 (0.786-0.967) | 0.995 (0.986-1.000) |
| 10 genes | TCGA test | 0.970 (0.945-0.985) | 1.000 (0.897-1.000) | 0.978 (0.938-1.000) |
| | External | 0.964 (0.899-0.993) | 0.882 (0.761-0.956) | 0.967 (0.929-0.992) |
| Cell mix only | TCGA test | 0.918 (0.882-0.945) | 0.824 (0.655-0.932) | 0.795 (0.659-0.903) |
| | External | 0.714 (0.605-0.808) | 0.922 (0.811-0.978) | 0.882 (0.800-0.941) |
| Always tumour | TCGA test | 1.000 (0.989-1.000) | 0.000 (0.000-0.103) | 0.094 (0.068-0.123) |
| | External | 1.000 (0.957-1.000) | 0.000 (0.000-0.070) | 0.378 (0.296-0.459) |

On the TCGA test set the final model missed 2 tumours and no normals. On the external data it missed no tumours and 5 normals. A range of 1.000-1.000 does not mean certainty: resampling cannot create an error that never happened. PR-AUC cannot be compared between the two data sets because their shares of normals differ.

## What the model looked at
Of the 18 genes, 14 are higher in normal tissue and 4 in tumour. Among tumours, 8 follow the fat score, 6 the support-tissue (stromal) score and 4 neither. No single gene is essential. Details: `notes/genes.md`.

## Limits
- **Cell mix.** Normal breast tissue holds much more fat than tumour. The fat score alone separates the training groups with AUC 0.95. The model's success partly reflects this.
- **Adjacent normal is not healthy tissue.** The normals sit next to tumours, in both data sets.
- **External data covers only two subtypes** (ER-positive and triple-negative), so other breast cancers are untested there.
- **Hospital and batch.** One site supplied 52 of 79 training normals, and processing plate affects the data. No batch correction was applied.
- **Few normals:** 34 in the test set and 51 externally, so specificity is uncertain.
- **External processing differs** (read coverage rather than counts), and patients could not be identified, so those ranges resample samples.
- **No cause is shown.** Gene links are correlations.
- **Not a diagnostic tool.** It is a learning project and has not been validated for any clinical use.

## Choices made along the way
- The aim was to flag cancer, not to study cancer-cell biology.
- Cell-mix scores used marker genes in Python instead of the ESTIMATE tool, because R was not installed. The genes are listed in `src/05_batch_cellmix.py`.
- Two self-tests failed and were fixed before the affected step ran on real data: the cut-off function read two values in the wrong order, and a rounding error affected the "within one standard deviation" rule.
- Added to the plan: exact ranges, 50 extra shuffles, and baselines on the external data.

## Software
Python 3.13.13, pandas 3.1.2, NumPy 2.5.5, scikit-learn 1.10.0, pyarrow 27.0.0, Matplotlib 3.11.2, Seaborn 0.13.2. All versions are in `requirements.txt`.
