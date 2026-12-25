# Breast tumour vs adjacent normal classifier: execution plan

## Context
Source: `brca-classifier-reference.pdf` (GDC Data Release 46.0). Question: from bulk RNA-seq gene activity, can a model tell breast tumour from adjacent normal tissue? You are new to Python and bioinformatics, so each step gets a lesson. This is a learning project, not a diagnostic tool.

## Status
Approved. Running the steps in order.

## Found on your computer (24 Dec 2026)
- WSL Linux, 10 GB RAM, 802 GB free disk. Enough.
- Python 3.13 (miniconda), git, uv, conda present. matplotlib and seaborn missing. R (`Rscript`) not found.
- `gdc-client` 2.3 works. The count download is **still running**: about 230 MB of 5.22 GB at 17:50, so likely several hours.
- **Sample sheet, clinical and biospecimen files are not in the project.** Step 2 needs them.

## Modelling rules (fixed, from the PDF)
1. Split by patient before any preprocessing; learn preprocessing from training data only.
2. Compare every model with simple baselines.
3. Judge by sensitivity, specificity and PR-AUC, not accuracy.
4. Check batch effects and tissue-composition effects.
5. Use the test set once, then validate on an independent dataset.

## Unclear or risky
**Your decisions (my default applies unless you change it)**

| # | Question | Default |
|---|---|---|
| D1 | Aim: flag cancer, or study cancer-cell biology? (PDF: not confirmed) | Flag cancer; report cell-mix influence |
| D2 | May project scripts read the count and table files in `data/`? Your rules say ask first for files over 1 MB (each count file is about 4 MB). | Yes: scripts read them and print only counts and summaries. I never open them directly |
| D3 | Cell-mix method (R is not installed) | Marker-gene scores in Python, not ESTIMATE |
| D4 | "Barely active gene" cut-off (not in PDF) | Keep genes with CPM ≥ 1 in ≥ 10% of training-fold samples (about the normals' share) |
| D5 | Decision threshold rule (not in PDF) | Maximise the average of sensitivity and specificity on cross-validation predictions |
| D6 | When are scores "close"? (not in PDF) | Within 1 standard deviation across folds: take LASSO. The standard deviation is that of the top-scoring model in the comparison (among LASSO settings, the best LASSO; forest against LASSO, the forest when it scores higher). Among LASSO settings within it, take the smallest C. A tiny rounding allowance (1e-9) counts exact ties as within |
| D7 | Outlier removal | Flag only; remove none without your approval |

**Risks**
- **Missing tables:** you download them from portal.gdc.cancer.gov with the same filters (I will walk you through it). Clinical and biospecimen arrive compressed; D2 covers scripts unpacking them.
- **Easy or confounded task:** near-perfect scores may reflect hospital, plate or fat/immune cell mix. Batch effects cannot be corrected across the split.
- **Few normals (113, about 34 in test):** the specificity range will be wide.
- **Adjacent normal is not healthy tissue.** Say so wherever results appear.
- **Cross-validation scores used for tuning are optimistic;** only the test and external results are honest.
- **External data differs:** summed coverage rather than counts, older gene list (v26), only two tumour subtypes. CPM is computed per sample over the shared genes in both datasets. Gene IDs ending `_PAR_Y` are dropped before removing version suffixes, to avoid duplicates.
- **Step 6 gene restriction:** fetch only the v26 gene annotation, no expression values.
- **Download:** keep the PC awake; rerunning the same command continues it.
- Versions: pandas 3 and Python 3.13 are new, so versions are pinned in an isolated environment.

## Layout
`data/` (originals, never changed), `test_data/` (tiny made-up files), `src/` (one script per step), `results/`, `figures/`, `notes/`, `lessons/`, `requirements.txt`, `.gitignore` (data and large files), git history.

Code rule: each script gets a small self-check run on `test_data/` before the real data. A count that differs from the PDF means I stop and report.

## Steps
"Time" is your reading and checking time / computer time (PDF estimates for a beginner).

### 0. Set up (`lessons/00-set-up.md`)
- **Goal:** project folders and a private Python environment.
- **In → out:** nothing → folders, `.venv/`, `requirements.txt`, git repo.
- **Tools:** uv, Python, pandas, NumPy, scikit-learn, pyarrow, Matplotlib, Seaborn, Git.
- **Time:** 1 to 2 h / 10 to 30 min.
- **Check:** every library imports; versions recorded.
- **Why:** repeatable work, isolated from other projects.

### 1. Download data (`01-download`)
- **Goal:** get all raw files and keep them unchanged.
- **In → out:** manifest → 1,231 count files; sample sheet, clinical, biospecimen.
- **Tools:** gdc-client (checks file integrity, resumes), GDC portal.
- **Time:** 30 min / hours at the current speed.
- **Check:** every manifest file present (checked by script), no errors in `gdc_download.log`, data release number noted.
- **Why:** everything depends on complete, traceable data.

### 2. Build the gene table (`02-gene-table`)
- **Goal:** one row per sample, one column per gene.
- **In → out:** count files, sample sheet → `results/counts.parquet`, `results/genes.tsv`.
- **Tools:** pandas; read `unstranded` only, drop the four `N_` rows, match by file ID.
- **Time:** 1 to 2 h / 2 to 10 min.
- **Check:** 1,231 rows, 60,660 genes; random values match the source files.
- **Why:** a mix-up here silently mislabels samples.

### 3. Select and clean samples (`03-clean-samples`)
- **Goal:** keep trustworthy, correctly labelled samples.
- **In → out:** table, sample sheet, biospecimen → `results/clean_counts.parquet`, `samples.tsv`, `exclusions.tsv`.
- **Tools:** pandas. Drop metastatic and FFPE; one tumour per patient, first by sample ID then aliquot ID (fixed before seeing expression); check barcode against label; record total reads and "Unknown" preservation.
- **Time:** 1 to 2 h / under 5 min.
- **Check:** 1,093 tumours + 113 normals = 1,206, or the difference explained.
- **Why:** duplicates and bad samples distort results and can leak.

### 4. Split by patient (`04-split`)
- **Goal:** lock away about 30% of patients.
- **In → out:** `samples.tsv` → `results/split.tsv` (never changed afterwards).
- **Tools:** scikit-learn stratified split on patients (has a normal or not), fixed seed 42.
- **Time:** 30 min / seconds.
- **Check:** no patient on both sides; about 328 tumours and 34 normals in test.
- **Why:** main defence against leakage.

### 5. Explore batch and cell mix, training only (`05-batch-cellmix`)
- **Goal:** find false clues the model could cheat with.
- **In → out:** training data, biospecimen, clinical → PCA plots, label-by-batch table, cell-mix scores, `notes/batch.md`.
- **Tools:** PCA on a temporary log copy, coloured by label, plate, tissue source site, preservation; marker-gene scores (D3).
- **Time:** 3 to 4 h / 5 to 30 min.
- **Check:** written note on findings and actions; test patients absent.
- **Why:** a model can detect a hospital or cell mix instead of cancer.

### 6. Preprocess (`06-preprocess`)
- **Goal:** put samples on a comparable scale.
- **In → out:** training counts, v26 gene list → `src/preprocess.py` (a scikit-learn Pipeline).
- **Tools:** restrict to shared genes, CPM, log, low-gene filter (D4), scaling; learned steps fitted inside each fold.
- **Time:** 1 to 2 h / under 5 min.
- **Check:** changing test values changes no learned number; about 15,000 to 20,000 genes remain.
- **Why:** sequencing depth is not biology; learning from all samples leaks.

### 7. Baselines (`07-baselines`)
- **Goal:** the score a real model must beat.
- **In → out:** training data, cell-mix scores → `results/baselines.tsv`.
- **Tools:** always "tumour"; logistic regression on cell-mix only; logistic regression on a few genes chosen inside each fold. Same folds as step 8.
- **Time:** 1 to 2 h / under 10 min.
- **Check:** cross-validation scores for all three.
- **Why:** this task is usually easy, so context matters.

### 8. Train and tune (`08-train`)
- **Goal:** choose one final model, settings and threshold.
- **In → out:** training data, pipeline → `results/cv_results.tsv`, saved model, `notes/final_model.md`.
- **Tools:** LASSO logistic regression, random forest, 5-fold `StratifiedGroupKFold` by patient, class weights, rules D5 and D6.
- **Time:** 3 to 4 h / 10 min to 2 h.
- **Check:** choice written down before step 10.
- **Why:** all learning happens without the test set.

### 9. Leak checks (`09-leak-checks`)
- **Goal:** try to catch cheating.
- **In → out:** training data → `results/shuffled.tsv`.
- **Tools:** shuffle labels, repeat the whole cross-validation several times; re-check patient overlap.
- **Time:** 1 h / 10 min to 2 h.
- **Check:** PR-AUC for normals falls to about 0.09.
- **Why:** good scores on random labels mean something is broken.

### 10. Final test, once (`10-final-test`). **I ask you first.**
- **Goal:** one honest score.
- **In → out:** test list, data, frozen model → `results/test_scores.tsv`.
- **Tools:** sensitivity (tumours caught), specificity (normals cleared), PR-AUC with normal as the class being found, confusion table, ranges by resampling patients; baselines in the same run.
- **Time:** 30 min / under 5 min.
- **Check:** recorded; no model changes afterwards.
- **Why:** the only unbiased estimate within TCGA.

### 11. Interpret genes (`11-interpret`)
- **Goal:** see what the model looked at.
- **In → out:** model, gene table, training data → ranked gene list, `notes/genes.md`.
- **Tools:** LASSO weights, permutation importance, gene and pathway lookup, comparison with cell-mix scores.
- **Time:** 2 to 3 h / under 15 min.
- **Check:** top genes reviewed; composition influence stated.
- **Why:** shows biology versus tissue mix. It does not prove causation.

### 12. External validation (`12-external`)
- **Goal:** test on another lab's samples.
- **In → out:** recount3 SRP042620 (GSE58135), saved model → `results/external_scores.tsv`.
- **Tools:** match Ensembl IDs, same preprocessing and threshold, no retraining; 84 tumours and 51 adjacent normals, no cell lines.
- **Time:** 2 to 4 h / under 15 min.
- **Check:** internal and external results side by side. A poor result is reported, not tuned away.
- **Why:** tests whether learning travels beyond TCGA.

### 13. Write up (`13-write-up`)
- **Goal:** let someone else repeat it.
- **In → out:** all outputs → `report.md`, `README.md`, figures.
- **Tools:** Markdown: data release, counts, exclusions, seed, versions, settings, all results, limits.
- **Time:** 2 to 3 h / none.
- **Check:** a rerun is possible from the notes.
- **Why:** unreported work cannot be trusted.

## How we run, after you approve PLAN.md
For each step: explain in plain words what is running and why, run it, show and explain the result, add it to the lesson, continue. I stop only if a step fails, a result looks suspicious, a decision is yours, or before the test set.
