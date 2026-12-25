# Step 10: Final test (10-final-test)

## 1. What is happening

### In plain words

You have studied with practice exams. Now you sit the real exam, once. The paper was sealed until today. Whatever mark you get, that is your mark. You do not study the answers and sit it again.

In this project the sealed paper is the **test set**. It is a group of patients locked away at step 4. The script is now scoring the finished model on them.

### In detail

- A **model** is a set of rules a computer learned from examples. It answers one question here: is this sample tumour or adjacent normal?
- **Adjacent normal** means healthy-looking tissue next to a tumour. It is not tissue from a healthy person.
- The test set has **362 samples**: 328 tumours and 34 adjacent normals.
- The final model is **LASSO**, chosen at step 8 using training data only. It is **frozen**: its genes, weights and threshold are fixed.
- Three **baselines** (very simple methods) are scored in the same run:
  - **always tumour**: it answers "tumour" every time.
  - **cell mix only**: it uses only scores for the types of cells in the sample.
  - **10 genes**: it uses only ten genes.
- The baselines were not saved as files. The script fits them again on the **training set** (the patients used for learning). Their thresholds come from step 7.
- No model learns anything from the test samples.

Each model gives every sample a **probability**: a number from 0 to 1 for how likely it is to be normal. A **threshold** is the cut-off. At or above it, the sample is called normal. Below it, tumour.

The script then counts right and wrong answers and works out how uncertain each score is.

## 2. Data and files

A **file** holds data on disk. A **table** has **rows** (lines across) and **columns** (lines down). A **data type** is the kind of value: text, whole number, or decimal number.

### Inputs

| File | What it is | Rows | Columns and types |
|---|---|---|---|
| `results/split.tsv` | Who is training, who is test | One per patient | Patient ID (text), set (text: train or test) |
| `results/samples.tsv` | Sample labels | One per sample | File ID, patient ID, label (all text) and other details |
| `results/clean_counts.parquet` | Gene activity | One per sample | One per gene; whole-number read counts |
| `results/genes.tsv` | Gene information | One per gene | Gene ID, gene name, gene type (text) |
| `results/model.joblib` | The frozen LASSO and its threshold | Not a table | A saved Python object |
| `results/baselines.tsv` | Step 7 scores and thresholds | One per baseline | Name (text), scores and threshold (decimals) |

The script also uses the gene list shared with the external dataset, through the preprocessing code.

A **read count** is the number of short RNA pieces assigned to a gene. More reads usually means the gene is more active.

### Outputs

**`results/test_scores.tsv`** has one row per model, so four rows.

| Column | Type | Meaning |
|---|---|---|
| `model` | text | Which method |
| `threshold` | decimal | The cut-off used |
| `sensitivity`, `specificity`, `pr_auc` | decimal, 0 to 1 | The three scores |
| `tumours_missed`, `normals_missed` | whole number | The two kinds of mistake |
| names ending `_low`, `_high` | decimal | Range from resampling patients |
| names ending `_exact_low`, `_exact_high` | decimal | Exact range (sensitivity and specificity only) |

**`results/test_predictions.tsv`** has one row per test sample, so 362 rows. Its columns are file ID, patient ID, true label (all text), and one probability column per model (decimals).

A **TSV** file is a text table with tabs between columns. **Parquet** is a compact table format.

## 3. Tools and why

### The three scores

"Normal" is the class being found. A **class** is one of the possible answers.

| Score | Question it answers | Sum |
|---|---|---|
| **Sensitivity** | Of the real tumours, how many were caught? | tumours called tumour / 328 |
| **Specificity** | Of the real normals, how many were cleared? | normals called normal / 34 |
| **PR-AUC** | Does the model rank normals above tumours, without false alarms? | one number across all thresholds |

Careful: in many textbooks, "sensitivity" is about the class being found. In this project, sensitivity always means **tumours caught**. PR-AUC treats **normal** as the class being found.

**PR-AUC** combines two things:

- **Precision**: of the samples called normal, how many really are.
- **Recall**: of the real normals, how many were found.

The script uses scikit-learn's "average precision", a standard way to compute it. It does not depend on the threshold. A model with no skill scores about the share of normals, here 34 / 362, about 0.09.

**Why not accuracy?** **Accuracy** is the share of all answers that are right. "Always tumour" would get 328 / 362, about 91%, and find no normals at all.

### The confusion counts

A **confusion table** shows right and wrong answers by class.

| | Called tumour | Called normal |
|---|---|---|
| **Really tumour** | caught | tumour missed |
| **Really normal** | normal missed | cleared |

The file stores the two mistake counts. The other two cells follow by subtraction from 328 and 34.

### Ranges from resampling patients

A single score depends on which patients happened to be in the test set. A **95% range** shows how much it could plausibly move.

The method is the **bootstrap**:

1. Put all test patients in a bag.
2. Draw one, note it, and put it back. Repeat until you have as many draws as patients. This is **resampling with replacement**.
3. Score the model on that new mix.
4. Do this 2,000 times.
5. Cut off the lowest 2.5% and highest 2.5% of scores. What remains is the 95% range.

It draws **patients**, not samples. A patient's tumour and normal are related, so they stay together.

The model is not retrained during this. Only the mix of test patients changes.

### Exact (Clopper-Pearson) ranges

The bootstrap has a blind spot. If a model makes **no** mistakes of one kind, every resample also has none. The range then reads 1.000 to 1.000. That looks certain, but it is not.

The **Clopper-Pearson** range is worked out by formula from two counts: the number right and the total. It still has width when nothing was wrong. It tends to be a little wide, so it errs on the side of caution. It assumes each sample is independent, which is reasonable here because each patient has at most one sample of each type.

It is not used for PR-AUC, because PR-AUC is not a simple "right out of total" count.

### Software

| Tool | Job | Why not the obvious alternative |
|---|---|---|
| **pandas**, **NumPy** | Tables and numbers | A spreadsheet cannot repeat the run reliably |
| **scikit-learn** | Fit baselines, compute PR-AUC | Writing our own invites mistakes |
| **SciPy** (`binomtest`) | Exact ranges | The common shortcut formula behaves badly near 0 or 1 |
| **joblib** | Load the frozen model | Retraining could give a different model |

### Safety checks in the script

- `--self-test` checks the scoring on made-up data.
- `--rehearse` runs the whole path on training samples and saves nothing.
- The real run stops if the test set is not 328 tumours and 34 normals.
- It refuses to run if `results/test_scores.tsv` already exists.

A **script** is a file of Python instructions.

## 4. Why it matters

- This is the only **unbiased** score within TCGA. Unbiased means not tilted in your favour. **TCGA** (The Cancer Genome Atlas) is the public cancer dataset used here.
- **Cross-validation** scores (practice tests inside the training data) were used to choose the model. So they are likely too optimistic.
- The baselines show whether 'the complex model' adds anything. Tumour versus normal is often an easy task.
- The normals are few. One normal is about 3 percentage points of specificity (1 / 34). Expect a wider range for specificity than for sensitivity, for similar scores.

What this step **cannot** show:

- That the model works in another lab. Step 12 checks that.
- That it relies on cancer biology and not cell mix. Step 11 looks at that.
- That it can diagnose anyone. This is a learning project.
- That it separates tumour from healthy breast. The normals are adjacent normals.

## 5. Common mistakes

- **Running the test again after changing something.** The test set then helps choose the model. The score stops being honest.
- **Moving the threshold to fix a mistake.** Same problem.
- **Picking whichever model did best on test as the new "final" model.** LASSO was chosen before the test. It stays the final model.
- **Reading 1.000 as "perfect forever".** Look at the counts and the exact range.
- **Quoting a score without its range.**
- **Over-reading small gaps between models.** A difference of one or two samples can easily be chance. Overlapping ranges alone are not a formal comparison.
- **Saying "normal" without "adjacent".**
- **Deleting the score file to get a second try.** The guard is there on purpose. If the run fails partway, stop and report before rerunning.

## 6. New terms

| Term | Meaning |
|---|---|
| Accuracy | Share of all answers that are right |
| Adjacent normal | Healthy-looking tissue next to a tumour |
| Baseline | A very simple method that a model should beat |
| Bootstrap | Resampling your own data many times to measure uncertainty |
| Class | One of the possible answers: tumour or normal |
| Clopper-Pearson range | A cautious range calculated by formula for "right out of total" |
| Column | A vertical line of a table |
| Confusion table | Counts of right and wrong answers by class |
| Cross-validation | Rotating practice tests inside the training data |
| Data type | The kind of value: text, whole number, decimal |
| File | Data stored on disk under a name |
| Fit (train) | Let a model learn from data |
| Frozen | Not allowed to change |
| Gene | A stretch of DNA; here we measure how active it is |
| LASSO | A method that gives weight to only a few useful genes |
| Model | Learned rules that turn input into an answer |
| Patient resample | A new mix of test patients drawn with replacement |
| Precision | Of those called normal, the share that are normal |
| PR-AUC | Area under the precision-recall curve; 1 is best |
| Probability | A number from 0 (no) to 1 (yes) |
| Python | The programming language used in this project |
| Read | A short piece of sequence produced by the sequencing machine |
| Recall | Of the real normals, the share found |
| RNA | The working copy a cell makes from an active gene |
| Row | A horizontal line of a table |
| Script | A file of Python instructions |
| Sensitivity | Here: share of tumours caught |
| Specificity | Here: share of normals cleared |
| Table | Data arranged in rows and columns |
| Test set | Patients locked away until the end |
| Threshold | The probability cut-off for calling "normal" |
| Training set | Patients used for learning and choosing |
| 95% range | A band showing how uncertain a score is |
| Weight | How strongly a gene pushes the model's answer |

## 7. Test yourself

1. "Always tumour" is right about 91% of the time on the test set. What are its sensitivity and specificity?
2. A model clears every normal, and its resampled specificity range is 1.000 to 1.000. Is specificity certain?
3. The test shows one missed tumour. A small change to the threshold would catch it. Should you make the change?

## Answers

1. Sensitivity is 1: every tumour is called tumour. Specificity is 0: no normal is cleared. This is why accuracy misleads.
2. No. Resampling cannot create mistakes that were never observed. With only 34 normals, use the exact range, which still has width.
3. No. That would use the test set to tune the model. The test score would no longer be honest. Record the miss as it is.

## Results (test set used once, 25 December 2026)
328 tumours and 34 adjacent normals from 328 patients. No model or cut-off was changed afterwards.
Ranges are 95%. "Resampled" redraws patients 2,000 times. "Exact" is the Clopper-Pearson range.

| Model | Tumours missed | Normals missed | Sensitivity (resampled; exact) | Specificity (resampled; exact) | PR-AUC (resampled) |
|---|---|---|---|---|---|
| LASSO, 18 genes (final) | 2 | 0 | 0.994 (0.985-1.000; 0.978-0.999) | 1.000 (1.000-1.000; 0.897-1.000) | 1.000 (1.000-1.000) |
| Always tumour | 0 | 34 | 1.000 (1.000-1.000; 0.989-1.000) | 0.000 (0.000-0.000; 0.000-0.103) | 0.094 (0.068-0.123) |
| Cell mix only | 27 | 6 | 0.918 (0.887-0.945; 0.882-0.945) | 0.824 (0.686-0.941; 0.655-0.932) | 0.795 (0.659-0.903) |
| 10 genes | 10 | 0 | 0.970 (0.951-0.985; 0.945-0.985) | 1.000 (1.000-1.000; 0.897-1.000) | 0.978 (0.938-1.000) |

### In plain words
- **Sensitivity:** of 328 tumours, the final model caught 326.
- **Specificity:** it cleared all 34 normals. With only 34, the true rate could plausibly be as low as about 0.90.
- **PR-AUC 1.000:** every normal got a higher "normal" score than every tumour (lowest normal 0.904, highest tumour 0.895). The 2 missed tumours scored between the cut-off (0.683) and 0.904. The cut-off stays as it was.
- **Resampled range 1.000-1.000** does not mean certainty. Redrawing patients cannot create an error that never happened.
- **Cell mix only** still does far better than always guessing tumour, so tissue make-up is a large part of the signal.

### Limits
The normals are tissue next to a tumour, not healthy people. All samples come from TCGA. This is not evidence that the model detects cancer cells, and it is not a diagnostic tool.
