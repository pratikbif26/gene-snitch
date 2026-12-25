# Step 12: External validation (12-external)

## 1. What is happening

### In plain words

You learned to drive in your own town and passed your test there. Now you drive in a town you have never seen. The car and your habits stay the same. Only the roads change.

Here the **model** (rules a computer learned from examples) is the driver. It learned from one collection of breast samples, called TCGA. Now it meets samples from another study. It gets no extra lessons first.

### In detail

The script `src/12_external.py` is planned to do this, in order:

1. **Download** (copy from the internet) the data for study SRP042620, also known as GSE58135. A **study** is one research project's set of samples.
2. Keep **84 primary tumours** and **51 adjacent normals**. A **primary tumour** is the tumour where the cancer started. **Adjacent normal** is healthy-looking tissue next to a tumour. It is not tissue from a healthy person.
3. Leave out **cell lines** (cells grown in the lab) and breast reduction samples.
4. Check that all **18 genes** the model uses are present. A **gene** is a stretch of DNA; here we measure how active it is.
5. Check that the **units** (what the numbers measure) suit the model.
6. Score the saved **LASSO** model once. LASSO is a method that uses only a few genes. It was chosen at step 8.
7. Use the same **cut-off** (the score at which a sample is called normal).
8. Work out **95% ranges**, which show how uncertain each score is.

There is no **retraining** (learning again). Nothing is adjusted after seeing the scores.

The checks in 4 and 5 come **before** any score. If something does not match, it is reported first.

## 2. Data and files

A **file** holds data on disk. A **table** has **rows** (lines across) and **columns** (lines down). A **data type** is the kind of value, such as text or a number.

### Inputs

| Input | Rows | Columns | Data type |
|---|---|---|---|
| recount3 gene table for SRP042620 | one per gene | one per sample | numbers: summed coverage |
| recount3 sample details (**metadata**, data about the data) | one per sample | facts about the sample, such as its group | mostly text |
| `data/tables/recount3_G026.gtf.gz`, the older gene list | one per gene feature (a gene or a part of one) | location and ID details | text and whole numbers |
| `results/model.joblib`, the saved model and cut-off | not a table | not a table | a saved Python object |

Note that the recount3 gene table is **turned sideways** compared with ours. The model needs one row per sample and one column per gene. The script must flip it. This is called **transposing**.

A **.gz** file is compressed (squeezed to save space). A **GTF** file is a standard text list of genes and their positions.

### Output

`results/external_scores.tsv` is the planned output. A **TSV** file is a text table with tabs between columns. Expect a row for the scored model, with its cut-off, three scores, mistake counts and ranges. Scores and ranges are decimal numbers. Mistake counts are whole numbers. The exact column names depend on the finished script.

## 3. Tools and why

### recount3

**recount3** is a public project that processed many RNA studies in one consistent way. **RNA** is the working copy a cell makes from an active gene. **Bulk RNA-seq** measures the average gene activity of all the cells in a piece of tissue.

The obvious alternative is the authors' own processed table. recount3 was chosen because it is uniformly processed and confirmed downloadable. It is still **not** processed the same way as TCGA.

**GEO** (Gene Expression Omnibus) is a public database where the study is listed as GSE58135. SRP042620 is the same study's ID in recount3.

**METABRIC**, another big breast cancer dataset, was not used. It used **microarrays**, an older technology that measures genes differently.

### Matching genes by Ensembl ID

An **Ensembl ID** is a gene's code, such as `ENSG00000141510.18`. The part after the dot is the **version**. The two datasets use different gene list releases (v36 ours, v26 theirs), so versions can differ. The script compares the part before the dot.

Gene names are the obvious alternative. They are not used because names change and can repeat.

IDs ending `_PAR_Y` are second copies of genes found on both sex chromosomes. They are dropped to avoid duplicates.

### Making the units suitable

A **read** is a short piece of sequence from the sequencing machine.

- Our TCGA data holds **read counts**: how many reads landed on each gene.
- recount3 holds **summed read coverage**: for every position in the gene, how many reads cover it, all added up.

With 100-letter reads, one read adds about 100 to coverage but 1 to a count. So the raw numbers are far bigger. Feeding them in as counts would look wrong.

The fix is **CPM** (counts per million). For each sample:

`CPM = gene's value / sum over all shared genes x 1,000,000`

**Shared genes** are those in both gene lists. Because CPM is a share of the sample's own total, a factor like read length largely cancels. It does not remove every difference between the two processing methods. So "suitable" does not mean "identical".

After CPM, the model takes a **logarithm** (log2 of CPM + 1), which shrinks huge values. It then applies **scaling**: subtract each gene's average and divide by its spread. Both averages and spreads come from **TCGA training data**. They are not recalculated on the new study.

All shared genes are needed for the CPM total, not only the 18.

### The three scores

A **class** is a possible answer: tumour or normal.

| Score | Plain question |
|---|---|
| **Sensitivity** | Of the 84 tumours, what share was caught? |
| **Specificity** | Of the 51 adjacent normals, what share was cleared? |
| **PR-AUC** | Across all cut-offs, how well are normals picked out without false alarms? 1 is best. |

PR stands for **precision** (of those called normal, the share that really are) and **recall** (of the real normals, the share found). AUC means area under the curve.

**Accuracy** (share of all answers right) is not used. It can look good while one class is badly wrong.

### 95% ranges

A **95% range** shows how much a score could plausibly move with a different draw of samples. A common method is the **bootstrap**: redraw from your samples many times, with repeats allowed, and score each draw. Samples from one person are related and should be drawn together. Check how the finished script handles this.

If a score is exactly 1 or 0, the bootstrap range can collapse to a point. That does not mean certainty. An **exact (Clopper-Pearson) range**, worked out by formula from the number right and the total, still has width.

### Software

**Python** is the programming language. A **script** is a file of Python instructions. **pandas** and **NumPy** handle tables and numbers. **scikit-learn** is the machine learning library. **joblib** loads the saved model.

## 4. Why it matters

- It asks whether the model learned something that **travels** beyond TCGA.
- The test at step 10 used patients the model had not seen, but from the same project. This step changes the lab and the processing.
- A drop in scores is expected to some degree. A poor result is **reported, not tuned away**.
- The plan is to show internal and external results side by side.

Limits to keep in mind:

- Only two tumour subtypes are included: **ER-positive** (the tumour has receptors for the hormone oestrogen) and **triple-negative** (it lacks three common receptors). A **receptor** is a protein that receives a signal.
- Even a good score would not show that the model detects cancer cells. The mix of cell types, such as fat, can differ between tumour and adjacent tissue.
- It would not make this a diagnostic tool. This is a learning project.

## 5. Common mistakes

- **Changing the cut-off** because the new scores look off. That tunes on the validation set.
- **Refitting the scaling** on the new study. It is a form of retraining.
- **Treating coverage as counts.**
- **Forgetting to flip the table.**
- **Matching IDs with versions attached.** Many genes would seem to be missing.
- **Filling a missing gene with zero** without saying so. Zero means "not active", which is a different claim from "not measured".
- **Comparing PR-AUC directly with TCGA's.** A model with no skill scores about the share of normals. Here that is 51 / 135, about 0.38. In the TCGA test set it was about 0.09.
- **Reading small differences as real.** With 51 normals, one sample moves specificity by about 2 percentage points.
- **Running again with tweaks** until the score improves. Any extra analysis after a failure must be clearly labelled as extra.

## 6. New terms

| Term | Meaning |
|---|---|
| External validation | Testing a finished model on data from a different study |
| Frozen | Not allowed to change |
| Training data | The samples the model learned from |
| Test set | Samples held back to score the finished model |
| TCGA | The Cancer Genome Atlas, a public cancer dataset |
| Tune | Adjust a model or setting to get a better score |
| Fit (refit) | Calculate learned numbers from data (again) |
| Probability | A number from 0 to 1; here, how likely "normal" is |
| Confounding | Something else, such as lab or cell mix, that lines up with the answer and can mislead |
| Processing | The computer steps that turn reads into gene values |
| Sequencing | Reading the order of letters in DNA or RNA pieces |
| DNA | The molecule that stores genes |
| Sex chromosomes | The X and Y packages of DNA |
| Protein | A working molecule built from a gene's instructions |
| Library | Ready-made code you can reuse |

Other terms are defined in bold where they first appear.

## 7. Test yourself

1. Why can recount3 numbers not be fed to the model as if they were counts, and what fixes most of this?
2. The specificity is disappointing, and a different cut-off would improve it. What should you do?
3. A model with no skill would score about what PR-AUC on this external set, and why does that matter?

## Answers

1. They are summed coverage, so one read adds many units. Converting each sample to CPM over the shared genes turns values into shares of the sample's total. Some processing differences remain.
2. Keep the cut-off. Report the result as it is. Any look into the cause is a clearly labelled extra analysis.
3. About 0.38 (51 normals out of 135 samples). This is much higher than in the TCGA test set, so the two PR-AUC values do not start from the same floor.

## Results (scored once on 25 December 2026; no retraining, same cut-off)
Data: GSE58135 through recount3 (SRP042620). 84 primary tumours and 51 adjacent normals. 33 other runs (cell lines and breast reduction samples) were left out.

### Checks made before scoring
- All 57,562 shared genes and all 18 model genes were found. No missing or negative values.
- Units: summed read coverage instead of read counts, about 68 times larger per sample. Counts per million cancels a whole-sample factor, not gene-by-gene differences.
- Same-group medians differed for several model genes (log2 CPM, TCGA training to this study): tumours COL10A1 6.67 to 5.07, CCN4 4.77 to 2.66, MMP11 8.31 to 6.84; normals VEGFD 5.05 to 3.72, LRRC3B 1.60 to 0.64.
- Patients could not be identified, so ranges resample samples.
- The cell-mix baseline used totals over shared genes, which hold 99.9% to 100% of training reads.

### Internal and external, side by side (95% ranges)
Sensitivity and specificity ranges are exact; PR-AUC ranges are resampled.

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

The final model missed 0 of 84 tumours and 5 of 51 normals.

### What it means
- The model still works on another lab's data. It caught every tumour and cleared 46 of 51 normals.
- Specificity is lower than on the TCGA test set. The ranges overlap, so the size of the drop is uncertain.
- PR-AUC cannot be compared directly between the two data sets, because guessing scores 0.094 in one and 0.378 in the other.
- Cell mix alone misses many more tumours here (24 of 84) than the gene models do.
- Limits: only ER-positive and triple-negative tumours; adjacent normals, not healthy tissue; this is not a diagnostic tool.
Nothing was adjusted after seeing these results.
