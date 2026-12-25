# Step 7: Baselines

## 1. What is happening

### In plain words

Before you buy an expensive weather app, ask how well "tomorrow will be like today" does. If that lazy rule is right most of the time, the app has to beat it to be worth anything.

A **baseline** is such a lazy or very simple method. This step measures three of them. A later, more complex **model** (a rule learned from examples) has to beat their scores.

### In detail

Each sample gets a **label**, the true answer: "tumour" or "normal". Here "normal" means **adjacent normal**, healthy-looking tissue next to a tumour. It is not tissue from a healthy person.

This step uses only the **training set**, the samples we are allowed to learn from. It has 844 samples, of which 79 are normal. The **test set**, the samples locked away for one final exam, is not touched.

The three baselines:

1. **Always tumour.** Say "tumour" for every sample. It looks at no data.
2. **Cell mix only.** Use four numbers per sample: how active the marker genes for immune, stromal, fat and epithelial cells are. A **marker gene** is a gene switched on mostly in one kind of cell. **Stromal** cells are support tissue. **Epithelial** cells line ducts, and most breast cancers start from them.
3. **10 genes.** Pick the 10 genes that differ most between the two labels, then learn from only those.

Baselines 2 and 3 use **logistic regression**. It gives each input a **weight** (how strongly it pushes the answer), adds them up, and turns the total into a **probability** (a number from 0 to 1). Here it is the probability that the sample is normal.

### Testing fairly: cross-validation

A model must not be graded on samples it learned from. **Cross-validation** solves this.

- Cut the training set into 5 parts, called **folds**.
- Learn from 4 folds. Score the fifth.
- Repeat 5 times, so every sample is scored once.

The score a sample gets while its fold is held back is its **out-of-fold** score.

The tool is `StratifiedGroupKFold`. **Stratified** means each fold has a similar share of normals. **Group** means all samples from one patient stay in the same fold. The **seed** 42 is a fixed starting number for the random shuffle, so the folds are the same every run. Step 8 is planned to use the same folds, which makes the comparison fair.

### What happens inside each fold, for the 10 genes

All of these learn from the 4 learning folds only:

1. Keep genes that also exist in the validation study's gene list. (This one uses names only.)
2. Convert counts to **log CPM**. A **count** is the number of sequencing reads for a gene. **CPM** (counts per million) corrects for some samples having more reads than others. **Log** squashes huge numbers into a smaller range. This works on one sample at a time.
3. Drop barely active genes.
4. **Scale** each gene to a common range (average 0, spread 1).
5. Choose 10 genes with the **ANOVA F-test**. It scores a gene high when the two labels have very different averages compared with the variation inside each label.
6. Fit the logistic regression.

So the 10 genes may differ from fold to fold. That is correct. We are testing the *method* of picking 10 genes, not one fixed list.

### Choosing the cut-off

A probability is not yet an answer. A **threshold** is the cut-off: at or above it, call the sample "normal".

The script picks the threshold that gives the highest average of sensitivity and specificity (defined below), using the out-of-fold scores. "Always tumour" uses 0.5. Its probability of normal is always 0, so it never says "normal".

## 2. Data and files

A **data type** is the kind of value stored, such as text, whole number or decimal number.

### Inputs

| File | One row is | Columns and types |
|---|---|---|
| `results/split.tsv` | a patient | patient ID (text), set: train or test (text) |
| `results/samples.tsv` | a sample | file ID, patient ID, label (all text), and other sample details |
| `results/clean_counts.parquet` | a sample | one column per gene, 60,660 genes; raw counts (whole numbers) |
| `results/genes.tsv` | a gene | gene ID, gene name (text), and other gene details |
| `data/tables/recount3_G026.gtf.gz` | a gene feature | the validation study's gene list; only gene IDs are used |

A **TSV** file is a text table with tabs between columns. **Parquet** is a compact table format for large tables. A **GTF** file lists where genes are in the genome. **`.gz`** means compressed.

The script reads the whole count file, then keeps only the training rows.

### Tables made in memory

- **Cell-mix table:** 844 rows (samples) by 4 columns (immune, stromal, fat, epithelial). Each value is a decimal: the average log CPM of that cell type's marker genes. It is worked out again here with the step 5 code. One sample's score does not depend on other samples.
- **Label list `y`:** one whole number per sample. 1 means normal, 0 means tumour.

In most machine learning, the class coded 1 is the one you are "looking for". Here that is **normal**, the rare one. A **class** is one of the possible answers.

### Output

`results/baselines.tsv` has one row per baseline.

| Column | Type | Meaning |
|---|---|---|
| `model` | text | which baseline |
| `sensitivity` | decimal | share of tumours correctly called tumour |
| `specificity` | decimal | share of normals correctly called normal |
| `pr_auc` | decimal | average PR-AUC over the 5 folds, with normal as the class being found |
| `tumours_missed` | whole number | tumours wrongly called normal |
| `normals_missed` | whole number | normals wrongly called tumour |
| `pr_auc_sd` | decimal | how much PR-AUC varies between folds |
| `threshold` | decimal | the cut-off used |

**Precision** asks: of the samples I called normal, how many really were? **Recall** asks: of the real normals, how many did I find? **PR-AUC** summarises the trade-off between them across all thresholds. 1 is perfect. Guessing scores about the share of normals.

**SD** (standard deviation) measures spread. A large value means the folds disagree.

## 3. Tools and why

| Tool | What it does | Why this, not the obvious alternative |
|---|---|---|
| `DummyClassifier` | the "always tumour" rule | Could be typed by hand, but this one runs through the same scoring as the others. |
| `LogisticRegression` | the simple learner | A random forest (many decision trees voting) is more complex. A baseline should be simple. |
| `class_weight="balanced"` | makes mistakes on rare normals count more | Without it, the learner can favour the common class. Copying normals is another fix, but it is more work and easy to leak. |
| `SelectKBest` with `f_classif` | ANOVA F-test, keeps the top 10 genes | Picking famous cancer genes by hand would bring in outside opinion. The number 10 was fixed before seeing any result. |
| `make_pipeline` | chains the steps into one object | Running steps one by one makes it easy to learn from held-out samples by accident. |
| `StratifiedGroupKFold` | the 5 folds | Plain k-fold can put one patient's tumour in learning and their normal in scoring. |
| PR-AUC, sensitivity, specificity | the scores | **Accuracy** (share of all answers that are right) looks high just by saying "tumour". |

The shared scoring code is in `src/evaluate.py`. The baselines are in `src/07_baselines.py`. The script also has a **self-test**: a check on tiny made-up data where the right answer is known (`--self-test`).

## 4. Why it matters

- A score means little alone. "0.98" is impressive only if simple methods get much less.
- Tumour versus normal is usually an easy task. Simple methods may score near-perfectly. That would be a finding, not a failure.
- The cell-mix baseline is a warning light. In step 5, the fat score alone separated the two labels well (ROC-AUC 0.95, training data). So a model may succeed by noticing that normal tissue has more fat, not by detecting cancer cells.
- **Batch effects** (differences caused by lab handling) are also a risk. Most training normals (52 of 79) come from one hospital site. These baselines do not remove that problem.

What to expect from "always tumour", by simple arithmetic: it catches every tumour, clears no normal, and its PR-AUC should be about 0.09 (79 out of 844).

## 5. Common mistakes

- **Choosing genes before cross-validation.** If all 844 samples help pick the 10 genes, the held-out fold has already influenced the model. This is **leakage**: information from scoring samples sneaking into learning. Scores then look too good.
- **Judging by accuracy.** "Always tumour" would be right about 91% of the time and find no normal at all.
- **Mixing up which class is which.** Sensitivity here is about tumours. PR-AUC is about normals. So the "recall" inside PR-AUC is the same thing as specificity here.
- **Comparing different kinds of AUC.** Step 5 reported **ROC-AUC** (another curve score, where guessing gives 0.5). This step reports PR-AUC (guessing gives about 0.09). Do not compare the two numbers directly.
- **Treating these scores as final.** The threshold is chosen on the same out-of-fold scores that are then graded. So sensitivity and specificity are a little **optimistic** (better than you would get on new data).
- **Ignoring the spread.** Each fold holds only about 16 normals. One or two mistakes move the score noticeably.
- **Peeking at the test set.** It is used once, in step 10, and I ask you first.
- **Saying the model "detects cancer cells".** The cell-mix issue means we cannot claim that.

## 6. New terms

| Term | Meaning |
|---|---|
| Accuracy | share of all answers that are right |
| Adjacent normal | healthy-looking tissue next to a tumour |
| ANOVA F-test | a score for how differently a number behaves between groups, compared with variation within them |
| AUC | area under a curve; one number summarising it |
| Baseline | a very simple method used for comparison |
| Batch effect | a difference caused by lab handling, not biology |
| Bulk RNA-seq | measuring average gene activity of all cells in a piece of tissue |
| Cell mix | the proportions of cell types in a sample |
| Class | one of the possible answers |
| Class weight | how much a mistake on each class counts during learning |
| Count | number of sequencing reads assigned to a gene |
| CPM | counts per million reads; a correction for total reads |
| Cross-validation | rotating practice tests within the training set |
| Data type | the kind of value stored |
| Epithelial cell | a lining cell; most breast cancers start from these |
| Fold | one of the parts used in cross-validation |
| Gene | a stretch of DNA; its activity is what we measure |
| GTF | a text format listing genes and their positions |
| `.gz` | a compressed file |
| Label | the true answer for a sample |
| Leakage | scoring information influencing learning |
| Log | a function that shrinks large numbers more than small ones |
| Logistic regression | a simple learner that turns a weighted sum into a probability |
| Marker gene | a gene mostly active in one cell type |
| Model | a rule learned from examples |
| Optimistic | looks better than it really is |
| Out-of-fold | scored by a model that did not learn from that sample |
| Parquet | a compact table file format |
| Pipeline | processing steps chained into one object |
| PR-AUC | summary of precision against recall across thresholds |
| Precision | share of "normal" calls that are correct |
| Probability | a number from 0 to 1 saying how likely something is |
| Random forest | many decision trees that vote |
| Read | a short piece of sequence produced by the sequencing machine |
| Recall | share of real normals that were found |
| ROC-AUC | how well a score ranks one class above the other; 0.5 is guessing |
| Scale | put each column on a comparable range |
| Seed | a fixed starting number that makes randomness repeatable |
| Self-test | a check on made-up data with a known answer |
| Sensitivity | share of tumours correctly caught |
| Specificity | share of normals correctly cleared |
| Standard deviation (SD) | a measure of spread |
| Stratified | keeping similar class shares in each part |
| Stromal cell | a support-tissue cell |
| Test set | samples locked away for one final score |
| Threshold | the cut-off that turns a probability into an answer |
| Training set | samples used for learning |
| TSV | a text table separated by tabs |
| Weight | how strongly one input pushes the answer |

## 7. Test yourself

1. "Always tumour" is right for about 91% of training samples. Why is it still useless?
2. Why are the 10 genes chosen again inside every fold, instead of once at the start?
3. Suppose the cell-mix-only baseline scores almost as well as a later, complex model. What would that tell you?

## Answers

1. It never finds a normal. Its specificity is 0. Accuracy hides this because normals are rare.
2. Choosing once would let the held-out samples influence which genes are used. That is leakage, and it makes scores look too good.
3. Much of the separation can be had from the mix of cell types alone, such as the amount of fat. The complex model adds little, and its score should not be read as detecting cancer cells. It does not prove the complex model uses only cell mix. Step 11 checks its genes.

## Results (run on 25 December 2026, training data, cross-validation)

| Model | Sensitivity | Specificity | PR-AUC (mean of 5 folds, sd) | Tumours missed (of 765) | Normals missed (of 79) |
|---|---|---|---|---|---|
| Always tumour | 1.000 | 0.000 | 0.094 (0.002) | 0 | 79 |
| Cell mix only | 0.963 | 0.861 | 0.879 (0.053) | 28 | 11 |
| 10 genes | 0.978 | 0.987 | 0.972 (0.024) | 17 | 1 |

**What it means:** composition alone gets far, and ten genes get further. A larger model has little room left to improve. The self-test first failed on a bug in the cut-off function (two outputs read in the wrong order); it was fixed before these results.
