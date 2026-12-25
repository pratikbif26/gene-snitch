# Step 8: Train and tune

## 1. What is happening

### In plain words

Think of choosing a cook for a restaurant. You have two candidates. Each tries a few styles. They all cook the same five practice meals. You write down every score. If the fancy cook is only a little better than the plain one, you hire the plain one. The real opening night has not happened yet.

Here the "cooks" are two kinds of **model** (a rule learned from examples). The practice meals are parts of the **training set** (the samples we are allowed to learn from). Opening night is the **test set** (samples locked away for one final exam). This step does not use it.

### In detail

Each **sample** (one piece of tissue) has a **label** (the true answer), "tumour" or "normal". "Normal" means **adjacent normal**: healthy-looking tissue next to a tumour, not tissue from a healthy person. The training set has 844 samples, and 79 are normal.

**The two model types**

- **Logistic regression** gives each gene a **weight** (how strongly it pushes the answer). It adds them up and turns the total into a **probability** (a number from 0 to 1) that the sample is normal.
- **LASSO** is logistic regression with an **L1 penalty**: a cost for using weights. It pushes many weights to exactly zero. So only some genes are used.
- A **decision tree** asks a chain of yes or no questions, such as "is gene A above this value?". A **random forest** builds many trees, each on a random resample, and lets them vote. This one has 500 trees.

**Settings to try**

A **setting** (or **hyperparameter**) is a choice made before learning, not learned from data.

| Model | Setting | Values tried | Meaning |
|---|---|---|---|
| LASSO | `C` | 7 values from 0.001 to 1 | Small C = strict penalty = fewer genes |
| Random forest | `min_samples_leaf` | 1 or 5 | Smallest number of samples allowed at the end of a branch. 5 gives simpler trees |

That makes 9 candidates. Trying settings and keeping the best is called **tuning**.

Both model types use **class weights**: a mistake on a rare normal counts more than a mistake on a common tumour.

**Cross-validation** (rotating practice tests)

- Cut the training set into 5 parts, called **folds**.
- Learn from 4. Score the fifth. Repeat until each has been scored.
- A score given to a held-back sample is its **out-of-fold** score.
- A patient's samples always stay in one fold.
- The folds are the same as in step 7, so the comparison is fair.

Inside every fold, the step 6 **pipeline** (processing steps chained into one object) learns again from the 4 learning folds. It converts **counts** (sequencing reads per gene) to **log CPM** (corrected for total reads, then squashed to a smaller range). It drops barely active genes. It **scales** each gene (average 0, spread 1).

**How the winner is picked**

The main score is **PR-AUC**, explained in section 2. Each candidate has an average over 5 folds and a **standard deviation** or **SD** (how much the folds differ).

1. Find the LASSO setting with the best average.
2. Subtract its SD. Any LASSO at or above that line is "close enough".
3. Of those, take the smallest C. It is the strictest one.
4. Take the best random forest. It wins only if it beats that LASSO by more than one SD (the forest's SD).

This is decision D6 in the plan: when scores are close, prefer the simpler model.

**Made-up example of the rule.** Three LASSO settings score 0.80, 0.94 and 0.95, each with SD 0.02. The line is 0.95 - 0.02 = 0.93. So 0.94 and 0.95 are close enough. The one with the smaller C (0.94) is picked. A forest at 0.96 does not beat 0.94 by more than 0.02 (it is at the edge), so LASSO stays. A forest at 0.99 would win. These are not project results.

**The threshold**

A **threshold** is the cut-off that turns a probability into an answer. At or above it, call the sample "normal". Decision D5 picks the cut-off with the highest average of sensitivity and specificity (defined below), using the out-of-fold scores.

**Last**, the winner learns once more from all 844 training samples and is saved.

**A check by hospital site.** A **site** is the hospital that supplied the sample. It is the second part of the patient ID. Site BH supplies 52 of the 79 training normals. So the script counts errors for BH and for all other sites separately.

## 2. Data and files

A **data type** is the kind of value stored: text, whole number or decimal number.

### Inputs

| File | One row is | Columns and types |
|---|---|---|
| `results/split.tsv` | a patient | patient ID (text), set: train or test (text) |
| `results/samples.tsv` | a sample | file ID, patient ID, label (text), and other details |
| `results/clean_counts.parquet` | a sample | one column per gene (60,660); raw counts (whole numbers) |
| `data/tables/recount3_G026.gtf.gz` | a feature of a gene | the validation study's gene list; only gene IDs are used |

A **TSV** is a text table with tabs between columns. **Parquet** is a compact table format. A **GTF** file lists genes and their positions. **`.gz`** means compressed. The **validation study** is another lab's data, used in step 12.

The count file holds all samples, but the script keeps only training rows. It keeps only genes that the validation study also lists. This uses names, not expression values.

In memory, the label list has one whole number per sample: 1 = normal, 0 = tumour.

### Outputs

**`results/cv_results.tsv`** has one row per candidate (9 rows).

| Column | Type | Meaning |
|---|---|---|
| `model` | text | LASSO or random forest |
| `setting` | decimal or whole number | C for LASSO; `min_samples_leaf` for the forest |
| `sensitivity` | decimal | share of tumours correctly called tumour |
| `specificity` | decimal | share of normals correctly called normal |
| `pr_auc` | decimal | average PR-AUC of the 5 folds |
| `tumours_missed` | whole number | tumours called normal |
| `normals_missed` | whole number | normals called tumour |
| `pr_auc_sd` | decimal | spread of PR-AUC between folds |
| `threshold` | decimal | the cut-off for this candidate |

**Precision** asks: of the samples called normal, how many really were? **Recall** asks: of the real normals, how many were found? **PR-AUC** summarises this trade-off over all thresholds, with normal as the **class** (possible answer) being found. 1 is perfect. Guessing gives about the share of normals.

**`results/model.joblib`** is not a table. It holds the fitted pipeline and the threshold. **joblib** is a tool that saves Python objects to a file.

**`notes/final_model.md`** is a short text note. It records the winner, its setting, threshold and scores, and the errors by site. For LASSO it also records how many genes have a non-zero weight.

## 3. Tools and why

| Tool | What it does | Why this, not the obvious alternative |
|---|---|---|
| LASSO (`LogisticRegression`) | weighted sum of genes | Plain logistic regression would give weights to very many genes. LASSO is easier to inspect in step 11. |
| `liblinear` | the **solver** (the method that finds the weights) | It can handle the L1 penalty. |
| `RandomForestClassifier` | many voting trees | A single tree is easy to **overfit** (memorise the training samples). Voting reduces this. A forest can also use gene combinations that a weighted sum misses. |
| `class_weight="balanced"` | weighs rare normals more | Copying normals is another fix. It takes more work and can cause leakage. |
| `StratifiedGroupKFold` | the 5 folds | Plain k-fold could put one patient in both learning and scoring. **Stratified** means each fold has a similar share of normals. **Group** means a patient stays together. |
| Pipeline | repeats preprocessing inside each fold | Preprocessing once on everything would let held-out samples leak in. |
| PR-AUC | the score used to choose | **Accuracy** (share of all answers that are right) looks high even if you always say "tumour". |
| seed 42 | fixed start for randomness | Without it, each run could give different folds and forests. |

The script is `src/08_train.py`. Shared scoring code is in `src/evaluate.py`. Its **self-test** (`--self-test`) checks only the picking rule, on made-up scores.

## 4. Why it matters

- This is where the learning happens. The test set stays closed.
- The model, setting and threshold are written down **before** step 10. So they cannot be adjusted to flatter the test score.
- Compare the winner with the step 7 baselines. A **baseline** is a very simple method. If the winner barely beats it, say so.
- A high score may not mean the model detects cancer cells. In step 5, the fat-gene score alone separated the two labels well. Normal tissue differs in **cell mix** (the proportions of cell types).
- **Batch effects** (differences caused by lab handling) are a risk too. Most normals come from one site.

Planned computer time is 10 minutes to 2 hours. There are 45 cross-validation fits plus one final fit.

## 5. Common mistakes

- **Leakage.** This means information from scoring samples sneaks into learning. Example: filtering genes using all samples before making folds.
- **Treating these scores as honest.** You picked the best of 9 candidates and a threshold using the same out-of-fold scores. So the numbers are **optimistic** (better than on new data).
- **Reading C backwards.** Small C means a stronger penalty.
- **Choosing the forest for a tiny gain.** The rule asks for more than one SD.
- **Over-reading LASSO genes.** A zero weight does not mean a gene is unimportant. When genes move together, LASSO may keep one and drop the others. A non-zero weight does not prove cause.
- **Over-reading the site check.** Other sites have only 27 normals. One mistake moves specificity noticeably. It is also not a test on unseen hospitals, because every site can appear in the learning folds.
- **Assuming the threshold fits exactly.** It was chosen from models trained on 4 folds. The final model learns from 5, so its probabilities may differ slightly.
- **Changing things after step 10.** The model is then **frozen** (not to be changed).
- **Loading unknown `.joblib` files.** Loading one can run code. Only load files you made. This one also needs `src/preprocess.py` to load.

## 6. New terms

| Term | Meaning |
|---|---|
| Accuracy | share of all answers that are right |
| Adjacent normal | healthy-looking tissue next to a tumour |
| Baseline | a very simple method used for comparison |
| Batch effect | a difference caused by lab handling |
| `C` | LASSO strictness setting; smaller is stricter |
| Cell mix | proportions of cell types in a sample |
| Class | one of the possible answers |
| Class weight | how much a mistake on each class counts |
| Count | sequencing reads assigned to a gene |
| CPM | counts per million reads |
| Cross-validation | rotating practice tests inside the training set |
| Data type | the kind of value stored |
| Decision tree | a chain of yes or no questions |
| Fit | to learn from data |
| Fold | one part used in cross-validation |
| Frozen | not to be changed any more |
| Gene | a stretch of DNA whose activity we measure |
| GTF | a text format listing genes and positions |
| `.gz` | a compressed file |
| Hyperparameter (setting) | a choice made before learning |
| joblib | a tool that saves Python objects |
| L1 penalty | a cost on weights that pushes many to zero |
| Label | the true answer for a sample |
| LASSO | logistic regression with an L1 penalty |
| Leakage | scoring information influencing learning |
| Log | a function that shrinks large numbers more than small ones |
| Logistic regression | turns a weighted sum into a probability |
| Model | a rule learned from examples |
| Optimistic | looks better than it really is |
| Out-of-fold | scored by a model that did not learn from that sample |
| Overfit | memorise training samples instead of learning a general rule |
| Parquet | a compact table format |
| Pipeline | processing steps chained into one object |
| PR-AUC | summary of precision against recall |
| Precision | share of "normal" calls that are correct |
| Probability | a number from 0 to 1 for how likely something is |
| Random forest | many decision trees that vote |
| Read | a short piece of sequence from the sequencing machine |
| Recall | share of real normals found |
| Sample | one piece of tissue that was measured |
| Scale | put each gene on a comparable range |
| Seed | a fixed number that makes randomness repeatable |
| Self-test | a check on made-up data with a known answer |
| Sensitivity | share of tumours correctly caught |
| Site | the hospital that supplied the sample |
| Solver | the method that finds the weights |
| Specificity | share of normals correctly cleared |
| Standard deviation (SD) | a measure of spread |
| Stratified | similar class shares in each part |
| Test set | samples kept for one final score |
| Threshold | cut-off that turns a probability into an answer |
| Training set | samples used for learning |
| TSV | a tab-separated text table |
| Tuning | trying settings and keeping the best |
| Validation study | another lab's data, used to check the model |
| Weight | how strongly one input pushes the answer |

## 7. Test yourself

1. The best LASSO scores 0.96 (SD 0.02) at C = 0.1. At C = 0.01 it scores 0.95. Which C is picked, and why? (Made-up numbers.)
2. Why are the cross-validation scores of the chosen model likely to be too good?
3. Why does the script count errors for site BH and other sites separately?

## Answers

1. C = 0.01. Its 0.95 is within one SD of the best (the line is 0.94), and it is the smaller, stricter setting.
2. The same scores were used to choose the model, its setting and the threshold. A winner picked from many candidates has partly been lucky.
3. Most normals come from BH. The model might learn what BH samples look like, not what normal tissue looks like. Separate counts can show a warning sign, though they cannot prove there is no such problem.

## Results (run on 25 December 2026, about 100 seconds, training data, cross-validation)
| Model | Setting | Sensitivity | Specificity | PR-AUC (sd) | Tumours missed (of 765) | Normals missed (of 79) |
|---|---|---|---|---|---|---|
| LASSO | C 0.001 | 1.000 | 0.000 | 0.094 (0.002) | 0 | 79 |
| LASSO | C 0.0032 | 0.954 | 1.000 | 0.967 (0.032) | 35 | 0 |
| LASSO | C 0.01 | 0.977 | 1.000 | 0.978 (0.030) | 18 | 0 |
| **LASSO** | **C 0.0316** | **0.993** | **1.000** | **0.994 (0.009)** | **5** | **0** |
| LASSO | C 0.1 | 0.996 | 1.000 | 0.996 (0.007) | 3 | 0 |
| LASSO | C 0.32 | 0.996 | 1.000 | 0.995 (0.007) | 3 | 0 |
| LASSO | C 1 | 0.996 | 1.000 | 0.993 (0.010) | 3 | 0 |
| Random forest | leaf 1 | 0.992 | 1.000 | 0.991 (0.011) | 6 | 0 |
| Random forest | leaf 5 | 0.988 | 1.000 | 0.991 (0.011) | 9 | 0 |

**Chosen:** LASSO, C 0.0316, 18 genes, threshold 0.6827. It is the strictest setting within one standard deviation of the best. Random forest did not score higher.
C 0.001 is so strict that it keeps no genes, so it behaves like guessing.

**What it means:** the model beats the 10-gene baseline (0.972) by a little. These scores are optimistic, because the setting and threshold were chosen with them. Errors are similar for site BH and other sites.
