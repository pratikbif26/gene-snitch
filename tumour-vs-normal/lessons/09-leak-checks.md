# Step 9: Leak checks

## 1. What is happening

### In plain words

Imagine a student who scores very high on practice exams. You want to know if they really learned, or saw the answer sheet. So you give them an exam where the "correct answers" were drawn at random. Nobody can learn random answers. If the student still scores high, they are cheating somehow.

We do the same to our **model** (a rule learned from examples). We mix up the true answers and ask it to learn again. It should fail. Here, failing is good news.

### In detail

Each **sample** (one piece of tissue) has a **label** (the true answer): "tumour" or "normal". "Normal" means **adjacent normal**, which is healthy-looking tissue next to a tumour. It is not tissue from a healthy person.

**Leakage** means information reaching the model that it should not have during learning. It makes scores look better than they are.

**Check 1: shuffled labels**

1. Take the **training set** (the samples we may learn from) only.
2. **Shuffle** the labels. This deals the same labels out again in random order. The number of normals stays the same. The gene values do not move.
3. Load the model chosen in step 8, and train fresh copies of it.
4. Run **cross-validation**: cut the samples into 5 parts (**folds**), learn from 4, score the fifth, and rotate until each is scored. A patient's samples stay in one fold.
5. Record the score.
6. Do this 10 times, with a different shuffle each time.

All learned preparation of the data is redone inside every fold, because it is part of the model.

The score is **PR-AUC** for the normal class. It runs up to 1, and higher is better. It measures how well real normals are ranked above tumours. A model that knows nothing scores about the share of normals, here about **0.09**.

Ten shuffles are used because one could be lucky or unlucky.

**Check 2: patient overlap**

The script reads the list from step 4 that says which patient is in training and which is in the test set. The **test set** is the patients locked away for one final score. The script counts patients found on both sides, and patients listed twice. Both counts should be 0. It uses only the ID list, not the test samples' genes or labels.

### What this check does not do

- It repeats cross-validation for the **one chosen model**. It does not repeat the choice between all the models and settings from step 8. So it cannot measure how much that choosing flattered the score.
- It cannot detect **confounding**: a false clue that goes along with the true label, such as hospital or cell mix. Shuffling breaks that link too, so the score drops either way.
- It does not catch every leak. For example, a preparation step that never looks at labels could leak and still pass.

Passing means "no sign of this kind of cheating". It does not mean "the model is correct".

## 2. Data and files

A **file** is a named item saved on disk. **TSV** means tab-separated values: a text table with a tab between columns. **Parquet** is a compact table format that is not plain text. An **integer** is a whole number, a **decimal** has a fractional part, and **text** is letters and symbols.

### Inputs

| File | What one row is | Columns and data types |
|---|---|---|
| `results/split.tsv` | one patient | `patient_id` (text), `set` (text: train or test) |
| `results/samples.tsv` | one sample | includes `file_id` (text, names the count file), `patient_id` (text), `label` (text) |
| `results/clean_counts.parquet` | one sample | one column per gene; each value is a **count** (integer number of sequencing reads for that gene) |
| `results/model.joblib` | not a table | the chosen model and its **threshold** (cut-off for calling a sample normal), saved from step 8 |

The counts file also holds test samples. The script keeps only the training rows right after reading it.

The threshold is not used here. PR-AUC looks at all cut-offs.

Inside the script, the label becomes a number: 1 for normal, 0 for tumour.

### Output

| File | What one row is | Columns |
|---|---|---|
| `results/shuffled.tsv` | one shuffle (10 rows) | `shuffle` (integer, 0 to 9), `pr_auc` (decimal, the average over the 5 folds) |

The overlap counts are printed on screen, not saved to a file.

## 3. Tools and why

The script is `src/09_leak_checks.py`. A **script** is a file of instructions that Python runs.

| Tool | What it does | Why this and not the obvious alternative |
|---|---|---|
| Label shuffling with NumPy (a Python library for numbers) | Mixes up the labels | Alternative: just reread the code. Reading can miss mistakes. This tests what the code actually does |
| A **seed** (a starting number for the random generator), one per shuffle | Makes each shuffle repeatable | Alternative: unseeded randomness, which gives different numbers on each run |
| `evaluate.py` (our shared scoring code) | Runs the same cross-validation method as step 8 | Alternative: write it again. A new copy would not test the code we used |
| joblib (a tool for saving and loading Python objects) | Loads the saved model | Alternative: type the settings again, which risks a mismatch |
| scikit-learn (a Python machine learning library) | Makes folds, trains, computes PR-AUC | Alternative: our own code, which is more likely to have errors |
| pandas (a Python table library) | Reads and writes tables | Alternative: editing by hand, which is not repeatable |

The script also has a **self-test**: a quick trial on made-up data where the right answer is known. A perfect clue must score 1. The same data with shuffled labels must score low. Run it first.

The plan estimates 10 minutes to 2 hours of computer time, and about 1 hour of your time.

## 4. Why it matters

- Tumour versus normal is usually an easy task, so very high scores may be real. But a bug can also give very high scores. This check helps tell them apart.
- It is the last alarm before the test set, which we use only once. A problem found now can still be fixed.
- The project notes say to show shuffled-label results next to the model's results.

**What to expect:** PR-AUC near 0.09 in each shuffle, with some wobble above and below, and 0 patients on both sides. If the scores are far above 0.09, we stop and find out why before step 10.

## 5. Common mistakes

- **Thinking a low score is a failure.** With shuffled labels, low is what we want.
- **Comparing with 0.5.** For PR-AUC, the "knows nothing" level is the share of the class being found, about 0.09 here.
- **Using accuracy.** **Accuracy** is the share of all answers that are right. Always saying "tumour" would be about 91% accurate and find no normals.
- **Shuffling after training.** The labels must be shuffled before the model learns.
- **Shuffling the gene values too.** Only the labels are shuffled.
- **Running it once.** One random result tells you little.
- **Changing the model after seeing these numbers to make them look better.** This is a check, not a tuning step.
- **Treating a pass as proof.** See "What this check does not do".
- **Touching the test set.** It stays locked until step 10.

## 6. New terms

| Term | Meaning |
|---|---|
| Accuracy | Share of all answers that are right |
| Adjacent normal | Healthy-looking tissue next to a tumour |
| Class | One of the possible answers: tumour or normal |
| Confounding | A false clue that goes along with the true label |
| Count | Number of sequencing reads assigned to a gene |
| Cross-validation | Rotating practice tests inside the training set |
| Data type | The kind of value, such as text, integer or decimal |
| File | A named item saved on disk |
| Fold | One of the 5 parts used in cross-validation |
| Gene | A stretch of DNA; here, one column of activity values |
| Label | The true answer for a sample |
| Leakage | Information reaching the model that it should not have during learning |
| Library | Ready-made code you can reuse |
| Model | A rule learned from examples |
| Parquet | A compact table file format |
| Patient overlap | The same patient in both training and test sets |
| PR-AUC | Score summing up precision and recall over all cut-offs |
| Precision | Of the samples called normal, the share that really are |
| Python | The programming language we use |
| Recall | Of the real normals, the share that are found |
| Sample | One piece of tissue that was measured |
| Script | A file of instructions that Python runs |
| Seed | Starting number that makes randomness repeatable |
| Self-test | A trial on made-up data with a known right answer |
| Shuffle | Put values in random order |
| Test set | Patients locked away for one final score |
| Threshold | Cut-off for turning a score into an answer |
| Training set | Samples the model may learn from |
| TSV | Text table with tabs between columns |

## 7. Test yourself

1. Why is a low score good news in this step?
2. Why is the "knows nothing" PR-AUC about 0.09 and not 0.5?
3. The shuffled scores are all near 0.09. Does that prove the model is not relying on the hospital or the cell mix? Why?

## Answers

1. The labels are random, so there is nothing real to learn. A high score would mean information is leaking or the code is broken.
2. For PR-AUC, a model with no skill scores about the share of the class being found. Normals are about 9 in 100 samples.
3. No. Shuffling breaks the link between labels and everything else, including hospital and cell mix. Those need other checks, such as those in step 5, the cell-mix baseline in step 7 and gene interpretation in step 11.

## Results (run on 25 December 2026, training data only)
| Check | Result |
|---|---|
| Patients in both train and test | 0 |
| PR-AUC with real labels | 0.994 |
| PR-AUC with shuffled labels, 10 repeats | mean 0.130, range 0.095 to 0.207 |
| Share of normals | 0.094 |

**What it means:** with meaningless labels the score collapses, so there is no sign of a leak. The mean is above 0.094 mostly because each fold has only about 16 normals: a simulation of pure guessing averages 0.120. One repeat (0.207) is unusually high; pure guessing reaches that about once in 4,000 tries in the same simulation.
This check repeats cross-validation for the chosen model only, not the choice between models.

### 50 more shuffles (training data only)
Each run relearned the gene filter, scaling and LASSO's gene selection inside every fold, with the model's settings fixed. New random seeds (10 to 59).

| Runs | Mean PR-AUC | Range | At 0.207 or higher |
|---|---|---|---|
| New 50 | 0.120 | 0.086 to 0.176 | 0 |
| All 60 | 0.122 | 0.086 to 0.207 | 1 (the earlier run, 0.2066) |

**What it means:** the new mean matches the 0.120 that pure guessing gave in the simulation. The one high run did not repeat, so it looks like chance. No sign of a leak. The saved model was not changed.
