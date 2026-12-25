# Step 4: Split by patient

## 1. What is happening

### In plain words

We lock some patients in a drawer until the end.

Think of a school exam. Students practise on one set of questions. The real exam uses questions they have never seen. If the exam questions leak into practice, a high mark means nothing.

Here, about 70% of patients are for practice. This is the **training set**. About 30% are for the exam. This is the **test set**.

### In detail

The **script** (a file of code that you run) is `src/04_split.py`. It was still being written when this lesson was made.

It does this:

1. **Stops if a split already exists.** If `results/split.tsv` is there, it refuses to run.
2. **Reads the sample table** from Step 3. A **sample** is a piece of tissue that was measured.
3. **Makes a list of patients**, one entry each. It notes whether each patient has a normal sample. Every patient has a tumour sample.
4. **Splits the patients**, not the samples. A patient's tumour and normal therefore stay on the same side.
5. **Stratifies.** To **stratify** means to keep the same mix on both sides. About 10% of patients have a normal sample (113 of 1,093). So each side should have about 10%.
6. **Uses seed 42.** A computer's "random" choices start from a number called a **seed**. The same seed, input and software version give the same split again. The number 42 has no special meaning.
7. **Saves the list**, then prints a count table and the number of patients on both sides.

## 2. Data and files

### Input: `results/samples.tsv`

A **TSV** file is a text table with columns separated by tabs. A **row** is a line across. A **column** is a line down.

Here, one row is one kept sample. The script uses two columns.

| Column | Data type | Meaning |
|---|---|---|
| `patient_id` | text | Which patient the sample came from. |
| `label` | text | The known answer: `tumor` or `normal`. |

A patient with a normal sample has two rows. No gene values are read at this step.

### Output: `results/split.tsv`

One row is one **patient**, not one sample. So 1,093 rows are expected.

| Column | Data type | Meaning |
|---|---|---|
| `patient_id` | text | The patient. |
| `set` | text | `train` or `test`. |

This file must never change. Later steps read it to know which samples they may use.

### Expected counts

These are worked out from the PDF's totals. They are not results.

| Side | Patients | Tumour samples | Normal samples |
|---|---|---|---|
| Train | about 765 | about 765 | about 79 |
| Test | about 328 | about 328 | about 34 |
| Total | 1,093 | 1,093 | 113 |

## 3. Tools and why

| Tool | What it does | Why this, not the obvious alternative |
|---|---|---|
| **pandas** (a Python add-on for tables) | Reads, groups and saves tables. | A spreadsheet split by hand cannot be repeated exactly. |
| **scikit-learn** `train_test_split` (from a machine learning add-on) | Splits a list at random, with stratification. | Picking patients yourself can bring in bias, even by accident. |
| **Stratification** | Keeps the share of patients with normals equal. | A plain random split could put too few of the rare normals on one side. |
| **Fixed seed (42)** | Makes the random split repeatable. | With no seed, each run gives a different split. |
| **Refusal to overwrite** | Protects the saved split. | Trusting yourself not to rerun it is weaker. |

Why split a list of patients, and not the table of samples? Splitting samples could put a patient's tumour in training and their normal in testing.

The script also has a **self-test**: a check on made-up patients. You run it with `--self-test`. It confirms that each patient appears once, the mix is kept, and shuffling the input rows changes nothing.

The plan estimates 30 minutes of your time and seconds of computer time.

## 4. Why it matters

- **It is the main defence against leakage.** **Leakage** is test information influencing training. It makes scores look better than they are.
- **It comes before preprocessing.** **Preprocessing** means adjusting the numbers before a model sees them. Anything learned there must come from training patients only.
- **It makes the final score honest.** The test set is used once, at Step 10, and only after you agree.
- **It limits what we can claim.** With only about 34 test normals, the specificity range will be wide. **Specificity** is the share of normals correctly cleared.

The test patients still come from the same project (TCGA) as the training patients. So this is not a test on another lab's samples. That is Step 12.

## 5. Common mistakes

- **Splitting samples instead of patients.** The same person then sits on both sides.
- **Trying other seeds to get a nicer score.** That is choosing the exam after seeing the marks.
- **Deleting `split.tsv` to redo it.** The refusal is there on purpose. If you think the split is wrong, stop and ask first.
- **Peeking at test patients.** No plots and no statistics on their gene values.
- **Filtering or scaling genes before the split.** That leaks.
- **Confusing patient counts with sample counts.** Test has about 328 patients but about 362 samples (328 + 34).
- **Thinking stratified means balanced.** It keeps the mix at about 10 tumours per normal. It does not make it 50 to 50.

## 6. New terms

- **Data / file:** recorded information / a named item that stores it.
- **Code / script / run:** instructions for a computer / a file of them / to carry them out.
- **Python:** the programming language used here.
- **Add-on (library):** ready-made code you can use, such as pandas or scikit-learn.
- **Table, row, column:** a grid, one line across, one line down.
- **Data type / text:** the kind of value / letters and symbols.
- **TSV:** a tab-separated text table.
- **ID:** a code that identifies something.
- **Sample:** tissue taken for measurement.
- **Gene:** a section of DNA that carries instructions. **DNA** is the stored genetic material.
- **Tumour / adjacent normal:** cancer tissue / healthy-looking tissue next to it. Adjacent normal is not tissue from a healthy person.
- **Label:** the known answer for a sample.
- **Model:** a pattern learned from examples.
- **Machine learning:** programs that learn patterns from examples.
- **Training set / test set:** patients used to learn / patients held back to check.
- **Split:** dividing patients into those two sets.
- **Stratify:** to split while keeping the same mix on each side.
- **Random / seed:** by chance / the starting number that makes chance repeatable.
- **Software version:** which release of a program you have.
- **Bias:** a slant that makes results misleading.
- **Leakage:** test information influencing training.
- **Preprocessing:** adjusting data before a model uses it.
- **Specificity:** the share of normals correctly cleared.
- **Self-test:** code that checks other code on made-up data.
- **Overwrite:** to replace an existing file.
- **TCGA:** The Cancer Genome Atlas, the public cancer project that made this data.

## 7. Test yourself

1. Why do we split by patient and not by sample?
2. What does "stratified on having a normal sample" achieve?
3. After seeing a disappointing score later, a friend suggests trying seed 7 instead of 42. Why is this a bad idea?

&nbsp;

&nbsp;

&nbsp;

## Answers

1. A patient's tumour and normal share that person's biology. If they sit on different sides, information from the test set reaches training, and the score looks too good.
2. Both sides get about the same share of patients with a normal (about 10%). So the rare normals are not crowded onto one side.
3. It picks the split using the test result. The test set would no longer be unseen, and the score would not be honest.
