# Step 6: Preprocess

## 1. What is happening

### In plain words

We put all samples on a comparable scale.

Think of exam marks from different papers. One paper is out of 50. Another is out of 200. A mark of 40 means different things. So you turn marks into percentages first.

Our samples are like that. Some were sequenced more deeply than others. A gene can have a bigger count only because more reads were taken. **Preprocessing** (preparing raw numbers for a model) removes that difference.

### In detail

The script `src/preprocess.py` does this, in order. It was still being written when this lesson was made.

| Order | Action | Learns from data? |
|---|---|---|
| 1 | Keep genes that are also in the recount3 GENCODE v26 gene list | No. Uses gene names and IDs only |
| 2 | Turn each sample's counts into CPM over those genes | No. Each sample uses only itself |
| 3 | Take log2(CPM + 1) | No. A fixed formula |
| 4 | Keep genes with CPM of at least 1 in at least 10% of samples | **Yes**, from the training fold |
| 5 | Scale each gene | **Yes**, from the training fold |

**Step 1: shared genes.** At step 12 we test the model on another study. That study uses an older gene list. The model can only use genes that both lists have.

- A gene ID looks like `ENSG00000000003.15`. The `.15` is the **version suffix**. It can differ between lists, so we remove it before matching.
- Some IDs end in `_PAR_Y`. These are second copies, on the Y chromosome, of genes that are also on X. We drop them **first**. This avoids duplicate IDs.

**Step 2: CPM** (counts per million).

CPM = gene count / sample total x 1,000,000

The sample total is summed over the shared genes only. That way both studies are calculated the same way. Made-up example: 50 reads out of 25 million gives CPM 2. So does 100 reads out of 50 million.

**Step 3: log.** A few genes have huge values. A logarithm squeezes them. `log2` counts doublings. The `+ 1` is there because the log of zero does not exist.

| CPM | log2(CPM + 1) |
|---|---|
| 0 | 0 |
| 1 | 1 |
| 3 | 2 |
| 1,023 | 10 |

**Step 4: low-gene filter.** Some genes are barely active. Their values are mostly noise. We keep a gene if at least 10% of the training-fold samples have CPM of 1 or more. The 10% is about the share of normal samples. So a gene that is active only in normals has a chance to stay. This cut-off is our own project choice (D4 in the plan), not from the PDF.

**Step 5: scaling.** For each gene:

scaled value = (value - training mean) / training standard deviation

A scaled value of 0 means "average". A value of 2 means "two standard deviations above average".

### Fit and transform

Learned steps have two parts.

- **fit**: look at training samples and remember numbers (which genes to keep, each mean, each standard deviation).
- **transform**: apply those remembered numbers to any samples.

Test samples are only ever transformed. They are never used to fit.

A scikit-learn **Pipeline** chains the steps into one object. In **cross-validation**, the training data is cut into 5 parts, called **folds**. Each part takes one turn as the practice test. The other four are the training fold. The Pipeline is fitted again each time, on those four only.

## 2. Data and files

This step makes **no new data table**. Its product is code: a reusable recipe.

### Inputs

| Input | Type | Rows | Columns or contents |
|---|---|---|---|
| Training counts (from `results/clean_counts.parquet`, chosen using `results/split.tsv`) | Whole numbers (raw read counts) | One per training sample | One per gene, up to 60,660 |
| Recount3 GENCODE v26 gene annotation | Text | One per gene or gene feature | Gene IDs, names and positions. No expression values |

- **Parquet** is a compact file format for tables.
- The split file says which patients are in training and which are in test.

### Output

| Output | What it is |
|---|---|
| `src/preprocess.py` | A text file of Python code that builds the Pipeline |

When the Pipeline runs later, it works on a table in memory:

- Rows are samples.
- Columns are the genes that survived.
- Values are decimal numbers, scaled. Negative means below the training average.

The PDF says about 15,000 to 20,000 genes usually remain. That is an expectation, not a result. The number can differ a little between folds. This is normal.

## 3. Tools and why

| Tool | What it does | Why this, not the obvious alternative |
|---|---|---|
| CPM | Corrects for sequencing depth | Simple, and each sample needs only itself. The **TPM** and **FPKM** columns in the count files also adjust for gene length, but they were not calculated over our shared gene list |
| log2(CPM + 1) | Squeezes large values | Without it, a few very active genes would dominate |
| Low-gene filter | Removes mostly silent genes | Keeping all genes adds noise, memory use and time |
| Standard scaling | Puts every gene on the same scale | **LASSO** (a model that keeps only the most useful genes) penalises large weights. Without scaling, that penalty treats genes unequally |
| pandas and NumPy | Handle tables and fast arithmetic | A spreadsheet cannot comfortably hold this many columns |
| scikit-learn Pipeline | Runs the steps in a fixed order and refits them in each fold | Doing it by hand once, on the whole table, is easy to get wrong and can leak |

A **random forest** (many decision trees that vote) does not need scaling. Scaling does it no real harm, so both models can share one recipe.

## 4. Why it matters

- **Depth is not biology.** A model should not learn how many reads a sample got.
- **It blocks leakage.** **Leakage** means test information influences training. Scores then look better than they are.
- **It makes step 12 possible.** The other study reports summed **coverage** (how many sequenced bases cover each gene), not read counts. It also uses the older gene list. Shared genes and per-sample CPM make the two closer. They do not make them identical.

It does **not** fix batch effects (differences from lab handling) or cell-mix effects (differences from which cell types are in the tissue). Step 5 looked at these.

**How to check it worked** (from the plan):

1. Change the values of the test samples. No learned number should change.
2. About 15,000 to 20,000 genes should remain.

## 5. Common mistakes

- Choosing genes or calculating means using **all** samples. This leaks.
- Calling `fit` or `fit_transform` on test data. Use only `transform`.
- Fitting once on the whole training set, then running cross-validation. The practice tests have then already been seen.
- Calculating CPM before restricting to shared genes. The totals would not match between studies.
- Removing version suffixes before dropping `_PAR_Y`. You get duplicate IDs.
- Applying the CPM of 1 cut-off to logged or scaled values. It is meant for CPM.
- Matching genes by column position. Always match by ID.

## 6. New terms

| Term | Meaning |
|---|---|
| Sample | One piece of tissue that was measured |
| Gene | A stretch of DNA that carries instructions, usually for making a molecule |
| Expression | How active a gene is |
| Read | One short sequence produced by the sequencing machine |
| Count | Number of reads assigned to a gene |
| Sequencing depth | Total number of reads for a sample |
| Preprocessing | Preparing raw numbers for a model |
| CPM | Counts per million: a gene's share of a sample's total, times one million |
| TPM, FPKM | Other depth corrections that also account for gene length |
| Logarithm, log2 | The power you raise 2 to in order to get a number. log2(8) = 3 |
| Mean | The average |
| Standard deviation | How spread out values are around the mean |
| Scaling | Subtracting the mean and dividing by the standard deviation |
| Ensembl ID | A standard code for a gene, starting `ENSG` |
| Version suffix | The number after the dot in an ID |
| Chromosome | One long package of DNA |
| `_PAR_Y` | Tag for the Y-chromosome copy of a gene shared by X and Y |
| GENCODE | A catalogue of human genes, released in numbered versions |
| Annotation | A file describing genes: IDs, names, positions |
| recount3 | A project that reprocessed many public RNA-seq studies the same way |
| RNA-seq | A method that reads RNA (the working copies of genes) to measure expression |
| Coverage | How many sequenced bases lie over a region |
| Script | A file of code you can run |
| Python | The programming language of this project |
| pandas, NumPy | Python libraries for tables and numbers |
| Library | Ready-made code you can reuse |
| scikit-learn | A Python library for machine learning |
| Model | A rule learned from data that makes predictions |
| Pipeline | Several processing steps chained into one object |
| fit, transform | Learn numbers from data; apply them to data |
| Training data | Samples the model may learn from |
| Test set | Samples locked away for one final score |
| Cross-validation, fold | Rotating practice tests within the training data; one part of that rotation |
| Weight | A number saying how much a gene influences a model |
| LASSO | A model that gives most genes a weight of zero |
| Random forest, decision tree | Many yes/no question chains that vote; one such chain |
| Leakage | Test information influencing training |
| Parquet | A compact table file format |

## 7. Test yourself

1. Sample A has 30 reads for a gene out of 10 million. Sample B has 60 reads out of 20 million. What are the two CPM values, and what does this show?
2. Which parts of this step learn from data, and which samples may they learn from?
3. Why do we keep only genes that are also in the GENCODE v26 list? Does this leak information?

## Answers

1. Both are CPM 3. The raw counts differ only because of sequencing depth.
2. The low-gene filter and the scaling. They learn from the training fold only. Test samples are only transformed.
3. So the model uses only genes that exist in the external study at step 12. It does not leak: only gene names and IDs are used, never expression values.

## Results (run on 25 December 2026)
| Genes | Count |
|---|---|
| In our data | 60,660 |
| Also in the validation study's gene list | 57,562 |
| Kept after the low-activity filter (training data) | 18,257 |

The training table is 844 samples x 18,257 genes with no missing values. The self-test showed that transforming new data changes nothing that was learned. In cross-validation the filter and scaling are learned again in each round, so the gene count can differ slightly between rounds.
