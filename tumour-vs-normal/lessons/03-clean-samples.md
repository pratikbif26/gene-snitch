# Step 3: Select and clean samples

## 1. What is happening

### In plain words

We keep only trustworthy, correctly labelled samples.

Think of sorting photos before making an album. You remove the ones that do not belong. You remove the damaged ones. If you have three shots of the same person, you keep one, using a rule you set beforehand. You write down every photo you removed, and why.

Here, a photo is a **sample** (a piece of tissue that was measured). The album is the set of samples the model will use.

### In detail

The script is `src/03_clean_samples.py`. A **script** is a file of code that you run. It was still being written when this lesson was made. So this lesson follows the plan.

The step does this:

1. **Gives each file a label.** A **label** is the known answer. `Tissue Type` says Tumor or Normal. `Tumor Descriptor` says Primary, Metastatic or Not Applicable.
2. **Drops metastatic samples.** **Metastatic** means the cancer has spread elsewhere. We study tumours in the breast (**primary** tumours).
3. **Drops FFPE samples.** **FFPE** means tissue preserved in wax. This damages **RNA** (the working copies of genes, which we measure). It is read from the field `Preservation Method`.
4. **Keeps one tumour per patient.** Where a patient has several eligible tumour files, the first by sample ID wins, then by aliquot ID. An **aliquot** is one small portion of a sample, sent for measurement.
5. **Checks the barcode against the label.** A **barcode** is TCGA's structured ID, such as `TCGA-XX-XXXX-01A`. The first three parts name the patient. Then `01` is primary tumour, `11` is normal and `06` is metastatic.
6. **Records total reads per sample.** A **read** is a short piece of sequence.
7. **Records "Unknown" preservation.** Many samples say "Unknown". We keep them and note it.
8. **Removes no outliers.** An **outlier** is a sample very unlike the others. The plan says flag only. Nothing is removed without your approval (decision D7).

The rule in item 4 was fixed before anyone looked at **expression** (how active each gene is). So we cannot pick the samples that give nicer results.

## 2. Data and files

### Inputs

**1. `results/counts.parquet`** (from Step 2). **Parquet** is a compact table file.

- A row is one file, named by `file_id`.
- A column is one gene.
- A cell is a **count**: the number of reads assigned to that gene. It is a whole number.

**2. The sample sheet** (`data/tables/gdc_sample_sheet*.tsv`). A **TSV** file is a text table with columns split by tabs. A row is one file.

| Column | Data type | Meaning |
|---|---|---|
| `File ID` | text | Unique code for the file. Links to the count table. |
| `Case ID` | text | The patient. |
| `Sample ID` | text | The barcode of the sample. |
| `Tissue Type` | text | Tumor or Normal. |
| `Tumor Descriptor` | text | Primary, Metastatic or Not Applicable. |

There is no "Sample Type" column, although the PDF and many guides use that idea.

**3. Biospecimen table.** Details about the tissue samples, such as preservation. A row describes one item, such as a sample or aliquot.

**4. `data/tables/file_aliquots.tsv`.** The sample sheet has no aliquot ID. So this table is fetched from the public GDC **API**. It links each file to its aliquot. All values are text.

### Outputs (planned)

| File | A row is | Columns |
|---|---|---|
| `results/clean_counts.parquet` | one kept sample | one per gene, whole-number raw counts |
| `results/samples.tsv` | one kept sample | details such as its IDs, patient and label (text) and total reads (number) |
| `results/exclusions.tsv` | one removed file | which file (text) and why (text) |

The exact column names are set by the script.

### The expected counts

These come from the PDF. They are what we expect, not results.

| Group | Files | What happens |
|---|---|---|
| Primary tumour | 1,111 | 13 are FFPE and dropped. Then one per patient: 1,093 kept. |
| Normal | 113 | All kept. |
| Metastatic | 7 | Dropped. |
| **Total** | **1,231** | **1,206 kept: 1,093 tumours and 113 normals.** |

So 25 files should be excluded. That is 7 metastatic, 13 FFPE and 5 extra tumour files.

## 3. Tools and why

| Tool | What it does | Why this, not the obvious alternative |
|---|---|---|
| **pandas** (a Python add-on for tables) | Joins, filters and saves the tables. | Editing by hand in a spreadsheet leaves no record and cannot be repeated exactly. |
| **GDC API** | Says which aliquot each file came from. | Guessing from the biospecimen table is risky, because one sample can have several aliquots. |
| **Barcode check** | A second opinion on each label. | Trusting one column means a labelling error goes unnoticed. |
| **Exclusions table** | Records each removal and its reason. | Deleting rows silently hides what happened. |

**GDC** (Genomic Data Commons) is the US archive that holds this data. The originals in `data/` are never changed. Cleaned copies go to `results/`.

The plan's estimate is 1 to 2 hours of your time and under 5 minutes of computer time.

## 4. Why it matters

- **Wrong labels teach wrong things.** A **model** is a pattern learned from examples.
- **Damaged samples can mislead.** A model might learn "damaged RNA" instead of "cancer".
- **Duplicates can leak.** **Leakage** is test information influencing training. If one patient's files were on both sides of the split, the score would look too good.
- **Counts give a check.** The step passes with 1,093 tumours and 113 normals, or with the difference explained. If the count differs from the PDF, we stop and report.

"Normal" here means healthy-looking tissue **next to** a tumour. It is not tissue from a healthy person. We call it **adjacent normal**.

## 5. Common mistakes

- **Dropping "Unknown" preservation.** Unknown is not the same as FFPE. Keep these.
- **Keeping one sample per patient overall.** The rule is one per type per patient. A patient can keep one tumour and one normal.
- **Choosing duplicates after looking at the data.** Picking the "best looking" one biases the results.
- **Mixing up IDs.** A file ID, patient ID, sample ID and aliquot ID are four different things.
- **Filtering the table but not the labels.** The rows of both outputs must refer to the same samples.
- **Removing outliers because they look odd.** An unusual tumour may be real biology.
- **Scaling or filtering genes now.** That is Step 6, and it must learn from training data only.
- **Changing a rule to force 1,206.** Find out why the number differs.

## 6. New terms

- **Data / file:** recorded information / a named item that stores it.
- **Code / script / run:** instructions for a computer / a file of them / to carry them out.
- **Python / pandas:** the programming language used here / its table add-on.
- **Table, row, column:** a grid, one line across, one line down.
- **Data type:** the kind of value, such as text or number.
- **TSV / Parquet:** a tab-separated text table / a compact table file.
- **Gene:** a section of DNA that carries instructions.
- **DNA / RNA:** the stored genetic instructions / their working copies.
- **Expression:** how active a gene is.
- **Read / count:** a short piece of sequence / reads assigned to a gene.
- **Total reads:** here, the sum of a sample's gene counts.
- **Sample / aliquot:** tissue taken for measurement / a small portion of it.
- **Barcode / ID:** TCGA's structured code / any identifying code.
- **TCGA:** The Cancer Genome Atlas, the public cancer project that made this data.
- **Tumour / primary / metastatic:** cancer tissue / at its original site / spread elsewhere.
- **Adjacent normal:** healthy-looking tissue next to a tumour.
- **FFPE:** tissue preserved in wax.
- **Biospecimen:** the biological material, and the table describing it.
- **API:** a way for a program to ask a website for data.
- **Public:** open to anyone, without a special application.
- **Label / model:** the known answer / a pattern learned from examples.
- **Outlier:** a sample very unlike the others.
- **Flag:** to mark something without removing it.
- **Duplicate:** more than one file for the same thing, here the same patient and type.
- **Bias:** a slant that makes results misleading.
- **Training / test set:** samples used to learn / samples held back to check.
- **Split:** dividing patients into those two sets.
- **Leakage:** test information influencing training.

## 7. Test yourself

1. A patient has two primary tumour files and one normal file. How many of the three are kept, if all are otherwise eligible?
2. A sample's preservation says "Unknown". Do we drop it?
3. Why was the rule for choosing between duplicate files fixed before looking at expression values?

&nbsp;

&nbsp;

&nbsp;

## Answers

1. Two: one tumour (first by sample ID, then aliquot ID) and the normal.
2. No. We keep it and record that it is unknown.
3. So the choice cannot be steered, even by accident, towards samples that give better results.

## Results (run on 25 December 2026)
| Excluded because | Files |
|---|---|
| FFPE | 13 |
| Metastatic | 7 |
| Extra tumour file for the same patient | 5 |

**Kept:** 1,093 tumours and 113 normals from 1,093 patients, as in the PDF. Every normal has a tumour from the same patient. All barcodes agree with their labels.

**Preservation:** tumours 679 OCT, 414 Unknown; normals 67 OCT, 46 Unknown. "Unknown" samples are kept.

**Total reads:** similar in both groups (middle value 55.9 million normal, 58.0 million tumour). The lowest is 19.3 million. No sample was removed as an outlier.

Outputs: `results/clean_counts.parquet`, `results/samples.tsv`, `results/exclusions.tsv`.
The aliquot IDs came from the GDC public database and are saved in `data/tables/file_aliquots.tsv`.
