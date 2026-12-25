# Step 2: Build the gene table

## 1. What is happening

### In plain words

We stack 1,231 lists into one big spreadsheet.

Think of a teacher with 1,231 answer sheets. Each sheet has the same questions in the same order. The teacher copies each sheet into one row of a grade book. There is one column per question. If a row gets the wrong name, a student gets someone else's grade. No error message appears.

Here, a sheet is a **count file**. A question is a **gene** (a section of DNA that carries instructions). The answer is a **count** (how many sequencing **reads**, or short pieces of sequence, were assigned to that gene). The grade book is the **gene table**.

### In detail

The script is `src/02_gene_table.py`. A **script** is a file of code that you run. It does this:

1. Reads the **sample sheet**. This table lists every count file and whom it came from.
2. For each row of the sheet, opens `data/<File ID>/<File Name>`. The **File ID** is a unique code for one file.
3. Reads four **columns**: `gene_id`, `gene_name`, `gene_type` and `unstranded`.
4. Drops the four summary rows whose `gene_id` starts with `N_`. They are not genes.
5. Checks that the gene list is the same, in the same order, as in the first file. If not, it stops.
6. Places the counts in that sample's row of one big grid.
7. Saves the grid and a separate list of genes.
8. Reads the saved grid back and checks it.

Step 5 above is important. The script copies counts by position. If one file listed genes in another order, counts would land under the wrong genes.

This step does **not** remove samples or add labels. A **label** is the known answer, tumour or normal. Removing samples happens in Step 3. So this table still includes metastatic (spread elsewhere) and FFPE (wax-preserved) samples.

### The self-test

Before the real data, you can run the script on tiny made-up files. From the project folder:

```
.venv/bin/python src/02_gene_table.py --self-test
```

It makes two fake samples in `test_data/gene_table/`. It lists them in reverse order on purpose. Then it checks that each sample still gets its own numbers.

The real run is the same command without `--self-test`.

## 2. Data and files

### Input 1: the count files

There are 1,231, one per folder. They are **TSV** files (text tables with columns split by the Tab key). A row is one gene.

| Column used | Data type | Meaning |
|---|---|---|
| `gene_id` | text | The gene's Ensembl ID (a standard code). |
| `gene_name` | text | The gene's short name. |
| `gene_type` | text | The kind of gene, for example protein-coding. |
| `unstranded` | whole number | The raw count. |

**Raw** means not yet adjusted. The files also hold `tpm` and `fpkm`, which are adjusted versions. We do not use them.

### Input 2: the sample sheet

`data/tables/gdc_sample_sheet*.tsv`. A row is one file.

| Column | Data type | Meaning |
|---|---|---|
| `File ID` | text | Which folder to open. The script uses this. |
| `File Name` | text | Which file to open. The script uses this. |
| `Case ID` | text | Which patient. Used later. |
| `Tissue Type` | text | Part of the label. Used later. |
| `Tumor Descriptor` | text | Part of the label. Used later. |

The sheet has other columns too. It has **no** "Sample Type" column, although you may see that name in guides. For this project, the label comes from `Tissue Type` and `Tumor Descriptor`.

### Output 1: `results/counts.parquet`

This is the **count matrix** (a grid of numbers).

- **A row** is one file, named by its `file_id`. It is one sample submission, not one patient. A patient can have several rows.
- **A column** is one gene, named by its `gene_id`.
- **A cell** is the raw count of that gene in that file. It is a whole number (type `int32`).
- **Expected size:** 1,231 rows by 60,660 genes.

**Parquet** is a compact file format for tables. You cannot read it in a text editor. Python reads it.

A tiny made-up example:

| file_id | G1 | G2 |
|---|---|---|
| s1 | 5 | 0 |
| s2 | 7 | 9 |

### Output 2: `results/genes.tsv`

- **A row** is one gene. 60,660 rows are expected.
- **Columns** are `gene_id`, `gene_name` and `gene_type`, all text.

The gene rows are in the same order as the matrix columns. Names and types are kept here so the matrix holds only numbers.

### What is printed

- The table size.
- A message that 20 random values match the original files.
- The smallest, middle (**median**) and largest total of assigned reads per sample.
- How many genes have zero reads in every sample.

## 3. Tools and why

| Tool | What it does | Why this, not the obvious alternative |
|---|---|---|
| **pandas** | Reads and writes tables. | A spreadsheet program such as Excel cannot hold 60,660 columns. It can also turn some gene names into dates. |
| **NumPy** | Holds the grid of numbers. | The script makes the whole grid once, then fills it row by row. Gluing 1,231 tables together one at a time is slow and wastes memory. |
| **`int32`** | Stores each count in 4 bytes. | The default 8-byte whole number would use twice the memory. |
| **Parquet** (through `pyarrow`) | Saves the matrix. | A text table would be much bigger and slower to read, and would not remember data types. |
| **`assert`** | Stops the script if something is not true. | A warning is easy to miss. A stop is not. |

Memory matters here. 1,231 rows times 60,660 genes is about 75 million numbers. At 4 bytes each, that is about 300 MB.

The plan's estimate is 1 to 2 hours of your time and 2 to 10 minutes of computer time.

## 4. Why it matters

- **A model needs one table.** A **model** is a pattern learned from examples. It cannot learn from 1,231 separate files.
- **A mix-up is silent.** If rows and File IDs get out of step, samples get wrong labels later. The code would still run.
- **Every later step reads from this table.** An error here spreads to all of them.

The step passes if:

1. The table has 1,231 rows and 60,660 gene columns.
2. 20 randomly chosen values match the original files. The check reads each original as plain text, a second way of reading it. A **random seed** (42) makes it pick the same 20 each time.

The spot check is a sample, not proof that every value is right. The gene-order check does cover every file.

## 5. Common mistakes

- **Running from the wrong folder.** The script looks for `data/` and `results/` from where you are. Run it from the project folder.
- **Keeping the `N_` rows.** They would act like four fake genes.
- **Using `tpm` or `fpkm`.** We want raw `unstranded` counts. Step 6 does its own adjustment.
- **Assuming the file order matches the sheet order.** Always match by File ID.
- **Treating a row as a patient.** A row is a file. Step 3 picks one tumour per patient.
- **Adjusting or filtering genes now.** That would use information from future test patients. This is **leakage** (test information influencing training). Stacking raw counts learns nothing, so it is safe.
- **Keeping two sample sheets in `data/tables/`.** The script uses only the first one it finds.
- **Changing the expected size to make an error go away.** A wrong size means something is wrong. Stop and find out why.

## 6. New terms

- **Data:** recorded information.
- **File / folder:** a named item on a computer / a container for files.
- **Code:** written instructions for a computer.
- **Script:** a file of code that you run.
- **Run:** to make the computer carry out instructions.
- **Command:** an instruction you type.
- **Python:** the programming language used here.
- **`.venv/`:** the project's private copy of Python and its add-ons.
- **pandas, NumPy, pyarrow:** Python add-ons for tables, numbers and Parquet files.
- **DNA:** the molecule that stores genetic instructions.
- **Gene:** a section of DNA that carries instructions.
- **Sequencing:** reading the order of the letters in genetic material.
- **RNA-seq:** sequencing RNA, the working copies of genes, to measure gene activity.
- **Read:** one short piece of sequence from the machine.
- **Count:** the number of reads assigned to a gene.
- **Unstranded:** counted without regard to which of the two DNA strands the read came from.
- **Ensembl ID:** a standard code for a gene. The digits after the dot are its version.
- **Sample:** tissue taken for measurement.
- **Tumour / normal:** cancer tissue / healthy-looking tissue next to a tumour.
- **Metastatic:** cancer that has spread elsewhere.
- **FFPE:** tissue preserved in wax, which damages RNA.
- **Sample sheet:** the table linking each file to a patient and tissue type.
- **File ID / Case ID:** a unique code for a file / for a patient.
- **Table, row, column, cell:** a grid, one line across, one line down, one box.
- **Matrix:** a grid of numbers.
- **Data type:** the kind of value, such as text or whole number.
- **`int32`:** a whole number stored in 4 bytes.
- **Byte, MB:** units of size. A MB is about a million bytes.
- **Memory:** the computer's short-term working space.
- **TSV:** a tab-separated text table.
- **Parquet:** a compact table file format.
- **Raw:** not yet adjusted.
- **Median:** the middle value when values are sorted.
- **Random seed:** a number that makes random choices repeatable.
- **`assert`:** a check that stops the program if it fails.
- **Self-test:** a small run on made-up data where the right answer is known.
- **Label:** the known answer for a sample.
- **Model:** a pattern learned from examples, used to make predictions.
- **Leakage:** test information influencing training.

## 7. Test yourself

1. Why does the script check that every file has the same genes in the same order?
2. The table has 1,231 rows, but Step 3 expects to keep 1,206 samples. Is this a problem?
3. Why is the self-test sheet listed in the order `s2`, `s1`?

&nbsp;

&nbsp;

&nbsp;

## Answers

1. Counts are placed into columns by position. A different order would put counts under the wrong genes, with no visible error.
2. No. This step keeps every file. Step 3 removes some, such as metastatic and FFPE samples, and keeps one tumour per patient.
3. To prove that each row gets its numbers from the matching File ID, not from the order of the folders.

## Results (run on 25 December 2026, about 35 seconds)
| Check | Result |
|---|---|
| Table size | 1,231 rows x 60,660 genes, as in the PDF |
| 20 random values against the original files | all match |
| Reads assigned to genes per sample | lowest 19.2 million, middle 57.6 million, highest 114 million |
| Genes with zero reads in every sample | 2,612 |

Files made: `results/counts.parquet` (140 MB) and `results/genes.tsv` (gene names and types).

**What it means:** samples differ up to about 6-fold in total reads. That is why step 6 converts counts to counts per million. The all-zero genes carry no information and will be filtered in step 6, using training data only.
