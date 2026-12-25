# Step 1: Download data

This step is not finished yet. The count files are still downloading. The sample sheet, clinical and biospecimen files are not downloaded yet.

## 1. What is happening

### In plain words

We are fetching the ingredients before we cook.

Think of a large grocery delivery. You send a shopping list. The boxes arrive one by one. At the end, you tick every item off the list and check that nothing is broken.

Here, the shopping list is the **manifest**. The boxes are the data files. The ticking off is a **script** (a file of code that you run).

### In detail

The data comes from the **GDC** (Genomic Data Commons). This is the US National Cancer Institute's public archive. It holds **TCGA-BRCA**, a public breast cancer dataset from The Cancer Genome Atlas.

We are downloading results from **bulk RNA-seq**. This method measures the average gene activity of all the cells in one piece of tissue. The machine produces many short **reads** (small pieces of sequence). A **gene count** is the number of reads assigned to one gene. The counting was already done for us.

There are three parts.

1. **Count files.** A tool called `gdc-client` fetches them. The command was:

   `./gdc-client download -m gdc_manifest*.txt -d data`

   | Part | Meaning |
   |---|---|
   | `./gdc-client` | Run the program found in the current folder. |
   | `download` | Fetch files. |
   | `-m gdc_manifest*.txt` | Use this list. `*` stands for "any text". |
   | `-d data` | Save into the `data` folder. |

2. **Three tables.** You get the sample sheet, clinical and biospecimen files from portal.gdc.cancer.gov. Use the same **filters** (search settings) as for the manifest:
   - project TCGA-BRCA
   - experimental strategy RNA-Seq
   - data type Gene Expression Quantification
   - workflow STAR - Counts
   - access open

3. **A check.** `src/01_check_download.py` tests every file in the manifest. You run it like this, from the project folder:

   `python src/01_check_download.py <your manifest file> data`

   Use the project's own Python from `.venv/`.

The plan's estimate was 30 minutes of your time and hours of computer time at the speed seen. At 17:50 on 24 December, about 230 MB of 5.22 GB had arrived. Keep the computer awake. If the download stops, run the same command again and it continues.

**It is done when:**
- every manifest file is present and intact
- `gdc_download.log` shows no errors
- the three tables are in the project
- the GDC data release number is written down

## 2. Data and files

Nothing is analysed in this step. We only fetch and check.

### Input: the manifest

A **tab-separated** text table (columns split by the Tab key). Each row is one file to fetch.

| Column | Data type | Meaning |
|---|---|---|
| `id` | text | The file's unique ID. It is also the folder name in `data/`. |
| `filename` | text | The file's name. |
| `md5` | text | The file's expected fingerprint. |
| `size` | whole number | The expected size in bytes. |
| `state` | text | The file's status at the GDC. |

### Output 1: 1,231 count files

One file per sample submission, each in its own folder: `data/<file ID>/<file name>.tsv`. Together they are about 5.2 GB. The file names end in `rna_seq.augmented_star_gene_counts.tsv`.

Each file covers 60,660 genes. A row is one gene. There are also four summary rows whose names start with `N_`. These are not genes. Step 2 drops them.

| Column | Data type | Meaning |
|---|---|---|
| `gene_id` | text | The gene's Ensembl ID (a standard code). |
| `gene_name` | text | The gene's short name. |
| `gene_type` | text | The kind of gene, for example protein-coding. |
| `unstranded` | whole number | The raw count. **This is the column we will use.** |
| `tpm`, `fpkm` | decimal | Counts already adjusted for comparison. We do not use them. |

The files have a few other columns too.

### Output 2: the sample sheet

A tab-separated table (`gdc_sample_sheet*.tsv`). A row describes one file. It links the file to a patient (**Case ID**), a **sample ID** and a **sample type** (such as tumour or normal). The sample type gives us the **label**, which is the answer the model learns to predict.

### Output 3: biospecimen

Tables about the tissue samples. They include how tissue was preserved, and **aliquot IDs** (an aliquot is a small portion taken from a sample for testing). Used in Steps 3 and 5.

### Output 4: clinical

Tables about patients, such as age, stage and subtype-related fields. A row is usually one patient, though some tables have several rows per patient. Used in Steps 5 and 11.

The clinical and biospecimen downloads arrive compressed (packed to take less space).

### Also made

`gdc_download.log` is a text record of what happened during the download. It has no table.

## 3. Tools and why

| Tool | What it does | Why this, not the obvious alternative |
|---|---|---|
| **gdc-client** (GDC Data Transfer Tool) | Downloads every file in the manifest. It can resume, and it checks file integrity. | Downloading through a web browser is fragile for 1,231 files and 5.2 GB. |
| **GDC portal** | The website where you choose filters and get the manifest and tables. | It is the official source, so the data can be traced. |
| **The check script** | Looks for each file and compares its MD5 fingerprint. | Counting folders by eye would miss a half-finished or damaged file. |

**MD5** is a short fingerprint calculated from a file's contents. If the contents change, the fingerprint changes. The script compares your file's fingerprint with the one in the manifest.

The script prints four numbers: how many files are in the manifest, how many are intact, missing and damaged. A matching fingerprint also means the size is right, so the script does not check size separately.

The script checks **only** the count files listed in the manifest. It does not check the three tables. You must check those yourself.

## 4. Why it matters

- **Everything depends on it.** A missing or damaged file means a missing or wrong sample.
- **Traceable.** The manifest and data release number say exactly which data you used. The project reference was checked against Data Release 46.0. Note the release you actually download from.
- **Originals stay unchanged.** New results go in `results/`. You can always start again from `data/`.
- **Privacy.** These count files are open access, so no special application is needed.

## 5. Common mistakes

- **Running the check too early.** While the download is running, files will show as missing. That is expected.
- **Starting a second download at the same time.** Let one finish first.
- **Letting the computer sleep.** The download stops. Rerun the same command.
- **Two manifest files in the folder.** `gdc_manifest*.txt` would then match both. Keep one.
- **Different filters for the tables.** The sample sheet would then not match your files.
- **Forgetting the tables.** The count files alone do not tell you which sample is tumour or normal. Step 2 needs the sample sheet.
- **Editing files in `data/`.** Opening and saving in a spreadsheet program can change a file. Its fingerprint then fails.
- **Expecting 1,206 files.** You should get 1,231. Step 3 removes some later.

## 6. New terms

- **Data:** recorded information.
- **File:** a named item stored on a computer.
- **Folder:** a container for files.
- **Download:** to copy files from another computer over the internet.
- **Command:** an instruction you type to the computer.
- **Code:** written instructions for a computer.
- **Script:** a file of code that you run.
- **Run:** to make the computer carry out instructions.
- **Python:** the programming language used in this project.
- **`.venv/`:** the project's private copy of Python and its add-ons (see Step 0).
- **Portal:** a website for searching and getting data.
- **Filter:** a setting that narrows a search.
- **Manifest:** a list of files to download.
- **File ID:** a unique code for one file.
- **Table:** data laid out in rows and columns.
- **Data type:** the kind of value, such as text, whole number or decimal.
- **Tab-separated (TSV):** a text table with columns split by tabs.
- **Byte, MB, GB:** units of file size. A MB is about a million bytes. A GB is about a billion.
- **Compressed:** packed to take less space.
- **Log:** a text record of what a program did.
- **Integrity:** the file is complete and unchanged.
- **MD5 (checksum):** a fingerprint of a file's contents.
- **Resume:** to continue from where it stopped.
- **Open access:** anyone may download it without applying.
- **Data release:** a numbered version of the GDC's data.
- **Gene:** a section of DNA that carries instructions.
- **Gene activity:** how strongly a gene is being used.
- **Sequencing:** reading the order of the letters in genetic material.
- **Bulk RNA-seq:** measuring average gene activity across all cells in a tissue piece.
- **STAR - Counts:** the GDC's processing route that uses the STAR program to place reads and count them per gene.
- **Gene Expression Quantification:** the GDC's name for data that measures gene activity.
- **Read:** one short piece of sequence from the machine.
- **Gene count:** the number of reads assigned to a gene.
- **Sample:** tissue taken for measurement.
- **Tumour:** cancer tissue.
- **Normal:** here, healthy-looking tissue next to a tumour. It is not from a healthy person.
- **Label:** the known answer for a sample.
- **Model:** a pattern learned from examples, used to make predictions.

## 7. Test yourself

1. The check script says some files are "missing" while the download is still running. Is something wrong?
2. What does an MD5 fingerprint tell you that simply seeing the file in its folder does not?
3. The script reports all 1,231 files intact. Is Step 1 complete?

&nbsp;

&nbsp;

## Answers

1. Not necessarily. Those files may not have arrived yet. Wait for the download to finish, then run the check again.
2. That the contents are exactly what the GDC listed. A file can be present but incomplete or changed.
3. Not yet. You also need the sample sheet, clinical and biospecimen files, a log without errors, and the data release number.

## Results (count files finished on 25 December 2026)
| Check | Result |
|---|---|
| Files in the manifest | 1,231 |
| Present with a matching MD5 fingerprint | 1,231 |
| Missing or damaged | 0 |
| Size of `data/` | about 5 GB |
| GDC data release | 46.0 (10 August 2026), same as the PDF |

**What happened:** the first run failed partway and left 199 files missing, mostly because connections were dropped. Retrying only the missing files (the list was `retry_manifest.txt`) brought the count to 3, then 2, then 0.

**What it means:** a download command finishing, or failing, does not tell you what you have. The separate check against the manifest does.

**Still to do:** the sample sheet, clinical and biospecimen files.

### The three tables (checked 25 December 2026)
They are in `data/tables/`.

| Check | Expected | Found |
|---|---|---|
| Sample sheet rows, file IDs matching the manifest | 1,231 | 1,231 |
| Primary tumour / normal / metastatic files | 1,111 / 113 / 7 | 1,111 / 113 / 7 |
| FFPE primary tumour files | 13 | 13 |
| Barcode code agrees with the label | all | all |
| Patients, all present in clinical and biospecimen | | 1,095 |

The clinical and biospecimen files are JSON (nested lists of named values), not TSV tables. The sample sheet has no "Sample Type" column; the label comes from `Tissue Type` and `Tumor Descriptor`.
Step 1 is complete.
