# Step 13: Write up (13-write-up)

## 1. What is happening

### In plain words

You cooked a new dish and it worked. Now you write the recipe so a friend can cook it too. You list the ingredients, the amounts and the order. You also say what went wrong and what the dish is not. Then you put a dated copy in a safe binder. You leave the shopping bags of raw food out of the binder. The friend can buy those again.

In this step:

- the **recipe** is `report.md` and `README.md`,
- the **binder** is a Git repository,
- the **list of things to leave out** is `.gitignore`.

No model is trained. No score is changed.

### In detail

**Reproducibility** means that someone else can follow your notes, use the same data and code, and get the same results. It needs five things.

| Need | In this project |
|---|---|
| The same data | GDC Data Release 46.0, the manifest, and the outside study SRP042620 (GSE58135) |
| The same code | The scripts in `src/` |
| The same tool versions | `requirements.txt` |
| The same random choices | Seed 42 |
| The same decisions | Rules D1 to D7 in `PLAN.md`, and the notes |

A **seed** is a starting number for random choices. The same seed gives the same "random" split again.

Reproducible does not mean correct. A wrong method can give the same wrong answer every time. That is why the report must also state the **limits**, meaning what the results cannot show:

1. **Cell mix.** A tissue sample holds many cell types, such as fat. The model may partly detect this mix and not cancer cells.
2. **Adjacent normals.** "Normal" here is healthy-looking tissue next to a tumour. It is not tissue from a healthy person.
3. **Narrow outside check.** The outside study has only two tumour **subtypes** (kinds of breast cancer): ER-positive and triple-negative.
4. **Not a diagnostic tool.** This is a learning project. It must not be used to decide anything about a patient.

The order of work is:

1. Write `report.md` and `README.md`.
2. Set up `.gitignore`.
3. Show the list of files that would be saved.
4. You read and approve the list.
5. Make one commit on your computer.
6. Stop. Nothing is **pushed** (sent to another computer or website).

## 2. Data and files

This step makes no new data table. It creates documents and a saved history.

### Inputs

A **data type** is the kind of thing a file holds.

| Input | Data type | What it is |
|---|---|---|
| `PLAN.md`, `notes/`, `lessons/` | Text (Markdown) | Decisions, findings and explanations |
| `src/*.py` | Text (Python code) | One script per step, plus shared helpers |
| `requirements.txt` | Text | One tool and its version per line |
| `gdc_manifest...txt` | Text table | One row per file to download |
| `results/*.tsv` | Tables | Small score and sample tables |
| `results/model.joblib` | Binary (not readable as text) | The saved model and its cut-off |
| `figures/05_pca.png` | Image | A map of the training samples from step 5 |

A **TSV** file is a table with tabs between the columns. In every table, a row is a line across and a column is a line down. What a row means differs:

| Table | One row is | Columns hold |
|---|---|---|
| `samples.tsv` | one kept sample | IDs and the label (tumour or normal) |
| `split.tsv` | one patient | patient ID, and train or test |
| `cv_results.tsv` | one model setting tried | model name, setting, scores, cut-off |
| `test_scores.tsv`, `external_scores.tsv` | one model | model name, cut-off, scores and ranges |

A **label** is the true answer for a sample. A **cut-off** is the score at which a sample is called normal.

### Outputs

| Output | What it is |
|---|---|
| `report.md` | What was asked, done and found, and the limits |
| `README.md` | The front page: what the project is and how to rerun it |
| `.gitignore` | Patterns for files Git should not pick up |
| `.git/` | A hidden folder where Git keeps the history |

### What stays out, and why

| Left out | Why |
|---|---|
| `data/` | Downloaded originals, about 5.2 GB for the main count files. They can be downloaded again |
| `*.parquet`, `results/genes.tsv` | Large, or rebuilt by the scripts (**Parquet** is a compact table format) |
| `.venv/` | The private Python environment. It is rebuilt from `requirements.txt` |
| `gdc-client/`, `*.zip`, `*.gz` | The download program and compressed files |
| `*.log`, `__pycache__/` | Run diaries and Python's temporary files |
| `*.pdf` | This includes the reference PDF |
| `test_data/` | Tiny made-up files. The current `.gitignore` leaves them out |

These files are small and made up, and the self-tests create them when they run, so leaving them out of Git does not stop any check in a new copy of the project.

## 3. Tools and why

| Tool | What it does | Why not the obvious alternative |
|---|---|---|
| **Markdown** | Plain text with simple marks for headings and tables | A word processor file is hard to compare line by line |
| **README** | The first file a visitor reads | Without it, a visitor must guess where to start |
| **Git** | Records snapshots of your files and their history | Copies named `final_v2_REAL` do not say what changed or when |
| **`.gitignore`** | Tells Git which files to skip | Picking files by hand each time invites mistakes |
| **`requirements.txt`** | Lists exact versions | "I used pandas" is not enough, because versions behave differently |

### README and report

The **README** answers "what is this and how do I run it?" It should give the purpose, the warning, the setup, the download instructions and the script order.

The **report** answers "what did you find and how far can I trust it?" It holds the data release, counts, exclusions, seed, versions, settings, all results including baselines, and limits. A **baseline** is a very simple method used for comparison.

### Commit

A **commit** is one saved snapshot, with a message, an author, a time and an ID. You can return to it later. It is like a dated photo of the project.

Three commands matter:

| Command | Meaning |
|---|---|
| `git add --dry-run .` | Show which files would be chosen, without choosing them |
| `git add .` | **Stage** the files, which means put them in the box for the next snapshot |
| `git commit -m "message"` | Take the snapshot |

A commit stays on your computer. Only a **push** sends it elsewhere. This step does not push.

### `.gitignore`

Each line is a pattern. `data/` means that whole folder. `*.gz` means any file ending in `.gz`. The `*` stands for any text. A line starting with `#` is a comment for people.

`.gitignore` only affects files Git is not yet **tracking** (already recording). It does not remove a file that was committed before. So it must be right before the first commit.

## 4. Why it matters

- A result that nobody can repeat cannot be trusted.
- Your future self is also "someone else". In six months you will not remember the details.
- The limits stop a high score from being read as more than it is.
- A commit fixes which code and which report belong together.
- Leaving out large files keeps the repository small. Git keeps history, so a large file committed once stays in that history even if you delete it later.

The check for this step is: **could someone else rerun the project from the notes?**

## 5. Common mistakes

- **Committing data by accident.** Read the file list before you commit.
- **Thinking `.gitignore` removes old files.** It does not.
- **Writing a README that only works on your computer.** Do not rely on a folder that exists only in your home directory.
- **Saying how to run the code but not where to get the data.** The data is not in the repository, so this is essential. Include the outside study too.
- **Reporting only the best number.** Show baselines, ranges and weak points.
- **Hiding the limits at the end in small print.** State them near the results.
- **Retraining or adjusting while writing.** The test and outside data have been planned for one scoring each.
- **Thinking a commit is a backup.** It is on the same disk. If the disk fails, both are lost.
- **Opening a `.joblib` file from a stranger.** Loading it can run hidden code. Load only files you trust.
- **Committing private things.** Never commit passwords or keys. History is hard to clean.

## 6. New terms

| Term | Meaning |
|---|---|
| Adjacent normal | Healthy-looking tissue next to a tumour |
| Baseline | A very simple method used for comparison |
| Binary file | A file not meant to be read as text |
| Cell mix | The share of each cell type in a tissue sample |
| Code, script | Written instructions for a computer. A script is one file of them |
| Command | A typed instruction |
| Commit | A saved snapshot in Git |
| Compressed | Packed to take less space |
| Cut-off (threshold) | The score at which the answer changes |
| Data release | A numbered version of a data archive |
| Diagnostic tool | Something used to decide whether a patient has a disease |
| Environment | A private set of Python tools for one project |
| Folder, directory | A container for files |
| GDC | Genomic Data Commons, the archive that serves TCGA |
| Git | A program that records the history of files |
| `.gitignore` | The list of patterns Git should skip |
| Label | The true answer for a sample |
| Limit | Something the results cannot show |
| Log | A diary a program writes while running |
| Manifest | A list of files to download |
| Markdown | A simple text format for documents |
| Model | Rules a computer learned from examples |
| Parquet | A compact file format for tables |
| Push | Send commits to another copy, often a website |
| Python | The programming language used here |
| README | The front-page document of a project |
| Repository | A project folder together with its Git history |
| Reproducibility | Getting the same results again from the same data and code |
| Retrain | Make the model learn again |
| Sample | One piece of tissue that was measured |
| Seed | A starting number that makes random choices repeatable |
| Self-check (self-test) | A small test that a script works |
| Stage | Choose files for the next commit |
| Subtype | A kind within a disease |
| TCGA | The Cancer Genome Atlas, the main dataset here |
| Tracked | Already being recorded by Git |
| TSV | A table with tab-separated columns |
| Version | A numbered release of a tool |

## 7. Test yourself

1. What is the difference between a README and a report?
2. You commit a 4 MB data file, then add it to `.gitignore`. Is it gone from the repository?
3. Another person gets exactly your scores from your code and data. Does this prove the model can diagnose cancer?

## Answers

1. The README says what the project is and how to run it. The report says what was done, what was found and what the limits are.
2. No. `.gitignore` does not affect a file Git already tracks. The file also stays in the earlier history.
3. No. It shows the work is reproducible. It does not remove the limits: cell mix, adjacent normals, only two subtypes in the outside data, and no testing as a diagnostic tool.
