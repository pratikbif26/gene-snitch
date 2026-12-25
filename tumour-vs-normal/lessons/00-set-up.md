# Step 0: Set up

This step has not been run yet. Everything below says what is expected.

## 1. What is happening

### In plain words

We are getting the workbench ready before starting the job.

Think of cooking. First you clear a counter. You put ingredients in one place and finished dishes in another. You keep your own set of measuring cups, so nobody swaps them halfway through a recipe. Then you write down which cups you used, so you can cook the same dish again.

Here, the counter is the project folder. The measuring cups are software tools. The note is a list of their versions.

### In detail

Five things should happen.

1. **Make folders.** Each kind of file gets its own place.
2. **Make a virtual environment** in `.venv/`. This is a private copy of Python and its add-ons, used only by this project.
3. **Install packages** into that environment.
4. **Record the versions** in `requirements.txt`.
5. **Start a Git repository**, so changes to the code are tracked.

Why a private environment? Your computer already has Python 3.13 through miniconda. Other projects may use it too. If they share packages, updating one project can break another. A private environment prevents that.

**It is done when** every library imports without error and the versions are recorded.

The expected time is 1 to 2 hours of your reading and checking, and 10 to 30 minutes of computer time.

Your data download is a separate step (Step 1). It was still running when the plan was written.

## 2. Data and files

This step has **no data table**. No gene counts are read. It only creates folders and settings files.

**Input:** nothing from the project. The packages are downloaded from the internet.

**Outputs:**

| Item | Type | What it is for |
|---|---|---|
| `data/` | folder | Original downloaded files. Never changed. |
| `test_data/` | folder | Tiny made-up files for testing code. |
| `src/` | folder | The code, one script per step. |
| `results/` | folder | Tables and models that the code produces. |
| `figures/` | folder | Plots. |
| `notes/` | folder | Written findings and decisions. |
| `lessons/` | folder | These lessons. |
| `.venv/` | folder | The private Python environment. You do not edit it. |
| `requirements.txt` | text file | One package per line, with its version. It has no columns. |
| `.gitignore` | text file | A list of things Git must not track, such as data and large files. |
| Git repository | hidden folder `.git/` | The history of your code. |

Some of these folders may already exist. For example, the download writes into `data/`.

## 3. Tools and why

| Tool | What it does | Why this, not the obvious alternative |
|---|---|---|
| **uv** | Creates the environment and installs packages. | It does the job of `venv` plus `pip`, and is much faster. conda is also on your computer, but this project needs only Python packages. |
| **Python** | The programming language for the project. | R is common in bioinformatics. But R was not found on your computer, and scikit-learn is a Python library. |
| **pandas** | Works with tables that have named rows and columns. | A spreadsheet program struggles with 60,660 genes, and clicks are hard to repeat. Code can be rerun. |
| **NumPy** | Does fast maths on large grids of numbers. | Plain Python lists are much slower. |
| **scikit-learn** | Provides machine learning methods. | Deep learning tools are bigger and need more care. With about 1,200 samples, simpler models are a sensible choice. |
| **pyarrow** | Lets pandas save and read Parquet files. | A CSV text file would be larger and slower, and does not remember data types. |
| **Matplotlib** | Draws plots. | It is the standard Python plotting library. |
| **Seaborn** | Draws statistical plots with less code, on top of Matplotlib. | Matplotlib alone needs more lines for the same plot. |
| **Git** | Saves snapshots of your files over time. | Copies named `final_v2` get confusing and do not say what changed. |

Matplotlib and Seaborn were missing on your computer. They will be installed into the private environment.

One R tool, ESTIMATE, could measure cell mix later. The plan's default is to use simple scores in Python instead (decision D3).

## 4. Why it matters

- **Repeatable.** Someone else, or you next year, can install the same versions.
- **Isolated.** Other projects cannot break this one, and this one cannot break them.
- **Safe.** `data/` keeps the originals apart from anything your code writes.
- **Traceable.** Git shows what changed and when. The final report (Step 13) needs the software versions.

This matters here because pandas 3 and Python 3.13 are new. New versions can behave differently from examples you find online. That is why the plan pins them.

## 5. Common mistakes

- **Installing outside the environment.** The package lands somewhere else, and the script cannot find it. Use `uv` with `.venv/`.
- **Running a script with the wrong Python.** You see `ModuleNotFoundError` although you installed the package. Run scripts with the environment's Python.
- **Not recording versions.** The code works today and fails later, and you cannot tell why.
- **Committing data to Git.** The count data is about 5.2 GB. It makes the repository huge. Check `.gitignore` before the first commit.
- **Editing `.venv/` by hand.** If it breaks, delete it and rebuild it from `requirements.txt`.
- **Changing original files in `data/`.** Write new files to `results/` instead.
- **Install name versus import name.** You install `scikit-learn` but the code says `import sklearn`.

## 6. New terms

- **Bioinformatics:** using computers to study biological data.
- **Gene counts:** the number of sequencing reads assigned to each gene.
- **Sample:** one piece of tissue that was measured.
- **Code:** written instructions for a computer.
- **Script:** a file of code that you run.
- **Run:** to make the computer carry out the code.
- **Programming language:** the set of words and rules used to write code.
- **Python:** the programming language used here.
- **R:** another programming language, popular for statistics.
- **Folder:** a container for files.
- **Text file:** a file of plain readable characters.
- **Hidden folder:** a folder whose name starts with a dot. It is not shown by default.
- **Package (or library):** ready-made code that you add to Python.
- **Install:** to put software on the computer so it can be used.
- **Import:** to load a package inside Python so the code can use it.
- **`ModuleNotFoundError`:** Python's message for "I cannot find that package".
- **Version:** a numbered release of a piece of software.
- **Pin:** to fix a package at one exact version.
- **Virtual environment:** a private set of Python and packages for one project.
- **uv, pip, venv, conda, miniconda:** tools that manage packages or environments. Miniconda is a small installer for conda.
- **Table:** data laid out in rows and columns.
- **Data type:** the kind of value, such as whole number, decimal or text.
- **CSV:** a text table with values separated by commas.
- **Parquet:** a compact file format for tables that remembers data types.
- **Machine learning:** methods that learn patterns from examples.
- **Model:** the pattern learned, which can then make predictions.
- **Deep learning:** machine learning with large layered networks.
- **Plot:** a graph or chart.
- **Cell mix:** the proportions of different cell types in a tissue sample.
- **Git:** a tool that records the history of files.
- **Repository:** a folder whose history Git tracks.
- **Commit:** one saved snapshot in Git.

## 7. Test yourself

1. Why do we make a private environment when your computer already has Python?
2. What is `requirements.txt` for, and when would you use it?
3. You install a package, but your script says `ModuleNotFoundError`. Name one likely cause.

&nbsp;

&nbsp;

## Answers

1. So that this project has its own package versions. Other projects cannot break it, and it cannot break them.
2. It lists the packages and their versions. Use it to rebuild the same environment, for example after deleting `.venv/` or on another computer.
3. The script was run with a different Python from the one in `.venv/`. Another likely cause: the package was installed outside the environment.

## Results (run on 24 December 2026)
Step 0 worked. Every package loaded without error.

| Tool | Version |
|---|---|
| Python | 3.13.13 |
| pandas | 3.1.2 |
| NumPy | 2.5.5 |
| scikit-learn | 1.10.0 |
| pyarrow | 27.0.0 |
| Matplotlib | 3.11.2 |
| Seaborn | 0.13.2 |

**What it means:** `.venv/` has its own copies. For example, your system Python has scikit-learn 1.9.0, while the project uses 1.10.0. `requirements.txt` lists 20 packages: the 6 we asked for and 14 that they depend on.
Git is started, but no snapshot (commit) has been saved yet.
