<div align="center">

# 🧬 Gene Snitch

*Listening to what genes give away about breast tumours.*

![Python](https://img.shields.io/badge/Python-3.13-3776AB?logo=python&logoColor=white)
![scikit-learn](https://img.shields.io/badge/scikit--learn-1.10-F7931E?logo=scikitlearn&logoColor=white)
![Data](https://img.shields.io/badge/data-TCGA%20%7C%20GEO-4B8BBE)
![Status](https://img.shields.io/badge/subtype%20model-in%20progress-yellow)
![Use](https://img.shields.io/badge/use-research%20only-red)

</div>

This is a learning and research project. It reads how active each gene is in a piece of breast tissue (called RNA-seq) and asks what a computer model can tell from that.

> ⚠️ **Not a diagnostic tool.** Nothing here has been tested for medical use. Do not use it to make decisions about anyone's health.

## 📂 What is inside

| Folder | What it is | Status |
|---|---|---|
| [**tumour-vs-normal/**](tumour-vs-normal/) | A practice project: is a sample a tumour, or the normal-looking tissue next to one? | ✅ Finished |
| [**subtype-model/**](subtype-model/) | Reserved for a breast cancer subtype model: does a tumour have the ER, PR and HER2 receptors? These are proteins doctors use to describe a breast cancer. | 🚧 In progress, no results yet |

Neither folder is a diagnostic tool.

## 📊 Tumour vs normal: results

The final model uses **18 genes**.

| Tested on | Tumours caught | Normal samples cleared |
|---|---|---|
| Patients held back from the same study | 326 of 328 | 34 of 34 |
| A different lab's samples | 84 of 84 | 46 of 51 |

**Read these with care:**

- Normal breast tissue holds much more fat than tumours do, so part of this success comes from the mix of cells.
- "Normal" means tissue next to a tumour, not tissue from a healthy person.
- The other lab's data has only two breast cancer subtypes.

The [full report](tumour-vs-normal/report.md) has the uncertainty ranges, simple baselines and all limits.

![Training samples plotted by overall gene activity, coloured by label, preservation, plate and collection site](tumour-vs-normal/figures/05_pca.png)

## 🔬 How it works

```mermaid
flowchart LR
    A[Public gene counts] --> B[Clean the samples]
    B --> C[Split by patient]
    C --> D[Train on 70%]
    C --> E[Lock away 30%]
    D --> F[Compare models]
    F --> G[Test once]
    E --> G
    G --> H[Check on another lab's data]
```

## 🛠️ Skills used

| Area | Skills |
|---|---|
| **Bioinformatics** | RNA-seq counts, counts-per-million scaling, GDC and GEO public data, gene ID matching, marker-gene scores |
| **Machine learning** | LASSO logistic regression, random forest, cross-validation grouped by patient, class weighting |
| **Honest evaluation** | Leak prevention, shuffled-label checks, baselines, a test set used once, external validation, uncertainty ranges |
| **Data exploration** | PCA, batch-effect and cell-mix checks, permutation importance |
| **Tools** | Python, pandas, NumPy, scikit-learn, Matplotlib, Git |

## 📚 Learn from it

Each step has a plain-words lesson with test questions, starting at [step 0](tumour-vs-normal/lessons/00-set-up.md). To repeat the work, see the [project README](tumour-vs-normal/README.md).

## 🗃️ Data

[TCGA-BRCA](https://portal.gdc.cancer.gov/projects/TCGA-BRCA) from the Genomic Data Commons, and [GSE58135](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE58135) through recount3. Only open-access data is used, and the raw downloads are not stored here.
