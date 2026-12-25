<div align="center">

# 🧬 Gene Snitch

*Listening to what genes give away about breast tumours.*

![Python](https://img.shields.io/badge/Python-3.13-3776AB?logo=python&logoColor=white)
![scikit-learn](https://img.shields.io/badge/scikit--learn-1.10-F7931E?logo=scikitlearn&logoColor=white)
![Data](https://img.shields.io/badge/data-TCGA%20%7C%20GEO-4B8BBE)
![Use](https://img.shields.io/badge/use-research%20only-red)

</div>

This is a learning and research project. It reads how active each gene is in a piece of breast tissue (called RNA-seq) and asks what a computer model can tell from that.

> ⚠️ **Not a diagnostic tool.** Nothing here has been tested for medical use. Do not use it to make decisions about anyone's health.

## 📂 What is inside

| Folder | What it is | Status |
|---|---|---|
| [**tumour-vs-normal/**](tumour-vs-normal/) | A practice project: is a sample a tumour, or the normal-looking tissue next to one? | ✅ Finished |
| [**subtype/**](subtype/) | Does a tumour have the ER, PR and HER2 receptors? These are proteins doctors use to describe a breast cancer. | ✅ Finished, with one failed model |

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

## 🎯 Receptor subtype: results

Agreement with the lab on 3,273 Swedish patients (kappa: 1 is perfect, 0 is chance). The marks were set before scoring.

| Receptor | Mark | One gene | Few genes (4 or 5) |
|---|---|---|---|
| ER | 0.68 | 0.73 met | 0.73 met |
| PR | 0.54 | 0.59 met | 0.63 met |
| HER2 | 0.70 | 0.69 **not met** | 0.23 **not met** |

**The few-gene HER2 model failed and should not be used:** it called many HER2-negative tumours positive on another lab's data. The [subtype README](subtype/) has the method, all test sets and the limits.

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

Each step of the tumour-vs-normal project has a plain-words lesson with test questions, starting at [step 0](tumour-vs-normal/lessons/00-set-up.md). To repeat the work, see the [tumour-vs-normal README](tumour-vs-normal/README.md) and the [subtype README](subtype/README.md).

## 🗃️ Data

[TCGA-BRCA](https://portal.gdc.cancer.gov/projects/TCGA-BRCA) from the Genomic Data Commons, [GSE58135](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE58135) through recount3, and [GSE81538](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE81538) and [GSE96058](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96058) from GEO. Only open-access data is used, and the raw downloads are not stored here.
