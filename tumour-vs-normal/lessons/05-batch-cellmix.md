# Step 5: Explore batch effects and cell mix (training data only)

## 1. What is happening

### In plain words

Imagine you want to teach a child to tell apples from pears by photo. All the apple photos were taken in a kitchen. All the pear photos were taken in a garden. The child could look only at the background and score full marks. The child has learned nothing about fruit.

A computer model can cheat in the same way. In this step we look for "backgrounds" in our data:

- Which lab tray was the sample processed on?
- Which hospital did it come from?
- How was the tissue preserved?
- What mix of cells was in the piece of tissue?

We are not training a model yet. We are only looking.

### In detail

A **sample** here is one piece of breast tissue with its gene measurements. Its **label** is the answer we want to predict: tumour or adjacent normal. **Adjacent normal** means healthy-looking tissue next to a tumour. It is not tissue from a healthy person.

We use **training samples** only. These are the samples the model may learn from. The **test set** stays locked away. If we looked at it now, it could influence our choices. That is called **leakage**.

The script `src/05_batch_cellmix.py` is being written as this lesson is made. This lesson follows its planned design:

1. **Correct for depth.** Some samples were sequenced more deeply, so all their counts are bigger. **CPM** (counts per million) fixes this: a gene's count, divided by the sample's total count, times 1,000,000.
2. **Filter genes.** Keep genes with CPM of at least 1 in at least 10% of training samples. The rest are barely active and mostly add noise.
3. **Log-scale.** Compute log2(CPM+1). This shrinks huge values so a few very active genes do not dominate. The +1 is there because the log of 0 does not exist. A CPM of 0 becomes 0.
4. **PCA.** This draws a 2D map of the samples.
5. **Check batches.** Colour the map, and count labels, by plate, hospital and preservation.
6. **Score cell mix.** Estimate immune, stromal, fat and epithelial content from marker genes.

The log-scaled table is a **temporary copy**. It is for looking only. Step 6 builds the real preprocessing for the model.

**Batch effect** means a difference caused by handling, not biology. A **confounder** is something mixed up with the label, so you cannot tell which one the model is using. A batch is dangerous when it lines up with the label.

| Plate (made-up example) | Tumours | Normals | Problem? |
|---|---|---|---|
| A | 45 | 5 | No, it has both |
| B | 50 | 0 | Possibly: knowing the plate hints at the label |

One all-tumour plate is not proof of trouble. Tumours outnumber normals about 10 to 1, so a small group can have no normals by chance. Look for a strong, repeated pattern.

## 2. Data and files

A **data type** is the kind of value stored: whole number, decimal number or text.

The full dataset should have 1,093 tumours and 113 normals. The test set should hold about 328 tumours and 34 normals. So training should be roughly 765 tumours and 79 normals. These are expected figures worked out from the plan, not results.

### Inputs

| Input | Rows | Columns | Data type |
|---|---|---|---|
| Count table from step 3 | one sample | one gene (60,660 genes) | whole numbers: reads assigned to that gene |
| Sample table | one sample | facts such as patient, label, barcode | text |
| Split list from step 4 | patients | training or test | text |
| Biospecimen table | sample details | preservation method, aliquot IDs | mostly text |
| Gene table from step 2 | one gene | gene ID, name, type | text |

PLAN.md also lists **clinical** data (patient details such as age and stage) as an input.

A **barcode** is TCGA's structured ID. An **aliquot** is one small portion of a sample that went to the machine. A made-up aliquot barcode:

`TCGA-XX-YYYY-01A-11R-ZZZZ-07`

| Part | Meaning |
|---|---|
| `XX` (2nd part) | tissue source site, the hospital or centre that collected it |
| `YYYY` | participant (with the first two parts, identifies the patient) |
| `01` | sample type: 01 tumour, 11 normal |
| `ZZZZ` (6th part) | plate, the processing tray |

### Temporary tables (in memory)

- **log2(CPM+1) table:** rows are training samples, columns are kept genes, values are decimals.
- **PCA coordinates:** rows are training samples, columns are PC1, PC2 and so on, values are decimals.

### Outputs

| Output | What it holds |
|---|---|
| `figures/05_pca.png` | a picture. Each dot is one training sample. Colour shows label or a batch. |
| label-by-batch tables in `results/` | rows are batch groups (for example plates), columns are labels, values are sample counts |
| cell-mix scores in `results/` | rows are training samples, columns are the four cell scores, values are decimals |
| `notes/batch.md` | a short written note: what was found and what we will do |

## 3. Tools and why

| Tool | What it does | Why this, not the obvious alternative |
|---|---|---|
| **pandas** | handles tables | A spreadsheet program would struggle with 60,660 columns, and hand edits are not repeatable. |
| **NumPy** | fast maths on number grids | Plain Python loops would be much slower. |
| **scikit-learn PCA** | makes the 2D map | Plotting genes two at a time would give an impossible number of plots. |
| **Matplotlib / Seaborn** | draw the figure | A saved script can redraw the same plot. Hand-drawn charts cannot. |
| **Marker-gene scores** | estimate cell mix | The PDF also allows ESTIMATE, an R tool. R was not found on your computer. |

### PCA

**PCA** (principal component analysis) squeezes thousands of gene columns into a few new columns. Think of a shadow of a 3D object on a wall. You pick the angle that shows the most shape.

- **PC1** is the direction in which samples differ the most.
- **PC2** is the next most, at right angles to PC1.
- **Explained variance** is the share of all the differences that one PC captures.

Dots close together have broadly similar gene activity. PCA is not told the labels. We add colour afterwards.

PC1 and PC2 show only part of the data. No visible grouping does not prove there is no batch effect.

### Marker-gene scores

A **marker gene** is a gene that is mostly active in one cell type. A **score** here is the average log2 CPM of that cell type's marker genes in one sample.

| Cell group | What it is | Typical example markers |
|---|---|---|
| Immune | defence cells | PTPRC, CD3E |
| Stromal | supporting connective tissue | COL1A1, DCN |
| Fat | fat cells | ADIPOQ, FABP4 |
| Epithelial | lining cells of ducts and glands, where most breast cancers start | EPCAM, KRT19 |

These are well-known examples. The script's exact list may differ.

A score is **relative**, not a percentage. A higher fat score suggests more fat than in a sample with a lower one. It does not say "40% fat". Do not compare the raw size of a fat score with an immune score. Markers are also imperfect, because other cells can express them.

## 4. Why it matters

**Bulk RNA-seq** measures the average gene activity of all cells in a piece of tissue. So a difference between two samples can come from:

- cells behaving differently, or
- the tissue containing different cells.

Normal breast tissue usually has a lot of fat. Tumours usually have more epithelial cells. So a model might learn "little fat means tumour". That can be acceptable if the aim is to flag cancer, which is the plan's default. It would not show how cancer cells work. So we report the cell-mix influence.

The cell scores are used again. Step 7 builds a simple model from them alone. Step 11 compares the important genes with them.

**Batch correction** means adjusting numbers to remove batch differences. We do not do it across the split, because test data would then shape training data. If a batch lines up strongly with the label, we write it down as a limit. That is a decision to discuss, not something to hide.

**How to check this step worked:** no test patient appears in any output, and `notes/batch.md` says what was found and what will be done.

## 5. Common mistakes

- Including test samples "just for the plot". That is leakage.
- Choosing the gene filter using all samples.
- Feeding this temporary log table or these PCA columns into the model. Step 6 must learn its own preprocessing inside each training round.
- Running log before CPM. The order is counts, CPM, then log.
- Seeing tumours and normals separate on the map and concluding the model will be good. The separation could partly come from a batch or cell mix.
- Looking only at the picture and skipping the count tables.
- Reading the plate or hospital from the wrong barcode part.
- Removing odd-looking dots. The plan says flag only. Nothing is removed without your approval.

## 6. New terms

| Term | Meaning |
|---|---|
| Adjacent normal | healthy-looking tissue next to a tumour |
| Aliquot | a small portion of a sample that was processed |
| Barcode | TCGA's structured ID for a sample or aliquot |
| Batch | a group of samples handled together or in the same way |
| Batch correction | adjusting numbers to remove batch differences |
| Batch effect | a difference caused by handling, not biology |
| Biospecimen data | facts about the tissue samples |
| Bulk RNA-seq | measuring average gene activity across all cells in a tissue piece |
| Cell mix (tissue composition) | the proportions of cell types in a sample |
| Clinical data | facts about patients |
| Confounder | something tangled up with the label |
| Count | number of sequencing reads assigned to a gene |
| CPM | counts per million |
| Data type | the kind of value: whole number, decimal or text |
| Epithelial cell | cell lining ducts and glands |
| ESTIMATE | an R tool that estimates immune and stromal content |
| Explained variance | share of the differences captured by a component |
| Gene | a stretch of DNA; its activity is what we measure |
| Gene expression | how active a gene is |
| Immune cell | a defence cell |
| In memory | held while the script runs, not saved as a file |
| Label | the answer to predict |
| Leakage | test information influencing training |
| log2 | how many times you multiply 2 to get a number; log2 of 8 is 3 |
| Marker gene | a gene mostly active in one cell type |
| Model | a program that learns patterns from examples to make predictions |
| NumPy, pandas, scikit-learn | Python libraries for numbers, tables and machine learning |
| Matplotlib, Seaborn | Python libraries for plots |
| Library | ready-made code you can reuse |
| PCA / PC | method that compresses many columns into a few / one of those new columns |
| Plate | a tray on which samples are processed together |
| Preprocessing | preparing numbers before a model uses them |
| Preservation | how tissue was stored, for example frozen or FFPE (wax) |
| R | another programming language |
| Read | a short piece of sequence reported by the machine |
| Script | a file of code that runs from top to bottom |
| Stromal cell | supporting connective tissue cell |
| TCGA | The Cancer Genome Atlas, the public cancer dataset we use |
| Test set | samples kept back to judge the final model |
| Tissue source site | the hospital or centre that collected the sample |
| Training samples | samples the model may learn from |

## 7. Test yourself

1. All normals in a made-up study were processed on plate A, and all tumours on plate B. A model scores perfectly. Why should you not trust it?
2. Why do we apply the CPM step before comparing gene activity between samples?
3. A sample has a high fat score. Does that mean it is 80% fat? Why could cell mix still matter for the model?

&nbsp;

&nbsp;

## Answers

1. Plate and label are completely confounded. The model may be detecting the plate, not cancer. The data cannot separate the two.
2. Samples are sequenced to different depths. CPM puts counts on a per-million basis, so depth differences do not look like biology.
3. No. The score is a relative average of marker-gene values, not a percentage. The model could use the amount of fat to guess the label instead of learning about cancer cells.

## Results (run on 25 December 2026)
Plot: `figures/05_pca.png`.

## Found
- Label is a main axis: it explains 35% of PC1 and 17% of PC2.
- Plate explains 56% of PC3 and tissue source site 29% (tumours only; chance about 5%).
- Preservation (OCT vs Unknown) explains about 1% or less.
- Normals come from 6 of 36 sites. Site BH gives 52 of 79 normals (BH: 52 normal, 109 tumour).
  Plates containing normals: 13 of 40.
- Fat-gene score alone separates tumour from normal with AUC 0.95; epithelial 0.87; immune 0.55; stromal 0.57.

## What will be done
- No batch correction (it cannot be done across the split, and site is mixed up with label).
- Keep all samples. Aim stays "flag cancer" (D1).
- Step 7: the cell-mix-only baseline shows how far composition alone gets.
- Step 8: also report the chosen model's cross-validation errors for site BH and for other sites.
- Step 11: check whether the model's genes are fat or other composition genes.
- State in the write-up that the score cannot be read as detecting cancer cells.

Marker genes used: immune PTPRC, CD2, CD3E, CD19, MS4A1, CD68, LYZ, NKG7; stromal COL1A1, COL1A2, COL3A1, DCN, LUM, ACTA2; fat ADIPOQ, FABP4, PLIN1, LEP, CIDEC; epithelial EPCAM, KRT8, KRT18, KRT19, CDH1.
The clinical file was not needed for these checks.
