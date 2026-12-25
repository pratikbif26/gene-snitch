# Step 11: Interpret the genes (`11-interpret`)

## 1. What is happening

### In plain words

We ask the model what it looked at.

Think of a student who passed an exam. You want to know how. Did they understand the subject? Or did they spot a clue, such as the right answer always being the longest one? You check which clues they used.

Our model uses a short list of genes to tell tumour from adjacent normal tissue. A **gene** is a stretch of DNA that carries instructions, usually for making a protein. We list those genes, ask what each one does, and ask whether it mostly reflects which cells are in the sample.

**Adjacent normal** means healthy-looking tissue next to a tumour. It is not tissue from a healthy person.

### In detail

The script is `src/11_interpret.py`. It uses **training samples** only, meaning the samples the model was allowed to learn from. The saved model is not changed.

1. **Find the genes in use.** The model is a **LASSO logistic regression**. It gives each gene a **weight**, a number saying how strongly the gene pushes the answer. LASSO sets most weights to exactly zero. The genes with a non-zero weight are the ones in use.
2. **Read the sign of each weight.** A positive weight means a higher value pushes towards "normal". A negative weight pushes towards "tumour". This assumes the other genes stay the same.
3. **Measure permutation importance.** Shuffle one gene's values between samples. Everything else stays put. See how much worse the model gets. Repeat 30 times and take the average.
4. **Compare tumour with normal.** For each gene, take the **median** (middle value) in tumours and in normals.
5. **Check cell mix.** A tissue sample is a mixture of cell types, and this mixture is the **cell mix**. Step 5 made four scores for it: fat, epithelial, immune and stromal. For each gene, we measure how closely it follows each score, using **tumour samples only**.
6. **Look up each gene** in a public database called MyGene.info.

Why tumour samples only in point 5? Tumours and normals differ in many ways at once. Mixing them could make a gene and a score look linked just because both differ between the two groups.

## 2. Data and files

### Inputs

A **data type** is the kind of value stored, such as whole numbers, decimals or text. A **table** has rows (across) and columns (down).

| Input | Data type | Rows | Columns |
|---|---|---|---|
| Training counts | Whole numbers | One per training sample | One per gene |
| Training labels | 0 = tumour, 1 = normal | One per training sample | One value |
| `results/genes.tsv` | Text | One per gene | Gene ID, gene name, gene type |
| `results/model.joblib` | Saved Python object | Not a table | Holds the preprocessing steps and the model |
| MyGene.info (online) | Text, in JSON form | One record per gene asked for | Symbol, name, summary, gene type, pathways |

A **count** is the number of sequencing reads assigned to a gene in a sample. **Gene ID** is the gene's code, such as an Ensembl ID. **Ensembl** is a public gene catalogue.

### Two versions of the numbers

- **Log CPM.** CPM means counts per million. It corrects for some samples having more reads than others. The **log** then shrinks very large values. The medians and cell-mix comparisons use this.
- **Scaled log CPM.** Each gene is then put on a common scale, using numbers learned from training data. The model and its weights use this.

### Outputs

**`results/11_genes.tsv`** is the ranked gene list. A `.tsv` file is a table with tabs between columns. It has one row per gene in use, with the largest weights (ignoring sign) first.

| Column | Data type | Meaning |
|---|---|---|
| `gene_id` | Text | Gene code |
| `name` | Text | Gene name |
| `type` | Text | Kind of gene, for example one that codes for a protein |
| `weight` | Decimal | LASSO weight. Positive pushes towards normal |
| `median_tumour` | Decimal | Middle log CPM in training tumours |
| `median_normal` | Decimal | Middle log CPM in training normals |
| `pr_auc_drop` | Decimal | How much PR-AUC falls when the gene is shuffled |
| `loss_rise` | Decimal | How much log loss rises when the gene is shuffled |
| `r_...` (four columns) | Decimal, -1 to 1 | Spearman correlation with each cell-mix score, tumours only |

**`results/11_gene_descriptions.json`** holds what the database returned. **JSON** is a text format of names and values, not a flat table.

PLAN.md also lists `notes/genes.md` for this step. That is the written review in plain words. The script does not write it.

## 3. Tools and why

| Tool | What it does | Why this, not the obvious alternative |
|---|---|---|
| LASSO weights | Show direction and strength for each gene | They come straight from the model. But size alone does not show how much the model relies on a gene, so we add a second measure |
| Permutation importance | Shuffles a gene and measures the damage | The obvious alternative is to remove the gene and retrain. That would make a different model. We want to study the saved one |
| PR-AUC drop and log loss rise | Two measures of damage | If the model ranks samples almost perfectly, PR-AUC may barely move. Log loss also notices lost confidence |
| Median | Gives the typical value per group | The **mean** (ordinary average) can be dragged by a few extreme samples |
| Spearman correlation | Asks whether two things rise together, using rank order | The common alternative, Pearson, looks for a straight-line link and is more affected by extreme values |
| Marker-gene scores | Estimate cell mix from genes typical of a cell type | ESTIMATE needs R, which was not found on this computer (PLAN.md, D3) |
| MyGene.info | Returns gene names and summaries | Searching by hand is slow and hard to repeat |

The project rule here: a correlation of **0.5 or more** counts as strongly linked to that cell type. It is a practical cut-off, not a law of nature. A negative value means the gene falls as the score rises, so read the sign too.

The script also has a **self-test**. It runs the importance calculation on made-up data with one useful column and one empty column. Run it with `--self-test`. The useful column should matter and the empty one should not.

## 4. Why it matters

A high score does not say **what** the model detected.

In step 5, the training data showed that a fat-gene score on its own separates tumour from normal quite well (see `notes/batch.md`). Normal breast tissue and tumours can contain very different amounts of fat. So the model might be noticing "less fat" more than "cancer cells".

This step checks that. It helps you say honestly what the model can and cannot claim. It does not prove that any gene causes cancer. It also does not show the model works on another lab's data. That is step 12.

## 5. Common mistakes

- **"This gene has a big weight, so it causes cancer."** No. The model finds patterns, not causes.
- **"Genes not on the list do not matter."** LASSO often keeps one of several similar genes and drops the rest.
- **"The weight sign tells me where the gene is higher."** Not always. A weight is read with the other genes held fixed. Check the two medians.
- **"Small permutation importance means a useless gene."** Similar genes can cover for each other.
- **"The importance shows how well the gene works on new patients."** It is measured on training data. It only shows what this model relies on.
- **"Low correlation means no cell-mix effect."** There are only four rough scores. We also checked within tumours only. A gene can differ between tumour and normal because of cell mix and still score low here.
- **Forgetting that a marker gene follows its own score.** If a gene is used to build a score, its correlation with that score is partly automatic.
- **Treating a database summary as proof.** A summary describes what is known about a gene in general. It does not say why the model picked it. Some genes have no summary.
- **Changing the model after seeing the genes.** The test set has been used. The model stays as it is.

## 6. New terms

- **Adjacent normal:** healthy-looking tissue next to a tumour.
- **Bulk RNA-seq:** measures average gene activity across all cells in a piece of tissue.
- **RNA:** a working copy made from a gene. More copies usually means a more active gene.
- **Sequencing read:** a short piece of RNA sequence reported by the machine.
- **Gene:** a stretch of DNA carrying instructions, usually for a protein.
- **Protein:** a molecule that does work in or around a cell.
- **Gene activity (expression):** how much a gene is being used.
- **Model:** a rule learned from data that makes predictions.
- **Preprocessing:** preparing numbers before the model sees them.
- **Training / test samples:** samples used for learning / samples held back for one honest score.
- **Label:** the true answer for a sample, tumour or normal.
- **Logistic regression:** a model that adds up weighted values and turns the total into a probability.
- **Probability:** a number from 0 to 1 saying how likely something is.
- **LASSO:** a version of regression that sets many weights to zero.
- **Weight:** the number that says how a gene pushes the answer.
- **Permutation importance:** how much worse the model gets when one gene is shuffled.
- **PR-AUC:** a score from 0 to 1 for how well the rarer class (here, normal) is found across all cut-offs.
- **Log loss:** a penalty for wrong or unsure probabilities. Lower is better.
- **Median:** the middle value when values are sorted.
- **Mean:** the sum divided by the number of values.
- **CPM:** counts per million reads.
- **Log:** a transformation that squashes large numbers.
- **Scaling:** putting each gene on a comparable range.
- **Correlation:** how closely two things move together, from -1 to 1. Zero means no steady trend.
- **Spearman correlation:** correlation based on rank order.
- **Cell mix (tissue composition):** the proportions of cell types in a sample.
- **Epithelial cells:** cells lining ducts and glands. Most breast cancers start from them.
- **Immune cells:** cells that defend the body.
- **Stromal cells:** supporting cells that give tissue its structure.
- **Marker gene:** a gene typical of one cell type.
- **Pathway:** a chain of molecules working together on one job. **Reactome** is a public collection of pathways.
- **Database:** an organised, searchable store of information. **Public** means anyone can use it.
- **MyGene.info:** a public online database that gathers gene information.
- **Script:** a file of Python code that you run.
- **Self-test:** a small check that the code works on made-up data.

## 7. Test yourself

1. A gene has a positive weight. Which way does a higher value of that gene push the prediction?
2. Why do we correlate genes with cell-mix scores using tumour samples only?
3. A gene is strongly linked to the fat score. What may you conclude, and what may you not?

---

## Answers

1. Towards "normal", assuming the other genes stay the same.
2. Tumours and normals differ in many ways. Mixing them could create a link that only reflects the difference between the two groups.
3. You may conclude that the gene tracks the amount of fat, so part of what the model sees may be cell mix. You may not conclude that the gene causes cancer, or that it has no other role.

## Results: the 18 genes (run on 25 December 2026, training data only, model unchanged)
"Higher in" compares median expression. "Cell mix" uses the Spearman correlation among tumours only; 0.5 or more counts as strongly linked. Genes are listed from the largest weight to the smallest.

| Gene | What it does, in plain words | Higher in | Cell mix link (r) |
|---|---|---|---|
| CA4 | Enzyme that helps handle carbon dioxide; found on the lining of small blood vessels | Normal | Fat (0.65) |
| AC092376.2 | Long RNA that makes no protein; function not found | Normal | Stromal (0.65) |
| VEGFD | Signal that makes blood and lymph vessels grow | Normal | Fat (0.65) |
| LRRC3B | Possible tumour suppressor (a brake on cancer); reported lower in several cancers, including breast | Normal | No strong link (fat 0.41) |
| NKAPL | Little known; predicted to help control which genes are on | Normal | Stromal (0.51) |
| COL10A1 | A type of collagen, a structural protein best known from growing bone | Tumour | Stromal (0.85) |
| ANGPTL7 | Secreted protein affecting blood vessel growth and the material between cells | Normal | No strong link (fat 0.44) |
| MMP11 | Enzyme involved in remodelling the material between cells | Tumour | Stromal (0.67) |
| BGN | Protein that helps organise collagen; may affect inflammation | Tumour | Stromal (0.79) |
| CCN4 | Growth-related signal protein, part of the WNT pathway | Tumour | Stromal (0.89) |
| GLYAT | Enzyme that attaches glycine to fatty-acid-like molecules, a clean-up job | Normal | Fat (0.81) |
| ADRA1A | Receptor on cells that responds to adrenaline | Normal | Fat (0.50, at the line) |
| CLEC3B | Calcium-binding protein in the material between cells | Normal | Fat (0.50, at the line) |
| MYOC | Protein best known from the eye (glaucoma) | Normal | Fat (0.55) |
| HSD17B13 | Enzyme linked to fat (lipid) droplets | Normal | Fat (0.58) |
| MASP1 | Part of the complement system, an immune defence | Normal | No strong link (fat 0.40) |
| LINC01537 | Long RNA that makes no protein; no description | Normal | Fat (0.54) |
| KCNJ2-AS1 | RNA made from the opposite strand of a potassium-channel gene; role unclear | Normal | No strong link (epithelial -0.40) |

Gene descriptions come from the MyGene.info database (`results/11_gene_descriptions.json`); full numbers are in `results/11_genes.tsv`.

### What it means
- 14 genes are higher in normal tissue and 4 in tumour.
- 8 are strongly linked to fat, 6 to stromal (support) tissue, and 4 to neither.
- The fat-linked genes probably mainly reflect that normal breast tissue holds more fat, which by itself separates the groups well (step 5).
- The 4 tumour-higher genes follow the stromal score, but that score alone barely separates tumour from normal (AUC 0.57). From general knowledge, COL10A1 and MMP11 are associated with the altered support tissue around tumours, so these may reflect a change caused by the cancer more than the amount of support tissue. This analysis cannot prove that.
- Shuffling any single gene barely changes the score (PR-AUC drop at most 0.003), so the genes carry overlapping information and none is essential.
- A correlation shows that genes move together, not why. No gene here is shown to cause cancer. No formal pathway analysis was run.
- Pathway lookup (Reactome, through MyGene.info): only 2 of the 18 genes had a listed pathway, and no pathway was shared by two genes.
