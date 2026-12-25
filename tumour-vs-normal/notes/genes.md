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
