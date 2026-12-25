# Step 5 findings: batch effects and cell mix (training data only, 844 samples)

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
