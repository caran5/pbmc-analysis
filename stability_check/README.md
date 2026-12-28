# Are our cell types stable?

Tests whether the 8 cell types from [`../clustering`](../clustering/README.md) survive small changes to the analysis. A real group should come back when we change the random seed, the settings, or the cells included. A group that only appears under one exact setup needs more caution.

**Result:** six of the eight cell types are stable. The other two, CD4 naive and CD4 memory T cells, are uncertain: they differ, but the border between them moves from run to run.

| Cell type | Cells | Median score | Lowest score | Verdict |
|---|---:|---:|---:|---|
| Platelets | 12 | 1.00 | 0.02 | Stable, but see [below](#what-it-means) |
| B | 345 | 1.00 | 0.99 | Stable |
| FCGR3A monocytes | 147 | 0.98 | 0.54 | Stable |
| CD14 monocytes | 525 | 0.97 | 0.53 | Stable |
| NK | 154 | 0.97 | 0.48 | Stable |
| CD8 T | 385 | 0.94 | 0.53 | Stable |
| CD4 memory T | 673 | 0.72 | 0.44 | Uncertain |
| CD4 naive T | 397 | 0.67 | 0.53 | Uncertain |

The score shows how well each cell type was found again when we clustered a random 80% of the cells, repeated 20 times. It is the Jaccard score of the best-matching new group: cells in both groups divided by cells in either. 1 is a perfect match. A median of 0.75 or more counts as stable, 0.60 to 0.75 as uncertain, and anything lower as not reliable alone. These cutoffs are rules of thumb.

## What it means

- **B cells are the most solid group.** They came back almost perfectly in every run.
- **Treat CD4 naive and memory T cells as two ends of a range.** If your question doesn't need the split, combining them into one CD4 T group is safer. If you keep both, mention the uncertainty.
- **Platelets are less certain than their median suggests.** They were found almost perfectly in 18 of 20 runs, but in the other two a monocyte group absorbed them. With only 12 cells, statistics about them are weak.
- **NK and CD8 T cells sometimes blur together.** In the two runs where NK scored lowest, all the NK cells shared a group with over 40% of the CD8 T cells.
- **The two monocyte types sometimes blur too.** In the two runs where FCGR3A monocytes scored lowest, they shared a group with about a quarter of the CD14 monocytes.

## The other checks

Agreement below is the adjusted Rand index (ARI), which compares two whole clusterings: 1 is identical and about 0 is no better than chance. For scale, merging just the two CD4 groups lowers it to 0.77.

**Repeating the analysis.** The same seed and settings give exactly the saved groups (ARI 1.0), so any difference below comes from what we changed.

**Changing the seed.** Across seeds 0 to 19, the median agreement is 0.83. Excluding seed 0, which is our own, it ranges from 0.76 to 0.97. Some seeds give 8 groups and others 9, so our exact result is one of several reasonable answers.

**Changing one setting at a time:**

| Setting | Our value | Range tried | Number of groups | Lowest agreement |
|---|---:|---|---|---:|
| Neighbours per cell | 15 | 5 to 50 | 8 to 11 | 0.67 |
| Principal components | 10 | 5 to 30 | 7 to 9 | 0.68 |
| Resolution | 0.5 | 0.2 to 1.0 | 6 to 12 | 0.70 |

Every plot peaks at our own value because we are comparing against ourselves. That does not show our settings are the best ones.

**Looking closely at the CD4 split.** This is the chance that two randomly picked cells land in the same group, averaged over the 20 runs:

| Pair | Chance |
|---|---:|
| Naive + naive | 0.93 |
| Memory + memory | 0.64 |
| Naive + memory | 0.27 |
| Naive + B | 0.00 |

A clean split would give about 0 for naive + memory. A meaningless one would give about the same value as the within-type pairs. Ours is in between: naive cells stay together, while some memory cells cross over.

The marker genes show the same pattern. The two types lean in the expected directions, but they overlap:

| | *CCR7* seen (typical of naive) | *S100A4* seen (typical of memory) |
|---|---:|---:|
| CD4 naive T | 49% of cells | 54% of cells |
| CD4 memory T | 32% of cells | 93% of cells |

## What this can't tell us

- **Stable doesn't mean correct.** A method can repeat the same mistake every time.
- **Some steps were never varied.** Every run used the same quality filter, normalization, and variable genes.
- **It is one blood sample.** Leaving out cells is not the same as testing another person.
- **The CD4 marker scores are not independent evidence.** They were also used to name the groups.

Stronger evidence for the CD4 split would be surface protein measurements on the same cells (CITE-seq), other donors, or an independent reference.

## Run it

1. Run the pipeline in `../clustering` first. This notebook reads `02_normalized.h5ad` and `04_final.h5ad` from `../clustering/clustering_results/`, and does not change them.
2. Open `stability_check.ipynb` with the environment from `../clustering/requirements.txt`.
3. Run the cells in order. The code takes well under a minute on a laptop.

The settings come from `../clustering/config.py`. If you change them, rerun the pipeline before this notebook. The CD4 merge test also assumes groups `2` and `6` are the CD4 ones, so check those numbers if the groups change.
