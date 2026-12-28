# Our clustering vs 10x's

Compares our PBMC 3k cell types (from [`../clustering`](../clustering/README.md)) with the clustering 10x Genomics published for the same sample.

**Result:** both find the same main cell families, but 10x puts most T cells in one cluster where we split them into three types. Overall agreement is 0.5 (adjusted Rand index: 1 is identical, 0 is no better than random).

## What was compared

| | 10x | Ours |
|---|---|---|
| Cells | 2,700 | 2,638, after quality control removed 62 |
| Method | k-means | Leiden |
| Number of groups | Set in advance (2 to 10 available) | 8, found at resolution 0.5 |
| Cell type names | None | Named from marker genes |

We use 10x's 8-cluster version because ours also has 8 groups. Cells are matched by barcode, and only the 2,638 cells in both are compared.

## Where the cells land

Rows are our cell types and columns are 10x's clusters.

| Our cell type | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| CD8 T | 101 | 0 | 0 | **284** | 0 | 0 | 0 | 0 |
| B | 0 | 0 | **340** | 5 | 0 | 0 | 0 | 0 |
| CD4 memory T | 5 | 0 | 1 | **666** | 0 | 0 | 0 | 1 |
| CD14 monocytes | 0 | **455** | 0 | 0 | 0 | 0 | 0 | 70 |
| NK | **151** | 0 | 0 | 3 | 0 | 0 | 0 | 0 |
| FCGR3A monocytes | 0 | 3 | 0 | 0 | 0 | 0 | 0 | **144** |
| CD4 naive T | 0 | 0 | 0 | **397** | 0 | 0 | 0 | 0 |
| Platelets | 0 | 0 | 0 | 0 | 1 | **10** | 1 | 0 |

## The gap

- **T cells are the main difference.** 10x's cluster 4 holds 1,347 of our 1,455 T cells. We split them into CD8, CD4 memory and CD4 naive.
- **Some CD8 T cells sit with NK cells.** 101 of our 385 CD8 T cells are in 10x's NK cluster. Both are killer cells and share genes such as NKG7.
- **The monocyte boundary is in a different place.** 70 of our 525 CD14 monocytes are grouped with the FCGR3A monocytes in 10x's version.
- **10x's 8 clusters are really about 6.** Clusters 5 and 7 have one cell each, and both cells are platelets in ours.

B cells, NK cells and the two main monocyte groups mostly line up.

## Likely reasons

- **k-means** is told how many groups to make and puts each cell with the nearest group centre. A few unusual cells can use up whole clusters, while large groups that sit close together stay merged.
- **Leiden** links each cell to its most similar neighbours and looks for tightly connected communities, so it can separate large groups that sit close together.

Asking k-means for more clusters does not close the gap: agreement stays at about 0.5 from 5 clusters through 10.

The two pipelines also prepared the data differently. We did not test each step separately, so we cannot say how much of the gap comes from the clustering method alone.

## What to trust

This comparison shows where the methods differ, not which one is right. There are no independent cell labels here to check against.

- **More confident:** B cells, NK cells and monocytes as a whole, because two different methods found them.
- **Less confident:** the CD4 naive and memory split. 10x's clusters do not show it, and it is also the least certain split in [our own analysis](../clustering/README.md#limitations).

## Run it

1. Run the pipeline in `../clustering` first. This notebook reads `../clustering/clustering_results/04_final.h5ad`.
2. Put 10x's analysis file at `../data/pbmc3k_analysis.tar.gz`.
3. Open `clustering_analysis.ipynb` with the environment from `../clustering/requirements.txt` and run both cells in order.

The first cell shows 10x's clusters and top genes. The second compares them with ours. To try another cluster count, change the `8` in `readTheirs(tar_path, 8)`, and the `9` in `range(1, 9)` to one more than your count.
