# PBMC 3k clustering

Finds the cell types in a sample of 2,700 human peripheral blood mononuclear cells (PBMCs), using [Scanpy](https://scanpy.readthedocs.io/). The pipeline takes the 10x Genomics count matrix, removes low-quality cells, groups the rest by gene expression, and names each group from its marker genes.

**Result:** 2,638 cells pass quality control and form 8 groups.

![UMAP coloured by cell type](clustering_results/04_umap_cell_types.png)

| Group | Cell type | Cells | Top marker genes |
|---|---|---:|---|
| 0 | CD8 T | 385 | CCL5, NKG7, IL32, GZMA |
| 1 | B | 345 | CD74, CD79A, HLA-DRA, CD79B |
| 2 | CD4 memory T | 673 | LTB, LDHB, CD3D, IL32 |
| 3 | CD14 monocytes | 525 | LYZ, S100A9, CST3, S100A8 |
| 4 | NK | 154 | NKG7, GNLY, GZMB, PRF1 |
| 5 | FCGR3A monocytes | 147 | LST1, FCER1G, AIF1, FCGR3A |
| 6 | CD4 naive T | 397 | RPS27, RPS3A, RPL32 (see [Limitations](#limitations)) |
| 7 | Platelets | 12 | SDPR, GNG11, PF4, PPBP |

Related cell types come out as similar to each other. The closest pairs are the two monocyte groups (correlation 0.81), the two CD4 T groups (0.77), and CD8 T with NK (0.59):

![Correlation between cell types](clustering_results/04_group_similarity.png)

## Setup

You need Python 3.13. The versions in `requirements.txt` are pinned.

```bash
cd clustering
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

On the original machine, the environment already exists one level up: `source ../pbmc/bin/activate`.

The input is the filtered count matrix from 10x Genomics (about 7.6 MB). `config.py` expects it at `../data/pbmc3k_filtered_gene_bc_matrices.tar.gz`. To download it:

```bash
mkdir -p ../data
curl -L -o ../data/pbmc3k_filtered_gene_bc_matrices.tar.gz \
  https://cf.10xgenomics.com/samples/cell-exp/1.1.0/pbmc3k/pbmc3k_filtered_gene_bc_matrices.tar.gz
```

## Run

Run the scripts in order from inside this folder, because all paths are relative to it. The whole pipeline takes under a minute on a laptop.

```bash
python 00_extract.py
python 01_qc.py
python 02_normalize.py
python 03_cluster.py
python 04_annotate.py
```

Each script reads the file saved by the one before it, so after a change you only need to rerun from that step onward. Rerunning overwrites the files in `clustering_results/`.

| Script | What it does | Writes to `clustering_results/` |
|---|---|---|
| `00_extract.py` | Unpacks the count matrix | Nothing (writes to `extracted_matrix/`) |
| `01_qc.py` | Keeps cells with 200 to 2,500 detected genes and under 5% mitochondrial counts | `01_qc.h5ad` |
| `02_normalize.py` | Scales each cell to 10,000 counts, log-transforms, and flags the 2,000 most variable genes | `02_normalized.h5ad`, `02_variable_genes.png` |
| `03_cluster.py` | Runs PCA, builds the neighbour graph, groups cells with Leiden, and draws the UMAP | `03_clustered.h5ad`, `03_elbow.png`, `03_umap_groups.png` |
| `04_annotate.py` | Finds marker genes (Wilcoxon test), names each group from its marker scores, and compares the groups | `04_final.h5ad`, `markers.csv`, `04_*.png` |

## Using the results

`04_final.h5ad` holds the finished dataset:

```python
import scanpy as sc

adata = sc.read_h5ad("clustering_results/04_final.h5ad")
adata.obs["cell_type"].value_counts()   # number of cells of each type
adata.obs["CD8 T"]                      # marker score; one column per cell type
adata.layers["counts"]                  # raw counts
adata.X                                 # normalized, log-transformed values
```

`markers.csv` ranks every gene in every group, with score, log fold change, and adjusted p-value.

## Settings

All settings are in `config.py`.

| Setting | Value | Effect |
|---|---|---|
| `MIN_GENES`, `MAX_GENES`, `MAX_MT` | 200, 2500, 5 | Quality cutoffs; `MAX_MT` is a percentage |
| `N_TOP_GENES` | 2000 | Number of variable genes used for PCA |
| `N_PCS` | 10 | Principal components used for the neighbour graph (see `03_elbow.png`) |
| `N_NEIGHBORS` | 15 | Neighbours per cell |
| `RESOLUTION` | 0.5 | Higher values give more, smaller groups |
| `SEED` | 0 | Keeps runs repeatable |
| `MARKERS` | 8 cell types | Known marker genes for each cell type, used to name the groups |

`CELL_TYPES` is still in `config.py`, but no script uses it any more. It holds the earlier hand-assigned names, which match the automatic ones for every cell.

### How groups are named

`04_annotate.py` scores every cell against each gene list in `MARKERS`, averages the scores within each group, and rescales them so cell types can be compared. Each group gets the cell type with its highest score. The script prints the score table so you can check how clear each choice was. In a narrow terminal the middle columns are hidden as `...`, but the per-cell scores are saved in `04_final.h5ad`.

- **If two groups get the same name, the script stops with an error.** `04_final.h5ad` is then left over from the previous run, although `markers.csv` and most plots are already updated. This happens at `RESOLUTION` 0.7 and above (tested up to 2.0), because the T cells and monocytes split into more groups than `MARKERS` has names for. Lower the resolution, or add gene lists for the new subtypes.
- **Every group gets a name, even if its real cell type is not in `MARKERS`.** Check new groups against `04_dotplot.png` and `markers.csv`.

## Limitations

- **Dendritic cells are not separated.** In `../pbmc3k_labeled.h5ad`, a version with further subclustering, 31 cells are labelled dendritic. Here all 31 are in the CD14 monocyte group, and `MARKERS` has no dendritic entry, so they would be misnamed even if they formed their own group.
- **The CD4 naive and memory T split is the least certain.** The memory group has the narrowest lead of any group: 1.5 for memory against 0.9 for naive. The top markers for the naive group are mostly ribosomal genes. `04_naive_vs_memory.png` supports the split, with higher CCR7 and lower S100A4 in the naive group.
- **The platelet group has only 12 cells**, so treat its statistics with caution.

## Other files

- `clustering.ipynb`: the original exploratory notebook, with the settings written inline. It names the groups by hand and has no similarity plot. It does not read `config.py`, and its extraction step is commented out, so run `00_extract.py` first.
- `utils.py`: the plot-saving helper used by the scripts.
- `results/`: output from an earlier run, with the same cell labels and marker table. The current scripts do not use it.
