from pathlib import Path
import scanpy as sc
import config as c

def matricesDetails(adata):
    print("1. Shape (cell, genes) ", adata.shape)
    print("2. First barcodes:", adata.obs_names[:5])
    print("3. First genes:", adata.var_names[:5])
    print("4. Whole Numbers:", (adata.X.data % 1 == 0).all())
    print("5. Mitochondrial Genes:", adata.var_names.str.startswith("MT-").sum())
    print("6. Unique Gene Numbers", adata.var_names.is_unique)

def scoring(path):
    adata = sc.read_10x_mtx(path, var_names="gene_symbols")
    adata.var["mt"] = adata.var_names.str.startswith("MT-")
    sc.pp.calculate_qc_metrics(
        adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True
    )
    return adata

def cutoff(adata):
    keep = (
        (adata.obs["n_genes_by_counts"] > c.MIN_GENES) &
        (adata.obs["n_genes_by_counts"] < c.MAX_GENES) &
        (adata.obs["pct_counts_mt"] < c.MAX_MT)
    )
    print(keep.sum(), "cells kept out of", adata.n_obs)
    return adata[keep].copy()

if __name__ == "__main__":
    Path("clustering_results").mkdir(exist_ok=True)
    adata = scoring(c.DATA)
    matricesDetails(adata)
    adata = cutoff(adata)
    adata.write("clustering_results/01_qc.h5ad")