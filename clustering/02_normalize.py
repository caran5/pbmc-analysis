import scanpy as sc
import config as c
from utils import save_plot

def normalize(adata):
    adata.layers["counts"] = adata.X.copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    return adata

def pick_genes(adata):
    sc.pp.highly_variable_genes(adata, n_top_genes=c.N_TOP_GENES)
    print("Useful genes:", adata.var["highly_variable"].sum())
    sc.pl.highly_variable_genes(adata, show=False)
    save_plot("02_variable_genes")
    return adata

if __name__ == "__main__":
    adata = sc.read_h5ad("clustering_results/01_qc.h5ad")
    adata = pick_genes(normalize(adata))
    adata.write("clustering_results/02_normalized.h5ad")