import scanpy as sc
import config as c
from utils import save_plot

def run_pca(adata):
    sc.pp.pca(adata, n_comps=50, random_state=c.SEED)
    print("PCA shape:", adata.obsm["X_pca"].shape)
    sc.pl.pca_variance_ratio(adata, n_pcs=50, log=True, show=False)
    save_plot("03_elbow")
    return adata

def cluster(adata):
    sc.pp.neighbors(adata, n_neighbors=c.N_NEIGHBORS, n_pcs=c.N_PCS,
                    random_state=c.SEED)
    sc.tl.leiden(adata, resolution=c.RESOLUTION, random_state=c.SEED,
                 flavor="igraph", n_iterations=2, directed=False)
    print(adata.obs["leiden"].value_counts())
    return adata

def draw_map(adata):
    sc.tl.umap(adata, random_state=c.SEED)
    sc.pl.umap(adata, color="leiden", show=False)
    save_plot("03_umap_groups")
    return adata

if __name__ == "__main__":
    adata = sc.read_h5ad("clustering_results/02_normalized.h5ad")
    adata = draw_map(cluster(run_pca(adata)))
    adata.write("clustering_results/03_clustered.h5ad")