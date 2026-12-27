import scanpy as sc
import config as c
from utils import save_plot

def find_markers(adata):
    sc.tl.rank_genes_groups(adata, "leiden", method="wilcoxon")
    sc.pl.rank_genes_groups(adata, n_genes=10, sharey=False, show=False)
    save_plot("04_top_genes")

    markers = sc.get.rank_genes_groups_df(adata, group=None)
    markers.to_csv("clustering_results/markers.csv", index=False)
    return markers

def plot_checks(adata, markers):
    top1 = markers.groupby("group", observed=True).head(1)
    print(top1[["group", "names", "scores", "logfoldchanges", "pvals_adj"]])
    genes = list(dict.fromkeys(top1["names"]))

    sc.pl.umap(adata, color=genes, show=False)
    save_plot("04_umap_top_genes")

    sc.pl.rank_genes_groups_dotplot(adata, n_genes=4, show=False)
    save_plot("04_dotplot")

    sc.pl.violin(adata, ["n_genes_by_counts", "pct_counts_mt"],
                 groupby="leiden", show=False)
    save_plot("04_quality_by_group")

    sc.pl.dotplot(adata, ["CCR7", "S100A4"], groupby="leiden", show=False)
    save_plot("04_naive_vs_memory")

def name_groups(adata):
    types = list(c.MARKERS)
    for cell_type in types:
        sc.tl.score_genes(adata, c.MARKERS[cell_type], score_name=cell_type)

    scores = adata.obs.groupby("leiden", observed=True)[types].mean()
    scores = (scores - scores.mean()) / scores.std()
    print(scores.round(1))

    names = scores.idxmax(axis=1)
    if names.duplicated().any():
        raise ValueError(f"Two groups got the same name:\n{names}")

    adata.obs["cell_type"] = adata.obs["leiden"].map(names).astype("category")
    sc.pl.umap(adata, color="cell_type", legend_loc="on data", show=False)
    save_plot("04_umap_cell_types")
    return adata

def plot_similarity(adata):
    sc.tl.dendrogram(adata, "cell_type", n_pcs=c.N_PCS)
    sc.pl.correlation_matrix(
        adata, "cell_type", show_correlation_numbers=True, show=False
    )
    save_plot("04_group_similarity")

if __name__ == "__main__":
    adata = sc.read_h5ad("clustering_results/03_clustered.h5ad")
    markers = find_markers(adata)
    plot_checks(adata, markers)
    adata = name_groups(adata)
    plot_similarity(adata)
    adata.write("clustering_results/04_final.h5ad")