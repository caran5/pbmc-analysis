TAR_FILE = "../data/pbmc3k_filtered_gene_bc_matrices.tar.gz"   # use your file's real name
EXTRACT_DIR = "extracted_matrix"
DATA = "extracted_matrix/filtered_gene_bc_matrices/hg19"
MIN_GENES, MAX_GENES, MAX_MT = 200, 2500, 5
N_TOP_GENES = 2000
N_PCS, N_NEIGHBORS, RESOLUTION = 10, 15, 0.5
SEED = 0
CELL_TYPES = {
    "0": "CD8 T", "1": "B", "2": "CD4 memory T", "3": "CD14 monocytes",
    "4": "NK", "5": "FCGR3A monocytes", "6": "CD4 naive T", "7": "Platelets",
}
MARKERS = {
    "CD4 naive T": ["CCR7", "SELL", "LEF1", "TCF7"],
    "CD4 memory T": ["IL7R", "IL32", "LTB"],
    "CD8 T": ["CD8A", "CD8B", "CD3D"],
    "NK": ["GNLY", "GZMB", "NCAM1"],
    "B": ["CD79A", "CD79B", "MS4A1"],
    "CD14 monocytes": ["CD14", "S100A8", "S100A9"],
    "FCGR3A monocytes": ["FCGR3A", "MS4A7", "LST1"],
    "Platelets": ["PF4", "PPBP", "GNG11"],
}