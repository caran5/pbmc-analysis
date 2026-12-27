import matplotlib.pyplot as plt

def save_plot(name):
    plt.savefig(f"clustering_results/{name}.png", dpi=150, bbox_inches="tight")
    plt.close("all")