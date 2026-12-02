import sys
import warnings
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from config import FIGURE_DIR, XENIUM_COMMERCIAL_DIR  # noqa: E402

import matplotlib  # noqa: E402

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402
import scanpy as sc  # noqa: E402

warnings.filterwarnings("ignore")

OBJECTS_DIR = XENIUM_COMMERCIAL_DIR / "objects"
FIGURES_DIR = FIGURE_DIR / "xenium" / "commercial"

RESOLUTIONS = [round(0.1 * i, 2) for i in range(1, 12)]
SWEEP_KEYS = [f"leiden_res{res:.2f}" for res in RESOLUTIONS]
FINAL_KEY = "leiden_res1.10"
SPATIAL_SAMPLE = "TIS05393"
HIGHLIGHT_NCOLS = 4


def save_fig(fig, stem, subdir=""):
    output_dir = FIGURES_DIR / subdir
    output_dir.mkdir(parents=True, exist_ok=True)
    # Rasterize the scatter points so the PDFs stay small; text and axes stay vector.
    for ax in fig.axes:
        for collection in ax.collections:
            collection.set_rasterized(True)
    for ext in ["png", "pdf"]:
        fig.savefig(output_dir / f"{stem}.{ext}", dpi=150, bbox_inches="tight")
    plt.close(fig)


combined = sc.read_h5ad(OBJECTS_DIR / "combined_clustered.h5ad")
samples = combined.obs["sample"].unique()

ncols = 4
nrows = (3 + len(samples) + ncols - 1) // ncols
fig, axes = plt.subplots(nrows, ncols, figsize=(6 * ncols, 6 * nrows))
axes = axes.flatten()
for i, metric in enumerate(["total_counts", "n_genes_by_counts"]):
    sc.pl.umap(combined, color=metric, ax=axes[i], size=6, show=False)
sc.pl.umap(combined, color="sample", ax=axes[2], size=6, show=False, legend_loc="lower left")
for i, sample in enumerate(samples):
    sc.pl.umap(combined, color="sample", groups=[sample], ax=axes[i + 3], size=6, show=False,
               title=sample, na_color="#d3d3d3", legend_loc=None)
for ax in axes[3 + len(samples):]:
    ax.set_visible(False)
fig.tight_layout()
save_fig(fig, "commercial_umap_qc_sample_overview")

fig = sc.pl.umap(combined, color=SWEEP_KEYS, wspace=0.05, ncols=3, legend_loc="on data",
                 legend_fontoutline=2, show=False, return_fig=True, size=6)
save_fig(fig, "commercial_umap_resolution_sweep")

for res, key in zip(RESOLUTIONS, SWEEP_KEYS):
    clusters = combined.obs[key].cat.categories.tolist()
    n_panels = len(clusters) + 1
    nrows = (n_panels + HIGHLIGHT_NCOLS - 1) // HIGHLIGHT_NCOLS
    fig, axes = plt.subplots(nrows, HIGHLIGHT_NCOLS, figsize=(5 * HIGHLIGHT_NCOLS, 5 * nrows))
    axes = axes.flatten()
    sc.pl.umap(combined, color=key, ax=axes[0], size=6, show=False, legend_loc="on data",
               title=f"res {res:.2f}: all clusters")
    for i, cluster in enumerate(clusters):
        sc.pl.umap(combined, color=key, groups=[cluster], ax=axes[i + 1], size=6, show=False,
                   title=f"res {res:.2f}: cluster {cluster}", na_color="#d3d3d3", legend_loc=None)
    for ax in axes[n_panels:]:
        ax.set_visible(False)
    fig.tight_layout()
    save_fig(fig, f"commercial_umap_cluster_highlights_res{res:.2f}", subdir="cluster_highlights")

fig = sc.pl.umap(combined, color="sample", legend_loc="right margin", show=False, return_fig=True,
                 size=6, title="", frameon=False)
save_fig(fig, "commercial_umap_samples")

fig = sc.pl.umap(combined, color=FINAL_KEY, legend_loc="on data", legend_fontoutline=2,
                 show=False, return_fig=True, size=6, title="", frameon=False)
ax = fig.axes[0]
clusters = combined.obs[FINAL_KEY].cat.categories
cluster_colors = combined.uns[f"{FINAL_KEY}_colors"]
handles = [ax.scatter([], [], color=color, s=40, label=cluster) for cluster, color in zip(clusters, cluster_colors)]
ax.legend(handles=handles, loc="center left", bbox_to_anchor=(1, 0.5), frameon=False, ncol=2)
save_fig(fig, "commercial_umap_leiden_res1.10")

ranked_names = pd.DataFrame(combined.uns[f"rank_{FINAL_KEY}"]["names"])
used_genes = set()
marker_genes = {}
for cluster in ranked_names.columns:
    cluster_genes = [gene for gene in ranked_names[cluster] if gene not in used_genes][:3]
    used_genes.update(cluster_genes)
    marker_genes[cluster] = cluster_genes

sc.tl.dendrogram(combined, groupby=FINAL_KEY)
with plt.rc_context({"font.size": 18, "font.weight": "bold"}):
    axes = sc.pl.matrixplot(combined, var_names=marker_genes, groupby=FINAL_KEY, dendrogram=True,
                            standard_scale="var", cmap="Reds", figsize=(28, 10), show=False)
    axes["color_legend_ax"].remove()
    fig = plt.gcf()
    colorbar_ax = fig.add_axes([0.86, 0.30, 0.004, 0.45])
    colorbar = fig.colorbar(axes["mainplot_ax"].collections[0], cax=colorbar_ax)
    colorbar.set_label("Scaled mean expression")
    save_fig(fig, "commercial_leiden_res1.10_deg_matrixplot")

single_tissue = combined[combined.obs["sample"] == SPATIAL_SAMPLE]
fig, ax = plt.subplots(figsize=(8, 8))
sc.pl.spatial(single_tissue, color=FINAL_KEY, spot_size=50, legend_loc="none",
              title=SPATIAL_SAMPLE, frameon=False, ax=ax, show=False)
save_fig(fig, f"commercial_spatial_leiden_res1.10_{SPATIAL_SAMPLE}", subdir="spatial")
