import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from config import XENIUM_COMMERCIAL_DIR  # noqa: E402

import harmonypy as hm  # noqa: E402
import scanpy as sc  # noqa: E402

OBJECTS_DIR = XENIUM_COMMERCIAL_DIR / "objects"
SWEEP_DIR = XENIUM_COMMERCIAL_DIR / "resolution_sweep"
SWEEP_DIR.mkdir(parents=True, exist_ok=True)

N_PCS = 30
N_NEIGHBORS = 15
RESOLUTIONS = [round(0.1 * i, 2) for i in range(1, 12)]

combined = sc.read_h5ad(OBJECTS_DIR / "combined_filtered.h5ad")

sc.pp.normalize_total(combined, inplace=True)
sc.pp.log1p(combined)
# Marker tests below run on this log-normalized, unscaled copy.
combined.raw = combined
sc.pp.scale(combined, zero_center=False)
sc.pp.pca(combined, n_comps=N_PCS, random_state=0)

harmony = hm.run_harmony(combined.obsm["X_pca"], combined.obs, vars_use="sample", random_state=0)
# Z_corr is (n_pcs x n_cells) or (n_cells x n_pcs) depending on the harmonypy version.
harmony_pca = harmony.Z_corr
if harmony_pca.shape[0] != combined.n_obs:
    harmony_pca = harmony_pca.T
combined.obsm["X_pca_harmony"] = harmony_pca

sc.pp.neighbors(combined, use_rep="X_pca_harmony", n_neighbors=N_NEIGHBORS, n_pcs=N_PCS, random_state=0)
sc.tl.umap(combined, random_state=0, spread=2)

for res in RESOLUTIONS:
    key = f"leiden_res{res:.2f}"
    sc.tl.leiden(combined, flavor="igraph", n_iterations=2, directed=False,
                 resolution=res, key_added=key, random_state=0)
    sc.tl.rank_genes_groups(combined, key, method="wilcoxon", use_raw=True, key_added=f"rank_{key}")
    deg = sc.get.rank_genes_groups_df(combined, group=None, key=f"rank_{key}")
    deg.to_csv(SWEEP_DIR / f"deg_{key}.csv", index=False)

combined.write_h5ad(OBJECTS_DIR / "combined_clustered.h5ad")
