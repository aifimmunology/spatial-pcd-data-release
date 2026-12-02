import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from config import XENIUM_COMMERCIAL_DIR  # noqa: E402

import scanpy as sc  # noqa: E402
from spatialdata_io import xenium  # noqa: E402

OUTS_DIR = XENIUM_COMMERCIAL_DIR / "outs"
SAMPLES_DIR = XENIUM_COMMERCIAL_DIR / "samples"
OBJECTS_DIR = XENIUM_COMMERCIAL_DIR / "objects"

SAMPLES_DIR.mkdir(parents=True, exist_ok=True)
OBJECTS_DIR.mkdir(parents=True, exist_ok=True)

# TIS05397_008 is normal bone marrow (2024); the other five are multiple myeloma.
SAMPLES = ["TIS05393", "TIS04788", "TIS05392", "TIS05394", "TIS04789", "TIS05397_008"]

adatas = {}
for name in SAMPLES:
    # Only the cell table is used (counts and centroids), so skip images, boundaries,
    # labels and transcripts.
    adata = xenium(
        str(OUTS_DIR / name),
        cells_boundaries=False,
        nucleus_boundaries=False,
        cells_labels=False,
        nucleus_labels=False,
        transcripts=False,
        morphology_mip=False,
        morphology_focus=False,
        aligned_images=False,
    ).tables["table"]
    adata.obs_names_make_unique()
    adata.obs["tissue_id"] = name
    adata.write_h5ad(SAMPLES_DIR / f"{name}.h5ad")
    adatas[name] = adata

# Keeps only genes present in every sample; the dict keys become obs['sample'].
combined = sc.concat(adatas, label="sample", join="inner")
combined.obs_names_make_unique()
combined.write_h5ad(OBJECTS_DIR / "combined_raw.h5ad")
