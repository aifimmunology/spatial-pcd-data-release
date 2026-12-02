import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from config import XENIUM_COMMERCIAL_DIR  # noqa: E402

import scanpy as sc  # noqa: E402

OBJECTS_DIR = XENIUM_COMMERCIAL_DIR / "objects"

# Same fixed cutoffs as the FH1 pre-treatment cohort.
MIN_COUNTS = 15
MIN_GENES = 10

combined = sc.read_h5ad(OBJECTS_DIR / "combined_raw.h5ad")

sc.pp.calculate_qc_metrics(combined, percent_top=None, inplace=True)

sc.pp.filter_cells(combined, min_counts=MIN_COUNTS)
sc.pp.filter_cells(combined, min_genes=MIN_GENES)

# normalize_total in 03 overwrites .X, so keep the raw integer counts.
combined.layers["counts"] = combined.X.copy()

combined.write_h5ad(OBJECTS_DIR / "combined_filtered.h5ad")
