from pathlib import Path

REPO_DIR = Path(__file__).resolve().parent
DATA_DIR = REPO_DIR / "data"
FIGURE_DIR = REPO_DIR / "figures"

TISSDISS_DIR = DATA_DIR / "tissdiss"
VISIUM_DIR = DATA_DIR / "visium"
XENIUM_COMMERCIAL_DIR = DATA_DIR / "xenium" / "commercial"
XENIUM_FH1_DIR = DATA_DIR / "xenium" / "fh1_pretreatment"
LABELS_DIR = DATA_DIR / "labels"
