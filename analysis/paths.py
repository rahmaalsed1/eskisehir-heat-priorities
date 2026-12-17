"""Central paths for the Eskisehir heat study. All scripts import from here."""
from pathlib import Path

STUDY = Path(__file__).resolve().parents[1]          # repository root
SRC = STUDY / "lib"                                  # TOPSIS and weighting engines

DATA_ORIG = STUDY / "data" / "original_pipeline"    # outputs of the original URBLYS run (Nov 2026)
GEE = STUDY / "data" / "gee_exports"                 # CSV exports of gee/02 and gee/03
R1 = STUDY / "results" / "01_hazard_topsis"
R2 = STUDY / "results" / "02_method_comparison"
R3 = STUDY / "results" / "03_temporal_exposure_risk"
GIS = STUDY / "results" / "gis"
FIGS = STUDY / "figures" / "output"

BASE = R1 / "URBLYS_Extended_Analysis_500m.csv"      # 1,149 cells, hazard model (2 criteria)
CELLS_FULL = R3 / "URBLYS_revision_cells_full.csv"   # 1,149 cells, all revision variables

for p in (R1, R2, R3, GIS, FIGS):
    p.mkdir(parents=True, exist_ok=True)
