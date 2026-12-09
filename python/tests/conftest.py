import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")  # headless: never open windows during tests

PYTHON_DIR = Path(__file__).resolve().parents[1]
for p in (PYTHON_DIR, PYTHON_DIR / "plots"):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))
