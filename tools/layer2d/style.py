import runpy
from pathlib import Path

STYLE = Path(__file__).resolve().parents[2] / "Set_Claude" / "plotting.py"


def apply_style():
    runpy.run_path(str(STYLE))
