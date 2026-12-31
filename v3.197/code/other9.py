"""Check the second determinant column with the alternative reduction."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name('rank9.py')))['verify'](other=True)
