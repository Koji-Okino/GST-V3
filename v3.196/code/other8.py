"""Reconstruct the second column of determinants with another derivation."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name('rank8.py')))['verify'](other=True)
