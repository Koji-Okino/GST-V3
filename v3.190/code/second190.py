"""Repeat with a second prime pair and different recurrence orders."""
from runpy import run_path
from pathlib import Path
run_path(str(Path(__file__).resolve().with_name('fifth190.py')))['main'](True)
