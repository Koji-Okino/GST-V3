"""Repeat only the complementary-weight test over a different prime."""
from pathlib import Path
from runpy import run_path
here=Path(__file__).resolve().parent
run_path(str(here/'limit.py'))
run_path(str(here/'moments193.py'))['check'](65521)
