from runpy import run_path
from pathlib import Path
run_path(str(Path(__file__).resolve().with_name("field198.py")))["check"]("sample")
