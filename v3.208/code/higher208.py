from pathlib import Path
from runpy import run_path
verify=run_path(str(Path(__file__).with_name("determinants.py")))["verify"]
verify([(4, 5), (4, 6), (5, 5)])
