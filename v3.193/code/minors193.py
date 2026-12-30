"""Reconstruct all selected seven-row determinants in the proof prime."""
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory
from collections import Counter
import os
import subprocess

here = Path(__file__).resolve().parent
run_path(str(here / "limit.py"))
src = (here.parent / "results" / "moments193.log").read_bytes()
rows = [tuple(map(int, line.split())) for line in src.splitlines()[2:-1]]
assert len(rows) == len({x[:3] for x in rows}) == 554
assert all(len(x) == 17 and (x[3]+1)*(x[4]+1) == x[6] for x in rows)
counts = Counter(x[5] for x in rows)
assert set(counts) == set(range(81, 98))
with TemporaryDirectory() as tmp:
    exe = Path(tmp) / ("minors.exe" if os.name == "nt" else "minors")
    subprocess.run([os.environ.get("CXX", "g++"), "-std=c++17", "-O3",
                    str(here / "minors193.cpp"), "-o", str(exe)], check=True)
    out = subprocess.check_output([str(exe)], input=src).decode("ascii").splitlines()
assert out[-1] == "Matched all 554 minors modulo 65537."
for r, line in zip(sorted(counts), out[:-1], strict=True):
    assert line.startswith(f"r={r} cases={counts[r]} distinct moments=") and line.endswith(" OK")
print(*out, sep="\n")
