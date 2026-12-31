"""Replay the supplementary derivation in CROSSCHECK.md with both primes."""
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory
from math import isqrt
import os
import subprocess

here = Path(__file__).resolve().parent
run_path(str(here / "limit.py"))
with TemporaryDirectory() as folder:
    exe = Path(folder) / ("cross195.exe" if os.name == "nt" else "cross195")
    subprocess.run([os.environ.get("CXX", "g++"), "-std=c++17", "-O3",
                    str(here / "cross195.cpp"), "-o", str(exe)], check=True)
    for p in (65537, 1000000007):
        assert all(p % i for i in range(2, isqrt(p) + 1))
        subprocess.run([str(exe), str(p)], check=True, cwd=here.parent)
