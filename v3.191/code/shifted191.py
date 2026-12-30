"""Rebuild the mixed matrices by the shifted recurrence in [1, (5)]."""
import os
from pathlib import Path
from runpy import run_path
import subprocess
from tempfile import TemporaryDirectory

here = Path(__file__).resolve().parent
run_path(str(here / 'limit.py'))
with TemporaryDirectory() as tmp:
    exe = Path(tmp) / ('shifted.exe' if os.name == 'nt' else 'shifted')
    subprocess.run([os.environ.get('CXX', 'g++'), '-O3', '-std=c++17',
                    str(here / 'shifted191.cpp'), '-o', str(exe)], check=True)
    jobs = (here.parent / 'results' / 'sweep191.log').read_bytes()
    output = subprocess.check_output([str(exe)], input=jobs)
    print(output.decode('ascii').strip())
