"""Full shifted-basis calculation. Check the canonical LF transcript."""
from hashlib import sha256
import os
from pathlib import Path
from runpy import run_path
import subprocess
from tempfile import TemporaryDirectory

here = Path(__file__).resolve().parent
run_path(str(here / "limit.py"))
with TemporaryDirectory() as tmp:
    exe = Path(tmp) / ("shift.exe" if os.name == "nt" else "shift")
    subprocess.run([os.environ.get("CXX", "g++"), "-std=c++17", "-O3",
                    str(here/"shift200.cpp"), "-o", str(exe)], check=True)
    h = sha256()
    length = 0
    with subprocess.Popen([str(exe)], stdout=subprocess.PIPE) as proc:
        for line in proc.stdout:
            h.update(line.replace(b"\r\n", b"\n"))
            length += 1
        assert proc.wait() == 0
    assert length == 241439
    assert h.hexdigest() == "0c27e4fe0d393532d26c1760ec5c8fbac3c466fc8301b60e743ac1246078f8e1"
    print("Shifted factors and scalar residues", length, 5299276)
    print("Full transcript SHA-256:", h.hexdigest())
