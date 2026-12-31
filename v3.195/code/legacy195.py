"""Check the recorded minors at r <= 60 via the earlier centered recursion."""
from collections import defaultdict
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory
import os
import subprocess

here = Path(__file__).resolve().parent
run_path(str(here / "limit.py"))
from flint import nmod_mat

groups = defaultdict(list)
for h in range(3, 8):
    with (here.parent / "data" / f"cert{h}.tsv").open(encoding="ascii") as f:
        next(f)
        for line in f:
            row = list(map(int, line.split()))
            if row[5] <= 60:
                groups[row[5], h].append(row)
lines, targets = [], []
for (r, h), group in sorted(groups.items()):
    lines.append(f"{h-1} {r} {len(group)}")
    for row in group:
        lines.append(" ".join(map(str, row[:7])))
        targets.append((h, row))
with TemporaryDirectory() as folder:
    exe = Path(folder) / ("legacy.exe" if os.name == "nt" else "legacy")
    subprocess.run([os.environ.get("CXX", "g++"), "-std=c++17", "-O3",
                    str(here / "legacy195.cpp"), "-o", str(exe)], check=True)
    data = subprocess.check_output([str(exe)], input=("\n".join(lines)+"\n").encode())
total = small = 0
for (h, row), line in zip(targets, data.splitlines(), strict=True):
    values = list(map(int, line.split()))
    assert values[:7] == row[:7]
    mask = row[7]
    d = mask.bit_count()
    assert d == (2, 3, 5, 7, 11)[h-3]
    assert len(values) == 7+d*(3, 4, 9, 13, 13)[h-3]
    minor = [v for index, v in enumerate(values[7:]) if mask >> (index//d) & 1]
    assert int(nmod_mat(d,d,minor,65537).det()) == row[8] != 0
    total += 1
    small += row[5] <= 40
assert (total,small) == (1401,384)
print("Earlier centered recurrence without (24):", total, "matches at r <= 60.")
print("Of these,", small, "have r <= 40.")
