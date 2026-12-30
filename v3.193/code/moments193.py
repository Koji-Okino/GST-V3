"""Certify every remaining sixth-coefficient case with r <= 97."""
from pathlib import Path
from runpy import run_path
from math import gcd
import os
import subprocess
import tempfile

here = Path(__file__).resolve().parent
run_path(str(here / "limit.py"))
from flint import fmpz_mat


def sample():
    lines = (here.parent / "data" / "terminal192.tsv").read_text(encoding="ascii").splitlines()
    assert lines[0].split() == ["e", "m", "q", "i", "j", "r", "k"]
    eligible = []
    for line in lines[1:]:
        e, m, q, i, j, r, k = map(int, line.split())
        if q <= 30 or e >= 35 or (m >= 35 and e >= 15 and j >= 7):
            continue
        if m >= 5 + i*(j+1)*(j+2) + 2*j:
            continue
        if e >= max(j, 5) + 2*i*j + 2 and m >= 5 + j*(i+1)*(i+2) + 2*i:
            continue
        assert m > e >= 7 and gcd(e, m) == 1 and q > m
        assert r == i*e+j*m == e*m-e-m-q and k == (i+1)*(j+1)
        eligible.append((e, m, q, i, j, r, k))
    assert len(eligible) == len(set(eligible)) == 37899
    assert sum(t[6] == 8 for t in eligible) == 42
    assert all(t[6] > 8 or t[5] <= 97 for t in eligible)
    selected = sorted((t for t in eligible if t[5] <= 97), key=lambda t: (t[5], t))
    assert len(selected) == 554 and min(t[5] for t in selected) == 81
    return selected


def check(prime):
    selected = sample()
    data = "".join(" ".join(map(str, t)) + "\n" for t in selected)
    assert prime in (65537,65521)
    with tempfile.TemporaryDirectory() as folder:
        exe = Path(folder) / ("moments.exe" if os.name == "nt" else "moments")
        subprocess.run([os.environ.get("CXX", "g++"), "-std=c++17", "-O3",
                        f"-DPRIME={prime}", str(here / "moments193.cpp"),
                        "-o", str(exe)], check=True)
        raw = subprocess.check_output([str(exe)], input=data.encode("ascii"))
    *cases, stats = raw.decode("ascii").splitlines()
    assert stats == "542163 13804137"
    print("Prime", prime, "moments and operations", stats)
    print("e m q i j r k rows rank determinant row_indices_from_one")
    for target, line in zip(selected, cases, strict=True):
        values = list(map(int, line.split()))
        assert tuple(values[:7]) == target
        count, det = values[7:9]
        rows = values[9:16]
        entries = values[16:]
        assert count == (12 if target[5] % 2 else 14)
        assert len(rows) == 7 and rows == sorted(set(rows))
        assert rows[0] >= 1 and rows[-1] <= count
        assert len(entries) == 49 and all(0 <= x < prime for x in entries)
        assert 0 < det < prime and int(fmpz_mat(7, 7, entries).det()) % prime == det
        print(*target, count, 7, det, *rows)
    print("Full rank", len(cases), "including", sum(t[-1] == 8 for t in selected), "at k=8")


if __name__ == "__main__":
    check(65537)
