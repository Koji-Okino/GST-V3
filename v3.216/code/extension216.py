"""Cross the first excluded hook weight in Theorem 2(i) at a rational split.

Use two earlier finite routines. The split 4/5,11/5 is auxiliary.
The moment evaluation uses integer-scaled coordinates and masses.
"""
from collections import Counter
from pathlib import Path
from runpy import run_path

code = Path(__file__).resolve().parent
run_path(str(code / "limit.py"))
short = run_path(str(code / "short216.py"))
rr = run_path(str(code / "ranks216.py"))
from flint import fmpq as Q, nmod_mat


def full(k):
    prime = rr["PRIME"]
    rows = []
    parts = list(rr["partitions"](k))
    for pt in rr["grid"](3, k):
        # Scaled moments at positions pt,1,0 with masses 1,1,1,4/5,11/5.
        shift = 5*sum(pt)+4
        xs = [30*y-shift for y in (*pt, 1, 0)]
        mass = (5, 5, 5, 4, 11)
        assert sum(m*x for m, x in zip(mass, xs)) == 0
        moment = [sum(m*pow(x, i, prime) for m, x in zip(mass, xs)) % prime
                  for i in range(k+1)]
        row = []
        for lam in parts:
            v = 1
            for j in lam:
                v = (v*moment[j]) % prime
            row.append(v)
        rows.append(row)
    rank = nmod_mat(rows, prime).rank()
    phi, loss = rr["predicted"](3, 6, k, parts)
    assert rank == phi-loss
    return rank


if __name__ == "__main__":
    p, M, a, top = 3, 6, Q(4, 5), 18
    cutoff = 5+11
    assert M-p-a == Q(11, 5) and 2*M+3 == cutoff-1
    stats = Counter()
    raw, centered = short["evaluate"](p, M, a, top, stats)
    assert (raw, centered) == short["predictions"](p, M, top)
    print("Auxiliary split 4/5,11/5 at p=3 M=6, initial range ends at 15")
    print("Ideal ranks over Q through degree", top, "rows", stats["rows"])
    print("Raw", *raw)
    print("Centered", *centered)
    for k in range(cutoff, top+1):
        print("k", k, "full rank modulo", rr["PRIME"], full(k))
    print("PASS")
