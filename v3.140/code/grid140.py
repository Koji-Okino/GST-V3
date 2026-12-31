"""Full tensor-grid check of (39) and a Taylor coefficient test for (52).

Usage: python -B code/grid140.py PATH_TO_COMPILED_GRID140
The companion program is compiled from code/grid140.cpp. See README.md.
"""

import limit
from schur140 import base, B, monomials, degree9, rows, INF
from flint import nmod_mat, fmpz
from pathlib import Path
from math import comb
from array import array
import json, subprocess, sys

if len(sys.argv) != 2:
    raise SystemExit("Usage: python -B code/grid140.py PATH_TO_COMPILED_GRID140")
program = Path(sys.argv[1]).resolve(strict=True)
root = Path(__file__).resolve().parents[1]
p = 998244353
assert fmpz(p).is_prime()
polys = array("I", [0]) * (23 * 23 * 26 * 55)
slots = array("I")
bound_u = bound_v = 0
for h, P in enumerate(base()):
    deg = 0
    for (e0, e1, k, l, i, j), z in P.terms():
        assert e0 == e1 == 0
        k, l, i, j = map(int, (k, l, i, j))
        assert k < 23 and l < 23
        deg = max(i + j, deg)
        polys[((k * 23 + l) * 26 + h) * 55 + degree9[i, j]] = int(z % p)
    for a, b in monomials(9 - deg):
        bound_u += int(P.degrees()[2])
        bound_v += int(P.degrees()[3])
        for i, j in monomials(9):
            slots.append(
                55 * h + degree9[i - a, j - b] if i >= a and j >= b else 55 * 26
            )
assert h == 25 and len(slots) == 55 * 55
# Use only raw row degree sums. This does not depend on GST 3.139 degree bounds.
assert (bound_u, bound_v) == (857, 852)
us = array("I", range(1001, 1859))
vs = array("I", range(2001, 2854))


def powergrid(xs, n):
    return nmod_mat([[pow(x, i, p) for i in range(n)] for x in xs], p)


raw = json.loads((root / "data/F139.json").read_bytes())
assert len(raw) == 323 and all(len(r) == 327 for r in raw)
assert all(type(z) == int and 0 <= z < p for r in raw for z in r)
M = nmod_mat(raw, p)
assert tuple(B.degrees()[2:4]) == (58, 56) and B.content() % p != 0
assert len(us) == bound_u + 1 and len(vs) == bound_v + 1
assert 322 + 58 <= bound_u and 326 + 56 <= bound_v
T = nmod_mat(59, 57, p)
for (_, _, i, j, _, _), z in B.terms():
    T[int(i), int(j)] = int(z % p)
f = powergrid(us, 323) * M * powergrid(vs, 327).transpose()
b = powergrid(us, 59) * T * powergrid(vs, 57).transpose()
expected = array(
    "I", (int(x * y) for x, y in zip(f.entries(), b.entries(), strict=True))
)

assert polys.itemsize == 4 and len(expected) == len(us) * len(vs)
stream = b"".join(a.tobytes() for a in (polys, slots, us, vs, expected))
count = subprocess.check_output([str(program)], input=stream)
assert int(count) == len(us) * len(vs)
print("Raw degree sums", bound_u, bound_v)
print(
    "D0 = B F modulo",
    p,
    "on a grid of",
    len(us),
    "by",
    len(vs),
    "points.",
    int(count),
    "matches.",
)
print("Coefficients checked", M.nrows() * M.ncols())


# A leading nonzero coefficient mod p bounds the order from above in
# characteristic zero. For the lower bound use the integer computations.
def chart(a, n):
    if a == INF:
        return nmod_mat(
            [[int(n == k + j) for j in range(n + 1)] for k in range(n + 1)], p
        )
    return nmod_mat(
        [
            [comb(j, k) * pow(a, j - k, p) % p if j >= k else 0 for j in range(n + 1)]
            for k in range(n + 1)
        ],
        p,
    )


S = [0, 1, -1, INF]
left = {a: chart(a, 322) * M for a in S}
right = {b: chart(b, 326).transpose() for b in S}
lines = 0
print("Local charts: a b m and one nonzero coefficient (i,j,c) of degree m.")
for a, b, _, _, _, _, m in rows:
    G = left[a] * right[b]
    assert all(not G[i, n - i] for n in range(m) for i in range(n + 1))
    leading = [(i, m - i, int(G[i, m - i])) for i in range(m + 1) if G[i, m - i]]
    assert leading
    print(a, b, m, leading[0])
    for c in range(3, m + 3):
        assert sum(v * pow(c, j, p) for i, j, v in leading) % p
        lines += 1
assert lines == 355
print("Nonzero leading terms on all", lines, "lines.")
