"""Enumerate a contributing N using the 48 signed orders of GST v3.102.

Run with the path to the 48-row input as sole argument. All tests use
signs including zero. The input is read in the affine chart G < K.
"""
import limit
from collections import Counter
from itertools import product
from pathlib import Path
from sys import argv


def sign(n):
    return (n > 0) - (n < 0)


def charts(path):
    lines = path.read_text(encoding="ascii").splitlines()
    assert len(lines) == 48
    for row, line in enumerate(lines, 1):
        profile, word = line.split()
        assert profile == "110002122212122"
        first, last = word.upper().split("M")
        walk = last + first
        if walk.index("K") < walk.index("G"):
            walk = walk[::-1]
        assert all(walk.count(x) == 1 for x in "AGKB")
        assert all(walk.count(x) in (0, 2) for x in "FHIJLNO")
        if "N" not in walk:
            yield row, walk


def assignments(walk):
    # q is the zero of N. The other five cofactors are tested at a,0,1,b,q.
    marks = "AGKBq"
    order = "".join(x for x in walk if x in marks)
    pos = {x: order.index(x) for x in marks}
    a, g, k, b, q = (pos[x] for x in marks)

    def quad(x, y):
        return (-1)**walk[:walk.index(y)].count(x)

    for y in "AGKB":
        assert all(quad(x, y) == 1 for x in "FHJNO")
    lam = sign((g-a)*(g-b))
    assert lam == -quad("I", "G")*quad("L", "G")
    A, B, G, K = (sign(q-j) for j in (a, b, g, k))
    H, I, J, L, O = (quad(x, "q") for x in "HIJLO")
    delta = quad("I", "G")
    if lam*I*L != -G*J*O or H*I != -B*G or delta != -K*I*J:
        return
    # Increasing affine signs, including a zero exactly at a mark.
    rising = [tuple(sign(2*pos[m]-i) for m in marks) for i in range(-1, 10)]
    affine = set(rising) | {tuple(-v for v in x) for x in rising}
    assert len(set(rising)) == 11 and len(affine) == 20
    r = tuple(sign(pos[m]-q) for m in marks)
    d = tuple(delta*x for x in r)
    ea, eb = (-sign(pos[m]-g)*quad("I", m)*quad("L", m) for m in "AB")
    for u, v, s in product(rising, repeat=3):
        if not v[1] or not u[2]:
            continue
        if r[1] != quad("L", "G")*v[1] or s[2] != quad("I", "K")*u[2]:
            continue
        if r[0] != s[0] or r[3] != s[3]:
            continue
        if d != (ea*v[0], r[1]*delta, u[2], eb*v[3], 0):
            continue
        if s[4]*G*L != v[4]*K*O:
            continue
        c = (ea*u[0], -v[1], -s[2]*quad("L", "K"), eb*u[3], -v[4]*K*O*H)
        if c not in affine:
            continue
        # B_N = beta/r is monic quadratic. Its nonzero signs at 0,1,q
        # cannot appear in the order -,+,- on the real affine line.
        bn = {g: -1, k: -s[2]*r[2], q: H*K*O*lam*A*B}
        if [bn[j] for j in sorted(bn)] == [-1, 1, -1]:
            continue
        yield order, u, v, s, bn[q], bn[g], bn[k]


def main(path):
    count = Counter()
    kept = set()
    nwords = placements = 0
    for row, walk in charts(path):
        nwords += 1
        for i in range(len(walk)+1):
            placements += 1
            w = walk[:i] + "q" + walk[i:]
            for order, u, v, s, bq, bg, bk in assignments(w):
                count[order] += 1
                kept.add((row, w))
                if order == "AGqKB":
                    assert u[0] == 1 and v[3] == -1 and s[2] == 1
                    # r-s < 1, v-u < a-b, impossible by (23).
                else:
                    assert w == "LAIqBLGKI"
                    assert s[0] == -1 and s[4] == 1
                    assert (bq, bg, bk) == (1, -1, -1)
    assert (nwords, placements, len(kept)) == (34, 266, 28)
    assert count == {"AGqKB": 78, "AqBGK": 2}
    assert {i for i, w in kept if w == "LAIqBLGKI"} == {11, 26}
    print("N unmarked:", nwords, "words;", placements, "placements.")
    print("Affinely oriented row placements:", len(kept))
    print("Assignments by five marks:", dict(sorted(count.items())))
    print("After the slope test:", sorted(x for x in kept if x[1] == "LAIqBLGKI"))


if __name__ == "__main__":
    main(Path(argv[1]))
