"""Enumerate a contributing H using the 48 signed orders of GST v3.102.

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
        if "H" not in walk:
            yield row, walk


def assignments(walk):
    # q is the zero of H. The cofactors are tested at a,0,1,b,q.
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
    I, J, L, N, O = (quad(x, "q") for x in "IJLNO")
    if lam*I*L != -G*J*O or K*O != G*L:
        return
    # Increasing affine signs, including a zero exactly at a mark.
    rising = [tuple(sign(2*pos[m]-i) for m in marks) for i in range(-1, 10)]
    affine = set(rising) | {tuple(-v for v in x) for x in rising}
    assert len(set(rising)) == 11 and len(affine) == 20
    v = tuple(sign(pos[m]-q) for m in marks)
    s = v
    ea, eb = (-sign(pos[m]-g)*quad("I", m)*quad("L", m) for m in "AB")
    for u, r in product(rising, repeat=2):
        if not v[1] or not u[2]:
            continue
        if r[1] != quad("L", "G")*v[1] or s[2] != quad("I", "K")*u[2]:
            continue
        if r[0] != s[0] or r[3] != s[3]:
            continue
        if r[4]*K*I != u[4]*G*N:
            continue
        c = (ea*u[0], -v[1], -s[2]*quad("L", "K"), eb*u[3])
        if not any(c+(e,) in affine for e in (-1, 0, 1)):
            continue
        d = (ea*v[0], r[1]*quad("I", "G"), u[2], eb*v[3], -u[4]*G*N*J)
        if d not in affine:
            continue
        # T = beta/v. A monic quadratic cannot take signs -,+,-.
        T = {g: -r[1]*v[1], k: -1, q: -G*J*N*lam*A*B}
        if [T[j] for j in sorted(T)] == [-1, 1, -1]:
            continue
        yield order, u, r, c, d, T[q], T[g], T[k]


def main(path):
    count = Counter()
    kept = set()
    nwords = placements = 0
    last = set()
    for row, walk in charts(path):
        nwords += 1
        for i in range(len(walk)+1):
            placements += 1
            w = walk[:i] + "q" + walk[i:]
            for order, u, r, c, d, tq, tg, tk in assignments(w):
                kept.add((row, w))
                count[order] += 1
                if order == "qAGKB":
                    assert u[4] == 1 and r[4] == -1
                elif order == "GqKBA":
                    assert w in {"LGqKBLA", "LGqKNNBLA"}
                elif order == "AGKBq":
                    assert r[4] == -1 and d[2] == -1 and d[3] == 1
                    assert "J" not in w and "N" not in w.split("q")[1]
                elif order == "AGKqB":
                    assert r[1] == -1 and r[4] == 1
                    assert c[0] == -1 and c[1] == 1
                    assert (tq, tg, tk) == (1, -1, -1)
                    last.add(w)
                else:
                    raise AssertionError(order)
    assert last == {"AGKNqNB", "AGKNqNBLL", "ALLGKNqNB", "AOOGKNqNB"}
    assert (nwords, placements, len(kept)) == (48, 384, 54)
    assert count == {"AGKBq": 38, "AGKqB": 24, "GqKBA": 4, "qAGKB": 4}
    print("H unmarked:", nwords, "words;", placements, "placements.")
    print("Affinely oriented row placements:", len(kept))
    print("Assignments by five marks:", dict(sorted(count.items())))
    print("Orders for the last case:", sorted(last))


if __name__ == "__main__":
    main(Path(argv[1]))
