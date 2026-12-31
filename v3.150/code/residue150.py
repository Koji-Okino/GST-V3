"""Supplementary residue calculation for the finite lists."""

import limit
from functools import reduce
from flint import nmod_poly, nmod_mat
from singleton150 import finite, rows, gcd


def rank(m, Z, p):
    K, n = nmod_mat([[int(x(*Z)) % p for x in r] for r in m], p).nullspace()
    assert n == 1
    z = [int(K[j, 0]) for j in range(18)]
    T, M, L = [nmod_poly(t, p) for t in (z[:6], z[6:16], z[16:])]
    B0 = T * T - 4 * M * L
    assert B0 and B0.gcd(B0.derivative()).degree() + max(0, 9 - B0.degree()) < 4
    # Direct check of (63) in addition to the derivative gcd.
    x = nmod_poly([0, 1], p)
    bx = B0.derivative()
    by = 10 * B0 - x * bx
    columns = [x**i * b for b in (bx, by) for i in range(6)]
    gradient = nmod_mat([[int(c[j]) for c in columns] for j in range(15)], p)
    assert gradient.rank() == 12


def univ(g, i, Z, p):
    data = [0] * (max(0, g.degrees()[i]) + 1)
    for t, c0 in g.terms():
        z = int(c0)
        for j in range(3):
            if i != j:
                z = z * pow(Z[j], t[j], p) % p
        data[t[i]] += z
    return nmod_poly(data, p)


from collections import Counter

counts = Counter()
for i, q, F, G, a, f in finite():
    for p in (1009, 1013):
        if not int(f.leading_coefficient()) % p or not int(a.leading_coefficient()) % p:
            continue
        t = univ(f, 1, (0, 0, 0), p).roots()
        if not t:
            continue
        x = min(int(z) for z, r in t)
        g = reduce(gcd, [univ(h, 2, (0, x, 0), p) for h in [a] + G])
        if len(g.roots()) != g.degree():
            continue
        ys = sorted(int(y) for y, _ in g.roots())
        if ys:
            assert q[5] == ("01", "01")
            m = rows(q)
            assert all(h.degrees()[0] <= 0 for r in m for h in r)
            for y in ys:
                rank(m, (0, x, y), p)
        counts[len(ys)] += 1
        print("List", i, "p", p, "u", x, "roots of v-gcd", ys)
        break
    else:
        raise AssertionError(i)
assert counts == {0: 17, 1: 5, 2: 2}
print("17 empty residues, nine points with linear rank 17 and gradient rank 12.")
print("All nine direct gradient ranks agree with the derivative gcd test.")
