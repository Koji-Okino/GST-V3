"""Exact identities and finite checks for the general degree gap.

The arguments about real cyclic order, conics and local orders are in the
paper. Here all labels are numbered from 0, and all pairs are unordered.
"""
import limit
from itertools import combinations, combinations_with_replacement, product

import sympy as s


labels = tuple(range(5))
edges = tuple(combinations(labels, 2))
splits = tuple((i,) for i in labels) + edges


def within(e, split):
    """Exponent of the split factor in the prescribed part of a difference."""
    i, j = e
    return int((i in split) == (j in split))


# The triangle parity condition is necessary for every triple of labels.
triangles = [tuple(combinations(t, 2)) for t in combinations(labels, 3)]
assert all(sum(within(e, u) for e in t) in (1, 3) for t in triangles for u in splits)
by_parity = [set(), set()]
for bits in product(range(2), repeat=10):
    odd = {e for e, bit in zip(edges, bits) if bit}
    residues = {sum(e in odd for e in t) % 2 for t in triangles}
    if len(residues) == 1:
        by_parity[residues.pop()].add(frozenset(odd))
cuts = {
    frozenset((i, j) for i, j in edges if b[i] != b[j])
    for b in product(range(2), repeat=5)
}
assert by_parity == [cuts, {frozenset(edges) - c for c in cuts}]
assert len(cuts) == 16 and min(map(len, by_parity[1])) == 4
print("Triangle parity: 16 cuts, 16 complements, minimum odd-case size 4.")

# Solve the ten degree equations when all differences are saturated.
a = s.symbols("a0:5")
A, k = sum(a), s.Symbol("k")
n = 4*k - A
w = {(i, j): k - a[i] - a[j] for i, j in edges}
M = s.Matrix([[within(e, u) for u in edges] for e in edges])
assert M.det() == 128
for e in edges:
    single = sum(a[i] for i in labels if i not in e)
    assert s.expand(single + sum(within(e, u)*w[u] for u in edges) - n) == 0
assert s.expand(sum(w.values()) - (10*k - 4*A)) == 0
assert s.expand(2*n - sum(w.values()) - 2*(A-k)) == 0

# Cancel the common factor in each four-label Pluecker relation.
for m in labels:
    i, j, h, l = (r for r in labels if r != m)
    matchings = (((i, j), (h, l)), ((i, h), (j, l)), ((i, l), (j, h)))
    for pair in matchings:
        for u in splits:
            common = (1 + int(m in u)) if len(u) == 1 else int(m in u)
            assert sum(within(e, u) for e in pair) == common + 2*int(u in pair)
        assert s.expand(sum(w[e] for e in pair) - (2*k-A+a[m])) == 0
print("Saturation: determinant 128, all 5 x 3 products and 15 split exponents.")

# For a positive-degree conic parametrization each 2k-A+a_m is even.
# For zero degree the same congruence holds. Nonadjacent pairs in a fixed
# cyclic order have no real roots. Use one order up to relabelling.
diagonals = {(i, j) for i, j in edges if j-i in (2, 3)}
parities = set()
for v in product(range(2), repeat=5):
    for r in (0, 1):
        if any((2*r - sum(v) + x) % 2 for x in v):
            continue
        if any((r - v[i] - v[j]) % 2 for i, j in diagonals):
            continue
        parities.add((r, v))
assert parities == {(0, (0,)*5), (0, (1,)*5)}
assert all(v == (0,)*5 for r, v in parities if r == sum(v) % 2)
print("Saturation forces even k. At k=A every singleton and pair weight is even.")

# One representative suffices for each identity by relabelling.
z = s.symbols("z0:5")
Y = [x-sum(z)/5 for x in z]
K = (7*sum(x**2 for x in Y)**2-30*sum(x**4 for x in Y))/24


def q(e):
    return sum((z[i]-z[j])**2 * (1-3*int(i not in e and j not in e))
               for i, j in edges)/6


def at(poly, split):
    return poly.subs({x: int(i in split) for i, x in enumerate(z)})


e = (3, 4)
Q = q(e)
assert all(at(Q, u) == int(u == e) for u in edges)
assert all(at(K, (i,)) == -s.Rational(1, 3) for i in labels)
assert all(3*at(Q, (i,)) == 3*int(i in e)-1 for i in labels)
assert s.expand(q((0, 3))-q((0, 4))-(z[4]-z[3])*(z[1]+z[2]-z[3]-z[4])) == 0
S = [(z[i]-z[3])*(z[i]-z[4]) for i in range(3)]
heron = 2*sum(x**2 for x in S)-sum(S)**2
assert s.expand(heron + 4*K + 3*Q**2) == 0
for u in splits:
    forced = min(sum(within((i, j), u) for j in e) for i in range(3))
    assert forced == int(len(set(u).intersection(e)) == 1)

# At a singleton normalize the exceptional value to 1 and the other four
# to t times u_j. This computes the coefficient in the transverse variable.
t = s.Symbol("t")
u = s.symbols("u0:4")
mean = sum(u)/4
terms = [2*sum((x-mean)**2 for x in u)-8*(y-mean)**2 for y in u]
assert s.expand(sum(terms)) == 0
ht = s.expand(heron.subs(dict(zip(z, [t*x for x in u]+[1]))))
assert ht.coeff(t, 0) == ht.coeff(t, 1) == 0
assert s.expand(ht.coeff(t, 2)-terms[3]) == 0
print("Heron identity, split factors, singleton values and transverse terms verified.")

# Sort singleton degrees only. Keep all sign choices on these fixed labels.
small = {}
for total in (2, 4, 6, 8, 10):
    profiles = {}
    for v in combinations_with_replacement(range(0, total+1, 2), 5):
        if sum(v) != total or any(2*(v[i]+v[j]) > total for i, j in edges):
            continue
        choices = []
        for plus in product(*(range(x+1) for x in v)):
            minus = tuple(x-y for x, y in zip(v, plus))
            if all(2*(u[i]+u[j]) <= total-v[i]-v[j]
                   for i, j in edges for u in (plus, minus)):
                choices.append(plus)
        profiles[v] = choices
    small[3*total] = profiles
    print("n =", 3*total, "profiles before Gram test, with sign counts:",
          {v: len(c) for v, c in profiles.items()})
assert all(not small[n0] for n0 in (6, 12, 18))
assert small[24] == {(0, 2, 2, 2, 2): [(0, 1, 1, 1, 1)]}
assert list(small[30]) == [(2,)*5]
signs = small[30][(2,)*5]
assert len(signs) == 31 and min(v.count(1) for v in signs) == 3

# Discriminant pairing on normalized quadratics with real roots p,m and r,h.
p, m, r, h = s.symbols("p m r h")
chi = (r-p)*(h-m)/((r-m)*(h-p))
inner = ((p+m)*(r+h)-2*(p*m+r*h))/((p-m)*(r-h))
assert s.cancel(inner-(1+chi)/(1-chi)) == 0
for value in (-s.sqrt(3), s.sqrt(3)):
    assert s.simplify((1+value)/(1-value)+2+value) == 0
assert 4**2 % 13 == 3
entries = tuple((-2+d) % 13 for d in (-4, 4))
residues = set()
for values in product(entries, repeat=6):
    G = s.eye(4)
    for (i, j), x in zip(combinations(range(4), 2), values):
        G[i, j] = G[j, i] = x
    residues.add(int(G.det()) % 13)
assert residues == {1, 3, 4, 6, 8, 9, 12}
print("n = 24: 64 Gram determinants modulo 13, residues", sorted(residues))
