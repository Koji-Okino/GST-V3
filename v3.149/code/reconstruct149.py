"""Independent construction of the 143 singleton systems from choices149.jsonl.

This check builds the local equations as homogeneous polynomial functionals,
selects a fixed square interpolation block, and eliminates its columns by
fraction-free elimination, starting at infinity when possible. No use of
the original matrix or elimination code is needed. Pairwise resultants
are computed without the multivariate resultant routine.
"""

import limit
from hashlib import sha256
from collections import Counter
from functools import reduce, lru_cache
from itertools import permutations, combinations
from pathlib import Path
import json
from flint import fmpz_mpoly_ctx, fmpz_poly

HERE = Path(__file__).resolve().parent
PATH = HERE.parent / "data" / "choices149.jsonl"


def lists():
    # The integers 4,2,1,7,6,3,5 stand for the triples in (29).
    out = Counter()
    for rec in map(json.loads, PATH.read_text(encoding="ascii").splitlines()):
        if len(rec["center"]) != 1 or len(rec["marks"]) != 7:
            continue
        assert sum(m[1] for m in rec["marks"]) == 9
        forms = []
        for perm in permutations(range(4)):
            rep = {}
            for coord, mult, h0, h1, sums in rec["marks"]:
                x, y, z, last = [(*coord, 0)[i] for i in perm]
                n = 4 * x + 2 * y + z
                if last:
                    n, h0, h1, sums = 7 - n, h1, h0, [2 - j for j in sums]
                slots = [["00", "01", "11"][j] for j in sums]
                h0 -= sum(2 - j for j in sums)
                h1 -= sum(sums)
                assert min(h0, h1) >= 0
                slots += ["0"] * h0 + ["1"] * h1
                assert len(slots) == mult
                rep[n] = tuple(sorted(slots))
            if len(rep[6]) == 1:
                forms.append(tuple(rep[k] for k in [4, 2, 1, 7, 6, 3, 5]))
        key = min(forms)
        assert [len(r) for r in key] == [1] * 5 + [2, 2]
        assert sum(len(x) for r in key for x in r) == 17
        out[key] += 1
    assert len(out) == 143 and sum(out.values()) == 176
    return out


C = fmpz_mpoly_ctx.get(("u", "v"))
u, v = C.gens()
O, I = C.constant(0), C.constant(1)
D = 2 * (1 - u - v)
w = 1 - 2 * (u**2 + v**2)
a = 2 * v * (w - D * v)
b = 2 * u * (w - D * u)
x = [O, D, a, b, None, D * u, w - D * u, D * v, w - D * v]
marks = [4, 2, 1, 7, 6, 3, 3, 5, 5]


def zvalue(i):
    # Value and local derivative of each coordinate quartic, via dual numbers.
    X, Y, dX, dY = (I, O, O, I) if x[i] is None else (x[i], I, I, O)

    def product(*roots):
        value, diff = I, O
        for r in roots:
            value, diff = (X - r * Y) * value, (X - r * Y) * diff + (
                dX - r * dY
            ) * value
        return value, diff

    def add(f, g, s=1):
        return tuple(A + s * B for A, B in zip(f, g))

    A = add(product(D, a, O, a), product(D, a, D, b))
    B = add(product(O, a, D, a), product(O, a, O, b))
    Z = add(product(O, D, a, a), product(O, D, b, b), -1)
    coords = A, B, Z
    value, derivative = coords[3 - marks[i].bit_length()]
    assert value and all(
        p[0] == (value if marks[i] & j else O) for p, j in zip(coords, (4, 2, 1))
    )
    return value, derivative


zz = [zvalue(i) for i in range(9)]


def quotient(f, g):
    q, r = divmod(f, g)
    assert not r
    return q


def gcd(A, B):
    return A.gcd(B)


def radical(polys):
    units = I
    for g in polys:
        assert g
        # Compute the square-free part by both partials.
        sq = quotient(g, gcd(g, gcd(g.derivative(0), g.derivative(1))))
        units *= quotient(sq, gcd(sq, units))
    return units


initial = radical(
    [t[0] for t in zz]
    + [
        x[i] - x[j]
        for i, j in combinations(range(9), 2)
        if 4 not in (i, j) and marks[i] != marks[j]
    ]
)
for i in [5, 7]:
    assert gcd(initial, x[i] - x[i + 1]).is_constant()


def strip(f, units):
    if not f:
        return f
    while True:
        t = gcd(f, units)
        if t.is_constant():
            return f // f.content()
        f = quotient(f, t)


@lru_cache(None)
def point(i, h, kind, mode="value"):
    # Rows in the order T_5,...,T_0,M_9,...,M_0,L_0,L_1.
    z, dz = zz[i]
    if mode != "full":
        dz = O
    if kind == "R":
        parts = ((5, I, O), (9, O, O), (1, -h * z, -h * dz))
    else:
        parts = ((5, -h * z, -h * dz), (9, I, O), (1, (h * z) ** 2, 2 * h * h * z * dz))
    row = []
    for d, f, df in parts:
        for j in (range(2) if d == 1 else range(d, -1, -1)):
            # Local monomial and derivative in the respective chart.
            t, k = (O, d - j) if i == 4 else (x[i], j)
            val = f * t**k
            if mode != "value":
                val = df * t**k + (k * f * t ** (k - 1) if k else O)
            row.append(val)
    return row


def divided(i, j, h, kind, extra=None):
    delta = x[i] - x[j]
    lhs, rhs = point(i, h, kind), point(j, h, kind)
    row = [quotient(r - s, delta) for r, s in zip(lhs, rhs)]
    if extra is not None:
        row = [quotient(r - s, delta) for r, s in zip(row, extra)]
    return row


def matrix(key):
    R, M, E = [], [], []
    units = initial

    def append(i, entry):
        h = int(entry[0])
        M.append(point(i, h, "N"))
        if len(entry) == 2:
            R.append(point(i, sum(map(int, entry)), "R"))
            if entry[0] == entry[1]:
                E.append(point(i, h, "N", "fixed"))

    for i in range(5):
        append(i, key[i][0])
    for (s, t), i in zip(key[5:], [5, 7]):
        j = i + 1
        if len(s) == len(t) == 2 and s == t:
            assert s == "01"
            append(i, s)
            M.append(divided(j, i, 0, "N"))
            R.append(divided(j, i, 1, "R"))
        elif len(s) + len(t) == 3 and (s in t or t in s):
            # Arrange single at i, pair at j.
            if len(t) == 1:
                i, j, s, t = j, i, t, s
            h = int(s)
            R.append(point(j, sum(map(int, t)), "R"))
            M.append(point(j, h, "N"))
            if t == "01":
                M.append(divided(i, j, h, "N"))
            else:
                dp = point(j, h, "N", "full")
                M.append(dp)
                E.append(divided(i, j, h, "N", dp))
        else:
            units *= x[i] - x[j]
            if len(t) == 1:
                i, j, s, t = j, i, t, s
            append(i, s)
            append(j, t)
    assert len(R) == 8 and len(M) == 9
    return R, M, E, units


def condensed(A, units):
    # Eliminate the last rows against the fixed invertible leading block.
    # Every row operation scales by a unit on the indicated open set.
    n = len(A[0]) - 2
    # If present, the row at infinity determines the highest term first.
    cols = list(range(5, -1, -1))
    if any(row[0] and not any(row[1:6]) for row in A[:6]):
        cols = [0] + cols[:5]
    if n == 16:
        cols += [6] + list(range(15, 6, -1))
    assert sorted(cols) == list(range(n))
    A = [[row[j] for j in cols] + row[-2:] for row in A]
    for k in range(n):
        j = min((i for i in range(k, n) if A[i][k]), key=lambda i: len(A[i][k]))
        A[k], A[j] = A[j], A[k]
        pivot = A[k][k]
        assert strip(pivot, units).is_constant()
        for i in range(k + 1, len(A)):
            if not A[i][k]:
                continue
            d = gcd(pivot, A[i][k])
            left, right = quotient(pivot, d), quotient(A[i][k], d)
            r = [left * b - right * a for a, b in zip(A[k][k + 1 :], A[i][k + 1 :])]
            c = reduce(gcd, r)
            if c:
                div = quotient(c, strip(c, units))
                r = [quotient(z, div) for z in r]
            A[i] = [O] * (k + 1) + r
    return [row[-2:] for row in A[n:]]


def equations(key):
    R, M, E, units = matrix(key)
    if E:
        block = R[:6] + M + E[:1] + R[6:] + E[1:]
    else:
        block = [row[:6] + row[-2:] for row in R]
    left = condensed(block, units)
    return [
        strip(p * s - q * r, units) for (p, q), (r, s) in combinations(left, 2)
    ], units


def resultant(f, g, j):
    """Exact Sylvester determinant using univariate polynomial Bareiss steps."""

    m, n = f.degrees()[j], g.degrees()[j]

    def coeffs(h, d):
        ans = [fmpz_poly() for _ in range(d + 1)]
        for exp, c in h.terms():
            ans[d - exp[j]][exp[1 - j]] = c
        return ans

    zero = fmpz_poly()
    A = []
    for h, p, q in ((f, m, n), (g, n, m)):
        row = coeffs(h, p)
        for i in range(q):
            A.append([zero] * i + row + [zero] * (q - i - 1))
    sign = 1
    d = fmpz_poly([1])
    while len(A) > 1:
        k = next((i for i, r in enumerate(A) if r[0]), None)
        if k is None:
            return O
        if k % 2:
            sign = -sign
        row = A.pop(k)
        for i, r in enumerate(A):
            a = r[0]
            A[i] = [
                quotient(row[0] * x - a * y, d) if x or a and y else zero
                for x, y in zip(r[1:], row[1:])
            ]
        d = row[0]
    return C.from_dict(
        {
            ((0, i) if j == 0 else (i, 0)): sign * c
            for i, c in enumerate(A[0][0].coeffs())
            if c
        }
    )


def eliminate(F, j, units):
    ans = O
    for f, g in combinations(sorted(filter(bool, F), key=len), 2):
        if f.is_constant() or g.is_constant():
            return I
        r = resultant(f, g, j) if f.degrees()[j] or g.degrees()[j] else gcd(f, g)
        ans = strip(gcd(ans, r), units)
        if ans and ans.is_constant():
            return I
    return ans


def feed(d, key, polynomials):
    """Canonical sorted terms, identifying signs of primitive equations."""
    d.update(repr(key).encode("ascii"))
    for g in polynomials:
        sign = -1 if g.leading_coefficient() < 0 else 1
        terms = sorted((int(i), int(j), sign * int(c)) for (i, j), c in g.terms())
        d.update(repr(terms).encode("ascii"))


def audit():
    # Reference from sorted canonical lists of singleton149.py, using
    # feed(d,key,F+[G,H]) on its eqs and two eliminate outputs (e >= 2).
    d = sha256()
    minors = 0
    cases = lists()
    totals = Counter()
    for k, count in sorted(cases.items()):
        e = sum(s in ("00", "11") for pair in k for s in pair)
        totals[e] += count
        F, units = equations(k)
        if e < 2:
            assert len(F) == 1 and F[0]
            t = (
                I
                if e == 0
                else (3 * b - 2 * a if k[1] == ("1",) else 4 * v * D - 4 * a + b)
            )
            assert F[0] * t.leading_coefficient() == t * F[0].leading_coefficient()
        else:
            G, H = [eliminate(F, j, units) for j in range(2)]
            assert G and H
            feed(d, k, F + [G, H])
            minors += len(F)
            yield k, F, G, H, units
    assert minors == 1105
    assert (
        d.hexdigest()
        == "b6db2709602f1c55bedcfc187682096078f262b6967f9ebaf271b074e8dfd613"
    )
    assert totals == {0: 1, 1: 3, 2: 23, 3: 52, 4: 97}


if __name__ == "__main__":
    counts = Counter()
    for key, F, G, H, units in audit():
        if G.is_constant() or H.is_constant():
            counts["constant"] += 1
        else:
            counts["finite"] += 1
            counts["factors"] += len(H.factor()[1])
    assert counts == {"constant": 122, "finite": 18, "factors": 28}
    print("Singleton reconstruction: 176 choices, 143 lists, 1 trace, 2 families.")
    print("140 remaining lists: 122 constant, 18 finite, 28 factor occurrences.")
    print("Digest matches 1,105 stripped minors and 280 eliminants up to signs.")
