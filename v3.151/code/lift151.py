"""Interpolate the trace and the residual discriminant at the seven centers."""
import limit
import sympy as sp
from hashlib import sha256
from flint import fmpz_poly as P
from functools import reduce
from operator import mul

def prod(v):
    return reduce(mul, v, 1)
one = P([1])
zero = P([])
xx = P([0, 1])
D = -27 * (xx - 1) * (5 * xx + 3)
E = (xx - 3) * (xx - 1)

class F:
    """Coordinates on 1,d,e,de over Q(a). Each entry uses one common
    integer polynomial denominator, with the joint content removed.
    """

    def __init__(self, f, d=one):
        if isinstance(f, int):
            f = P([f])
        if isinstance(f, P):
            f = [f]
        f = f + [zero] * (4 - len(f))
        if not d:
            raise ZeroDivisionError()
        k = d
        for v in f:
            k = k.gcd(v)
        if d[d.degree()] < 0:
            k = -k
        self.f = [v // k for v in f]
        self.d = d // k

    def __repr__(self):
        return str(self.f) + ' / ' + str(self.d)

    def __bool__(self):
        return any(self.f)

    def __add__(self, b):
        if not isinstance(b, F):
            b = F(b)
        return F([s * b.d + t * self.d for s, t in zip(self.f, b.f)], self.d * b.d)
    __radd__ = __add__

    def __sub__(self, b):
        return self + -b

    def __rsub__(self, b):
        return -self + b

    def __neg__(self):
        return F([-v for v in self.f], self.d)

    def __mul__(self, b):
        if not isinstance(b, F):
            b = F(b)
        u, v, w, z = self.f
        i, j, k, l = b.f
        return F([u * i + v * j * D + (w * k + z * l * D) * E, u * j + v * i + (w * l + z * k) * E, u * k + w * i + (v * l + z * j) * D, u * l + v * k + w * j + z * i], self.d * b.d)
    __rmul__ = __mul__

    def __pow__(self, n):
        if n == 0:
            return F(1)
        if n == 1:
            return self
        if n < 0:
            return self.inv() ** (-n)
        z = self ** (n // 2)
        return z * z if n % 2 == 0 else z * z * self

    def conj(self):
        i, j, k, l = self.f
        return F([i, j, -k, -l], self.d)

    def normnum(self):
        """Product over all four sign choices, before dividing by self.d**4."""
        i, j, k, l = self.f
        return (i * i + D * j * j - E * (k * k + D * l * l)) ** 2 - 4 * D * (i * j - E * k * l) ** 2

    def inv(self):
        v = self.conj()
        h = self * v
        i, j, k, l = h.f
        assert not k and (not l)
        return v * F([i * h.d, -j * h.d], i * i - D * j * j)

    def __truediv__(self, b):
        return self * (b if isinstance(b, F) else F(b)).inv()

    def __rtruediv__(self, b):
        return self.inv() * b


# The two sign choices for d order b,c. Those for e orient Z.
a = F(xx)
d = F([zero, one])
e = F([zero, zero, one])

def g(x):
    return 8 * x * x - 27 * x + 27
u = 27 * a * a * (a - 1) / g(a)
b = (27 * (a - 1) ** 2 + (a - 3) * d) / (2 * g(a))
c = 27 * (a - 1) ** 2 / g(a) - b
w = g(a) * e / (4 * a * (a - 3) ** 2 * (a - 1))
assert not 16 * w * w * u * (u - 27) - 729
assert not a * b * c - u and (not a * b + b * c + c * a - u) and (not a + b + c - 1 - 8 * u / 27)

def A(x, t):
    return (t - x) * (t * t + x * t + x * x / (2 * (x - 1)))

def X(t):
    return w * (b * b - c * c) * A(a, t)

def Y(t):
    return w * (a * a - c * c) * A(b, t)

def Z(t):
    return (t - a) * (t - b) * (t - c) * (t + F(3) / 2)

def side(x):
    h = g(x) / (4 * w * x * (x - 3) * (x - 1))
    assert not h * h * (x - 1) - x + 3
    return x * (h - 1) / 2
from pathlib import Path
import json, itertools
roots = [None]
for i, x in enumerate([a, b, c]):
    t = side(x)
    if i == 2:
        t = -x - t
    roots.extend([-x - t, x, t])

def pt(i):
    return (roots[i], F(1)) if i else (F(1), F(0))

def br(i, j):
    x, y = pt(i)
    v, w1 = pt(j)
    return x * w1 - v * y

def pol(i, indices):
    return prod((br(i, j) for j in indices))

def except_i(I, i):
    return [j for j in I if j != i]

def interp(V, j):
    return sum((v * pol(j, except_i(V, i)) / pol(i, except_i(V, i)) for i, v in V.items()))

def det(rows):
    return sum(((-1) ** i * x * det([v[:i] + v[i + 1:] for v in rows[1:]]) for i, x in enumerate(rows[0]) if x)) if rows else F(1)

def exclude(row):
    """Yield necessary residuals. A zero cofactor pair produces zero tests."""
    picks = []
    mixed = []
    equal = []
    single = []
    values = {}
    ell = {}
    first = {}
    for i, (q, m, h, k, pairs) in enumerate(row['marks']):
        t = roots[i]
        val = F(1) if not i else Y(t) if i < 4 else X(t)
        if i:
            assert not X(t) - q[0] * val and (not Y(t) - q[1] * val) and (not Z(t) - q[2] * val)
        ell[i] = sum(q) * val
        first[i] = (0 if h else 1) * val
        if pairs:
            picks.append(i)
            values[i] = pairs[0] * val
            (mixed if pairs[0] == 1 else equal).append(i)
        else:
            single.append(i)
    assert len(single) == 3 and len(equal) in [3, 4]
    I = mixed + single
    if row['reflection']:
        assert all((not ell[i] - values[i] for i in picks))
        mat = []
        for i in I:
            x, y = pt(i)
            u = (ell[i] - 2 * first[i]) ** 2
            v = -pol(i, equal) ** 2
            mat.append([x * u, y * u, x * v, y * v])
        for jj in itertools.combinations(range(6), 4):
            yield det([mat[j] for j in jj])
    else:
        s, t = [sum((values[i] * pt(i)[j] / pol(i, except_i(picks, i)) for i in picks)) for j in (0, 1)]

        def L(i):
            return pt(i)[0] * t - pt(i)[1] * s
        W = {i: values[i] * L(i) for i in picks[:6]}
        assert not interp(W, picks[6]) - values[picks[6]] * L(picks[6])

        def V(i):
            return ((interp(W, i) - 2 * first[i] * L(i)) / pol(i, equal)) ** 2
        n = 11 - 2 * len(equal)
        H = {i: V(i) for i in I[:n]}
        for j in I[n:]:
            yield (V(j) - interp(H, j))

data = Path(__file__).resolve().parents[1] / "data"
choices = data / "choices150.jsonl"
assert sha256(choices.read_bytes()).hexdigest() == "266425139c33078ef67491023e5fcb5180b53dfbd6125cfa5ecbce9667925e97"
rows = [r for r in map(json.loads,choices.read_text().splitlines()) if r["result"]=="open"]
assert len(rows)==7
# Every possible common zero is confined to these factors.
x = xx
boundary = x*(x-1)*(x-3)*(5*x+3)*(4*x-3)
nonreal = [4*x**2+3*x+9, g(x),
           68*x**4-249*x**3+405*x**2-378*x+162,
           352*x**6-936*x**5+1431*x**4-1998*x**3+1944*x**2-1458*x+729]
support = boundary*prod(nonreal)
def supported(f):
    assert f
    while f.degree()>0:
        k = f.gcd(support)
        assert k.degree()>0, f
        f = f//k

def check(test, expected):
    z = sp.Symbol("a")
    for factor in nonreal:
        pol = sp.Poly.from_list(list(map(int,reversed(factor.coeffs()))), z)
        assert pol.count_roots(-sp.oo,sp.oo)==0
    print("Real root counts, degrees 2,2,4,6: 0,0,0,0")
    for i,j in itertools.combinations(range(10),2):
        supported(br(i,j).normnum())
        supported(br(i,j).d)
    # z_0 = 1. Check all nine finite height coordinates as well.
    for i, t0 in enumerate(roots[1:], 1):
        coordinate = Y(t0) if i < 4 else X(t0)
        supported(coordinate.d)
        supported(coordinate.normnum())
    print("All 45 brackets and all ten height coordinates are nonzero on the domain.")
    for row, degree in zip(rows,expected,strict=True):
        h=zero
        degrees=[]
        for value in test(row):
            supported(value.d)
            f=value.normnum()
            degrees.append(int(f.degree()))
            h=h.gcd(f)
        assert h.degree()==degree
        supported(h)
        print(row["profile"],row["center"],"degrees",degrees,"gcd",degree,"no admissible roots")

if __name__=="__main__":
    check(exclude,[76,48,78,78,68,92,38])
