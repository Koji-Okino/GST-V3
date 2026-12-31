"""Support tests and polynomial identities for the six-point exception."""

import limit
from itertools import combinations, permutations, product
from math import gcd
import sympy as s

labels = list("12345") + ["".join(x) for x in combinations("12345", 2)]
V = [tuple(int(i in s) - int("5" in s) for i in "1234") for s in labels]
U = tuple(range(15))


def mask(names):
    return sum(1 << labels.index(s) for s in names.split())


def normal(x):
    d = gcd(*x)
    if not d:
        return ()
    if next(v for v in x if v) < 0:
        d = -d
    return tuple(v // d for v in x)


def det3(a, b, c):
    return sum(
        a[i] * (b[(i + 1) % 3] * c[(i + 2) % 3] - b[(i + 2) % 3] * c[(i + 1) % 3])
        for i in range(3)
    )


def plane(rows):
    return tuple(
        (-1) ** i * det3(*(row[:i] + row[i + 1 :] for row in rows)) for i in range(4)
    )


def dot(u, v):
    return sum(x * y for x, y in zip(u, v))


def zeros(u):
    assert any(u)
    return sum(1 << i for i, x in enumerate(V) if not dot(u, x))


def det(a, b, c, d):
    return dot(a, plane((b, c, d)))


def action(p):
    return tuple(
        labels.index("".join(sorted(p[int(i) - 1] for i in s))) for s in labels
    )


actions = list(map(action, permutations("12345")))
assert len(set(actions)) == 120


def orbit(m):
    return {sum(1 << p[i] for i in U if (m >> i) & 1) for p in actions}


cores = [
    "1 12 13 23 24 25",
    "12 13 14 15 23 45",
    "1 2 12 13 14 15 34",
    "1 2 13 23 34 35 45",
    "1 12 13 14 15 23 24",
    "12 13 14 15 23 24 25",
    "1 2 3 4 15 25 35 45",
    "1 2 12 13 14 23 24 34",
]
# Minimal rigid supports in (3) of v3.162.
good = set.union(*(orbit(mask(t)) for t in cores))
six = {t for t in good if t.bit_count() == 6}
assert (len(good), len(six)) == (270, 75)
rigid = {m for m in range(32768) if any(m & t == t for t in good)}
left = {m for m in rigid if not any(m & t == t for t in six)}
assert (len(rigid), len(left)) == (7872, 410)
planes = {normal(plane(t)) for t in combinations(V, 3)} - {()}
assert len(planes) == 45
pairs = [(a | b, a & b) for a, b in combinations(map(zeros, planes), 2) if a & b]
left = {m for m in left if not any(m & ~u == 0 and m & v for u, v in pairs)}
assert len(left) == 175
print("Rigid sets, without rigid six, after two-plane covers: 7872 410 175")

star = "2 3 4 5 12 13 14 15"
seven = "12 13 14 15 23 24 25"
mixed = "1 12 13 14 15 23 24 34"
eleven = "1 2 3 4 5 12 13 14 23 24 34"
parts = []
for row, count in [(star, 5), (seven, 10), (mixed, 80), (eleven, 80)]:
    translates = orbit(mask(row))
    part = {m for m in left if any(m & ~u == 0 for u in translates)}
    assert len(part) == count and not any(part & p for p in parts)
    parts.append(part)
    print("Contained in translates of", row, ":", count)
assert set.union(*parts) == left
assert parts[1] == orbit(mask(seven)) <= good

# With 15,25,34 absent the covers in v3.162 leave a cube.
vectors = dict(zip(labels, V))
cube = "3 4 13 14 23 24 35 45"
cartesian = set()
for k in cube.split():
    x, y, z, w = vectors[k]
    assert abs(z + w) == 1
    cartesian.add(tuple(h // (z + w) for h in (x, y, z)))
assert cartesian == set(product((0, 1), repeat=3))

# Normalize the projected points and record the two heights over each one.
for row, groups, expected in [
    (star, ("2 12", "3 13", "4 14", "5 15"), [(0, 1)] * 3 + [(1, 0)]),
    (mixed, ("12 34", "13 24", "14 23", "1 15"), [(1, 0)] * 3 + [(2, 0)]),
]:
    assert set(" ".join(groups).split()) == set(row.split())
    for i, pair in enumerate(groups):
        point = tuple(int(j == i or i == 3) for j in range(3))
        for k, height in zip(pair.split(), expected[i], strict=True):
            T, *v = vectors[k]
            W = v if row == star else [s.Rational(T + 2 * a - sum(v), 2) for a in v]
            a = next(h for h in W if h)
            assert tuple(h / s.Rational(a) for h in W) == point and T == height * a
print("Cube and both projection tables verified.")

# Eleven directions. Check the three sums of plane weights and the tight system.
P = list(s.eye(4).tolist())
Q = [list(s.Matrix(a) - s.Matrix(b)) for a, b in combinations(P, 2)]
R = [[1] + [1 if j == i else -1 for j in range(3)] for i in range(3)]
I = [labels.index(k) for k in eleven.split()]


def incidence(group):
    return s.Matrix([[(zeros(p) >> i) & 1 for i in I] for p in group])


M, N, O = map(incidence, [P, Q, R])
for G, a, b, c in [(M, 3, 0, 2), (N, 3, 6, 2), (O, 0, 3, 2)]:
    assert list(s.ones(1, G.rows) * G) == [a] * 4 + [b] + [c] * 6
all_planes = M.col_join(N).col_join(O)
assert all_planes.rank() == 11
assert all_planes * s.Matrix([1] * 4 + [2] + [1] * 6) == 6 * s.ones(13, 1)
B, C, h1, h2, h3 = s.symbols("B C h1 h2 h3")
h = [h1, h2, h3]
cyc = [(i, (i + 1) % 3, (i + 2) % 3) for i in range(3)]
A = [(C - h[i] * B) ** 2 - (h[j] - h[i]) * (h[k] - h[i]) * B**2 for i, j, k in cyc]
assert s.expand(sum((h[j] - h[k]) * A[i] ** 2 for i, j, k in cyc)) == 0
for i, j, k in cyc:
    assert (
        s.expand(
            (h[k] - h[i]) * B * A[j] + (C - h[i] * B) * A[k] - (C - h[k] * B) * A[i]
        )
        == 0
    )
print("Eleven directions: rank 11, normalized weights 1 1 1 1 2 1 1 1 1 1 1.")
print("Three quadratic identities and the relation among their squares verified.")

x, y, z, u, v, w = s.symbols("x y z u v w")


def differential(x, y, z, u, v, w):
    return (
        y * z * (y - z) * u**2
        + x * z * (x - z) * v**2
        - x * y * (x - y) * w**2
        - 2 * y * z * (x - z) * u * v
        + 2 * y * z * (x - y) * u * w
    )


F = differential(x, y, z, u, v, w)
G = differential(y, z, x, v, w, u)
for a, b, factor in [
    (x, 0, u),
    (y, z, v - w),
    (y, 0, v**2),
    (z, 0, w**2),
    (x, y, (u - v) ** 2),
    (x, z, (u - w) ** 2),
]:
    assert s.cancel(F.subs(a, b) / factor).is_polynomial()
assert s.expand(F + G - 2 * (y - x) * (z * u - x * w) * (z * v - y * w)) == 0
print("Six square differences: six divisibilities and cyclic sum verified.")

# Verify the inverse identities in (16)-(19) over the ground field.
def check_inverse():
    u, v, h, c, g, z, t, a0 = s.symbols('U V H c g T t s')
    r, w = u-c*v, u*u-c*v*v
    x, y = g*u, g*v
    assert s.expand(x*(z-x)-c*y*(z-y)-g*(r*z-g*w)) == 0
    assert s.expand(w.subs(u,c*v)-c*(c-1)*v*v) == 0
    e = u*u-u*v+v*v
    assert s.expand(w*w-r*r*e-u*v*(u-v)*((2*c+1)*u-c*(c+2)*v)) == 0
    a, b, d = 2*h+u+v, h-u+2*v, 2*h-2*u+v
    forms = s.Matrix([a,b,d])
    assert forms.jacobian((u,v,h)).det() == 9
    assert s.expand(a*d-b*b-3*(h*h-e)) == 0
    param = {u:t*t-a0*a0, v:2*a0*t-a0*a0, h:t*t-a0*t+a0*a0}
    assert forms.subs(param).expand() == 3*s.Matrix([t*t,t*a0,a0*a0])


check_inverse()
print("Seven directions: both inverse identities and the determinant 9 verified.")

# The seven-point conic and its lift.
c, t, a = s.symbols("c t a")
U, V, H = t * t - a * a, 2 * a * t - a * a, t * t - a * t + a * a
assert s.expand(H**2 - U**2 + U * V - V**2) == 0
T, L = U**2 - c * V**2, H * (U - c * V)
X, Y = U * (U - c * V), V * (U - c * V)
assert s.expand(X * (T - X) - c * Y * (T - Y)) == 0
assert s.expand(Y * (T - Y) - U * V * (U - V) * (U - c * V)) == 0
assert (
    s.expand(T**2 - L**2 - U * V * (U - V) * ((2 * c + 1) * U - c * (c + 2) * V)) == 0
)
for k, (p, q, x0, y0) in vectors.items():
    J = x0 * (p + q - x0)
    K = y0 * (p + q - y0)
    assert not J or not K or J == K
forms = [s.expand(f.subs(c, 2)) for f in (T + L, T - L, 2 * X, 2 * Y)] + [s.S.Zero]
assert s.gcd_list(forms) == 1
assert (
    s.Matrix([[f.coeff(t, i).coeff(a, 4 - i) for i in range(5)] for f in forms]).rank()
    == 4
)
D = s.gcd_list([(p - q) * (q - r) * (r - p) for p, q, r in combinations(forms, 3)])
expected = dict(
    zip(
        seven.split(),
        [a * a - 4 * a * t + t * t, a, a - t, t, a - 2 * t, a + t, 2 * a - t],
    )
)
for k in labels:
    f = s.gcd_list(
        [
            forms[i] - forms[j]
            for i, j in combinations(range(5), 2)
            if (str(i + 1) in k) == (str(j + 1) in k)
        ]
    )
    assert s.cancel(f / expected.get(k, 1)).is_number and f != 0
assert abs(s.cancel(D / s.prod(expected.values()))) == 2
assert s.gcd(s.diff(D, a), s.diff(D, t)).is_number
print(
    "Seven directions: quartic lift at c = 2, rank 4, gcd degree 8, eight simple real roots."
)
