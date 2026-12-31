"""Independent integer check of the 132-order case. Python standard library only."""
from itertools import combinations

if not __debug__:
    raise RuntimeError("Run without -O")

# Recover degrees from (3), independently of any stored residual string.
pairs = ["".join(p) for p in combinations("12345", 2)]
weights = dict(zip(list("12345") + pairs, map(int, "111100122122122")))
q = {e: 9 - sum(w for s, w in weights.items() if len(set(e) & set(s)) != 1)
     for e in pairs}
assert "".join(str(q[e]) for e in pairs) == "2000000202"
assert (q["34"], q["35"], q["45"]) == (2, 0, 2)


# Polynomials in x have coefficients in ascending order.
def product(a, b):
    c = [0] * (len(a) + len(b) - 1)
    for i, u in enumerate(a):
        for j, v in enumerate(b):
            c[i+j] += u*v
    return c


def scaled_remainder(f, g):
    """Return lc(g)^(8-deg(g)) times f mod g for deg(f) <= 7."""
    assert len(f) <= 8
    r = f + [0] * (8-len(f))
    while len(r) >= len(g):
        t = r[-1]
        r = [g[-1]*v for v in r]
        for k, v in enumerate(reversed(g), start=1):
            r[-k] -= t*v
        assert r.pop() == 0
    return r


def matrix(h, branch):
    a, B = [h, 2, 1], [0, 1, 2, h]
    AB = product(a, B)
    Z = [-(h-1)**3 * v for v in (0, 0, 1, -2, 1)]
    U = product([1, 1], [h, (3-h, 1+h)[branch-1], h])
    X = [h*h, 4*h-2*h*h, h*h-3*h+3]
    cols = []
    for sign, p, l in ((1, [v+z for v, z in zip(product(a, a), Z)], [2*z for z in Z]),
                       (-1, AB, AB)):
        for j in range(3):
            cols.append([sign] + scaled_remainder([0]*j+p, U)
                        + scaled_remainder([0]*j+l, X))
    return [list(row) for row in zip(*cols)]


def minor(m, j):
    return [row[:j] + row[j+1:] for row in m[1:]]


def det(m):
    if len(m) == 1:
        return m[0][0]
    return sum((-1)**j * a * det(minor(m, j)) for j, a in enumerate(m[0]) if a)


# Every input coefficient in the dividends has h-degree <= 3.
# Each of 5 steps for U adds at most 1, each of 6 for X at most 2.
# Thus the scaled determinant has degree <= 3*(3+5)+2*(3+12)=54.
# The two claimed products have degree 51. Agreement at 55 distinct
# integers proves both identities by polynomial interpolation.
for h in range(2, 57):
    J = h*h-3*h+3
    common = 2*h**18 * (h-1)**15 * (h+3)**3 * (4*h-3) * J**6
    assert det(matrix(h, 1)) == common * (h+3)**2
    assert det(matrix(h, 2)) == common * 9 * (h*h-12*h-21)
print("q34,q35,q45 = 2,0,2. Both scaled determinants agree at 55 points (degree <= 54).")

# Exceptional quadratic. Undo the row scaling in the residue field.
h, p = 5, 7
J = h*h-3*h+3
assert (h*h-12*h-21) % p == 0 and h*J % p != 0
scales = [1] + [h**5]*3 + [J**6]*2
N = [[v*pow(d, -1, p) % p for v in row] for row, d in zip(matrix(h, 2), scales)]
assert det(N) % p == 0
v = [(-1)**j * det(minor(N, j)) % p for j in range(6)]
assert v == [1, 1, 2, 2, 3, 6]
assert all(sum(a*b for a, b in zip(row, v)) % p == 0 for row in N)


def H(x):
    I, M = (sum(v[i+j]*x**j for j in range(3)) for i in (0, 3))
    A, B = x*x+2*x+h, x*(h*x*x+2*x+1)
    Z = -(h-1)**3*x*x*(x-1)**2
    P = (A*A+Z)*I + A*B*M
    Q = (B*B+Z)*I + A*B*M
    L = 2*Z*I + A*B*M
    return ((P*L+Q*L-P*Q)**2 - 4*P*Q*L*I*Z) % p


assert (H(2), H(4)) == (3, 4)
ratio = H(4)*pow(H(2), -1, p) % p
assert ratio == 6 and ratio not in {i*i % p for i in range(p)}
print("At h=5 mod 7 the first adjugate column is", v)
print("H(2)=3, H(4)=4, H(4)/H(2)=6 is a nonsquare mod 7.")
