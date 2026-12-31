"""Power-series checks of the extra torus contributions in v3.132."""
import limit
from itertools import permutations
from math import prod
from sympy import QQ, invert
from sympy.polys.rings import ring

# e is the series parameter.  Z is a free coordinate on an excluded line.
R, e, s, Z = ring('e,s,Z', QQ)


def equations(u, v, t, w, z, red=lambda p: p):
    """The five left sides of v3.130 (54), followed by theta and Delta."""
    u2, v2, t2, w2 = [red(y*y) for y in (u, v, t, w)]
    tw = red(t*w)
    a = red(1 + t + u*(u-2*t))
    b = red(1 + w + v*(v-2*w))
    A = red((u2-1)*t2 + 2*t*(u-u2) - 1)
    B = red((v2-1)*w2 + 2*w*(v-v2) - 1)
    m = red(v2 + red(t*u2)*(2-tw))
    n = red(u2 + red(w*v2)*(2-tw))
    X = red(u2*A + z*m)
    Y = red(z*red(v2*B) + n)
    delta = red(u2 - v2*z)
    return (a-z*b, A+B*z**2 + 2*z*(u2+v2+t+w-tw*(u+v)),
            X+Y, A*n-z*m*B, a*delta+(2-t+z*(2-w))*X,
            1+red(v2*w2)*z**2, delta)


def shift(point, j):
    return [p+e if k == j else p for k, p in enumerate(point)]


def det3(columns):
    a, b, c = columns
    return sum(a[j]*(b[j-2]*c[j-1]-b[j-1]*c[j-2]) for j in range(3))


def line(mod, point, order):
    # Work over Q[s,Z]/(mod) without fixing a root of theta.
    def red(p):
        return p % mod

    def norm(p):
        left, right = red(p).coeff_wrt(s, 0), red(p).coeff_wrt(s, 1)
        return left**2 - mod.coeff_wrt(s, 1)*left*right + mod.coeff_wrt(s, 0)*right**2

    original = list(map(red, equations(*point)))
    assert not any(original[:5])
    test = norm(original[5])
    assert test.degree(Z) == 4 and test.gcd(test.diff(Z)).is_ground
    assert norm(Z*original[6]).gcd(test).is_ground

    def series(y):
        def trim(p):
            return red(p % (e**4))
        return [trim(p) for p in equations(*y, red=trim)]

    def residual(values, k):
        return [values[j].coeff_wrt(e, k) for j in (0, 2, 4)]

    # Solve K', H', P' in u, v, t with z held fixed.  A rescaling
    # e -> det*e at each step avoids all rational-function denominators.
    cols = [residual(series(shift(point, j)), 1) for j in range(3)]
    d = red(det3(cols))
    assert norm(d).gcd(test).is_ground
    y = shift(point, 3)
    for k in (1, 2, 3):
        rhs = [-p for p in residual(series(y), k)]
        corr = [red(det3(cols[:j]+[rhs]+cols[j+1:])) for j in range(3)]
        y = [red(p.compose(e, d*e) + (d**(k-1)*c)*e**k)
             for p, c in zip(y, corr + [R.zero, R.zero])]
    assert y[3] == red(point[3]+d**3*e) and y[4] == Z
    values = series(y)
    for k in range(4):
        assert not any(residual(values, k))
    T = values[3]
    # All lower terms vanish identically in Z, even in the cubic case.
    assert all(not T.coeff_wrt(e, j) for j in range(order))
    leading = T.coeff_wrt(e, order)
    assert norm(leading).gcd(test).is_ground
    print('Four line points of transverse order', order, 'by substitution through degree 3.')


def curves():
    # Reparametrize by Z = z.  Put c = (1-Z)/(1+Z), u = (1+i)c,
    # v = (i-1)c.  The numerator of theta is (1+Z)^2-2i Z^2(1-Z)^2.
    a, b = (1+Z)**2, 2*Z**2*(1-Z)**2
    modulus = a**2 + b**2
    assert modulus.degree(Z) == 8 and modulus.gcd(modulus.diff(Z)).is_ground

    def inv(p):
        out = R.from_expr(invert(p.as_expr(), modulus.as_expr()))
        assert (p*out) % modulus == R.one
        return out

    i = (a*inv(b)) % modulus
    assert (i**2+1) % modulus == R.zero
    c = (1-Z)*inv(1+Z)
    point = [(1+i)*c % modulus, (i-1)*c % modulus, R.one, R.one, Z]
    values = equations(*point)
    assert all(not (p % modulus) for p in values[:6])
    assert (prod(point)*values[6]).gcd(modulus).is_ground

    # The determinant is affine in epsilon, since only h' changes.
    # Test its constant term and its slope in the same quotient ring.
    def column(j):
        f = equations(*shift(point, j))
        return [p.coeff_wrt(e, 1) % modulus for p in f[:6]]

    matrix = [column(j) for j in range(5)]

    def determinant(rows):
        total = R.zero
        for p in permutations(rows):
            invs = sum(p[i] > p[j] for i in range(5) for j in range(i+1, 5))
            total += (-1)**invs * prod(matrix[k][p[k]] for k in range(5))
        return total % modulus

    assert not determinant([0, 1, 2, 3, 4])
    assert determinant([0, 2, 3, 4, 5]).gcd(modulus).is_ground
    print('Eight simple roots on the two curves for every nonzero perturbation.')


if __name__ == '__main__':
    line(s**2+1, [1-s, 1+s, R.one, R.one, Z], 2)
    line(s**2-s-1, [s, s, s, s, Z], 3)
    curves()
