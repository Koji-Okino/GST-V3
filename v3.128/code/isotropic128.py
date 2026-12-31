"""All directions with u^2 or v^2 equal to -1. Gaussian polynomial method."""
import limit
import json
import math
from pathlib import Path
import sympy as sp
from flint import fmpz_mat, fmpz_poly as Poly, fmpz_mpoly_ctx
import cubics122 as raw
from rows126 import scale_rows

ROOT = Path(__file__).resolve().parents[1]
R = fmpz_mpoly_ctx.get(('v', 'a', 'X', 'Y', 'r'))
v, a, X, Y, r = R.gens()
mod = a*a+1
p = 1+v*v
x, y, q = p*X, 1-2*a+(2*v-1)*Y, p*Y
K = (1-2*a)*p
ell = K+p+q-2*x-2*y
target = (ell*((x-p)*(y-q))**2) % mod
rows = scale_rows()
exponents = [2, 2, 2, 3, 3, 4, 3, 3, 4, 3, 3, 3]
degrees = [7, 8, 9, 9, 10, 11, 9, 10, 11, 8, 9, 10]


def coeff(f, degree, index=4):
    return R.from_dict({tuple(0 if k == index else int(d) for k, d in enumerate(m)): t
                        for m, t in f.to_dict().items() if m[index] == degree})


def tests(args):
    # Reproduce the twelve tests from the endpoint data, reducing a^2=-1.
    symbols = (raw.u, raw.v, raw.x, raw.p, raw.y, raw.q, raw.r)
    def evaluate(P):
        total = R.constant(0)
        for m, n in sp.Poly(P, *symbols, domain=sp.ZZ).terms():
            term = R.constant(int(n))
            for f, e in zip(args+[r], m):
                if e:
                    term *= f**e
            total += term
        return total % mod
    assert not evaluate(raw.relation) and evaluate(raw.ell) == ell
    A, B, C, D, h, j = map(evaluate, (raw.a, raw.b, raw.c, raw.d, raw.h, raw.j))
    Z = (h*(j+ell)-ell*r*(B-A)) % mod
    F = (h*(A*D-B*C)-ell*A*B) % mod
    G = (A*Z-h*h*C) % mod
    J = (B*(Z+ell*h)-h*h*D) % mod
    assert not (h*F-B*G+A*J) % mod
    theta = (coeff(h, 1)*F-coeff(B, 1)*G+coeff(A, 1)*J) % mod
    assert theta.degrees()[4] == 2
    U, V, W = [[evaluate(t) for t in row] for row in rows.tolist()]
    H = sum(U[i]*(V[(i+1)%3]*W[(i+2)%3]-V[(i+2)%3]*W[(i+1)%3])
            for i in range(3)) % mod
    assert all(t.degrees()[4] <= 3 for t in (F, G, J, H))
    result = [coeff(theta, i) for i in range(3)]
    for S, T in [(G-J, H), (G+J, H), (G, J)]:
        for i in (1, 2, 3):
            result.append((coeff(S, 0)*coeff(T, i)-coeff(S, i)*coeff(T, 0)) % mod)
    return result


def build():
    direct = tests([a, v, x, p, y, q])
    reflected = tests([v, a, y, q, x, p])
    assert direct == reflected[:6]+[-t for t in reflected[6:]]
    result = []
    for i, t in enumerate(direct):
        f, rem = divmod(t//t.content(), p**exponents[i])
        assert f and not rem and f.degrees()[4] == 0
        assert max(k+l for _, _, k, l, _ in f.monoms()) == degrees[i]
        # Substitute X=1, Y=(1-2a)/(v^2-2v+2) after clearing denominators.
        h = int(f.degrees()[3])
        value = sum(coeff(f, j, 3).compose(v, a, X**0, Y, r)*(1-2*a)**j
                    *(v*v-2*v+2)**(h-j) for j in range(h+1))
        assert not value % mod
        result.append(f)
    return result


def mon(n):
    return [(i, j) for i in range(n+1) for j in range(n+1-i)]


def table(polynomials, max_degree=12):
    columns = mon(max_degree)
    col = {m: i for i, m in enumerate(columns)}
    for f in polynomials:
        terms = {}
        for (k, h, i, j, e), c in f.to_dict().items():
            assert not e and h <= 1
            pair = terms.setdefault((int(i), int(j)), (Poly(), Poly()))
            pair[int(h)][int(k)] = c
        deg = max(i+j for i, j in terms)
        assert deg <= max_degree
        for b, d in mon(max_degree-deg):
            row = [(Poly(), Poly())]*len(columns)
            for (i, j), t in terms.items():
                row[col[i+b, j+d]] = t
            yield row


zeros = {11, 12, 24, 88, 89, 90}
choices = [(range(84), sorted(set(range(91))-zeros-{87})),
           (sorted(set(range(30, 115))-{46}), sorted(set(range(91))-zeros-{0}))]


def matrix():
    M = list(table(build()))
    assert len(M) == 115 and all(len(row) == 91 for row in M)
    assert {j for j, col in enumerate(zip(*M)) if not any(A or B for A, B in col)} == zeros
    return M


def minor(M, index):
    I, J = choices[index]
    assert len(I) == len(J) == 84
    return [[M[i][j] for j in J] for i in I]


def bounds(A):
    L = sum(max(max(s.degree(), t.degree()) for s, t in col) for col in zip(*A))
    def square(row):
        return sum(sum(abs(int(v)) for v in s.coeffs()+t.coeffs())**2 for s, t in row)
    H = math.isqrt(math.prod(square(row) for row in A))
    return L, H


def stored(i):
    path = ROOT/'data'/('isotropic%d.json' % i)
    pairs = json.loads(path.read_text(encoding='ascii'))
    assert len(pairs) == 2
    for values in pairs:
        assert values[-1] and all(type(c) is int for c in values)
    return tuple(map(Poly, pairs))


W = Poly([0, 1])
factors = [W-3, W+1, 2*W-1, W**2-W-1, W**2-W+1, W**2-2*W+2,
           2*W**4-2*W**2+1, 2*W**5-3*W**4-4*W**3-2*W**2+10*W-7]
powers = [2, 4, 20, 24, 26, 36, 2, 2]
ranks = [166, 164, 158, 312, 312, 316, 668, 830]


def check_gcd():
    norms = []
    for i, degree in enumerate([1182, 1288]):
        A, B = stored(i)
        assert A.degree() == B.degree() == degree
        norms.append(A**2+B**2)
    g = norms[0].gcd(norms[1])
    target_gcd = W**4*(W-1)**8*(W**2+1)**555
    for f, m in zip(factors, powers):
        target_gcd *= f**m
    assert g.degree() == 1338 and g == g.content()*target_gcd
    print('Gaussian degrees 1182, 1288. Primitive norm gcd of degree 1338 verified.')


def expand(M, f):
    h, c = f.degree(), f.leading_coefficient()
    g = Poly([f[i]*c**(h-1-i) for i in range(h)]+[1])
    def reduce(t):
        assert t.degree() <= 30
        return Poly([v*c**(30-i) for i, v in enumerate(t.coeffs())]) % g
    for row in M:
        data = [(reduce(s), reduce(t)) for s, t in row]
        for j in range(h):
            A = [s[i] for s, t in data for i in range(h)]
            B = [t[i] for s, t in data for i in range(h)]
            yield A+B
            yield [-z for z in B]+A
            if j+1 < h:
                data = [(W*s % g, W*t % g) for s, t in data]


def exceptional(M):
    goal = next(table([target]))
    for f, rank in zip(factors, ranks):
        rows = list(expand(M, f))
        T = next(expand([goal], f))
        assert len(rows) == 230*f.degree() and len(T) == 182*f.degree()
        before = fmpz_mat(rows).rank()
        after = fmpz_mat(rows+[T]).rank()
        assert before == after == rank
        print('Low-to-high coefficients', list(f.coeffs()), 'ranks', before, after)


if __name__ == '__main__':
    M = matrix()
    print('Twelve direct and reflected equations, divisions and evaluations verified.')
    print('Matrix 115 x 91 with six zero columns.')
    for i, expected in enumerate([(1393, 1640), (1534, 1789)]):
        A = minor(M, i)
        L, H = bounds(A)
        assert (L, H.bit_length()) == expected
        assert all(abs(v) <= H for f in stored(i) for v in f.coeffs())
        print('Minor', i, 'degree bound', L, 'coefficient bound bits', H.bit_length())
    check_gcd()
    exceptional(M)
