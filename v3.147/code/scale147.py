"""Exclude length two on K_0 = 0. Arithmetic is exact throughout."""
from functools import lru_cache
from hashlib import sha256
from flint import fmpz_poly
from unit145 import ctx, pair, symm, resultant, strip
from scale146 import (u, v, w, r, t, x, y, p, q, I, L, A, B, W, V, G, J,
                      phi, psi, chi, exact, coeff, primitive_equal)

M = exact(I.resultant(L, 4), r**2)
Z = exact(w*phi.compose(v, u, w, r, t)*G + phi*J, w*M)
assert Z.degrees()[3] == 1
Z0, Z1 = coeff(Z, 0), coeff(Z, 1)
assert Z0.degrees()[:3] == (10, 10, 2) and Z1.degrees()[:3] == (12, 12, 3)
primitive_equal(Z0.compose(u, u, w, r, t),
                (w*w-1)*u**2*(u-1)*(u-3)*psi**3*chi)
print("Unit cancellation and diagonal factorization verified. Degrees in w: 2 3.")

# Coefficient rows as in v3.121 (5)-(8). The last component is 1.
alpha, beta = r*u*p, 1-r*v*q
R, S, D, E = [], [], [], []
for N, O in [((t-1)*r*u*x, (1-t)*beta), (t*(alpha-1), t*r*v*y),
             (t*(t-1), t*(t-1))]:
    a0, a1 = pair(L*O*W+2*A*B*(t-1)*N, x, q)
    b0, b1 = pair(I*N*V-2*A*B*t*O, p, y)
    R.append(exact(a0, r*r*x))
    S.append(exact(b1, r*r*y))
    D.append(R[-1]*q-exact(a1, r*r))
    E.append(S[-1]*p-exact(b0, r*r))
C = [2*(r*u*x+beta), -2*(r*v*y+1-alpha), r*((1+u*u)*x-q)-2*beta]
rows = [R, S, D, [r*i for i in D], E, [r*i for i in E], C, [r*i for i in C]]
assert max(z.degrees()[3] for row in rows for z in row) == 2
matrix = [[coeff(z, j) for j in range(3) for z in row] for row in rows]


@lru_cache(None)
def determinant(cols):
    if not cols:
        return ctx.constant(1)
    i = len(cols)-1
    return sum((-1)**(i+j)*matrix[i][k]*determinant(cols[:j]+cols[j+1:])
               for j, k in enumerate(cols) if matrix[i][k])


def minor(j):
    full = determinant(tuple(k for k in range(9) if k != j))
    return exact(full, (2*v-1)*(2*u-1)*v**3*u**3*w**5)


O5, O8 = minor(5), minor(8)
assert O5.degrees()[:3] == (23, 23, 5) and O8.degrees()[:3] == (21, 21, 4)
print("Reduced minors of the 8 by 9 matrix: (23,23,5) (21,21,4).")

# Common coefficient fingerprints for the separate Bareiss check.
for f, expected in zip((Z0, Z1, O5, O8), (
        'ffa94d67291c7aaffff282e8cdeee070075e76a6111003dc100ff8c1297bc54e',
        '874f4c815173fa8723879cb7f6d54b93974c5ebc58dda6281adbe68e269b4590',
        '7c085dace26db0052422620437e0187cdbf3fd099d941bf50b95af7029ce7227',
        'bca7c59dbd1bcb3a7d2e92f9226454dc6e4a29c66a1ad8fb806ad0ccdf16cbac',
), strict=True):
    assert f.degrees()[3:] == (0, 0)
    signed = sorted((i, j, k, int(c)) for (i, j, k, _, _), c in f.terms())
    assert sha256(repr(signed).encode('ascii')).hexdigest() == expected
print('Four signed coefficient lists verified.')

Duv = Z0.resultant(Z1, 2)
assert Duv.degrees()[:2] == (38, 38)
fac = {f.degrees()[0]: f for f, k in Duv.factor()[1] if f.degrees()[0] > 3}
F4, F6, F19 = (fac[n] for n in (4, 6, 19))
e = psi*chi
primitive_equal(Duv, (u-v)*e*e.compose(v, u, w, r, t)*F4**2*F6*F19)
P = Z0.resultant(O8, 2)
Q = exact(Z0.resultant(O5, 2), u-v)
R1 = Z1.resultant(O8, 2)
assert [f.degrees()[:2] for f in (P, Q, R1)] == [(60, 60), (69, 69), (81, 81)]
assert P == P.compose(v, u, w, r, t)
Qsym, Rsym = symm(Q), symm(R1)
assert Qsym.degrees()[0] == 69 and Qsym.total_degree() == 69
assert Rsym.degrees()[0] == 79 and Rsym.total_degree() == 81
print("Before diagonal division: 38 60 70 81. After division: 38 60 69 81. Mixed factors: 4 6 19.")

# The symmetric helpers use the first variable for the sum and second for X.
X = fmpz_poly([0, 1])
products = [X-2, X*X-3*X+1, 4*X*X+1, X*X+4]
computed = {}
for f, degs, powers in [(F4, (262, 316, 58), (20, 6, 16, 0, 0)),
                        (F6, (372, 472, 82), (20, 6, 16, 12, 0)),
                        (F19, (1272, 1516, 249), (86, 23, 48, 20, 2))]:
    n = f.degrees()[0]
    fsym = symm(f)
    assert f.degrees()[:2] == (n, n) and fsym.degrees()[0] == fsym.total_degree() == n
    Y1, Y2 = resultant(fsym, Qsym), resultant(fsym, Rsym)
    computed[n,69],computed[n,79] = Y1,Y2
    h = Y1.gcd(Y2)
    assert (Y1.degree(), Y2.degree(), h.degree()) == degs
    expected = X**powers[0]
    final = []
    for b, power in zip(products, powers[1:]):
        if not power:
            continue
        expected *= b**power
        l = sum(c*(u*v)**i for i, c in enumerate(b.coeffs()))
        g = l.resultant(f, 1).gcd(l.resultant(P, 1))
        assert strip(g, [u, 2*u-1, u*u+1, phi, psi, chi]).total_degree() == 0
        final.append(g.degrees()[0])
    assert h in (expected, -expected)
    print("Factor", n, "symmetric resultant and gcd degrees", *degs,
          "final gcd degrees", *final)
print("All nine product tests exclude length two on K_0 = 0.")
