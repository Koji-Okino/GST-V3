"""Cross-check (4), (7) and (8) without importing the scale checkers.

Use ordinary polynomial remainders in xi, the norm of a linear polynomial
and fraction-free Bareiss elimination. Compare each complete coefficient
list to its SHA-256 digest from the corresponding scale147.py polynomial.
"""
import limit
from hashlib import sha256
from flint import fmpz_mpoly_ctx

ctx = fmpz_mpoly_ctx.get(('xi', 'r', 'u', 'v', 'w'), ordering='lex')
t, r, u, v, w = ctx.gens()


def coefficient(f, index, power):
    return ctx.from_dict({a[:index] + (0,) + a[index+1:]: k
                          for a, k in f.terms() if a[index] == power})


def divide(f, g):
    h, remainder = divmod(f, g)
    assert not remainder
    return h


def bareiss(matrix):
    """Eliminate the first column at each step with exact division."""
    pivot0 = ctx.constant(1)
    sign = 1
    while len(matrix) > 1:
        i = next(i for i, row in enumerate(matrix) if row[0])
        if i:
            matrix[i], matrix[0] = matrix[0], matrix[i]
            sign = -sign
        top = matrix[0]
        pivot = top[0]
        matrix = [[divide(pivot*row[j]-row[0]*top[j], pivot0)
                   for j in range(1, len(matrix))] for row in matrix[1:]]
        pivot0 = pivot
    return sign*matrix[0][0]


def verify(name, f, degrees, count, digest):
    # The common representation sorts exponent triples (u,v,w) with
    # their signed integer coefficients, independently of the ring order.
    assert f.degrees() == (0, 0) + degrees
    records = sorted((i, j, k, int(c)) for (_, _, i, j, k), c in f.terms())
    assert len(records) == count
    assert sha256(repr(records).encode('ascii')).hexdigest() == digest
    print(name, "degrees", *degrees, "terms", count, "coefficient digest matches")


x, p, y, q = 2*u-1, 1+u**2, w*(2*v-1), w*(1+v**2)
K, A, B = t-1, t-r*u*p, t-1+r*v*q
W, V = r*u*u*x-t, K+r*v*v*y
I, L = t*K+r*(t*(q-x)+x), t*K+r*(t*(y-p)+p)

# Evaluate the norm of (I-L)/r = d0+d1*xi at the two roots of I.
d0, d1 = x-p, q-x-y+p
M = d0*d0+d0*d1*(1+r*(x-q))+d1*d1*r*x
assert r*r*M == I.resultant(L, 0)

Pstar = divide(L**2*W+A**2*I*K, r*t)
Qstar = divide(I**2*V-B**2*L*t, r*K)
Dstar = Pstar-Qstar
a, b, c, d = [divide(f.subs({'xi': k}), r) for f in (Dstar, Qstar) for k in (0, 1)]
h1 = divide(coefficient(Dstar, 0, 2), r)
ell = p+q-2*x-2*y
z = h1*(coefficient(Qstar, 0, 2)+ell)-ell*(b-a)
G = a*z-r*h1**2*c
J = b*(z+ell*h1)-r*h1**2*d
Z = divide(w*(v*v-2*v+2)*G+(u*u-2*u+2)*J, w*M)
assert Z.degrees()[1] == 1
verify('Z0', coefficient(Z, 1, 0), (10, 10, 2), 134,
       'ffa94d67291c7aaffff282e8cdeee070075e76a6111003dc100ff8c1297bc54e')
verify('Z1', coefficient(Z, 1, 1), (12, 12, 3), 268,
       '874f4c815173fa8723879cb7f6d54b93974c5ebc58dda6281adbe68e269b4590')

# In lexicographic order xi comes first. Remainders by I and L are
# exactly the univariate remainders since both quadratics are monic.
R, S, D, E = [], [], [], []
for N, O in zip((K*r*u*x, -t*(1-r*u*p), t*K), (-K*(1-r*v*q), t*r*v*y, t*K)):
    rho = (L*O*W+2*A*B*K*N) % I
    eta = (I*N*V-2*A*B*t*O) % L
    assert rho.degrees()[0] < 2 and eta.degrees()[0] < 2
    R.append(divide(rho.subs({'xi': 0}), r*r*x))
    S.append(divide(eta.subs({'xi': 1}), r*r*y))
    D.append(R[-1]*q-divide(rho.subs({'xi': 1}), r*r))
    E.append(S[-1]*p-divide(eta.subs({'xi': 0}), r*r))
C = [2*(r*u*x+1-r*v*q), -2*(r*v*y+1-r*u*p), r*((1+u*u)*x-q)-2*(1-r*v*q)]
T2 = []
for row, degree in zip((R, S, D, E, C), (2, 2, 1, 1, 1)):
    assert max(f.degrees()[1] for f in row) == degree
    for shift in range(3-degree):
        T2.append([coefficient(f, 1, i-shift) for i in range(3) for f in row])
assert len(T2) == 8 and all(len(row) == 9 for row in T2)


def reduced(j):
    det = bareiss([row[:j]+row[j+1:] for row in T2])
    return divide(det, x*y*(u*v)**3*w**4)


verify('O5', reduced(5), (23, 23, 5), 1746,
       '7c085dace26db0052422620437e0187cdbf3fd099d941bf50b95af7029ce7227')
verify('O8', reduced(8), (21, 21, 4), 1215,
       'bca7c59dbd1bcb3a7d2e92f9226454dc6e4a29c66a1ad8fb806ad0ccdf16cbac')
print("Direct remainders, norm and both Bareiss determinants verified.")
