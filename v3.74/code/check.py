"""Exact algebra checks for the quartic, examples, degree formulas and decision code."""
from rank74 import E, pol, x, decide, classify
from rank73 import system, scaled, edges
from local72 import residues
from itertools import product, combinations
from math import prod
from sympy import Matrix, Rational, symbols, expand, zeros, eye, Poly
if not __debug__:
    raise RuntimeError("Run without -O")


def phi(y):
    return 30*sum(t**4 for t in y)-7*sum(t**2 for t in y)**2


def ratio(v):
    assert sum(v) == 0
    return Rational(sum(t**4 for t in v), sum(t**2 for t in v)**2)


def node(e):
    return Matrix([3 if i in e else -2 for i in range(1, 6)])


cases = [[4,-1,-1,-1,-1], [3,3,-2,-2,-2], [0,0,0,1,-1], [0,1,1,-1,-1]]
assert [ratio(v) for v in cases] == [Rational(13,20), Rational(7,30),
                                     Rational(1,2), Rational(1,4)]
assert phi(Matrix(cases[0])/5) == 8
print("Extremal ratios 4/4; singleton coefficient 8")

X,Y,t,u = symbols("X Y t u")
z = symbols("z1:6")
P = phi(z)
grad = [P.diff(w) for w in z]
w = Matrix([*z[:4],-sum(z[:4])])
for e in E:
    v = node(e)
    assert phi(v) == 0
    assert [g.subs(dict(zip(z,v))) for g in grad] == [720]*5
    f = Poly(expand(phi(u*v+t*w)), t)
    assert f.nth(0) == f.nth(1) == 0 and f.nth(2) != 0
print("Centered double points and ambient gradients 10/10")

exps = [a for a in product(range(5), repeat=4) if sum(a) == 4]
M = Matrix([[a[j]*prod(v[k]**(a[k]-int(j==k)) for k in range(4))
             if a[j] else 0 for a in exps]
            for v in map(node,E) for j in range(4)])
rows = [*range(29), 30, 31, 32, 34, 36]
minor = M.extract(rows,range(34)).det(method='domain-ge')
assert minor == -(2**26)*(5**77)
p = Poly(phi(w), *z[:4])
coeffs = Matrix([p.coeff_monomial(a) for a in exps])
assert M.shape == (40,35) and M*coeffs == zeros(40,1) and coeffs != zeros(35,1)
print("Quartic matrix 40 x 35; rank 34; designated minor = -2^26 * 5^77")

for s in [1,2,3,6]:
    U,W = X**s,Y**s
    y = U**2*node((3,4))+U*W*(node((1,3))-node((2,4)))+W**2*node((1,2))
    b = {(1,2):U, (3,4):W, (1,3):U-W, (2,4):U+W}
    assert all(expand(y[i-1]-y[j-1]) != 0 for i,j in E)
    for e,L in b.items():
        for i,j in E:
            if (i in e) == (j in e):
                assert Poly(y[i-1]-y[j-1],X,Y).rem(Poly(L,X,Y)).is_zero
    assert expand(phi(y)-75000*prod(b.values())**2) == 0
    # Impose an extra common zero on the first modulus and a new one away
    # from the original moduli. Check the divide-first identity exactly.
    H = X*(X+2*Y)
    B = (U*H)*W*(U-W)*(U+W)
    assert expand(phi(H*y) - 75000*(H*B)**2) == 0
print("Equality examples 4/4; added common factors 4/4 (including infinity)")

alphas = symbols("a1:6")
q = sum(alphas)
d = {(i,j):q-alphas[i-1]-alphas[j-1] for i,j in E}
assert expand(sum(d.values())-6*q)==0
for i,j in E:
    deg = sum(d[e] for e in edges((i,j)))
    assert expand(deg-2*q-alphas[i-1]-alphas[j-1]) == 0
    assert expand(deg+sum(alphas[k-1]-t for k in range(1,6) if k not in (i,j))
                  -3*q+3*t)==0
for i in range(1,6):
    for e in E:
        assert any(i in p and e not in edges(p) for p in E)
print("Weighted degree identities 10/10; row gcd incidences 50/50")

# Every coefficient, including the signs, in (4).
a = symbols("u1:6")
b = symbols("v1:6")
Q = {(i,j):a[i-1]*b[j-1]-a[j-1]*b[i-1] for i,j in E}
D = {(i,j):Q[i,j]*prod(a[k-1] for k in range(1,6) if k not in (i,j)) for i,j in E}
for i,j,k in combinations(range(1,6),3):
    assert expand(D[i,j]+D[j,k]-D[i,k]) == 0
print("Additivity for generic minors 10/10")

# Synthetic inputs test assembly only. They are not solutions of (1).
sample = {e:(x+i)**6 for i,e in enumerate(E,1)}
b = {e:pol(f) for e,f in sample.items()}
c = {e:1 for e in E}
M = system(b, scaled(b,c), (1,2))
for j in range(6):
    left,right = (pol(x**j),pol(0)) if j<3 else (pol(0),pol(x**(j-3)))
    direct = []
    for L,R in residues(b,c):
        rem = (right-left*R).rem(L)
        direct.extend(rem.nth(i) for i in range(6))
    assert M[:,j] == Matrix(direct)
print("Global matrix assembly vs direct remainders 144/144")
assert decide(sample) == ("constants",None)
for bad in [dict(list(sample.items())[1:]),dict(sample)|{E[0]:x**5},
            dict(sample)|{E[0]:sample[E[1]]}]:
    try:
        decide(bad)
    except ValueError:
        pass
    else:
        raise AssertionError("invalid input accepted")
print("Constant rejection 1/1; invalid inputs 3/3")
for r in [5,6]:
    m = zeros(24,6)
    m[:r,:r] = eye(r)
    assert classify(m) == (("completion" if r==5 else "global"),r)
try:
    classify(zeros(24,6))
except ArithmeticError:
    pass
else:
    raise AssertionError("missing invariant guard")
print("Synthetic matrix branches: ranks 5 and 6, invariant guard below 5")
print("No positive end-to-end sextic example is claimed.")
