"""Symbolic checks at the four centers of (12), with no line sampling."""
import limit
from sympy import ZZ
from sympy.polys.rings import ring
from forms import mul, plus, sub, rem

# Work first with two extra indeterminates. Substituting (3) sends
# powers of each two-generator ideal into the corresponding powers.
R, u, v, x, p, q, D, Y = ring('u,v,x,p,q,D,Y', ZZ)
D0 = 1 + v*v
Y0 = (1 + u*u)*x + (1 - 2*u)*p - (1 - 2*v)*q

def specialize(c):
    return R(c).compose({D: D0, Y: Y0})

def check(c, pair, power):
    # Membership in (a,b)^power is a condition on every monomial.
    i, j = (R.gens.index(a) for a in pair)
    assert all(m[i] + m[j] >= power for m in R(c)), (pair, power, c)

A, B = [-u*p, 1], [v*q-1, 1]
G, K = [0, 1], [-1, 1]
I, L = [x, q-x-1, 1], [D*p, Y-D*p-D, D]
W, Z = [u*u*x, -1], [v*v*Y-D, D]
numT = plus(mul(L, L, W), mul([D*D], A, A, I, K))
numU = sub(mul(I, I, Z), mul(B, B, L, G))
assert not numT[0] and not sum(numU) and not numT[5] and not numU[5]
T = numT[1:5]
U = [-sum(numU[:j+1]) for j in range(4)]
V = [0] + sub(T, mul([D], U))
# Before (3), V may have a quartic term. Subtract its coefficient
# times t^2(t-1)^2 to preserve both endpoint values and derivatives.
# After (3) the coefficient vanishes, so this gives exactly (7).
assert not specialize(V[4])
V = sub(V, mul([V[4]], G, G, K, K))[:4]

def column(N, O):
    one = plus(mul(L, O, W), mul([2*D], A, B, K, N))
    two = sub(mul(I, N, Z), mul([2*D], A, B, G, O))
    end = plus(mul([D], A, I, O), mul(B, L, N))
    return [*rem(one, *I), *rem(two + [0]*(6-len(two)), *L), end[0]]

cols = [column(N, O) for N, O in [([0,1],[0]), ([1],[0]),
        ([0],[0,1]), ([0],[1]), ([0,0,1],[0,0,1])]]
rows = list(zip(*cols))
degrees = [max(sum(m) for c in row for m in specialize(c)) for row in rows]
assert degrees == [8, 8, 16, 16, 5]
print('Maximum row degrees in (9) after (3):', *degrees)

for pair in [(x,p), (x,D)]:
    for C in [T, U, V]:
        check(C[0], pair, 2)
        check(C[1], pair, 1)
    for c in rows[-1]:
        check(c, pair, 1)
    # Two zero rows at the center give rank at most two.
    # The constant row of order two occurs in f.
    print(pair, 'constant row in ideal squared, linear row and endpoint in ideal.')

for C in [T, U, V]:
    check(sum(C), (q,Y), 2)
    check(sum(i*a for i,a in enumerate(C)), (q,Y), 1)
for c in cols:
    check(c[0]+c[1], (q,Y), 1)
    check(c[2]+c[3], (q,Y), 1)
# In the basis 1,K,K^2,K^3, every minor using the first row vanishes
# to order two. Only the other minor can contribute a linear term.
print('(q, Y) values in ideal squared, derivatives and both row sums in ideal.')

for C, power in zip([T,U,V], [2,1,2]):
    for c in C:
        check(c, (D,Y), power)
for row in rows:
    for c in row:
        check(c, (D,Y), 1)
print('(D, Y) column orders at least 2, 1, 2 and all entries of (9) in ideal.')

# Count surviving monomials after truncation at orders 2 and 9.
def count(n):
    return sum(i+1 for i in range(n))
bounds = [count(2)-1]*3 + [count(9)-2*count(4)]
assert bounds == [2,2,2,25]
print('Local dimension lower bounds from (12):', *bounds)
