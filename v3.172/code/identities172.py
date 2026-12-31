"""Exact algebraic checks. These do not replace the general arguments."""
import limit
from itertools import combinations
from math import prod
import sympy as s

labels=range(1,6)
edges=list(combinations(labels,2))
for t in [*edges,*[(i,) for i in labels]]:
    for u in edges:
        v=sum((1-3*int(i not in u and j not in u))*
              (int(i in t)-int(j in t))**2 for i,j in edges)
        expect=6*int(t==u) if len(t)==2 else (4 if t[0] in u else -2)
        assert v==expect
print('All 150 evaluations of the ten quadrics verified.')

# In one basis the rank-one tests are the two differences of products.
# Test their restrictions after every possible single exchange.
import rank172 as r
def off(v):
    return [v[i]*v[j] for i,j in combinations(range(4),2)]
def products(v):
    return [v[i]*v[5-i] for i in range(3)]
def gradient(v,w):
    return [v[i]*w[5-i]+w[i]*v[5-i] for i in range(3)]
n=0
for J in sorted(r.bases):
    mat=[r.v[t] for t in J]
    # Cramer coordinates multiplied by the same nonzero determinant
    D={t:off([r.det(mat[:j]+[r.v[t]]+mat[j+1:]) for j in range(4)])
       for t in edges if t not in J}
    assert len(D)==6 and r.det(list(D.values()))
    for t,v in D.items():
        assert len(set(products(v)))==1
        assert any(len(set(gradient(v,w)))>1 for w in D.values())
    for h in J:
        assert r.moves[J][h]
        for k in r.moves[J][h]:
            assert r.swap(J,h,k) in r.bases
            n+=1
assert len(r.bases)==185 and n==3840
print('Projected tensor bases and nonzero slopes verified. Directed exchanges',n)

x,y,z=s.symbols('x y z')
coords=s.Matrix([x,y,z])
X=coords.applyfunc(lambda u:u*(u-1))
Y=coords.applyfunc(lambda u:u*u*(u-1))
theta=s.Matrix([1/(u*(u-1)*prod(u-v for v in coords if v!=u)) for u in coords])
assert s.cancel(theta.dot(X))==s.cancel(theta.dot(Y))==0
assert s.cancel(theta.dot(Y.jacobian(coords)*X-X.jacobian(coords)*Y))==1
n,A,b,k,m,e=s.symbols('n A b k m e')
E=10*n-6*A-4*b
g=7*n-3*(A+b)
assert s.expand(2*n+E/2-A-b-(g-A))==0
assert s.expand(g-2*n+b-E/2)==0
assert s.expand(g.subs({n:k*n,A:k*A,b:k*b})-k*g)==0
assert s.expand(e*(m-1)+e-1-(e*m-1))==0
print('Cover degrees, contact bracket and moment degrees verified.')

for j in range(1,33):
    r0=s.Rational(2*j+1,2)
    assert all(2*j+1-2*i>=0 for i in range(j+1))
    assert 2*j+1-2*(j+1)==-1
    assert s.binomial(r0,j+1)==s.binomial(2*j+2,j+1)/4**(j+1)
    assert s.binomial(r0,j+1)>0
print('First negative power and its nonzero binomial coefficient for s = 1 through 32.')

# For m=s+1, compare the successive ratios of the odd-factor
# product and the central binomial expression in the proof of (44).
m=s.symbols("m",integer=True,positive=True)
assert s.cancel((2*m+1)/(2*m+2)-(2*m+2)*(2*m+1)/(4*(m+1)**2))==0
assert s.binomial(s.Rational(1,2),1)==s.binomial(2,1)/4
print('Initial value and successive ratios in the proof of (44) agree symbolically.')

a,b,c,d,e,f=s.symbols('a b c d e f')
assert s.expand(s.resultant(a*x*x+b*x+c,d*x*x+e*x+f,x)-
                ((a*f-c*d)**2-(a*e-b*d)*(b*f-c*e)))==0
print('Binary quadratic resultant verified symbolically.')
