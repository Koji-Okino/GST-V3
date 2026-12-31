"""Exact checks for GST v3.75. Synthetic tests are explicitly separated."""
from wronskian75 import (E, V, pol, x, prod, wr, common, inputs, screen, classify,
                         kappa, residual, decide, reconstruct, decide_pair, pair_divisions,
                         coprime, qforms)
from itertools import combinations
from sympy import symbols, expand, Matrix, Rational, Integer, gcd
if not __debug__:
    raise RuntimeError("Run without -O")


def rejects(exception, function, *args):
    try:
        function(*args)
    except exception:
        return
    raise AssertionError("expected rejection")


# Section 2. Distinct formal coordinates and formal derivatives.
f = symbols("f1:5")
p = symbols("p1:5")
M = Matrix([[1, u, u**2, v] for u,v in zip(f,p)])
A = (f[1]-f[0])*(f[3]-f[2])
L = (f[2]-f[0])*(f[3]-f[1])
def deriv(g):
    return sum(g.diff(u)*v for u,v in zip(f,p))
assert expand(M.det() - deriv(A)*L + A*deriv(L)) == 0
print("Four-row determinant: symbolic identity passed")

# Section 7. A single four-label system, including a root at infinity.
X, Y = symbols("X Y")
forms = [X**6-2*Y**6, X**6+2*Y**6,
         X**6-2*X**3*Y**3+2*Y**6, X**6+2*X**3*Y**3+2*Y**6, X**6, 2*Y**6]
assert all(gcd(a,b)==1 for a,b in combinations(forms,2))
U,T,Z = [expand(forms[k]*forms[k+1]) for k in (0,2,4)]
assert expand(U**2-T**2+4*Z**2)==0
assert expand(U.diff(X)*T.diff(Y)-U.diff(Y)*T.diff(X)-12*Z*48*X**5*Y**5)==0
# Permute the three matchings. Factors in all three positions may repeat.
products=[pol(v.subs({Y:1,X:x})) for v in (U,T,Z)]
for i,j,k in [(0,1,2),(1,2,0),(2,0,1)]:
    W=wr(products[i],products[j]).exquo(products[k])
    assert W.monic()==pol(x**5) and common([W],10)[1]==5
# Exercise the code at every missing label without assuming the other identities.
for i in V:
    j,k,l,n=[s for s in V if s!=i]
    b=dict(zip([(j,k),(l,n),(j,l),(k,n),(j,n),(k,l)],
               [pol(v.subs({Y:1,X:x})) for v in forms]))
    c={e:1 for e in E}
    c[j,n]=4
    assert residual(b,c,i)==pol(48*x**5)
    b[j,k], b[j,l] = 2*b[j,k], 3*b[j,l]
    c[j,k], c[j,l] = Rational(1,4), Rational(1,9)
    c[min(i,j),max(i,j)] = 5
    assert residual(b,c,i)==pol(40*x**5)
print("Four labels: 15 coprimality, 3 matching choices, 5 labels, 5 rescalings, infinity order 5")

# Exact rational specializations of equation (13). These are point values.
# Generate P by arbitrary minors. Choose nonzero b first, then c=P/b^2.
for r in range(1,9):
    b={e:Integer(1+2*i+r) for i,e in enumerate(E)}
    u={i:Integer(i+r) for i in V}
    z={i:Integer(i*i+r*i) for i in V}
    P={(i,j):u[i]*u[j]*(z[j]-z[i]) for i in V for j in V}
    c={e:P[e]/b[e]**2 for e in E}
    Q=qforms(b,c)
    B=prod(b.values())
    Bi={i:prod(b[e] for e in E if i in e) for i in V}
    for i in V:
        assert prod(Q[i,j] for j in V if j!=i)==kappa(c,i)*B**2/Bi[i]
    for i,j in E:
        assert Q[i,j]==B*P[i,j]/(Bi[i]*Bi[j])
    for aa,ab,bb in [(1,2*r,r*r),(0,0,1),(1,0,1),(0,1,0)]:
        # Q is B times the minors of (u_i/B_i)*(1,z_i).
        t={i:(u[i]/Bi[i])**2*(aa+ab*z[i]+bb*z[i]**2) for i in V}
        s={i:t[i]/kappa(c,i) for i in V}
        for i in V:
            assert sum(P[i,j]*s[j] for j in V)==0
        for i,j,k in combinations(V,3):
            delta=((Q[i,k]**2*t[j]+Q[j,k]**2*t[i]-Q[i,j]**2*t[k])**2
                    -4*Q[i,k]**2*Q[j,k]**2*t[i]*t[j])
            assert (delta==0)==(ab**2==4*aa*bb)
print("Point data: 40 row products, 80 scalings, 160 syzygy rows, 320 discriminants")

# Synthetic root counts. A degree-six polynomial can have 1 to 6 roots.
for N in range(10,61):
    left=N-10
    b={}
    for j,e in enumerate(E):
        d=min(5,left)
        left-=d
        b[e]=pol((x-10*j)**(6-d)*prod(x-10*j-h for h in range(1,d+1)))
    count,edge=screen(b)
    assert count==N
    if N>=52:
        assert edge is not None and sum(f.gcd(f.diff()).degree()==0 for f in b.values())>=2
print("Synthetic root counts: 51/51 from 10 through 60")

# Every feasible pair (total gcd degree, common order at infinity).
for g in range(9):
    for inf in range(g+1):
        w=[pol(x**(g-inf)*(x+j)**(10-g)) for j in V]
        for size in (3,5):
            assert common(w[:size],10)==(pol(x**(g-inf)),inf,g)
            assert classify(w[:size])==("completion" if g==8 else "gcd",g)
rejects(ArithmeticError,classify,[pol(x**9*(x+i)) for i in V])
rejects(ValueError,common,[pol(0)],10)
print("Synthetic gcd and infinity cases: 90/90, two invariant guards")

# Exercise the three extra divisions with an artificial plane vector.
a={i:pol((x+i)**2) for i in V}
v={i:pol(x**22+i) for i in V}
Q={(i,j):a[i]*v[j]-a[j]*v[i] for i in V for j in V if i!=j}
for i,j in E:
    assert pair_divisions(Q,i,j,a[i]*pol(x**8),a[j]*pol(x**8))
    assert not pair_divisions(Q,i,j,a[i]*pol(x**8),a[j]*pol(x**7))
    k=next(k for k in V if k not in (i,j))
    assert not pair_divisions({**Q,(i,k):Q[i,k]+pol(1)},i,j,a[i]*pol(x**8),a[j]*pol(x**8))
print("Synthetic pair test: 10 acceptances, 10 degree and 10 divisibility rejections")

# Genuine sextic inputs for failure branches only.
sample={e:(x+j)**6 for j,e in enumerate(E,1)}
assert decide(sample)==("constants",None)
assert reconstruct(sample) is None and not decide_pair(sample)
for data in [dict(list(sample.items())[1:]), {**sample,E[0]:x**5}, {**sample,E[0]:sample[E[1]]},
             {**sample,E[0]:x**6+0.1}, {**sample,E[0]:"x**6"}]:
    rejects(ValueError,decide,data)
assert inputs({e:pol(f) for e,f in sample.items()})==inputs(sample)
print("Constant rejection: three interfaces passed. Invalid inputs: 5/5")
print("No positive end-to-end example is claimed.")
