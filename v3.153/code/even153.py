"""A sharp all-even example over Q(sqrt(105))."""
import limit
from functools import reduce
from itertools import combinations
from math import prod
from sympy import Poly, Rational, Symbol, sqrt

u = Symbol('u')
w = sqrt(105)
def p(a):
    return Poly(a, u, extension=w)

f = list(map(p, (u+1, u-(w+5)/2, (5*w-63)/8)))
g = list(map(p, ((5*w+63)/8, u+(5-w)/2, u-1)))
K = p(63*u**3-33*w*u**2+525*u+5*w)
N = p(u**2-64)
X = [f[i-2]*g[i-1]-f[i-1]*g[i-2] for i in range(3)]
q = prod(X)
S = [x*x*a*b for x,a,b in zip(X,f,g)]
E = 2*sum(S)+q
assert (N*K)**2 == (E+q)**2-64*E*prod(f+g)
C = [s+(sum(S)+q)*Rational(1,2) for s in S]
assert C[0].eval(8) == 0 and C[1].rem(N).is_zero and C[2].eval(-8) == 0
P = [(C[i-1]*C[i-2]).exquo(N) for i in range(3)]
H = q*K*Rational(1,4)
F = [(sum(P)-2*a+H)*Rational(1,2) for a in P]+[H,p(0)]
assert all((sum(P)-2*P[i])**2-H**2==4*prod(C).exquo(N*N)*S[i] for i in range(3))
assert all(t.degree()<=9 for t in F) and H.degree()==9
assert all(F[i]!=F[j] for i,j in combinations(range(5),2))
assert reduce(Poly.gcd,F)==p(1)
V = [(F[i]-F[j])*(F[j]-F[k])*(F[k]-F[i]) for i,j,k in combinations(range(5),3)]
assert max(t.degree() for t in V)==27
D = reduce(Poly.gcd,V)
assert D.degree()==18 and D== (q*prod(C).exquo(N*N)).monic()
assert D.gcd(D.diff())==p(1)
print("Five distinct primitive binary nonics. No root of the gcd at infinity.")
print("Ten triple products have squarefree gcd of degree 18.")
def sign(x):
    a,b=x.expand().as_coeff_Add()
    b=b.coeff(w)
    assert (a+b*w-x).expand()==0 and a.is_Rational and b.is_Rational
    y=a if a*a>105*b*b else b
    assert y!=0
    return '+' if y>0 else '-'
factors=[]
for i,j in combinations(range(5),2):
    a,b,c=[m for m in range(5) if m not in (i,j)]
    R=reduce(Poly.gcd,(D,F[i]-F[j],F[a]-F[b],F[a]-F[c]))
    if (i,j)==(3,4):
        assert R==p(1)
    else:
        assert R.degree()==2
        factors.append((str(i+1)+str(j+1),R,sign(R.discriminant())))
assert prod(v for _,v,_ in factors)==D
table=dict((lab,t) for lab,t,_ in factors)
assert table['13']==p(u**2+20)
assert table['23']==p(u**2+(35-9*w)*u/8+55-5*w)
print("Quadratic split discriminant signs:",' '.join(k+s for k,v,s in factors))
assert sum(s=='+' for _,v,s in factors)==4
print("Eight distinct real projective roots and five nonreal conjugate pairs.")
