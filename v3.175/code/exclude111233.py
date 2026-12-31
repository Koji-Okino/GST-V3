"""Exact elimination for the exceptional edge 35, profile 111233422422321."""
from pathlib import Path
from runpy import run_path

# Use the adjacent file even with Python safe-path mode enabled.
run_path(str(Path(__file__).resolve().with_name("limit.py")))
import sympy as s
from functools import reduce
t,x,y,r=s.symbols("t x y r")
G=t**2+x*t+y
D=s.expand((t-1)*G**2)
L=s.rem(D,t**3,t)
H=s.div(D,t**3,t)[0]
N=s.expand(L-t**3*H)
assert s.expand(N**2-D**2+4*t**3*L*H)==0
z=(r+3)/(3*r+1)
assert s.cancel(3-4/(1-r)-2/(1-z))==0
der=s.diff(N,t)
def num(expr, power):
    numerator, denominator = s.together(expr).as_numer_denom()
    assert s.expand(denominator-(3*r+1)**power)==0
    return numerator
e1=N.subs(t,r)
e2=der.subs(t,r)
e3=num(N.subs(t,z),5)
e4=num((z-r)**4*D.subs(t,z)**2 + z**3*der.subs(t,z)**2*(1-r)**4*(1-z)**2,14)
P,Q,R,S=[s.resultant(a,b,y) for a,b in ((e1,e2),(e1,e3),(e2,e3),(e1,e4))]
T=[s.Poly(s.resultant(P,U,x),r,domain=s.QQ) for U in (Q,R,S)]
assert [f.degree() for f in T]==[102,94,268]
g=reduce(s.gcd,T).monic()
assert g==s.Poly(r**12*(r-1)**8*(r+1)**12,r,domain=s.QQ)
print("Nested resultant degrees", [f.degree() for f in T])
print("Monic gcd",s.factor(g.as_expr()))
print("The roots 0, 1, -1 are inadmissible.")
