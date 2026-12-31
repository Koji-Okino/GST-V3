"""Polynomial identities for contact forms and the small-gap inequality."""
from pathlib import Path
from runpy import run_path

# Use the adjacent file even with Python safe-path mode enabled.
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from itertools import combinations
import sympy as s

x,y,z,q,r,w=s.symbols('x y z q r w')

def omega(f,variables):
    """Coefficients of the Vandermonde times the interpolating differential."""
    V=s.prod(a-b for a,b in combinations(f,2))
    out=[]
    for variable in variables:
        g=sum(V*s.diff(a,variable)/s.prod(a-b for j,b in enumerate(f) if i!=j)
              for i,a in enumerate(f))
        out.append(s.factor(g))
    return out

f=[0,1,x,y,z]
a,b,c=omega(f,(x,y,z))
V=s.prod(i-j for i,j in combinations(f,2))
wedge=(a*(s.diff(c,y)-s.diff(b,z))+b*(s.diff(a,z)-s.diff(c,x))
       +c*(s.diff(b,x)-s.diff(a,y)))
assert s.expand(wedge+V)==0
print("Contact plane in the normalized chart: OK")

u,v,c=omega([0,x,x*q,1,z],(x,q,z))
A=q*(1-q)*(1+z-x-x*q)/((1-x)*(z-x))
B=q*(1-q)*(1-x*q)/(z*(z-x)*(z-1))
assert s.cancel(u+A*v)==s.cancel(c+x*B*v)==0
assert s.factor(v/(x*x*z*(z-x)*(1-x)*(1-z))) in (1,-1)
assert s.cancel(((z-1)*B)).subs({z:1,x:0})==s.expand(q*(1-q))
print('Triple and marked pair: OK')

u,v,c=omega([0,x,1,1+y,z],(x,y,z))
L,M,N=[s.cancel(a/b) for a,b in [(u,y),(v,x),(c,x*y)]]
assert all(s.denom(a)==1 for a in (L,M,N))
assert all(a.subs({x:0,y:0})!=0 for a in (L,M))
print('Two unmarked pairs: OK')

alpha=[x*q*r*(q-1)*(r-1)*(q-r),(1-x)*r*(r-1)*(1-x*r),
       -(1-x)*q*(q-1)*(1-x*q)]
a=omega([0,x,x*q,x*r,1],(x,q,r))
signs={s.cancel(b/(x**4*t)) for b,t in zip(a,alpha)}
assert signs == {1}
g,h,j=[t.subs(r,q*w) for t in alpha]
beta=[s.cancel(t/q**2) for t in (g,h+w*j,q*j)]
assert all(s.denom(t)==1 for t in beta)
assert beta[-1].subs({x:0,q:0})==1
print('Singleton and triple within the four: OK')

# Compare twice the lower bound with ord Q in the table before (42).
k,l,m,t=s.symbols('k l m t', nonnegative=True)
for residual,bound,slack in [
    (3*l,2*l,l), (k+l,k,k-l), (k+l,l,l-k),
    (k+3*l-4*m,2*l+k-3*m,(k-m)+(l-m)), (3*t,2*t,t)]:
    assert s.expand(2*bound-residual-slack)==0
print("Full local orders for (42): OK")

for gap in range(6,16):
    assert max(0,((gap-6)//2)**2-2)<=gap
print('Gap range 6 through 15: OK')
