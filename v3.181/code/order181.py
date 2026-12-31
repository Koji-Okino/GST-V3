"""Necessary orders for the last profile. Keep the critical point at infinity."""
from collections import Counter
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
from runpy import run_path
here = Path(__file__).resolve().parent
run_path(str(here/'limit.py'))
with redirect_stdout(StringIO()):
    old = run_path(str(here/'wind180.py'))
import sympy as sp

def symmetric(path):
    # Delete the event corresponding to infinity, then split at t=0.
    v = [event for event, *_ in path]
    cut, = [j for j, s in enumerate(v) if s[0] in 'RZ']
    v = v[cut+1:] + v[:cut]
    center = v.index('S3')
    before, after = v[:center], v[center+1:]
    paired = {'B25','B12'}
    if [x for x in before if x in paired] != [x for x in reversed(after) if x in paired]:
        return
    # Reflect for the unique real root of P34 to be positive.
    if 'B34' in before:
        v.reverse()
    return tuple(x for x in v if x in {'B12','B25','B34','B35','S1','S2','S3'})

base = ('S2','B25','B35','S3','B25','S1','B34')
orders = Counter()
cnt = 0
for w in sorted(old['words']):
    if 'B25' not in w:
        continue
    for path in old['walks'](w):
        if old['eligible'](path) and old['winding'](path):
            cnt += 1
            v = symmetric(path)
            if v:
                orders[v] += 1
assert cnt==50
for v,n in sorted(orders.items()):
    print(n, *v)
assert orders=={base:6, ('B12',)+base+('B12',):6,
                ('B12',)+base[:-1]+('B12','B34'):6,
                ('B35',)+base+('B35',):6}
print("Labelled traversals:", cnt, "after reflection constraints:", sum(orders.values()))

# Verify the angular numerator, hyperbolic substitutions and upper bounds.
x,A,B,h,Y,T = sp.symbols('x A B h Y T')
U = A-B
D = (x-A)**2+4*h*h
E = (x-B)**2+9*h*h
C = (A*A-B*B-5*h*h)/(2*U)
assert sp.cancel(E-D-2*U*(x-C))==0
D0 = 2*h*Y*(1+T*T)/T
E0 = 6*h*Y*(1+3*T*T)/(3*T+T**3)
R = T*(5-T*T)/(3+T*T)
assert sp.cancel(E0-D0-2*h*Y*R)==0
assert sp.cancel(1-R-(1-T)**2*(3+T)/(3+T*T))==0
assert sp.cancel(D0-Y**2-4*h**2-(2*h/T-Y)*(Y-2*h*T))==0
print("Angular and strip identities verified.")

# Derivative expansion and even quotient near infinity. Work with v=1/t.
v,q,k,r,l,c,d,s = sp.symbols('v q k r l c d s')
assert sp.cancel(2*A+2*B-C-3*C-10*h*h/U)==0
top = (1-A*v)**2 + 4*h*h*v*v
bottom = (1-B*v)**2 + 9*h*h*v*v
assert sp.cancel(sp.diff((1-C*v)/(top*bottom),v).subs(v,0)-(2*A+2*B-C))==0
assert sp.expand(sp.diff(1-6*q*v**2-4*q*k*v**3,v)+12*q*v*(1+k*v))==0
ratio = (1-6*q*v**2-4*q*k*v**3)/(1-6*r*v**2-4*r*l*v**3)
assert sp.expand(sp.series(ratio,v,0,4).removeO()-(1+6*(r-q)*v**2+4*(r*l-q*k)*v**3))==0
even = ((1+d*v)**2-c*c*v)/((1-v)*(1+s*v))
assert sp.expand(sp.diff(even,v).subs(v,0)-(2*d-c*c-s+1))==0
# Recover the scalar equation (30) by subtracting the two discriminants.
z,scale = sp.symbols('z scale')
den = (z-1)*(z+s)
num = (z+d)**2-c*c*z
diff = sp.discriminant(den+scale*num,z)-sp.discriminant(den-scale*num,z)
assert sp.expand(diff-4*scale*((2*d-c*c)*(s-1)-2*(d*d-s))) == 0
der = sp.expand(den*sp.diff(num,z)-num*sp.diff(den,z))
assert sp.expand(der.coeff(z,2)+2*d-c*c-s+1) == 0
assert sp.expand(der.subs(z,1)+(1+s)*num.subs(z,1)) == 0
assert all(v.count('B12')==2 and v.index('B12') < v.index('B25')
           and max(i for i,t in enumerate(v) if t=='B12') >
               max(i for i,t in enumerate(v) if t=='B25')
           for v in orders if 'B12' in v)
print("Two discriminants, derivative at 1 and infinity, and both P12 orders verified.")
print("Coefficients at infinity verified.")
assert (2*d-c*c-s+1).subs({s:1,d:1}) == 2-c*c

# The sign of the first even correction is negative precisely for a real
# P12 pair and also precisely for a third real pole of N.
kept = {v:n for v,n in orders.items() if ('B12' in v)==(v.count('B35')==3)}
assert kept == {base:6}
print("Surviving real order:", *base, "traversals:", sum(kept.values()))

# Triple and double hyperbolic tangent formulas at the upper graph.
p,k,w,t=sp.symbols('p k w t')
D=k+w
E=k+2*p+w
cubic=((3*p-10)*w**3+(9*k*p-20*k+6*p**2-112*p+288)*w**2
       +(9*k*k*p-10*k*k+12*k*p**2-112*k*p+32*p**2)*w
       +3*k*k*p*(k+2*p))
lhs=4*t/D
rhs=6*t/E
test=(3*lhs+lhs**3)*(1+rhs**2)-2*rhs*(1+3*lhs**2)
assert sp.cancel((test*D**3*E**2/(8*t)-cubic).subs(w,t*t))==0
J=-125*k*k+3*k*p**2-140*k*p+900*k+4*p**2-144*p
assert sp.expand(sp.discriminant(cubic,w)-9216*(k+p**2-4*p)**3*J)==0
assert sp.expand(J.subs(k,9-2*p)+3*(p-3)**2*(2*p+75))==0
assert sp.expand(sp.diff(J,k).subs(k,9-2*p)+1350-360*p-3*p**2)==0
assert (-1350+360*p+3*p**2).subs(p,sp.Rational(10,3))<0
print("Graph, discriminant and sign bounds verified.")
