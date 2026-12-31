"""Exact row 11 obstruction over the integer polynomial ring."""
from pathlib import Path
from runpy import run_path
from functools import reduce
from math import prod

run_path(str(Path(__file__).resolve().with_name("limit.py")))
from flint import fmpz_mpoly_ctx

ctx = fmpz_mpoly_ctx.get(("u","v","w","a","b","z"))
u,v,w,a,b,z = ctx.gens()
Q = (u*(a-u)*(v-w)**2*(z-v)*(z-w)
     - v*(a-v)*(u-w)**2*(z-u)*(z-w)
     - w*(a-w)*(u-v)**2*(z-u)*(z-v))
q0 = Q.subs({"z":0})
q1 = Q.derivative("z").subs({"z":0})
q2 = Q.derivative("z").derivative("z")/2

def r(s):
    return q0/s + q1 + s*q2

assert r(u) == r(v)+r(w)
assert r(u)*(a-v)*(a-w) == (a-u)*(r(v)*(a-w)+r(w)*(a-v))
Y = -a*(v*v+w*w-v-w)+v*w*(v+w)-2*v*w
Z = a*(v+w-2*v*w)+v*w*(v+w)-(v*v+w*w)
det = Y.derivative("a")*Z - Z.derivative("a")*Y
assert det == -(1-v)*(1-w)*(v-w)**2*(v+w)
assert Y-Z == (1-a)*(v-w)**2
assert (w*Y-v*Z).compose(u,v,w,v,b,z) == 0
assert (v*Y-w*Z).compose(u,v,w,w,b,z) == 0
L = (u-v)*(u-w)
assert r(1)*(1-b)*(a-u)-r(u)*(u-b)*(a-1) == (a-u)*(1-u)*L*(b*Z-Y)
print("Interpolation and the three images of the projectivity verified.")

d = u*u*(v*v+w*w)-2*v*v*w*w
e = 2*u*u-v*v-w*w
H = (1-v*v)**2*(u*u-w*w)**2+(1-w*w)**2*(u*u-v*v)**2
J = (b+u)*(b+v)*(b+w)
N = ((r(-u)*(b+v)*(b+w)-r(-v)*(b+u)*(b+w)-r(-w)*(b+u)*(b+v))*(e*b*b-d)
     +2*(e*q1*b+e*q0+d*q2)*J)
assert N.degrees()[4] == 3

def coeff(P,idx,power):
    return ctx.from_dict({k[:idx]+(0,)+k[idx+1:]:c for k,c in P.to_dict().items()
                          if k[idx] == power})

F = sum(coeff(N,4,i)*Y**i*Z**(3-i) for i in range(4))
F1 = F.subs({"a":1})
assert F1 == -2*L*H*(w-1)**3*(v-1)**3*(v+w)**4
G = (F-F1)/((a-1)*L*(v+w))
S = [-v,-w,1]
M = sum(sign*r(s)*(s-a)*prod(Y-t*Z for t in S if t != s)
        for s,sign in zip(S,[1,1,-1]))
W = M/((a-1)*L)
assert G.degrees()[3] == W.degrees()[3] == 3
R = G.resultant(W,"a")/(2*(w-1)**2*(v-1)**2*(v+w)**2)
assert R.degrees() == (15,47,47,0,0,0)
print("Two cubics checked. First reduced resultant degrees 15 47 47.")

# Pair opposite u. Horner reduction at either root t of H=A t^2+B t+D
# represents A^(n-1) times the product by f+g*t, where t=u^2.
opposite = R*R.compose(-u,v,w,a,b,z)
assert all(k[0]%2==0 for k in opposite.to_dict())
n = 15
C = [coeff(opposite,0,2*i) for i in range(n+1)]
A,B,D = [coeff(H,0,i) for i in (4,2,0)]
f,g = C[-2],C[-1]
for i in range(n-2,-1,-1):
    f,g = C[i]*A**(n-1-i)-g*D, f*A-g*B
T = (A*f*f-B*f*g+D*g*g)/A**(n-1)
assert T.degrees() == (0,248,248,0,0,0)
for m,n0 in [(2,9),(4,-5),(-3,7),(2,1)]:
    sub = {"v":m,"w":n0}
    assert T.subs(sub) == H.subs(sub).resultant(R.subs(sub),"u")
P = T/(64*(w-1)**2*(v-1)**2*(w+1)**6*(v+1)**6*(v+w)**24*(v-w)**128)
assert P.degrees() == (0,88,88,0,0,0) and P.total_degree() == 132
assert len(P) == 5941
assert reduce(lambda x,y:x.gcd(y),[coeff(P,2,i) for i in (0,1,2,3,87,88)]) == 16
print("Row 11 obstruction bidegree 88 88, total degree 132, 5941 terms.")
print("Gcd of six coefficients 16. At most 88 choices of w for each v.")
assert len(T)==23389 and H.resultant(R,"u")==T
print("Direct and paired resultants agree in all 23389 nonzero terms.")
