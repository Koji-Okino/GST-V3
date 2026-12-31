"""Two coprime constraints for row 11 in Z[v,w].
First rebuild Q, Y, Z, H, G and W as in GST v3.195, Section 6.
"""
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

# The determinant at the selected root z=1.
lam = 4*q1 - r(u) - r(1)
mu = r(u) - r(1)
C = (v-w)**2
Delta = (1-v*v)*(1-w*w)
tau = (1-u)*(1-v)*(1-w)
S = (v*v-w*w)**2
assert Z-Y == (a-1)*C
A = r(u)*(1-v)*(1-w)-r(v)*(1-u)*(1-w)-r(w)*(1-u)*(1-v)
assert A == (a-1)*L**2*C
# A=tau*E, B=Delta*Theta
B = (2*r(1)*(2-v*v-w*w)-4*q2*Delta
     -2*r(v)*(1+v)*(1-w*w)-2*r(w)*(1+w)*(1-v*v))
Pp = (1+v)*(1+w)
D = (8*(1-u)**2*S*(r(1)/L)**2
     +(a-1)**2*L**2*C**2*Pp**2
     -(a-1)*(1-u)*C*Pp*B
     -(1-u)*Pp*Delta*(lam*C+mu*Z))
# Clear the original rational equation independently, including (1-b)=(Z-Y)/Z.
nume = (8*S*r(1)**2*tau**2*(1-a)*(Z-Y)
        - A*((B*tau-A*Delta)*Delta*(1-a)*(Z-Y)
             -lam*tau*Delta**2*(Z-Y)+mu*Z*tau*Delta**2*(1-a)))
assert nume == D*L**2*(1-v)**2*(1-w)**2*(1-a)*(Z-Y)
assert D.degrees() == (4,8,8,2,0,0) and len(D) == 745
print("Determinant equation at 1 verified. Quadratic in a, 745 terms.")

R2 = W.resultant(D,"a")
assert R2.degrees() == (14,38,38,0,0,0) and len(R2)==13551
print("Resultant of W and the quadratic: degrees 14 38 38, 13551 terms.")

def eliminate(X):
    # Evaluate Res_u(H,X) using opposite roots of H, as in v3.195.
    n = X.degrees()[0]
    opposite = X*X.compose(-u,v,w,a,b,z)
    assert all(k[0]%2==0 for k in opposite.to_dict())
    c = [coeff(opposite,0,2*i) for i in range(n+1)]
    A,B,D = [coeff(H,0,i) for i in (4,2,0)]
    f,g = c[-2],c[-1]
    for i in range(n-2,-1,-1):
        f,g = c[i]*A**(n-1-i)-g*D, f*A-g*B
    T = (A*f*f-B*f*g+D*g*g)/A**(n-1)
    for m,n0 in [(2,9),(4,-5),(-3,7),(2,1)]:
        sub = {"v":m,"w":n0}
        assert T.subs(sub) == H.subs(sub).resultant(X.subs(sub),"u")
    return T

P = eliminate(R)/(64*(w-1)**2*(v-1)**2*(w+1)**6*(v+1)**6*(v+w)**24*(v-w)**128)
assert P.degrees() == (0,88,88,0,0,0) and P.total_degree() == 132 and len(P)==5941
T2 = eliminate(R2)
assert T2.degrees()==(0,208,208,0,0,0) and T2.total_degree()==296 and len(T2)==29161
P2 = T2/(4*(v-w)**60*(v+w)**16*((v-1)*(w-1))**16*((v+1)*(w+1))**14)
assert P2.degrees()==(0,102,102,0,0,0) and P2.total_degree()==160 and len(P2)==8629
# The univariate content check in v3.195 and the bivariate test here
# involve different sets of polynomials.
assert reduce(lambda x,y:x.gcd(y),[coeff(P,2,j) for j in (0,1,2,3,87,88)])==16
print("Gcd of six coefficients of Pi in Z[v] is 16.")
assert P.gcd(P2)==1
print("Integer gcd 1. Bidegrees 88 88 and 102 102, terms 5941 and 8629.")
print("At most",2*88*102,"ordered pairs and",8*88*102,"ordered triples.")

# Orders at excluded points. Translate each variable separately by
# Horner evaluation, so no expansion in the six variables is needed.
from flint import fmpz_poly

def translate(rows, shift):
    out=[]
    for row in rows:
        p=fmpz_poly(row)(fmpz_poly([shift,1]))
        out.append([p[k] for k in range(len(row))])
    return list(map(list,zip(*out)))

def orders(poly):
    d=poly.degrees()[1]
    mat=[[0]*(d+1) for _ in range(d+1)]
    for k,c in poly.to_dict().items():
        mat[k[1]][k[2]]=c
    def ord_at(t):
        T=translate(translate(mat,t),t)
        return min(i+j for i,row in enumerate(T) for j,c in enumerate(row) if c)
    return (ord_at(0),ord_at(1),ord_at(-1),2*d-poly.total_degree())

p,q=orders(P),orders(P2)
assert p==(44,36,20,44) and q==(44,48,40,44)
bound = 2*88*102-sum(x*y for x,y in zip(p,q))
assert bound==11552
print("Orders at 0, 1, -1 and infinity:",p,q)
print("After excluded points, at most",bound,"ordered pairs and",4*bound,"ordered triples.")
