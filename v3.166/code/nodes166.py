"""Exact algebra for the middle interval, node gcds and symmetric square."""
import limit
from itertools import combinations, product
from math import prod
import sympy as s


def zero(*expressions):
    for expr in expressions:
        assert s.expand(expr) == 0, expr


u, b, c, h = s.symbols("u b c h")
X, Y = 1/u-b, u-c
A, B = 2*X+Y, X+2*Y
f = X**2+X*Y+Y**2-h
W = X**2+7*X*Y/4+Y**2-h/2
zero(4*(f+h)-B**2-3*X**2, 4*(f+h)-A**2-3*Y**2,
     s.diff(f,u)-(B-A/u**2),
     s.diff(f,u,2)-2*(1-u**-2+u**-4)-2*A/u**3,
     s.diff(f,u).subs(c,u+X/2)+3*X/(2*u**2),
     s.diff(f,u).subs(b,1/u+Y/2)-3*Y/2,
     1-u**-2+u**-4-(u**-2-s.S.Half)**2-s.Rational(3,4),
     4*W-2*f-A*B)
x,y,z,w = s.symbols("x y z w")
P, D = x+y, z+w
q = (3*P**2-4*P*D+5*(x-y)**2-4*(z-w)**2)/12
r = (3*D**2-4*P*D+5*(z-w)**2-4*(x-y)**2)/12
zero(*[e.subs(w,P-z) for e in
       (5*q+4*r+3*x*y,4*q+5*r+3*z*w,
        x-D+y,y-D+x,P-z-w,P-w-z)])
print("Middle interval: square completions, derivatives and signs verified.")

triples = [(0,1,2),(1,2,0),(2,0,1)]
F, H = [x-w,y-w,-w], z-w
zero(*[F[j]+F[k]-H-value for (i,j,k),value in
       zip(triples,(y-D,x-D,P-D))])
for profile,order,degrees in [
    ("000001222222122","12534",([2,2,1],[4,4,4],[1,1,1])),
    ("000002221221222","23451",([2,2,2],[3,4,4],[1,2,2])),
]:
    old = dict(zip(combinations("12345",2),map(int,profile[5:])))
    def weight(i,j):
        return old[tuple(sorted((order[i],order[j])))]
    dx = [weight(j,k) for i,j,k in triples]
    dw = [weight(i,3)+weight(i,4) for i in range(3)]
    dn = [9-dw[j]-dw[k] for i,j,k in triples]
    assert (dx,dw,dn)==degrees and weight(3,4)==1
    dg = 18-sum(dw)
    assert dg==sum(dx)+1 and all(dw[i]+dn[j]+dn[k]==dg for i,j,k in triples)
    dj = 8-sum(dx)
    assert 2*(dg+1)==dg+sum(dg-2*d for d in dx)==2*(sum(dn)+1+dj)
    print(order,"degrees of G, Delta and square quotient:",dg,2*(dg+1),2*dj)

# At most one W and at most one N vanish. A double N is allowed.
cases = 0
for vw in product(range(2),repeat=3):
    if sum(vw)>1:
        continue
    for vn in product(range(3),repeat=3):
        if sum(t>0 for t in vn)>1:
            continue
        vg = [vw[i]+vn[j]+vn[k] for i,j,k in triples]
        for i,j,k in triples:
            if vg[i]==0:
                assert min(vg[j],vg[k])==vn[i]
        cases += 1
assert cases==28
print("Local orders when the third G is a unit:",cases,"patterns verified.")

S = s.symbols("s1:4")
X,r = s.symbols("X r")
e = sum(S)
s2 = sum(a*b for a,b in combinations(S,2))
G = [2*a+e+3*X*z for a in S]
node = dict.fromkeys(S,-3*X*z/5)
zero(*[g.subs(node) for g in G],
     (2*sum(a*a for a in S)-e**2-3*X**2*(r*r-z*z)).subs(node)
     -3*X**2*(16*z*z-25*r*r)/25)
zero(e**2-4*s2-2*sum(a*a for a in S)+e**2)
R0 = 3*(2*e*z+X*(2*z*z+r*r))
zero((e+3*X*z)**2-4*s2-X*R0-(e**2-4*s2-3*X**2*(r*r-z*z)))
for i,j,k in triples:
    zero((G[i]*G[j]+G[i]*G[k]-G[j]*G[k])**2-8*S[i]*prod(G)
         -((e+3*X*z)**2-4*s2)**2+64*(2*e+3*X*z)*prod(S))
zero(12**2*4/s.sqrt(3)-8*24*s.sqrt(3))
print("Common zero and all three expansions of the symmetric square verified.")
