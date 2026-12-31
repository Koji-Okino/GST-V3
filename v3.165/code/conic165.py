"""Degree calculations and polynomial identities for the normalized test."""
import limit
from itertools import combinations
from math import prod
import sympy as s

def zero(*expressions):
    for expression in expressions:
        assert s.expand(expression) == 0, expression

triples = [(0,1,2), (1,2,0), (2,0,1)]
def pair(i, j):
    return ''.join(sorted((str(i),str(j))))

for word, order, linear, degrees in [
    ("000001222222122","12534",{"12","45"},([2,2,1],[4,4,4],[1,1,1])),
    ("000002221221222","23451",{"14","45"},([2,2,2],[3,4,4],[1,2,2])),
]:
    old = dict(zip((pair(i,j) for i,j in combinations("12345",2)),map(int,word[5:])))
    w = {pair(i+1,j+1):old[pair(order[i],order[j])] for i,j in combinations(range(5),2)}
    assert set(w.values())=={1,2} and {k for k in w if w[k]==1}==linear
    Xd = [w[pair(j+1,k+1)] for i,j,k in triples]
    Wd = [w[pair(i+1,4)]+w[pair(i+1,5)] for i in range(3)]
    Nd = [9-Wd[j]-Wd[k] for i,j,k in triples]
    assert (Xd,Wd,Nd)==degrees
    for label in w:
        v = [int(str(i) in label)-int("5" in label) for i in range(1,5)]
        for i,j,k in triples:
            value = v[j]+v[k]-v[3]
            assert (value==0) == (label in {pair(h+1,l) for h in (j,k) for l in (4,5)})
    print(order,"degrees",Xd,Wd,Nd)

F = s.symbols("x0:3")
H = s.Symbol("H")
C = [F[j]+F[k]-H for i,j,k in triples]
S = [x*(x-H) for x in F]   # T s_i / sqrt(3)
Q0 = 5*H**2-8*sum(c*c for c in C)+3*sum(C)**2
W = s.symbols('W1:4')
N = s.symbols('N1:4')
c = [W[j]*W[k]*N[i] for i,j,k in triples]
d = s.sqrt(3)
G = [2*d*W[i]*N[j]*N[k] for i,j,k in triples]
for i,j,k in triples:
    zero(2*d*C[j]*C[k]-d*(2*S[i]+sum(S))-3*Q0/(4*d),
         prod(W)*G[i]-2*d*c[j]*c[k], G[j]*G[k]-12*prod(N)*c[i],
         C[j]+C[k]-C[i]+H-2*F[i],
         (C[j]+C[k]-C[i])**2-4*S[i]-H**2)
zero(prod(G)-24*d*prod(W)*prod(N)**2)
print("G, C, N and reconstruction identities (24), (34)-(36) verified.")

r,z,u,t,X = s.symbols("r z u t X")
a,b,f,g = s.symbols("a b f g")
Q1 = s.Matrix([[1,t*r],[t*r,t*t*r*r+z*z-r*r]])
O = s.Matrix([[a,-b],[b,a]])
Q2 = O*s.diag(z+r,z-r)*O.T
zero(Q1.det()-z*z+r*r,Q2.det()-(z*z-r*r)*(a*a+b*b)**2,
     s.trace(Q2)-2*z*(a*a+b*b))
Y = s.Matrix([[a,f],[b,g]])
M = s.Matrix([[u,-3*u-3*z/2],[-3*u-3*z/2,u]])
si = sum(M)
zero(si+4*u+3*z,2*u+(si+2*u)+3*z)
conic = 32*u*u+36*z*u+12*z*z-3*r*r
zero(M.det()-3*(z*z-r*r)/4+conic/4, s.discriminant(conic,u)-48*(8*r*r-5*z*z))
assert s.hessian(conic,(r,z,u)).det()!=0
Z = Y.adjugate()*M*Y.adjugate().T
for adjacent in [False,True]:
    if adjacent:
        P,D,entry,rhs = a*a+b*b+f*f+g*g,a*b+f*g,s.trace(Z),3*z*X/2
        weight = {a:3,b:3,f:3,g:3,X:6}
        degree = 7
    else:
        P,D,entry,rhs = f*f+g*g,f*g,Z[0,0],3*X/4
        weight = {f:2,g:2,X:5}
        degree = 5
    A,B = P+6*D,rhs-3*z*D
    zero(entry-rhs-A*u+B)
    norm = 32*B**2+36*z*A*B+(12*z*z-3*r*r)*A**2
    zero(s.resultant(conic,A*u-B,u)-norm)
    weight.update({r:1,z:1,u:1})
    for expr,target in [(A*u-B,degree),(norm,2*degree)]:
        assert {sum(i*j for i,j in zip(powers,weight.values()))
                for powers in s.Poly(expr,*weight.keys()).monoms()}=={target}
    if adjacent:
        at0 = {X:1,z:1,a:1,f:0,b:-s.S.Half,g:-d/2}
        zero(A.subs(at0)+1,B.subs(at0)-3)
    print("Intersection and eliminant degrees:",degree,2*degree)
assert s.discriminant(conic,u).subs({r:0,z:1})<0
print("Matrix, node conic, discriminant and two adjugate relations verified.")
