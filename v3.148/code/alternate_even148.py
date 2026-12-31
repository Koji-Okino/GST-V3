"""Exact independent verification of the Q>0 theta=1 pencil and bidegree identity."""
import limit
import sympy as S
from itertools import permutations

X,Y,Z,H,T,U,V,W=S.symbols('x y z h s u v r')
coords=(X,Y,Z,H)
a,b,c=[m**2-H**2 for m in coords[:3]]
Q0=5*H**2-X**2-Y**2-Z**2+2*(X*Y+Y*Z+Z*X)
F0=(((a-b-c)**2-4*b*c-Q0**2)/4).expand()
for i,j,k in permutations(coords[:3]):
    for sign in (-1,1):
        assert S.expand(F0.subs(i,sign*H)-(j+sign*H)*(k+sign*H)*((j-k)**2-4*H**2))==0
L0=X-Z-2*H
A0=2*H**2-X**2+X*Y+X*Z+Y*Z
B0=A0+X**2-Y**2
R0=(Z+H)*(Y**2-H**2)
K0=R0+L0*A0
P0=5*(Z+H)-2*Y
assert S.expand((F0+P0*R0).subs(X,Z+2*H))==0
J0=S.exquo(F0+P0*(K0+T*L0*Q0),L0,X)
assert S.expand(J0.subs({X:H,Z:-H})-(Y**2-H**2)*((2*T+1)*Y-3*H))==0
assert S.expand(Q0.subs({X:H,Z:-H})-(H**2-Y**2))==0
labels=[]
for h0,u0,v0 in [(0,1,0),(1,-1,1),(1,1,-1)]:
    for idx in range(3):
        k=[u0]*3+[h0]
        k[idx]=v0
        labels.append(dict(zip(coords,k)))
assert [Q0.subs(p) for p in labels]==[0]*9
assert [A0.subs(p) for p in labels]==[1]+[0]*8
assert [B0.subs(p) for p in labels]==[0,1]+[0]*7
assert [i for i,p in enumerate(labels) if L0.subs(p)==0]==[1,3,8]
assert all(K0.subs(p)==0 for p in labels)
assert all(S.diff(K0,v).subs(labels[i])==0 for v in coords for i in (1,3,8))
print('Plane factors, cubic pencil, contact and all 9 label evaluations checked.')
E0=U**2*V*(3-4*V)
E1=(1-V)*(V+(8*V-1)*U)+(1-4*V)*U**2
E2=(1-V)*(5*(V+U)-3)-2*U**2
def poly(T0):
    return S.Poly(T0,*coords,domain=S.ZZ)
A,B,Q,K,L,F=map(poly,[A0,B0,Q0,K0,L0,F0])
def homogenize(eq,degree):
    return sum(c*A**i*B**j*Q**(degree-i-j) for (i,j),c in S.Poly(eq,U,V).terms())
M=L**2*homogenize(E0,4)-L*K*homogenize(E1,3)+K**2*homogenize(E2,2)
N=M.exquo(F)
assert M.total_degree()==10 and N.total_degree()==6 and M==N*F
print('Eliminate s. Degree 10 pullback divisible by F. Terms in the dividend and quotient',len(M.terms()),len(N.terms()))
E=E0+T*E1+T**2*E2
D=16*V**3-12*V**2+W*(15*V+1)
quart=-W*(V-1)*D
assert S.expand(S.discriminant(E,U)-quart.subs(W,T*(T+1)))==0
assert D.subs(V,1)==16*W+4
assert S.expand(S.discriminant(D,V)+432*W*(4*W+1)*(125*W-16))==0
assert S.expand(S.discriminant(quart,V)+6912*W**7*(4*W+1)**3*(125*W-16))==0
print('Both discriminant identities verified.')
