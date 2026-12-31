from local72 import *
import base71
from sympy import symbols, expand, eye
if not __debug__: raise RuntimeError("Enable assertions")
def mat(L,R,d=2):
    return Matrix.hstack(*(vec((f*pol(x**i)).rem(L),L.degree())
                           for f in (-R,pol(1)) for i in range(d+1)))
def stacked(data):
    return Matrix.vstack(*(mat(L,R) for L,R in data))
# Equation (3), first equality, with c_1j = 1.
b1k,b1l,b1m,b2k,b2l,b2m,c2k,c2l=symbols("b1k b1l b1m b2k b2l b2m c2k c2l")
Uk,Ul=b1k*b2l*b2m,b1l*b2k*b2m
Vk,Vl=c2k*b2k*b1l*b1m,c2l*b2l*b1k*b1m
factor=b1m*b2m
def middle(p1k,p1l,p2k,p2l):
    return factor*(p2k*p1l-p2l*p1k)
assert expand(Vk*Ul-Vl*Uk-middle(b1k**2,b1l**2,c2k*b2k**2,c2l*b2l**2))==0
print("Eq. (3), first equality by direct expansion: PASS")
# The second difference is exactly the indicated multiple of (1).
P12,P1k,P1l,P2k,P2l,Pkl=symbols("P12 P1k P1l P2k P2l Pkl")
relation=P12*Pkl-P1k*P2l+P1l*P2k
rhs=-factor*P12*Pkl
delta=middle(P1k,P1l,P2k,P2l)-rhs
assert expand(delta-factor*relation)==0
# Evaluate at the six minors of a generic two-by-four matrix.
top,bottom=symbols("t0:4"),symbols("z0:4")
minors=[top[i]*bottom[j]-top[j]*bottom[i] for i in range(4) for j in range(i+1,4)]
sub=dict(zip((P12,P1k,P1l,P2k,P2l,Pkl),minors))
assert expand(delta.xreplace(sub))==0
assert expand((delta+2*rhs).xreplace(sub))!=0
print("Eq. (3), second equality via (1), generic minors and sign control: PASS")
L=pol(x**6)
R=pol(1+x-x**3+x**5)
u,v=pol(1+x*x),pol(1+x+x*x)
assert R*u-v==pol(x**7)
assert hankel(L,R)==Matrix([[1,0,-1],[0,-1,0],[-1,0,1]])
assert hankel(L,R+pol(x**4)).det()==-1
assert [hankel(L,pol(1+x**j)).rank() for j in range(4)]==[0,1,2,3]
assert candidate(L,pol(1+x*x)) is not None
# Nonprimitive homogeneous pair (x, x+x^2), forced by an exceptional top term.
assert hankel(L,pol(1+x+x**5)).rank()==2
assert candidate(L,pol(1+x+x**5)) is None
print("Repeated modulus, ranks 0 to 3, perturbation and gcd rejection: PASS")
data=[]
for i in range(4):
    L=pol((i+2)*(x-i)**6)
    R=(v*u.invert(L)).rem(L)
    data.append((L,R))
    p,q=candidate(L,R)
    assert u*q==v*p and mat(L,R).rank()==5
assert stacked(data).rank()==5
D,R=combine(data)
assert least_degree(D,R)==2
data[-1]=(L,((v+pol(1))*u.invert(L)).rem(L))
assert all(hankel(*t).rank()==2 and candidate(*t) for t in data)
assert stacked(data).rank()==6
print("Four local lines: agreement rank 5, disagreement rank 6")
for i in range(30):
    L=pol((i+1)*(x-i)**6)
    R=pol(sum(((i+1)**j+j**2-4)*x**j for j in range(6)))
    H=hankel(L,R)
    A=mat(L,R)
    assert A.rank()==3+H.rank()
    for w in H.nullspace():
        p=pol(sum(w[j]*x**j for j in range(3)))
        assert A*w.col_join(vec((p*R).rem(L),3))==Matrix.zeros(6,1)
print("Hankel vs direct remainder equations: 30/30")
# Synthetic sextics satisfying the shared-modulus congruences only.
t=x**6
B={(1,2):pol(t)}
for k in K:
    B[1,k]=pol(1+k*t)
    B[2,k]=pol(1+k*k*t)
for k,l in [(3,4),(3,5),(4,5)]:
    B[k,l]=(B[1,k]*B[2,l]-B[1,l]*B[2,k]).exquo(B[1,2])
C={e:1 for e in E}
assert coprime(B.values()) and all(z.degree()==6 for z in B.values())
for k,l in [(3,4),(3,5),(4,5)]:
    diff=(B[1,k]*B[2,l])**2-(B[1,l]*B[2,k])**2
    assert diff.rem(B[1,2]*B[k,l]).is_zero
data=list(residues(B,C))
A=stacked(data)
M=base71.matrix(B,C)
F=base71.matrix(B,C,True)
assert A.rows==24 and M.rows==42 and F.rows==54
assert A.rank()==M.rank()==F.rank()==Matrix.vstack(A,M,F).rank()
D,R=combine(data)
assert all((R-T).rem(L).is_zero for L,T in data)
assert mat(D,R).rank()==A.rank()==3+min(least_degree(D,R),3)
print("Synthetic sextics, 54/42/24 rows and CRT: rank",A.rank())
D=pol(x**24)
for m in range(13):
    R=pol(1+x**m)
    assert least_degree(D,R)==m
    for d in range(26):
        assert 2*(d+1)-mat(D,R,d).rank()==max(0,d-m+1)+max(0,d-23+m)
print("Abstract dimension formula: 13 indices x 26 degrees = 338/338")
negative={e:(x+i)**6 for i,e in enumerate(E,1)}
assert complete(negative)==base71.complete(negative)==("constants",None)
print("Full procedure on negative input: rejected at constants")
# Evaluate each duplicate before stacking so rank six cannot hide an error.
pairs=[(i,j) for i in K for j in K if i<j]
table={k:(A0,B0) for k,A0,B0,_ in blocks(B,C)}
def ratio(k,L):
    A0,B0=table[k]
    return (-A0*B0.invert(L)).rem(L)
for edge in [(1,2)]+pairs:
    L=B[edge]
    ids=K if edge==(1,2) else edge
    rr=[ratio(k,L) for k in ids]
    assert all(z==rr[0] for z in rr)
    assert mat(L,rr[0]).rank()==3
    assert Matrix.vstack(mat(L,rr[0]),mat(L,2*rr[1])).rank()==6
print("Four repeated conditions: each rank 3, each doubled-residue control rank 6")
# Compare the original three divisibility blocks with a general CRT construction.
# This models congruences only, without requiring sextic product coefficients.
mods=[pol((x-j)**6) for j in range(4)]
for m in range(4):
    vals=[(L,pol(2+x**m)) for L in mods]
    rows=[]
    for indices in [(0,1,2),(0,1,3),(0,2,3),(1,3),(2,3)]:
        rows.append(mat(*combine([vals[j] for j in indices])))
    A=stacked(vals)
    F=Matrix.vstack(*rows[:3])
    M=Matrix.vstack(rows[0],*rows[3:])
    assert A.rank()==M.rank()==F.rank()==Matrix.vstack(A,M,F).rank()==3+m
print("Abstract 54/42/24 comparisons with ranks 3, 4, 5, 6: PASS")
