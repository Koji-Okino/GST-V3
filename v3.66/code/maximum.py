"""Exact Bernstein certificate for the real maximum. Python 3.10+, NumPy, SymPy."""
import resource
soft,hard=resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS,(min(v for v in (soft,hard,27500000000) if v>=0),hard))
if not __debug__: raise SystemExit("Enable assertions")
import numpy as np
import sympy as s
from itertools import combinations,product
from math import prod,comb,lcm
from fractions import Fraction as R
x,y,z,t=s.symbols("x y z t")
T=(0,x,y,z,1)
V=prod(j-i for i,j in combinations(T,2))
def e(k):return sum(prod(c) for c in combinations(T,k))
Q=e(1)**4-5*e(1)**2*e(2)+4*e(2)**2+6*e(1)*e(3)-15*e(4)
W=V*Q
F=t**3*(1-t*t)**2*(4*t**4-7*t*t+4)/4096
def P(u):return ((44*u-91)*u+63)*u-12
assert s.expand(W.subs({x:(1-t)/2,y:s.Rational(1,2),z:(1+t)/2})-F)==0
assert s.expand(F.diff(t)-t*t*(t*t-1)*P(t*t)/4096)==0
L,U=R(1,2),R(3,5)
for _ in range(100):
    m=(L+U)/2
    if P(m*m)<0:L=m
    else:U=m
assert P(L*L)<0<P(U*U)
low=L**3*(1-U**2)**2*(4*U**4-7*U**2+4)/4096
high=U**3*(1-L**2)**2*(4*L**4-7*L**2+4)/4096
assert low>R(44437,10**9)
for label,a,b in [('t',L,U),('M',low,high)]:
    print(label,'bounds in units of 10^-18:',int(a*10**18),int(b*10**18)+1)
assert R('3.288308819021')**14*high<768<R('3.288308819022')**14*low
print('3.288308819021 < K < 3.288308819022')
# Tensor Bernstein coefficients on the unit cube, all scaled by scale.
D=lcm(*(comb(8,i) for i in range(9)))
scale=D**3
C=np.array([[D*comb(i,j)//comb(8,j) for j in range(9)] for i in range(9)],dtype=object)
H=np.array([[comb(i,j)*2**(8-i) for j in range(9)] for i in range(9)],dtype=object)
def transform(A,M,axis):
    return np.moveaxis(np.tensordot(M,A,axes=([1],[axis])),0,axis)
def tensor(f):
    A=np.zeros((9,9,9),dtype=object)
    for ind,v in s.Poly(f,x,y,z).terms(): A[ind]=int(v)
    for i in range(3): A=transform(A,C,i)
    return A
def children(A):
    parts=[A]
    for i in range(3):
        parts=[transform(B,M,i) for B in parts for M in (H,H[::-1,::-1])]
    return parts
# On the central box prove negative definiteness of each elevated Hessian
# control matrix. Outside it either exclude order, bound W.
bounds=((57,58),(127,129),(198,199))
assert 57<128*(1-U)<128*(1-L)<58
def restrict(A,i,a,b):
    # affine pullback from [0,1] to [a/256,b/256], by blossom
    M=np.array([[sum(comb(j,k)*b**k*(256-b)**(j-k)*comb(8-j,l-k)*a**(l-k)*(256-a)**(8-j-l+k)
        for k in range(max(0,l+j-8),min(l,j)+1)) for l in range(9)] for j in range(9)],dtype=object)
    return transform(A,M,i)
def central(f):
    A=tensor(f)
    for i,(a,b) in enumerate(bounds):A=restrict(A,i,a,b)
    return A
def concave(parts,d=0):
    a,b,c,e,f,g=parts
    if a.min()>0 and (a*e-b*b).min()>0 and (a*e*g+2*b*c*f-a*f*f-e*c*c-g*b*b).min()>0:return 1
    assert d<7
    return sum(concave(p,d+1) for p in zip(*(children(A) for A in parts)))
axes=(x,y,z)
assert concave([central(-W.diff(axes[i],axes[j])) for i in range(3) for j in range(i,3)])==1
print("Central Hessian controls: 729 passed")
counts=[0]*3
def visit(A,p,d):
    i,j,k=p
    if i>j or j>k:counts[0]+=1;return
    if max(A.flat)*10**9<=44437*(scale<<(24*d)):counts[1]+=1;return
    if all(a*2**d<=v*256 and (v+1)*256<=b*2**d for v,(a,b) in zip(p,bounds)):
        counts[2]+=1;return
    assert d<18
    for B,q in zip(children(A),product(range(2),repeat=3)):
        visit(B,tuple(2*v+r for v,r in zip(p,q)),d+1)
visit(tensor(W),(0,0,0),0)
print('leaves by order, value, central:',counts)
print('Maximum certificate passed.')
