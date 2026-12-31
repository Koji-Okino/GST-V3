"""Exact integer checks. Run on Linux with Python 3.10+."""
import resource
from math import gcd,isqrt,prod
from itertools import combinations
from fractions import Fraction
soft,hard=resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS,(min(v for v in (soft,hard,27500000000) if v>=0),hard))
if not __debug__:raise SystemExit('Enable assertions')

def minors(x,y,h):
    return ((y-x)*(h-x)*(h-y),y*h*(h-y),x*h*(h-x),x*y*(y-x))

def check(x,y,h):
    assert 0<x<y<h and gcd(x,y,h)==1
    v=minors(x,y,h)
    G=gcd(*v)
    p,q,r,s=(a//G for a in v)
    assert p+r==q+s and r*y==q*x+s*h and r*y*y==q*x*x+s*h*h
    if q==r:
        assert x+y==h and 2*q%h==0 and G*2<=h*h
    else:
        w=isqrt(p*q*r*s)
        assert w*w==p*q*r*s
        assert (q-r)*q*x==h*(w-q*s) and (q-r)*r*y==h*(w-r*s)
        def b(n):
            a=n//gcd(n,w)
            assert n%(a*a)==0
            return a
        assert (q-r)*b(q)*b(r)%h==0
        assert h*h<=(q-r)**2*q*r
        assert 1728*G**4<=h**10
    return G,(p,q,r,s)

for t in range(8,30008,30):
    A,B,C,D=7*t+5,8*t+4,4*t,t+3
    x=t*(t-1)*(t+3)*(5*t+3)
    y=(t+3)*(2*t+1)*(13*t*t+14*t+5)
    h=16*t*(t+1)*(2*t+1)*(3*t+1)
    K=prod((t,t-1,t+1,t+3,2*t+1,3*t+1,5*t+3,7*t+5,13*t*t+14*t+5))
    assert check(x,y,h)==(K,(A*A,B*B,C*C,D*D))
    if t==8:print('First family member x y H G',x,y,h,K)
print('Family members checked',1000)
counts=[0,0]
best=Fraction(0)
ties=[]
for h in range(3,201):
    for x,y in combinations(range(1,h),2):
        if gcd(x,y,h)!=1:continue
        G,w=check(x,y,h)
        sym=x+y==h
        counts[sym]+=1
        if sym:continue
        z=Fraction(G**2,h**5)
        if z>best:best,ties=z,[]
        if z==best:ties.append((x,y,h,G,w))
print('Primitive total, asymmetric, symmetric',sum(counts),*counts)
print('Maximum asymmetric G^2/H^5',best)
for row in ties:print('Maximizer',row)
