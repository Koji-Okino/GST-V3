"""Exact checks. Python 3.10+, Linux or WSL."""
import resource
from fractions import Fraction as R
from math import gcd,isqrt
from itertools import combinations
soft,hard=resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS,(min(a for a in (soft,hard,27500000000) if a>=0),hard))
if not __debug__: raise SystemExit("Enable assertions")
def P(t):
    a=0
    for c in [48,-72,-200,612,-640,306,-50,-9,3]: a=a*t+c
    return a
def D(t):return 4*t-2*t*t-1
def E(t):return 1-2*t+2*t*t
def Y(t):return (1-2*t)*E(t)/(t*(1-2*t*t))
def F(t):return t*(1-2*t*t)*(Y(t)*(1-Y(t)))**2
def num(t):return ((1-t)*(1-2*t)*D(t)*E(t))**2
def den(t):return t**3*(1-2*t*t)**3
# Polynomial identities via interpolation, degree <=20 after clearing denominators.
for i in range(21):
    t=R(i)
    assert 4096*(1+t)**8*P((1+2*t)/(4+4*t))==sum(c*t**j for j,c in enumerate(
        [1849,8706,14868,8568,-6320,-13728,-9792,-3456,-512]))
    from math import prod
    factors=[1-t,1-2*t,D(t),E(t)]
    derivatives=[-1,-2,4-4*t,4*t-2]
    dn=2*prod(factors)*sum(derivatives[j]*prod(factors[:j]+factors[j+1:]) for j in range(4))
    dd=3*t*t*(1-2*t*t)**2*(1-6*t*t)
    assert dn*den(t)-dd*num(t)==prod(factors)*P(t)*t**2*(1-2*t*t)**2
    assert t*(1-2*t*t)-(1-2*t)*E(t)==(1-t)*D(t)
    x=t*(1-2*t)*D(t);y=(1-2*t)*E(t);h=t*(1-2*t*t)
    assert h-x==2*t*(1-t)*E(t) and y-x==(1-t)*(1-2*t)*(1-2*t*t)
    v=((y-x)*(h-x)*(h-y),y*h*(h-y),x*h*(h-x),x*y*(y-x))
    assert v==tuple(v[1]*a for a in (2*(1-t)**2,1,2*t*t,(1-2*t)**2))
lo,hi=R(3,8),R(2,5)
assert P(lo)>0>P(hi) and F(lo)==R(354025,21024576)>R(1,64)
for i in range(100):
    t=(lo+hi)/2
    if P(t)>0:lo=t
    else:hi=t
assert R('0.375097356127')<lo<hi<R('0.375097356128')
assert int(lo*48)==int(hi*48) and (lo*48).denominator>1
# D increases, E decreases on this interval.
L=((1-hi)*(1-2*hi)*D(lo)*E(hi))**2/(hi**3*(1-2*lo*lo)**3)
U=((1-lo)*(1-2*lo)*D(hi)*E(lo))**2/(lo**3*(1-2*hi*hi)**3)
assert R('2.986417421906')**5*U<4<R('2.986417421907')**5*L
for name,a,b in [('tau',lo,hi),('maximum',L,U)]:
    print(name,'bounds in units of 10^-20:',int(a*10**20),int(b*10**20)+1)
print('2.986417421906 < C* < 2.986417421907')
def test(x,y,h):
    assert 0<x<y<h and gcd(x,y,h)==1
    a=((y-x)*(h-x)*(h-y),y*h*(h-y),x*h*(h-x),x*y*(y-x))
    G=gcd(*a)
    p,q,r,s=(v//G for v in a)
    if q==r:
        assert 2*G<=h*h
        return G,0
    if q<r:x,y,p,q,r,s=h-y,h-x,s,r,q,p
    d=q-r
    n,rem=divmod(d*d*q*r,h*h)
    assert rem==0 and n>=2 and 1728*n*G**4<=h**10
    if n==2:
        w=isqrt(p*q*r*s)
        assert w*w==p*q*r*s and gcd(d,2*p*q*r*s)==1
        u,rem=divmod(p*q+s*r+2*w,d*d)
        assert rem==0 and u*(u-1)==2*isqrt(u*(u-1)//2)**2
    if G*G*64>h**5:
        assert n==2 and u==2
        t=R(isqrt(2*r*q),2*q)
        assert 2*t*t*q==r and D(t)>0 and 2*t<1
        assert R(y,h)==Y(t) and R(x,h)==(1-2*t)*D(t)/(1-2*t*t)
        assert R(G**2,h**5)==F(t)<U
    return G,n
counts=[0]*4
best=R(0)
for h in range(3,201):
    for x,y in combinations(range(1,h),2):
        if gcd(x,y,h)!=1:continue
        G,n=test(x,y,h)
        counts[min(n,3)]+=1
        if n:
            assert G**2*64<=h**5
            if G**2*best.denominator>=best.numerator*h**5:
                if G**2*best.denominator>best.numerator*h**5:ties=[]
                best=R(G**2,h**5)
                ties.append((x,y,h))
print('primitive:',sum(counts),'asymmetric:',sum(counts[1:]))
print('symmetric, n=1, n=2, n>=3:',counts)
assert counts[0]+counts[2]+counts[3]==1098601
assert best==R(74529,4913000) and ties==[(14,65,170),(105,156,170)]
print('asymmetric maximum',best,ties)

def family(B,C):
    k=gcd(B,2)
    H=B*C*(B*B-2*C*C)
    X=C*(B-2*C)*(4*B*C-2*C*C-B*B)
    Z=B*(B-2*C)*(B*B-2*B*C+2*C*C)
    assert gcd(X,Z,H)==k*k
    x,y,h=(a//(k*k) for a in (X,Z,H))
    G,n=test(x,y,h)
    assert n==2 and R(G*G,h**5)==F(R(C,B))
    products=((y-x)*(h-x)*(h-y),y*h*(h-y),x*h*(h-x),x*y*(y-x))
    assert tuple(k*v//G for v in products)==(2*(B-C)**2,B**2,2*C**2,(B-2*C)**2)
    assert (B*B-2*C*C)*B*C==k*k*h
    return x,y,h
totals=[0,0]
for B in range(3,502):
    for C in range(1,(B+1)//2):
        if gcd(B,C)>1 or 4*B*C-2*C*C-B*B<=0:continue
        family(B,C)
        totals[B%2]+=1
print('family pairs through B=501, odd, even, total:',*totals[::-1],sum(totals))
assert counts==[6115,0,10,1092476] and totals==[5262,10570]
for B,C,expected in [(5,2,(14,65,170)),(8,3,(21,136,276)),(14,5,(170,1484,2555))]:
    assert family(B,C)==expected
    assert (F(R(C,B))>R(1,64))==(B!=5)
    print(B,C,expected,F(R(C,B)))
for B,C,h,a in [(5,2,170,304941332),(8,3,276,298641846),(13,5,7735,299594714),(101,38,28067294,298655879),(10007,3754,2703082172116726,298641760)]:
    assert gcd(B,C)==1 and h==family(B,C)[2]
    assert R(2*a-1,2*10**8)**5<4/F(R(C,B))<R(2*a+1,2*10**8)**5
print('Table rounding verified. All checks passed.')
