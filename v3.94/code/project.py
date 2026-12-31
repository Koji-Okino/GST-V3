"""Exact integer resultants and a modular upper bound on the gcd degree."""
from geometry import project, rectangular, ZZ
from sympy.polys.euclidtools import dup_resultant
from sympy.polys.galoistools import gf_gcd
from sympy import Matrix

# Coefficients of the possible factors in ascending order.
FACTORS=[[0,1],[-1,1],[1,1],[-1,2],[-1,-2,1],[1,-1,1],[-1,1,1],
 [1,2,6,-2,-14,-44,42,44,38,-164,117,-38,4],
 [-2,10,-25,44,-67,53,-78,202,-210,83,-257,-43,494,-79,125,-30,-200,-48,16]]
POWERS=[[32,225,12,4,4,25,2,1,2],[39,219,14,2,2,20,2,1,2]]

def value(a,t):
    ans=0
    for y in reversed(a):ans=ans*t+y
    return ans

def resultant(f,g,t):
    # Keep the declared degrees under specialization, including a possible
    # infinity root for one or both inputs.
    a=[value(x,t) for x in f]
    b=[value(x,t) for x in g]
    m=len(a)-1
    n=len(b)-1
    if not a[-1] and not b[-1]:return 0
    while a and not a[-1]:a.pop()
    while b and not b[-1]:b.pop()
    if not a or not b:return 0
    i=m+1-len(a);j=n+1-len(b)
    return int((-1)**(i*n)*b[-1]**i*a[-1]**j*dup_resultant(a[::-1],b[::-1],ZZ))

def sylvester(f,g,t):
    # Direct homogeneous determinant retaining all zero leading coefficients.
    a=[value(row,t) for row in f[::-1]]
    b=[value(row,t) for row in g[::-1]]
    m=len(a)-1
    n=len(b)-1
    rows=[[0]*i+a+[0]*(n-1-i) for i in range(n)]
    rows += [[0]*i+b+[0]*(m-1-i) for i in range(m)]
    return int(Matrix(rows).det(method="domain-ge"))

def interpolate(f,g):
    n=(len(f)-1)*(len(g[0])-1)+(len(g)-1)*(len(f[0])-1)
    start=-(n//2)
    vals=[resultant(f,g,t) for t in range(start,start+n+1)]
    drops=[t for t in range(start,start+n+1) if not value(f[-1],t) or not value(g[-1],t)]
    assert drops==[-1,0,1]
    for t in drops+[-2,2]:
        assert sylvester(f,g,t)==vals[t-start]
    print("Direct Sylvester determinants agree at the three degree drops and at -2,2.")
    newton=[];fac=1
    for i in range(n+1):
        q,r=divmod(vals[0],fac)
        assert r==0
        newton.append(q)
        vals=[b-a for a,b in zip(vals,vals[1:])]
        fac*=i+1
    a=[newton.pop()]
    for i in range(n-1,-1,-1):
        k=start+i
        a=[newton[i]-k*a[0]]+[x-k*y for x,y in zip(a,a[1:])]+[a[-1]]
    while a and not a[-1]:a.pop()
    assert a
    for t in [-502,503]:
        assert value(a,t)==resultant(f,g,t)
    return a

def divide(a,b):
    tmp=a.copy();ans=[]
    for i in range(len(a)-len(b),-1,-1):
        c,r=divmod(tmp[i+len(b)-1],b[-1])
        assert not r
        ans.append(c)
        for j,d in enumerate(b):tmp[i+j]-=c*d
    assert not any(tmp)
    return ans[::-1]

def verify(path=None):
    forms=[rectangular(q) for q in project()]
    print("First projection, degrees in z and v:",[(len(t[0])-1,len(t)-1) for t in forms],flush=True)
    raw=[];ps=[]
    for k,g in enumerate(forms[1:]):
        a=interpolate(forms[0],g)
        assert len(a)-1==[836,809][k]
        assert a[-1]%10007
        raw.append([t%10007 for t in a[::-1]])
        print("Resultant",k+1,"degree",len(a)-1,"powers",POWERS[k],flush=True)
        for b,m in zip(FACTORS,POWERS[k]):
            for _ in range(m):a=divide(a,b)
        assert len(a)-1==[453,439][k] and a[-1]%10007
        ps.append([v%10007 for v in a[::-1]])
    assert gf_gcd(ps[0],ps[1],10007,ZZ)==[1]
    print("Cofactors of degrees 453 and 439 are coprime modulo 10007.")
    total=sum((len(h)-1)*min(m,n) for h,m,n in zip(FACTORS,*POWERS))
    assert total==361 and len(gf_gcd(raw[0],raw[1],10007,ZZ))==362
    print("The gcd has degree",total,"over Q.")
    return forms

if __name__=='__main__':
    verify()
