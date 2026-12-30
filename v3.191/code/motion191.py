"""Small rational witnesses for Section 3. These test the row construction,
not the proof for arbitrary monic P. No defining ideal is imposed here.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name('limit.py')))
from collections import defaultdict
from math import prod
from flint import fmpq as Q, fmpq_mat as Mat, fmpq_poly as Poly

q=127
n=5
M=5*n+1
def motion(F,p):
    d=defaultdict(int)
    def add(c,t,L):
        if c and 1 not in L:
            assert t>=0
            d[t,tuple(sorted(i for i in L if i))]+=c
    for (t,L),a in F.items():
        add(a*(t+p+1),t+p,L)
        add(-a*t,t-1,L+(p+1,))
        for i in range(p+1):
            add(a*q,t+p-i,L+(i,))
        for i,l in enumerate(L):
            B=L[:i]+L[i+1:]
            add(a*l,t,B+(l+p,))
            add(-a*l,t,B+(l-1,p+1))
    return {k:v for k,v in d.items() if v}

def sample(e,P):
    points=[0,1,2,4,5,8,11]+([13] if e>7 else [])
    s=len(points)
    w=[Q(1,e)]*7+([Q(e-7,e)] if e>7 else [])
    center=sum(x*b for x,b in zip(points,w))
    z=[x-center for x in points]
    y=[sum(x**i*b for x,b in zip(z,w)) for i in range(M+1)]
    def value(F):
        c=[Q(0)]*(M+1)
        for (t,L),a in F.items():
            c[t]+=a*prod(y[j] for j in L)
        return Poly(c)
    T=Poly([0,1])
    H=prod(T-x for x in z)
    W=H.derivative()+sum(q*b*(H//(T-x)) for x,b in zip(z,w))
    def J(B):
        return H*B.derivative()+W*B
    exact=[J(T**i) for i in range(M-s+2)]
    def reduce(f):
        while f.degree()>=s-1:
            r=f.degree()
            a=exact[r-s+1]
            f=f-a*(f[r]/a[r])
        return [f[j] for j in range(s-1)]
    words=[P]
    rows=[]
    g=value(P)
    for length in range(s-1):
        for F in words:
            f=value(F)
            if length<=n: g=g.gcd(f)
            rows.append(reduce(f))
        if length<s-2: words=[motion(F,p) for F in words for p in (1,2)]
    assert value(P).gcd(H).degree()==g.degree()==0
    assert Mat(rows).rank()==s-1
    # Check the velocity identity for the original row.
    f=value(P)
    for d in range(3):
        A=H*T**d
        got=(n+q+1)*A[1]*f
        for p in range(1,A.degree()):
            got+=A[p+1]*value(motion(P,p))
        assert got==J(f*T**d)
    print('e',e,'s',s,'period quotient rank',s-1,'gcd degree 0, three exact rows OK')

for P in [{(5,()):1},{(5,()):1,(3,(2,)):-2,(2,(3,)):3,(1,(2,2)):1,
                          (1,(4,)):-5,(0,(2,3)):2,(0,(5,)):7}]:
    for e in [7,8,10]:
        sample(e,P)
