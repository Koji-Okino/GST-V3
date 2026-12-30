"""Exact tests with moving marks.  Use polynomial determinants instead of
Laurent division.  In z=t+2s-s^2/2 a jet is a pair of polynomials modulo s^2.
These are local tests; no existence of a global configuration is asserted."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from sympy.polys.rings import ring
from sympy.polys.domains import ZZ
R,z=ring('z',ZZ)
Z,O=R.zero,R.one
zero,one=(Z,Z),(O,Z)
def add(a,b):
    return a[0]+b[0],a[1]+b[1]
def scale(a,n):
    return a[0]*n,a[1]*n
def mul(a,b):
    return a[0]*b[0], a[0]*b[1]+a[1]*b[0]
def power(a,n):
    return a[0]**n,n*a[0]**(n-1)*a[1]
def val(x):
    return min((i for i, in x),default=10**6)
def vjet(x):
    return min(map(val,x))
def det(columns):
    # Build the signed minors from leading columns.
    E={0:one}
    for col in columns:
        T={}
        for mask,a in E.items():
            for i,b in enumerate(col):
                if not (mask>>i)&1:
                    t=mask|1<<i
                    sign=-1 if (mask>>(i+1)).bit_count()%2 else 1
                    T[t]=add(T.get(t,zero),scale(mul(a,b),sign))
        E=T
    return E[(1<<len(columns))-1]
def check(m,pair,r):
    # The first four labels give two blocks of sizes 3+1 or 2+2.
    # Only the fifth and third have an optional extra contact.
    lo=0 if not pair else 1
    raw=[(Z,Z,Z),(O,Z,Z),
         (lo+z**m*(2+3*z),z**m*(7-z),z**m),
         (z**m*(5-z),2*z**m,-z**m)]
    a,b,c=raw[2]
    raw.append((a+z**(m+r)*(6+z),b+z**m*(3-2*z),c-z**m))
    f=[(a,b) for a,b,c in raw]
    ds=[(b+2*a.diff(z),2*c+2*b.diff(z)-a.diff(z)) for a,b,c in raw]
    dt=[(a.diff(z),b.diff(z)) for a,b,c in raw]
    cols=[[one]*5,f,[power(x,2) for x in f],[power(x,3) for x in f]]
    V=det(cols+[[power(x,4) for x in f]])
    base=(4 if pair else 6)*m
    need=base-(m if pair else 2*m)
    assert val(V[0])==base+r
    assert vjet(det(cols+[ds]))>=need
    Nt=det(cols+[dt])
    assert vjet(Nt)>=need
    assert val(Nt[0])>=need+max(0,r-1)
    cols=[a[:4] for a in cols]
    D=det(cols)
    d=(2 if pair else 3)*m
    assert val(D[0])==d==vjet(D)
    a,b,c,w=[det(cols[:i]+[ds[:4]]+cols[i+1:]) for i in range(4)]
    assert a==zero and add(b,add(c,w))==zero
    assert min(vjet(c),vjet(w))>=d-(1 if pair else m)
    if pair:
        # z*w - 2m*(2-s)D is divisible by z^(d+1).
        assert vjet(add(mul((z,Z),w),mul((-4*m*O,2*m*O),D)))>=d+1
        assert vjet(add(scale(c,2),scale(w,3)))>=d
    Y=[add(scale(mul(w,x),3),c) for x in f]
    Y.append((-sum(x[0] for x in Y),-sum(x[1] for x in Y)))
    S=zero
    for y in Y:S=add(S,power(y,3))
    dc=c[1]+2*c[0].diff(z)
    dw=w[1]+2*w[0].diff(z)
    I=27*w[0]**2*a[0]-9*w[0]*b[0]*c[0]+2*c[0]**3+9*D[0]*(w[0]*dc-c[0]*dw)
    assert min(vjet(S),val(I))>=3*d-(m if pair else 3*m)
for m in range(1,13):
    for pair in (False,True):
        for r in range(3):
            check(m,pair,r)
print("Moving marks, orders 1..12, singleton and pair, extra orders 0..2: 72 determinant tests OK")
