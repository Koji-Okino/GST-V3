"""Coprime fourth-coefficient exclusion for m<15 and 5<=k<=14."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name('limit.py')))
from math import comb,gcd
from functools import cache
from flint import nmod_mat
p=1000000007
@cache
def parts(w, hi,lo=2):
    if w==0:return ((),)
    return tuple((i,)+part for i in range(lo,min(w,hi)+1) for part in parts(w-i,i,lo))
@cache
def center(t):
    # Expand centered powers, omitting M1 factors determined by weight.
    if not t:return {():1}
    h=t[0]
    a={}
    for u,c in center(t[1:]).items():
        for i in range(h+1):
            key=tuple(sorted(u+((i,) if i>1 else ())))
            a[key]=a.get(key,0)+c*comb(h,i)*(-1)**(h-i)
    return {z:v for z,v in a.items() if v}

@cache
def edges(u):
    # Strip all M1 factors. The falling factorial in G restores them.
    j=u[0]-1
    a=u[1:]
    def term(t):
        v=tuple(sorted(i for i in t if i>1))
        return (v,sum(t)-sum(v))
    return (j,term(a+(j,)),[term(a+(i,j-i)) for i in range(1,j)],
            [(x,term(a[:h]+a[h+1:]+(x+j,))) for h,x in enumerate(a)])
@cache
def tests(e):
    cols=[center(t) for t in parts(15,min(7,e))]
    keys=sorted(set().union(*cols))
    A=nmod_mat([[f.get(k,0)%p for f in cols] for k in keys],p)
    rows=[[(tuple(sorted(key+v)),15-sum(key)) for key in keys]
        for n in range(12) for v in parts(n,n)]
    return rows,A
def matrix(e,m,r):
    @cache
    def power(y,h):
        a=1
        for j in range(h):a=a*(r-y-j)%p
        return a
    @cache
    def G(v,h):
        return power(sum(v),h)*F(v)%p
    @cache
    def F(u):
        if not u:return 1
        j,t,b,c=edges(u)
        return ((e*m+r-j*(e+m))*G(*t)+e*m*sum(G(*k) for k in b)-sum(x*G(*k) for x,k in c))%p
    rows,A=tests(min(e,7))
    mat=nmod_mat([[G(k,h) for k,h in row] for row in rows],p)*A
    G.cache_clear(); F.cache_clear()
    return mat
def cases():
    for m in range(6,15):
        for e in range(5,m):
            if gcd(e,m)>1:continue
            for i in range(m):
                for j in range(e):
                    q=e*m-e-m-i*e-j*m
                    if q>m and 5<=(i+1)*(j+1)<=14:
                        yield e,m,i,j,q,i*e+j*m
W=run_path(str(Path(__file__).resolve().with_name('wronskian187.py')))
@cache
def poly(e):
    R,y=W['R'],W['y']
    det=W['determinant']()
    d=[R.one]
    for n in range(1,e+1):
        d.append(-e*sum(y[i]*d[n-i] for i in range(1,n+1))/n)
    z=y[:e+1]
    for n in range(e+1,8):
        z.append(-sum(d[i]*z[n-i] for i in range(1,e+1)))
    if e<7:
        det=det.compose({y[i]:z[i] for i in range(e+1,8)})
    rows=parts(15,e)
    out=[]
    for (t,i,j,l,*u),c in det.items():
        assert not t
        mon=tuple(k for k,v in enumerate(u,2) for _ in range(v))[::-1]
        out.append((rows.index(mon),(i,j),l,int(c.numerator)*pow(int(c.denominator),-1,p)%p))
    return out
def mac(X,e,q):
    # Projection against centered weight-15 monomials, followed by
    # products with a^i b^j up to the selected total degree.
    # RREF is only used to compress the row space modulo p.
    D=poly(min(e,7))
    cols=sorted({z for k,z,l,v in D})
    assert (0,0) in cols
    C=[[0]*len(cols) for t in range(X.ncols())]
    for k,z,l,c in D:
        C[k][cols.index(z)]=(C[k][cols.index(z)]+c*pow(q,l,p))%p
    A=X*nmod_mat(C,p)
    E,n=A.rref()
    eq=[{z:int(E[j,i]) for i,z in enumerate(cols)} for j in range(n)]
    for order in range(1,6):
        mult=[(u,h-u) for h in range(order+1) for u in range(h+1)]
        out=sorted({(c+u,d+v) for c,d in cols for u,v in mult})
        Y=[[g.get((a-u,b-v),0) for a,b in out] for u,v in mult for g in eq]
        if Y and nmod_mat(Y,p).rank()==len(out):return order
    return None
def direct():
    e,m,q=5,8,9
    w=q+4
    cols=W['columns'](e,m,w)+[(q,(2,)),(q,(3,)),(q,())]
    A=W['s'].Matrix([[W['entry'](e,z,*c) for c in cols] for z in W['parts'](w,e)])
    before,after=A[:,:-1].rank(),A.rank()
    assert after==before+1
    return before,after


if __name__=='__main__':
    from collections import Counter
    assert W['s'].isprime(p)
    count=Counter()
    for e,m,i,j,q,r in cases():
        if (e,m,q)==(5,8,9):
            count['direct']+=1
            print("Direct test (5,8,9), ranks before / after",*direct(),flush=True)
            continue
        X=matrix(e,m,r)
        k=0 if X.rank()==X.ncols() else mac(X,e,q)
        assert k is not None,(e,m,q)
        count[k]+=1
    assert count=={0:263,1:132,2:10,3:1,4:6,5:1,'direct':1}
    print("m < 15, 5 <= k <= 14, cases",sum(count.values()),"modulus",p)
    print("Full column rank",count[0],"Macaulay degrees 1-5",*(count[i] for i in range(1,6)))
    print("All small-generator exclusions PASS")
