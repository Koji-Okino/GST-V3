"""Enumerate sixth-index candidates and all two-generator enlargements."""
from functools import lru_cache
from math import gcd,comb
from collections import Counter
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))

def bound(t):
    a=min(4,max(0,10-t))
    return 35+a*(a+1)//2
def cases():
 for e in range(7,45):
    t=max(0,11-max(e,8));B=35+t*(t+1)//2
    for m in range(e+1, 905):
        if gcd(e, m) != 1:
            continue
        for j in range(1, min(e-3, 4 if m >= 45 else e)+1):
            last = (m*(e-j-2)-1)//e - 1
            if m >= B:
                last = min(last, (B-1)//(j+1)-1)
            for i in range(1, last+1):
                if (i+j>=5 and e>=bound(i+j)) or (j>=5 and m>=bound(j)):continue
                k = (i+1)*(j+1)
                r = i*e+j*m
                q = e*m-e-m-r
                if k < 6 or r <= 80 or (q+6 <= 2*e and 2*(q+6) <= 3*m):
                    continue
                a = (i+j)*(i+j+1)+5
                b = min(i,j)
                if e >= a+b*(b+1):
                    continue
                if m >= a+j*(j+1) and e >= 2*i+max(5,j):
                    continue
                if m >= a+i*(i+1) and e >= 4*i+max(5,j):
                    continue
                u = i+1
                if m >= 5+2*i+j*(2*i+1)*u+comb(j,2)*(u*u+u%2):
                    continue
                assert q > m
                yield e,m,q,i,j,r,k
@lru_cache(None)
def supers(e,m):
    out=[]
    for A in range(7,e+1):
        u=e if e%A else m
        for B in range(A+1,u+1):
            if (A,B)==(e,m) or gcd(A,B)>1:continue
            z=pow(B,-1,A)
            if (e*z%A)*B<=e and (m*z%A)*B<=m:
                out.append((A,B,A*B-A-B,z))
    return out
def targets(c):
    e,m,q,i,j,r,k=c
    for A,B,F,z in supers(e,m):
        if q>F:continue
        R=F-q
        J=z*R%A
        I=(R-J*B)//A
        K=(I+1)*(J+1)
        if I>=0 and K>5:yield (A,B,q,I,J,R,K)

def report(label,C):
    from hashlib import sha256
    groups=Counter((x[3],x[4]) for x in C)
    h=sha256()
    for t in sorted(C):
        h.update((' '.join(map(str,t))+'\n').encode('ascii'))
    print(label,len(C),len(groups),*map(max,zip(*C)),h.hexdigest())
    return groups

if __name__=='__main__':
    C=list(cases())
    T=[];U=set();edges=forced=sharp=0
    for c in C:
        v=list(targets(c))
        assert all(t[:2]<c[:2] and t[2]==c[2] and t[-1]<c[-1] for t in v)
        drop=(min(c[3],c[4])+1)*(1+c[2]//c[1])
        assert all(c[-1]-t[-1]>=drop for t in v)
        sharp+=sum(c[-1]-t[-1]==drop for t in v)
        if c[-1]-drop<6:
            assert not v
            forced+=1
        edges+=len(v)
        if not v:T.append(c)
        if all(s in U for s in v):U.add(c)
    assert len(C)==134600 and len(T)==88765 and len(U)==96236 and edges==76636
    assert min(t[-1] for t in C)==min(t[-1] for t in T)==8
    unresolved=[t for t in T if t[2]>30]
    assert len(unresolved)==88573 and len({t[3:5] for t in unresolved})==343
    tab=Path(__file__).resolve().parents[1]/"data"/"terminal192.tsv"
    assert tab.read_bytes()==("e\tm\tq\ti\tj\tr\tk\n"+''.join('\t'.join(map(str,x))+'\n' for x in sorted(T))).encode('ascii')
    print('set triples groups e m q i j r k SHA256')
    X=report('screen',C);Y=report('closure',U);Z=report('terminal',T)
    assert (forced,sharp)==(77829,29003)
    print('edges',edges,'forced terminals',forced,'equalities',sharp)
    print('i j screen closure terminal')
    for i,j in sorted(X):
        print(i,j,X[i,j],Y[i,j],Z[i,j])
