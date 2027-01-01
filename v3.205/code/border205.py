"""Check all simultaneous vectors in the three logs with a second prime.
The monomial encoding uses one byte for each exponent. The 159 weight
limit prevents any carry. A variable times any previous spanning monomial
is a label, and equal monomials are a single column from the start.
Lower-weight reductions of the two orders of multiplication give valid
relations. The equations for the other coefficients follow from (4).
For each degree d the coefficient with index w <= d is solved by dividing
by -mw. Above d the equation is imposed through w = d + m - 1. These are
all the polynomial coefficient equations. A spanning set over the finite
field suffices for an upper bound on the rational dimension. The lower
bound is obtained by enumerating residue minima and using Theorem 1.
References to (4), (17), (18), (46) are to the v3.205 paper.
"""
from pathlib import Path
from math import gcd, isqrt, comb
from heapq import heappop, heappush
from runpy import run_path
import sys

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")
root = Path(__file__).resolve().parents[1]
run_path(str(root / 'code' / 'limit.py'))

from flint import nmod_mat
def normalized_minima(gens):
    m = min(gens)
    assert gcd(*gens) == 1
    # d[j] is the minimal semigroup element in class j.
    d = [None] * m
    q = [(0, 0)]
    order = []
    while q:
        length, r = heappop(q)
        if d[r] is not None:
            continue
        order.append(r)
        d[r] = length
        for g in gens:
            nxt = (r+g)%m
            if d[nxt] is None:
                heappush(q, (length+g,nxt))
    assert len(order)==m and order[0]==0
    # x[r] is an Apéry representative of the stable class. The full set of
    # inequalities x[i] <= x[j]+d[i-j] is equivalent to semigroup stability.
    x = [0] * m
    def visit(pos):
        if pos == m:
            yield tuple(sorted(x))
            return
        i = order[pos]
        first, last = i, d[i]
        for j in order[:pos]:
            first = max(first,x[j]-d[(j-i)%m])
            last = min(last,x[j]+d[(i-j)%m])
        assert (first-i)%m == (last-i)%m == 0
        for x[i] in range(first,last+1,m):
            yield from visit(pos+1)
    yield from visit(1)

def counts(gens):
    total = fixed = 0
    for a in normalized_minima(gens):
        total += 1
        # Reflection reverses the centered sequence of representatives.
        fixed += all(a[j]+a[-1-j] == a[-1] for j in range(len(a)//2+1))
    return total, fixed

P = 65521
assert all(P%i for i in range(2,isqrt(P)+1))

def upper(gens):
    m,*other=sorted(gens)
    a = {j:1<<(8*(j-2)) for j in range(2,m+1)}
    B = [[0]]
    T = {}
    cf = {(d,0):[1] for d in other}
    for w in range(1,160):
        var=range(2,min(m,w)+1)
        serial=sorted({b+a[j] for j in var for b in B[w-j]},reverse=True)
        ix={b:i for i,b in enumerate(serial)}
        Z={j:[ix[b+a[j]] for b in B[w-j]] for j in var}
        n=len(ix)
        rows=[]
        def put(row,j,vec,sign):
            for e,c in vec:
                row[Z[j][e]]=(row[Z[j][e]]+c*sign)%P
        for i in var:
            for j in range(i+1,min(m,w-i)+1):
                for X,Y in zip(T[w-i,j],T[w-j,i],strict=True):
                    if len(X)==len(Y)==1 and X[0][1]==Y[0][1] and Z[i][X[0][0]]==Z[j][Y[0][0]]:
                        continue
                    row=[0]*n
                    put(row,i,X,1)
                    put(row,j,Y,-1)
                    if any(row):rows.append(row)
        # Coefficients of d Z' P_d - m Z P_d' = 0 in weight w.
        keep={}
        for d in other:
            if w>=d+m:continue
            row=[0]*n
            for i in var:
                if w-i<=d:
                    put(row,i,enumerate(cf[d,w-i]),m*(w-i)-d*i)
            if w>d:
                if any(row):rows.append(row)
            else:
                keep[d]=row
        if rows:
            R,r=nmod_mat(rows,P).rref()
            piv={}
            l=0
            for i in range(r):
                while not R[i,l]:l+=1
                piv[l]=i
            free=[i for i in range(n) if i not in piv]
        else:
            free=list(range(n))
            piv={}
        B.append([serial[i] for i in free])
        D={k:((t,1),) for t,k in enumerate(free)}
        for k,l in piv.items():
            D[k]=tuple((t,P-v) for t,i in enumerate(free) if (v:=int(R[l,i])))
        for j in var:
            T[w,j]=[D[x] for x in Z[j]]
        for d,row in keep.items():
            v=[0]*len(free)
            for k,x in enumerate(row):
                if x:
                    for j,y in D[k]:v[j]+=x*y
            c=pow(-w*m,-1,P)
            cf[d,w]=[x*c%P for x in v]
        if w>=m and not any(B[-m:]):return [len(b) for b in B[:-m]]
    raise ArithmeticError('no termination')

def run(out):
    cases={}
    for line in (out/'pair205.log').read_text().splitlines():
        if line.startswith('M H '):
            m,h,p,q=map(int,line.split()[11:15])
            key=tuple(sorted((m,h,q)))
        elif line.startswith('C '):
            row=list(map(int,line.split()[1:]))
            while not row[-1]: row.pop()
            cases[key]=row
    for line in (out/'laurent205.log').read_text().splitlines():
        if line.startswith('degrees '):
            key=tuple(sorted(map(int,line.split(' g ')[0].split()[1:])))
            row=list(map(int,line.split(' C ')[1].split()))
            if key in cases:assert row==cases[key]
            cases[key]=row
    for line in (out/'apery205.log').read_text().splitlines():
        if line and line[0].isdigit():
            a=line.split()
            key=tuple(map(int,a[0].split(',')))
            row=list(map(int,a[5:]))
            if key in cases:assert row==cases[key]
            cases[key]=row
    total=fixed=length=0
    for key,row in sorted(cases.items(),key=lambda kv:sum(kv[1])):
        vec=upper(key)
        n,t=counts(key)
        assert vec==row and sum(vec)==n and sum(vec[::2])-sum(vec[1::2])==t,key
        cases[key]=vec
        total+=n
        fixed+=t
        length+=len(vec)
        print('PASS',','.join(map(str,key)),n,t,*vec,flush=True)
    assert (len(cases), total, fixed, length) == (62, 86335, 3209, 2527)
    print('cases and classes',len(cases),total)
    return cases
def ratio(up,dn,s):
    a = [1]+[0]*s
    for j in up:
        for k in range(s,j-1,-1):
            a[k]-=a[k-j]
    for j in dn:
        for k in range(j,s+1):
            a[k]+=a[k-j]
    return a

def recover(m,h,p,C):
    q=(m-p-1)*h-2*m
    f=(m-1)*(h-1)
    s=m+p*h
    def shift(h0,i,j):
        return [0]*j+ratio(range(h0+1,h0+1+i),range(1,i+1),s-j)
    def B(i):
        a=shift(h,i,0)
        b=shift(h,i,m)
        c=shift(h-1,i,i+1)
        d=shift(h-1,i,m)
        t=0
        r=[]
        for k in range(s+1):
            t+=c[k]-d[k]
            r.append(a[k]+b[k]+t)
        return r
    b=B(p)
    e=[u+v for u,v in zip(B(p-1),shift(h-2,p,2*p))]
    a=ratio(range(h+1,h+m),range(2,m+1),f)
    assert sum(a)*(m+h)==comb(m+h,h)
    c=C+[0]*(f+1-len(C))
    assert len(c)==f+1
    g=[u-v for u,v in zip(a,reversed(c))]
    assert all(z==0 for z in g[s+1:]) and min(g)>=0
    g=g[:s+1]
    q1=[b[j+1]-g[j+1]-e[j] for j in range(s)]
    assert b[0]==g[0] and min(q1)>=0 and e[-1]==0
    return dict(B=b,E=e,G=g,Q1=q1,C=c)
def compare(series,out):
    counts={k:0 for k in ('B','E','G','Q1','C')}
    i=0
    for line in (out/'pair205.log').read_text().splitlines():
        if line.startswith('M H '):
            m,h,p,q=map(int,line.split()[11:15])
            key=tuple(sorted((m,h,q)))
            v=recover(m,h,p,series[key])
            i+=1
        elif line.split()[0] in counts and key in series:
            t=line.split()[0]
            a=list(map(int,line.split()[1:]))
            assert a==v[t], (key,t)
            counts[t]+=len(a)
    print('Compared B, E, G, Q1, C using (17), (18), (46)',i,counts)
    assert i==50
    assert list(counts.values())==[1814,1814,1814,1764,3150]
    for m,h,p in [(7,15,4),(9,10,5),(11,9,6)]:
        q=(m-p-1)*h-2*m
        key=tuple(sorted((m,h,q)))
        v=recover(m,h,p,series[key])
        line,=[l for l in (out/'cross205.log').read_text().splitlines() if l.startswith(f'{m} {h} {p} {q} ')]
        assert v['Q1']==list(map(int,line.split(' Q1 ')[1].split()))
        print('Also compared',m,h,p,q,sum(v['Q1']))

if __name__=='__main__':
    out=Path(sys.argv[1]) if len(sys.argv)>1 else root/'results'
    compare(run(out),out)
