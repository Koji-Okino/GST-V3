"""Verify the two-chart obstructions using only exact integer arithmetic.
Run with Python 3.10+, assertions enabled. Slot and certificate indices
start at zero. Supply a data directory as the optional first argument.
"""
import limit
from collections import Counter
from itertools import pairwise, product
import json
from math import gcd
from pathlib import Path
import sys

quadratic = 'FHIJLNO'
blocks = dict(zip('ABFGHIJKLMNO', '1 2 12 13 14 15 23 24 25 34 35 45'.split()))
rows = []
for v in product(range(-2, 3), repeat=5):
    if sum(v) or gcd(*v) != 1 or v < tuple(-x for x in v):
        continue
    b = {a: sum(v[int(i)-1] for i in digits) for a, digits in blocks.items()}
    e = 9 - sum(1 + (a in quadratic) for a in b if not b[a])
    rows.append((v,b,e))
assert len(rows) == 165

def add(*args):
    z = Counter()
    for arg in args:
        z.update(arg)
    return {k:v for k,v in z.items() if v}

def scl(m,u):
    return {k:v*m for k,v in u.items() if v*m}

def sub(a,b):
    return add(a,scl(-1,b))

def mul(a,b):
    # Products are always X-linear times Y-linear.
    return {(i,j):v*w for i,v in a.items() for j,w in b.items()}

def uniq(forms):
    return [dict(a) for a in dict.fromkeys(tuple(sorted(row.items())) for row in forms)]

def unit(chart,index):
    return {(chart,index):1}

def chart(w,d,p,j):
    """Strict linear forms, linear equations, residual sums and variables."""
    N = len(w)
    seq = w[p+1:] + w[:p].swapcase()
    marks = [(p+1+i)%N for i in range(N-1)]
    pp = w[p].upper()
    h = [c for c in quadratic if c not in w.upper()]
    x = [unit(j,i) for i in marks] + [unit(j,N+quadratic.index(c)) for c in h]
    nz = [unit(j,20+k) for k in range(4 if pp != d else 1)]
    def root_sum(v,b):
        if pp == d:
            return scl(b[pp],nz[0])
        return add(*(scl(k,t) for k,t in zip(v,nz)))
    st = [sub(y,t) for t,y in pairwise(x[:N-1])]
    eq = []
    zs = {}
    for r,(v,b,e) in enumerate(rows):
        VS = [i for i,c in enumerate(seq.upper()) if b[c]]
        IV = [i for i,c in enumerate(seq.upper()) if not b[c] for _ in range(1+(c==d))]
        IH = [N-1+l for l,c in enumerate(h) if not b[c]]
        tot = add(*(x[t] for t in IV+IH))
        sign = {}
        for i in VS:
            bsign = 1 if b[seq[i].upper()]*(b[pp] or 1) > 0 else -1
            sign[i] = bsign*(-1)**(seq[i].islower()+sum(k>i for k in IV)+w[p].isupper())
        if not b[pp]:
            # At an invisible simple pole, the leading coefficient is -W_v.
            if pp!=d and VS and sum(sign[i]!=sign[k] for i,k in pairwise(VS))==e:
                st.append(scl(-sign[VS[-1]],root_sum(v,b)))
            continue
        sign[-1] = (-1)**e
        sign[N-1] = 1
        gg = [(a,k) for a,k in pairwise([-1]+VS+[N-1]) if sign[a]!=sign[k]]
        assert len(gg)<=e and (len(gg)-e)%2==0
        m = abs(b[pp])
        z = sub(scl(1 if b[pp]>0 else -1,root_sum(v,b)),scl(m,tot))
        zs[r] = (z,m,gg)  # true residual sum z/m
        if not e:
            eq.append(z)
        elif len(gg)==e:
            for t,a in [(0,1),(1,-1)]:
                if all(0<=u[t]<N-1 for u in gg):
                    st.append(scl(a,sub(z,scl(m,add(*(x[u[t]] for u in gg))))))
    return uniq(st),uniq(eq),zs,x+nz,h

def build(w,d,p,q):
    A,B,C,D,h = chart(w,d,p,0)
    E,F,G,H,_ = chart(w,d,q,1)
    B.append(unit(0,q))
    F.append(unit(1,p))
    st = uniq([mul(a,b) for a in A for b in E])
    eq = uniq([mul(a,b) for a in B for b in H]+[mul(a,b) for a in D for b in F])
    wk = []
    def diagonal(i):
        return mul(unit(0,i),unit(1,i))
    i = (p+1)%len(w)
    if i==q:
        i = (q+1)%len(w)
    prod = diagonal(i)  # common negative product, equal to -1
    for i in range(len(w)):
        if i!=p and i!=q:
            eq.append(sub(diagonal(i),prod))
    st.append(scl(-1,prod))
    for c in h:
        t = diagonal(len(w)+quadratic.index(c))
        wk.append(scl(-1,t))
        st.append(sub(t,scl(4,prod)))
    for r in sorted(C.keys() & G.keys()):
        z,m,gg = C[r]
        zz,n,hh = G[r]
        e = rows[r][2]
        if e==1:
            eq.append(sub(mul(z,zz),scl(m*n,prod)))
        if e==2 and len(gg)==2 and len(hh)==2:
            ip = (q-p)%len(w)-1
            # q is visible so a forced gap cannot straddle X=0.
            pos = sum(a>=ip for a,b in gg)
            if pos==1:
                wk.append(mul(z,zz))
            else:
                st.append(sub(scl(4*m*n,prod),mul(z,zz)))
    # Without a forced gap the monic quadratic is positive at X=0.
    for r in sorted(C.keys() & G.keys()):
        z,m,gg = C[r]
        zz,n,hh = G[r]
        if rows[r][2]==2 and not gg:
            assert not hh
            wk.append(scl(-1,mul(z,zz)))
    return uniq(st),uniq(eq),uniq(wk)

def verify(strict,equal,weak,certificate):
    combined = strict+equal+weak
    total = Counter()
    last = -1
    assert certificate and certificate[0][0]<len(strict)
    for i,v in certificate:
        assert type(i)==type(v)==int and last<i<len(combined) and v
        assert v>0 or len(strict)<=i<len(strict)+len(equal)
        last = i
        for key,value in combined[i].items():
            total[key] += v*value
    assert not any(total.values())
    assert gcd(*(v for i,v in certificate))==1

def run(folder):
    active = {tuple(t) for t in json.loads((folder/'orders132.json').read_text('ascii'))}
    assert len(active)==73
    records = json.loads((folder/'bilinear133.json').read_text('ascii'))
    nnz = peak = 0
    for i,w,d,p,q,cert in records:
        active.remove((i,w,d))
        assert type(p)==type(q)==int and 0<=p<len(w) and 0<=q<len(w) and p!=q
        verify(*build(w,d,p,q),cert)
        nnz += len(cert)
        peak = max(peak,max(abs(t) for _,t in cert))
        print(i,w,d,p,q,len(cert))
    assert all(d!='F' for i,w,d in active)
    print('Bilinear certificates',len(records),'weights',nnz,'largest',peak,'remaining',len(active))
    return active

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    run(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[1]/'data')
