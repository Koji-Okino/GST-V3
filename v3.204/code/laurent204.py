"""Direct negative Laurent tests, adapted from v3.202 terminal202.
All multipliers are tested by taking every possible negative coefficient.
The separate calculation of C imposes the two sets of relations together.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from math import comb, gcd

def test(M,H):
    e,m=sorted((M,H))
    from collections import Counter
    from functools import cache
    from math import factorial, prod
    from flint import fmpz_mat

    f = e*m-e-m
    top = f+1

    @cache
    def mons(d, lo=2):
        if d == 0:
            return ((),)
        return tuple((i,)+a for i in range(lo,min(d,e)+1)
                     for a in mons(d-i,i))

    @cache
    def expansion(v, k, d):
        # [T^(v-k)] W^(v/e), multiplied by e^h h! with h=floor(d/2).
        # Each output weight d has ONE common scale across the whole map.
        assert 0 <= k <= d
        h = d//2
        out = []
        for a in mons(k):
            b = len(a)
            coef = factorial(h)//prod(factorial(t) for t in Counter(a).values())
            coef *= e**(h-b)*prod(v-e*t for t in range(b))
            out.append((a,coef))
        return out

    @cache
    def dual(d):
        # All weighted multiples of the defining m-tail relations in A_d.
        cols = {a:i for i,a in enumerate(mons(d))}
        rows = [(k,b) for k in range(m+1,min(m+e-1,d)+1) for b in mons(d-k)]
        rel = fmpz_mat(len(rows),len(cols))
        for row,(k,b) in enumerate(rows):
            for a,c in expansion(m,k,d):
                rel[row,cols[tuple(sorted(a+b))]] = c
        kernel, dim = rel.nullspace()
        return cols,kernel,dim

    # No variables of A have weight greater than e. These e zero spaces
    # prove all higher spaces vanish, without assuming a socle formula.
    assert dual(top)[2] == 1
    for d in range(top+1,top+e+1):
        assert dual(d)[2] == 0

    def ambient(w):
        return [(w-d,a) for d in range(w+1) for a in mons(d)]

    def negative(vs,w,first=False):
        # The output at T^(-k) lies in A_d, d=v+w+k. Pair every
        # coefficient with a basis of the annihilator of the relations.
        domain = ambient(w)
        maps = []
        for v in vs:
            for k in range(1,min(1 if first else top,top-v-w)+1):
                d = v+w+k
                cols, kernel, dim = dual(d)
                for j in range(dim):
                    row = []
                    for t,b in domain:
                        row.append(sum(c*kernel[cols[tuple(sorted(a+b))],j]
                                       for a,c in expansion(v,v+k+t,d)))
                    maps.append(row)
        return fmpz_mat(maps) if maps else fmpz_mat(0,len(domain))


    q=M*H-2*M-3*H
    S=M+2*H
    B,E,Q=[],[],[]
    C=[]
    for d in range(top+1):
        cols=dual(d)[0]
        rows=[]
        for z in (m,q):
            for k in range(z+1,d+1):
                for p in mons(d-k):
                    row=[0]*len(cols)
                    for part,c in expansion(z,k,d):
                        row[cols[tuple(sorted(p+part))]]=c
                    rows.append(row)
        C.append(len(cols)-(fmpz_mat(rows).rank() if rows else 0))
    for w in range(S+1):
        src = ambient(w+1)
        tgt = {a:i for i,a in enumerate(ambient(w))}
        D = fmpz_mat(len(tgt),len(src))
        for r,(t,b) in enumerate(src):
            if t:
                D[tgt[t-1,b],r] = t
        nxt = negative((q+e,q+m),w)
        lifts,_ = negative((q,),w+1).nullspace()
        image = D*lifts
        assert (nxt*image).is_zero()
        B.append(negative((q,),w).rank())
        E.append(nxt.rank())
        Q.append(len(tgt)-E[-1]-image.rank())
    assert B == B[::-1] and B[-1] == 1 and min(C)>=0
    assert E[-1] == Q[-1] == 0
    for w in range(S+1):
        extra = dual(q+w+1)[2]-C[q+w+1]
        t = S-1-w
        assert (Q[t] if t>=0 else 0) == B[w] - (E[t] if t>=0 else 0) - extra
    pred=[0]*len(Q)
    for i in (6,8):
        pred[i+4]+=1
        for j in range(H-1):
            pred[i+j]+=1
    assert Q==pred and sum(Q)==2*H
    assert sum(C)==comb(M+H,M)//(M+H)-M*comb(H,2)+H**2
    gaps=[False]*(top+1)
    gaps[0]=True
    for d in range(1,top+1):
        gaps[d]=any(d>=i and gaps[d-i] for i in (M,H,q))
    high=2*gaps.count(False)
    assert high==top-(16 if M==5 else 12)
    assert C[high]==1 and not any(C[high+1:])
    print(M,H,q,sum(B),sum(Q),sum(C),high,'Q',*Q,'C',*C,flush=True)
    return len(Q),len(C)

if __name__=="__main__":
    cases=[(M,H) for M in range(5,14) for H in range(4,11)
           if (M-1)*(H-1)<=36 and gcd(M,H)==1 and M*H-2*M-3*H>max(M,H)]
    assert len(cases)==5
    print("M H q dimB dimQ dimC topC Q C")
    totals=[test(*z) for z in cases]
    print("pairs, Q weights, C weights",len(cases),*(sum(z) for z in zip(*totals)))
