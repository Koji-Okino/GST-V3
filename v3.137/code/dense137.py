"""Rebuild every cubic column and every quartic base test by a second route."""
import limit
import dense135,series137,cubic135
import cubic137,quartic137
from collections import Counter
from flint import fmpz_mpoly_ctx

def sparse(keys,q):
    return {t:a for t,a in zip(keys,q.vector,strict=True) if a}

def quartic():
    # Full inverse series with t = -1/X. The first two terms of the
    # numerator are b and b*S. Work over Z without normalizing content.
    w='AGkbMi'
    idx=sum(quartic137.V,[])
    ring=fmpz_mpoly_ctx.get(tuple('x'+str(i) for i in idx))
    x=dict(zip(idx,ring.gens()))
    z=ring.constant(0)
    A,E=[],[]
    marks='agKBm'
    source=[]
    for no,(v,b,e) in enumerate(dense135.rows()):
        h=b['I']
        n=e+2*(not h)
        if n>4:
            continue
        a=[ring.constant(h),h*x[11]]+[sum(k*x[t+j] for j,k in enumerate(v)) for t in (40,50,60)]
        hidden=[(x[i+5],x[i+30]) for i,c in enumerate('FHJLNO') if not b[c]]
        real=[i for i,c in enumerate(marks.upper()) if not b[c]]
        m={0:z,**{i:x[i] for i in range(1,5)}}
        for s,p in hidden+[(m[i],z) for i in real]:
            for j in range(1,5):
                a[j]-=s*a[j-1]
                if j>=2:
                    a[j]-=p*a[j-2]
        if n<4:
            if a[4]:
                E.append(a[4])
        else:
            for i,c in enumerate(marks):
                if b[c.upper()]:
                    sg=(-1)**(c.islower()+sum(j>i for j in real))*dense135.sgn(b[c.upper()])
                    A.append(sg*sum((-1)**j*f*m[i]**(4-j) for j,f in enumerate(a)))
                    source.append((no,c.upper()))
    def convert(f):
        return {tuple(i for i,n in zip(idx,t) for _ in range(int(n))):int(c) for t,c in f.terms()}
    assert source[32:34]==[(61,'A'),(61,'G')]
    return [[convert(f) for f in fs] for fs in (A,E)]

def main():
    counts=Counter()
    for rec in cubic137.data('cubic137'):
        i,w,d,k,pairs,cert=rec
        if w[k].upper()==d:
            keys,S,E,*_=dense135.dense(w,d)
        else:
            keys,S,E=series137.dense(w,d,k)
        a,b=cubic137.cubic(rec)
        assert (len(S),len(E))==tuple(a[6:8])
        for q,f in zip(S+E,b[:len(S)+len(E)],strict=True):
            assert sparse(keys,q)==f
        for (left,right),f in zip(pairs,b[len(S)+len(E):],strict=True):
            g=Counter()
            for i,h in enumerate(left,1):
                for j,r in enumerate(right,1):
                    for k,t in enumerate(right,1):
                        if h*r*t:
                            g[tuple(sorted((i,j,k)))]+=h*r*t
            assert {t:v for t,v in g.items() if v}==f
        counts.update(dict(positive=len(S),equal=len(E),square=len(pairs)))
        print(w,'matched',len(S),len(E),len(pairs))
    print('Cubic totals',*counts.values())
    base=quartic137.basic()
    first=dense135.dense('AGkbMi','I',base_only=True)
    assert base[:6]==first
    last=quartic()
    assert base[6:]==last
    quartic137.verify(first+last)
    print('AGkbMi matched',*map(len,base))
    print('Both fourth-weight evaluations used are from row 61 at A and G.')

if __name__=='__main__':
    main()
