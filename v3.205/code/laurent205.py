"""Upper certificates from the Laurent ideal and integer gap posets."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).with_name("limit.py")))
from functools import cache
from math import gcd
from flint import nmod_mat
PRIME = 1000003
assert all(PRIME % k for k in range(2,1001))

def gaps(degrees):
    ok=[True]
    for n in range(1,min(degrees)*max(degrees)+1):
        ok.append(any(n>=d and ok[n-d] for d in degrees))
        if len(ok)>=min(degrees) and all(ok[-min(degrees):]): break
    else: raise ArithmeticError("conductor")
    gaps=[i for i,b in enumerate(ok) if not b]
    up=[sum(1<<j for j,y in enumerate(gaps) if y>=x and ok[y-x]) for x in gaps]
    down=[sum(1<<j for j,b in enumerate(up) if (b>>i)&1) for i in range(len(gaps))]
    @cache
    def count(mask):
        if not mask: return 1
        i=max((j for j in range(len(gaps)) if (mask>>j)&1),
              key=lambda j:(mask&down[j]).bit_count()*(mask&up[j]).bit_count())
        return count(mask&~up[i])+count(mask&~down[i])
    return len(gaps),count((1<<len(gaps))-1)

def upper(degrees):
    e,*rest=sorted(degrees)
    # At weight w take the direct sum of all x_j times earlier quotients.
    # Commutativity identifies different choices of the last variable.
    one=nmod_mat([[1]],PRIME)
    hist=[1]
    coeff={(d,0):one for d in rest}
    maps={}
    for w in range(1,160):
        ids=list(range(2,min(e,w)+1))
        start={}
        n=0
        for j in ids:
            start[j]=n
            n+=hist[w-j]
        count=sum(hist[w-i-j] for j in ids for i in ids if i<j and i+j<=w)
        rel=nmod_mat(count+sum(d<w for d in rest),n,PRIME)
        r=0
        for i in ids:
            for j in ids:
                if i>=j or i+j>w: continue
                for u in range(hist[w-i-j]):
                    for a,b,s in [(i,j,1),(j,i,-1)]:
                        A=maps[w-a,b]
                        for l in range(A.ncols()):
                            rel[r,start[a]+l]=s*A[u,l]
                    r+=1
        new={}
        for d in rest:
            # Logarithmic differentiation of (1+sum x_j z^j)^(d/e).
            v=nmod_mat(1,n,PRIME)
            for j in ids:
                fac=((d+e)*j-e*w)*pow(e*w,-1,PRIME)%PRIME
                for l in range(hist[w-j]):
                    v[0,start[j]+l]=coeff[d,w-j][0,l]*fac
            if w>d:
                for l in range(n): rel[r,l]=v[0,l]
                r+=1
            new[d]=v
        assert r==rel.nrows()
        reduced,rank=rel.rref()
        pivots={next(l for l in range(n) if reduced[u,l]):u for u in range(rank)}
        free=[l for l in range(n) if l not in pivots]
        hist.append(len(free))
        proj=nmod_mat(n,len(free),PRIME)
        for l,a in enumerate(free):
            proj[a,l]=1
            for b,u in pivots.items(): proj[b,l]=-reduced[u,a]
        assert (rel*proj)==nmod_mat(r,len(free),PRIME)
        for j in ids:
            A=nmod_mat(hist[w-j],len(free),PRIME)
            for u in range(hist[w-j]):
                for l in range(len(free)): A[u,l]=proj[start[j]+u,l]
            maps[w,j]=A
        for d in rest:
            coeff[d,w]=new[d]*proj
            if w>d: assert coeff[d,w]==nmod_mat(1,len(free),PRIME)
        if len(hist)>=e and not any(hist[-e:]): return hist[:-e]
    raise ArithmeticError("no zero block")

def verify(degrees):
    assert gcd(*degrees)==1
    g,L=gaps(degrees)
    C=upper(degrees)
    assert sum(C)==L
    print('degrees',*degrees,'g',g,'length',L,'top',len(C)-1,'last',C[-1],'C',*C,flush=True)
    return C
if __name__=='__main__':
    cases=[(6,13,14),(7,13,25),(8,9,11),(7,8,11),(7,9,15),
           (7,8,10),(7,8,12),(5,11,13),(13,5,14),(16,5,18),
           (5,6,7,8,9),(6,8,9,11),(6,10,15),(7,15,16),(9,10,12),(11,9,14),(10,9,25)]
    for d in cases: verify(d)
    print('Laurent upper bounds meet gap counts',len(cases))
