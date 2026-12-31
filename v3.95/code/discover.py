"""Rediscover nine certificates from row numbers and search settings alone.

Uses NumPy and SciPy for discovery. Each result passes the exact verifier.
Run from the archive root with a fresh output path.
"""
import limit
from itertools import combinations_with_replacement as combinations_repeat
import json
from pathlib import Path
import sys

import numpy as np
import scipy.sparse as sp
import scipy.optimize as opt

from enhanced import comparisons, constraints, extra_points, verify_all
from moment import orbit, setup, split
from search import coeffs, recover, system

# One-based input row, zero-based pole, bound on extra contrasts, add squares.
SPECS=[(9,6,1,False),(10,5,1,False),(15,1,1,False),(17,7,1,False),
       (34,2,1,False),(36,4,1,False),(85,7,1,False),
       (53,1,2,True),(57,4,2,True)]


def possibilities(p,w,r,bound,use_squares):
    V=system(p,w,r,2,2,True)
    X=[]
    for b in coeffs(bound):
        try:
            extra_points(p,w,r,b)
        except AssertionError:
            continue
        X.append(b)

    # Keep comparisons whose order is not already forced by disjoint intervals.
    n=len(w)
    k=n+(19-n)//2+4
    intervals={j:(j,j) for j in range(1,n)}
    for b in V:
        for i,j in split(p,w,r,b)[2]:
            if i>=0:
                intervals[k]=(i,j)
                k+=1
    W=sorted((i,j) for i,j in comparisons(p,w,r,V) if intervals[i][1]>intervals[j][0])
    squares=[]
    if use_squares:
        for i in range(2,k):
            squares.append([[i,1]])
            for j in range(2,i):
                for sign in (1,-1):
                    squares.append([[i,1],[j,sign]])
    return V,X,W,squares


def optimize(p,w,r,V,X,W,squares):
    linear,strict,mom,ex,k,flags,nstrict=constraints(p,w,r,V,X,W,squares)
    n=len(w);nH=(19-n)//2
    Z=np.eye(k);left=set(range(2,k))
    for u in linear:
        v=sum(c*Z[i] for i,c in u.items())
        piv=next((j for j in list(range(n,n+nH+4))[::-1]+list(range(n+nH+4,k))[::-1]+list(range(n))[::-1] if abs(v[j])>1e-7),None)
        if piv is None:continue
        Z-=np.outer(Z[:,piv],v/v[piv])
        left.remove(piv)
    Z=Z[:,sorted(left)];Z[abs(Z)<1e-8]=0
    N=len(strict);m=len(mom);d=len(left)
    if m==0 or N>95: return
    edges=list(combinations_repeat(range(N),2));npair=len(edges)
    L=np.zeros((len(strict),d))
    for i,t in enumerate(strict):
        for j,c in t.items(): L[i]+=Z[j]*c
    iq,jq=np.triu_indices(d)
    G=np.zeros((m,len(iq)))
    for i,q in enumerate(mom):
        for (j,l),c in q.items(): G[i]+=c*(Z[j,iq]*Z[l,jq]+Z[j,jq]*Z[l,iq])
    i,j=np.triu_indices(N)
    if len(i)*len(iq)>7e6:return
    H=L[i[:,None],iq]*L[j[:,None],jq]+L[i[:,None],jq]*L[j[:,None],iq]
    G[abs(G)<1e-8]=0;H[abs(H)<1e-8]=0
    M=sp.csc_matrix(np.vstack([H,G]).T)
    E=sp.hstack([sp.csc_matrix((nH+4,npair)),sp.csr_matrix(np.array(ex).T)],format='csr')
    idx=[npair+i for i,y in enumerate(flags) if not y]
    norm=np.r_[[int(j<nstrict) for i,j in edges],np.array(flags)==1]
    A=sp.vstack([sp.csc_matrix(norm),M,E[:4,:]],format='csc')
    C=E[4:,:];b=np.r_[1,np.zeros(A.shape[0]-1)]
    LA=sp.hstack([A,-A[:,idx]],format='csc')
    LC=sp.hstack([C,-C[:,idx]],format='csc')
    for ktry in range(3):
        cost=np.r_[np.zeros(npair),np.ones(m+len(idx))]
        if ktry:cost[:]+=np.random.default_rng(ktry+3).random(len(cost))*.01
        sol=opt.linprog(cost,A_eq=LA,b_eq=b,A_ub=LC,b_ub=np.zeros(nH))
        if not sol.success:return
        x=sol.x[:npair+m].copy();x[idx]-=sol.x[npair+m:]
        out=recover(x,V,edges,linear,strict,mom,ex,k)
        if not out:
            continue
        pairs,wt=out

        return pairs,wt
    return None


def compact(p,w,r,V,X,W,squares,pairs,wt):
    # Remove unused comparisons, extra contrasts and squares.
    _,strict,mom,_,_=setup(p,w,r,V)
    n=len(strict)
    used=sorted({j-n for l,m,z in pairs for j in (l,m) if j>=n})
    short_W=[W[j] for j in used]
    ren=lambda j:j if j<n else n+used.index(j-n)
    pairs=[[ren(a),ren(b),c] for a,b,c in pairs]
    y=len(mom)
    weights=wt[:y]
    short_X=[]
    for b in X:
        _,_,pts=extra_points(p,w,r,b)
        d=len(pts)
        if any(wt[y:y+d]):
            short_X.append(b)
            weights.extend(wt[y:y+d])
        y+=d
    short_sq=[]
    for v in squares:
        if wt[y]:
            short_sq.append(v)
            weights.append(wt[y])
        y+=1
    assert y==len(wt)
    return V,short_X,short_W,pairs,weights,short_sq


def rediscover(table,target):
    rows=[tuple(s.split()) for s in table.read_text(encoding='ascii').splitlines()]
    records=[]
    for i,r,bound,quad in SPECS:
        p,w=rows[i-1]
        V,X,W,squares=possibilities(p,w,r,bound,quad)
        out=optimize(p,w,r,V,X,W,squares)
        if not out:
            raise ValueError(('LP failed at input',i))
        words=orbit(p,w)
        mem=[j for j,(q,t) in enumerate(rows,1) if p==q and t in words]
        records.append([i,p,w,mem,r,*compact(p,w,r,V,X,W,squares,*out)])
    covered,stats=verify_all(rows,records)
    with target.open('x',encoding='ascii',newline='\n') as f:
        for rec in records:
            print(json.dumps(rec,separators=(',',':')),file=f)
    print(len(records),'verified certificates,',len(covered),'orders.',dict(stats))


if __name__=='__main__':
    if len(sys.argv)!=3:
        raise SystemExit('Usage: discover.py INPUT_ORDERS NEW_FILE')
    rediscover(*map(Path,sys.argv[1:]))
