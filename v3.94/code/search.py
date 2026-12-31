"""Optional rediscovery at the archived poles. The LP reads no multipliers."""
import limit
from moment import (LET, F, prod, setup, split, verify, verify_all, eliminate, orbit)
from itertools import combinations_with_replacement as combinations_repeat, product
from functools import lru_cache
from pathlib import Path
import sys, json, math
import numpy as np
import scipy.sparse as sp
import scipy.optimize as opt


@lru_cache(None)
def coeffs(mc):
    return sorted((b for b in product(range(-mc,mc+1),repeat=5)
                   if sum(b)==0 and next((x for x in b if x),0)>0 and math.gcd(*b)==1),
                  key=lambda b:(max(map(abs,b)),sum(map(abs,b)),b))
def system(p,w,r,mc,dmax,allow=False):
    contrasts=[]
    for b in coeffs(mc):
        spec=split(p,w,r,b)
        if spec and len(spec[2])<=dmax and (allow or not spec[2] or spec[2][0][0]>=0):contrasts.append(b)
    return contrasts

def raw(q,images):
    f={}
    for (i,j),c in q.items():
        for x,a in images[i].items():
            for y,b in images[j].items():
                t=(x,y) if x<=y else (y,x)
                f[t]=f.get(t,0)+c*a*b
    return {k:v for k,v in f.items() if v}
def primitive(row):
    return {i:x//g for g in [math.gcd(*row.values())] for i,x in row.items() if x}
def solve(rows,n):
    # Greedy sparse elimination of a homogeneous system. Return a primitive integer ray.
    nonzero=set(range(n));pivots=[]
    rows=[primitive(row) for row in rows if row]
    while rows:
        t=min(range(len(rows)),key=lambda j:len(rows[j]))
        eq=rows.pop(t)
        i=min(eq,key=lambda i:abs(eq[i]))
        pivots.append((i,eq))
        nonzero.remove(i)
        b=eq[i]
        new=[]
        for row in rows:
            if i in row:
                a=row[i]
                vals={j:v*b for j,v in row.items()}
                for j,v in eq.items():
                    vals[j]=vals.get(j,0)-v*a
                row=primitive(vals)
            if row:new.append(row)
        rows=new
    if len(nonzero)!=1:return
    vals=[0]*n
    vals[nonzero.pop()]=1
    for i,row in reversed(pivots):
        q=-sum(vals[j]*v for j,v in row.items())
        b=row[i]; g=math.gcd(q,b)
        if b<0:g=-g
        if b!=g:vals=[v*(b//g) for v in vals]
        vals[i]=q//g
    if next(v for v in vals if v)<0:vals=[-v for v in vals]
    return vals
def recover(X,V,edges,linear,strict,mom,extra,k):
    npair=len(edges)
    ids=[i for i,v in enumerate(X) if abs(v)>1e-10]
    mo=len(mom)
    if not ids or ids[0]>=npair:return
    images=eliminate(linear,k)
    den=math.lcm(*(v.denominator for f in images for v in f.values()))
    images=[{j:int(c*den) for j,c in v.items()} for v in images]
    rows={}
    for j,i in enumerate(ids):
        if i<npair:
            u,v=edges[i]; q=prod(strict[u],strict[v])
        else:
            q=mom[i-npair]
        z=raw(q,images)
        for tag,val in z.items():rows.setdefault(tag,{})[j]=val
    for c,col in enumerate(zip(*extra)):
        y=sum(v*x for v,x in zip(col,X[npair:]))
        if c<4 or abs(y)<1e-10:
            rows[c]={j:col[i-npair] for j,i in enumerate(ids) if i>=npair and col[i-npair]}
    vals=solve(list(rows.values()),len(ids))
    if not vals:return
    pairs=[[*edges[i],q] for i,q in zip(ids,vals) if i<npair and q]
    wt=[0]*mo
    for i,q in zip(ids,vals):
        if i>=npair:wt[i-npair]=q
    return pairs,wt

def reduced(p,w,r,V,short=False):
    linear,strict,mom,extra,k=setup(p,w,r,V)
    n=len(w);nH=(19-n)//2
    Z=np.eye(k); left=set(range(2,k))
    for u in linear:
        v=sum(c*Z[i] for i,c in u.items())
        piv=next((j for j in list(range(n,n+nH+4))[::-1]+list(range(n+nH+4,k))[::-1]+list(range(n))[::-1] if abs(v[j])>1e-7),None)
        if piv is None:continue
        Z-=np.outer(Z[:,piv],v/v[piv])
        left.remove(piv)
    Z=Z[:,sorted(left)];Z[abs(Z)<1e-8]=0
    N=len(strict);m=len(mom);d=len(left)
    if m==0 or N>85: return
    edges=list(combinations_repeat(range(N),2));npair=len(edges)
    L=np.zeros((len(strict),d))
    for i,t in enumerate(strict):
        for j,c in t.items(): L[i]+=Z[j]*c
    iq,jq=np.triu_indices(d)
    G=np.zeros((m,len(iq)))
    for i,q in enumerate(mom):
        for (j,l),c in q.items(): G[i]+=c*(Z[j,iq]*Z[l,jq]+Z[j,jq]*Z[l,iq])
    i,j=np.triu_indices(N)
    if len(i)*len(iq)>4e6:return
    H=L[i[:,None],iq]*L[j[:,None],jq]+L[i[:,None],jq]*L[j[:,None],iq]
    G[abs(G)<1e-8]=0;H[abs(H)<1e-8]=0
    M=sp.csc_matrix(np.vstack([H,G]).T)
    E=sp.hstack([sp.csc_matrix((nH+4,npair)),sp.csr_matrix(np.array(extra).T)],format='csr')
    A=sp.vstack([sp.csr_matrix(np.r_[np.ones(npair),np.zeros(m)]),M,E[:4,:]],format='csc')
    C=E[4:,:];b=np.r_[1,np.zeros(A.shape[0]-1)]
    if not short:A=sp.hstack([A,-A[:,npair:]],format='csc')
    if not short:C=sp.hstack([C,-C[:,npair:]],format='csc')
    for ntry in range(2):
        cost=np.r_[np.zeros(npair),np.ones(2*m)]
        if ntry:cost[:npair]=np.random.default_rng(5).random(npair)*.001
        if short:
            sol=opt.linprog(np.zeros(npair+m),A_ub=C,b_ub=np.zeros(nH),A_eq=A,b_eq=b,
                            bounds=[(0,None)]*npair+[(None,None)]*m)
        else:
            sol=opt.linprog(cost,A_ub=C,b_ub=np.zeros(nH),A_eq=A,b_eq=b)
        if not sol.success:return
        X=sol.x if short else np.r_[sol.x[:npair],sol.x[npair:npair+m]-sol.x[npair+m:]]
        ret=recover(X,V,edges,linear,strict,mom,extra,k)
        if not ret: continue
        pairs,weights=ret
        try: verify(p,w,r,V,pairs,weights)
        except AssertionError:
            continue
        return V,pairs,weights

def crossing(p,w,r,V,short=False):
    linear,strict,mom,extra,k=setup(p,w,r,V)
    n=len(w);nH=(19-n)//2
    Z=np.eye(k); left=set(range(2,k))
    for u in linear:
        v=sum(c*Z[i] for i,c in u.items())
        piv=next((j for j in list(range(n,n+nH+4))[::-1]+list(range(n+nH+4,k))[::-1]+list(range(n))[::-1] if abs(v[j])>1e-7),None)
        if piv is None:continue
        Z-=np.outer(Z[:,piv],v/v[piv])
        left.remove(piv)
    Z=Z[:,sorted(left)];Z[abs(Z)<1e-8]=0
    N=len(strict);m=len(mom);d=len(left)
    if m==0 or N>85: return
    edges=list(combinations_repeat(range(N),2));npair=len(edges)
    L=np.zeros((len(strict),d))
    for i,t in enumerate(strict):
        for j,c in t.items(): L[i]+=Z[j]*c
    iq,jq=np.triu_indices(d)
    G=np.zeros((m,len(iq)))
    for i,q in enumerate(mom):
        for (j,l),c in q.items(): G[i]+=c*(Z[j,iq]*Z[l,jq]+Z[j,jq]*Z[l,iq])
    i,j=np.triu_indices(N)
    if len(i)*len(iq)>4e6:return
    H=L[i[:,None],iq]*L[j[:,None],jq]+L[i[:,None],jq]*L[j[:,None],iq]
    G[abs(G)<1e-8]=0;H[abs(H)<1e-8]=0
    M=sp.csc_matrix(np.vstack([H,G]).T)
    E=sp.hstack([sp.csc_matrix((nH+4,npair)),sp.csr_matrix(np.array(extra).T)],format='csr')
    eqs=[]
    i=0
    for z in V:
        arc=split(p,w,r,z)[2]
        if arc and arc[0][0]<0: i+=2
        else:eqs.append(i);i+=1
    assert i==m
    G=sp.vstack([M,E],format='csc')
    idx=[npair+i for i in eqs]
    pos=[i for i in range(npair+m) if i not in idx]

    B=G[:-nH,:];C=G[-nH:,:]
    norm=np.array([float(i in pos) for i in range(npair+m)])
    A=sp.vstack([sp.csc_matrix(norm),B],format='csc')
    b=np.zeros(A.shape[0]);b[0]=1
    L=sp.hstack([A,-A[:,idx]],format='csc')
    R=sp.hstack([C,-C[:,idx]],format='csc')
    cost=np.r_[np.zeros(npair),np.ones(m+len(idx))]
    sol=opt.linprog(cost,A_eq=L,b_eq=b,A_ub=R,b_ub=np.zeros(nH))
    if not sol.success:return
    x=sol.x[:npair+m].copy();x[idx]-=sol.x[npair+m:]
    rec=recover(x,V,edges,linear,strict,mom,extra,k)
    if not rec:return
    pairs,weights=rec
    assert all(weights[i]>=0 for i in range(m) if i not in eqs)

    verify(p,w,r,V,pairs,weights)
    return V,pairs,weights

def batch(table,source,target):
    rows=[tuple(s.split()) for s in table.read_text().splitlines()]
    # Only retain row number, pole, coefficient range and residual degree bound.
    specs=[]
    for line in source.read_text().splitlines():
        i,_,_,_,r,V,_,_=json.loads(line)
        p,w=rows[i-1]
        mc=max(abs(x) for v in V for x in v)
        d=max(len(split(p,w,r,v)[2]) for v in V)
        allow=any(arcs and arcs[0][0]<0 for arcs in [split(p,w,r,v)[2] for v in V])
        specs.append((i,r,mc,d,allow))
    records=[]
    for i,r,mc,d,allow in specs:
        p,w=rows[i-1]
        V=system(p,w,r,mc,d,allow)
        out=crossing(p,w,r,V) if allow else reduced(p,w,r,V,short=(i==101))
        if not out: raise ValueError(('LP failed to recover a certificate',i))
        group=orbit(p,w)
        mem=[k for k,(q,u) in enumerate(rows,1) if q==p and u in group]
        records.append([i,p,w,mem,r,*out])
    covered,stats=verify_all(rows,records)
    with target.open('x',encoding='ascii',newline='\n') as f:
        for rec in records:
            print(json.dumps(rec,separators=(',',':')),file=f)
    print(len(records),'verified certificates,',len(covered),'orders.')
    print('Byte-identical to archived certificate file:',target.read_bytes()==source.read_bytes())

if __name__=='__main__':
    if len(sys.argv)!=4:raise SystemExit('Usage: search.py INPUT_ORDERS ARCHIVED_CERTIFICATES NEW_FILE')
    batch(*map(Path,sys.argv[1:]))
