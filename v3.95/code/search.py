"""Coefficient enumeration and exact ray recovery from GST v3.94."""
import limit
from moment import prod, split, eliminate
from itertools import product
from functools import lru_cache
import math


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

