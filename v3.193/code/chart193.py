"""Review the fixed-map pencil projections by remainders modulo 65537."""
from pathlib import Path
from runpy import run_path
from itertools import product, permutations
from collections import Counter
base=Path(__file__).resolve().parent
run_path(str(base/"limit.py"))
from flint import nmod_poly
ref=run_path(str(base/"stars193.py"))
p=65537
assert all(p%k for k in range(2,257))
I=256
assert (I*I+1)%p==0

def P(*c):
    return nmod_poly(list(c),p)
def reduce(x):
    return int(x.numerator)*pow(int(x.denominator),-1,p)%p
def lift(poly):
    return P(*(reduce(x) for x in poly.coeffs()))
def div(a,b):
    q,r=divmod(a,b)
    assert not r
    return q

z=P(0,1)
x,y=361*(1-z*z),z*(931+31*z)
K=I*(x*x+y*y),x*x-y*y,2*x*y
roots=[tuple(t for t in range(p) if not k(t)) for k in K]
assert len(set(sum(roots,())))==12 and all(len(r)==4 for r in roots)
labels=[(x,y),(-y,x),(y,x),(x,-y)]
pairs=[]
directions=[]
sets=[]
for j,group in enumerate(roots):
    refroots=[(reduce(a)+I*reduce(b))%p for a,b in ref["ROOTS"][j]]
    assert set(refroots)==set(group)
    sets.append({r:refroots.index(r) for r in group})
    # The first pair at a root has the same direction as label zero.
    z0=group[0]
    rootpairs=[]
    dirs=[]
    for t in group:
        a,b=x(t),y(t)
        pairing={k for k,(u,v) in enumerate(labels) if a*v(t)==b*u(t)}
        assert len(pairing)==2 and 0 in pairing
        rootpairs.append(pairing)
        dirs.append(int(x(t)*y(z0)==y(t)*x(z0)))
    assert all(s==rootpairs[0] for s in rootpairs)
    assert sum(dirs)==2
    directions.append(dirs)
    pairs.append(rootpairs[0])

def assignments():
    # Orient pairs by whether label zero belongs. The first four bits
    # range over precisely the two conjugate pairs, the remaining
    # eight bits are unrestricted.
    groups=[]
    for j,pair in enumerate(roots):
        options=[]
        for bits in product((0,1),repeat=4):
            if j==0 and any(bits[r]!=bits[s] for r in range(4)
                            for s in range(4) if abs(sets[0][pair[r]]-sets[0][pair[s]])==2):
                continue
            options.append(frozenset(t for t,b in zip(pair,bits) if b))
        groups.append(options)
    for sets0 in product(*groups):
        whole=0
        for j,chosen in enumerate(sets0):
            if len(chosen)==2:
                whole+=int(len({v for t,v in zip(roots[j],directions[j]) if t in chosen})==1)
        if whole>1:
            continue
        for i,h in permutations(range(4),2):
            selected=[subset if i in q else frozenset(roots[j])-subset
                      for j,(subset,q) in enumerate(zip(sets0,pairs))]
            j=next(u for u,q in enumerate(pairs) if (i in q)==(h in q))
            k,l=sorted((u for u in range(3) if u!=j),key=lambda u: (len(selected[u]),u))
            key=tuple(len(selected[u]) for u in (j,k,l))
            row={(3,2,2):3,(2,1,2):5,(2,2,2):8,(1,1,2):11,
                 (1,2,2):13,(0,2,2):16}.get(key)
            if row is None:continue
            yield row,(i,h,j,k,l,*(frozenset(sets[u][t] for t in selected[u])
                                    for u in (j,k,l)))

def interpolate(s,subset,r):
    # Take V=(1,1) where allowed, otherwise V=(1,0).
    u,v=labels[r]
    sign=P()
    den=P(1)
    for t in roots[s]:
        a,b=int(u(t)),int(v(t))
        d=int(a!=b)
        num=(I*(a+b*d),a-b*d,b+a*d)[s]
        sig=num*pow(b-a*d,-1,p)%p
        assert sig in (1,p-1)
        if sets[s][t] in subset:
            den*=z-t
        else:
            sig=-sig
        rest=div(K[s],z-t)
        sign+=rest*(sig*pow(int(rest(t)),-1,p)%p)
    return den,[sign*z**k % K[s] for k in range(3)]

def alternative(j,k,s,t,r,c,d):
    u,v=labels[r]
    polar=(I*v,-v,u)
    correction=div(c*polar[j]*K[k]+d*polar[k]*K[j],u)
    assert correction.degree()<=4
    a,f=interpolate(j,s,r)
    b,g=interpolate(k,t,r)
    leftover=div(K[j]*K[k],a*b)
    return tuple(div(c*m*K[k]+d*n*K[j]-z**l*correction,leftover)
                 for l,(m,n) in enumerate(zip(f,g)))
def check():
    found=set(assignments())
    assert len(found)==2784 and found==set(ref["cases"]())
    checks=set()
    for row,(i,h,j,k,l,C,U,V) in found:
        e,f=ref["E"][i],ref["E"][h]
        A=frozenset(range(4))
        checks.add((k,l,U,V,i,e[k],-e[l]))
        checks.add((k,l,A-U,A-V,h,e[k],-e[l]))
        checks.add((j,k,C,U,i,e[j],-e[k]))
        checks.add((j,k,C,A-U,h,f[j],-f[k]))
    for args in checks:
        alt=alternative(*args)
        direct=tuple(map(lift,ref["combine"](*args)))
        assert direct==alt,args
    print("Ordered allocations",len(found),"distinct row constructions",len(checks))
    print("All projection coefficients agree modulo",p)
if __name__=="__main__":check()
