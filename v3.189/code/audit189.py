"""Reverse enumeration. Recheck the certificates by series recurrence at another prime."""
from pathlib import Path
from runpy import run_path
from math import gcd, comb
from functools import cache
from flint import fmpz, nmod_mat
run_path(str(Path(__file__).resolve().with_name("limit.py")))
root=Path(__file__).resolve().parents[1]
p=1000000009
assert fmpz(p).is_prime()

def table(name):
    return [tuple(map(int,r.split())) for r in (root/'results'/name).read_text().splitlines()[1:]]

def reverse():
    # Recover i from the gap congruence using the multiplicative inverse.
    for m in range(7,255):
        for e in range(6,min(m,40)):
            if gcd(e,m)>1:continue
            inverse=pow(e,-1,m)
            for q in range(m+1,e*m-e-m+1):
                r=e*m-e-m-q
                i=r*inverse%m
                j=(r-i*e)//m
                if j<0 or not (4<(i+1)*(j+1)<24):continue
                if (m>=24 and j>=6) or (e>=24 and i+j>=6):continue
                if not i or not j:
                    H,M,N=(e,m,i) if i else (m,e,j)
                    if ((H-4)//2)*(M-N-1)>=N:continue
                else:
                    z=i+j+1
                    stems=4+z*(z-1)
                    if e>=stems+min(i,j)*(min(i,j)+1):continue
                    unif=max(4,j)
                    if m>=stems+i*(i+1) and e>=4*i+unif:continue
                    if m>=stems+j*(j+1) and e>=2*i+unif:continue
                    s=i+1
                    if m>=4+2*i+j*(s+i)*s+comb(j,2)*((s*s+1)//2)*2:continue
                yield (e,m,q,i,j)
def certify(e,m,q,low,columns,dim,rank,rel):
    W=q+5
    @cache
    def mons(n,k):
        if k<low:return [()] if n==0 else []
        return [t+(b,) for b in range(n//k+1) for t in mons(n-k*b,k-1)]
    def basis(w):return mons(w,e) if w>=0 else []
    @cache
    def powers(u,w):
        # [z^w] A(z)^(u/e) from e A B' = u A' B.
        if w==0:return {tuple([0]*(e-low+1)):1}
        ans={}
        for k in range(low,min(e,w)+1):
            mult=((e+u)*k-e*w)*pow(e*w,-1,p)%p
            for t,b in powers(u,w-k).items():
                v=t[:k-low]+(t[k-low]+1,)+t[k-low+1:]
                ans[v]=(ans.get(v,0)+mult*b)%p
        return ans
    def add(x,y):return tuple(a+b for a,b in zip(x,y))
    space={v:t for t,v in enumerate(basis(W))}
    gen=[(m,h,t) for h in range(e-1,0,-1) for t in basis(W-m-h)]
    index={a:b for b,a in enumerate(gen)}
    gen.extend((q,h,t) for h in range(5,0,-1) for t in basis(5-h))
    assert (len(gen),len(space))==(columns,dim)
    A=nmod_mat(dim,columns,p)
    for c,(u,h,t) in enumerate(gen):
        for v,b in powers(u,u+h).items():
            A[space[add(v,t)],c]=b
    assert A.rank()==rank
    if rel:
        pairs=[(i,h,t) for i in range(1,e) for h in range(i+1,e)
               for t in basis(W-2*m-i-h)]
        B=nmod_mat(len(index),len(pairs),p)
        for c,(i,h,t) in enumerate(pairs):
            for a,b,s in [(i,h,1),(h,i,-1)]:
                for v,x in powers(m,m+b).items():
                    B[index[m,a,add(v,t)],c]=s*x%p
        assert B.rank()==rel
    assert rank+rel==columns
    mons.cache_clear()
    powers.cache_clear()

closed=table('projection189.tsv')
remain=table('screen189.tsv')
entries=[v[:5] for v in closed+remain]
assert len(set(entries))==len(entries)==18688 and sorted(reverse())==sorted(entries)
assert all(i*j and (i+1)*(j+1)==k for e,m,q,i,j,k in remain)
print('Reverse enumeration agrees for all',len(entries),'triples.')
for e,m,q,i,j,*data in closed:
    certify(e,m,q,*data)
print(len(closed),'rank certificates verified via recurrence modulo',p)
