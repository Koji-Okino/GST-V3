"""Integral coefficient rows from [1], Section 2, and their full determinants."""
import limit
from collections import Counter
from itertools import combinations, permutations
from math import prod
from flint import fmpz_mpoly_ctx
C=fmpz_mpoly_ctx.get(list('abcdq')+['y'+str(h) for h in range(2,10)])
a,b,c,d,q,*y=C.gens()
zero=C.constant(0)
y=[1,0]+y
P=[c*y[4]+d*y[2]**2,b*y[3],a*y[2],zero,C.constant(1)]

def apply(f,s):
    dest=[zero]*(len(f)+s)
    for j,z in enumerate(f):
        dest[j+s]=dest[j+s]+(j+s+1+q)*z
        if j:dest[j-1]=dest[j-1]-j*y[s+1]*z
        if s==2:dest[j]=dest[j]+q*y[2]*z
        assert all(v<=0 for v in z.degrees()[13-s:])
        for k in range(2,10-s):
            dest[j]=dest[j]+k*(y[k+s]-y[k-1]*y[s+1])*z.derivative(k+3)
    return dest

def rem(v):
    assert not any(v[5:])
    return [z-h*v[4] for z,h in zip(v[:4],P)]
def op(f):
    return rem([(q+len(f)+1)*w-z for w,z in zip(apply(f,2),apply(apply(f,1),1))])
def shift(f):return rem(apply(f,1))
U=op(P);V=shift(U)
rows=[U,V,shift(V),op(U),shift(shift(V)),op(V),shift(op(U))]
assert sum(len(z.to_dict()) for row in rows for z in row)==3122
sets={tuple(I):sum([6,7,8,8,9,9,9][k] for k in I)-6 for I in combinations(range(7),4)}
sets={I:w for I,w in sets.items() if w<=24}
assert Counter(sets.values())=={23:1,24:6}

def expand(modulus):
 with open('template.txt','w') as out:
  for I,w in sets.items():
    f=zero
    for p in permutations(range(4)):
        sign=(-1)**sum(p[r]>p[t] for r,t in combinations(range(4),2))
        f=f+sign*prod(rows[I[r]][p[r]] for r in range(4))
    for k,x in f.to_dict().items():
        assert sum(i*t for i,t in enumerate(k[5:],2))==w
        print(*k,int(x)%modulus,file=out)
    print(-1,file=out)
