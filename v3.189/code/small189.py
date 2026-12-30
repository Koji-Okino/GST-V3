"""Recheck the finite k>=24 range by constructing coefficient vectors
without the T variable and computing the quotient ranks over Q throughout.
Run with python -B and python-flint 0.9.0. No tables or earlier code needed.
"""
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, permutations
from math import gcd, prod
from flint import fmpz_mpoly_ctx, fmpq as Q, fmpq_mat as Matrix
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))

def list_gaps():
    cases=defaultdict(list)
    for e in range(6,23):
        for m in range(e+1,24):
            if gcd(e,m)>1:continue
            nongaps={a*e+b*m for a in range(m) for b in range(e)}
            for q in range(m+1,e*m):
                if q in nongaps: continue
                r=e*m-e-m-q
                k=sum(x in nongaps and (r-x) in nongaps for x in range(r+1))
                if k>=24: cases[e,m].append(q)
    return cases

@cache
def mon(w,high):
    if high<2:return ((),) if w==0 else ()
    return tuple(t+(high,)*a for a in range(1+w//high)
                 for t in mon(w-a*high,high-1))

@cache
def coefficient(e,m,t):
    c=Q(1)
    for k,d in enumerate(t): c*=(Q(m,e)-k)/(1+t[:k].count(d))
    return c

def cols(e,u,n,w,base):
    idx={v:k for k,v in enumerate(base)}
    out=[]
    for d in range(u+1,u+n+1):
        for t in mon(w-d,e):
            v=[0]*len(base)
            for z in mon(d,e):
                k=idx.get(tuple(sorted(z+t)))
                if k is not None:v[k]=coefficient(e,u,z)
            out.append(v)
    return out

def projects(e,m,w):
    high=[t for t in mon(w,e) if max(t)>9]
    B=cols(e,m,e-1,w,high)
    return not B or (high and Matrix(B).rank()==len(B))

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
steps=[('',(0,0,4,0)),('c',(0,4,0,0)),('cb',(1,0,0,2)),('cba',(0,0,0,2)),
       ('cbd',(3,0,0,0)),('cbad',(0,0,0,0))]

@cache
def symbols(step):
    kill,target=steps[step]
    sub=[[{tuple(k):x for k,x in f.to_dict().items()
           if all(k['abcd'.index(u)]==0 for u in kill)} for f in row] for row in rows]
    lengths=[min(sum(k[5:]) for row in sub for k in row[h]) for h in range(4)]
    top=[[C.from_dict({k:x for k,x in f.items() if sum(k[5:])==lengths[h]})
          for h,f in enumerate(row)] for row in sub]
    polys=[]
    for I in sets:
        det=zero
        for p in permutations(range(4)):
            sign=(-1)**sum(p[r]>p[t] for r,t in combinations(range(4),2))
            det=det+sign*prod(top[I[r]][p[r]] for r in range(4))
        terms=[]
        for key,x in det.to_dict().items():
            t=tuple(s for s,n in enumerate(key[5:],2) for _ in range(n))
            assert sum(t)==sets[I]
            terms.append((key[:4],t,key[4],x))
        polys.append((sets[I],terms))
    return sum(lengths),polys

@cache
def quotient(e,m,w,l):
    base=[t for t in mon(w,e) if len(t)<=l]
    A=cols(e,m,e-1,w,base)
    L=Matrix(len(A),len(base),[x for v in A for x in v])
    B,r=L.rref()
    pivots=[next(h for h in range(len(base)) if B[k,h]) for k in range(r)]
    return {v:k for k,v in enumerate(base)},B,pivots

def verify(e,m,u,h):
    l,polys=symbols(h)
    vars_=sorted({z for w,terms in polys for z,t,k,c in terms if max(t)<=e})
    assert steps[h][1] in vars_
    A=[]
    for w,terms in polys:
        base,B,pivots=quotient(e,m,w,l)
        block=Matrix(len(vars_),len(base))
        for z,t,k,c in terms:
            if max(t)<=e:
                i,j=vars_.index(z),base[t]
                block[i,j]+=int(c)*u**int(k)*prod(-a for a in t)
        # A common denominator e^l was cleared within every minor.
        reduced=block-Matrix(len(vars_),B.nrows(),[
           block[i,pivots[r]] if r<len(pivots) else 0
           for i in range(len(vars_)) for r in range(B.nrows())])*B
        A.extend(row for row in reduced.transpose().tolist() if any(row))
    assert Matrix(A).rank()==len(vars_),(e,m,u,h)

cases=list_gaps()
assert len(cases)==75 and sum(map(len,cases.values()))==3110
remaining={pair:v for pair,v in cases.items() if not all(projects(*pair,w) for w in [23,24])}
assert len(remaining)==18 and sum(map(len,remaining.values()))==113
print('3110 gaps via semigroup enumeration, 75 pairs, 57 pairs projected over Q.',flush=True)
n=0
for (e,m),gaps in remaining.items():
    for u in gaps:
        if (e,m,u)==(7,19,20):
            base=mon(25,7)
            T=cols(7,19,6,25,base)+cols(7,20,5,25,base)
            assert (Matrix(T[:-1]).rank(),Matrix(T).rank())==(11,12)
        else:
            for h in range(6): verify(e,m,u,h)
            n+=1
    quotient.cache_clear()
assert n==112
print('112 cases x 6 stages = 672 full column ranks over Q. Direct (7,19,20): 11 to 12.')

# Also test the prior overlap by the multinomial expansion in (18).
base=mon(29,7)
T=cols(7,9,6,29,base)+cols(7,24,5,29,base)
assert (Matrix(T[:-1]).rank(),Matrix(T).rank())==(189,190)
print('Overlap (7,9,24) by rational multinomial expansion: 189 to 190.')
