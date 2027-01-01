"""Character and quotient calculations adapted from GST v3.206."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).with_name('limit.py')))
from collections import Counter
from functools import cache
from math import prod
from flint import fmpz_poly as Poly

x = Poly([0,1])

def tree(limit,G=()):
    yield G
    if len(G)>=limit:return
    for f in range(max(G,default=0)+1,2*len(G)+2):
        if all(i in G or f-i in G for i in range(1,f//2+1)):
            yield from tree(limit,G+(f,))

def data(G):
    S=[j for j in range(max(G,default=-1)+2) if j not in G]
    jumps=tuple(b-a-1 for a,b in zip(S,S[1:]))
    rows=tuple(sorted((i for i in jumps if i),reverse=True))
    cols=tuple(sum(r>=j for r in rows) for j in range(1,max(rows,default=0)+1))
    arf=all(a+b-c not in G for i,a in enumerate(S) for b in S[:i+1]
            for c in S if c<=b)
    return S,jumps,rows,cols,arf

def anti(G):
    # Difference of two selected gaps must again be a gap.
    masks=[sum(1<<j for j in range(i) if a-G[j] in G) for i,a in enumerate(G)]
    @cache
    def dp(bits):
        if bits==0:return Poly([1])
        i=bits.bit_length()-1
        return dp(bits^(1<<i))+x*dp(bits&masks[i])
    return dp((1<<len(G))-1)

@cache
def gaussian(n,j):
    if j<0 or j>n:return Poly([])
    if j==0 or j==n:return Poly([1])
    return gaussian(n-1,j-1)+x**j*gaussian(n-1,j)

@cache
def character(r):
    h=[Poly([1])]
    for i,a in reversed(list(enumerate(r))):
        v=[Poly([]) for _ in range(a+1)]
        delta=a-(r[i+1] if i+1<len(r) else 0)
        for b,G in enumerate(h):
            for j in range(delta+b+1):
                v[j]+=x**(j*(a+2-delta-b))*gaussian(delta+b,j)*G
        h=v
    return sum(h,Poly([]))


from math import gcd,isqrt
from flint import nmod_mat
P = 65521
assert all(P%i for i in range(2,isqrt(P)+1))

def upper(gens):
    m,*other=sorted(gens)
    a = {j:1<<(8*(j-2)) for j in range(2,m+1)}
    B = [[0]]
    T = {}
    cf = {(d,0):[1] for d in other}
    for w in range(1,160):
        var=range(2,min(m,w)+1)
        serial=sorted({b+a[j] for j in var for b in B[w-j]},reverse=True)
        ix={b:i for i,b in enumerate(serial)}
        Z={j:[ix[b+a[j]] for b in B[w-j]] for j in var}
        n=len(ix)
        rows=[]
        def put(row,j,vec,sign):
            for e,c in vec:
                row[Z[j][e]]=(row[Z[j][e]]+c*sign)%P
        for i in var:
            for j in range(i+1,min(m,w-i)+1):
                for X,Y in zip(T[w-i,j],T[w-j,i],strict=True):
                    if len(X)==len(Y)==1 and X[0][1]==Y[0][1] and Z[i][X[0][0]]==Z[j][Y[0][0]]:
                        continue
                    row=[0]*n
                    put(row,i,X,1)
                    put(row,j,Y,-1)
                    if any(row):rows.append(row)
        # Coefficients of d Z' P_d - m Z P_d' = 0 in weight w.
        keep={}
        for d in other:
            if w>=d+m:continue
            row=[0]*n
            for i in var:
                if w-i<=d:
                    put(row,i,enumerate(cf[d,w-i]),m*(w-i)-d*i)
            if w>d:
                if any(row):rows.append(row)
            else:
                keep[d]=row
        if rows:
            R,r=nmod_mat(rows,P).rref()
            piv={}
            l=0
            for i in range(r):
                while not R[i,l]:l+=1
                piv[l]=i
            free=[i for i in range(n) if i not in piv]
        else:
            free=list(range(n))
            piv={}
        B.append([serial[i] for i in free])
        D={k:((t,1),) for t,k in enumerate(free)}
        for k,l in piv.items():
            D[k]=tuple((t,P-v) for t,i in enumerate(free) if (v:=int(R[l,i])))
        for j in var:
            T[w,j]=[D[x] for x in Z[j]]
        for d,row in keep.items():
            v=[0]*len(free)
            for k,x in enumerate(row):
                if x:
                    for j,y in D[k]:v[j]+=x*y
            c=pow(-w*m,-1,P)
            cf[d,w]=[x*c%P for x in v]
        if w>=m and not any(B[-m:]):return [len(b) for b in B[:-m]]
    raise ArithmeticError('no termination')


def generators(G):
    m=next(d for d in range(1,len(G)+2) if d not in G)
    return [d for d in range(m,m+max(G,default=-1)+2)
            if d not in G and all(i in G or d-i in G for i in range(m,d//2+1))]

def multiplier(m,h,i):
    return (1+x**m)*gaussian(h+i,i)+sum(x**j for j in range(i+1,m))*gaussian(h-1+i,i)

