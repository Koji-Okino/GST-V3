"""Direct monomial reduction of logarithmic differential equations.
The border algorithm is adapted from v3.205. Only upper bounds are used.
"""
from pathlib import Path
from runpy import run_path
from math import gcd, isqrt
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from profile206 import anti,tree,data,character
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

def main():
    n=arf=checked=classes=0
    for G in tree(9):
        S,j,r,l,ok=data(G)
        h=upper(generators(G))
        L=int(anti(G)(1))
        H=character(r)
        assert sum(h)==L and len(h)<=H.degree()+1
        assert all(c<=H[i] for i,c in enumerate(h))
        assert (sum(h)==H(1))==ok
        if j==r and not ok:
            assert G == (1,2,3,4,6,7,9,11) and L == 57 and H(1) == 60
            assert [int(H[i])-(h[i] if i<len(h) else 0)
                    for i in range(H.degree()+1)] == [0]*15+[1]*3
            print("Weakly decreasing jumps, gaps",G,"length",L,"series",*h)
        n+=1;arf+=ok;checked+=len(h);classes+=L
    print("Cases Arf coefficients classes",n,arf,checked,classes)
if __name__=='__main__':main()
