"""Test a pair of conductors after applying the lowering operator."""
from pathlib import Path
from runpy import run_path
from functools import cache
from math import prod,gcd
from itertools import combinations
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from flint import nmod_mpoly_ctx,nmod_mat
p=1000000007
ctx=nmod_mpoly_ctx.get(('a','b','c','d'),p)
Z=ctx.gens()
a,b,c,d=Z
vand=prod(Z)*prod(x-y for x,y in combinations(Z,2))
conductors=[(vand*a*b)**2,(vand*c*d)**2]
def partitions(n,m=8):
    if n==0: yield ()
    for i in range(1,min(n,m)+1):
        for t in partitions(n-i,i):yield (i,)+t

@cache
def project(s,num,den,w):
    # Coefficients indexed by x^(w-k)y^k with k<=w/2, for symmetric forms.
    n=1+w//2
    dim=max(0,n-max(0,w-s))
    if not dim:return None
    h=[1]
    for j in range(1,s+3):
        h.append(h[-1]*((j-1)*den-num)*pow(j*den,-1,p)%p)
    mat=[]
    for l in (s+1,s+2):
        g=[h[j]*h[l-j]%p for j in range(l+1)]
        for t in range((w-l)//2+1):
            powers={t,w-l-t}
            mat.append([sum(g[k-z] for z in powers if 0<=k-z<=l)%p for k in range(n)])
    if not mat:
        assert dim==n
        return nmod_mat([[int(t==j) for j in range(n)] for t in range(n)],p)
    K,r=nmod_mat(mat,p).nullspace()
    assert r==dim
    return nmod_mat([[int(K[j,t]) for t in range(r)] for j in range(n)],p)

def image(f,e,m,w):
    blocks={}
    for h in range(max(0,w-2*(m-2)),min(w,2*(e-2))+1):
        A=project(e-2,e,m,h)
        B=project(m-2,m,e,w-h)
        blocks[h]=(A,nmod_mat(A.nrows(),B.nrows(),p),B)
    for (i,j,k,l),v in f.terms():
        if i>=j and k>=l and i+j in blocks:
            blocks[i+j][1][j,l]=int(v)
    return [int(x) for A,R,B in blocks.values() for x in (A.transpose()*R*B).entries()]

def lower(f,e,m):
    W=(e,e,m,m)
    N=e*m
    r=2*(e+m)
    T=[f.derivative(i) for i in range(4)]
    g=sum((N+r-W[i])*T[i]-N//W[i]*Z[i]*T[i].derivative(i) for i in range(4))
    for i,j in combinations(range(4),2):
        g+=2*((W[j]*Z[j]*T[i]-W[i]*Z[i]*T[j])/(Z[i]-Z[j]))
    return g

def run(e,m):
    means=[0]+[((a**l+b**l)*pow(m,-1,p)+(c**l+d**l)*pow(e,-1,p)) for l in range(1,9)]
    basis=[prod(means[l] for l in t) for t in partitions(8)]
    assert len(basis)==22
    work=[[D*f for D in conductors] for f in basis]
    rows=[[] for f in basis]
    ranks=[]
    for t in range(9):
        if t:work=[[lower(g,e,m) for g in pair] for pair in work]
        for row,pair in zip(rows,work):
            for g in pair:row.extend(image(g,e,m,32-t))
        ranks.append(nmod_mat(rows,p).rank())
        if ranks[-1]==22:break
    return ranks
if __name__=='__main__':
    for e in range(10,19):
        for m in range(e+1,20):
            if gcd(e,m)==1:
                ranks=run(e,m)
                assert ranks==([10,22] if (e,m)==(10,11) else [22])
                print(e,m,*ranks)

