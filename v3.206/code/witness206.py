"""Check all non-Arf witnesses at small genus and selected longer patterns."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from profile206 import data,tree
from math import factorial
from flint import fmpq_mat,fmpq

def test(G):
    S,J,r,l,arf=data(G)
    if arf:return
    if J!=r:
        k=next(i for i in range(1,len(r)+1) if sum(J[:i])<sum(r[:i]))
        assert sum(r[:k])+k>S[k]
        return
    i,a,b=next((i,a,b) for i,d in enumerate(S) for a in S[i:] for b in S[i:] if a+b-d in G)
    j=next(j for j,d in enumerate(S) if d>a+b-S[i])
    k=i+j
    n=S[i]+S[j]-2*i
    S+=list(range(S[-1]+1,S[-1]+k+4))
    assert S[i]-S[i-1]>=4 and S[i]-S[i-1]-S[j+1]+S[j]>=3
    for t in range(2*i+1):
        h=t//2
        V=[S[h]+S[q] for q in range(h+t%2,k-h+1)]
        if h==i:V[-1]=a+b
        assert len(set(V))==len(V)==k-t+1
        for v in V:
            assert v<n+t and v not in G
            assert sum(y not in G and v-y not in G for y in range(v+1))>=t+1
    return i,j,n,k

def parts(n,m,lo=2):
    if n==0:yield ()
    for i in range(lo,min(n,m)+1):
        for r in parts(n-i,m,i): yield (i,)+r

def rational(G):
    # Direct check of the witness in logarithmic variables. Retain only
    # terms of degree <=k. Use all variables through n, even above m.
    i,j,n,k=test(G)
    basis=[p for p in parts(n,n) if len(p)<=k]
    def coeff(p):
        v=1
        for b in set(p):v*=factorial(p.count(b))
        return fmpq(1,v)
    A=[];B=[]
    for w in range(2,n+1):
        for tail in parts(n-w,n):
            if len(tail)>=k:continue
            for d in range(1,w):
                if d in G:continue
                row={tuple(sorted(tail+p)):d**len(p)*coeff(p) for p in parts(w,n) if len(p)+len(tail)<=k}
                A.append([row.get(e,0) for e in basis])
            for t in range(1,k+1-len(tail)):
                if sum(d not in G for d in range(1,w))<t:continue
                row={tuple(sorted(tail+p)):factorial(t)*coeff(p) for p in parts(w,n) if len(p)==t}
                B.append([row.get(e,0) for e in basis])
    def derivative(e):
        if len(e)!=k:return 0
        h=[1]+[0]*(2*i)
        for a in e:
            for t in range(2*i,0,-1):h[t]+=a*h[t-1]
        return h[-1]*factorial(2*i)*factorial(k-2*i)*coeff(e)
    v=[derivative(p) for p in basis]
    r,s=fmpq_mat(A).rank(),fmpq_mat(B).rank()
    assert fmpq_mat(A+[v]).rank()==r and fmpq_mat(B+[v]).rank()==s+1
    print("Rational witness i j n k columns ranks",i,j,n,k,len(basis),r,s)

if __name__=='__main__':
    a=b=0
    for G in tree(14):
        if data(G)[-1]:continue
        if test(G):a+=1
        else:b+=1
    print("Derivative witnesses, unsorted witnesses",a,b)
    for G in ((1,2,3,4,6,7,9,11),(1,2,3,4,5,6,8,9,11,13)):
        rational(G)
