"""Exact incidence, relaxation and integer checks. Python 3.10+, Linux/WSL."""
import resource
soft,hard=resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS,(min(n for n in (soft,hard,27_500_000_000) if n>=0),hard))
from itertools import combinations as choose
from math import gcd,prod
if not __debug__: raise SystemExit('Run without -O')
N=range(5)
E=list(choose(N,2))
P=[(i,) for i in N]+E
D=[[int(len(set(e)&set(p))!=1) for p in P] for e in E]
B=[0]*5+[1]*10
L=[]
for l in N:
    i,*rest=[k for k in N if k!=l]
    for j in rest:
        u,v=[k for k in rest if k!=j]
        L.append((l,i,j,u,v))
C=[[int(sum((k in (i,j))-(k in (u,v)) for k in p)==0) for p in P] for l,i,j,u,v in L]
rows=D+[B]+C
rhs=[1]*10+[2]+[1]*15
def dot(a,b):return sum(x*y for x,y in zip(a,b))
for I in E:
    def kind(p):
        k=len(set(I)&set(p))
        return (1-k) if len(p)==1 else (4-k)
    table=[D[E.index(I)]]+[[sum(r[j] for e,r in zip(E,D) if kind(e)==t) for j in range(15)] for t in [3,4]]+[B,[sum(r[j] for z,r in zip(L,C) if z[0] in I) for j in range(15)]]
    for p,row in zip(P,zip(*table)):
        assert row==[(0,3,3,0,3),(1,4,1,0,0),(1,0,3,1,0),(0,3,1,1,2),(1,2,1,1,4)][kind(p)]
        assert dot(row,[1,5,0,2,2])==21-18*(p==I)
        assert dot(row,[0,2,4,9,1])==21-9*(kind(p)==1)
    assert dot([1,6,3,2,6],[1,5,0,2,2])==47
    assert dot([1,6,3,2,6],[0,2,4,9,1])==48
    for vals,n,num in [([1,1,0,4,6],21,47),([2,0,1,3,3],14,32),([0,1,3,2,1],9,21)]:
        w=[vals[kind(p)] for p in P]
        assert sum(w)==num and min(w)>=0
        assert all(dot(r,w)<=n*b for r,b in zip(rows,rhs))
        if n==9:assert all(dot(r,w)==n*b for r,b in zip(rows[:11],rhs))
print('All 10 choices: incidence tables, 20 product identities, 20 restricted optima, 10 vertices passed.')
def powers(n):
    p=2
    while p*p<=n:
        m=1
        while n%p==0:n//=p;m*=p
        if m>1:yield m
        p+=1
    if n>1:yield n
from itertools import product
profiles=[]
for n in range(1,10):
    candidates=[a for a in product(range(n//9+1),repeat=5) if 3*sum(a)==n]
    for a in candidates:
        w=list(a)+[n//3-a[i]-a[j] for i,j in E]
        assert n==9 and sorted(a)==[0,0,1,1,1]
        assert sorted(w[5:])==[1]*3+[2]*6+[3]
        assert all(dot(r,w)<=n*b for r,b in zip(rows,rhs))
    profiles.append(len(candidates))
assert profiles==[0]*8+[10]
print('Degree profiles for n=1,...,9:',profiles)
count=equal=most=relations=0
for h in range(4,51):
    for a,b,c in choose(range(1,h),3):
        if gcd(a,b,c,h)!=1:continue
        count+=1
        T=(0,a,b,c,h)
        G=gcd(*((v-u)*(w-u)*(w-v) for u,v,w in choose(T,3)))
        F=[1]*15
        for m in powers(G):
            classes={t%m for t in T}
            assert len(classes)==2
            p=min((tuple(i for i in N if T[i]%m==r) for r in classes),key=len)
            F[P.index(p)]*=m
        assert prod(F)==G and all(gcd(i,j)==1 for i,j in choose(F,2))
        most=max(most,sum(f>1 for f in F))
        def val(row):return prod(f for f,k in zip(F,row) if k)
        assert all((T[j]-T[i])%val(r)==0 for (i,j),r in zip(E,D))
        e,f,g,k=[sum(prod(t) for t in choose(T,j)) for j in range(1,5)]
        Q=e**4-5*e*e*f+4*f*f+6*e*g-15*k
        assert Q>0 and Q%val(B)**2==0
        sums=[abs(T[i]+T[j]-T[u]-T[v]) for l,i,j,u,v in L]
        assert all(x%val(r)==0 for x,r in zip(sums,C))
        if 0 in sums:
            equal+=1
            assert G<=2*h*h
            for z,(l,*_) in zip(sums,L):
                if z:continue
                relations+=1
                o,r,w,v=[T[i] for i in N if i!=l]
                t=gcd(r-o,w-o)
                x,y=(r-o)//t,(w-o)//t
                assert v-o==t*(x+y) and gcd(x,y)==1
                assert (2*t*x*y)%G==0
                # Each prime power in t is coprime to the fifth difference.
                # Strip the part of G allowed by t, then test for excess.
                assert gcd(t,T[l]-o)==1 and gcd(G//gcd(G,t),t)==1
    if h in (40,50):
        print('Primitive sets through span',h,count)
        print('Sets with equal sums:',equal)
        print('Equalities checked for G | 2txy and valuations:',relations)
        print('Most occupied splits in this finite test:',most)
        assert count=={40:85771,50:215659}[h]
        if h==40:assert equal==15593
print('All checks passed.')
