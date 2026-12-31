"""Exact checks for GST v3.68. Python 3.10+, Linux/WSL."""
import resource
soft,hard=resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS,(min(n for n in (soft,hard,27_500_000_000) if n>=0),hard))
from itertools import combinations as choose, product
from math import gcd,prod
if not __debug__:raise SystemExit("Run without -O")
N=range(5)
E=list(choose(N,2))
P=[(i,) for i in N]+E
def quart(w,a,b,c):
    s=a+b+c
    return (s-w)**2*(s*s-4*(a*b+b*c+c*a))+4*a*b*c*(2*s-3*w)
def coords(T,I):
    i,j=I
    return (T[j]-T[i],*(T[k]-T[i] for k in N if k not in I))
# Exact derivative for a quartic via the five-point stencil.
for I in E:
    for p in P:
        v=coords([int(i in p) for i in N],I)
        assert quart(*v)==(-3 if p==I else 1 if len(p)==1 and p[0] not in I else 0)
        if quart(*v)==0:
            for j in range(4):
                def f(d):return quart(*(x+d*(i==j) for i,x in enumerate(v)))
                assert f(-2)-8*f(-1)+8*f(1)-f(2)==0
D=[[int(len(set(e)&set(p))!=1) for p in P] for e in E]
B=[0]*5+[1]*10
W=[[int((len(p)==1 and p[0] in e) or (len(p)==2 and p!=e)) for p in P] for e in E]
C=[]
for l in N:
    i,*rest=[k for k in N if k!=l]
    for j in rest:
        u,v=[k for k in rest if k!=j]
        C.append([int(sum((k in (i,j))-(k in (u,v)) for k in p)==0) for p in P])
rows=D+[B]+W+C
rhs=[1]*10+[2]*11+[1]*15
def feasible(w,n):
    return min(w)>=0 and all(sum(a*b for a,b in zip(r,w))<=n*h for r,h in zip(rows,rhs))
for m,I in enumerate(E):
    for j,p in enumerate(P):
        cross=sum(r[j] for e,r in zip(E,D) if len(set(e)&set(I))==1)
        inside=sum(r[j] for e,r in zip(E,W) if set(e).isdisjoint(I))
        assert D[m][j]+cross+2*W[m][j]==5-4*(p==I)
        assert 3*D[m][j]+cross+2*B[j]+2*inside==11-8*(len(p)==1 and p[0] in I)
    w=[0 if i in I else 3 for i in N]+[7 if len(set(e)&set(I))==1 else 6 for e in E]
    assert feasible(w,33) and sum(w)==75
    # Weighted row bounds certify the two upper bounds.
    cross_idx=[k for k,e in enumerate(E) if len(set(e)&set(I))==1]
    internal=[k for k,e in enumerate(E) if set(e).isdisjoint(I)]
    assert rhs[m]+sum(rhs[k] for k in cross_idx)+2*rhs[11+m]==11
    assert 3*rhs[m]+sum(rhs[k] for k in cross_idx)+2*rhs[10]+2*sum(rhs[11+k] for k in internal)==25
    x=[1 if i in I else 2 for i in N]
    y=[8-x[i]-x[j] for i,j in E]
    assert feasible(x+y,24) and sum(x+y)==56 and sorted(x)[1]==1
print('Restricted upper bound: 25/11. Fourth singleton: 1/24 at 7/3 (10 witnesses).')
print('Split evaluations: 150. Vanishing gradients: 110. Product identities: 20. Witnesses: 10.')
counts=[]
for n in range(1,16):
    profiles=[]
    for x in product(range(n//3+1),repeat=5):
        if 3*sum(x)!=n:continue
        y=[n//3-x[i]-x[j] for i,j in E]
        if feasible(list(x)+y,n):
            assert 9*max(x)<=n  # observed through degree 15
            profiles.append((x,y))
    counts.append(len(profiles))
    if n==12:
        assert all(sorted(x)==[0,1,1,1,1] and sorted(y)==[2]*6+[3]*4 for x,y in profiles)
assert counts==[0]*11+[5,0,0,1]
print('Allowed degree profiles, n=1,...,15:',counts)
def powers(n):
    p=2
    while p*p<=n:
        m=1
        while n%p==0:n//=p;m*=p
        if m>1:yield m
        p+=1
    if n>1:yield n
count=zeros=sets=threes=0
for h in range(4,51):
    for a,b,c in choose(range(1,h),3):
        if gcd(a,b,c,h)!=1:continue
        T=(0,a,b,c,h)
        count+=1
        G=gcd(*((v-u)*(w-u)*(w-v) for u,v,w in choose(T,3)))
        F=dict.fromkeys(P,1)
        for m in powers(G):
            classes={t%m for t in T}
            assert len(classes)==2
            p=min((tuple(i for i in N if T[i]%m==r) for r in classes),key=len)
            F[p]*=m
        assert prod(F.values())==G
        big=prod(F[e] for e in E)
        anyzero=False
        for I in E:
            i,j=I
            k=quart(*coords(T,I))
            assert k==quart(*coords(T,I[::-1]))
            w=F[i,]*F[j,]*(big//F[I])
            assert k%(w*w)==0
            if not k:
                assert 3%F[I]==0
                zeros+=1
                threes+=F[I]==3
                anyzero=True
        sets+=anyzero
assert (count,zeros,sets,threes)==(215659,42,42,0)
print("Zero cases by pair factor:", {1:zeros-threes,3:threes})
print('Primitive sets through span 50:',count)
print('Quartic checks:',10*count)
print('Zero quartics:',zeros,'in sets:',sets)
print('All checks passed.')
