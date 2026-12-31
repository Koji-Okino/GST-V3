"""Run from the package root with CPython 3.11+ on Linux or WSL."""
import sys,resource,csv,io
from pathlib import Path
from math import comb,prod,log,log1p,exp,isclose
from fractions import Fraction
from itertools import combinations
soft,hard=resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS,(min(x for x in (soft,hard,27500000000) if x>=0),hard))
if not __debug__ or sys.argv[1:] not in ([],['--write']): raise SystemExit('Enable assertions and check options')
def save(name,rows):
    s=io.StringIO()
    csv.writer(s,lineterminator='\n').writerows(rows)
    f=Path('results')/name
    if sys.argv[1:]: f.write_text(s.getvalue())
    assert f.read_bytes()==s.getvalue().encode()
def A(u,v): return comb(u+v,u)
def weight(n,m,path):
    i=j=u=0
    w=base=1
    ratio=Fraction(1)
    previous='C'
    for step in path:
        if step=='R':
            if previous=='C': start=i
            w*=A(u,m-j)
            base*=comb(m,j)
            u=j
            i+=1
        else:
            if previous=='R':
                f=Fraction(A(j,m-j)*A(i,n-i),A(start,m-j)*A(j,n-i))
                assert f>=1
                ratio*=f
            w*=A(u,n-i)
            base*=comb(n,i)
            u=i
            j+=1
        assert 0<=j-i<=m-n
        previous=step
    assert (i,j)==(n,m) and previous=='C' and w*ratio==base
    return w
def strip(n,m):
    states={(0,0,0):1}
    for _ in range(m+n):
        nxt={}
        for (i,j,u),w in states.items():
            if i<n and j>i:
                key=(i+1,j,j)
                nxt[key]=nxt.get(key,0)+w*A(u,m-j)
            if j<m and j-i<m-n:
                key=(i,j+1,i)
                nxt[key]=nxt.get(key,0)+w*A(u,n-i)
        states=nxt
    return sum(states.values())
def mesh(n,m):
    K=1
    while K**3<n: K+=1
    points={n*r*r//(2*K*K) for r in range(K+1)}
    points=sorted(points|{n-i for i in points})
    j=0
    for s,t in zip(points,points[1:]):
        while s<t:
            e=min(s+m-n,t)
            y=max(e,min(s+m-n,m*s//n))
            assert j<=y and e<=y<=s+m-n
            yield s,e,y
            j=y
            s=e
def path_from_mesh(n,m):
    j=0
    for s,t,y in mesh(n,m):
        yield from 'C'*(y-j)
        yield from 'R'*(t-s)
        j=y
    yield from 'C'*(m-j)
rows=[['n','m','paths','M','max_weight','mesh_weight']]
total=0
for n in range(1,9):
    for m in range(n+1,12):
        weights=[]
        for rr in combinations(range(n+m),n):
            if all(1<=p-2*i<=m-n for i,p in enumerate(rr)):
                weights.append(weight(n,m,('R' if i in rr else 'C' for i in range(n+m))))
        M=strip(n,m)
        assert M==sum(weights)
        w=weight(n,m,path_from_mesh(n,m))
        assert w in weights
        rows.append((n,m,len(weights),M,max(weights),w))
        total+=len(weights)
save('exact.csv',rows)
print('PASS grids, paths',len(rows)-1,total)
def numerical(n,m):
    # log sums over two possible incoming directions, with impossible states at -infinity
    neg=float('-inf')
    def add(a,b):
        if a==neg or b==neg:return max(a,b)
        return max(a,b)+log1p(exp(-abs(a-b)))
    lf=[0.]
    for i in range(1,m+1):lf.append(lf[-1]+log(i))
    def L(u,v):return lf[u+v]-lf[u]-lf[v]
    d=m-n
    prev=[neg]*(d+1)
    for i in range(n+1):
        c=0. if i==0 else neg
        nxt=[neg]*(d+1)
        cc=L(i,n-i)
        for h in range(d+1):
            j=i+h
            r=prev[h]
            if h and i<n:nxt[h-1]=add(c+L(i,m-j),r+L(j,m-j))
            if h<d:c=add(c+cc,r+L(j,n-i))
        prev=nxt
    return c
for n,m,_,M,_,_ in rows[1:]:
    assert isclose(numerical(n,m),log(M),rel_tol=0,abs_tol=1e-10)
print('PASS log recurrence',len(rows)-1)
cases=0
for n in range(1,501):
    for m in sorted({n+1,n+2,n+int(n**.5),n+int(n**(2/3)),2*n,n*n+n,10**100+n}):
        runs=list(mesh(n,m))
        assert runs[0][0]==0 and runs[-1][1]==n
        assert len(runs)<=2*next(k for k in range(1,n+1) if k**3>=n)+1+n//(m-n)
        cases+=1
print('PASS mesh cases',cases)
rows=[['n','m','log_M','log_M_over_nm','deficit_over_m_n_cuberoot']]
for n in [16,32,64,128,256,512,1024]:
    for m in (n+n//2,2*n,4*n):
        v=numerical(n,m)
        rows.append([n,m,*(format(x,'.8f') for x in (v,v/(m*n),(m*n-v)/(m*n**(1/3))))])
save('growth.csv',rows)
print('Illustrative floating-point rows',len(rows)-1)
