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
import mpmath as mp
mp.mp.dps=50
a=mp.mpf(1)/3
C=3*mp.beta(1+a,1+a)/mp.root(96,3)
assert abs(C-3*mp.quad(lambda x:mp.root(x*(1-x)/96,3),[0,1]))<mp.mpf('1e-45')
print("C =",mp.nstr(C,34))
save('profile.csv',[['tau','limit']]+[[str(x),mp.nstr(1+C*mp.mpf(x)**(1+a),18)] for x in (0,.25,.5,1,2,4,8)])
count=0
for n in range(1,26):
 for d in range(1,n+1):
    m=n+d
    for s in range(n):
     for j in range(s+1,s+d+1):
      for t in range(s+1,min(n,j)+1):
        v,w=m-j,n-t
        q=Fraction(A(j,v)*A(t,w),A(s,v)*A(j,w))
        first=prod(Fraction(k+v,k) for k in range(s+1,t+1))
        last=prod(Fraction(k+v,k+w) for k in range(t+1,j+1))
        assert q==first*last and first<=Fraction(m**(t-s),prod(range(s+1,t+1)))
        assert 1<=last<=Fraction(n+d,n)**(j-t)
        count+=1
print('Local products',count)
def paths(i,j,n,m,p=''):
    if i==n and j==m:yield p
    if i<n and i<j:yield from paths(i+1,j,n,m,p+'R')
    if j<m and j-i<m-n:yield from paths(i,j+1,n,m,p+'C')
total=0
for n in range(1,7):
 for d in range(1,6):
    values=[weight(n,n+d,p) for p in paths(0,0,n,n+d)]
    assert sum(values)==strip(n,n+d)
    total+=len(values)
print('Paths on 30 grids',total)
def square(n):
    return prod(comb(k,i) for k in (n,n-1) for i in range(k+1))
rows=[['n','d','M_digits','deficit_over_nlogn','profile_at_finite_tau']]
for n in (8,16,32,64,128):
    h=n*mp.log(n)
    for fac in (0,.5,1):
        d=int(mp.nint(fac*h**mp.mpf('.75')))
        M=strip(n,n+d) if d else square(n)
        rows.append([n,d,int(mp.floor(mp.log10(M)))+1,mp.nstr((n*(n+d)-mp.log(M))/h,13),mp.nstr(1+C*d**(1+a)/h,13)])
    assert strip(n,n+1)*prod(range(1,n+1))==square(n)*n**n
save('grids.csv',rows)
print('Grid values',len(rows))
