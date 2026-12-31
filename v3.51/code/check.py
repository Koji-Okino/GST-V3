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
total=grids=0
for n in range(1,7):
 for d in range(1,6):
    values=[weight(n,n+d,p) for p in paths(0,0,n,n+d)]
    assert sum(values)==strip(n,n+d)
    total+=len(values)
    grids+=1
print(f'Paths on {grids} grids',total)
def square(n):
    return prod(comb(k,i) for k in (n,n-1) for i in range(k+1))
from collections import defaultdict
from itertools import product
from math import factorial
c0=mp.log(2*mp.pi)-1
balanced=spectra=0
for q in range(1,9):
 for r in (Fraction(1),Fraction(2,3),Fraction(1,5)):
    parts=defaultdict(Fraction)
    for word in product('RC',repeat=q):
        parts[word.count('R')]+=r**sum(x!=y for x,y in zip(word,word[1:]))
    assert sum(parts.values())==2*(1+r)**(q-1)
    assert (q+1)*sum(x*x for x in parts.values())>=sum(parts.values())**2
    balanced+=1
print('Balanced-block checks',balanced)
for n in range(1,31):
 for d in range(1,11):
    v=[1]+[0]*d
    for _ in range(2*n+d):
        v=[a+b for a,b in zip([0]+v,v[1:]+[0])]
    theta=mp.pi/(d+2)
    z=2*mp.fsum(mp.sin(k*theta)*mp.sin((d+1)*k*theta)*(2*mp.cos(k*theta))**(2*n+d) for k in range(1,d+2))/(d+2)
    assert abs(z-v[d])<mp.mpf('1e-22')
    spectra+=1
print('Strip spectra',spectra)
rows=[['n','d','M_digits','normalized_linear_term','d_over_sqrt_n','d_over_n_3_4']]
for n in (8,16,32,64,128,256):
 h=n*mp.log(n)
 for d in sorted({0,1,2,3,int(mp.nint(mp.sqrt(n))),int(mp.nint(n**.75))}):
    M=strip(n,n+d) if d else square(n)
    if d==1: assert M*factorial(n)==square(n)*n**n
    rows.append([n,d,int(mp.floor(mp.log10(M)))+1]+[mp.nstr(x,15) for x in ((n*(n+d)-mp.log(M)-h)/n,d/mp.sqrt(n),d/n**.75)])
save('grids.csv',rows)
print('Grid values',len(rows)-1)
save('profile.csv',[['d','limit']]+[[d,mp.nstr(c0-(2*mp.log(2*mp.cos(mp.pi/(d+2))) if d else 0),18)] for d in range(9)]+[['growing_below_sqrt',mp.nstr(c0-mp.log(4),18)],['above_sqrt_below_3_4',mp.nstr(c0,18)],['t=1',mp.nstr(c0+C,18)]])
def psi(s,N):
    total=0.
    for i in range(N):
        x=(i+.5)/(2*N)
        best=0.
        for k in range(N+1):
            u=x*k/N
            best=max(best,2*log1p(exp(-s*s*u*(1-u)/2))-s*s*(u-x)**2/(2*x*(1-x)))
        total+=best
    return total/N
for N in (256,1024,2048):
    val=psi(1,N)
    print('Psi(1)',N,format(val,'.8f'),'residual',format(float(c0)-val,'.8f'))
