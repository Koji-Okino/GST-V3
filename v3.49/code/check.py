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
import mpmath as p
from math import lgamma,ceil,sqrt,floor
def f(x,ln):
    return x*ln(x) if x else 0
def B(r,x,ln=log):
    return f(r,ln)-f(1-x+r*x,ln)-f(x+r*(1-x),ln)
def phi(r,x):
    if x==0 or x==1 or r==1:return 0
    return 3*p.root(B(r,x,p.log)**2/(96*x*(1-x)),3)
rows=[['lambda','H','C']]
for num,den in [(1,1),(11,10),(3,2),(2,1),(3,1),(4,1),(10,1),(100,1),(1,0)]:
    p.mp.dps=38
    r=p.mpf(den)/num
    a=2*p.quad(lambda x:phi(r,x),[0,p.mpf('.5')])
    b=p.quad(lambda t:3*t*t*phi(r,t**3/2),[0,1])
    assert abs(a-b)<p.mpf('1e-25')
    rows.append([str(num/den) if den else 'infinity',p.nstr(a,17),p.nstr(a/r,17) if r else ''])
save('coefficients.csv',rows)
print('PASS quadrature pairs',len(rows)-1)
def F(a,b):
    return f(a+b,log)-f(a,log)-f(b,log)
def q(n,m,s,t,j,binom):
    return binom(j,m-j)+binom(t,n-t)-binom(s,m-j)-binom(j,n-t)
def exact(a,b):return log(comb(a+b,a))
def approx(a,b):return lgamma(a+b+1)-lgamma(a+1)-lgamma(b+1)
count=0
for n in range(1,16):
 for m in range(n+1,26):
    for s in range(n):
     for j in range(s+1,s+m-n+1):
      for t in range(s+1,min(n,j)+1):
        a=q(n,m,s,t,j,exact)
        assert -1e-12<=a<=log(comb(m,j-s))+1e-12
        assert abs(a-q(n,m,s,t,j,F))<=4*log(m+1)
        assert abs(a-q(n,m,s,t,j,approx))<1e-11
        count+=1
print('PASS local quotients',count)
# Equal mass on the interior using a piecewise constant density.
def path(n,m,K):
    r=n/m
    delta=.001
    L=ceil(K*sqrt(delta))
    edges={floor(n*delta*(i/L)**2) for i in range(L+1)}
    pts=edges|{n-i for i in edges}
    N=4096
    dx=(1-2*delta)/N
    sums=[0.]
    for i in range(N):
        x=delta+(i+.5)*dx
        sums.append(sums[-1]+dx/(12*x*(1-x)*B(r,x))**(1/3))
    g=ceil(K*sums[-1])
    i=0
    for k in range(1,g):
        v=k*sums[-1]/g
        while sums[i+1]<v:i+=1
        pts.add(round(n*(delta+dx*(i+(v-sums[i])/(sums[i+1]-sums[i])))))
    pts=sorted(pts)
    prev=0
    for s,t in zip(pts,pts[1:]):
        j=max(t,min(s+m-n,m*(s+t)//(2*n)))
        assert prev<j and t<=j<=s+m-n
        prev=j
        yield s,t,j
def primitive(x,y):
    return x*(1+f(y,p.log)+f(1-y,p.log))-y*f(x,p.log)+(1-y)*f(1-x,p.log)
def high(a,b):
    return p.loggamma(a+b+1)-p.loggamma(a+1)-p.loggamma(b+1)
def costs(runs,n,m,K,digits):
    with p.workdps(digits):
        J=p.fsum(primitive(p.mpf(t)/n,p.mpf(j)/m)-primitive(p.mpf(s)/n,p.mpf(j)/m) for s,t,j in runs)
        T=p.fsum(q(n,m,s,t,j,high) for s,t,j in runs)/(m*K)
        return ['0.%08d'%int(p.nint(v*10**8)) for v in (K*K*J,T,K*K*J+T,2*p.log(n+1)/K)]
rows=[['n','m','runs','K2_J','turn_over_mK','sum_without_E','E_upper_over_mK']]
for K in (32,64,128,256,512,1024):
    n=K**3
    m=2*n
    runs=list(path(n,m,K))
    values=costs(runs,n,m,K,50)
    assert values==costs(runs,n,m,K,40)
    rows.append([n,m,len(runs),*values])
save('paths.csv',rows)
print('PASS constructed paths',len(rows)-1)
