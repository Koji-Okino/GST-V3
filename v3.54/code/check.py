"""Python 3.11+, Linux/WSL. Exact checks first, numerical diagnostics second."""
import resource
soft,hard=resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS,(min(v for v in (soft,hard,27500000000) if v>=0),hard))
from fractions import Fraction as F
from math import comb,exp,sqrt,pi,gamma,log1p,fsum
import sys
from pathlib import Path
assert __debug__
def logbounds(t):
    # -log(1-t) = 2 atanh(t/(2-t))
    z=t/(2-t)
    lo=2*sum(z**(2*j+1)/(2*j+1) for j in range(50))
    return lo,lo+2*z**101/(101*(1-z*z))
a=F('0.70236344501829527353')
b=a+F(1,10**20)
assert 2*a*logbounds(a)[1]<1+a and 2*b*logbounds(b)[0]>1+b
lo=(1-b*b)*logbounds(a)[0]
hi=(1-a*a)*logbounds(b)[1]
assert F('0.6140432240085604')<lo<hi<F('0.6140432240085605')
assert F('2.21638123797')**2<8*lo<8*hi<F('2.21638123798')**2
print('Exact bounds: 0.6140432240085604 < x* < 0.6140432240085605')
print('Exact bounds: 2.21638123797 < s* < 2.21638123798')
def d(m,l):
    # c^l = r^l(2+r)^l
    total=sum(comb(l,j)*2**(l-j)*(-1)**(m-l-j)*comb(m+l-j,2*l)
              for j in range(min(m-l,l)+1))
    return -F(comb(2*l-2,l-1)*total,l*4**l)
M=48
D={m:[d(m,l) for l in range(1,m+1)] for m in range(1,M+1)}
assert D[1]==[-F(1,2)] and D[2]==[F(5,4),-F(1,4)]
rows=['m,l,d,imaginary_multiplier,gamma_over_sqrt_pi']
for m in D:
    assert D[m][0]==F((-1)**m*m*(m+3),8)
    g=F(1)
    for l,c in enumerate(D[m],1):
        g*=F(2*l-1,2)
        rows.append(f'{m},{l},{c},{(-1)**l*c},{g}')
# Independent square-root recurrence in r at integer v > 1.
count=0
for v in range(2,M+2):
    w=[F(1)]
    for m in D:
        w.append(((2*v if m==1 else v if m==2 else 0)-
                  sum(w[j]*w[m-j] for j in range(1,m)))/F(2))
        n=sum((w[j]-int(j==1))*(-1)**(m-j)*(m-j+1) for j in range(1,m+1))
        val=sum((-1)**l*c*(v-1)**l for l,c in enumerate(D[m],1))
        assert n==2*val and (-1)**(m-1)*val>0
        count+=1
print('Exact polynomial comparisons:', count)
import numpy as np
from scipy.special import roots_legendre
from scipy.integrate import quad
def evaluate(s,N):
    x=s*s/8
    a,w=roots_legendre(N)
    a=(1+a)/2
    w=w/2
    B=a*(1-a)
    p=0.5
    for _ in range(140):
        u=(a-p*B)/(1-2*p*B)
        p=1/(1+np.exp(4*x*u*(1-u)))
    original=w@(2*np.log1p(np.exp(-4*x*u*(1-u)))-4*x*(u-a)**2/B)
    v=1-a[:,None]**2
    z=np.exp(-x*v)
    r=z*a[None,:]
    h=(1-(2+r)*a[:,None]/(np.sqrt(1+r*(2+r)*v)+1+r))/(2*(1+r)**2)
    above=2*log1p(exp(-x))
    real=4*x*(w@(2*a*z[:,0]*(h@w)))+above
    return original,real,above
table=['s,x,maximum,real_integral,above_cut']
for s in (1,2,3,4,8):
    u,v,c=evaluate(s,160)
    u0,v0,_=evaluate(s,96)
    assert max(abs(u-v),abs(u-u0),abs(v-v0))<2e-12
    table.append(f'{s},{s*s/8:g},{u:.9f},{v:.9f},{c:.9f}')
    print(table[-1])
def jump(x):
    # v=1+t^2/x, r=exp(-x-t^2)*a. Divide jump by 2i sqrt(pi/x) exp(-x).
    def func(t):
        z=exp(-x-t*t)
        def inner(a):
            r=z*a
            return (2+r)/((1+r)**2*(sqrt(1+r*(2+r)*(1+t*t/x))+1+r))
        return 4/sqrt(pi)*t*t*exp(-t*t)*quad(inner,0,1,epsabs=1e-14)[0]
    return quad(func,0,12,epsabs=1e-13,epsrel=1e-13)[0]
for x in (1.125,2.,8.):
    modes=[4*exp(-(m-1)*x)/m*fsum((-1)**l*float(c)*gamma(l+.5)/
            (sqrt(pi)*m**(l+.5)*x**(l-1)) for l,c in enumerate(D[m],1)) for m in D]
    assert abs(modes[0]-1)<1e-14
    assert abs(modes[1]+exp(-x)*(5/4+3/(16*x))/2**1.5)<1e-14
    direct=jump(x)
    assert abs(fsum(modes)-direct)<2e-11
    print(f'Normalized jump x={x:g}: direct {direct:.9f}, 48 modes {fsum(modes):.9f}')
for name,lines in [('jump.csv',rows),('values.csv',table)]:
    p=Path(__file__).resolve().parents[1]/'results'/name
    data=('\n'.join(lines)+'\n').encode()
    if '--write' in sys.argv:
        p.write_bytes(data)
    assert p.read_bytes()==data
print('PASS')

