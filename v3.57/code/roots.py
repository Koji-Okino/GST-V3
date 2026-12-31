"""Compute exact-match and optimal-switch locations by numerical quadrature."""
from pathlib import Path
import sys
import resource
soft,hard=resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS,(min(v for v in (soft,hard,27500000000) if v>=0),hard))
from mpmath import mp
from math import comb
if not __debug__ or sys.argv[1:] not in ([],['--write']): raise SystemExit('Use assertions and optionally --write')
def save(name,rows):
    f=Path('results')/name
    data=('\n'.join(rows)+'\n').encode()
    if sys.argv[1:]: f.write_bytes(data)
    assert f.read_bytes()==data
def coeff(k):
    b=lambda j:mp.mpf(comb(2*j,j))/4**j
    h=lambda j:(2*j+1)*b(j)
    t=mp.altzeta(k+2)*h(k-1)
    for j in range(1,k):
        t+=(-1)**j*b(j)*h(k-1-j)*sum(mp.mpf(comb(j,l)*2**(j-l))/(j+l)**(k+2) for l in range(j+1))
    return mp.factorial(k-1)*t
def psi(x):
    def integrand(t):
        p=1/(1+mp.exp(x*(1-t*t)))
        U=(1-t)/2
        X=2*U/(1-p*t+mp.sqrt((1-p*t)**2+4*p*t*U))
        w=p*t
        return 2*(t*p*X-U*mp.log1p(-w*(1-X))-(1-U)*mp.log1p(w*X))
    return 4*x*mp.quad(integrand,[0,mp.mpf('.8'),1])+2*mp.log1p(mp.exp(-x))
# The integral follows by integrating X in p in [2], equation (1).
def run(dps):
    mp.dps=dps
    c=[0]+[coeff(k) for k in range(1,11)]
    def P(n,x):
        return mp.polyval(c[n::-1],1/x)
    def solve(n,t,start):
        f=lambda x:psi(x)-P(n,x)-t*c[n+1]/x**(n+1)
        x=mp.findroot(f,(start,start+mp.mpf('0.02')),tol=mp.mpf('1e-28'))
        assert x>0 and abs(f(x))<mp.mpf('1e-27')
        return x
    z=[mp.mpf(0)]+[solve(n,0,mp.mpf(n)-mp.mpf('.12')) for n in range(1,10)]
    for n in range(9):
        w=solve(n,mp.mpf('.5'),n+mp.mpf('.35'))
        assert z[n]<w<z[n+1]
        yield z[n],w,z[n+1]
rows=['N,z_N,w_N,z_next']
low=list(run(40))
high=list(run(58))
for n,(a,b) in enumerate(zip(low,high)):
    assert max(abs(i-j) for i,j in zip(a,b))<mp.mpf('1e-25')
    row=str(n)+','+','.join(mp.nstr(x,16) if x else 'NA' for x in b)
    print(row,flush=True)
    rows.append(row)
save('roots.csv',rows)
print('PASS')
