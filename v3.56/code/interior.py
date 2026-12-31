"""Check the interior crossing by evaluating the original level equation on the chord."""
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
mp.dps=70
rows=['N,t_interior,N_times_t,N_times_midpoint_gap']
for n in [16,32,64]:
    a=[coeff(k) for k in range(1,n+2)]
    def G(x):
        return (psi(x)-mp.polyval(a[-2::-1],1/x)/x)*x**(n+1)/a[-1]
    def root(t):
        p=n-mp.mpf(1)/6+t
        return mp.findroot(lambda x:G(x)-t,(p,p+mp.mpf('0.002')),tol=mp.mpf('1e-32'))
    l,w,r=[root(t) for t in (0,mp.mpf('.5'),1)]
    def residual(t):return (G(l+(r-l)*t)-t)/t
    y=mp.mpf(8)/(135*n)
    t=mp.findroot(residual,(y/2,2*y),tol=mp.mpf('1e-28'))
    assert 0<t<1 and abs(residual(t))<mp.mpf('1e-27')
    row=str(n)+','+','.join(mp.nstr(i,14) for i in [t,n*t,n*((l+r)/2-w)])
    rows.append(row)
    print(row,flush=True)
save('interior.csv',rows)
