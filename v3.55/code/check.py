"""GST v3.55. Exact algebra and high-precision numerical diagnostics."""
import resource,sys
from pathlib import Path
soft,hard=resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS,(min(v for v in (soft,hard,27500000000) if v>=0),hard))
if not __debug__ or sys.argv[1:] not in ([],['--write']): raise SystemExit('Use assertions and optionally --write')
import sympy as S
from mpmath import mp
from math import comb
a,u,z=S.symbols('a u z')
def E(f):
    return sum(c*S.factorial2(i-1) for (i,),c in S.Poly(f,u).terms() if i%2==0)
p=u**3/3+a*u
q=-u**4/4-a*u**2/2
r=u**5/5+a*u**3/3
C=S.factor(-E(S.cancel((r+p*q+p**3/6)/u))+(a+S.Rational(1,3))*E(q+p*p/2))
assert S.expand(C-a*(a+1)**2/3)==S.Rational(4,135)
assert S.diff(C,a).expand()==S.expand((a+1)*(a+S.Rational(1,3)))
for j,v in [(2,-S.Rational(8,405)),(5,S.Rational(71,3240))]:
    assert C.subs(a,-S.Rational(j,6))==v
print('Gaussian moments, ODE and offsets PASS',C)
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
def values(n,shift,prec):
    with mp.workdps(prec):
        x=n+mp.mpf(shift)/6
        T=[coeff(k)/x**k for k in range(1,n+2)]
        G=(psi(x)-sum(T[:-1]))/T[-1]
        return G,x*(G-(shift+1)/mp.mpf(6))
rows=['N,6_times_x_minus_N,ratio,scaled_correction']
for n in [8,16,32,64]:
    for shift in [-1,0,2]:
        v=values(n,shift,48)
        w=values(n,shift,67)
        assert max(abs(i-j) for i,j in zip(v,w))<1e-13
        row=f'{n},{shift},'+','.join(mp.nstr(i,12) for i in w)
        rows.append(row)
        print(row,flush=True)
save('ratios.csv',rows)
mp.dps=58
for s,expected in [(1,"1.309578939"),(2,"1.100427491"),(3,"0.820331802"),(4,"0.552648555"),(8,"0.121050492")]:
    assert abs(psi(mp.mpf(s*s)/8)-mp.mpf(expected))<mp.mpf("5e-10")
print("Five v3.54 values PASS")
full=["N,target,x_full,N_times_displacement"]
for n in [16,32,64]:
    A=[coeff(k) for k in range(1,n+2)]
    def ratio(x):
        return (psi(x)-mp.polyval(A[-2::-1],1/x)/x)*x**(n+1)/A[-1]
    for target in [0,mp.mpf(".5")]:
        x0=n+target-mp.mpf(1)/6
        root=mp.findroot(lambda x:ratio(x)-target,(x0,x0+mp.mpf(".002")),tol=mp.mpf("1e-19"))
        assert abs(ratio(root)-target)<mp.mpf("1e-20")
        full.append(f"{n},{target},"+mp.nstr(root,19)+","+mp.nstr(n*(root-x0),13))
save("full.csv",full)
mp.dps=100
roots=['N,target,x_first_branch,N_times_displacement']
for n in [16,32,64,128]:
    def g(x):
        F=mp.sqrt(mp.pi/x)*mp.exp(-x)*mp.erfi(mp.sqrt(x))
        return (F-sum(mp.rf(mp.mpf('.5'),j)/x**(j+1) for j in range(n)))*x**(n+1)/mp.rf(mp.mpf('.5'),n)
    for target in [0,mp.mpf('.5')]:
        x0=n+target-mp.mpf(1)/6
        root=mp.findroot(lambda x:g(x)-target,x0,tol=mp.mpf('1e-32'))
        assert abs(g(root)-target)<mp.mpf('1e-30')
        roots.append(f'{n},{target},'+mp.nstr(root,24)+','+mp.nstr(n*(root-x0),15))
save('model.csv',roots)
print('PASS')
