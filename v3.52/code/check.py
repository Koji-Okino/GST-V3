"""Run from the extracted root with CPython 3.11+ on Linux or WSL."""
import resource, sys, io, csv
from fractions import Fraction as F
from math import exp, log1p
from pathlib import Path
soft,hard=resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS,(min(x for x in (soft,hard,27500000000) if x>=0),hard))
if not __debug__ or sys.argv[1:] not in ([],['--write']): raise SystemExit('Enable assertions and check options')
def save(name,rows):
    buf=io.StringIO()
    csv.writer(buf,lineterminator='\n').writerows(rows)
    f=Path('results')/name
    if sys.argv[1:]: f.write_bytes(buf.getvalue().encode())
    if name != 'profile.csv' or sys.argv[1:]:
        assert f.read_bytes()==buf.getvalue().encode()
        return
    data=list(csv.reader(io.StringIO(f.read_text(encoding='ascii'))))
    assert len(data)==len(rows) and data[0]==rows[0]
    for actual,expected in zip(data[1:],rows[1:]):
        assert len(actual)==len(expected) and actual[0]==str(expected[0])
        for x,y in zip(actual[1:],expected[1:]):
            assert mp.almosteq(mp.mpf(x),mp.mpf(y),rel_eps=mp.mpf('2e-12'),abs_eps=0)
def b(x): return x*(1-x)
def V(B,p): return B*(1-p+B*p*p)/(1-2*B*p)**2
def g(B,p): return B*p*(2-p)/(1-2*B*p)
def atanh_sum(y,m): return sum(y**(2*i+1)/(2*i+1) for i in range(m))
def tail(y,k): return y**k/(k*(1-y*y))
def certify(N):
    scale=10**14
    base=4*atanh_sum(F(1,3),18)
    acc=count=0
    for i in range(N//2):
        B=b(F(2*i+1,2*N))
        p=0.5
        for _ in range(9): p=1/(1+exp(float(V(float(B),p))/2))
        p=F(round(p*10**9),10**9)
        y=1-2*p
        assert 0<=y<=F(1,15)
        assert abs(4*atanh_sum(y,6)-V(B,p))+4*tail(y,13)<F(1,10**6)
        h=base-sum(2*y**(2*k)/(2*k*(2*k-1)) for k in range(1,7))-g(B,p)/2
        assert 4*tail(F(1,3),37)+2*tail(y,14)<F(1,10**15)
        acc+=int(h*scale//1)
        count+=1
    v=F(acc,count*scale)
    eps=F(1,4*N*N)+F(1,10**12)
    assert F('1.30957892')<v-eps and v+eps<F('1.30957896')
    print('Rational midpoint pairs',count,'floor sum',acc)
    print('Certified: 1.30957892 < Psi(1) < 1.30957896')
certify(4096)
import mpmath as mp
mp.mp.dps=40
a=mp.pi/(4*mp.sqrt(3))-mp.mpf(3)/8
c=mp.mpf(11)/768-mp.sqrt(3)*mp.pi/432
A=6*mp.zeta(3)
D=84*mp.zeta(4)-66
for val,ref in [(a,mp.quad(lambda x:g(b(x),mp.mpf('.5'))/2,[0,1])),
                (c,mp.quad(lambda x:V(b(x),mp.mpf('.5'))**2/16,[0,1])),
                (A,4*mp.quad(lambda w:w*w/(1+mp.exp(w)),[0,mp.inf])),
                (D,mp.mpf(16)/3*mp.quad(lambda w:w**3*(3/(1+mp.exp(w))-2*mp.exp(-w)-mp.exp(-2*w)),[0,mp.inf]))]:
    assert abs(val-ref)<mp.mpf('1e-32')
    print('Coefficient',mp.nstr(val,20))
def direct(x,T):
    B=b(x)
    lo,hi=x/2,x
    for _ in range(56):
        u=(lo+hi)/2
        if u-x+B*(1-2*u)*exp(-T*b(u))/(1+exp(-T*b(u)))<0: lo=u
        else: hi=u
    return 2*log1p(exp(-T*b(u)))-T*(u-x)**2/B
def dual(x,T):
    B=b(x)
    p=.5
    for _ in range(64):
        r=exp(-T*V(B,p))
        p=r/(1+r)
    return 2*log1p(r)+T*(2*p*V(B,p)-g(B,p))
def precise(x,T):
    B=b(x)
    p=mp.mpf(0)
    for _ in range(20):
        r=mp.exp(-T*V(B,p))
        K=r/(1+r)
        if abs(K-p)<mp.mpf('1e-34'):
            return 2*mp.log1p(r)+T*(2*p*V(B,p)-g(B,p))
        slope=T*K*(1-K)*B*(1-4*B)/(1-2*B*p)**3
        p+=(K-p)/(1-slope)
        assert 0<=p<=mp.mpf('0.5')
    raise ArithmeticError('fixed point residual')
def nodes(n):
    roots,weights=mp.gauss_quadrature(n,'legendre')
    edges=[mp.mpf(i)/16 for i in (0,1,2,4,8,16)]
    for lo,hi in zip(edges,edges[1:]):
        for root,w in zip(roots,weights):
            z=lo+(hi-lo)*(1+root)/2
            yield z*z/2,z*(hi-lo)*w
rules={n:list(nodes(n)) for n in (32,48)}
def rule(f,T,n):
    return mp.fsum(w*(f(x,T) if f is precise else f(float(x),float(T))) for x,w in rules[n])
rows=[['s','psi','scaled_remainder']]
for s in (.125,.25,.5,1,2,4,8,16,32,64):
    T=mp.mpf(s)**2/2
    v=rule(precise,T,48)
    h=rule(precise,T,32)
    assert abs(v-h)<mp.mpf('1e-18'), (s,v-h)
    for method in (direct,dual):
        assert abs(v-rule(method,T,48))<mp.mpf('1e-14')
    def scaled(value):
        return (value-mp.log(4)+a*s*s)/s**4 if s<=1 else (value-A/s**2)*s**4
    fields=lambda value:[mp.nstr(i,12) for i in (value,scaled(value))]
    assert fields(v)==fields(h)
    rows.append([s]+fields(v))
save('profile.csv',rows)
print('Quadrature comparisons',len(rows)-1)
# Coefficients of X as polynomials in r, in increasing degree order.
from math import factorial,comb
def mul(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): c[i+j]+=x*y
    return c
def add(a,b,t=1):
    a=a+[0]*max(0,len(b)-len(a))
    for i,v in enumerate(b): a[i]+=t*v
    return a
def divide(a):
    q=[]
    for v in a[:-1]: q.append(v-(q[-1] if q else 0))
    assert a[-1]==q[-1]
    return q
X=[[]]
Y=[[]]
U=[0]
out=[['k','zeta_argument','multiplier','rational_offset']]
for k in range(1,13):
    u=comb(2*k-2,k-1)//k
    U.append(u)
    y=[0]
    for i in range(1,k): y=add(y,mul(X[i],X[k-i]))
    Y.append(y)
    a=add([u,u],[0]+y,-1)
    for i in range(1,k):
        a=add(a,[0]+X[k-i],-2*U[i])
        a=add(a,[0]+Y[k-i],2*U[i])
    X.append(a)
    q=divide(a)
    h=sum(v*(-1)**j for j,v in enumerate(q))
    assert 2*h==comb(2*k,k)
    q[0]-=h
    poly=divide(q) if len(q)>1 else []
    factor=4*2**k*factorial(k)
    main=factor*h*(1-F(1,2**(k+1)))
    offset=factor*sum(F(v,j**(k+2)) for j,v in enumerate(poly,1))
    out.append([k,k+2,main,offset])
assert out[1][2:]==[6,0] and out[2][2:]==[84,-66]
save('coefficients.csv',out)
print('Inverse coefficients',len(out)-1)
