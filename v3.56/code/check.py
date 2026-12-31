import resource,sys
from pathlib import Path
soft,hard=resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS,(min(v for v in (soft,hard,27500000000) if v>=0),hard))
if not __debug__ or sys.argv[1:] not in ([],['--write']): raise SystemExit('Use assertions and optionally --write')
import sympy as S
from mpmath import mp
from math import comb
def save(name,rows):
    f=Path('results')/name
    data=('\n'.join(rows)+'\n').encode()
    if sys.argv[1:]: f.write_bytes(data)
    assert f.read_bytes()==data
z,d,t,h=S.symbols('z d t h')
Q=S.Rational
M=4
def E(f):
    return sum(c*S.factorial2(i-1) for (i,),c in S.Poly(f,z).terms() if i%2==0)
B=[1]; A=[]; D=[]; V=[t-Q(1,6)]
for j in range(1,2*M+2):
    L=lambda i:(-1)**(i+1)*(z**(i+2)/S.Integer(i+2)-z**i/(2*i))-(d*z if i==1 else 0)
    B.append(S.expand(sum(i*L(i)*B[j-i] for i in range(1,j+1))/j))
    assert B[j].subs(z,-z)==(-1)**j*B[j]
for m in range(M+1):
    D.append(E(B[2*m]))
    A.append(S.expand(-E(S.cancel(B[2*m+1]/z))-sum(D[i]*A[m-i] for i in range(1,m+1))))
    if not m:
        assert A[0]==d+Q(1,6)
        continue
    assert S.expand(A[m].diff(d)+d*A[m-1].diff(d)-(Q(1,2)-d)*A[m-1]-(d if m==1 else 0))==0
    delta=sum(V[i]*h**i for i in range(1,m))
    val=0
    for i in range(1,m+1):
        for j in range(m-i+1):
            val+=S.diff(A[i],d,j).subs(d,V[0])*S.expand(delta**j).coeff(h,m-i)/S.factorial(j)
    V.append(-S.expand(val))
    assert S.expand(V[m].subs(t,1)-V[m].subs(t,0)-sum((-1)**(m-i)*comb(m-1,i-1)*V[i].subs(t,0) for i in range(1,m+1))+V[m].subs(t,0))==0
assert V[1].subs(t,0)==Q(8,405) and V[1].subs(t,Q(1,2))==-Q(71,3240)
save('polynomials.csv',['m,A_m(d),V_m(t)']+[f'{i},{A[i]},{V[i]}' for i in range(M+1)])
for i in range(M+1): print(i,V[i].subs(t,0),V[i].subs(t,Q(1,2)),V[i])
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
for m in range(1,M+1):
    assert V[m].diff(t).subs(t,0)==0
    e=sum(V[i]*h**i for i in range(m))
    assert S.expand((1+h*(e+t*(Q(1,2)-e)))*(e.diff(t)+h**m*V[m].diff(t))-(1+h*e)).coeff(h,m)==0
print('Gaussian moments, ODE, inverse ODE and endpoint identities PASS')
def calculate(n,prec):
    mp.dps=prec
    a=[coeff(k) for k in range(1,n+2)]
    def G(x):
        return (psi(x)-mp.polyval(a[-2::-1],1/x)/x)*x**(n+1)/a[-1]
    for target in [0,Q(1,2),Q(2,3),S.Integer(1)]:
        y=mp.mpf(int(S.numer(target)))/int(S.denom(target))
        pred=[mp.mpf(n)]
        for v in V:
            c=S.sympify(v).subs(t,target)
            pred.append(pred[-1]+mp.mpf(int(S.numer(c)))/int(S.denom(c))/n**(len(pred)-1))
        x=mp.findroot(lambda x:G(x)-y,(pred[-1],pred[-1]+mp.mpf('.0001')),tol=mp.mpf('1e-22'))
        assert abs(G(x)-y)<mp.mpf('1e-21')
        yield [x]+[x-p for p in pred[1:]]
# PV at N=0 from the real erfi representation. Use u/(1-u)=1/(1-u)-1.
def model(n,x):
    g=mp.sqrt(mp.pi*x)*mp.exp(-x)*mp.erfi(mp.sqrt(x))
    for k in range(1,n+1):
        g=x*(g-1)/(k-mp.mpf('0.5'))
    return g
split=['N,t,full_minus_model,model_minus_order4,order4_minus_order2,model_minus_order2']
rows=['N,t,x,error0,error1,error2,error3,error4']
for n in [16,32,64]:
    low=list(calculate(n,56))
    for y,l,r in zip(['0','1/2','2/3','1'],low,calculate(n,71)):
        assert max(abs(i-j) for i,j in zip(l,r))<mp.mpf('1e-23')
        row=f'{n},{y},'+','.join(mp.nstr(i,20 if j==0 else 10) for j,i in enumerate(r))
        with mp.workdps(95):
            target=mp.mpf(y)
            root=mp.findroot(lambda x:model(n,x)-target,r[0])
            assert abs(model(n,root)-target)<mp.mpf('1e-50')
            gap=r[0]-root
            e4=r[-1]-gap
            e2=r[3]-gap
            assert abs(e4)<abs(e2)
            split.append(f'{n},{y},'+','.join(mp.nstr(v,8) for v in (gap,e4,e2-e4,e2)))
        print(row,flush=True)
        rows.append(row)
save('levels.csv',rows)
save('decomposition.csv',split)
print('PASS')
