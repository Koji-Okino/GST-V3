"""Optional Arb enclosures for GST v3.59, Section 5. No root data as input."""
import resource
import sys
from math import comb, factorial
from fractions import Fraction as Q
soft, hard = resource.getrlimit(resource.RLIMIT_AS)
cap = min(v for v in (soft, hard, 27_500_000_000) if v >= 0)
resource.setrlimit(resource.RLIMIT_AS, (cap, hard))
if not __debug__:
    raise SystemExit("Enable assertions")
from flint import arb, acb, ctx
ctx.prec = int(sys.argv[1]) if len(sys.argv)>1 else 192

def ball(q):
    return arb(q.numerator) / q.denominator

def coefficient(k):
    # The moment formula in GST v3.58, Section 6.
    b = [arb(comb(2*j,j))/4**j for j in range(k)]
    h = [(2*j+1)*b[j] for j in range(k)]
    t = h[k-1]*(1-arb(2)**(-k-1))*arb(k+2).zeta()
    for j in range(1,k):
        t += (-1)**j*b[j]*h[k-1-j]*sum(
            arb(comb(j,i)*2**(j-i))/(j+i)**(k+2) for i in range(j+1))
    return factorial(k-1)*t

def real_F(x):
    # GST v3.58 (6) for real x > 0. The integration variable is complex
    # when acb.integral requests analyticity on a complex neighborhood.
    def integrand(t, analytic):
        u = (1-t)/2
        w = t/(1+(x*(1-t*t)).exp())
        v = 2*u/(1-w+((1-w)**2+4*w*u).sqrt(analytic=analytic))
        return (w*v-u*(1-w*(1-v)).log(analytic=analytic)
                -(1-u)*(1+w*v).log(analytic=analytic))
    val = 8*x*acb.integral(integrand,0,1)+2*(1+(-x).exp()).log()
    assert val.is_finite() and val.imag.contains(0)
    return val.real

c = [0]+[coefficient(k) for k in range(1,13)]
e = Q(1,10**7)
b = [0,24,-50,35,-10]
w = [0]+[1-b[k]*c[5]/c[k]*ball(e**(5-k)) for k in range(1,5)]
assert all(0 < abs(u-1) < arb(5)/10**6 for u in w[1:])
assert w[1]<1<w[2] and w[3]<1<w[4]

def residual(q,far):
    x=ball(q)
    if not far:
        return real_F(x)-sum(w[k]*c[k]/x**k for k in range(1,5))
    # Enclose F-P_12 using |B-Q_12^0| <= 7 y^13 and integrate.
    R = 7*factorial(13)/x**13
    return (sum(b[k]*c[5]*ball(e**(5-k))/x**k for k in range(1,5))
            +sum(c[k]/x**k for k in range(5,13)) + arb(0,R))

def decimal(i,d):
    return f"{i//10**d}.{i%10**d:0{d}d}"

def report(kind,k,i,d):
    print(kind,k,decimal(i,d),decimal(i+1,d),sep=',')

def isolate(j,lo,hi):
    def f(q):
        return (1 if j in (0,1,3) else -1)*residual(q,j!=0)
    assert f(lo)<0 and f(hi)>0
    d=13
    for _ in range(96):
        if lo*10**d//1 == hi*10**d//1:
            break
        mid=(lo+hi)/2
        v=f(mid)
        if v<0: lo=mid
        elif v>0: hi=mid
        else: break
    i=int(lo*10**d//1)
    # Recheck the two exact decimal endpoints, independently of bisection.
    L,H = Q(i,10**d), Q(i+1,10**d)
    assert f(L)<0 and f(H)>0
    if j:
        assert 1/(e*(j+Q(1,1000)))<L<H<1/(e*(j-Q(1,1000)))
    else:
        assert 3<L<H<4
    report("x",j,i,d)

print("quantity,index,lower,upper")
for k in range(1,5):
    d=38
    i=int((w[k]*10**d).floor().unique_fmpz())
    assert arb(i)/10**d < w[k] < arb(i+1)/10**d
    report("w",k,i,d)
isolate(0,Q(3),Q(4))
for j in range(1,5):
    isolate(j,1/(e*(j+Q(1,1000))),1/(e*(j-Q(1,1000))))
