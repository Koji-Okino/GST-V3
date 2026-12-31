"""Plot samples for the two-term example."""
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

c1,c2=coefficient(1),coefficient(2)
for k in range(25,151):
    x=arb(k)/10
    y=(x*x*real_F(x)-24*c1*x/25)/c2
    assert y.rad()<arb(1)/10**12
    print(f"{k/10:.1f} {float(y):.8f}")
