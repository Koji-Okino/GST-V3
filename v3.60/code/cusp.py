"""Arb certificate for the first two weights. Run at 192 or 224 bits."""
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
def H(x):return (x*x*real_F(x)-c1*x)/c2
assert ctx.prec>=192 and c2>arb(38)/100
h=arb(1)/10**12
def jet(x):
    f=H(x)
    l,r=H(x-h),H(x+h)
    err=arb(0,10000*h*h)
    return f,(r-l)/(2*h)+err,(r+l-2*f)/h**2+err
L=5578415219810
def curvature(i):
    return jet(arb(i)/10**15)[2]
lo,hi=L*1000,(L+1)*1000
assert curvature(lo)<0<curvature(hi)
while hi-lo>1:
    m=(lo+hi)//2
    if curvature(m)<0:lo=m
    else:
        assert curvature(m)>0
        hi=m
x=arb(lo)/10**15
f,g,k=jet(x)
assert k<0<curvature(hi) and abs(k)<arb(1)/10**10
z=x+arb(0,arb(2)/10**15)
assert 5<z<6 and arb(-13)/100<g<arb(-12)/100 and f>arb(16)/10
t=-g+arb(0,arb(1)/10**23)
assert 0<t<c1/c2
# The tangent intercept has derivative -x H''.
b=f-x*g+arb(0,arb(1)/10**23)
def emit(name,y,d):
    n=int((y*10**d).floor().unique_fmpz())
    assert arb(n)/10**d<y<arb(n+1)/10**d
    print(name,n,n+1,d,sep=',')
print('quantity,lower_integer,upper_integer,decimal_places')
print('x',lo,hi,15,sep=',')
emit('t',t,16)
emit('a',1-t*c2/c1,16)
emit('b',b,16)
for i in (2,4,8,15):
    y=H(arb(i))+c1*i/(25*c2)-arb(53)/25
    assert (1 if i in (4,15) else -1)*y>0
    emit('example_'+str(i),y,6)

# Smaller enclosures for the same three matches. The integers are
# candidates only. Certify both signs directly, without plot samples.
def residual(n):
    x = arb(n) / 10**12
    return H(x) + c1*x/(25*c2) - arb(53)/25

for j, (n, left, right, direction) in enumerate((
    (3769582563338, 2, 4, 1),
    (6334356371227, 4, 8, -1),
    (8242329541538, 8, 15, 1),
), start=1):
    assert left*10**12 < n < n+1 < right*10**12
    assert direction*residual(n) < 0 < direction*residual(n+1)
    print('x'+str(j), n, n+1, 12, sep=',')
