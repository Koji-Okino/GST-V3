"""Check the derivative and the coefficient extraction in (3)."""
import resource
soft,hard=resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS,(min(v for v in (soft,hard,27500000000) if v>=0),hard))
if not __debug__: raise SystemExit('Enable assertions')
import sympy as s
from math import comb
v,r,q=s.symbols('v r q')
R=1+r*(2+r)*v
H=(r+(s.sqrt(R)-1-r)/s.sqrt(1-v))/(2*(1+r)**2)
assert s.simplify(4*(1-v)**s.Rational(3,2)*H.diff(v)-(1/s.sqrt(R)-1/(1+r)))==0
print('derivative PASS')
p=[s.Integer(1),v]
for m in range(1,33):
    # Coefficients by the differential equation for (1-2vq+vq^2)^(-1/2)
    if m>1:
        p.append(s.expand(((2*m-1)*v*p[-1]-(m-1)*v*p[-2])/m))
    # Direct binomial expansion in r
    a=sum(s.binomial(-s.Rational(1,2),j)*comb(j,m-j)*2**(2*j-m)*v**j for j in range((m+1)//2,m+1))
    assert s.expand(a-(-1)**m-(-1)**(m-1)*(1-p[m]))==0
    assert sum(comb(2*j,j)*comb(2*(m-j),m-j) for j in range(m+1))==4**m
print('coefficient sign identity and convolution PASS (m=1..32)')
