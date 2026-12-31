"""Check the record point by variation of constants and log gamma."""
import resource
import sys

soft, hard = resource.getrlimit(resource.RLIMIT_AS)
cap = min(v for v in (soft, hard, 27_500_000_000) if v >= 0)
resource.setrlimit(resource.RLIMIT_AS, (cap, hard))
if not __debug__:
    raise SystemExit("Enable assertions")
from flint import arb, acb, ctx

ctx.prec = int(sys.argv[1]) if len(sys.argv) > 1 else 192
assert ctx.prec >= 160
j, d = 1286216154, 95352
k = 255022234291547326947035021538111
p = arb(2*j-1)/2
c = p - arb(2)/3 + 8/(405*p) + 1/(80*p**2)
x = p + p.sqrt()*(1 + arb(3*k)/2**110)
z = x-p

def kernel(t, analytic):
    # Integrate exp(t-x) (x/t)^p. Use the principal branch.
    return (t-x+p*(x/t).log(analytic=analytic)).exp()

val = acb.integral(kernel, c, x, rel_tol=1e-32, abs_tol=1e-32)
assert val.is_finite() and val.imag.contains(0)
g = val.real + arb(0,1/(100*p**2)) * (c-x+p*(x/c).log()).exp()
B = d*x**(d-1) * ((p-d).lgamma()-p.lgamma()).exp()
D = z*(z+d-1)-p
assert j-d >= 51 and z > 2 and D > 0 and B >= d/p
V = (z*g/x-1)/B
U = p/(D*B)
L = V-1/(10000*p**2)
R = (U+1/(10000*p**2))/(1-1/(10000*(p-d)**3))
assert L > 0 and V < U
assert 316005462 < (1-R)*10**22
assert (1-L)*10**22 < 316005464
print("Direct integration at j = 1286216154 and gap 95352 passed")
print("316005462 < 10^22 * a_95352 < 316005464")
