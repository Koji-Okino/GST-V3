"""Exact polynomial identities by interpolation over the integers."""
import resource
soft,hard=resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS,(min(v for v in (soft,hard,27500000000) if v>=0),hard))
if not __debug__: raise SystemExit("Enable assertions")
# Each difference below is a polynomial of degree at most 12.
# Thirteen distinct roots force it to vanish identically.
for t in range(11,24):
    A,B,C,D=7*t+5,8*t+4,4*t,t+3
    x=t*(t-1)*(t+3)*(5*t+3)
    y=(t+3)*(2*t+1)*(13*t*t+14*t+5)
    h=16*t*(t+1)*(2*t+1)*(3*t+1)
    K=t*(t-1)*(t+1)*(t+3)*(2*t+1)*(3*t+1)*(5*t+3)*(7*t+5)*(13*t*t+14*t+5)
    assert y-x==(t+1)*(t+3)*(3*t+1)*(7*t+5)
    assert h-y==(t-1)*(2*t+1)*(5*t+3)*(7*t+5)
    assert (y-x)*(h-x)*(h-y)==K*A*A
    assert y*h*(h-y)==K*B*B
    assert x*h*(h-x)==K*C*C
    assert x*y*(y-x)==K*D*D
print("Six polynomial identities verified at 13 distinct integers, degree at most 12.")
