"""GST v3.63. Bounds from GST v3.62, Section 6."""
import csv
import resource
import sys

soft, hard = resource.getrlimit(resource.RLIMIT_AS)
cap = min(v for v in (soft, hard, 27_500_000_000) if v >= 0)
resource.setrlimit(resource.RLIMIT_AS, (cap, hard))
if not __debug__:
    raise SystemExit("Enable assertions")
from flint import ctx, arb

ctx.prec = int(sys.argv[1]) if len(sys.argv) > 1 else 192
assert ctx.prec >= 160

def model_g(p, x):
    # A polynomial in s=(x-m)/sqrt(p) for g/sqrt(p) with zero initial value.
    m = p - arb(2)/3 + arb(8)/(405*p) + arb(1)/(80*p*p)
    r = p.sqrt()
    mu = (m-p)/r
    delta = 1/r
    s = (x-m)/r
    a = m/p
    assert p >= 50 and a > arb(1)/2 and 0 < s < 3
    b = [arb(0), arb(1)]
    N = 120
    for k in range(1,N):
        rhs = delta if k == 1 else 0
        b.append((rhs - (mu+k*delta)*b[k] - b[k-1]) / (a*(k+1)))
    # The two uncancelled coefficients bound the residual on [0,3].
    residual = (abs((mu+N*delta)*b[-1]+b[-2]) + 3*abs(b[-1])) * 3**N
    assert residual < arb(1)/10**18
    val = arb(0)
    for coeff in reversed(b):
        val = s*val + coeff
    err = arb(1)/(50*p*p*r) + 12*residual
    return r*(val + arb(0,err))


def bounds(j, d, k, bits=61):
    assert j-d >= 51 and 5 <= d <= 100000 and 0 < k < 2**(bits-1)
    p = arb(2*j-1)/2
    u = 1 + arb(3*k)/2**bits
    z = u*p.sqrt()
    x = p+z
    B = d*x**(d-1)/(p-d).rising(d)
    D = z*(z+d-1)-p
    assert z > 2 and D > 0 and B >= d/p
    V = (z*model_g(p, x)/x-1)/B
    U = p/(D*B)
    err = 1/(10000*p**2)
    eps_i = 1/(10000*(p-d)**3)
    # Check the exponent separately from the margin tests (2i-1 = 2(p-d)).
    assert (eps_i * (1250*(2*(j-d)-1)**3)).contains(1)
    lower = V-err
    assert lower > 0, (j, d, "ray")
    # The upper endpoint is valid only after the check V < U.
    return lower, (U+err)/(1-eps_i), V < U


def enclose(d,j,k):
    l,u,r = bounds(j-1,d,k)
    assert r and u<1,(d,r,u)
    scale = arb((2*j-1)**2)/(2*d*d)
    a,b = (1-u)*scale,(1-l)*scale
    m = int((a*10**7).floor().unique_fmpz())
    n = int((b*10**7).floor().unique_fmpz())+1
    assert m<=a*10**7 and b*10**7<=n
    return m,n

if __name__ == '__main__':
    with open('results/witnesses.csv',encoding='ascii') as fp:
        print('d,lower,upper')
        count=0
        for pos,row in enumerate(csv.reader(fp),10000):
            d,j,k,k1=map(int,row)
            assert d==pos and d<=100000 and j<2**31
            assert bounds(j,d,k1)[0] > 1,d
            print(d,*enclose(d,j,k),sep=',')
            count+=1
        assert count==90001
