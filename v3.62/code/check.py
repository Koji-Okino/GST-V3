"""GST v3.62. Rigorous tests for 100,000 proposed thresholds.

Read the table as untrusted integers. Orders for gaps 1 to 4 are taken
from GST v3.61, Section 3. All remaining inequalities use Arb enclosures.
"""
import csv
import resource
import sys
from pathlib import Path

soft, hard = resource.getrlimit(resource.RLIMIT_AS)
cap = min(v for v in (soft, hard, 27_500_000_000) if v >= 0)
resource.setrlimit(resource.RLIMIT_AS, (cap, hard))
if not __debug__:
    raise SystemExit("Enable assertions")
from flint import ctx, arb

ctx.prec = int(sys.argv[1]) if len(sys.argv) > 1 else 192
assert ctx.prec >= 160
table = Path(sys.argv[2]) if len(sys.argv) > 2 else Path("results/thresholds.csv")
record = 95352
special = 255022234291547326947035021538111
unit = arb(1)/10**22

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


def certify(d, j, left, right):
    lo, hi, rising = bounds(j-1, d, left)
    margin = 3159*10**5 if d == record else 499*10**6
    assert rising and hi < 1-margin*unit, (d, j-1, "before")
    after = bounds(j, d, right)[0]
    assert after > 1 + 18*10**8*unit, (d, j, "first")
    if d == record:
        assert j == 1286216155
        lo, hi, rising = bounds(j-1, d, special, bits=110)
        assert rising and hi < 1-316005462*unit, (d, "sharp lower")
        assert lo > 1-316005464*unit, (d, "sharp upper")


def main():
    count = 0
    prev = 0
    with table.open(newline="", encoding="ascii") as fp:
        lines = csv.reader(fp)
        assert next(lines) == "gap,first_j,last_i_before,first_i,k_before,k_first".split(",")
        for pos, row in enumerate(lines, 1):
            assert len(row) == 6
            d, j, i0, i1 = map(int, row[:4])
            assert d == pos and prev < j < 2**31 and 0 < i0 == i1-1 == j-d-1
            if d <= 4:
                assert j == (8,19,33,49)[d-1] and row[4:] == ["NA","NA"]
            else:
                certify(d, j, int(row[4]), int(row[5]))
            prev = j
            count += 1
    assert count == 100000 and prev == 1404597981
    print("Rows 100000, inherited 4, checked pairs 99996, additional point 1")
    print("J_100000 = 1404597981")
    print("Unique minimum at gap 95352, last order 1286216154")
    print("316005462 < 10^22 * a_95352 < 316005464")
    print("All other gaps through 100000 have a_d > 4.99e-14")
    print("At J_d all 100000 maxima exceed 1 + 1.8e-13")


if __name__ == "__main__":
    main()
