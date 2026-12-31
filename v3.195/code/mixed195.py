"""Odd-prime localization for mixed ranks. Python 3.10+, python-flint 0.9.0."""
from pathlib import Path
from runpy import run_path
from math import comb, factorial, isqrt, prod

run_path(str(Path(__file__).resolve().with_name("limit.py")))
from flint import fmpq as Q, fmpq_poly as Poly

if not __debug__:
    raise RuntimeError("Assertions required.")


def rise(x, k):
    return prod(x+r for r in range(k))


def fall(x, k):
    return prod(x-r for r in range(k))


def scalar(n, p, H, i):
    """Direct recurrence [1, (53)-(54)] for the unscaled T."""
    c = Poly([0, 1])
    a = H-n
    v = [a+1, -2*(a+1)]
    for r in range(1, n):
        u = [0]*(r+2)
        lam = c+1-p+r
        for j, t in enumerate(v):
            u[j] += t*(2*(lam+j)+a)
            u[j+1] += t*2*(a+r+j+1)*(r-j-2*lam)
        v = u
    B, C = 2*c+2-p, c+H+i+1
    acc = 0
    tail = 1
    for j in reversed(range(n+1)):
        if j < n:
            tail *= (B+j)*(H+j+1)
        acc = acc*(C+j)+tail*v[j]
    return acc*Q(1, 2**(2*n-1)*(a+1)*(a+2*n-1))


def check(n, eps, H, i, count):
    """Reconstruct T/A in reverse order using the completed square."""
    assert n >= count >= 2 and H > n and (H-n) % 2 == 0
    p, a = n-eps, H-n
    m = H+p+2*i
    half = Q(1, 2)
    # E=c+e and K=c+kap
    e, kap = -p+(n-H)//2, -p-H-i+3*half
    A = prod(range(1, 2*n-2, 2))
    f = scalar(n, p, H, i)
    assert f.degree() == 2*n-1 and f[2*n-1] == A
    z = Poly([0, 1])
    mod = z**count

    def series(x, r):
        return prod((1+(x+j)*z for j in range(r)), start=Poly([1])) % mod

    def reciprocal(x):
        assert x[0] == 1
        result = [Q(1)]
        for h in range(1, count):
            result.append(-sum(result[h-k]*x[k] for k in range(1, h+1)))
        return Poly(result)

    # The common factor from the beta normalizations.
    u = prod(1+z*half*(2-p+t) for t in range(n))*series(e-n+2, n-1)
    b = 2-p-H-m
    u = u*prod(1+z*half*(b+t) for t in range(H+m)) % mod
    u = u*reciprocal(series(1-p-H-i, H+m)) % mod

    def moment(s):
        return Q(factorial(a-1)*factorial(2*s)*(a+1)*(a+2*s-1),
                 factorial(a+2*s)*(2*s-1))

    total = Poly([])
    for k in range(count):
        v = comb(n, k)*moment(n-k)/moment(n)
        L = prod(2*n-3-2*t for t in range(k))
        assert (v*L*2**k).denominator == 1
        for r in range(count-k):
            summand = 0
            for b in range(min(k, r)+1):
                j = r-b
                summand += ((-1)**b*comb(m, 2*j)*comb(k, b)
                            *fall(e+1-kap-j, b)*rise(n-k-j-half, k-b))
            coeff = v*summand*rise(half, r)
            total += coeff*z**(k+r)*reciprocal(
                series(kap, r)*series(e-n+2, k))
    expected = Poly([f[2*n-1-t]/A for t in range(count)])
    assert (total*u) % mod == expected, (n, eps, H, i, count)


def sieve():
    """Recreate the CRT reduction and check all residual integers."""
    limit = 10**12
    cols = []
    p = 3
    while p**4 <= 2*limit-3:
        if all(p % j for j in range(3, isqrt(p)+1, 2)):
            h, q = 1, p**4
            while q+2*h <= 2*limit-3:
                cols.append((h, p, q))
                h, q = h+1, q*p*p
        p += 2
    tall = [a for a in cols if a[0] >= 2]
    assert (len(cols), len(tall)) == (249, 55)

    def cap(n):
        L = 2*n-3
        c = isqrt(L)
        for h, p, q in cols:
            x = L-2*h
            assert x > 0
            while x % q == 0:
                x //= q
                c *= p
        return c

    small = range(57, 2051, 2)
    assert len(small) == 997 and all(cap(n) < n+2 for n in small)
    pairs = 0
    bag = set()
    for h, p, q in tall:
        for k, r, s in tall:
            if h <= k or p == r:
                continue
            pairs += 1
            # 2n = 3+2h mod q, 2n = 3+2k mod s, n odd.
            a = h+(q+3)//2
            a += (k+(s+3)//2-a)*pow(q, -1, s) % s*q
            if a % 2 == 0:
                a += q*s
            assert 0 <= a < 2*q*s and a % 2 == 1
            assert (2*a-3-2*h) % q == (2*a-3-2*k) % s == 0
            # Build the odd class again with the moduli interchanged.
            y = ((2*h+3)*s*pow(s, -1, q)+(2*k+3)*q*pow(q, -1, s)) % (q*s)
            assert a == next((y+t*q*s)//2 for t in range(4) if (y+t*q*s)%4 == 2)
            bag.update(range(a, limit+1, 2*q*s))
    assert pairs == 964 and min(bag) >= 2051 and len(bag) == 8297
    assert all(cap(n) < n+2 for n in bag)
    print("Odd sizes 57..2050:", len(small), "excluded.")
    print("Prime powers for positive offsets:", len(cols), "of which", len(tall), "at offset >= 2.")
    print("Distinct-prime CRT systems:", pairs, "odd sizes:", len(bag), "all excluded.")
    print("No scalar zero at 57 <= N <= 10^12.")


def main():
    tests = [(n, eps, H, i, n) for n in range(2, 17) for eps in (0, 1)
             for H, i in ((n+2, n+5), (n+8, 3*n-1))]
    tests += [(n, eps, n+6, 2*n+5, 12) for n in (27, 39, 57) for eps in (0, 1)]
    for row in tests:
        check(*row)
    print("Completed-square comparison:", len(tests), "polynomials,",
          sum(row[-1] for row in tests), "coefficients.")
    sieve()


if __name__ == "__main__":
    main()
