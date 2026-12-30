"""Supplementary finite tests for the first intersection.
Check actual Hilbert coefficients and the two lifted relations separately.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name('limit.py')))
from math import gcd, prod
from flint import fmpq as Q, fmpq_poly as P


def series(i,H,M):
    # Compute unnormalized coefficients by separate products.
    top = H+2*i+1

    def quotient(d, numer):
        a = [1]+[0]*top
        for j in range(1, d+1):
            for k in range(j, top+1):
                a[k] += a[k-j]
        for j in numer:
            for k in range(top, j-1, -1):
                a[k] -= a[k-j]
        return a

    raw = quotient(M, ())
    R = quotient(M, range(H+1,H+M))
    A = quotient(i, ())
    G = quotient(i, range(H+1,H+i+1))
    F = quotient(i, range(H,H+i))
    val = [x-y for x,y in zip(raw,R,strict=True)]
    for j in [0]+list(range(i+1,M+1)):
        for k in range(top-j+1):
            val[j+k] += (G if j in (0,M) else F)[k]-A[k]
    assert val == [0]*top+[1]


def reverse(f,d):
    return P([f[d-j] for j in range(d+1)])


def test(i,H,M,n,second):
    c,a = Q(M,H),Q(H,M)
    z = P([0,1])
    U = P([1]+[prod((c+k)/(k+1) for k in range(l)) for l in range(1,i+1)])
    V = reverse(U,i)

    def T(s):
        d,f,t = Q(1),V,P([])
        for k in range(i+1):
            t += d*(z-1)**k*f
            f = f.derivative()
            d *= (c+s-k)/((k+1)*(k+1-s))
        return t

    if second:
        B = (1-z)**2*reverse(T(c-1),i)
    else:
        B = reverse(z*T(c+1)+(2*i+a*i-n)*(z-1)*T(c),i+1)
    B = B/B[0]
    K,rem = divmod(n*U*B-(a+1)*z*U.derivative()*B-z*U*B.derivative(),1-z)
    assert not rem and K.degree() <= n-H-1
    # Expand formal powers by the generalized binomial theorem.
    u = U-1
    w = P([1])
    term = w
    bc = [Q(1)]
    for k in range(1,n+1):
        term = term.mul_low(u,n+1)*(a-k+1)/k
        w += term
        bc.append(-bc[-1]*(c-k+1)/k)
    w *= 1-z
    assert (w*K)[n] == 0
    E = U*P(bc)
    j,k = n//2, (n+1)//2
    # Read the quadratic test from K and E before converting to r_j.
    value = n*(a-1)+K[j]/E[j]+K[k]/E[k]
    if n==4*i+1:
        expect = (c*c-(4*i*i+i)*c+4*i*i+2*i)/(c*(c+i))
    else:
        expect = n*((2*i+1)/(c+i)-1 if second else a-1)
    assert value == expect
    return value


if __name__ == '__main__':
    count = lifts = pairs = 0
    for i in range(1,13):
        for H in range(3,2*i+5):
            for M in range(i+2,4*i+6):
                if gcd(H,M)!=1 or H*M<=(i+1)*H+2*M:
                    continue
                series(i,H,M)
                count += 1
                if M<2*i+1 or H not in (2*i,2*i+1):
                    continue
                first = test(i,H,M,H+2*i+1,False)
                assert first
                lifts += 1
                if H==2*i:
                    x = test(i,H,M,4*i+2,False)
                    y = test(i,H,M,4*i+2,True)
                    assert x and x!=y
                    pairs += 1
                    lifts += 2
    print(count,'intersection series,',lifts,'lifted identities,',pairs,'distinct pairs verified.')
