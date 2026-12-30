"""Supplementary checks for both new minimal-generator boundaries.

Work over Q. Evaluate K directly on the nodes, with b_1=s,
b_2=...=b_i=0 and v=1. K has degree at most two in s because
U and T are affine in s. In the small-cutoff case extract the
cubic coefficient without using the translation formula.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name('limit.py')))
from flint import fmpq as Q, fmpq_poly as P
from math import gcd, prod


def reverse(f, d):
    return P([f[d-j] for j in range(d+1)])


def node(i, H, M, n, s=0, second=False):
    c = Q(M, H)
    a = 1/c
    z = P([0, 1])

    def binomial(p, length):
        return P([prod((p+k)/(k+1) for k in range(l)) for l in range(length+1)])

    U = (binomial(c, i)*(1+s*z)) % (z**(i+1))
    V = reverse(U, i)

    def T(t):
        d, f, A = Q(1), V, P([])
        for k in range(i+1):
            A += d*(z-1)**k*f
            f = f.derivative()
            d *= (c+t-k)/((k+1)*(k+1-t))
        return A

    if second:
        B = (1-z)**2*reverse(T(c-1), i)
    else:
        B = reverse(z*T(c+1)+(2*i+a*i-n)*(z-1)*T(c), i+1)
    B = B/B[0]
    K, rem = divmod(n*U*B-(a+1)*z*U.derivative()*B-z*U*B.derivative(), 1-z)
    assert not rem and K.degree() <= 2*i+int(second)
    E = U*binomial(-c, 2*i+1)
    F = (U*B*P([1]*(2*i+2))) % z**(2*i+2)
    return K, E, F


def X(i, c, j):
    return prod((h-c)/(h+c) for h in range(j-i, i+1))


def linear(i, H, M, n, second=False):
    c = Q(M, H)
    K, E, F = node(i, H, M, n, 0, second)
    out = {}
    for j in range(i+1, 2*i+2):
        denom = c+j-i-1 if second else c*(n-2*i-1)
        ratio = F[j]/E[j]
        assert ratio-1 == X(i, c, j)*(j/denom-1)
        out[j] = K[j]/E[j]
        assert out[j] == (n-j)*ratio-j/c
    return out


def small(i, H, M):
    n = 2*M
    D = M-i
    c = Q(M, H)
    a = 1/c
    t = linear(i, H, M, n)
    K, E, _ = node(i, H, M, n)
    plus, Ep, _ = node(i, H, M, n, 1)
    minus, Em, _ = node(i, H, M, n, -1)

    def u(k):
        # Coefficient of b_1 b_k in the lift of K_{k+1}.
        # First subtract the b_{k+1} term and take [s] by the odd part.
        return (plus[k+1]-minus[k+1]-t[k+1]*(Ep[k+1]-Em[k+1]))/(2*E[k])

    assert K[1] == 0 and plus[1] == -minus[1]
    assert n*a*(a-1)/2 + a*t[M] == 0
    cubic = (n*a*(a-1)*(a-2) + a*(a-1)*(plus[1]+t[M-1]+t[M])
             + a*(u(M-1)+u(M)))
    assert cubic and cubic == -2*(D-1)*X(i, c, M-1)/(c*c*H)
    # Check the lowering formula on this coefficient too.
    t0 = linear(i, H, M, n-1)
    p = n*a*(a-1)+a*(t[M-1]+t[M+1])
    u0 = (n-1)*a*(a-1)+a*(t0[M]+t0[M-1])
    gamma = (H+1-a*i)*(H-1)/H
    assert (M-i-c)*p-(i+c)*cubic == gamma*u0


def large(i, H, M):
    c = Q(M, H)
    a = 1/c
    n = 4*i
    t = linear(i, H, M, n)
    q = n*a*(a-1)/2 + a*t[2*i]
    assert q and q == 2*i*a*(c-i)*(c-Q(2*i, 2*i-1))/(c*(c+i))
    for n in (4*i+1, 4*i+2):
        x = linear(i, H, M, n)
        y = linear(i, H, M, n, True)
        j, k = n//2, (n+1)//2
        diff = a*(y[j]+y[k]-x[j]-x[k])/(1+int(j==k))
        if j != k:
            expected = 2*a*i*(2*c-1)*(i-1)*(2*i+1)/(c*(c+i)*(c+i-1))
        else:
            expected = a*(2*i+1)*((2*i+1)/(c+i)-1/c)
        assert diff and diff == expected


if __name__ == '__main__':
    counts = [0, 0]
    for i in range(2, 17):
        for M in range(i+2, 4*i+5):
            H = 2*min(i, M-i)-1
            if gcd(H, M) > 1 or H*(M-i-1) <= 2*M:
                continue
            k = int(M > 2*i)
            (small, large)[k](i, H, M)
            counts[k] += 1
    print('Small cutoff: zero quadratic, nonzero cubic and lowering checked in', counts[0], 'cases')
    print('Large cutoff: three nonzero tests checked in', counts[1], 'cases')
