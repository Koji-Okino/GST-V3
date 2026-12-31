"""Supplementary checks for the density bound and the unit congruence."""
from fractions import Fraction as F
from math import comb, factorial, gcd, prod
from pathlib import Path
from runpy import run_path

run_path(str(Path(__file__).resolve().with_name("limit.py")))


def rising(x, j):
    return prod(x+t for t in range(j))


def choose(x, j):
    return prod(x-t for t in range(j))/F(factorial(j))


def exponents():
    a, b = F(72, 79), F(70, 79)
    assert 8*(1-F(7, 10)-F(1, 6)) == F(16, 15) > 1
    assert 1-7*a/8 == 1-9*b/10 == a/8+b/10 == F(16, 79) > F(1, 5)
    print("Density exponents: 16/15, 16/79; thresholds:", a, b)


def factorization():
    count = 0
    for d in range(1, 17):
        for eps in (0, 1):
            # Each side has degree at most 2d in m.
            for m in range(2*d+1):
                w = F(m+eps-1, 2)
                S = sum(comb(m, 2*j)*choose(w-j, d-j) for j in range(d+1))
                assert factorial(2*d)*S == prod(m*m-(2*j+1-eps)**2 for j in range(d))
                count += 1
    print("Exact polynomial evaluations:", count, "identities:", 32)


def residue(x, ell):
    return x.numerator*pow(x.denominator, -1, ell) % ell


def pole(d, m, eps):
    n = F(2*d+1, 2)
    return (n*n*F(1, 2**(4*d-1)*d)
            *(rising(F(1, 2), d-1)/F(factorial(d-1)))**2
            *prod(m*m-(2*j+1-eps)**2 for j in range(d)))


def pole_cases():
    count = 0
    for d in range(1, 13):
        ell = next(p for p in range(6*d+1, 100) if all(p%k for k in range(2, p)))
        for b in (1, 2):
            for excess in (0, 1):
                power = ell**(2*d*b+excess)
                delta = power if (power+2*d+1)%4 == 2 else 3*power
                N = (delta+2*d+1)//2
                H = (2*N*ell+1)*ell**b
                assert N%2 == H%2 == 1 and ell**(2*(ell+d)*b) > 2*N-3
                # Cancel the last factor in [1, (44)] before reduction.
                v = F((H+N)*(H+N-2*d-1)*rising(H+N-2*d+1, 2*d-2),
                      2**d*factorial(d)*prod(2*N-3-2*j for j in range(d-1)))
                for eps in (0, 1):
                    V = (H+3*N-2-2*eps)//2
                    for M in range(1, ell):
                        for small in (False, True):
                            # Only residues are needed in these algebraic tests.
                            i = M-V if small else V-1
                            m = H+N-eps+2*i
                            K = residue(pole(d, m, eps), ell)
                            assert (K == 0) == (small and M <= 2*d-1-eps)
                            # Terms of [1, (43)] at k = j+r = d.
                            t = F(N+H+2*i-1, 2)
                            z = 0
                            for j in range(d+1):
                                r = d-j
                                z += ((-1)**r*comb(d, r)*choose(m, 2*j)
                                      *rising(F(1, 2), d)
                                      *rising(t-j-r+1, r)
                                      *rising(N-d-j-F(1, 2), j))
                            assert residue(v*z, ell) == K
                            count += 1
    print("Leading residues and vanishing classes:", count)


def scaled_T(N, eps, H, i, M):
    # Homogenized recurrence of GST v3.194 (53)-(54) at c=M/H.
    a = H-N
    p = N-eps
    row = [a+1, -2*(a+1)]
    for r in range(1, N):
        out = [0]*(r+2)
        lam = M+H*(1-p+r)
        for j, value in enumerate(row):
            out[j] += value*(2*(lam+j*H)+a*H)
            out[j+1] += value*2*(a+r+j+1)*((r-j)*H-2*lam)
        row = out
    B, C = 2*M+H*(2-p), M+H*(H+i+1)
    total, tail = 0, 1
    for j in reversed(range(N+1)):
        if j < N:
            tail *= (B+j*H)*(H+j+1)
        total = total*(C+j*H)+tail*row[j]
    T, rem = divmod(total, 2**(2*N-1)*(a+1)*(a+2*N-1))
    assert rem == 0
    return T


def scalar_cases():
    count = 0
    for ell, delta in [(7,147), (7,343), (11,363), (13,507)]:
        N = (delta+3)//2
        assert N%2 == 1 and delta%ell**2 == 0
        H = next(t for t in range(N+20, 4*N, 2) if t%ell == 0 and t%ell**2)
        A = prod(range(1, 2*N-2, 2))
        for eps in (0, 1):
            V = (H+3*N-2-2*eps)//2
            for small in (False, True):
                start = 2*V if small else 2*V-1
                for M in range(start, start+8):
                    if gcd(M,H) != 1 or (not small and M > H+N-eps+V-3):
                        continue
                    i = M-V if small else V-1
                    assert (M <= 2*i) == small and H*(M-i-1) > 2*M
                    m = H+N-eps+2*i
                    K = residue(pole(1, m, eps), ell)
                    T = scaled_T(N, eps, H, i, M)
                    # delta * T(c) / (ell^2 A c^(2N-1)) times M^2
                    got = residue(F(delta*T, ell**2*A*M**(2*N-3)), ell)
                    assert got == ((delta//ell**2)*M*M+K*(H//ell)**2) % ell
                    count += 1
    print("Full scalar evaluations at d=1:", count)


if __name__ == "__main__":
    exponents()
    factorization()
    pole_cases()
    scalar_cases()
