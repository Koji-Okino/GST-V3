"""Finite checks of the identity for the second tail. No symbolic proof is assumed.
Build T_s by differentiation, test the diagonal rule before reversing the
polynomials, then expand the fractional power by generalized binomials.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name('limit.py')))
from math import gcd, prod
from flint import fmpq as Rat, fmpq_poly as Poly


y = Poly([0, 1])
one = Poly([1])


def reverse(f, d):
    assert f.degree() <= d
    return Poly([f[d-k] for k in range(d+1)])


def check(H, M, i, u, v):
    c = Rat(M, H)
    a = 1/c
    n = H+2*i+1
    X = y-v
    V = prod(y-x for x in u)

    def build(s):
        T, DT = Poly([]), Poly([])
        d = Rat(1)
        f = V
        # Only the first node moves. D = c*d/du_1 - d/dv.
        Df = -c*(V//(y-u[0]))
        for k in range(i+1):
            T += d*X**k*f
            DT += d*X**k*Df
            if k:
                DT += d*k*X**(k-1)*f
            f, Df = f.derivative(), Df.derivative()
            d *= (c+s-k)/((k+1)*(k+1-s))
        if u[0] == v:
            assert X*DT == s*T
        assert T[i] == prod((1+c+k)/(1-s+k) for k in range(i))
        return T

    T = build(c)
    Q = y*build(c+1)+(a*i-H-1)*X*T
    U, B = reverse(V, i), reverse(Q, i+1)
    num = n*U*B-(a+1)*y*U.derivative()*B-y*U*B.derivative()
    K, rem = divmod(num, 1-v*y)
    assert not rem and K.degree() <= 2*i and K[0] == -n*H*T[i]
    # Multiply actual coefficient expansions, with no differentiated series.
    w = one-v*y
    for x in u:
        terms = [Rat(1)]
        for k in range(n):
            terms.append(terms[-1]*(a-k)*(-x)/(k+1))
        w = w.mul_low(Poly(terms), n+1)
    assert (K*w)[n] == 0


if __name__ == '__main__':
    count = 0
    for i in range(1, 13):
        for H in range(3, 18):
            for M in range(i+2, 4*i+6):
                if gcd(H, M) != 1 or H*M <= (i+1)*H+2*M:
                    continue
                u = [(-1)**k*(k+1) for k in range(i)]
                for v in (0, 1, -3):
                    check(H, M, i, u, v)
                    count += 1
    print(count, 'exact specializations, including', count//3, 'diagonal tests.')
