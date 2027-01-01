"""Exact checks of the two-node gluing and all pure jet orders.

The polynomial identities below use formal variables over Q.  The last
test constructs relations from the binomial coefficients, independently
of the adjacent-polynomial reduction in the proof.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from math import comb, factorial, gcd, prod

import sympy as sp
from flint import fmpz_mat


def raw_identities():
    # We rescale the raw positive moments so the unequal masses are 1,t.
    # The artificial zeroth moment S is for these three identities only.
    t, u, v, X, Y = sp.symbols("t u v X Y")
    S = 1+t

    def relations(p):
        # C_j = S^(j-1) c_j, with c_j centered at p_1/S.
        # Return t*S^3*H4, t*S^4*H5, t*S^4*H6 to clear denominators.
        x = p[1]
        C = {j: (-x)**j + sum(comb(j,h)*(-x)**(j-h)*S**(h-1)*p[h]
                              for h in range(1,j+1)) for j in range(2,6)}
        return (t*C[4]-(t**2-t+1)*C[2]**2,
                t*C[5]-(t**2+1)*C[2]*C[3],
                t*C[3]**2-(t-1)**2*C[2]**3)

    cusp = [u**j+t*v**j for j in range(6)]
    assert all(sp.expand(r) == 0 for r in relations(cusp))

    def pure(d, h):
        # X=d(u+v), Y=d(u^2+v^2). Newton recursion uses 2d for
        # the zeroth moment, independently of the artificial center.
        q = ((X/d)**2-Y/d)/2
        p = [2*d,X]
        for j in range(2,6):
            p.append(X*p[-1]/d-q*p[-2])
        assert sp.cancel(p[2]-Y) == 0
        f4,f5,f6 = relations(p)
        assert sp.cancel(f4-t*S**3*h*q**2) == 0
        return (sp.cancel(f5/(t*S**4*h*q**2)),
                sp.cancel(f6/(t*S**4*h*q**2)))

    h1 = -2*(t-2)*(t-1)/(t*S)
    ht = -2*t*(t-1)*(2*t-1)/S
    a5,a6 = pure(1,h1)
    b5,b6 = pure(t,ht)
    assert sp.cancel(a5-b5-X*(t-1)/(2*t)) == 0
    expected = -(t-1)*((2*t*t+t+2)*X**2-4*t*S*Y)/(2*t*(t-2)*(2*t-1))
    assert sp.cancel(a6-b6-expected) == 0
    assert sp.cancel((a6-b6).subs(X,0)-2*(t-1)*S*Y/((t-2)*(2*t-1))) == 0
    print("Cusp identities H4 H5 H6, two pure H4 factors and both differences OK")


def lifts():
    # Divide the coefficients of (1-z)^c (1-vz) by (-1)^M binom(c,M).
    M,c = sp.symbols("M c")
    v = (M-c)/(M+1)
    X = (c+v)/M
    w = [sp.Integer(1)]
    for j in range(1,4):
        w.append(w[-1]*(M+j-1-c)/(M+j))
    r1,r2,r3 = (w[j]-v*w[j-1] for j in range(1,4))
    assert sp.cancel(X-(c+1)/(M+1)) == 0
    assert sp.cancel(r1) == 0
    target = 2*(c-M)*(c+1)*(2*c+1-M)/((M+1)**3*(M+3))
    assert sp.cancel(r3-2*X*r2+X**2*r1-target) == 0
    print("Centered lift at weight M+3 OK")


def recurrence():
    # R_k=[z^k](1-xz+y z^2)^c. Write r_k=R_k/((-1)^k binom(c,k)).
    # For the y^i coefficient in r_(k+1)=x r_k+lambda_k y r_(k-1),
    # divide by the coefficient of y^i in r_(k+1) and cancel factorials.
    k,i,c = sp.symbols("k i c")
    lam = k*(2*c-k+1)/((c-k)*(c-k+1))
    ratio1 = (k+1-2*i)*(c-k)/((k+1)*(c-k+i))
    ratio2 = i*(c-k)*(c-k+1)/(k*(k+1)*(c-k+i))
    assert sp.cancel(1-ratio1-lam*ratio2) == 0
    print("Normalized three-term recurrence OK")


def jet_tests():
    pairs = quotients = weights = 0
    for M in range(4,17):
        for H in range(4,17):
            if gcd(M,H) != 1:
                continue
            pairs += 1
            # Scale the whole polynomial R_k by H^k k!, common to its row.
            R = {k: [(-1)**k * H**i * (factorial(k)//(factorial(i)*factorial(k-2*i)))
                     * prod(M-H*h for h in range(k-i))
                     for i in range(k//2+1)] for k in (M+1,M+2)}
            for L in range(1,M+2):
                quotients += 1
                for degree in range(2*M+3):
                    # Work modulo y^L first. Columns are indexed by y-exponent.
                    cols = min(L,degree//2+1)
                    rows = []
                    for k,r in R.items():
                        for shift in range(min(L,(degree-k)//2+1)):
                            rows.append([r[j-shift] if 0<=j-shift<len(r) else 0
                                         for j in range(cols)])
                    dim = cols-(fmpz_mat(rows).rank() if rows else 0)
                    # The predicted basis has x-exponent + y-exponent <= M.
                    pred = sum(degree-j <= M for j in range(cols))
                    assert dim == pred, (M,H,L,degree,dim,pred)
                    weights += 1
    print("Pure jets M,H in 4..16, all L in 1..M+1: pairs quotients weights",
          pairs,quotients,weights)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    raw_identities()
    lifts()
    recurrence()
    jet_tests()
