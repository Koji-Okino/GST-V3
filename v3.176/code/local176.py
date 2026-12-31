"""An almost complete intersection in a formal block, with a proper reduction."""
from pathlib import Path
from runpy import run_path

run_path(str(Path(__file__).resolve().with_name("limit.py")))
import sympy as s

x, y, t = s.symbols("x y t")
F = t**7 + 21*t**8
G = 3*t**10/10 + 63*t**11/11
assert s.expand(s.diff(G, t)-3*t**2*F) == 0


def negative(H, k):
    """Extract the coefficient of T^(-k) in H((T^3 + x*T + y)^(1/3))."""
    out = 0
    for (n,), c in s.Poly(H, t).terms():
        for j in range((n+k)//3 + 1):
            i, r = divmod(n+k-3*j, 2)
            if r == 0:
                out += c*s.binomial(s.Rational(n, 3), i+j)*s.binomial(i+j, i)*x**i*y**j
    return out


def cut(H, d):
    return sum(c*x**i*y**j for (i, j), c in s.Poly(H, x, y).terms() if 2*i+3*j <= d)


def top(gens):
    """Length, largest weight and standard monomials in a homogeneous quotient."""
    gb = s.groebner(gens, x, y, domain=s.QQ, order="lex")
    assert gb.is_zero_dimensional
    lead = [p.LM(order=gb.order).exponents for p in gb.polys]
    a = min(i for i, j in lead if j == 0)
    b = min(j for i, j in lead if i == 0)
    basis = [(i, j) for i in range(a) for j in range(b)
             if not any(i >= u and j >= v for u, v in lead)]
    return len(basis), max(2*i+3*j for i, j in basis), gb


C = {k: negative(F, k) for k in range(1, 9)}
for k in range(1, 6):
    assert s.expand(k*negative(G, k) + 3*C[k+3] + x*C[k+1]) == 0
P = -s.Rational(243, 7)*C[1]
Q = -s.Rational(243, 14)*C[2]
assert P == x**4-18*x*y**2+120*x**3*y-360*y**3
assert Q == 2*x**3*y-3*y**3-4*x**5+90*x**2*y**2
p, q = cut(P, 8), cut(Q, 9)
n, d, gb = top([p, q])
assert (n, d) == (12, 12) and gb.reduce(y**4)[1] == y**4
assert top([p, q, y**4])[:2] == (11, 10)
assert top([p**2, p*q, q**2])[:2] == (36, 21)
print("Initial quotients (length, top weight): (12,12), (11,10), (36,21).")

assert s.expand(3*C[3]+x*C[1]) == 0
R = s.expand(C[4]-7*y*P/2673-182*x*Q/8019)
assert cut(R, 11) == 0 and gb.reduce(R)[1] == 28*y**4/891
assert gb.reduce(cut(C[5], 12))[1] == 0
print("F and G coefficients checked. Fourth coefficient gives 28*y^4/891.")

# Modulo J, A dP + B dQ equals -36 d(y^4).
A, B = 3*y-2*x**2/3-56*x*y, 4*x
for z, correction in [(x, 18*Q-32*x*P/3), (y, 72*Q+(8+208*x)*P)]:
    err = A*s.diff(P, z)+B*s.diff(Q, z)+36*s.diff(y**4, z)-correction
    assert cut(err, 10) == 0
print("Differential congruence checked in both coordinates.")
