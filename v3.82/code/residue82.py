"""Check local algebra and the residue sums in GST v3.82 over exact fields."""
from itertools import combinations
from rebuild import ROOT  # apply the common address-space limit
from sympy import (Interval, Rational, cancel, expand, linsolve, solve_univariate_inequality,
                   symbols, FiniteSet, prod, diff)

if not __debug__:
    raise RuntimeError("Run without -O")


def same(lhs, rhs):
    assert cancel(lhs-rhs) == 0, (lhs, rhs)


def divided_differences():
    a, b, c, d = symbols("a b c d")
    for n in range(4):
        def L(x, y):
            return cancel((x**n-y**n)/(x-y))
        lead = int(n == 3)
        same(L(a, b)+L(c, d)-L(a, d)-L(c, b), lead*(a-c)*(b-d))
        same((L(a, b)-L(b, c))/(a-c) - lead*(a+b+c), int(n == 2))
    print("Four monomials: cubic and quadratic divided-difference formulas verified.")

    # At a root on the pair the five values specialize to U,U,V,V,V.
    U, V, m = symbols("U V m")
    res_A = (m+m)/(U-V)**2
    res_b = m/(U-V)-res_A*(2*U+V)
    same(res_b, -3*m*(U+V)/(U-V)**2)
    def res_K(value):
        return res_A*(value-2*U-3*V)/2-2*res_b/3
    same(res_K(U), m/(U-V))
    same(res_K(V), 0)
    G, D, B, C, delta = symbols("G D B C delta")
    A = 2*G*D/(C*B)
    same(A/2*(delta/D), G*delta/(C*B))
    same(A*(delta/D)**2, 2*G/(C*D)*(delta**2/B))
    print("Symbolic multiplicity m: (13), (16), (17) and the first identity in (22) agree.")


def outside_differences():
    # Write t=x-p. The leading terms of A and f_k-f_l have nonzero
    # coefficients a and d. The order on one sextic is in {1,...,6}.
    t, a, d, b, e = symbols("t a d b e")
    for order in range(1, 7):
        A = a/t + b
        delta = d*t**order + e*t**(order+1)
        out = expand(A*delta/2)
        same(out.coeff(t,order-1), a*d/2)
        same(out.coeff(t,0), (a/2)*diff(delta,t).subs(t,0))
        assert all(out.coeff(t,j) == 0 for j in range(-1,order-1))
        assert (out.coeff(t,0) != 0) == (order == 1)
    print("Outside differences: order r-1 for r=1,...,6. At r=1 the value is a*d/2, nonzero.")


def quadratic_poles():
    # A simple quadratic root. Keep arbitrary regular jets. Terms omitted
    # from the cubic interpolation polynomial have at most a simple pole.
    h, u, f0, f1, a1, a2, b0, b1, v, w = symbols("h u f0 f1 a1 a2 b0 b1 v w")
    f = u/h+f0+f1*h
    A = a1*h+a2*h**2
    b = b0+b1*h
    rho = expand(A*f**2).coeff(h, -1)
    same(rho, a1*u**2)
    same(expand(A*(f-v)**2).coeff(h, -1), rho)
    equation = expand(diff(f, h)-A*f**3-b*f**2).coeff(h, -2)
    same(equation, -u-rho*u-b0*u**2)
    r = symbols("r", real=True)
    values = {a1: r/u**2, b0: -(1+r)/u}
    same(equation.subs(values), 0)
    # w is the sum of the four regular f values. v is one such value.
    def times_u(y):
        return cancel(expand(u*(A*(y-f-w)/2-2*b/3)).coeff(h, 0).subs(values))
    s, t = times_u(f), times_u(v)
    same(s, 2*(1+r)/3)
    same(t, (4+r)/6)
    region = solve_univariate_inequality(s*t < 0, r, relational=False)
    assert region == Interval.open(-4, -1)
    print("Simple-root Laurent coefficients: u K_i = 2(1+r)/3, u K_j = (4+r)/6.")
    print("The opposite-sign interval is exactly (-4,-1).")


def sums():
    edges = tuple(combinations(range(5), 2))
    labels = symbols("R0:5")
    equations = []
    for i, j in edges:
        separating = [e for e in edges if (i in e) != (j in e)]
        assert len(separating) == 6
        equations.append(labels[i]+labels[j]+sum(2*6 for e in separating))
    assert linsolve(equations, *labels) == FiniteSet((-36,)*5)
    assert 2*(-4) > -36
    # Check the reduction of the centered quartic with four coincident values.
    x, z = symbols("x z")
    vals = [4*z/5]+[-z/5]*4
    same(30*sum(y**4 for y in vals)-7*sum(y**2 for y in vals)**2, 8*z**4)
    print("Ten pair sums give five values -36. The centered quartic reduces to 8 times a fourth power.")

    # A separate exact interpolation model for sum res(G/D)=0, testing
    # each monomial of G for two denominators with ten simple real roots.
    for roots in (list(range(10)), [-13, -8, -4, -1, 0, 2, 3, 7, 12, 28]):
        den = prod(x-q for q in roots)
        derivatives = [diff(den, x).subs(x, q) for q in roots]
        for m in range(10):
            total = sum(Rational(q**m, d) for q, d in zip(roots, derivatives))
            assert total == int(m == 9)
    print("Two simple-root models: 18 sums vanish in degrees 0 through 8, two degree-9 controls give 1.")

    M, U = symbols("M U")
    for sign in (-1, 1):
        solution = linsolve([sign*(M-U), M+U+5*36], M, U)
        assert solution == FiniteSet((-90, -90))
    assert -90 < -4*5 < -1*5
    print("Both choices of sign in (22) yield M = U = -90, outside (-20,-5) for M.")


if __name__ == '__main__':
    divided_differences()
    outside_differences()
    quadratic_poles()
    sums()
