"""Exact checks for the transformed cubic and the local residue calculation.

Inputs from the proof include cubic interpolation, the orders of the
functions at split roots and infinity, and the global vanishing of W for
the logarithmic identity. These checks verify the indicated algebra and
order arithmetic. The local jets do not assume a global solution exists.
"""
from rebuild import ROOT  # apply the common address-space limit
from sympy import Rational, cancel, diff, expand, symbols

if not __debug__:
    raise RuntimeError("Run without -O")


def same(left, right):
    assert cancel(left - right) == 0, (left, right)


def transformed_cubic():
    # F is the sum of the five f-values. The derivative symbols tp and
    # Tp can be treated as independent parameters in the chain rule.
    A, b, c, e, F, tp, Tp, K = symbols("A b c e F tp Tp K")
    t = A/2
    T = -t*F - 2*b/3
    S = t*F + 5*T
    f = (K-T)/t
    fp = A*f**3 + b*f**2 + c*f + e
    lhs = A*(tp*f + t*fp + Tp)
    V = 12*T**2 - 4*b*T + A*c + 2*tp
    W = -4*T**3 + 2*b*T**2 - (A*c + 2*tp)*T + A*t*e + A*Tp
    same(2*b - 12*T, -3*S)
    same(lhs, 4*K**3 - 3*S*K**2 + V*K + W)
    print("Chain rule: all four coefficients of the transformed cubic agree.")


def two_labels():
    A, S, V, W, X, Y, f, g, T = symbols("A S V W X Y f g T")

    def derivative(K):
        return (4*K**3 - 3*S*K**2 + V*K + W)/A

    xp, yp = derivative(X), derivative(Y)
    bracket = 4*(X+Y) - 3*S
    formula = A*(xp - X*(xp-yp)/(X-Y)) + X*Y*bracket
    same(formula, W)
    log_difference = xp/X - yp/Y
    same(A*log_difference, (X-Y)*(bracket - W/(X*Y)))
    change = {W: 0, X: A*f/2+T, Y: A*g/2+T}
    same(log_difference.subs(change), (f-g)*bracket.subs(change)/2)
    print("Two labels: the formula for W and the log difference with W=0 agree.")


def singleton():
    # f=f_i has a pole, g=f_j and the sum U of the four outsiders are
    # regular. At such a point A, A*f, b, c, e and 1/f are regular.
    A, b, c, e, f, g, U = symbols("A b c e f g U")
    T = -A*(f+U)/2 - 2*b/3
    X, Y = A*f/2+T, A*g/2+T
    S = A*(f+U)/2 + 5*T
    bracket = 4*(X+Y) - 3*S
    same(bracket, 4*A*f + 14*b/3 + 2*A*(g+U))
    fp = A*f**3 + b*f**2 + c*f + e
    regular = (A*f)*(U-g) - A*g*(g+U) - Rational(7, 3)*(b*g+c+e/f)
    # Exact remainder, valid also when A*f**2 has higher-order poles.
    same((f-g)*bracket/2, (7*fp/f - A*f**2)/3 + regular)
    d, r = symbols("d r")
    # res(f'/f)=-d and res(A*f**2)=r imply res(b*f)=-d-r.
    same(2*r + 7*(-d-r)/3, -(7*d+r)/3)
    print("Singleton: the exact regular remainder gives residue -(7*d+r)/3.")


def local_jets():
    # Use Laurent polynomials at h=0. Extra orders of A allow A*f**2
    # to have a higher-order pole, a simple pole, or no pole.
    h, u, a = symbols("h u a", nonzero=True)
    g, U = 1-h, 4+2*h
    count = 0
    for d in range(1, 9):
        f = u*(1+2*h+3*h**2)/h**d
        for extra in sorted({0, d-1, d, d+1}):
            A = a*h**(d+extra)*sum((j+1)*h**j for j in range(d+1))
            # The terms of b up to order d-1 follow from f'/f**2 - A*f.
            b = -d*h**(d-1)/u - A*f + 5*h**d
            error = expand(diff(f, h) - A*f**3 - b*f**2)
            assert all(term.as_powers_dict().get(h, 0) >= -d
                       for term in error.as_ordered_terms())
            T = -A*(f+U)/2 - 2*b/3
            X, Y = A*f/2+T, A*g/2+T
            S = A*(f+U)/2 + 5*T
            r = expand(A*f**2).coeff(h, -1)
            residue = expand((f-g)*(4*(X+Y)-3*S)/2).coeff(h, -1)
            same(residue, -(7*d+r)/3)
            assert (r != 0) == (extra < d)
            count += 1
    print(f"Laurent models: {count} residue checks passed for pole orders 1 through 8.")


def orders():
    # Record decay exponents p in O(x**(-p)). The leading 2m/x terms
    # of the logarithmic derivatives cancel in their differences.
    m = symbols("m", positive=True, integer=True)
    f = -2*m
    A = 2-2*f
    b = 2-f
    K = A+f
    same(K, b)
    same(K, 2*m+2)
    # K' gains one power. The logarithmic derivative of a nonzero
    # rational difference is O(1/x). The cubic term has three K factors.
    same(A+K+1, 6*m+5)
    same(3*K, 6*m+6)
    same(A+K+1-6*m, 5)
    print("Infinity: input orders give K=O(x^(-2m-2)) and B*W=O(x^(-5)).")


if __name__ == "__main__":
    transformed_cubic()
    two_labels()
    singleton()
    local_jets()
    orders()
