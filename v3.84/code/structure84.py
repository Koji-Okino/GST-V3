"""Exact algebra and degree bookkeeping for GST v3.84.

The order bounds and global residue theorem are inputs from the paper.
The computations verify the local algebra and the resulting inequalities.
"""

from rebuild import ROOT  # Apply the common memory limit before loading SymPy.
from itertools import combinations
import sympy as sp

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def same(lhs, rhs):
    assert sp.cancel(lhs - rhs) == 0, (lhs, rhs)


def splits_and_quartic():
    labels = range(5)
    pairs = tuple(combinations(labels, 2))
    triples = tuple(combinations(labels, 3))
    for size, expected in ((1, 6), (2, 4)):
        for group in combinations(labels, size):
            within = {(i, j) for i, j in pairs if (i in group) == (j in group)}
            assert len(within) == expected
            # Every triple uses a within-class pair. Every such pair occurs
            # as the unique within-class pair of some triple.
            sets = [set(combinations(T, 2)) & within for T in triples]
            assert all(sets) and all({e} in sets for e in within)

    patterns = [(4, -1, -1, -1, -1), (3, 3, -2, -2, -2),
                (0, 0, 0, 1, -1), (1, 1, -1, -1, 0)]
    for row, ratio in zip(patterns, [(13, 20), (7, 30), (1, 2), (1, 4)]):
        assert sum(row) == 0
        same(sum(a**4 for a in row), sp.Rational(*ratio)*sum(a**2 for a in row)**2)

    # Allow arbitrary scale and an arbitrary centered perturbation.
    scale, t = sp.symbols("scale t")
    u = sp.symbols("u0:4")
    centered = [scale*a + t*b for a, b in zip(patterns[1], (*u, -sum(u)))]
    phi = (30*sum(y**4 for y in centered) - 7*sum(y**2 for y in centered)**2)/8
    same(phi.subs(t, 0), 0)
    same(phi.diff(t).subs(t, 0), 0)
    print("All 15 splits, four stationary ratios and the double zero of the quartic verified.")


def hermite():
    # Interpolate t*P at two nodes, so both prescribed slopes are r.
    u, v, du, dv, t, r, z = sp.symbols("u v du dv t r z")
    row = sp.Matrix([[1, z, z**2, z**3]])
    basis = row.col_join(row.diff(z))
    matrix = basis.subs(z, u).col_join(basis.subs(z, v))
    same(matrix.det(), (u-v)**4)
    values = sp.Matrix([t*du, r, t*dv, r])
    coefficients = matrix.inv(method="DM") * values
    for error in matrix*coefficients - values:
        same(error, 0)

    # T stands for t^r. The formal expression for t*F' uses t*T'=r*T.
    # Dividing the residual by t gives order at least min(r,2r-1).
    T, w, dw = sp.symbols("T w dw")
    polynomial = (row*coefficients)[0]
    for node, derivative in ((u, du), (v, dv)):
        residual = t*derivative + r*T*w + t*T*dw - polynomial.subs(z, node+T*w)
        expected = (t*T*dw - T**2*w**2*polynomial.diff(z, 2).subs(z, node)/2
                    - T**3*w**3*coefficients[3])
        same(residual, expected)
    # Column orders for the three rows other than the two representatives.
    for orders, minimum in [((1, 1, 1, 1), 3), ((1, 2, 3, 1), 4)]:
        assert min(map(sum, combinations(orders, 3))) == minimum
    print("Hermite determinant and cancellation at both nodes verified. Row costs are 3r and 4r.")


def first_cubic():
    # An affine change with x-dependent coefficients preserves interpolation.
    A, b, c, ell, D, L, Dp, Lp, f = sp.symbols("A b c ell D L Dp Lp f")

    def cubic(y):
        return A*y**3 + b*y**2 + c*y + ell

    transformed = (cubic(D*f+L) - Lp - Dp*f)/D
    same(transformed, A*D**2*f**3 + D*(3*A*L+b)*f**2
         + (3*A*L**2+2*b*L+c-Dp/D)*f + (cubic(L)-Lp)/D)

    def divided(y, z):
        return sp.cancel((cubic(y) - cubic(z))/(y-z))

    i, j, k, l = sp.symbols("i j k l")
    same(divided(i, j)+divided(k, l)-divided(i, l)-divided(k, j), A*(i-k)*(j-l))
    same((divided(i, j)-divided(j, k))/(i-k) - A*(i+j+k), b)
    same(cubic(f)/f**2 - b - c/f - ell/f**2, A*f)
    print("Affine substitution, both divided differences and the singleton identity verified.")


def residues():
    r, mu, nu, u, v = sp.symbols("r mu nu u v")
    # At a pair root, retain the two independent excess orders in (11).
    pair, triple = r+mu, r+nu
    a0 = (pair+triple)/(u-v)**2
    b0 = pair/(u-v) - (2*u+v)*a0

    def residue(y):
        return a0*(y-2*u-3*v)/2 - 2*b0/3

    same(pair + 3*triple - 4*r, mu+3*nu)
    same(residue(u), (6*r+mu+5*nu)/(6*(u-v)))
    same(residue(v), (nu-mu)/(3*(u-v)))
    same(residue(u).subs({mu: 0, nu: 0}), r/(u-v))
    same(residue(v).subs({mu: 0, nu: 0}), 0)
    same(6*a0*(u-v)**2, 12*r + 6*mu + 6*nu)

    # On a clean singleton, the discarded terms in (29) are regular
    # after multiplication by f. The two residues use res(f'/f) = -h.
    h, y = sp.symbols("h y")
    fm, fg = h*y, -h
    a, mean = 2*(fm-fg)/3, (fm-4*fg)/6
    same(a, 2*h*(1+y)/3)
    same(mean, h*(4+y)/6)
    same(a/mean, 4*(1+y)/(4+y))
    same((a/mean)**2-4*(a/mean)+8, 8*(y**2+2*y+10)/(4+y)**2)
    print("Pair residues with excess, the residue of Omega and both singleton residues verified.")


def transformed_cubic():
    # Differentiate K = A*f/2 + T before expressing f in terms of K.
    A, b, c, ell, total, Ap, Tp, K = sp.symbols("A b c ell total Ap Tp K")
    T = -A*total/2 - 2*b/3
    S = A*total/2 + 5*T
    f = 2*(K-T)/A
    fp = A*f**3 + b*f**2 + c*f + ell
    lhs = A*(Ap*f/2 + A*fp/2 + Tp)
    V = 12*T**2 - 4*b*T + Ap + A*c
    W = -4*T**3 + 2*b*T**2 - (Ap+A*c)*T + A**2*ell/2 + A*Tp
    same(2*b-12*T, -3*S)
    same(lhs, 4*K**3 - 3*S*K**2 + V*K + W)

    # Keep the constant term arbitrary in the two-label elimination.
    S, V, W, X, Y = sp.symbols("S V W X Y")

    def derivative(Z):
        return (4*Z**3 - 3*S*Z**2 + V*Z + W)/A

    xp, yp = derivative(X), derivative(Y)
    same(A*xp - A*X*(xp-yp)/(X-Y) + X*Y*(4*(X+Y)-3*S), W)
    print("All four transformed coefficients and the elimination formula for W verified.")


def degree_counts():
    n, k, s = sp.symbols("n k s", nonnegative=True)
    e, d = 2*n-k, (n+2*k-s/2)/3
    H, v, delta = n-d, d+e, k+s/2
    same(10*n-6*d-4*e, s)
    same(4*n-2*e, 2*k)
    same(7*n-3*v, delta)
    same(3*d-(n-delta), 3*k)
    same(3*(d-20*delta), (n-61*delta)+3*k)

    # The leading derivative term cancels against n*F_i/x at infinity.
    det_upper = n + 2*n + 3*n + (n-2)
    same(4*d+3*e-det_upper, d-delta+2)

    # Use positive decay exponents in O(x^(-a)). Differentiation adds
    # one power. The leading H/x terms in (9) cancel in each difference.
    A, b = 2*H+2, H+2
    K = A-H
    same(K, b)
    W = A+K+1
    same(W, 3*H+5)
    same(3*K-W, 1)
    same(e-3*H, k-s/2)

    P = e+2*s - 3*K
    M = e+2*s - W
    same(P, k+3*s/2-6)
    same(M, k+3*s/2-5)
    for j in range(2, 6):
        q_star = j*n - (j-2)*(A+d) - (5-j)*K
        same(q_star, 2*d-H-6)
    N = 3*s + 2*d-H-6
    E = 2*s + 2*k
    same(N, 2*k+5*s/2-6)
    same(E/2+P, N)
    same(E/2+M, N+1)

    # The quartic in (23) and the count of distinct critical points
    # in (27) are bounded using 2*deg(xi) <= M.
    conic = 4*(N+1)
    same(conic, 8*k+10*s-20)
    same(20*delta-conic, 12*k+20)
    critical = M+P+8*(M/2)-2
    same(critical, 6*k+9*s-33)
    same(20*delta-critical, 14*k+s+33)

    # The residue inequalities in (41) give the final contradiction.
    assert 4*14 == 56 and 4*45+2 == 182 and 182 <= 3*61
    same(3*(12*e-56*d-61*s), 16*n-148*k-155*s)
    same(310*delta-(148*k+155*s), 162*k)
    assert 16*61 > 310
    same(61*delta-n, 3*(142*n-61*v))
    same(sp.Rational(7, 3)-sp.Rational(142, 61), sp.Rational(1, 183))
    print("Degree bounds (3)-(6), (20), (24), (27) and (41) verified. Coefficient decrease: 1/183.")


if __name__ == "__main__":
    splits_and_quartic()
    hermite()
    first_cubic()
    residues()
    transformed_cubic()
    degree_counts()
