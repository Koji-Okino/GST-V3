from rebuild import ROOT  # Set the address-space limit before importing SymPy.
from itertools import combinations
import sympy as sp

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def check(lhs, rhs):
    assert sp.cancel(lhs - rhs) == 0, (lhs, rhs)


def leading(k, i, j):
    """Evaluate U and the cubic part of W on a scaled five-tuple."""
    total = sum(k)
    u = total**3 - 6*total*sum(x**2 for x in k) + 8*sum(x**3 for x in k)
    w = k[i]*k[j]*(4*(k[i] + k[j]) - 3*total)
    return u, w, 66*w - 7*u


def pair():
    # The two values are 1 and 0. Their internal orders are a and b.
    a, b = sp.symbols("a b")
    alpha, beta = a + b, a - 2*(a + b)
    values = (1, 1, 0, 0, 0)
    k = [alpha*(v - sum(values))/2 - 2*beta/3 for v in values]
    u, w, defect = leading(k, 0, 2)
    check(u, 2*(a-b)**2*(2*a+7*b)/9)
    check(w, -(a-b)*(a+5*b)*(2*a-5*b)/27)
    check(defect, -4*(a-2*b)*(a-b)*(2*a+9*b))
    check(defect.subs({a: 2, b: 1}), 0)
    check(alpha*sum((v-z)**2 for v, z in combinations(values, 2)), 6*(a+b))
    print("Pair split: cubic coefficients, order pair (2,1) and residue verified.")


def singleton():
    # The dominant direction (4,1,1,1,1) is excluded before using y.
    check(leading([4, 1, 1, 1, 1], 0, 1)[2], -1728)
    y = sp.Symbol("y")
    # Multiplication by 6tf/h gives the following limiting values.
    a, z = 4*(y+1), y+4
    u, w, defect = leading([a, z, z, z, z], 0, 1)
    check(u, 96*(y+1)*(y**2+2*y+10))
    check(w, -16*(y+1)*(y+4)*(y+7))
    quad = 2*y**2 + 15*y + 42
    check(defect, -864*(y+1)*quad)
    # Keep the factor y+1. No division by U is used.
    check(8*quad, (4*y+15)**2 + 111)
    assert 4*(-1) >= -15
    print("Singleton: dominant direction excluded, (y+1)(2y^2+15y+42) verified.")


def other_collisions():
    z = sp.Symbol("z")
    # Distinct values 0,z,1. Scale the residues of K by 6/res(A).
    for triple in (True, False):
        values = (0, 0, 0, z, 1) if triple else (0, 0, z, z, 1)
        k = [3*(v-sum(values))+4*(1+z) for v in values]
        u, w, defect = leading(k, 3, 4)
        omega = sum((v-t)**2 for v, t in combinations(values, 2))/z
        if triple:
            check(u, 24*(z+1)*(4*z**2-z+4))
            check(w, -4*(z+1)*(z+4)*(4*z+1))
            check(defect, -864*(z+1)*(z+2)*(2*z+1))
            check(omega, 4*(z+1/z)-2)
            roots = (-1, -2, -sp.Rational(1, 2))
            assert min(omega.subs(z, t) for t in roots) == -12
        else:
            factor = (z-2)*(z+1)*(2*z-1)
            check(u, 48*factor)
            check(w, -8*factor)
            check(defect, -864*factor)
            check(omega, 2*(3*z**2-2*z+2)/z)
            # The second repeated order divided by the first is z-1.
            check(defect.subs(z, 2), 0)
            check(omega.subs(z, 2), 10)
    print("Off the splits: both residue tuples, order pair (1,1) and bounds verified.")


def degrees():
    # The two exceptional orders above supply the missing unit of
    # vanishing for R | 66M-7P. In all other cases the pole bound suffices.
    m, r, n, g, s = sp.symbols("m r n g s")
    check(r + 2*m - 3 - m, (r-1)+(m-2))
    check(2*m - 3 - m, m-3)
    d = n - 2*g - s/2
    e = 2*n + g - d
    check(10*n-6*d-4*e, s)
    check(2*(15*d+4*s-12*e), 6*(n-22*g)-19*s)
    print("Degree count: 12e <= 15d+4s implies 6(n-22g) >= 19s.")


if __name__ == "__main__":
    pair()
    singleton()
    other_collisions()
    degrees()
