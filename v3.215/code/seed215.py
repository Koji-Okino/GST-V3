"""Exact polynomial certificates for the mass-derivative generators.

Use Python 3.12 and SymPy 1.14.0. The symbols p and m stay indeterminate.
The formal coefficient checks precede substitution into the truncated ring.
Words act from left to right. No sampling, floating point or modular arithmetic.
"""
from pathlib import Path
from runpy import run_path

run_path(str(Path(__file__).resolve().with_name("limit.py")))

import sympy as s

if not __debug__:
    raise RuntimeError("Run without -O or -OO.")

u, b, C, H, m, p = s.symbols("u b C H m p")
# C and H stand for the pair C_m, H_m, including the factor z^m.
# d = X-Y, u = X+Y, b = d^2, z = XY. A factor d^r is implicit,
# where r is the parity of the current offset j.


def action(f, j, letter):
    """One operation at offset j = 2m + step, with step an integer."""
    r = int((j - 2*m).expand()) % 2
    w = 5 + j
    a = s.diff(f, u) + 2*u*s.diff(f, b) + C*s.diff(f, H)
    if letter == "L":
        g = a - w*f
        return s.expand(g if r == 0 else u*f + b*g)
    if letter == "F":
        return s.expand((2 + 4*u - 2*b)*f)
    assert letter == "T"
    ec = 2*m*C + 2*p*(u*C-H)
    eh = 2*m*H + (2*p*b-(2*(p-m)+1)*u)*C + (2*(p-m)+2-2*p*u)*H
    e = u*s.diff(f, u) + 2*b*s.diff(f, b) + ec*s.diff(f, C) + eh*s.diff(f, H)
    return s.expand((2*w + 4*r + (6*w-16*p)*b - 12*r*u)*f - 12*b*a + 4*e)


def word(f, step, letters):
    j = 2*m + step
    for letter in letters:
        f = action(f, j, letter)
        j += 1 if letter == "L" else 2
    return f


def basis(level):
    return [symbol*u**(k-i)*b**i
            for k in range(level+1) for i in range(k+1) for symbol in (C, H)]


def coordinates(polys, level):
    gens = (u, b, C, H)
    rows = [s.Poly(f, *gens).monoms()[0] for f in basis(level)]
    entries = [s.Poly(f, *gens).as_dict() for f in polys]
    assert all(set(col) <= set(rows) for col in entries)
    return s.Matrix([[col.get(key, 0) for col in entries] for key in rows])


def det(matrix):
    # Exact determinant over the inferred polynomial ring.
    return matrix.to_DM().det().as_expr()


def at_zero(letters):
    return word(C+5*H, 0, letters).subs(m, 0)


def pure():
    # The leading z^0 layer has C_0=1, H_0=u, b=u^2.
    polys = [s.expand(at_zero(q).subs({b: u**2, C: 1, H: u}))
             for q in ("LL", "T", "F")]
    for f in polys:
        assert s.degree(f, u) <= 3 and s.expand(f.coeff(u, 1) - 7*f.coeff(u, 0)) == 0
    matrix = s.Matrix([[f.coeff(u, i) for f in polys] for i in (0, 2, 3)])
    assert s.expand(det(matrix) - 3200*(4*p+5)) == 0
    print("Pure layer at offset 2: 3200*(4*p+5)")


def advance(c, h, length):
    # Omit the same scalar length/(4p^2) in both output columns.
    return p*(h-u*c), p*(u*h-b*c) - length*(h-u*c)


def start():
    words = ("LLLL", "TLL", "FLL", "LLT", "TT", "FT", "LLF")
    data = coordinates([at_zero(q) for q in words], 2)
    rows = [0, 1, 3, 4, 5, 7, 9]
    cols = list(range(7))
    minor = data[rows, cols]
    expected = 154893312000000*(p+1)*(4*p+5)**2*(4*p+11)
    assert s.expand(det(minor)-expected) == 0
    print("Offset 4 pivot: 154893312000000*(p+1)*(4*p+5)^2*(4*p+11)")
    c1, h1 = advance(C, H, p)
    c2, h2 = advance(c1, h1, p-1)
    # A zero bordered determinant enforces the missing row of a solve
    # with the invertible 7-by-7 minor. Check every remaining row twice.
    both = data.row_join(coordinates([c2, h2], 2))
    tests = 0
    for i in range(12):
        if i not in rows:
            for k in (7, 8):
                assert det(both[rows+[i], cols+[k]]) == 0
                tests += 1
    assert tests == 10
    print("Offset 4 bordered minors: 10 zero")


def propagate():
    # For m=2 the bracket is odd for every integer p.
    columns = [word(f, 0, q).subs(m, 2) for f in basis(0) for q in ("LL", "T", "F")]
    d6 = det(coordinates(columns, 1))
    assert s.expand(d6 - 41472*(36*p**2-792*p-2035)) == 0
    print("Offset 6: 41472*(36*p^2-792*p-2035)")
    # At offset 2m+2 the six inputs generate all twelve formal outputs.
    columns = [word(f, 2, q) for f in basis(1) for q in ("LL", "T")]
    d12 = det(coordinates(columns, 2))
    positive = s.Poly(-d12, m, p, domain=s.ZZ)
    factor = s.Poly(256*(2*m+7)**6*(6*m+7)*(2*m+4*p+11), m, p, domain=s.ZZ)
    q = positive.exquo(factor)
    assert q.total_degree() == 6 and q.nth(0, 0) == 5791401
    assert all(a > 0 for a in q.coeffs())
    print("12-by-12 determinant: -256*(2*m+7)^6*(6*m+7)*(2*m+4*p+11)*R")
    print("R positive coefficients", len(q.coeffs()), "constant", q.nth(0, 0))
    print("R =", q.as_expr())


def layer():
    # Outputs on z^m*u^n modulo z^(m+1); ordered rows n,n+1,n+2.
    n, t = s.symbols("n t")
    w = n+t
    matrix = s.Matrix([
        [n*n, 2*w + 8*m + 4*n, 2],
        [-(2*w+1)*n-w, -12*n, 4],
        [w*(w+1), 6*w-16*p, -2],
    ])
    positive = (4*m*t**2 + 2*m*t + 16*n**2*p
                + n*(4*m*t + 8*p*t + 8*p + 4*t**2) + 4*p*t + t**2*(t-1))
    assert s.expand(det(matrix)-8*positive) == 0
    print("Layer determinant verified for symbolic m,n,p,t with w=n+t")


if __name__ == "__main__":
    pure()
    start()
    propagate()
    layer()
    print("PASS")
