"""Exact degree and coefficient bounds for the open degree-nine model.

Use the affine variable t first in lexicographic order. The last four
indeterminates are external parameters. Y is the chosen value, r is
the projection base R, and T is the linear form with parameter H_aux
(the Greek letter xi in GST v3.99). Capital B below is
the factor t-b. All arithmetic is in a sparse polynomial ring over ZZ.
"""
import limit
from sympy import ZZ
from sympy.polys.rings import ring


R, t, a, b, f, f0, h, h0, i, i0, j, j0, ell, ell0, n, n0, o, o0, Y, r, T, H_aux = ring(
    "t a b f f0 h h0 i i0 j j0 ell ell0 n n0 o o0 Y r T H_aux", ZZ, order="lex")
A, B, G, K = t-a, t-b, t, t-1
F, H, I, J, L, N, O = (t*t + u*t + v for u, v in (
    (f, f0), (h, h0), (i, i0), (j, j0), (ell, ell0), (n, n0), (o, o0)))


def at(p, point):
    return p.compose(t, point)


def coefficients(p, size):
    assert p.degree(t) < size
    values = [p.coeff_wrt(t, k) for k in range(size)]
    assert sum(c*t**k for k, c in enumerate(values)) == p
    return values


def model():
    # Pairwise coprimality and lambda != 0 are open conditions.
    # They do not add scalar equations to the model.
    raw = H*K*N - G*J*O
    lam = h - j - 1 + n - o
    assert raw.degree(t) == 4 and raw.coeff_wrt(t, 4) == lam
    eq = coefficients(raw-lam*I*L, 4)
    eq += [at(A*F-J*L, 0), at(B*F+H*I, 1)]

    # GST v3.96 (14). Only GK is tested by evaluation at its roots.
    gk = A*I*O + B*L*N
    eq += [at(gk, 0), at(gk, 1)]
    for divisor, p in ((F, A*I*O-B*L*N), (I, J*L-A*F*K),
                       (L, H*I-B*F*G), (N, H*I+B*F*G), (O, J*L+A*F*K)):
        assert divisor.degree(t) == 2 and divisor.coeff_wrt(t, 2) == 1
        q, rem = p.div(divisor)
        assert q*divisor + rem == p
        eq += coefficients(rem, 2)
    assert len(eq) == 18 and all(eq)
    assert all(p.degree(Y) == p.degree(r) == p.degree(T) == p.degree(H_aux) == 0 for p in eq)
    assert all(max(p.degree(v) for p in eq) > 0 for v in R.gens[1:-4])
    return eq


def auxiliary():
    z, w = A*B*F*H*K*N, A*B*F*G*J*O
    x, y = w-B*H*J*L*N, z-A*H*I*J*O
    yg, wg = at(y.diff(t), 0), at(w.diff(t), 0)
    xk, zk = at(x.diff(t), 1), at(z.diff(t), 1)
    assert wg == at(A*B*F*J*O, 0) and zk == at(A*B*F*H*N, 1)
    D = n-o
    gates = [(2*D-1)*at(I*J, 1) - (b-a-2*D+1)*at(H*O, 1),
             (a-1)*at(H*O, a) - (a-2*D)*at(J*N, a)]
    return [yg, wg, xk, zk], gates


def bounds(name, polys):
    # Group the coefficients by exponent tuples. No squaring is needed.
    assert len(polys) <= 32 and all(p and p.degree(t) == 0 for p in polys)
    deg = max(sum(exp[1:-4]) for p in polys for exp in p)
    norm = max(sum(abs(int(c)) for c in p.values()) for p in polys)
    base = max(p.degree(r) for p in polys)
    value = max(p.degree(Y) for p in polys)
    print(f"{name}: {len(polys)} polynomials, degree {deg}, l1 norm {norm}, "
          f"base degree {base}, value degree {value} (maxima).")
    assert deg <= 5 and base <= 20 and value <= 5
    if name in ("Model", "After eliminating a", "After eliminating a and i"):
        assert deg <= 4 and base <= 4 and value <= 1 and max(p.degree(a) for p in polys)<=1
    return norm


def main():
    eq = model()
    tangents, gates = auxiliary()
    print("16 coefficient variables. Split scalar eliminated. Six divisibility tests checked.")
    assert bounds("Model", eq) <= 2**15
    assert bounds("Tangent numerators and denominators", tangents) <= 2**15
    assert bounds("G conditions", gates) <= 2**15
    sub = Y - r*i - r**2*i0 - r**3*ell - r**4*ell0
    projected = [p.compose(a, sub) for p in eq]
    assert all(p.degree(a) == 0 for p in projected)
    assert bounds("After eliminating a", projected) < 2**18

    # Retain T, so four choices of xi recover the four coordinates
    # i, i0, ell, ell0 by cubic interpolation.
    rest = H_aux*i0 + H_aux**2*ell + H_aux**3*ell0
    reduced = [p.compose(i, T-rest) for p in projected]
    assert all(p.degree(a) == p.degree(i) == 0 for p in reduced)
    assert all(p.compose(T, i+rest) == q for p, q in zip(reduced, projected))
    assert bounds("After eliminating a and i", reduced) < 2**26
    deg_t = max(p.degree(T) for p in reduced)
    deg_xi = max(p.degree(H_aux) for p in reduced)
    assert max(sum(exp[1:-4])+exp[-2] for p in reduced for exp in p) <= 4
    assert deg_t <= 4 and deg_xi <= 12
    assert sum(any(p.degree(v) for p in reduced) for v in R.gens[1:-4]) == 14
    print(f"14 variables remain. T degree {deg_t}, xi degree {deg_xi} (maxima).")


if __name__ == "__main__":
    main()
