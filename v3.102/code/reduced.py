"""Weighted degree check for the thirteen-coordinate model, GST v3.102.

Requires SymPy and model.py from GST v3.101.  Call reduced_model() to
obtain (symbols, equations), two tuples of ordinary SymPy expressions.
The checks use sparse polynomial arithmetic over ZZ and QQ.  Run with
assertions enabled.  The open conditions are retained throughout.
"""
import limit
from itertools import combinations
from math import prod

from sympy import Matrix, QQ
from sympy.polys.rings import ring

import model as m


# The free coordinates, in model.py order after the five eliminations.
NAMES = "a b f f0 h i i0 j j0 ell ell0 n o".split()
WEIGHTS = tuple(2 if name in ("f0", "j0") else 1 for name in NAMES)


def lifted():
    """Twenty coefficients in eighteen variables, with the extra pair s,z."""
    t, a, b, f, h, i, j, ell, n, o = (
        m.t, m.a, m.b, m.f, m.h, m.i, m.j, m.ell, m.n, m.o)
    A, B, F, G, H, I, J, K, L, N, O = (
        m.A, m.B, m.F, m.G, m.H, m.I, m.J, m.K, m.L, m.N, m.O)
    # The last two required slots use unused external parameters of m.R.
    s, z = m.Y, m.r
    P = 2*t + j + ell + f - a - 1 - 2*o
    Q = 2*t + h + i + f - b + 2 - 2*n
    S = (j + ell - f + a + 1)*t + s
    Z = (h + i - f + b)*t + z
    U = (J*L + A*F*K - G*O*P, H*I + B*F*G - K*N*Q,
         J*L - A*F*K - I*S, H*I - B*F*G - L*Z)
    old = m.model()
    # Reconstruct the two coupled endpoint and remainder tests.
    for p, divisor, mark, endpoint, k in (
            (U[0], O, 0, -old[4], 16), (U[1], N, 1, old[5], 14)):
        rem = old[k] + t*old[k+1]
        assert p.degree(t) <= 2 and m.at(p, mark) == endpoint
        assert p.rem(divisor) == rem
        # The scalar on the left is a unit on the open model.
        assert m.at(divisor, mark)*(p-rem) == divisor*(endpoint-m.at(rem, mark))
    # The coefficient of t^2 recovers the new constant uniquely.
    for p, divisor, slot, k in ((U[2], I, s, 10), (U[3], L, z, 12)):
        top = p.coeff_wrt(t, 2)
        assert top.diff(slot) == -1
        assert p - top*divisor == old[k] + t*old[k+1]
    return old[:4] + old[6:10] + [c for p in U for c in m.coefficients(p, 3)]


def eliminate():
    """Solve the five constant-pivot rows and return a reduction map."""
    names = "a b f f0 h h0 i i0 j j0 ell ell0 n n0 o o0 s z".split()
    R, *variables = ring(" ".join(names), QQ)
    target, *_ = ring(" ".join(NAMES), QQ)

    def convert(p):
        assert all(not e[0] and not any(e[19:]) for e in p)
        return R.from_dict({e[1:19]: c for e, c in p.items()})

    positions = [names.index(q) for q in NAMES]
    pivot = [variables[names.index(q)] for q in ("h0", "n0", "o0", "s", "z")]
    rows = lifted()
    indices = (3, 10, 13, 16, 19)
    block = [convert(rows[k]) for k in indices]
    M = Matrix([[p.diff(x).as_expr() for x in pivot] for p in block])
    assert M == Matrix([[1,1,-1,0,0], [0,0,-2,0,0], [1,-2,0,0,0],
                        [0,0,0,-1,0], [1,0,0,0,-1]])
    assert M.det() == -6
    rhs = [sum(int(c)*x for c,x in zip(r,pivot))-p
           for p,r in zip(block,M.tolist())]
    answer = [sum(QQ.convert(c)*p for c,p in zip(r,rhs))
              for r in M.inv().tolist()]
    assert all(all(p.degree(x) <= 0 for x in pivot) for p in answer)

    def reduce(p):
        out = convert(p)
        for x, q in zip(pivot, answer):
            out = out.compose(x, q)
        assert all(out.degree(x) <= 0 for x in pivot)
        return target.from_dict({tuple(e[j] for j in positions): c
                                 for e,c in out.items()})

    assert all(reduce(rows[k]) == 0 for k in indices)
    return target, [reduce(p) for k,p in enumerate(rows) if k not in indices], reduce


def reduced_model():
    """Exact SymPy data for differentiation, ordered as in the degree test."""
    R, rows, _ = eliminate()
    return tuple(R.symbols), tuple(p.as_expr() for p in rows)


def degree(p):
    return max(sum(w*e for w,e in zip(WEIGHTS,mon)) for mon in p)


def slopes(reduce):
    """Verify the two formulas of weight five before imposing any divisions.

    The endpoint identities use the lifted equations.  In the sparse
    expansion below U[0],U[1],U[2],U[3] denote their left sides.  The
    denominator tests involve only nonzero split values.
    """
    t, a, b, f, h, i, j, ell, n, o = (
        m.t, m.a, m.b, m.f, m.h, m.i, m.j, m.ell, m.n, m.o)
    A, B, F, G, H, I, J, K, L, N, O = (
        m.A, m.B, m.F, m.G, m.H, m.I, m.J, m.K, m.L, m.N, m.O)
    s, z = m.Y, m.r
    P = 2*t + j + ell + f - a - 1 - 2*o
    Q = 2*t + h + i + f - b + 2 - 2*n
    S = (j + ell - f + a + 1)*t + s
    Z = (h + i - f + b)*t + z
    U = (J*L+A*F*K-G*O*P, H*I+B*F*G-K*N*Q,
         J*L-A*F*K-I*S, H*I-B*F*G-L*Z)
    lam = h-j-1+n-o
    E = H*K*N-G*J*O-lam*I*L
    Yg, Xk = B*F*K*N-I*J*O, A*F*G*O-H*L*N
    Rg, Rk = lam*I**2-K*N*Z, -G*O*S-lam*L**2
    assert G*Yg-L*Rg == I*E-K*N*U[3]
    assert K*Xk-I*Rk == -L*E-G*O*U[2]
    def at0(p):
        return m.at(p,0)
    def at1(p):
        return m.at(p,1)
    H0,I0,L0,N0 = map(at0,(H,I,L,N))
    J1,I1,L1,O1 = map(at1,(J,I,L,O))
    Q0,P1 = at0(Q),at1(P)
    assert H0**2-lam*L0*Q0 == (H0*at0(U[1])+Q0*at0(E)).exquo(I0)
    assert J1**2+lam*I1*P1 == (J1*at1(U[0])-P1*at1(E)).exquo(L1)
    d0,d1 = at0(B*F),at1(A*F)
    # Both Yg(0) and Xk(1) vanish on the model by the fixed splits.
    assert I0*(Q0*at0(J*O)-d0*H0) == -Q0*at0(Yg)-d0*at0(U[1])
    assert L1*(P1*at1(H*N)-d1*J1) == -P1*at1(Xk)-d1*at1(U[0])
    c0,c1 = -I0-i,L1-at1(L.diff(t))
    T0 = -Q0*n-2*N0-h*I0
    T1 = P1*at1(O.diff(t))+2*O1-at1(J.diff(t))*L1
    assert d0-H0*c0-T0 == at0(U[1].diff(t)+U[1])
    assert d1-J1*c1-T1 == at1(U[0].diff(t)-U[0])
    Dg = lam*L0*Q0*c0**2 + 2*H0*c0*T0 + T0**2
    Dk = -lam*I1*P1*c1**2 + 2*J1*c1*T1 + T1**2
    assert Dg-(H0*c0+T0)**2 == (lam*L0*Q0-H0**2)*c0**2
    assert Dk-(J1*c1+T1)**2 == (-lam*I1*P1-J1**2)*c1**2
    Ng = L0*Q0*Rg.coeff_wrt(t,2)
    Nk = I1*P1*Rk.compose(t,t+1).coeff_wrt(t,2)
    return [reduce(p) for p in (Ng,Dg,Nk,Dk)]


def main():
    R, rows, reduce = eliminate()
    assert len(R.symbols) == 13 and len(rows) == 15
    print("Two endpoint/remainder identities and two quotient identities verified.")
    print("Constant pivot determinant -6. Variables eliminated: h0 n0 o0 s z.")
    print("Free variables:", *NAMES)
    print("Weights:", *WEIGHTS)
    degrees = [degree(p) for p in rows]
    counts = [len(p) for p in rows]
    assert degrees == [4,4,3,4,4,5,4,3,3,3,3,3,3,3,3]
    assert counts == [421,416,95,42,205,144,197,2,57,165,131,14,22,63,64]
    print("Weighted degrees:", *degrees)
    print("Nonzero terms:", *counts)
    B, F, K, N, I, J, O = m.B, m.F, m.K, m.N, m.I, m.J, m.O
    A, H, L, G, t = m.A, m.H, m.L, m.G, m.t
    old_slopes = [m.at(H*(B*F*K*N-I*J*O).diff(t),0), m.at(B*F*J*O,0),
              m.at(J*(A*F*G*O-H*L*N).diff(t),1), m.at(A*F*H*N,1)]
    D = m.n-m.o
    pencil = [m.f-m.a-m.h-m.ell-D, m.f-m.b-1-m.i-m.j+D]
    assert [degree(reduce(p)) for p in old_slopes+pencil] == [7,7,7,7,1,1]
    assert [degree(p) for p in slopes(reduce)] == [5,5,5,5]
    print("Slopes g and q: 7 7 7 7 reduced to 5 5 5 5. Pencil coordinates: 1 1.")
    curves = list(combinations(degrees,12))
    points = list(combinations(degrees,13))
    d = max(map(prod,curves))
    e = max(map(prod,points))
    cover = prod(WEIGHTS)
    # By GST v3.101 (28), some weight-one coordinate has nonzero
    # derivative on a relevant curve. Omit that column of the Jacobian.
    minor = max(map(sum,curves)) - (sum(WEIGHTS)-1)
    assert (len(curves),len(points)) == (455,105)
    assert d == 5*4**5*3**6 and e == 3*d and cover == 4
    assert minor == 29 and d % cover == 0
    base = d//cover
    assert (base,3*base,5*base,minor*base,4*base) == (
        933120, 2799360, 4665600, 27060480, 3732480)
    print("455 curve products and 105 point products. Maxima:", d, e)
    print("Cover degree:", cover, "Weighted minor bound:", minor)
    print("Pencil:",base,"Taylor cutoff:",3*base,"Finite marks:",5*base)
    print("Using a plain minor only:",minor*base,"Exceptional bases at most:",4*base)


if __name__ == "__main__":
    main()
