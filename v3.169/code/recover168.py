"""Exact reconstruction for rational records in the 18 cubic omissions.

Call recover(profile, records), where records maps split names to coefficient
triples (constant, linear, quadratic) over QQ. Choose the source chart with
all six records finite. Returns lists of tuples of SymPy expressions in t.
The entry at the last label outside u is set to zero. Homogenize to degree 9.
"""
import limit
from csv import DictReader
from functools import reduce
from itertools import combinations
from math import prod
import sympy as S
from lifts168 import LABELS, points, results

t = S.Symbol("t")


def rational(f):
    return S.Poly(f, t, domain=S.QQ)


def row_data(profile):
    with (results / "lifts168.tsv").open(encoding="ascii", newline="") as f:
        matches = [r for r in DictReader(f, delimiter="\t") if r["profile"] == profile]
    if len(matches) != 1:
        raise ValueError("Expected one of the 18 profiles in lifts168.tsv")
    return matches[0]


def equations(w):
    """Two independent functionals killing w."""
    k = next(i for i in range(3) if w[i])
    return [[w[k]*(i == j)-w[j]*(i == k) for i in range(3)]
            for j in range(3) if j != k]


def dot(v, w):
    return sum(a*b for a, b in zip(v, w, strict=True))


def span(polys, n):
    return S.Matrix([[f.nth(k) for k in range(n+1)] for f in polys]).rank()


def divisor(polys, n):
    """Return the monic finite gcd and the common order at infinity."""
    m = max(f.degree() for f in polys)
    if m == -S.oo:
        raise ValueError("All entries vanish")
    return reduce(S.Poly.gcd, polys).monic(), n-int(m)


def sextic(row, D):
    rows = []
    for e, d in D.items():
        w = points(e, row["u"])[:3]
        powers = [rational(t**k).rem(d) for k in range(7)]
        for v in equations(w):
            for j in range(2):
                rows.append([a*f.nth(j) for a in v for f in powers])
    M = S.Matrix(rows)
    assert M.shape == (24, 21)
    basis = M.nullspace()
    if len(basis) != 1:
        return None
    q = [rational(sum(basis[0][7*i+k]*t**k for k in range(7))) for i in range(3)]
    if divisor(q, 6) != (rational(1), 0) or span(q, 6) != 3:
        return None
    return q


def height(row, e, q):
    w = points(e, row["u"])
    k = next(i for i in range(3) if w[i])
    return q[k]*S.Rational(w[3], w[k])


def fiber(row, q):
    w = points(row["a"], row["u"])[:3]
    return divisor([dot(v, q) for v in equations(w)], 6)


def pencil(row, D, q):
    group = set(row["matched"].split(","))
    U = prod(D[e] for e in group)
    h = dot(list(map(S.Rational, row["height_xyz"].split(","))), q)
    f, g = [e for e in D if e not in group]
    W = D[f]*D[g]
    # Interpolate the two cubics of (38) for L=1,t. Inversions are
    # polynomial inversions in the full quotient rings, even at double roots.
    terms = []
    for e, other in [(f, g), (g, f)]:
        C = (height(row, e, q)-h)*D[other]
        terms.append(C.invert(D[e])*D[other])
    C = (sum(terms)*U).rem(W)
    lifts = []
    for L in (rational(1), rational(t)):
        R = (L*C).rem(W)
        H = R*h+L*U
        assert R.degree() <= 3 and H.degree() <= 9
        assert all((H-R*height(row, e, q)).rem(D[e]).is_zero for e in D)
        lifts.append((R, H))
    return lifts


def determinant(lifts):
    (R, H), (S0, J) = lifts
    return R*J-S0*H


def invert_frame(u, q, R, H):
    r, s, k = sorted(set("12345")-set(u))
    i, j = u
    X, Y, Z = (R*f for f in q)
    values = {r: X, s: Y, k: 0*X, i: (H+Z)*S.Rational(1, 2),
              j: (H-Z)*S.Rational(1, 2)}
    return [values[str(i)] for i in range(1, 6)]


def verified(row, F, D, x):
    if len({f.as_expr() for f in F}) != 5 or span(F, 9) != 4:
        return False
    h, inf = divisor(F, 9)
    if h.degree() or inf:
        return False
    for e, weight in zip(LABELS, row["profile"], strict=True):
        same = [F[i]-F[j] for i, j in combinations(range(5), 2)
                if (str(i+1) in e) == (str(j+1) in e)]
        h, inf = divisor(same, 9)
        if h.degree()+inf != int(weight):
            return False
        if e in D and h.as_expr() != D[e].as_expr():
            return False
        if e == row["a"]:
            if x is S.oo:
                if inf != 1:
                    return False
            elif h.eval(x) != 0:
                return False
    return True


def candidates(row, q, lifts, roots):
    for x in roots:
        field = S.QQ if x is S.oo or x.is_Rational else S.QQ.algebraic_field(x)

        def convert(f):
            return S.Poly(f.as_expr(), t, domain=field)

        def at(f):
            return f.nth(9) if x is S.oo else convert(f).eval(x)

        h = height(row, row["a"], q)
        a, b = [at(H-R*h) for R, H in lifts]
        assert a != 0 or b != 0
        R, H = [convert(f).mul_ground(b)-convert(g).mul_ground(a)
                for f, g in zip(*lifts)]
        yield x, invert_frame(row["u"], list(map(convert, q)), R, H)


def recover(profile, records):
    row = row_data(profile)
    if set(records) != set(row["observed"].split(",")):
        raise ValueError("Incorrect set of observed splits")
    D = {}
    for e, coeffs in records.items():
        if len(coeffs) != 3 or not coeffs[2] or not all(
                isinstance(c, (int, S.Rational)) for c in coeffs):
            raise ValueError("Use three exact rational coefficients, last nonzero")
        D[e] = rational(sum(c*t**k for k, c in enumerate(coeffs))).monic()
    if any(f.gcd(g).degree() for f, g in combinations(D.values(), 2)):
        return []
    q = sextic(row, D)
    if q is None:
        return []
    d, inf = fiber(row, q)
    if d.degree()+inf != 2 or inf > 1 or d.gcd(d.diff()).degree():
        return []
    lifts = pencil(row, D, q)
    det = determinant(lifts)
    if det.is_zero:
        return []
    assert det.monic() == prod(D.values())
    roots = list(S.roots(d, t)) + [S.oo]*inf
    assert len(roots) == 2
    return [tuple(f.as_expr() for f in F) for x, F in candidates(row, q, lifts, roots)
            if verified(row, F, D, x)]


def controls():
    # A double cover of a rational cubic. The first record has a double
    # root, the sextic exists and the determinant test rejects both lifts.
    profile = "100000222132212"
    row = row_data(profile)
    marks = [S.Rational(v) for v in ("1/2", "2/3", "1", "7/10", "7/9", "5/6")]
    records = {e: (marks[0]-s, 0, 1)
               for e, s in zip(row["observed"].split(","), marks, strict=True)}
    D = {e: rational(t*t+c) for e, (c, _, _) in records.items()}
    q = sextic(row, D)
    assert q and D["13"] == rational(t**2)
    assert fiber(row, q) == (rational(t*t+S.Rational(1, 2)), 0)
    assert determinant(pencil(row, D, q)).is_zero
    assert recover(profile, records) == []
    print("Rational control: double record, unique sextic, irreducible D7, zero determinant.")
    # Separate algebra controls, unrelated to admissibility of a profile.
    # Test coefficient extensions, inversion of the coordinate frame and
    # projective evaluation at infinity with an artificial pair of lifts.
    q0 = [rational(f) for f in (t**6+1, t**2+1, t**4)]
    lifts = [(rational(1), rational(t)), (rational(t**3), rational(t**9+1))]
    for x, F in candidates(row, q0, lifts, [S.I, -S.I, S.Integer(2), S.oo]):
        u = row["u"]
        i, j = [int(v)-1 for v in u]
        r, s, k = sorted(set(range(5))-{i, j})
        assert F[k].is_zero
        X, Y, Z, H = F[r], F[s], F[i]-F[j], F[i]+F[j]
        assert H.nth(9) == 0 if x is S.oo else H.eval(x) == 0
        assert (X*q0[1]-Y*q0[0]).is_zero and (X*q0[2]-Z*q0[0]).is_zero
        assert not verified(row, F, D, x)
    print("Auxiliary controls: rational, quadratic and infinite points. No existence claim.")


if __name__ == "__main__":
    controls()
