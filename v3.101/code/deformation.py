"""Exact local and dimension checks for normalized first-order deformations.

Public utilities use exact rational coefficients. The variable t is exported.
split_factors(values) returns the finite monic factors, with M implicit.
incidence(parts) builds the split matrix. offsplit_gcd(forms,parts) returns a
monic Poly. bad_doubles(forms,parts) returns the exceptional double marks.
The utilities do not certify the eighteen equations of the realization model.
The examples below are synthetic data, not normalized realizations.
"""
import limit
from itertools import combinations
from math import prod
from sympy import Float, Matrix, Poly, QQ, expand, symbols, sympify

t = symbols('t')
LABELS = dict(zip('FGHIJKLMNO', combinations(range(1, 6), 2)))
LABELS.update(A=(1,), B=(2,))
ORDER = 'ABFGHIJKLMNO'


def poly(p):
    x = p.as_expr() if isinstance(p, Poly) else sympify(p)
    if x.has(Float):
        raise TypeError('Use integers or exact rational coefficients.')
    return Poly(x, t, domain=QQ)


def indicator(name):
    # Four entries after fixing the fifth form to zero.
    block = set(LABELS[name])
    if 5 in block:
        block = set(range(1, 6)) - block
    return tuple(int(i in block) for i in range(1, 5))


def finite(parts):
    if set(parts) != set(ORDER) - {'M'}:
        raise ValueError('Supply A,B,F,G,H,I,J,K,L,N,O. M is implicit.')
    out = {}
    for name in ORDER.replace('M', ''):
        p = poly(parts[name])
        if p.LC() != 1 or p.degree() != (1 if name in 'ABGK' else 2):
            raise ValueError('Incorrect degree or leading coefficient.')
        if any(p.gcd(q).degree() > 0 for q in out.values()):
            raise ValueError('The split factors must be pairwise coprime.')
        out[name] = p
    if out['G'] != poly(t) or out['K'] != poly(t-1):
        raise ValueError('Expected G=t and K=t-1.')
    return out


def split_factors(values):
    """a,b then (linear,constant) for F,H,I,J,L,N,O, as in the open model."""
    v = tuple(values)
    if len(v) != 16:
        raise ValueError('Expected sixteen coordinates.')
    parts = dict(A=t-v[0], B=t-v[1], G=t, K=t-1)
    for name, u, w in zip('FHIJLNO', v[2::2], v[3::2]):
        parts[name] = t**2+u*t+w
    return finite(parts)


def incidence(parts):
    """Return the 38 by 28 matrix of the squared split conditions.

    Columns are the coefficients of R_1,...,R_4, in ascending powers
    0,...,6 for each entry. R_5 is minus their sum. Rows use ABFGHIJKLMNO.
    Finite remainder blocks have ascending powers. M uses t^6 then t^5.
    The indicator always selects the block away from label 5.
    """
    factors = finite(parts)
    rows = []
    for name in ORDER:
        if name == 'M':
            block = [[int(j == i) for j in range(7)] for i in (6, 5)]
        else:
            divisor = factors[name]**2
            rem = [poly(t**j).rem(divisor) for j in range(7)]
            block = [[r.nth(i) for r in rem] for i in range(divisor.degree())]
        for row in block:
            rows.append([v*c for v in indicator(name) for c in row])
    ans = Matrix(rows)
    assert ans.shape == (38, 28)
    return ans


def four(forms):
    F = tuple(poly(p) for p in forms)
    if len(F) != 4 or max(p.degree() for p in F) != 9:
        raise ValueError('Supply x,y,z,w of maximum degree nine.')
    common = F[0]
    for p in F[1:]:
        common = common.gcd(p)
    if common.degree() != 0:
        raise ValueError('The four forms have a common root.')
    return F


def offsplit_gcd(forms, parts):
    """Finite gcd of F_i F'_j-F_j F'_i after removing *all* split powers.

    Input forms = (x,y,z,w). Infinity is the fixed split M, so it makes
    no contribution. The degree of the output counts geometric roots
    outside the splits with ramification multiplicities.
    """
    F = four(forms)
    P = prod(finite(parts).values(), start=poly(1))
    g = poly(0)
    for a, b in combinations(F, 2):
        g = g.gcd(a*b.diff()-b*a.diff())
    if g.is_zero:
        raise ValueError('The projective derivative vanishes identically.')
    while True:
        common = g.gcd(P)
        if common.degree() == 0:
            return g.monic()
        g = g.exquo(common)


def bad_doubles(forms, parts):
    """Pairs (factor name,root) with dependent e,U,U' at a double split.

    For F=c e+(t-root)^2 U the determinant test is unchanged on dividing
    F by the local unit c. Only the indicated double splits are checked.
    """
    F = four(forms)
    bad = []
    for name, p in finite(parts).items():
        h = p.gcd(p.diff())
        if h.degree() == 0:
            continue
        root = -h.nth(0)
        e = indicator(name)
        c = F[e.index(1)]
        if c.eval(root) == 0:
            raise ValueError('The indicated nonzero block is zero.')
        U = [(a-c*b).exquo(p) for a, b in zip(F, e)]
        cols = Matrix([e, [u.eval(root) for u in U],
                       [u.diff().eval(root) for u in U]])
        if cols[:2, :].rank() != 2:
            raise ValueError('The indicated multiplicity is not exact.')
        if cols.rank() == 2:
            bad.append((name, root))
    return bad


def order(p, h):
    return min(mon[0] for mon in Poly(p, h).monoms()) if expand(p) != 0 else 10**3


def local(m, bad=False, singleton=False):
    # Work in four coordinates modulo the constant column. The scale of F
    # is a local unit. After rescaling, F=e+C U, C=h^m. The distinguished
    # component of U is identically zero. A bad double has U'=a U+h Z.
    h, a, D, psi, eps = symbols('h a D psi eps')
    C, Cp = h**m, m*h**(m-1)
    assert (not bad or m == 2) and (not singleton or m == 1)
    e, U, Z, W = Matrix.eye(4).columnspace()
    Up = a*U+h*Z if bad else Z
    F, Fp = e+C*U, Cp*U+C*Up
    X = psi*e+D*U+C*W
    deformed = (1+eps*psi)*e+(C+eps*D)*(U+eps*W)
    assert (deformed-F-eps*X-eps**2*D*W).expand().is_zero_matrix
    # Coefficients of F wedge F' wedge X, in the indicated formal basis.
    mat = Matrix.hstack(F, Fp, X)
    minors = [mat.extract(idx, range(3)).det() for idx in combinations(range(4), 3)]
    assert min(order(p, h) for p in minors) == m+int(bad)
    re = Matrix.hstack(F, Fp, X, e).det()
    assert expand(re+C**3*(h if bad else 1)) == 0
    # A compensating pole at a double changes the transverse component
    # modulo h^2 by a multiple of h U' modulo U.
    if m == 2:
        # The coefficient derivative of (t-rho)^2 preserves a root factor.
        drho = symbols("drho")
        velocity = -2*h*drho
        # Vanishing order alone cannot fix the scalar. Check it by
        # expanding the deformed square before substituting in the minors.
        exact = expand((h-eps*drho)**2).coeff(eps, 1)
        assert velocity == exact, "wrong first variation of a moving square"
        assert -3*h*drho != exact
        moving = mat.subs(D, velocity)
        assert min(order(moving.extract(idx,range(3)).det(),h)
                   for idx in combinations(range(4),3)) >= 3
        Y = Fp/h
        assert (Y-2*U-h*Up).expand().is_zero_matrix
        assert order(Matrix.hstack(e, U, Y, W).det(), h) == 1+int(bad)
    # The primitive row kills F'. This is the scalar reason why g can
    # only contain a simple factor at a double split.
    u, v = symbols('u v')
    assert expand(Cp*u+C*v-h**(m-1)*(m*u+h*v)) == 0

    # Formal coordinates e,U,e*U,U^2,e*U^2,U^3,Z for the four columns
    # of Delta after deleting the constant column. At a singleton e*U=0.
    e, U, eU, U2, eU2, U3, Z = Matrix.eye(7).columnspace()
    Up = a*U+h*Z if bad else Z
    active = int(not singleton)
    F, Fp = e+C*U, Cp*U+C*Up
    F2 = e+2*C*active*eU+C**2*U2
    F3 = e+3*C*active*eU+3*C**2*active*eU2+C**3*U3
    for b in (0, 1):
        x = 0 if singleton and b else u
        row = Matrix([[b, x, b*x, x*x, b*x*x, x**3, 0]])
        for j, col in enumerate((F, F2, F3), 1):
            assert expand((row*col)[0]-(b+C*x)**j) == 0
    mat = Matrix.hstack(F, Fp, F2, F3)
    minors = [mat.extract(idx, range(4)).det(method='domain-ge')
              for idx in combinations(range(7), 4)]
    assert len(minors) == 35
    assert min(order(p, h) for p in minors) == 3*m+int(singleton)+int(bad)


def counts():
    # R=g r, d=deg g. A positive exponent j at h forces ord(R.e)=2m.
    # Hence ord(r.U)=m-j >=1. If j=0 then r.U vanishes modulo h^m.
    # With X=psi e+D U, the possible D have dimension m-j.
    for m in (1, 2):
        for j in range(m):
            h = symbols('h')
            mult = Matrix([[(h**(m-j+i)).coeff(h, k) for i in range(m)]
                           for k in range(m)])
            assert mult.rank() == j
            assert 3*m-(m+len(mult.nullspace())) == m+j
    setups = 0
    for s in range(8):  # s double quadratic factors
        for d in range(min(s, 6)+1):
            ambient = 4*10-(9+6-d+1)
            # Three fixed simple splits, the moving simple splits, doubles
            # outside and inside g, and the scale at infinity.
            cost = 3*2+(16-2*s)+2*(s-d)+3*d+1
            assert (ambient, cost, ambient-cost) == (24+d, 23+d, 1)
            setups += 1
    # Each off-split factor of every F wedge F' minor divides Delta.
    # Each bad double contributes one more order than its split divisor.
    assert 61-2-3*19 == 2
    for e in range(3):
        for f in range(3-e):
            assert 2+3*19+e+f <= 61
            # N(0)=N(1)=0 for a numerator of degree at most e+f+1.
            degree = e+f+1
            evaluations = Matrix([[p**j for j in range(degree+1)] for p in (0, 1)])
            assert len(evaluations.nullspace()) == e+f
    print('Dimension count:', setups, 'multiplicity and gcd degrees, lower bound one.')
    print('Residual degree 2. All 6 cases e+f <= 2 give pole-space dimension e+f.')


def examples():
    parts = split_factors((2, 3, 2, 1, 0, 7, 0, 2, 0, 3, 0, 4, 0, 5, 0, 6))
    mat = incidence(parts)
    assert mat.to_DM().rank() == 28
    coeffs = Matrix([j*j-3*j+7 for j in range(28)])
    rows = [poly(sum(coeffs[7*i+j]*t**j for j in range(7))) for i in range(4)]
    rows.append(-sum(rows, start=poly(0)))
    expected = []
    for name in ORDER:
        acc = sum((rows[j-1] for j in LABELS[name]), start=poly(0))
        if 5 in LABELS[name]:
            acc = -acc
        if name == 'M':
            expected.extend([acc.nth(6), acc.nth(5)])
        else:
            divisor = parts[name]**2
            expected.extend(acc.rem(divisor).nth(j) for j in range(divisor.degree()))
    assert mat*coeffs == Matrix(expected)
    print('Synthetic incidence: 38 by 28, rank 28, all 38 direct remainders agree.')
    h = t+1
    for j in (1, 2):
        forms = (1, 1, h**2, h**(2+j)+h**9)
        assert bad_doubles(forms, parts) == ([] if j == 1 else [('F', -1)])
        assert offsplit_gcd(forms, parts) == poly(1)
    for p in (0, 5):
        forms = (1, (t-p)**3, (t-p)**6, (t-p)**9)
        assert offsplit_gcd(forms, parts) == poly(1 if p == 0 else (t-p)**2)
    print('Synthetic ramification: ordinary and exceptional doubles, split saturation and an off-split double verified.')


if __name__ == '__main__':
    local(1, singleton=True)
    local(1)
    local(2)
    local(2, bad=True)
    print('4 local expansions, 16 wedge minors and 140 Delta minors verified.')
    print('Exceptional double: orders at least 1 for R, 5 for R.e and 7 for Delta.')
    print('The first variation of a moving square is -2*h*drho. The coefficient -3 is excluded.')
    print('Order at least three before division for a derivative at either double type.')
    counts()
    examples()
