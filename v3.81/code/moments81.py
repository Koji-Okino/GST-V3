"""GST v3.81. Synthetic exact checks for the moment and real-root bounds.

Python 3.10 or later, Linux or WSL. Use SymPy without Python optimization.
All nodes and coefficients below belong to the Gaussian rational field.
The families test partial fractions and local residues separately.
"""
import resource

soft, hard = resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS,
                   (min(n for n in (soft, hard, 27_500_000_000) if n >= 0), hard))

from sympy import QQ_I as K, expand, symbols

if not __debug__:
    raise RuntimeError("Run without -O")


def conjugate(z):
    return K(z.x, -z.y)


def pairs(start, count):
    return [K(0, sign*k) for k in range(start, start+count) for sign in (1, -1)]


def polynomial(roots):
    """Monic product of linear factors, coefficients in ascending order."""
    f = [K.one]
    for p in roots:
        f = [-p*f[0]] + [a-p*b for a, b in zip(f, f[1:])] + [f[-1]]
    return f


def value(f, p):
    result = K.zero
    for c in reversed(f):
        result = result*p+c
    return result


def remove(f, p):
    """Synthetic division by X-p, with a check of the remainder."""
    q = [f[-1]]
    for c in f[-2:0:-1]:
        q.append(c+p*q[-1])
    assert f[0]+p*q[-1] == K.zero
    return q[::-1]


def residues(nodes, numerator, last):
    """Verify the polynomial identity and moments through 'last' inclusive."""
    n = len(nodes)
    D = polynomial(nodes)
    assert all(not c.y for c in D)
    derivative = [c*i for i, c in enumerate(D) if i]
    coeffs = [K.zero]*n
    weights = {}
    for p in nodes:
        slope = value(derivative, p)
        assert slope != K.zero
        w = value(numerator, p)/slope
        assert w != K.zero
        weights[p] = w
        coeffs = [x+w*y for x, y in zip(coeffs, remove(D, p))]
    assert coeffs == numerator+[K.zero]*(n-len(numerator))
    assert all(weights[conjugate(p)] == conjugate(w) for p, w in weights.items())
    # Compare the first nonzero moment to the leading coefficient.
    first = n-len(numerator)
    assert first > last
    row = list(weights.values())
    for j in range(first+1):
        assert sum(row, K.zero) == (K.zero if j < first else numerator[-1])
        row = [w*p for p, w in zip(nodes, row)]
    return weights


def stars():
    tests = 0
    for n in (22, 23, 24):
        for m in (0, 2, 5, 9):
            nodes = [K(j+1) for j in range(n-2*m)] + pairs(1, m)
            # Every degree from zero to n-22 is represented.
            for degree in range(n-21):
                f = polynomial([K(-1)]*degree)
                residues(nodes, f, 20)
                tests += 1
    # Lagrange cardinal polynomials on 21 distinct nodes have degree 20.
    nodes = [K(j) for j in range(5)] + pairs(1, 8)
    D = polynomial(nodes)
    for p in nodes:
        q = remove(D, p)
        assert len(q) == 21 and value(q, p) != K.zero
        assert all(value(q, z) == K.zero for z in nodes if z != p)
    assert tests == 24
    print("Stars with 22, 23 or 24 nodes: 24 partial fractions and moment tests.")
    print("Lagrange controls on 21 nodes: 21 cardinal polynomials.")


def orientation():
    for shared in ([K(-1), K(1)], pairs(1, 1)):
        left = residues(shared+pairs(2, 10), [K.one], 20)
        right = residues(shared+pairs(12, 10), [K.one], 20)
        scale = left[shared[0]]/right[shared[0]]
        assert scale.y == 0 and scale.x > 0
        assert all(left[p] == scale*right[p] for p in shared)
        # At a real common pole, numerator / D'(p) fixes both signs.
        for p in shared:
            if p.y:
                continue
            for weights, c in ((left, K.one), (right, scale)):
                D = polynomial(weights)
                for sign in (-1, 1):
                    near = p+K(sign)/K(10)
                    assert (sign*left[p]*c/value(D, near)).x > 0
    # Each pair gives the counts (distinct real roots, upward jumps).
    cases = 0
    for real in range(1, 56, 2):
        for up in range(real+1):
            down = real-up
            assert 2*up-2*down != 0
            cases += 1
    assert cases == 812
    print("Matching residues at two real and two nonreal shared poles.")
    print("At 55 roots: 812 pairs (odd real-root count R, upward jumps U), none with 2*U = R.")


def cubic():
    # Residue cubic for two finite, distinct values. Both slopes equal r.
    t, u, v, r = symbols("t u v r")
    P = r*(t-u)*(t-v)*(2*t-u-v)
    assert P.subs(t, u) == P.subs(t, v) == 0
    for p in (u, v):
        assert expand(P.diff(t).subs(t, p)-r*(u-v)**2) == 0
    assert expand(P).coeff(t, 3) == 2*r
    for a in range(-3, 4):
        for b in range(-3, 4):
            if a != b:
                assert all((K(2*j)/K((a-b)**2)).x > 0 for j in range(1, 7))
    # With <=40 nonreal poles, their monic polynomial has degree <=40
    # and is strictly positive at every real node, contradicting the moments.
    for m in range(21):
        nonreal = pairs(1, m)
        q = polynomial(nonreal)
        assert len(q)-1 <= 40
        assert all(value(q, p) == K.zero for p in nonreal)
        assert all(value(q, K(x)).x > 0 for x in range(-9, 10))
    # Synthetic moment models with exactly 42 nonreal poles. If R is the
    # product of real factors, R'/(R*N) has positive real residues 1/N(p).
    for n in range(56, 61):
        real = [K(j+1) for j in range(n-42)]
        nonreal = pairs(1, 21)
        R, N = polynomial(real), polynomial(nonreal)
        dR = [c*i for i, c in enumerate(R) if i]
        w = residues(real+nonreal, dR, 40)
        assert all(w[p] == K.one/value(N, p) and w[p].x > 0 for p in real)
    print("Cubic residue identity and 252 positive real leading coefficients.")
    print("21 separating polynomials of degrees 0 to 40, five models with 42 nonreal poles.")
    print("These synthetic data do not establish a global sextic example.")


if __name__ == "__main__":
    stars()
    orientation()
    cubic()
