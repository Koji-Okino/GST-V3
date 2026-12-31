"""An independent exact check of (22) and interval sampling in Section 5.

Uses Newton sums, sign variations and Sturm counts. Run from the archive
root with python3 -B code/trace_check.py. No archived output is read.
"""
import limit
from collections import Counter
from itertools import product
from math import prod

from sympy import Matrix, Poly, QQ, Rational, Symbol, oo, sign

t = Symbol('t')


def newton_sums(q):
    """Sum the j-th powers of all complex roots up to j = 3 deg(q) - 3."""
    n = q.degree()
    c = q.monic().all_coeffs()
    sums = [n]
    for j in range(1, 3*n - 2):
        term = j*c[j] if j <= n else 0
        sums.append(-term - sum(c[i]*sums[j-i] for i in range(1, min(j-1, n)+1)))
    return sums


def changes(coeffs):
    signs = [sign(x) for x in coeffs if x]
    return sum(a != b for a, b in zip(signs, signs[1:]))


def signature(q, sums, h):
    # Over the complex numbers the trace is the sum over the roots of q.
    # Reduce h modulo q before computing the weighted power sums.
    coeffs = list(reversed(h.rem(q).all_coeffs()))
    n = q.degree()
    moments = [sum(v*sums[k+i] for i, v in enumerate(coeffs))
               for k in range(2*n-1)]
    gram = Matrix([[moments[i+j] for j in range(n)] for i in range(n)])
    # The characteristic polynomial has only real roots. Descartes' rule
    # is exact here: the two variation counts sum to at most the number
    # of nonzero eigenvalues, and each bounds its root count from above.
    c = gram.charpoly().all_coeffs()
    return changes(c) - changes([(-1)**i*v for i, v in enumerate(c)])


def indicator(s):
    # Values at sign z in {-1,0,1}: 1-z^2 for zero, (z^2 + s*z)/2 otherwise.
    if s == 0:
        return ((0, 1), (2, -1))
    return ((1, Rational(s, 2)), (2, Rational(1, 2)))


def check(name, expressions, roots):
    """The sorted rational list supplies all distinct real roots of P."""
    fs = [Poly(f, t, domain=QQ) for f in expressions]

    def signs_at(x):
        return tuple(sign(f.eval(x)) for f in fs)

    varying = [f for f in fs if f.degree() > 0]
    if not varying:
        assert not roots and signs_at(-1) == signs_at(0) == signs_at(1)
        print(name, 'constant signs', signs_at(0))
        return 0

    p = prod(varying)
    assert roots == sorted(set(roots))
    assert p.count_roots() == len(roots) and all(p.eval(x) == 0 for x in roots)
    w = p*p.diff()
    q = w.exquo(w.gcd(w.diff())).monic()
    assert q.gcd(q.diff()).degree() == 0

    # Compute the reference population at roots of q. Count the remaining
    # roots of q by Sturm in each gap of P. Its endpoints cannot be roots
    # of the quotient, and all input signs are constant inside the gap.
    rest = q.exquo(p.sqf_part())
    direct = Counter(signs_at(x) for x in roots)
    attainable = set(direct)
    for a, b in zip([-oo]+roots, roots+[oo]):
        x = (0 if not roots else b-1 if a == -oo else
             a+1 if b == oo else Rational(a+b, 2))
        pattern = signs_at(x)
        attainable.add(pattern)
        count = rest.count_roots(a, b) if rest.degree() else 0
        if a != -oo and b != oo:
            assert count >= 1
        direct[pattern] += count
    assert sum(direct.values()) == q.count_roots()
    if name == 'Original':
        assert (q.degree(), q.count_roots()) == (7, 3)
        assert +direct == Counter([(0, 1, -1), (1, 1, -1), (0, 1, 0)])

    # Compare every trace signature, then recover every sign count via
    # indicator polynomials, including counts that must be zero.
    sums = newton_sums(q)
    queries = {}
    for e in product(range(3), repeat=len(fs)):
        h = prod(f**i for f, i in zip(fs, e))
        queries[e] = signature(q, sums, h)
        assert queries[e] == sum(m*prod(z**i for z, i in zip(pattern, e))
                                 for pattern, m in direct.items())
    seen = set()
    for pattern in product((-1, 0, 1), repeat=len(fs)):
        count = 0
        for terms in product(*(indicator(z) for z in pattern)):
            powers, weights = zip(*terms)
            count += prod(weights)*queries[powers]
        assert count == direct[pattern]
        if count:
            seen.add(pattern)
    for side in (-1, 1):
        seen.add(tuple(0 if f.is_zero else sign(f.LC())*side**f.degree() for f in fs))
    assert seen == attainable
    print(name, 'deg Q', q.degree(), 'real roots', q.count_roots(),
          'sign counts', len(queries), 'attainable patterns', len(seen))
    return len(queries)


if __name__ == '__main__':
    total = check('Original', [(t-1)**2*(t+2), t*t+1, t-1], [-2, 1])
    assert total == 27
    # Degree drop at a=0. Coincident roots and a zero polynomial at a=1.
    for a, roots in [(-1, [-1, 0, 1]), (0, [0, 1]), (1, [0, 1]),
                     (2, [0, Rational(1, 2), 1])]:
        total += check('a='+str(a), [a*t*t-t, t-1, a-1], roots)
    total += check('No real roots of P', [t*t+1, 0], [])
    total += check('Linear P', [t-1, -2], [1])
    total += check('No varying polynomial', [0, -2, 1], [])
    assert total == 153
    print('All', total, 'signatures and sign counts agree. All interval tests passed.')
