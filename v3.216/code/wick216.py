"""Finite rational checks of the sign sum and the two-colour construction.

The signs are summed before the external coefficients are extracted.
The other calculation enumerates pairings and labelled free vertices.
Auxiliary parameters are specialized, not treated as indeterminates.
"""
from pathlib import Path
from runpy import run_path

run_path(str(Path(__file__).resolve().with_name("limit.py")))

from collections import Counter
from functools import cache
from itertools import combinations, permutations
from math import prod

from flint import fmpq as Q, fmpq_poly as Poly


@cache
def balanced(n):
    assert n % 2 == 0
    return tuple(tuple(1 if i in plus else -1 for i in range(n))
                 for plus in combinations(range(n), n//2))


def matchings(indices):
    """Partial matchings, including the empty one."""
    if not indices:
        yield (), ()
        return
    i, *rest = indices
    for pairs, free in matchings(rest):
        yield pairs, (i,) + free
    for k, j in enumerate(rest):
        for pairs, free in matchings(rest[:k]+rest[k+1:]):
            yield ((i, j),) + pairs, free


def sign_check(points, stats):
    n = len(points)
    edges = [(i, j, points[i]-points[j]) for i, j in combinations(range(n), 2)]
    left = sum(prod(x**(2*s[i]*s[j]) for i, j, x in edges) for s in balanced(n))
    right = Q(0)
    for pairs, free in matchings(list(range(n))):
        if not free:
            right += prod(2/(points[i]-points[j])**2 for i, j in pairs)
            stats['perfect'] += 1
    assert left == right and right != 0
    stats['signs'] += len(balanced(n))
    stats['identities'] += 1


@cache
def kernel(v, exponent, length):
    """The first length coefficients of (1-z*v)^exponent."""
    if exponent == 2:
        return Poly([1, -2*v, v*v]).truncate(length)
    assert exponent == -2
    return Poly([(i+1)*v**i for i in range(length)])


def sign_side(x, t, degree, stats, exclusion=-2):
    """After absorbing Delta(x)^2, even repeated x values are allowed."""
    n, b = len(x), len(t)
    top = 2*b+degree
    Y = tuple(1/u for u in t)  # y_j = Y_j/z
    total = Poly()
    for pairs, live in matchings(list(range(b))):
        factor = prod(exclusion/(Y[i]-Y[j])**2 for i, j in pairs)
        if not factor:
            continue
        for signs in balanced(n+len(live)):
            sx, sy = signs[:n], dict(zip(live, signs[n:]))
            # The x-only factors are exactly the two fourth powers.
            coeff = factor*prod((x[i]-x[j])**4 for i, j in combinations(range(n), 2)
                                if sx[i] == sx[j])
            if not coeff:
                continue
            shift = 2*len(pairs)
            for i, j in combinations(live, 2):
                power = 2*sy[i]*sy[j]
                coeff *= (Y[i]-Y[j])**power
                shift -= power
            factors = []
            for j in live:
                for i in range(n):
                    power = 2*sx[i]*sy[j]
                    coeff *= Y[j]**power
                    shift -= power
                    factors.append((x[i]*t[j], power))
            assert shift == b+sum(sx)**2
            stats['shifts'] += 1
            if shift > top:
                continue
            length = top+1-shift
            term = Poly([coeff])
            for v, power in factors:
                term = term.mul_low(kernel(v, power, length), length)
            total += term.left_shift(shift)
    return total


def pairing_side(x, t, degree):
    """Keep one ordering of internal pairs and all bijections to the free slots."""
    n, b = len(x), len(t)
    a = (n-b)//2
    edges = list(combinations(range(n), 2))
    total = Poly()
    for order in permutations(range(n)):
        pairs = list(zip(order[:2*a:2], order[1:2*a:2]))
        if any(i > j for i, j in pairs) or pairs != sorted(pairs):
            continue
        value = prod((x[i]-x[j])**2 for i, j in edges if (i, j) not in pairs)
        if not value:
            continue
        term = Poly([2**(a+b)*value])
        for i, u in zip(order[2*a:], t):
            # Direct series at infinity with y=1/(z*u).
            coeffs = [(k+1)*x[i]**k*u**(k+2) for k in range(degree+1)]
            term = term.mul_low(Poly(coeffs), degree+1)
        total += term
    return total.left_shift(2*b)


def tests(n, b, t, degree, stats):
    a = (n-b)//2
    distinct = tuple(Q(i*i+2*i+2) for i in range(n))
    block = tuple(x for x in distinct[:a] for _ in range(2))+distinct[a:a+b]
    cases = {'diagonal': block}
    if a:
        cases['distinct'] = distinct
    if b >= 2:
        cases['extra_pair'] = block[:-1]+(block[-2],)
    if n >= 3:
        cases['triple'] = (distinct[0],)*3+distinct[1:n-2]
    for kind, x in cases.items():
        left = sign_side(x, t, degree, stats)
        right = pairing_side(x, t, degree)
        assert left == right, (n, b, kind, left, right)
        if kind in ('extra_pair', 'triple'):
            assert not left
            stats['earlier'] += 1
        else:
            assert left[2*b] != 0
            if kind == 'diagonal':
                sizes = [2]*a + [1]*b
                B = prod((distinct[i]-distinct[j])**(2*(d+max(0, c+d-2)))
                         for i, c in enumerate(sizes) for j, d in enumerate(sizes) if i < j)
                expected = Poly([2**(a+b)*B])
                # Sum the bijections independently at the surviving block.
                multiplier = Poly()
                for perm in permutations(distinct[a:a+b]):
                    value = Poly([1])
                    for u, v in zip(t, perm):
                        value = value.mul_low(kernel(u*v, -2, degree+1)*u**2, degree+1)
                    multiplier += value
                assert left == (expected*multiplier).left_shift(2*b)
                stats['diagonal'] += 1
        stats['expansions'] += 1
        stats['coefficients'] += 2*b+degree+1


def controls():
    x = (Q(2), Q(4), Q(9))
    t = (Q(1), Q(2), Q(3))
    wanted = pairing_side(x, t, 3)
    assert sign_side(x, t, 3, Counter(), exclusion=0) != wanted
    assert sign_side(x, t, 3, Counter(), exclusion=2) != wanted
    assert sign_side(x, t, 3, Counter(), exclusion=-1) != wanted


if __name__ == '__main__':
    stats = Counter()
    for n in range(0, 11, 2):
        sign_check(tuple(Q(i*i+3*i+1, i+1) for i in range(n)), stats)
    for n in range(7):
        for b in range(n % 2, n+1, 2):
            tests(n, b, tuple(Q(2*j+1, j+2) for j in range(b)), 3, stats)
    controls()
    print('Even orders 0 to 10, sign identities', stats['identities'],
          'balanced signs', stats['signs'], 'perfect matchings', stats['perfect'])
    print('0<=n<=6, n=2a+b, rational auxiliary points, through z^(2b+3)')
    print('Expansions', stats['expansions'], 'coefficients', stats['coefficients'],
          'nonzero terms checked for z-order', stats['shifts'])
    print('Diagonal evaluations', stats['diagonal'], 'earlier evaluations', stats['earlier'])
    print('Negative controls detected 3/3: exclusion factors 0, 2 and -1')
    print('PASS sign sum, auxiliary exclusion and two-colour expansion')
