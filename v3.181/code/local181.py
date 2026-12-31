"""Exact class tests from (2). See README for the two stopping rules."""
from pathlib import Path
from runpy import run_path

run_path(str(Path(__file__).resolve().with_name("limit.py")))
from functools import cache
from math import factorial, prod
from flint import fmpq as Q


@cache
def mons(e, w):
    """Exponent vectors in x_2 through x_e at weight w."""
    if e == 1:
        return ((),) if w == 0 else ()
    return tuple(a + (j,) for j in range(w//e+1) for a in mons(e-1, w-e*j))


@cache
def terms(e, n, i):
    """Multinomial expansion, independent of the recurrence in direct181.py."""
    def coefficient(a):
        r = sum(a)
        return Q(prod(n-j*e for j in range(r)), e**r * prod(factorial(k) for k in a))
    return [(a, coefficient(a)) for a in mons(e, n+i)]


def compute(e, F, G, cutoff, frontier):
    """Compute the image of m_p J_p through cutoff, then test classes."""
    m = min(F)
    assert not G or min(G) > m
    indices = {a: i for i, a in enumerate(
        a for w in range(m+1, cutoff+1) for a in mons(e, w))}
    pivots = {}

    def independent(column, insert=False):
        work = dict(column)
        while work:
            lead = min(work)
            x = work.pop(lead)
            if lead not in pivots:
                if insert:
                    pivots[lead] = {k: v/x for k, v in work.items()}
                return True
            for k, v in pivots[lead].items():
                value = work.get(k, 0) - x*v
                if value:
                    work[k] = value
                else:
                    work.pop(k, None)
        return False

    classes = {}
    for label, series in [('F', F), ('G', G)]:
        if not series:
            continue
        for i in range(1, cutoff-min(series)+1):
            groups = [(n, [(a, v*c) for a, v in terms(e, n, i) if v*c])
                      for n, c in series.items() if c and n+i <= cutoff]
            classes[label, i] = {indices[a]: v for _, g in groups for a, v in g}
            for w in range(2, cutoff-min(series)-i+1):
                for b in mons(e, w):
                    column = {indices[tuple(x+y for x,y in zip(a,b))]: v
                              for n, g in groups if n+i+w <= cutoff for a, v in g}
                    independent(column, True)
    low = len(pivots)
    if frontier:
        # e consecutive weights lie in m_p J_p modulo higher terms.
        assert cutoff-e+1 > m
        assert all(not independent({indices[a]: Q(1)})
                   for w in range(cutoff-e+1, cutoff+1) for a in mons(e, w))
        active = [k for k, col in classes.items() if independent(col)]
        for k in active:
            independent(classes[k], True)
    else:
        # Here L is a monomial. Use the pure-power recurrence and (3).
        assert len(F) == 2 and len(G) <= 1
        active = [('F', i) for i in range(1, 2*e) if i != e]
        if G:
            active += [('G', i) for i in range(1, e)]
        assert all(independent(classes[k], True) for k in active)
    high = len(pivots)
    return high-low, max(i for _, i in active), low, high


def quartic():
    for m in (9, 11, 13):
        f, s, delta = 3*m-4, 2*m-8, m-8
        a0 = f-8
        v = 2 + Q(2*delta*(m-4), m*a0)
        tuned = v*(Q(1, s+4)-Q(1, m+4))/(Q(1, a0)-Q(1, m+4))
        for coeff in (0, tuned):
            F = {m: 1, s: 1, a0-4: coeff}
            for k, G in enumerate(({}, {f-4: 1}, {f-4: 1, f: 1})):
                mu, h, lo, hi = compute(4, F, G, f+6, True)
                assert (mu, h) == ((5, 6) if coeff else (6, 7))
                print('quartic', m, 'coefficient', coeff, 'G', k,
                      'ranks', lo, hi, 'mu', mu, 'last', h, flush=True)


def noncoprime():
    # (e, m, s, j, cutoff, mu, last). G is present exactly when q < s+e.
    for e, m, s, j, cutoff, expected, last in (
        (4, 6, 7, 5, 21, 6, 5), (4, 6, 7, 7, 23, 5, 6),
        (4, 10, 11, 7, 27, 6, 7),
        (6, 9, 11, 8, 22, 15, 11), (6, 9, 14, 8, 25, 15, 11),
        (6, 9, 10, 9, 21, 10, 11), (6, 9, 11, 9, 22, 10, 11),
        (8, 12, 13, 11, 28, 14, 15), (8, 12, 14, 11, 29, 14, 15),
        (8, 12, 15, 11, 30, 14, 15)
    ):
        q = s + j - 3
        G = {q: 1} if q < s + e else {}
        mu, h, lo, hi = compute(e, {m: 1, s: 1}, G, cutoff, e == 4)
        print('pair', e, m, 's', s, 'j', j, 'ranks', lo, hi,
              'mu', mu, 'last', h, flush=True)
        assert (mu, h) == (expected, last)


if __name__ == '__main__':
    quartic()
    noncoprime()
    print('28 formal local examples verified over the rationals.')
