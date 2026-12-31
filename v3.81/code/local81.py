"""GST v3.81. Completion from a pair of original signed Wronskians.

Linux or WSL, Python 3.10+, exact rational data in x = X/Y. The ten
sextics retain degree six on this chart. Use increasing pairs as keys
for b and for the nonzero rational constants after the constant test.
The imported weighted77 module caps address space at 27,500,000,000 bytes.
Run this module without optimization for the formal and synthetic checks.
"""

from weighted77 import E, V, _pair, kappa, pol, validate, x

__all__ = ["x", "local_test81", "pair81"]

_ALPHA = (2,)*5
_BLOCK = {p: (p,) + tuple(e for e in E if set(p).isdisjoint(e)) for p in E}


def _pivots(d):
    """List admissible increasing pairs after the total and vertex tests."""
    if sum(d.values()) > 4 or any(sum(d[e] for e in E if i in e) > 2 for i in V):
        return ()
    return tuple(p for p in E if all(d[e] == 0 for e in _BLOCK[p]))


def _row(b, c, i):
    """Evaluate a single original signed decic on the affine chart."""
    j, k, l, n = (v for v in V if v != i)
    U, B, Z = b[j, k]*b[l, n], b[j, l]*b[k, n], b[j, n]*b[k, l]
    scale = (-1)**(i-1)*kappa(c, i)*c[j, k]*c[l, n]*c[j, l]*c[k, n]
    w = scale*(U.diff()*B-U*B.diff()).exquo(Z)
    if w.is_zero or w.degree() > 10:
        raise ArithmeticError("expected a nonzero residual decic")
    return w


def pair81(b, constants, pair=None):
    """Return (i, j, u, v) on acceptance, or None on rejection.

    Supply the normalized rational constants from the constant test.
    Homogenize the returned Poly objects u and v to degree two. They are
    the factors at i and j up to one common scale. The default selects
    the first eligible pivot in lexicographic order. An explicit pair
    must be increasing and, if the pretests pass, its block must be
    squarefree. Invalid mathematical data or choices raise ValueError.
    """
    if pair is not None and not _pair(pair):
        raise ValueError("expected (i, j) with 1 <= i < j <= 5")
    _, b, c = validate(_ALPHA, b, constants)
    choices = _pivots({e: f.gcd(f.diff()).degree() for e, f in b.items()})
    if not choices:
        return None
    if pair is None:
        pair = choices[0]
    elif pair not in choices:
        raise ValueError("the pivot and its complementary triangle must be squarefree")
    i, j = pair
    wi, wj = _row(b, c, i), _row(b, c, j)
    W = wi.gcd(wj).monic()
    infinity = min(10-wi.degree(), 10-wj.degree())
    if W.degree()+infinity != 8 or W.gcd(b[pair]).degree() != 0:
        return None
    # Y specializes to one. Both affine quotients have degree at most two.
    return i, j, wi.exquo(W), wj.exquo(W)


def local_test81(b, constants):
    """Use the first admissible pair. Return True exactly at completion."""
    return pair81(b, constants) is not None


def _counts():
    from collections import Counter
    from itertools import combinations_with_replacement, permutations

    def cycle(seq):
        return frozenset(tuple(sorted((i, j))) for i, j in zip(seq, seq[1:]+seq[:1]))

    cycles = {cycle(seq) for seq in permutations(V)}
    assert len(cycles) == 12
    counts = Counter()
    hist = Counter()
    by_total = [Counter() for n in range(5)]
    for total in range(9):
        for choice in combinations_with_replacement(E, total):
            d = Counter(choice)
            if max(d.values(), default=0) > 5:
                continue
            counts["all"] += 1
            selected = _pivots(dict.fromkeys(E, 0) | d)
            if total > 4:
                assert not selected
                continue
            counts["total"] += 1
            deg = Counter(i for e in choice for i in e)
            if max(deg.values(), default=0) > 2:
                assert not selected
                continue
            counts["cap"] += 1
            # Independent formulation: every positive edge crosses the split.
            expected = tuple(p for p in E if all(len(set(p) & set(e)) == 1 for e in d))
            assert selected == expected
            odd = {e for e in d if d[e] % 2}
            if not any(odd <= z for z in cycles):
                counts["excluded_with_pivot" if selected else "no_pivot"] += 1
                continue
            assert selected
            hist[len(selected)] += 1
            by_total[total][len(selected)] += 1
    assert counts == {"all": 43098, "total": 1001, "cap": 326,
                      "no_pivot": 20, "excluded_with_pivot": 15}
    assert hist == {1: 60, 2: 120, 3: 30, 4: 60, 6: 20, 10: 1}
    assert by_total == [{10: 1}, {6: 10}, {3: 30, 4: 15, 6: 10},
                        {2: 90, 4: 30}, {1: 60, 2: 30, 4: 15}]
    assert sum(hist.values()) == 291 and sum(k*v for k, v in hist.items()) == 760
    print("Formal vectors: 43098. Total <= 4: 1001. Vertex cap also: 326.")
    print("Odd support outside every pentagon: 20 without a pivot and 15 with a pivot.")
    print("Pentagon-compatible vectors: 291. Pivot incidences: 760.")
    for n, row in enumerate(by_total):
        print("Total", n, "vectors", sum(row.values()), "pivot histogram", sorted(row.items()))
    print("Overall pivot histogram:", sorted(hist.items()))


def _checks():
    from sympy import Rational
    from unittest.mock import patch
    from weighted77 import wronskians
    import sys

    mod = sys.modules[__name__]
    c = {e: Rational(n+2, n+1) for n, e in enumerate(E)}
    monomials = {e: pol(x**n) for e, n in zip(E, (1, 2, 3, 4, 5, 6, 7, 10, 9, 8))}
    reference = wronskians(_ALPHA, monomials, c)
    assert all(_row(monomials, c, i) == reference[i] for i in V)
    print("Signed row comparison with weighted77: 5 synthetic monomial identities.")

    # Replace only validation and the two decics for the decision controls.
    def inputs(repeat):
        return {e: pol((x-10*n)**2*((x-10*n)**4+1) if e in repeat
                       else (x-10*n)**6+1) for n, e in enumerate(E, 1)}

    def try_rows(b, pair, W, u, v, expected, default=False):
        with patch.object(mod, "validate", return_value=(None, b, c)), \
             patch.object(mod, "_row", side_effect=(W*u, W*v)) as rows:
            result = pair81(b, c, None if default else pair)
            assert tuple(call.args[2] for call in rows.call_args_list) == pair
            if expected:
                assert result == (*pair, u, v)
            else:
                assert result is None

    b = inputs(())
    u, v = pol(x*x+1), pol(x-4)
    for p in E:
        for k in range(9):
            try_rows(b, p, pol(x+1)**(8-k), u, v, True)
        try_rows(b, p, b[p]*pol((x+7)**2), u, v, False)
    try_rows(b, E[0], pol((x+1)**8), pol(x*x+1), pol(x*x+1), False)
    try_rows(b, E[0], pol((x+1)**7), pol(x**3+1), pol(x+5), False)
    print("10 pivots, 90 degree and infinity checks, 10 overlap rejections and 2 degree rejections.")

    paths = {(1, 2), (2, 3), (3, 4), (4, 5)}
    other = inputs(paths)
    try_rows(other, (2, 4), pol((x+1)**8), u, v, True, default=True)
    with patch.object(mod, "validate", return_value=(None, other, c)), \
         patch.object(mod, "_row", side_effect=(u, v)):
        assert local_test81(other, c) is True
    with patch.object(mod, "validate", return_value=(None, other, c)):
        try:
            pair81(other, c, (1, 2))
        except ValueError:
            pass
        else:
            raise AssertionError("ineligible pivot accepted")

    for support in (paths | {(1, 5)}, E[:3], ((1, 2), (1, 3), (2, 3))):
        bad = inputs(support)
        with patch.object(mod, "validate", return_value=(None, bad, c)), \
             patch.object(mod, "_row", side_effect=AssertionError("late rejection")):
            assert local_test81(bad, c) is False
    for data, p in ((b, None), ({**b, (1, 3): pol(x)}, None),
                    ({**b, (1, 2): b[2, 3]}, None), (b, (2, 1)), (b, (True, 2))):
        try:
            pair81(data, c, p)
        except ValueError:
            continue
        raise AssertionError("invalid input accepted")
    print("Default path pivot, Boolean wrapper, 3 early exits and 6 invalid data or selection checks.")
    print("Synthetic inputs give no global example.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without -O")
    _counts()
    _checks()
