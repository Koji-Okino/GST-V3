"""Zero-error encoding of the checkpoint graph with final graph and history at the decoder."""
from itertools import combinations_with_replacement
from math import comb

from checkpoint import base, budget, rank_tail, snapshot, unrank_tail


def _domain(n, s, t):
    if n < 76 or not 30 <= s <= t:
        raise ValueError("Require N >= 76 and 30 <= s <= t")


def _blocks(j, cap, s):
    """Yield (first retained index, lower endpoint, block size), empty suffix first."""
    if base(j) <= s:
        yield j + 1, 0, 1
    for k in range(2, j + 1):
        if k > 2 and base(k - 1) > s:
            break
        lower = max(0, (s - base(k)) // 2 + 1)
        if lower <= cap:
            length = j - k + 1
            yield k, lower, comb(cap - lower + length, length)


def signature_count(j, cap, s):
    if j < 2:
        return 1
    return sum(size for _, _, size in _blocks(j, cap, s))


def caps(n, t):
    j = 2
    while budget(n, j) >= 0 and base(j) <= t:
        yield j, min(budget(n, j), (t - base(j)) // 2)
        j += 1


def alphabet(n, s, t):
    _domain(n, s, t)
    return max((signature_count(j, cap, s) for j, cap in caps(n, t)), default=1)


def redundancy_time(n, t):
    """First admissible s for which a constant suffices."""
    _domain(n, 30, t)
    return max((base(j) + 2 * cap for j, cap in caps(n, t) if cap >= 1), default=30)


def _completed(coords, time):
    return next((i - 1 for i, y in enumerate(coords, 1)
                 if y is not None and base(i) + 2 * y > time), len(coords))


def _cap(n, coords, j, t):
    upper = coords[j] if j < len(coords) else budget(n, len(coords))
    return min(upper, (t - base(j)) // 2)


def _rank(coords, j, cap, s):
    tail = tuple(y for y in coords[1:j] if y is not None)
    first = j - len(tail) + 1
    offset = 0
    for k, lower, size in _blocks(j, cap, s):
        if k == first:
            return offset + rank_tail(tuple(y - lower for y in tail))
        offset += size
    raise ValueError("Invalid checkpoint signature")


def _unrank(j, cap, s, token):
    if token < 0:
        raise ValueError("Negative symbol")
    for k, lower, size in _blocks(j, cap, s):
        if token < size:
            tail = unrank_tail(token, j - k + 1, cap - lower)
            return (None,) * (k - 2) + tuple(y + lower for y in tail)
        token -= size
    raise ValueError("Symbol outside the final graph's codebook")


def encode(row_s, s, t):
    """Send a symbol using the checkpoint array alone and public times."""
    n = len(row_s)
    _domain(n, s, t)
    _, coords = snapshot(row_s, s)
    j = _completed(coords, t)
    if j < 2:
        return 0
    return _rank(coords, j, _cap(n, coords, j, t), s)


def recover(row_t, history, token, s, t):
    """Recover the canonical graph descriptor (word, masked coordinates) at s."""
    n = len(row_t)
    _domain(n, s, t)
    word, coords = snapshot(row_t, t)
    j = coords.count(None)
    if j < 2 and token != 0:
        raise ValueError("A constant symbol is required for this final graph")
    if not j:
        return word, coords
    if history is None:
        raise ValueError("Expected a detected first gap")
    gap, same = history
    if gap < 44 or gap % 2 or same != (word[0] == word[1]):
        raise ValueError("Inconsistent final history")
    d = (gap - 44) // 2
    first = None if base(1) + 2 * d <= s else d
    cap = _cap(n, coords, j, t)
    if d > cap:
        raise ValueError("First coordinate exceeds the final cap")
    tail = _unrank(j, cap, s, token) if j >= 2 else ()
    hidden = tail.count(None)
    if hidden and base(hidden + 1) + 2 * d > s:
        raise ValueError("History excludes the hidden prefix")
    if any(y is not None and y < d for y in tail):
        raise ValueError("History excludes the retained suffix")
    return word, (first,) + tail + coords[j:]


def candidate_classes(n, s, descriptor, final_history):
    """Yield the initial word and gaps compatible with a genuine recovered descriptor."""
    word, coords = descriptor
    ell = coords.count(None)
    if ell:
        d = (final_history[0] - 44) // 2
        cap = _cap(n, coords, ell, s)
        tails = combinations_with_replacement(range(d, cap + 1), ell - 1)
        schedules = ((d,) + tail + coords[ell:] for tail in tails)
    else:
        schedules = (coords,)
    for y in schedules:
        gaps = ((44 + 2 * y[0],) + tuple(32 + 2 * (b - a) for a, b in zip(y, y[1:]))) if y else ()
        yield word, gaps
