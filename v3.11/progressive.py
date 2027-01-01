"""One checkpoint bitstream, optimal fixed-length prefixes at every final time.

Python 3.10+. The bits are sent LEAST SIGNIFICANT FIRST. N and s are public;
encode has no final-time or history argument. The graph/array APIs have the
same promised-input convention as GST v3.4. Lengths depend only on N,s,t.
"""
from functools import lru_cache

from checkpoint import base, budget, snapshot
from late_checkpoint import alphabet, candidate_classes, signature_count


def _domain(n, s, t):
    if n < 76 or not 30 <= s <= t:
        raise ValueError('Require N >= 76 and 30 <= s <= t')


@lru_cache(maxsize=100000)
def count(j, cap, s):
    """P_j(cap,s); negative caps have no tuples, j<=1 has one empty tuple."""
    return 0 if cap < 0 else signature_count(j, cap, s)


@lru_cache(maxsize=10000)
def full_alphabet(n, s):
    _domain(n, s, s)
    best, j = 1, 2
    while budget(n, j) >= 0:
        best = max(best, count(j, budget(n, j), s))
        j += 1
    return best


def full_bits(n, s):
    return (full_alphabet(n, s) - 1).bit_length()


def prefix_bits(n, s, t):
    return (alphabet(n, s, t) - 1).bit_length()


def rank_signature(coords, s):
    """Colexicographic rank of the masked coordinates of indices 2..m."""
    return sum(count(i, y - 1, s) for i, y in enumerate(coords, 1)
               if i >= 2 and y is not None)


def unrank_signature(j, cap, s, rank):
    """Return masked coordinates 2..j, in increasing index order."""
    if not 0 <= rank < count(j, cap, s):
        raise ValueError('Rank outside the codebook')
    result = [None] * max(0, j - 1)
    for i in range(j, 1, -1):
        if base(i) <= s and rank == 0:
            break  # The first member is the completely hidden prefix.
        low = max(0, (s - base(i)) // 2 + 1)
        high = cap
        while low < high:
            middle = (low + high) // 2
            if count(i, middle, s) > rank:
                high = middle
            else:
                low = middle + 1
        value = low
        rank -= count(i, value - 1, s)
        result[i - 2] = value
        cap = value
    assert rank == 0
    return tuple(result)


def encode(row_s, s):
    """Freeze a full bitstream at s, without knowing t or local history."""
    n = len(row_s)
    _domain(n, s, s)
    _, coords = snapshot(row_s, s)
    rank = rank_signature(coords, s)
    length = full_bits(n, s)
    assert 0 <= rank < full_alphabet(n, s)
    return tuple((rank >> i) & 1 for i in range(length))


def _interval(n, coords, s, t):
    j = coords.count(None)
    lower = sum(count(i, y - 1, s) for i, y in enumerate(coords, 1)
                if i >= 2 and i > j)
    if j < 2:
        return lower, 1, j, None
    upper = coords[j] if j < len(coords) else budget(n, len(coords))
    cap = min(upper, (t - base(j)) // 2)
    return lower, count(j, cap, s), j, cap


def rank_interval(row_t, s, t):
    """The enclosing d=0 rank interval determined by the final graph."""
    _domain(len(row_t), s, t)
    _, coords = snapshot(row_t, t)
    lower, width, _, _ = _interval(len(row_t), coords, s, t)
    return lower, width


def recover(row_t, history, bits, s, t):
    """Recover G_s up to isomorphism from its optimal stream prefix."""
    n = len(row_t)
    _domain(n, s, t)
    length = prefix_bits(n, s, t)
    if len(bits) != length or any(bit not in (0, 1) for bit in bits):
        raise ValueError('Wrong binary prefix length or alphabet')
    residue = sum(bit << i for i, bit in enumerate(bits))
    word, coords = snapshot(row_t, t)
    lower, width, j, cap = _interval(n, coords, s, t)
    rank = lower + (residue - lower) % (1 << length)
    if rank >= lower + width:
        raise ValueError('Prefix has no rank in the final interval')
    if j == 0:
        return word, coords
    if history is None:
        raise ValueError('A completed first coordinate needs its history label')
    gap, same = history
    if gap < 44 or gap % 2 or same != (word[0] == word[1]):
        raise ValueError('Inconsistent history label')
    d = (gap - 44) // 2
    first = None if base(1) + 2 * d <= s else d
    tail = unrank_signature(j, cap, s, rank - lower) if j >= 2 else ()
    hidden = tail.count(None)
    if hidden and base(hidden + 1) + 2 * d > s:
        raise ValueError('History excludes the hidden prefix')
    if any(y is not None and y < d for y in tail):
        raise ValueError('History excludes the visible suffix')
    return word, (first,) + tail + coords[j:]
