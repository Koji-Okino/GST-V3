"""Cellwise-optimal prefix reading when the decoder horizon is public at storage.

The mathematical chain construction is general. This reference API deliberately
uses the small classified domain N=76..152 and enumerates signatures.
"""
from functools import lru_cache
from itertools import combinations_with_replacement
from cells import masked, cell_signatures, order_key
from checkpoint import base, budget, snapshot
from joint import candidates
from progressive import prefix_bits


@lru_cache(maxsize=10000)
def hidden_order(m, cap, s, t, final):
    maximum_d = {}
    for y in combinations_with_replacement(range(cap+1), m):
        if base(1) + 2*y[0] <= s and masked(y, t) == final:
            saved = masked(y, s)
            maximum_d[saved] = max(maximum_d.get(saved, -1), y[0])
    ordered = sorted(maximum_d, key=lambda v: (-maximum_d[v], order_key(v)))
    return {v: i for i, v in enumerate(ordered)}


def symbol(n, s, t, coords):
    if not 76 <= n <= 152 or not 30 <= s <= t:
        raise ValueError('Require 76 <= N <= 152 and 30 <= s <= t')
    m = len(coords)
    if m <= 1:
        return 0
    final = tuple(None if y is None or base(i)+2*y <= t else y
                  for i, y in enumerate(coords, 1))
    cap = budget(n, m)
    if coords[0] is None:
        return hidden_order(m, cap, s, t, final)[coords]
    cell = cell_signatures(m, cap, s, t, coords[0], final)
    return cell.index(coords)


def encode(row_s, s, t):
    n = len(row_s)
    value = symbol(n, s, t, snapshot(row_s, s)[1])
    length = prefix_bits(n, s, t)
    assert value < 1 << length
    return tuple((value >> i) & 1 for i in range(length))


def recover(row_t, history, bits, s, t):
    word, values = candidates(row_t, history, s, t)
    length = (len(values)-1).bit_length()
    if len(bits) != length or any(b not in (0, 1) for b in bits):
        raise ValueError('Wrong binary prefix')
    residue = sum(bit << i for i, bit in enumerate(bits))
    lookup = _recovery_table(len(row_t), s, t, values)
    if residue not in lookup:
        raise ValueError('Prefix does not identify one checkpoint')
    return word, lookup[residue]


@lru_cache(maxsize=32768)
def _recovery_table(n, s, t, values):
    lookup = {symbol(n, s, t, v): v for v in values}
    assert set(lookup) == set(range(len(values)))
    return lookup
