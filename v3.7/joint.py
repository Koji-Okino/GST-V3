"""Horizon-independent, cellwise-optimal records on the classified ring range.

N=76..152. No such record exists at N=151,152 and s=78,79. Else the supplied
finite witnesses, the one-coordinate interval code and v3.6 normalization
give a record of the globally minimum full length. Genuine inputs are promised.
The finite decoder enumerates candidate signatures; it is not a large-N codec.
"""
import json
from functools import lru_cache
from pathlib import Path
from adaptive import normalized_rank
from cells import cell_signatures, hidden_problem, masked
from checkpoint import base, budget, snapshot
from progressive import full_bits, prefix_bits, rank_signature

ROOT = Path(__file__).resolve().parent


def possible(n, s):
    if not 76 <= n <= 152 or s < 30:
        raise ValueError('Classified API domain: 76 <= N <= 152 and s >= 30')
    return not (n >= 151 and s in (78, 79))


@lru_cache(maxsize=256)
def table(cap, storage):
    representative = min(storage - storage % 2, base(3) + 2*cap)
    catalog = json.loads((ROOT / 'catalog.json').read_text())
    record, = [r for r in catalog if r['cap'] == cap and r['storage'] == representative]
    if record['labels'] is None:
        raise ValueError('No simultaneously cellwise-optimal prefix record exists')
    saved, _ = hidden_problem(3, cap, representative)
    return dict(zip(saved, record['labels']))


def symbol(n, s, coords):
    if not possible(n, s):
        raise ValueError('No simultaneously cellwise-optimal prefix record exists')
    m = len(coords)
    if m <= 1:
        return 0
    if m == 2:
        return rank_signature(coords, s)
    assert m == 3
    if coords[0] is not None:
        return normalized_rank(coords, s)
    return table(budget(n, 3), s)[coords]


def encode(row_s, s):
    n = len(row_s)
    _, coords = snapshot(row_s, s)
    value = symbol(n, s, coords)
    length = full_bits(n, s)
    assert 0 <= value < 1 << length
    return tuple((value >> i) & 1 for i in range(length))


def candidates(row_t, history, s, t):
    key = row_t if isinstance(row_t, bytes) else bytes(row_t)
    label = None if history is None else tuple(history)
    return _candidates(key, label, s, t)


@lru_cache(maxsize=32768)
def _candidates(row_t, history, s, t):
    n = len(row_t)
    if not 76 <= n <= 152 or not 30 <= s <= t:
        raise ValueError('Require 76 <= N <= 152 and 30 <= s <= t')
    word, final = snapshot(row_t, t)
    if not final:
        return word, ((),)
    if final[0] is not None:
        d = final[0]
    else:
        if history is None:
            raise ValueError('Missing history')
        gap, same = history
        if gap < 44 or gap % 2 or same != (word[0] == word[1]):
            raise ValueError('Inconsistent history')
        d = (gap - 44) // 2
    values = cell_signatures(len(final), budget(n, len(final)), s, t, d, final)
    if not values:
        raise ValueError('Empty decoder cell')
    return word, values


def read_bits(row_t, history, s, t):
    if not possible(len(row_t), s):
        raise ValueError('No jointly optimal code at this storage time')
    return (len(candidates(row_t, history, s, t)[1])-1).bit_length()


def recover(row_t, history, bits, s, t, mode='adaptive'):
    n = len(row_t)
    if not possible(n, s):
        raise ValueError('No jointly optimal code at this storage time')
    word, values = candidates(row_t, history, s, t)
    if mode not in ('adaptive', 'global'):
        raise ValueError('Unknown mode')
    length = (len(values)-1).bit_length() if mode == 'adaptive' else prefix_bits(n, s, t)
    if len(bits) != length or any(b not in (0, 1) for b in bits):
        raise ValueError('Wrong binary prefix')
    residue = sum(bit << i for i, bit in enumerate(bits))
    lookup = _recovery_table(n, s, values, length)
    if residue not in lookup:
        raise ValueError('Prefix does not identify one checkpoint')
    return word, lookup[residue]


@lru_cache(maxsize=32768)
def _recovery_table(n, s, values, length):
    lookup = {symbol(n, s, v) % (1 << length): v for v in values}
    assert len(lookup) == len(values)
    return lookup
