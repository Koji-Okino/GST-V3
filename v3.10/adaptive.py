"""GST v3.6: decoder-selected prefix reads of one normalized checkpoint record.

The encoder uses only N, s and G_s. Read lengths may depend on G_t,H_t;
this is prefix access to stored bits, not a self-delimiting one-way protocol.
All graph inputs and history labels are promised genuine, as in v3.5.
"""
from functools import lru_cache
from checkpoint import base, budget, snapshot
from progressive import count, full_alphabet, full_bits, prefix_bits, unrank_signature
from late_checkpoint import candidate_classes


def _domain(n, s, t):
    if n < 76 or not 30 <= s <= t:
        raise ValueError('Require N >= 76 and 30 <= s <= t')


def shift_of(coords):
    return coords[0] if coords and coords[0] is not None else 0


def normalized_rank(coords, s):
    shift = shift_of(coords)
    return sum(count(i, y - shift - 1, s - 2 * shift)
               for i, y in enumerate(coords, 1) if i >= 2 and y is not None)


def encode(row_s, s):
    n = len(row_s)
    _domain(n, s, s)
    _, coords = snapshot(row_s, s)
    rank = normalized_rank(coords, s)
    assert 0 <= rank < full_alphabet(n, s)
    return tuple((rank >> i) & 1 for i in range(full_bits(n, s)))


def cell_info(row_t, history, s, t):
    row_key = row_t if isinstance(row_t, bytes) else tuple(row_t)
    history_key = None if history is None else tuple(history)
    return _cell_info(row_key, history_key, s, t).copy()


@lru_cache(maxsize=32768)
def _cell_info(row_t, history, s, t):
    n = len(row_t)
    _domain(n, s, t)
    word, coords = snapshot(row_t, t)
    j = coords.count(None)
    if j == 0:
        return dict(word=word, coords=coords, completed=0, d=None,
                    shift=shift_of(coords), cap=None, offset=normalized_rank(coords, s),
                    width=1, cardinality=1, read_bits=0, lower_bits=0)
    if history is None:
        raise ValueError('A completed first coordinate requires its history label')
    gap, same = history
    if gap < 44 or gap % 2 or same != (word[0] == word[1]):
        raise ValueError('Inconsistent history label')
    d = (gap - 44) // 2
    shift = d if base(1) + 2 * d > s else 0
    u = s - 2 * shift
    offset = sum(count(i, y - shift - 1, u)
                 for i, y in enumerate(coords, 1) if i >= 2 and i > j)
    cap = None
    width = cardinality = 1
    if j >= 2:
        upper = coords[j] if j < len(coords) else budget(n, len(coords))
        cap = min(upper, (t - base(j)) // 2)
        if d > cap:
            raise ValueError('First coordinate exceeds the cap')
        width = count(j, cap - shift, u)
        cardinality = count(j, cap - d, s - 2 * d)
    return dict(word=word, coords=coords, completed=j, d=d, shift=shift,
                cap=cap, offset=offset, width=width, cardinality=cardinality,
                read_bits=(width - 1).bit_length(), lower_bits=(cardinality - 1).bit_length())


def read_bits(row_t, history, s, t):
    return cell_info(row_t, history, s, t)['read_bits']


def recover(row_t, history, bits, s, t, mode='adaptive'):
    info = cell_info(row_t, history, s, t)
    if mode not in ('adaptive', 'global'):
        raise ValueError('mode must be adaptive or global')
    length = info['read_bits'] if mode == 'adaptive' else prefix_bits(len(row_t), s, t)
    if len(bits) != length or any(bit not in (0, 1) for bit in bits):
        raise ValueError('Wrong prefix length or alphabet')
    residue = sum(bit << i for i, bit in enumerate(bits))
    lo = info['offset']
    rank = lo + (residue - lo) % (1 << length)
    if rank >= lo + info['width']:
        raise ValueError('No rank in the enclosing interval')
    j, coords = info['completed'], info['coords']
    if j == 0:
        return info['word'], coords
    d, shift = info['d'], info['shift']
    tail = unrank_signature(j, info['cap'] - shift, s - 2 * shift, rank - lo) if j >= 2 else ()
    tail = tuple(None if y is None else y + shift for y in tail)
    first = None if base(1) + 2 * d <= s else d
    return info['word'], (first,) + tail + coords[j:]


def minimum_residue_bits(ranks):
    """Shortest prefix injective on a supplied finite set of distinct ranks.

    This diagnostic enumerates the set. It is not the arithmetic read_bits API.
    """
    ranks = set(ranks)
    if not ranks or min(ranks) < 0:
        raise ValueError('Require a nonempty set of nonnegative ranks')
    b = (len(ranks) - 1).bit_length()
    while len({r % (1 << b) for r in ranks}) != len(ranks):
        b += 1
    return b
