"""One whole-graph checkpoint in the separated GST family. Python 3.10+.

Rows are promised cyclic arrays of octal digits. Both times and N are public.
A finite observed history is represented by None (no detection) or (D1, same).
The decoded initial class is (lane word in order of first use, gap vector).
"""
from math import comb
from v30_model import read


def budget(n, m):
    return (2*((n-31)//2) - 44 - 32*(m-1))//2


def base(i):
    return 32 + 22*i


def lossless(n, s):
    if n < 76 or s < 30:
        raise ValueError('Require N >= 76 and checkpoint s >= 30')
    return n <= 108 or s <= 77


def alphabet(n, t):
    """Sharp size at a feasible checkpoint for decoding at public time t."""
    if n < 76 or t < 30:
        raise ValueError('Require N >= 76 and t >= 30')
    best = 1
    ell = 2
    while budget(n, ell) >= 0 and base(ell) <= t:
        cap = min(budget(n, ell), (t-base(ell))//2)
        best = max(best, comb(cap+ell-1, ell-1))
        ell += 1
    return best


def first_loss(n, y):
    """First ambiguous checkpoint for this promised input, or None."""
    if len(y) < 2 or y[0] == budget(n, len(y)):
        return None
    d = y[0]
    if y[1] > d:
        return base(2) + 2*y[1]
    plateau = next((i for i, v in enumerate(y) if v > d), len(y))
    return base(plateau) + 2*d + 2


def canonical_word(word):
    mapping = dict(zip(dict.fromkeys(word), (1, 2, 4)))
    return tuple(mapping[q] for q in word)


def snapshot(row, time):
    """Ordered word and completed/unfinished excesses, using only the row."""
    if time < 30 or len(row) < 76:
        raise ValueError('Outside the stated observation domain')
    _, _, _, word, starts = read(list(row))
    coordinates = []
    for i, rel in enumerate(starts[1:], 1):
        if rel is None:
            coordinates.append(None)
        else:
            delta = time+rel+20-base(i)
            if delta % 2:
                raise ValueError('Snapshot inconsistent with supplied time')
            coordinates.append(delta//2)
    return canonical_word(word), tuple(coordinates)


def rank_tail(tail):
    """Zero-based colex rank for a weakly increasing nonnegative tuple."""
    return sum(comb(value+i-1, i) for i, value in enumerate(tail, 1))


def unrank_tail(rank, length, cap):
    if rank < 0 or rank >= comb(cap+length, length):
        raise ValueError('Rank outside this column')
    result = [0]*length
    high = cap+length-1
    for i in range(length, 0, -1):
        low = i-1
        while low < high:
            middle = (low+high+1)//2
            if comb(middle, i) <= rank:
                low = middle
            else:
                high = middle-1
        result[i-1] = low-i+1
        rank -= comb(low, i)
        high = low-1
    return tuple(result)


def encode(row_s, s, t):
    """One symbol computed from the checkpoint, without using local history."""
    if t < s or not lossless(len(row_s), s):
        raise ValueError('No universal code at these times')
    if len(row_s) <= 108:
        return 0
    _, y = snapshot(row_s, s)
    tail = []
    for i, value in enumerate(y[1:], 2):
        # At feasible s, a missing coordinate of index >=2 can only be y2=0.
        value = 0 if value is None else value
        if base(i)+2*value > t:
            break
        tail.append(value)
    return rank_tail(tail)


def decode(row_t, t, history, symbol):
    """Recover the class from the final graph, finite history label and symbol."""
    word, y = snapshot(row_t, t)
    m = len(y)
    ell = y.count(None)
    if symbol < 0 or symbol >= alphabet(len(row_t), t):
        raise ValueError('Symbol outside the alphabet')
    if ell:
        if history is None:
            raise ValueError('The first gap must already be detected')
        first_gap, same = history
        if same != (word[0] == word[1]) or (first_gap-44) % 2:
            raise ValueError('History inconsistent with word or parity')
        d = (first_gap-44)//2
        z = y[ell] if ell < m else budget(len(row_t), m)
        cap = min(z, (t-base(ell))//2)
        tail = unrank_tail(symbol, ell-1, cap)
        if not 0 <= d <= (tail[0] if tail else cap):
            raise ValueError('Inconsistent first gap and symbol')
        y = (d,) + tail + y[ell:]
    elif symbol != 0:
        raise ValueError('A singleton requires the default symbol')
    gaps = ((44+2*y[0],) + tuple(32+2*(b-a) for a,b in zip(y,y[1:]))) if m else ()
    expected = None if not m or t < gaps[0]-13 else (gaps[0], word[0]==word[1])
    if expected != history:
        raise ValueError('History inconsistent with recovered class')
    return word, gaps


if __name__ == '__main__':
    from v30_model import start, jump
    initial = start(120, (1, 2, 4), (48, 36))
    s, t = 77, 98
    token = encode(jump(initial, s), s, t)
    print('Checkpoint symbol:', token, 'of', alphabet(120, t))
    print('Recovered class:', decode(jump(initial, t), t, (48, False), token))
