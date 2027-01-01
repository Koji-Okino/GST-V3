"""Cellwise-optimal horizon-independent checkpoint reads for 30 <= s <= 57.

The theorem has no ring-size bound. The enumerative reference encoder limits
each hidden layer to 4,096 saved states. It is not a large-instance codec.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations_with_replacement
from math import comb
from balanced import prefix_code
from checkpoint import base, budget, snapshot
from cells import masked, event_times
from adaptive import normalized_rank
from progressive import full_bits, prefix_bits

MAX_STATES = 4096


def domain(n, s, t):
    if n < 76 or not 30 <= s <= 57 or t < s:
        raise ValueError('Require N >= 76, 30 <= s <= 57, and t >= s')


def hidden_families(m, cap, storage):
    if m < 2 or cap < 0 or storage not in (54, 55, 56, 57):
        raise ValueError('Hidden-layer construction requires m>=2, B>=0, s=54..57')
    size = comb(cap+m-1, m-1)
    if size > MAX_STATES:
        raise ValueError('Reference enumeration exceeds 4,096 saved states')
    saved = tuple((None,) + tail for tail in
                  combinations_with_replacement(range(cap+1), m-1))
    families = []
    for d in range(2):
        cells = set()
        if 54 + 2*d <= storage and d <= cap:
            eligible = [(i, (d,) + state[1:]) for i, state in enumerate(saved)
                        if state[1] >= d]
            for t in event_times(m, cap, storage):
                groups = defaultdict(set)
                for i, coords in eligible:
                    groups[masked(coords, t)].add(i)
                cells.update(frozenset(c) for c in groups.values() if len(c)>1)
        families.append(tuple(sorted(cells, key=lambda c:(len(c),tuple(sorted(c))))))
    return saved, tuple(families)


@lru_cache(maxsize=128)
def table(m, cap, storage):
    storage -= storage % 2
    saved, families = hidden_families(m, cap, storage)
    labels, length = prefix_code(len(saved), *families)
    return dict(zip(saved, labels)), length


def symbol(n, s, coords):
    domain(n, s, s)
    if len(coords) <= 1:
        return 0
    if coords[0] is not None:
        return normalized_rank(coords, s)
    return table(len(coords), budget(n,len(coords)), s)[0][tuple(coords)]


def encode(row_s, s):
    domain(len(row_s), s, s)
    value = symbol(len(row_s), s, snapshot(row_s,s)[1])
    length = full_bits(len(row_s),s)
    assert 0 <= value < 1 << length
    return tuple(value >> i & 1 for i in range(length))


def cell(row_t, history, s, t, enumerate_states=True):
    n = len(row_t)
    domain(n,s,t)
    word, final = snapshot(row_t,t)
    j = final.count(None)
    if not j:
        return word, 1, (final,) if enumerate_states else None
    if history is None:
        raise ValueError('Missing completed-coordinate history')
    gap, same = history
    if gap < 44 or gap % 2 or same != (word[0] == word[1]):
        raise ValueError('Inconsistent history')
    d = (gap-44)//2
    first = None if base(1)+2*d <= s else d
    if j == 1:
        state = (first,) + final[1:]
        return word, 1, (state,) if enumerate_states else None
    upper = min(final[j] if j<len(final) else budget(n,len(final)), (t-base(j))//2)
    if upper < d:
        raise ValueError('Empty cell')
    cardinality = comb(upper-d+j-1,j-1)
    if not enumerate_states:
        return word, cardinality, None
    if cardinality > MAX_STATES:
        raise ValueError('Reference enumeration exceeds 4,096 cell states')
    states = tuple((first,) + tail + final[j:] for tail in
                   combinations_with_replacement(range(d,upper+1),j-1))
    return word, cardinality, states


def read_bits(row_t, history, s, t):
    return (cell(row_t,history,s,t,False)[1]-1).bit_length()


def recover(row_t, history, bits, s, t, mode='adaptive'):
    word, cardinality, states = cell(row_t,history,s,t)
    if mode not in ('adaptive','global'):
        raise ValueError('Unknown mode')
    length = ((cardinality-1).bit_length() if mode=='adaptive'
              else prefix_bits(len(row_t),s,t))
    if len(bits)!=length or any(v not in (0,1) for v in bits):
        raise ValueError('Wrong binary prefix')
    residue = sum(v<<i for i,v in enumerate(bits))
    lookup = _lookup(len(row_t),s,states,length)
    if residue not in lookup:
        raise ValueError('Prefix identifies no state')
    return word, lookup[residue]


@lru_cache(maxsize=32768)
def _lookup(n,s,states,length):
    lookup={symbol(n,s,state)%(1<<length):state for state in states}
    assert len(lookup)==len(states)
    return lookup
