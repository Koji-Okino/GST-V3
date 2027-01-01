"""Exact finite cells of the inherited coordinate model; no graph simulation.

Public storage times are >=30. None means a completed coordinate. A history
label is represented here by d=y1; its word-dependent flag is fixed separately.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations_with_replacement
from checkpoint import base


def masked(y, time):
    return tuple(None if base(i) + 2*v <= time else v
                 for i, v in enumerate(y, 1))


def order_key(signature):
    return tuple(-1 if value is None else value for value in signature)


def storage_representatives(m, cap):
    return [30] + list(range(54, base(m) + 2*cap + 1, 2))


def event_times(m, cap, storage):
    return sorted({storage} | {base(i) + 2*v
                              for i in range(1, m+1)
                              for v in range(cap+1)
                              if base(i) + 2*v >= storage})


@lru_cache(maxsize=512)
def hidden_problem(m, cap, storage):
    """All cells whose first coordinate has already vanished at storage.

    Distinct identical non-singleton sets are stored once, with their first
    (time,d,final-signature) witness. Later duplicate cells impose the same
    prefix constraint. Return immutable signatures and cell records.
    """
    schedules = [y for y in combinations_with_replacement(range(cap+1), m)
                 if base(1) + 2*y[0] <= storage]
    saved = tuple(sorted({masked(y, storage) for y in schedules}, key=order_key))
    ids = {a: i for i, a in enumerate(saved)}
    cells = {}
    for time in event_times(m, cap, storage):
        groups = defaultdict(set)
        for y in schedules:
            groups[y[0], masked(y, time)].add(ids[masked(y, storage)])
        for (d, final), vertices in groups.items():
            if len(vertices) > 1:
                cells.setdefault(tuple(sorted(vertices)), (time, d, final))
    records = tuple((v, *meta) for v, meta in sorted(cells.items(),
                    key=lambda p: (len(p[0]), p[0])))
    return saved, records


@lru_cache(maxsize=10000)
def cell_signatures(m, cap, storage, time, d, final):
    """All saved signatures in one genuine fixed-word decoder cell."""
    return tuple(sorted({masked(y, storage)
                        for y in combinations_with_replacement(range(cap+1), m)
                        if y[0] == d and masked(y, time) == final}, key=order_key))
