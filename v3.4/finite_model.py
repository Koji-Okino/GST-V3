"""Finite-array test helpers from GST v3.3 check.py (see SOURCES.csv)."""
from functools import lru_cache
from itertools import product

import numpy as np

from checkpoint import canonical_word
from observe import PERM, canonical_window
from v30_model import start


def inputs(n):
    yield (1,), (), ()
    upper = 2*((n-31)//2)
    m = 1
    while 44+32*(m-1) <= upper:
        words = sorted({canonical_word(w) for w in product((1,2,4), repeat=m+1)})
        def gap_lists(remaining, room, first):
            if remaining == 0:
                yield ()
            else:
                for g in range(first, room-32*(remaining-1)+1, 2):
                    for tail in gap_lists(remaining-1, room-g, 32):
                        yield (g,)+tail
        for gaps in gap_lists(m,upper,44):
            y = tuple((sum(gaps[:i])-44-32*(i-1))//2 for i in range(1,m+1))
            for w in words:
                yield w, gaps, y
        m += 1


def advance(rows):
    result = rows.copy()
    for lane in (1,2,4):
        near = sum(((rows & other) != 0).astype(np.uint8) for other in (1,2,4) if other!=lane)
        active = (rows & lane) != 0
        for shift in (-2,-1,1,2):
            near += np.roll(active, shift, axis=1)
        result ^= (lane*((near >= 2) & (near <= 4))).astype(np.uint8)
    return result


@lru_cache(maxsize=50000)
def orbit(row):
    n = len(row)
    ans = None
    for direction in (row, row[::-1]):
        for permutation in PERM:
            a = direction.translate(permutation)
            double = a+a
            test = min(double[i:i+n] for i in range(n))
            if ans is None or test < ans:
                ans = test
    return ans


def partition(items):
    ids = {}
    return tuple(ids.setdefault(k, len(ids)) for k in items)


def frames(n, cases, times):
    rows = np.array([start(n,w,g) for w,g,_ in cases], dtype=np.uint8)
    windows = np.arange(-17,24) % n
    history = (0,)*len(cases)
    result = {}
    for t in range(max(times)+1):
        history = partition((h, canonical_window(row)) for h,row in zip(history,rows[:,windows]))
        if t in times:
            labels = tuple((g[0],w[0]==w[1]) if g and t>=g[0]-13 else None for w,g,_ in cases)
            assert partition(labels) == history
            result[t] = (tuple(orbit(bytes(row)) for row in rows), history, labels)
        if t < max(times):
            rows = advance(rows)
    return result
