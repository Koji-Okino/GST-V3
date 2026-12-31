from pathlib import Path
import sys
from runpy import run_path

code = Path(__file__).resolve().parent
run_path(str(code / "limit.py"))
sys.path.insert(0, str(code))
import real183 as f
import orders183 as b
from collections import Counter, defaultdict


def mask(a):
    return "".join(str(i + 1) for i in range(5) if a & (1 << i))


def symbol(e):
    k, a, d = e
    if k == "L":
        return k + "".join(sorted((mask(a), mask(d))))
    return k + mask(a) + mask(d)


def unpack(q):
    return tuple(sorted(symbol(e) for e in q))


def canonical(h):
    return tuple(
        (
            symbol(e),
            "".join(mask(i) for i in b.ORDERS[s & b.REV]),
            1 if s & b.U else -1,
            1 if s & b.PS else -1,
        )
        for e, s in h
    )


for p in f.PROFILES:
    w = dict(zip(b.LABELS, map(int, p[:5])))
    af = list(f.allocations(15, p))
    ab = list(b.all_allocations(p))
    assert Counter(tuple(sorted(q.elements())) for q in af) == Counter(
        unpack(q) for q in ab
    )
    mf = defaultdict(list)
    mb = defaultdict(list)
    raw = defaultdict(list)
    for key, q in f.allocs(p, af):
        mf[key].append(tuple(sorted(q.elements())))
    for q in ab:
        for k, a, r in b.multisets(w, q):
            mb[(mask(k), mask(a), unpack(r))].append(unpack(q))
            raw[(mask(k), mask(a), unpack(r))].append(q)
    assert mf.keys() == mb.keys() and all(Counter(mf[k]) == Counter(mb[k]) for k in mf)
    y = b.Rat({"011222433322332": -72, "011223433322232": -1}.get(p, -63), 1000)
    done = set()
    for q in ab:
        for k, a, r in b.multisets(w, q):
            key = mask(k), mask(a), unpack(r)
            if key in done:
                continue
            done.add(key)
            cf = Counter(tuple(h) for h in f.paths(*key, p[0] == "0"))
            cb = Counter()
            for h in b.backward(k, a, r, p[0] == "0"):
                fh = canonical(h)
                cb[fh] += 1
                for alloc, bq in zip(mb[key], raw[key], strict=True):
                    fq = Counter(alloc)
                    reason = (
                        0
                        if not f.filter1(fh, key[1], p)
                        else (
                            1
                            if f.reciprocal(fh, fq)
                            else 2 if f.variation(fh, fq, p, y) > 0 else 3
                        )
                    )
                    assert reason == b.classify(h, a, w, bq, y)
            assert cf == cb
    print(p, "exact sets checked", flush=True)
