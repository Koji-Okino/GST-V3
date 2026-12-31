"""Recount the projections by matching labelled height copies.
Apply the exclusions of v3.148 and v3.149 as theorems. This checks enumeration and
aggregation independently of the primary count, not the elimination proofs.
"""

import limit
from collections import Counter
from itertools import product
from packets147 import (
    projection_trials,
    matchings,
    trace_status,
    conic_obstruction,
    reflection_obstruction,
    profiles,
)


import json
from pathlib import Path


def record(word, center, m, h, pairs, reflection):
    """Serialize one projection choice, with paper labels numbered from one."""
    info = dict(
        profile=word,
        center=list(center),
        reflection=reflection,
        result="excluded" if len(m) == 7 else "open",
        marks=[
            [list(q), m[q], h[q].get(0, 0), h[q].get(1, 0), sorted(pairs[q])]
            for q in sorted(m)
        ],
    )
    return json.dumps(info, separators=(",", ":"))


def compare(data):
    assert len(data) == len(set(data)) == 361
    path = Path(__file__).resolve().parents[1] / "data" / "choices149.jsonl"
    assert sorted(data) == path.read_text(encoding="ascii").splitlines()
    print("All 361 choice records match.")


def recount():

    data_out = []
    initial, prior, dropped, left = Counter(), Counter(), Counter(), Counter()
    state_by_center = {}
    marks_per_center = {}
    split_counts = Counter()
    for word, center, m, heights in projection_trials():
        key = word, center
        size = len(center)
        options = [
            matchings(m[q], heights[q].get(0, 0), heights[q].get(1, 0)) for q in m
        ]
        for packet in product(*options):
            data = dict(zip(m, packet, strict=True))
            rows = tuple(sorted(q + (s,) for q in m for s in data[q]))
            if sum(s != 1 for *_, s in rows) > 4:
                continue
            state, kernel = trace_status(rows, heights)
            if not state or conic_obstruction(size, m, heights, data):
                continue
            if reflection_obstruction(m, heights, kernel):
                continue
            initial[key] += 1
            if size == 1 and sum(m.values()) == 10:
                assert len(m) == 7
                continue
            prior[key] += 1
            data_out.append(record(word, center, m, heights, data, state == "B"))
            if len(m) == 7:
                dropped[size] += 1
                continue
            assert (size == 1 and len(m) == 6) or (size == 2 and len(m) >= 8)
            assert marks_per_center.setdefault(key, len(m)) == len(m)
            split_counts[size, len(m)] += 1
            left[key] += 1
            state_by_center[key] = min(state, state_by_center.get(key, state))

    compare(data_out)
    assert len(initial) == 434 and sum(initial.values()) == 1091
    assert len(prior) == 249 and sum(prior.values()) == 361
    assert Counter(len(c) for w, c in prior) == {1: 184, 2: 65}
    assert dropped == {1: 176, 2: 12}
    assert sum(left.values()) == 173 and len(left) == 119
    counts = Counter(len(c) for w, c in left)
    assert counts == {1: 65, 2: 54}
    assert {i: sum(n for (w, c), n in left.items() if len(c) == i) for i in (1, 2)} == {
        1: 115,
        2: 58,
    }
    open_per_word = Counter(w for w, c in left)
    hist = Counter(open_per_word[w] for w in profiles)
    assert hist == {0: 855, 1: 101, 2: 6, 3: 2}
    reflections = {key for key, status in state_by_center.items() if status == "B"}
    assert reflections == {
        ("111101221221111", (1, 2)),
        ("111101221221111", (3, 4)),
        ("111110122111221", (1, 3)),
        ("210001122232101", (4, 5)),
        ("210001221222111", (3, 4)),
    }
    total = sum(sum(s != "0" for s in w) for w in profiles)
    assert total == 10940 and total - len(left) == 10821
    subdivisions = Counter((len(c), n) for (w, c), n in marks_per_center.items())
    assert subdivisions == {(1, 6): 65, (2, 8): 4, (2, 9): 43, (2, 10): 7}
    assert split_counts == {(1, 6): 115, (2, 8): 4, (2, 9): 47, (2, 10): 7}
    single = {w for w, c in left if len(c) == 1}
    pair = {w for w, c in left if len(c) == 2}
    assert (len(single), len(pair), len(single | pair)) == (65, 44, 109)
    assert single.isdisjoint(pair)
    assert Counter(int(x) for w in profiles for x in w if x != "0") == {
        1: 5503,
        2: 4462,
        3: 975,
    }
    print("Pairing count: 361 choices to 173, 249 centers to 119.")
    print("Remaining singleton and pair centers:", counts[1], counts[2])
    print("Profiles by number of open centers:", sorted(hist.items()))
    print("Necessarily birational:", total - len(left), "of", total)
    print("Remaining reflection centers:", sorted(reflections))
    print(
        "By mark count (marks, centers, choices):",
        [(k[1], subdivisions[k], split_counts[k]) for k in sorted(subdivisions)],
    )
    print("109 profiles with open centers: 65 singleton only and 44 pair only.")


if __name__ == "__main__":
    recount()
