"""Aggregate the new exclusions after the checks in Sections 3 and 4."""

import limit
from pathlib import Path
from itertools import combinations
from collections import Counter
import json

data = Path(__file__).resolve().parents[1] / "data"
words = (data / "profiles143.txt").read_text().splitlines()
blocks = [(j,) for j in range(1, 6)] + list(combinations(range(1, 6), 2))
weights = {
    (w, c): int(x) for w in words for c, x in zip(blocks, w, strict=True) if x != "0"
}
assert len(words) == len(set(words)) == 964
assert Counter(weights.values()) == {1: 5503, 2: 4462, 3: 975}
a = [
    r
    for r in map(json.loads, (data / "choices149.jsonl").read_text().splitlines())
    if r["result"] == "open"
]


def key(r):
    return r["profile"], tuple(r["center"])


def group(r):
    return len(r["marks"])


def centers(R):
    return set(map(key, R))


assert len(a) == 173 and len(centers(a)) == 119
assert all(weights[key(r)] == 1 for r in a)
assert Counter(map(group, a)) == {6: 115, 8: 4, 9: 47, 10: 7}
encoded = []
for i, r in enumerate(a):
    n = group(r)
    assert len(r["center"]) == (1 if n == 6 else 2)
    r["result"] = {6: "singleton-six", 8: "pair-eight", 9: "pair-nine", 10: "open"}[n]
    encoded.append(json.dumps(r, separators=(",", ":")))
out = data / "choices150.jsonl"
assert encoded == out.read_text("ascii").splitlines() and len(set(encoded)) == 173
for n in (6, 8, 9, 10):
    arr = [r for r in a if group(r) == n]
    print(n, "marks, centers and choices:", len(centers(arr)), len(arr))
b = [r for r in a if r["result"] == "open"]
remaining = centers(b)
hist = Counter(sum((w, c) in remaining for c in blocks) for w in words)
assert hist == {0: 958, 1: 5, 2: 1}
assert len(remaining) == len(b) == 7
assert all(len(c) == 2 for w, c in remaining)
assert {key(r) for r in b if r["reflection"]} == {
    ("111101221221111", (1, 2)),
    ("111101221221111", (3, 4)),
}
certain = set(weights) - remaining
assert len(certain) == 10933
assert Counter(weights[k] for k in certain) == {1: 5496, 2: 4462, 3: 975}
print("Open centers per profile:", sorted(hist.items()))
print("Choices 173 -> 7, centers 119 -> 7. Necessarily birational 10933/10940.")
for r in b:
    print(*key(r), "reflection", r["reflection"])
