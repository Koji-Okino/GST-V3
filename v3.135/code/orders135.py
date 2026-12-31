"""Check the inherited words, the published lists and error detection."""

import limit
import hashlib, re
from collections import Counter
from itertools import permutations
import cubic135 as c
from dense135 import check as dense

digest = hashlib.sha256((c.root / "data/orders134.json").read_bytes()).hexdigest()
assert digest == "031e1dfe43f730bcbd0233797a1375fae60d3a6d34a4b924354c9874982611b8"
profile = {s: 1 + (a in c.quadratic) for a, s in c.blocks.items()}


def permute(p, s):
    return "".join(sorted(p[int(i) - 1] for i in s))


assert [
    "".join(p)
    for p in permutations("12345")
    if {permute(p, s): d for s, d in profile.items()} == profile
] == ["12345", "21435"]
orig, certs, surv = map(c.data, ("orders134", "cubic135", "orders135"))
assert len({w for _, w, _ in orig}) == len(orig) == 35
for seed, w, d in orig:
    assert all(any(b[x] for x in w.upper() if x != d) for v, b, e in c.rows)
    assert w.upper().count(d) == 1 and d in c.quadratic
    assert all(
        w.upper().count(x) in ([1] if x == d or x not in c.quadratic else [0, 2])
        for x in c.blocks
    )
assert Counter(len(w) for _, w, _ in orig) == {6: 12, 8: 23}
excluded = [r[:3] for r in certs]
assert len(excluded) == 11 and all(len(w) == 8 for _, w, _ in excluded)
assert excluded == [r for r in orig if r not in surv]
assert surv == [r for r in orig if r not in excluded]
assert len(surv) == 24
print("35 inherited words. All 165 rows have a finite visible mark in each word.")
text = (c.root / "paper.tex").read_text(encoding="utf8")
eq = re.findall(r"\\\[\n(.*?)\n\\\]", text, re.S)
for n, rows in ((15, excluded), (16, surv)):
    assert re.findall(r"\\mathtt\{([A-Za-z]+)\}", eq[n - 1]) == [w for i, w, d in rows]
    for i, w, d in rows:
        if n == 16 and next(p for j, p, q in rows if j == i) != w:
            continue
        assert str(i) + r"&\mathtt{" + w + "}" in eq[n - 1]
for k, expected in ((6, [0, 1, 3, 1, 3, 2, 2]), (8, [0, 0, 1, 0, 6, 2, 3])):
    counts = Counter(d for _, w, d in surv if len(w) == k)
    assert [counts[q] for q in c.quadratic] == expected
    print("Marks", k, c.quadratic, *expected, "total", sum(counts.values()))
left = {w for _, w, d in surv}
pairs = sorted({tuple(sorted((w, c.reflect(w)))) for w in left if c.reflect(w) in left})
assert len(pairs) == 6 and len(set(sum(pairs, ()))) == 12
assert all(c.reflect(x) == y and c.reflect(y) == x and len(x) == 6 for x, y in pairs)
assert ("AGkbHM", "AGkbMJ") in pairs
for pair in pairs:
    print("Pair", *pair)
print("At most", len(left) - len(pairs), "reflection classes.")
tot = []
for i, w, d, x, weights in certs:
    ns, ne, a, b = c.check(w, d, x, weights)
    assert "&".join(map(str, [i, r"\mathtt{" + w + "}", d, a, b])) in eq[14]
    tot.append((ns, ne, a, b))
    damaged = [[weights[0][0], weights[0][1] + 1], *weights[1:]]
    for check in (c.check, dense):
        try:
            check(w, d, x, damaged)
        except AssertionError:
            pass
        else:
            raise RuntimeError(w + " damaged certificate accepted")
assert list(map(sum, zip(*tot))) == [11266, 3768, 2025, 3199]
print("Order tables agree. Both checks rejected all eleven altered certificates.")
