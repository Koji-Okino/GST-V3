"""Supplementary finite check for the star profile 111122241342423.

Run python -B code/star185.py from the distribution root. The two v3.183
files sit beside this file, byte-for-byte unchanged. Import only their
allocation and traversal routines, which use the same geometric rules.
Do not apply their later degree-two, reciprocal-sum or level filters.
The two partial-fraction contradictions are implemented separately on
ordered strings and comparison bits. Compare full states with multiplicity.
This is a finite cross-check of the analytic argument.
"""
from pathlib import Path
from runpy import run_path

here = Path(__file__).resolve().parent
run_path(str(here / "limit.py"))
from collections import Counter
from hashlib import sha256

from types import SimpleNamespace
forward = SimpleNamespace(**run_path(str(here / "real183.py")))
reverse = SimpleNamespace(**run_path(str(here / "orders183.py")))

PROFILE = "111122241342423"


def string_tests(history, full):
    # Set S4 at infinity. Read S_i and S_j in increasing order.
    events = [t for t, order, u, psi in history]
    start = events.index("S4")
    cycle = events[start:] + events[:start]
    i, j = sorted("23", key=lambda k: cycle.index("S" + k))

    def sign(k, other):
        # Sign of (lambda_4 - lambda_other)/dt at S_k.
        order = history[events.index("S" + k)][1]
        assert k in (order[0], order[-1])
        eps = 1 if order[-1] == k else -1
        return -eps * (1 if order.index("4") > order.index(other) else -1)

    # P5 has two roots with the same real part if it has a nonreal
    # conjugate pair or one real root of multiplicity two (an X mark).
    same_real_part = sum(t in ("D45", "Y45") for t in events) < 2
    real = same_real_part and sign(i, j) > 0 and sign(j, i) < 0

    # At R the singleton residue is zero. At S it is negative if the
    # incoming sign of u is positive. The excess is carried by D,X,Y.
    good = sum(t == "R5" or (t == "S5" and u == 1)
               for t, order, u, psi in history)
    nonreal = sum(t[0] in "DXY" for t in events) < sum(
        t[0] in "DXY" for t in full.elements())
    return real, good == 2 and nonreal


def bit_tests(history, full):
    # Labels in this representation are powers of two. In particular,
    # an inversion on the pair {4,j}, j=2 or 3, means f_4 > f_j.
    one, two, three, four, five = reverse.LABELS
    pos = {a: i for i, ((k, a, b), state) in enumerate(history)
           if k == "S" and a != five}
    assert len(pos) == 4
    i, j = two, three
    if (pos[i]-pos[four]) % len(history) > (pos[j]-pos[four]) % len(history):
        i, j = j, i

    def positive(k, other):
        state = history[pos[k]][1]
        # The isolated k is largest exactly when it is above label 1.
        high = bool(state & reverse.BITS[k | one])
        above = bool(state & reverse.BITS[four | other])
        return high != above

    # Count distinct real roots of each of the three quadratics and
    # identify conjugate pairs by their missing total multiplicity.
    roots = Counter()
    mass = Counter()
    total = Counter()
    singleton = []
    for k, a, b in full:
        if k in reverse.ORD:
            h, l = reverse.ORD[k]
            if h > l:
                total[a] += h-l
    assert total == {two | four: 2, three | four: 2, five | four: 2}
    for (k, a, b), state in history:
        if k in reverse.ORD:
            h, l = reverse.ORD[k]
            if h > l:
                roots[a] += 1
                mass[a] += h-l
        if k in reverse.SING and a == five:
            singleton.append(k == "R" or (k == "S" and bool(state & reverse.U)))
    assert all(mass[a] in (0, 2) for a in total)
    real = roots[five | four] <= 1 and positive(i, j) and not positive(j, i)
    imaginary = len(singleton) == 2 and all(singleton) and mass != total
    return real, imaginary


def name(event):
    k, a, b = event
    assert not b and k in "BCDXYRSWZ"
    return k + "".join(str(i.bit_length()) for i in reverse.LABELS if a & i)


def decode(history):
    for event, state in history:
        labels = reverse.ORDERS[state & reverse.REV]
        order = "".join(str(a.bit_length()) for a in labels)
        yield (name(event), order, 1 if state & reverse.U else -1,
               1 if state & reverse.PS else -1)


def run_forward():
    allocations = list(forward.allocations(15, PROFILE))
    fulls = Counter(tuple(sorted(q.elements())) for q in allocations)
    bags, paths = Counter(), Counter()
    for (key, weak, word), q in forward.allocs(PROFILE, allocations):
        assert (key, weak) == ("1234", "")
        full = tuple(sorted(q.elements()))
        bags[full, tuple(sorted(word))] += 1
        for h in forward.paths(key, weak, word, False):
            paths[full, tuple(h), string_tests(h, q)] += 1
    return fulls, bags, paths


def run_reverse():
    weights = dict(zip(reverse.LABELS, map(int, PROFILE[:5]), strict=True))
    fulls, bags, paths = Counter(), Counter(), Counter()
    for q in reverse.all_allocations(PROFILE):
        full = tuple(sorted(map(name, q)))
        fulls[full] += 1
        for key, weak, word in reverse.multisets(weights, q):
            assert (key, weak) == (15, 0)
            bags[full, tuple(sorted(map(name, word)))] += 1
            for h in reverse.backward(key, weak, word, False):
                paths[full, tuple(decode(h)), bit_tests(h, q)] += 1
    return fulls, bags, paths


def main():
    for filename, expected in (
        ("real183.py", "9b9a6cda156df5ef59439530bcf6225432d7d81fdb421efb8820da2c90bc3f09"),
        ("orders183.py", "93ae952388268ecafadf8239fbb0940d0e4a6d542f0c33000a7473f8994e4921"),
    ):
        assert sha256((here / filename).read_bytes()).hexdigest() == expected
    print("Profile", PROFILE)
    fulls, bags, paths = run_forward()
    assert (fulls, bags, paths) == run_reverse()
    assert (fulls.total(), bags.total(), paths.total()) == (213, 541, 1296)
    counts = Counter()
    for (full, history, (real, imaginary)), multiplicity in paths.items():
        counts["real" if real else "imaginary" if imaginary else "left"] += multiplicity
        if real and imaginary:
            counts["both"] += multiplicity
    assert (counts["real"], counts["imaginary"], counts["left"]) == (640, 656, 0)
    print("Forward and backward multisets agree, including all incoming states.")
    print("Allocations:", fulls.total(), "Real selections:", bags.total(),
          "Traversals:", paths.total())
    assert counts["both"] == 472
    print("Real-part exclusion first:", counts["real"])
    print("Imaginary-part exclusion among the rest:", counts["imaginary"])
    print("Both exclusions apply (included in the first count):", counts["both"])
    print("Remaining:", counts["left"])


if __name__ == "__main__":
    main()
