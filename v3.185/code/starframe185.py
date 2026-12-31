"""Check the star in (34)-(40) in a changing frame with f_1 < f_2.

This separate enumeration starts at S_2. It imports no enumeration code
or precomputed data. It shares the local geometric rules of v3.183,
Section 3, and the two exclusion tests of v3.185, Section 2. Counts
distinguish allocations even if their real parts agree.
"""
from pathlib import Path
from runpy import run_path

run_path(str(Path(__file__).resolve().with_name("limit.py")))
from collections import Counter
from functools import cache
from itertools import combinations, permutations, product

PROFILE = "111122241342423"
LABELS = "12345"
EDGES = tuple("".join(edge) for edge in combinations(LABELS, 2))
DEGREES = dict(zip(tuple(LABELS) + EDGES, map(int, PROFILE), strict=True))
ORDERS = dict(B=(1, 1), C=(2, 2), D=(2, 1), X=(3, 1), Y=(3, 2))


def allocations():
    # Compute the residual graph, then solve two linear constraints on
    # the multiplicities of each split separately. There are no triangles
    # or disjoint edges. Thus only D, X and Y use residual copies.
    residual = {}
    for edge in EDGES:
        used = sum(n for block, n in DEGREES.items()
                   if len(set(edge) & set(block)) != 1)
        residual[edge] = 15 - used
    assert all(residual[e] == (2 if e in ("24", "34", "45") else 0) for e in EDGES)
    assert PROFILE[:5] == "11112" and sum(DEGREES.values()) == 33
    choices = []
    for edge in EDGES:
        degree = DEGREES[edge]
        local = []
        for c, y, x in product(range(2), repeat=3):
            d = residual[edge] - 2*x - y
            b = degree - 2*c - d - x - 2*y
            if min(d, b) >= 0 and c + y <= 1:
                kinds = "B"*b + "C"*c + "D"*d + "X"*x + "Y"*y
                local.append(tuple(kind + edge for kind in kinds))
        choices.append(local)

    for splits in product(*choices):
        pairs = sum(splits, ())
        counts = Counter(event[0] for event in pairs)
        credit = 1 - counts["Y"] - counts["C"]
        # In v3.183 (48) each of W, Y, C is at most one here.
        if credit < 0 or counts["D"] < max(1, counts["X"]):
            continue
        for fifth in (("S5", "S5"), ("W5",)):
            marks = pairs + ("S1", "S2", "S3", "S4") + fifth
            if not credit:
                yield marks
                continue
            # Allocate the one remaining unit in Z+R+C+Y=1.
            yield marks + ("Z",)
            for token in sorted(set(marks)):
                if token.startswith("S"):
                    pos = marks.index(token)
                    yield marks[:pos] + ("R" + token[1],) + marks[pos+1:]


def real_selections(plan):
    # The first four labels require simple singleton poles by (35).
    if any(t in plan for t in ("R1", "R2", "R3", "R4")):
        return
    odd = []
    extras = []
    for event, count in Counter(plan).items():
        if count % 2:
            odd.append(event)
        if count >= 2:
            extras.append((event, count // 2))

    def choose(word, pos):
        n = sum(t[0] in ORDERS for t in word)
        if n > 7:
            return
        if pos < len(extras):
            event, available = extras[pos]
            for copies in range(available + 1):
                yield from choose(word + [event]*(2*copies), pos + 1)
            return
        # N pair marks need negative incoming u, while the four simple
        # singleton poles on labels 1 to 4 need positive incoming u.
        m = sum(t[0] in "SZ" for t in word)
        if n <= m and n + m >= 8:
            assert (n + m) % 2 == 0
            yield tuple(sorted(word))

    yield from choose(odd, 0)


@cache
def transition(state, event):
    """Return the next state, the sign in (39) if sampled and a flag
    for a simple real mark on 5 known to have p <= 0.
    """
    order, u, psi = state
    kind, block = event[0], event[1:]
    if kind == "Z":
        return (order, -u, psi), 0, 0
    selected = "".join(i for i in order if i in block)
    other = "".join(i for i in order if i not in block)
    if order not in (selected + other, other + selected):
        return None
    high = 1 if order == other + selected else -1
    sample = nonpositive = 0
    if kind in ORDERS:
        if u == 1:
            return None
        k, ell = ORDERS[kind]
        if k % 2:
            psi = -psi
            selected = selected[::-1]
        if ell % 2:
            other = other[::-1]
        u = -u
    else:
        assert kind in "SRW"
        if block in ("2", "3"):
            j = "3" if block == "2" else "2"
            # In the isolated-maximum normalization the coefficient
            # multiplying f_4-f_j in (29) is negative on the incoming arc.
            sample = high * (1 if order.index("4") < order.index(j) else -1)
        if block != "5":
            if u != 1 or psi != high:
                return None
        else:
            if kind == "S":
                if u == -1 and psi == high:
                    return None
                nonpositive = int(u == 1)
            if kind == "W" and u*psi != high:
                return None
            if kind == "R":
                if psi == high:
                    return None
                nonpositive = 1
        if kind != "W":
            psi = -psi
            other = other[::-1]
        if kind == "S":
            u = -u

    # Negating the value frame reverses the linear order and the sign
    # of Psi, preserving the sign of u. The resulting state is unique.
    order = other + selected if high == 1 else selected + other
    if order.index("1") > order.index("2"):
        order = order[::-1]
        psi = -psi
    return (order, u, psi), sample, nonpositive


def traversals(word):
    # Starting just before S_2, the convention f_1 < f_2 forces f_2 to
    # be largest. Degree 15 reverses the order after a half turn, so in
    # this frame we must return to the initial state. Each identical
    # event is tried just once at a given step.
    pending = list(word)
    pending.remove("S2")
    results = Counter()

    def visit(state, left, at_two, at_three, direction, nonpositive):
        if not left:
            if state == start:
                assert direction and at_two and at_three
                signs_match = at_two == direction and at_three == -direction
                results[signs_match, nonpositive == 2] += 1
            return
        for index, event in enumerate(left):
            if index and left[index-1] == event:
                continue
            step = transition(state, event)
            if step is None:
                continue
            after, sample, flag = step
            # S_4 is infinity. In order S_2,S_3,S_4 we have s_2 < s_3.
            # Otherwise the signs required by the real-part test reverse.
            orientation = direction
            if event == "S4":
                orientation = 1 if at_three else -1
            visit(after, left[:index] + left[index+1:], at_two,
                  sample if event == "S3" else at_three,
                  orientation, nonpositive + flag)

    for rest in permutations("1345"):
        start = ("".join(rest) + "2", 1, 1)
        after, sample, flag = transition(start, "S2")
        visit(after, pending, sample, 0, 0, flag)
    return results


def main():
    plans = selections = 0
    outcomes = Counter()
    for plan in allocations():
        plans += 1
        for word in real_selections(plan):
            selections += 1
            # P_5 has a repeated real root or a conjugate pair exactly
            # when it has fewer than two real roots of multiplicity one.
            common_real_part = sum(t in ("D45", "Y45") for t in word) < 2
            nonreal_root = any(plan.count(t) != word.count(t)
                               for t in plan if t[0] in "DXY")
            for (signs, weights), count in traversals(word).items():
                outcomes[signs and common_real_part, weights and nonreal_root] += count

    assert (plans, selections, outcomes.total()) == (213, 541, 1296)
    assert outcomes == {(True, False): 168, (True, True): 472, (False, True): 656}
    print("Profile", PROFILE, "with S2 first and f_1 < f_2 throughout")
    print("Allocations:", plans, "Real selections:", selections,
          "Traversals:", outcomes.total())
    print("Real only:", outcomes[True, False], "Both:", outcomes[True, True],
          "Imaginary only:", outcomes[False, True], "Neither:", outcomes[False, False])


if __name__ == "__main__":
    main()
