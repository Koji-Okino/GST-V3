"""GST v3.79. Finite graph and degree checks, Python 3.10+, Linux or WSL.

An allocation is a labelled list of deletion degrees f_e, retained triple
degrees V_e and one common divisor degree g. The checks give necessary
conditions. They do not construct forms or count polynomial solutions.
"""
import resource
from collections import Counter
from itertools import combinations, permutations, product
from math import comb

soft, hard = resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS,
                   (min(n for n in (soft, hard, 27_500_000_000) if n >= 0), hard))
if not __debug__:
    raise RuntimeError("Run without -O")

I = (1, 2, 3, 4, 5)
E = tuple(combinations(I, 2))
PERMS = tuple(permutations(I))


def edge(i, j):
    return (i, j) if i < j else (j, i)


def canonical(edges):
    return min(tuple(sorted(edge(p[i-1], p[j-1]) for i, j in edges))
               for p in PERMS)


def signs(omitted):
    """Find a nonzero-sum vector in the left kernel of tested incidence."""
    tested = tuple(e for e in E if e not in omitted)
    for v in product((-1, 0, 1), repeat=5):
        if sum(v) > 0 and all(v[i-1] + v[j-1] == 0 for i, j in tested):
            return v
    return None


# Real-root-bearing pairs must be adjacent in one cyclic order.
PENTAGONS = {frozenset(edge(p[i-1], p[i]) for i in range(5)) for p in PERMS}


TRIANGLES = tuple(frozenset(combinations(t, 2)) for t in combinations(I, 3))
TRIANGLE_EDGE = ((1, 2), (1, 3), (2, 3), (4, 5))


def count(omitted):
    allowed = {tuple(e in pent for e in omitted) for pent in PENTAGONS}
    # Total incidence is at least 2*(24-4), so 5*(10-g) >= 40.
    counts = Counter()
    for f in product(range(5), repeat=4):
        if sum(f) > 4:
            continue
        # If f_e=0, no triple assignment is possible by the outside orders.
        choices = [range(7-a) if a else (0,) for a in f]
        for V in product(*choices):
            U = tuple(6-a-b for a, b in zip(f, V))
            X = tuple(sum(u if i in e else v for e, u, v in zip(omitted, U, V))
                      for i in I)
            assert sum(X) == 2*(24-sum(f)) + sum(V)
            for g in range(3):
                if not all(6-g <= x <= 10-g for x in X):
                    continue
                counts["bounds"] += 1
                # Check the weaker exclusion of an odd triangle separately.
                odd_f = {e for e, a in zip(omitted, f) if a % 2}
                odd_joint = odd_f | {e for e, b in zip(omitted, V) if b % 2}
                assert sum(f) >= 3
                if sum(f) == 3:
                    assert omitted == TRIANGLE_EDGE and f == (1, 1, 1, 0)
                    counts["pre_f3"] += 1
                if not any(t <= odd_f for t in TRIANGLES):
                    assert sum(f) == 4
                    counts["f_only_g1"] += int(g == 1)
                if not any(t <= odd_joint for t in TRIANGLES):
                    assert sum(f) == 4
                    counts["joint"] += 1
                    if g:
                        assert g == 1 and omitted == TRIANGLE_EDGE
                        assert sorted(zip(f[:3], V[:3])) == [(1, 1), (1, 1), (2, 0)]
                        assert f[3] == V[3] == 0
                        counts["joint_g1"] += 1
                odd = tuple(e in odd_joint for e in omitted)
                if not any(all(not r or ok for r, ok in zip(odd, mask))
                           for mask in allowed):
                    continue
                counts["parity"] += 1
                counts["f"+str(sum(f))] += 1
                counts["g"+str(g)] += 1
                if not any(V):
                    counts["V0"] += 1
                    assert sorted(f) in ([0, 0, 2, 2], [0, 1, 1, 2])
    return counts


def five_pairs():
    """Classify tested five-edge graphs separately from omitted four-edge graphs."""
    orbits, signed = Counter(), Counter()
    for tested in combinations(E, 5):
        rep = canonical(tested)
        orbits[rep] += 1
        if signs(tuple(e for e in E if e not in tested)) is not None:
            signed[rep] += 1
    assert sum(orbits.values()) == comb(10, 5) == 252 and len(orbits) == 6
    print("Five tested pairs | orbit | signed count | signed vector")
    rows = []
    for rep, size in sorted(orbits.items()):
        vector = signs(tuple(e for e in E if e not in rep))
        assert signed[rep] == (size if vector is not None else 0)
        rows.append((size, signed[rep]))
        print(" ".join(str(i)+str(j) for i, j in rep), "|", size,
              "|", signed[rep], "|", vector or "-")
    assert rows == [(30, 0), (30, 30), (60, 0), (60, 0), (60, 60), (12, 0)]
    # The two cases are K4 minus an edge with an isolated label,
    # and a 4-cycle with a pendant edge.
    assert sum(signed.values()) == 5*6 + 5*3*4 == 90
    print("Labelled five-pair tests:", sum(orbits.values()))
    print("Signed incidence witnesses:", sum(signed.values()))


def main():
    assert len(PENTAGONS) == 12
    orbits, signed = Counter(), Counter()
    for omitted in combinations(E, 4):
        rep = canonical(omitted)
        orbits[rep] += 1
        if signs(omitted) is not None:
            signed[rep] += 1
    assert sum(orbits.values()) == comb(10, 6) == 210
    assert len(orbits) == 6
    keys = ("bounds", "parity", "f4", "g0", "g1", "V0")
    print("Omitted pairs | orbit | bounds parity f4 g0 g1 V0 | signed vector")
    rows, weak = [], []
    total = Counter()
    for rep, size in sorted(orbits.items()):
        c = count(rep)
        vector = signs(rep)
        assert signed[rep] == (size if vector is not None else 0)
        assert c["f4"] == c["parity"] == c["g0"] + c["g1"]
        assert c["joint_g1"] == c["g1"]
        weak.append(tuple(c[k] for k in ("pre_f3", "f_only_g1", "joint", "joint_g1")))
        row = tuple(c[k] for k in keys)
        rows.append((size, *row, signed[rep]))
        for k in keys:
            total[k] += size*c[k]
        print(" ".join(str(i)+str(j) for i, j in rep), "|", size,
              "|", *row, "|", vector or "-")
    assert rows == [
        (5, 0, 0, 0, 0, 0, 0, 5),
        (60, 0, 0, 0, 0, 0, 0, 0),
        (60, 27, 14, 14, 14, 0, 0, 0),
        (10, 95, 39, 39, 36, 3, 6, 10),
        (15, 23, 8, 8, 8, 0, 0, 0),
        (60, 25, 25, 25, 25, 0, 1, 0),
    ]
    print("Counts per representative. Columns f4, g0, g1, V0 follow parity.")
    print("Orbit-weighted counts:", *(total[k] for k in keys))
    print("Labelled six-pair tests:", sum(orbits.values()))
    print("Signed incidence witnesses:", sum(signed.values()))
    assert weak == [
        (0, 0, 0, 0), (0, 0, 0, 0), (0, 0, 27, 0),
        (12, 6, 39, 3), (0, 0, 23, 0), (0, 0, 25, 0),
    ]
    print("Before parity: all 12 rows with f=3 have deletion degrees 1,1,1 on a triangle.")
    print("Excluding triangles odd in f alone leaves 6 rows with g=1 per triangle plus edge.")
    print("Joint odd-triangle filter:", *(w[2] for w in weak), "rows per representative.")
    print("Joint triangle or pentagon filter: g=1 only on triangle plus edge, "
          "f=(1,1,2,0), V=(1,1,0,0) up to triangle order. Otherwise g=0.")
    print("No realization of surviving allocations is asserted.")
    five_pairs()


if __name__ == "__main__":
    main()
