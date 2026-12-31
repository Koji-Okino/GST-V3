"""Real cyclic orders at gap two and finite degree tests."""
import limit
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
from pathlib import Path

V = (1, 2, 3, 4, 5)
E = tuple(combinations(V, 2))
graphs = {"I": (12, 13, 14, 15), "II": (12, 12, 12, 12),
          "III": (12, 12, 13, 13), "IV": (12, 12, 34, 34)}


def edge(i, j):
    return (min(i, j), max(i, j))


def digits(seq):
    return "".join(map(str, seq))


def edges(cycle):
    return frozenset(edge(cycle[j-1], cycle[j]) for j in range(5))


def walks(G):
    """All real exceptional words and adjacency unions over labelled pentagons."""
    out = set()
    for counts in product(*(range(m % 2, m + 1, 2) for m in G.values())):
        selected = tuple(e for e, k in zip(G, counts) for _ in range(k))
        for word in set(permutations(selected)):
            for x in permutations(V):
                if x[0] != 1 or x[1] > x[-1]:
                    continue
                c = x
                seen = edges(x)
                for i, j in word:
                    if (i, j) not in edges(c):
                        break
                    c = tuple(j if k == i else i if k == j else k for k in c)
                    seen |= edges(c)
                else:
                    if edges(c) == edges(x):
                        out.add((word, seen))
    return out


def profile(G, r, a):
    return {e: sum(a) - 1 - a[i-1] - a[j-1] + (r[i]+r[j]-G[e])//2
            for e in E for i, j in (e,)}


def conic(r, a, w):
    for h in V:
        if r[h] == 4:
            J = set(V) - {h}
            if (sum(a) + a[h-1]) % 2 or not any(
                w[e] % 2 == w[tuple(sorted(J-set(e)))] % 2 == 0
                for e in E if h not in e):
                return False
    return True


def signs(a, w):
    # Compress each signed degree difference to 0 if even, to its sign if odd.
    # For opposite signs the compressed sum has the minimum possible
    # absolute value for its parity. For equal signs it cannot increase.
    return any(all(a[i-1]+a[j-1]+abs(x[i-1]+x[j-1]) <= w[i, j] for i, j in E)
               for x in product(*(((-1, 1) if k % 2 else (0,)) for k in a)))


def earlier_exclusion(a, w):
    # v3.169, Theorem 2.
    for i, j, k, l, m in permutations(V):
        if (a[i-1] == a[l-1] == a[m-1] == 2 and w[edge(l, m)] == 4
                and w[edge(i, l)] == w[edge(i, m)] == w[edge(j, m)] == 5):
            return True
    return False


def rep(group, a):
    return min(tuple(a[i-1] for i in p) for p in group)


def arc_checks():
    """Local leading terms and the two products in (30) for graph IV."""
    u, b1 = 3, 1
    c = -u-b1
    # The coefficient of t^-3 in u c' - c u' is zero.
    assert -u*c + c*u == 0
    leading = -9*u*b1*c + 2*c**3
    shift = Fraction(c,3*u)
    assert (leading,1+shift,shift) == (-20,Fraction(5,9),Fraction(-4,9))
    assert u*(1+shift)/leading < 0 < u*shift/leading
    exceptional = {(1,2),(3,4)}
    odd = {(1,3),(1,4),(2,3),(2,4)}
    for ij in exceptional:
        # Exponents in PB T_ij / d_ij, using T_ij proportional to Q_ij/(P_i P_j).
        assert all(1-int(h in ij)-int(h not in ij)==0 for h in V)
        support = {s for s in E if len(set(s) & set(ij))==1}
        assert not support & exceptional
        assert all(1-int(len(set(s)&set(ij))!=1)==int(s in support) for s in E)
        for cycle in permutations(V):
            state = edges(cycle)
            if not exceptional <= state:
                continue
            assert len(state & odd)==1
            assert (state & odd) <= support
            assert len({s for s in state & support if 5 in s})==1


def table():
    arc_checks()
    lines = ['graph\tparity\tconic\treal_Q_counts\tadjacency_masks']
    stats = Counter()
    for name, graph in graphs.items():
        G = Counter(divmod(e, 10) for e in graph)
        r = Counter(i for e in G.elements() for i in e)
        group = [p for p in permutations(V) if
                 Counter(edge(p[i-1], p[j-1]) for i, j in G.elements()) == G]
        walk = walks(G)
        good = {}
        for a in product(range(2), repeat=5):
            w = profile(G, r, a)
            old = conic(r, a, w)
            forced = {e for e in E if w[e] % 2}
            # Recompute the odd edges from the three omitted singleton degrees
            # and the residual edges incident to at least one of the two labels.
            # This distinguishes parity errors even if the orbit counts coincide.
            check = set()
            for s in E:
                residual = sum(m for pair,m in G.items() if set(pair) & set(s))
                assert residual % 2 == 0
                degree = sum(a[k-1] for k in V if k not in s) + residual//2 - 1
                if degree % 2:
                    check.add(s)
            assert check == forced, ('odd-edge parity mismatch', name, a)
            keep = {(word, seen) for word, seen in walk if forced <= seen}
            assert not keep or old
            good[a] = keep
            if rep(group, a) == a:
                stats[name, 'all'] += 1
                stats[name, 'conic'] += old
                stats[name, 'cyclic'] += bool(keep)
                if old and not keep:
                    print(name, 'extra exclusion', digits(a))
            counts = sorted({len(word) for word, _ in keep})
            masks = sorted({digits(int(e in seen) for e in E) for _, seen in keep})
            lines.append('\t'.join([name, digits(a), str(int(old)),
                                    ','.join(map(str, counts)) or '-',
                                    ','.join(masks) or '-']))
        print(name, 'parity orbits', *(stats[name, s] for s in ('all', 'conic', 'cyclic')))
        base = good[(0, 0, 0, 0, 0)]
        if name == 'I':
            assert all(len(word) == 4 and len(seen) == 8 for word, seen in base)
        if name == 'III':
            assert all(len(word) == 4 and len(seen) == 8 and
                       set(E)-seen in ({(2, 4), (3, 5)}, {(2, 5), (3, 4)}) and
                       sum(word[i]!=word[i-1] for i in range(4)) == 2
                       for word, seen in base)
        if name == 'IV':
            assert {len(word) for word, seen in base} == {2, 4}
            assert all(all(word[i] != word[i-1] for i in range(4))
                       for word,seen in base if len(word)==4)
        for A in range(10, 19):
            old, new = [], []
            for cuts in combinations(range(1, A), 4):
                a = tuple(y-x for x, y in zip((0,)+cuts, cuts+(A,)))
                if rep(group, a) != a:
                    continue
                w = profile(G, r, a)
                if any(w[i, j] < max(2, G[i, j], a[i-1]+a[j-1]) or
                       3*G[i, j] > a[i-1]+a[j-1]+r[i]+r[j]-2 for i, j in E):
                    continue
                if not conic(r, a, w) or not signs(a, w) or earlier_exclusion(a, w):
                    continue
                old.append(a)
                if good[tuple(k % 2 for k in a)]:
                    new.append(a)
            print(name, 'n', 3*A+2, 'orbits', len(old), len(new),
                  'removed', ','.join(digits(a) for a in old if a not in new) or '-')
    return '\n'.join(lines)+'\n'


if __name__ == '__main__':
    ref = Path(__file__).resolve().parents[1]/'results'/'order171.tsv'
    assert table().encode('ascii') == ref.read_bytes()
