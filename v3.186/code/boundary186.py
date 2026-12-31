"""Check the degree-fifteen, A=5 screen on the inherited gap-six table."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
run_path(str(HERE / "limit.py"))
V = '12345'
P = tuple(''.join(x) for x in combinations(V, 2))
SPLITS = tuple(V) + P
TRI = {'T'+''.join(t): Counter(''.join(p) for p in combinations(t, 2))
       for t in combinations(V, 3)}
# Each conjugate pair of L or U consumes at least these copies.
NONREAL = {'H'+a+b: Counter({a: 2, b: 2})
           for a, b in combinations(P, 2) if len(set(a+b)) == 4}
BLOCKS = {**TRI, **NONREAL}


def available(e, count):
    labels = [x for x in BLOCKS if BLOCKS[x] <= e]
    result = {}
    for combo in combinations_with_replacement(labels, count):
        used = sum((BLOCKS[x] for x in combo), Counter())
        if used <= e:
            result[combo] = e - used
    return result


def screen(w, e):
    assert max(w[i] for i in V) <= 2
    O = sum(w[p] % 2 for p in P)
    assert O % 2 == 0
    need = max(0, (O-4)//2)
    candidates = available(e, need)
    if not candidates:
        return "parity"
    if not all(w[i] == 1 for i in V):
        return ""
    if any(all(c in p for p in e) for c in V):
        return "star"
    if O == 8 and len(candidates) == 1:
        (labels, rem), = candidates.items()
        if (all(a.startswith("T") and '5' in a for a in labels)
                and len(rem) == 2 and all(m == 1 and w[p] == 2 and '5' not in p
                                          for p, m in rem.items())):
            return "two-triangles"
    if e == Counter({'24': 2, '35': 2, '45': 4}):
        assert O == 6 and candidates == {('H2435',): Counter({'45': 4})}
        return "conjugate-pairs"
    if e == Counter({'13': 2, '23': 2, '45': 4}):
        assert not any(a <= e for a in TRI.values())
        assert all('45' in a for a, b in NONREAL.items() if b <= e)
        return "four-pairs"
    return ""


def main(source, dest):
    raw = source.read_bytes()
    assert sha256(raw).hexdigest() == '97ccf7742def6cbfeb8b45e2e26f985c15e7d700b5c731247e86bcbdca531359'
    header, *rows = raw.decode('ascii').splitlines()
    assert header == "n\tA\tE\tprofile\tstatus\tedges"
    gap, boundary = [header], [header]
    exclusions = ["row15\trule\t" + header]
    total, counts, removed = Counter(), Counter(), {}
    for row in rows:
        n, A, E, profile, status, edges = row.split('\t')
        n, A, E = map(int, (n, A, E))
        assert len(profile) == 15
        w = dict(zip(SPLITS, map(int, profile)))
        assert sum(w[i] for i in V) == A == n//3 + 4 - E//2
        assert sum(w.values()) == 7*(n//3)-2
        e = Counter({p: n-sum(w[x] for x in SPLITS if len(set(x) & set(p)) != 1)
                     for p in P})
        assert list(map(int, edges.split(','))) == [e[p] for p in P]
        assert min(e.values()) >= 0 and sum(e.values()) == E
        total[n, E] += 1
        if (n, A, E) == (15, 5, 8):
            index = total[n, E]
            rule = screen(w, +e)
            if rule:
                removed[index] = rule
                exclusions.append(f'{index}\t{rule}\t{row}')
                print(index, profile, rule)
                continue
        counts[n, E] += 1
        gap.append(row)
        if E == 8:
            boundary.append(row)
    assert len(rows) == 441 and total[15, 8] == 37
    assert sorted(removed) == [11, 12, 19, 21, 22, 27, 31, 34, 35, 36, 37]
    assert counts == {(12, 8): 54, (12, 10): 57, (12, 12): 80,
                      (15, 8): 26, (15, 10): 165, (15, 12): 48}
    print("E=8", len(boundary)-1, "all", len(gap)-1)
    if dest is not None:
        dest.mkdir(parents=True, exist_ok=True)
        for name, lines in [('gap186', gap), ('boundary186', boundary),
                            ('excluded186', exclusions)]:
            (dest/(name+'.tsv')).write_bytes(('\n'.join(lines)+'\n').encode('ascii'))


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, default=HERE.parent/'data'/'gap185.tsv')
    parser.add_argument('--out', type=Path, help='optional directory for regenerated tables')
    args = parser.parse_args()
    main(args.input, args.out)
