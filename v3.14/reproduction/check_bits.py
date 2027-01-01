"""Optional direct six-bit SAT cross-check using PySAT with Glucose 4.2.
Reads the negative index. No imports from the main verifiers, no proof input.
The authoritative negative certificate remains the solver-free RUP replay.
"""
import resource
resource.setrlimit(resource.RLIMIT_AS, (27_500_000_000, 27_500_000_000))
import csv
import json
from itertools import combinations
from pathlib import Path

import pysat
from pysat.solvers import Solver

HERE = Path(__file__).resolve().parent
if not __debug__:
    raise RuntimeError("Use Python with assertions enabled")


def coordinates():
    points = [(a, b) for a in range(9) for b in range(a, 9)]
    rows = {tuple(i for i, (a, b) in enumerate(points) if d <= a <= c and b == k)
            for d in range(5) for c in range(d, 9) for k in range(c, 9)}
    triangles = {tuple(i for i, (a, b) in enumerate(points) if d <= a and b <= c)
                 for d in range(5) for c in range(d, 9)}
    cells = sorted((c for c in rows | triangles if len(c) > 1), key=lambda c: (len(c), c))
    assert len(points) == 45 and len(cells) == 140 and len(cells[139]) == 45
    return cells


def bit(i, h):
    return 1 + 45 * (h - 1) + i


def encode(cells, common):
    # 270 actual label bits. An auxiliary e(i,j,h) means equality of
    # the first h bits. Its predecessor at h=1 is the constant true.
    count = 270
    clauses, equal = [], {}
    for i, j in combinations(range(45), 2):
        deadline = min((len(cells[c]) - 1).bit_length() for c in common
                       if i in cells[c] and j in cells[c])
        for h in range(1, deadline + 1):
            prev = [] if h == 1 else [-equal[i, j, h-1]]
            a, b = bit(i, h), bit(j, h)
            curr = []
            if h < deadline:
                count += 1
                equal[i, j, h] = count
                curr = [count]
                # Equality implies equal bits and equal shorter prefixes.
                clauses.extend([[-count, a, -b], [-count, -a, b]])
                if prev:
                    clauses.append([-count, -prev[0]])
            # Equal shorter prefixes and equal bits imply equality.
            # At the deadline this consequent is the constant false.
            clauses.extend([prev + [a, b] + curr, prev + [-a, -b] + curr])
    # The smallest state of each prefix class can take next bit zero
    # by exchanging the two children. This preserves all prefix equalities.
    for h in range(1, 7):
        for j in range(45):
            if h == 1 and j:
                continue
            clauses.append([-bit(j, h)] + [equal[i, j, h-1] for i in range(j)
                                            if (i, j, h-1) in equal])
    control = {}
    for c in sorted(set(range(140)) - common):
        count += 1
        control[c] = count
        h = (len(cells[c]) - 1).bit_length()
        for i, j in combinations(cells[c], 2):
            if (i, j, h) in equal:
                clauses.append([-count, -equal[i, j, h]])
    assert len(equal) == 3810 and len(control) == 119 and count == 4199
    assert len(clauses) == 20975
    return clauses, control


def positive_controls(clauses, control, common, cells):
    # Start fresh after the negative calls. Fix all 270 bits to a
    # normalized witness and activate every cell that it solves.
    def load(name):
        return json.loads((HERE.parent / 'evidence' / name).read_text())
    records = load('records.json')[21:] + load('pair_witnesses.json')
    assert len(records) == 51
    with Solver(name='glucose42', bootstrap_with=clauses) as s:
        for row in records:
            a = row['labels']
            assert len(set(a)) == len(a) == 45 and min(a) >= 0 and max(a) < 64
            good = set()
            for c, states in enumerate(cells):
                mask = (1 << (len(states) - 1).bit_length()) - 1
                if len({a[i] & mask for i in states}) == len(states):
                    good.add(c)
            assert common <= good and set(range(140)) - good == set(row['removed'])
            assumptions = [control[c] for c in sorted(good - common)]
            for h in range(1, 7):
                first = {}
                for i, label in enumerate(a):
                    parent = label % (1 << (h-1))
                    x = (label >> (h-1)) & 1
                    flip = first.setdefault(parent, x)
                    assumptions.append(bit(i, h) if x != flip else -bit(i, h))
            assert s.solve(assumptions=assumptions) is True
    print('PASS 51 compatible controls with all 270 bits fixed')


def main():
    cells = coordinates()
    with (HERE / 'index/negative.csv').open(encoding='utf-8', newline='') as f:
        rows = [frozenset(map(int, r['cells'].split())) for r in csv.DictReader(f)]
    tests = list(dict.fromkeys(rows))
    common = set.intersection(*map(set, tests))
    assert len(rows) == 615 and len(tests) == 521 and len(common) == 21 and 139 in common
    clauses, control = encode(cells, common)
    print('PySAT', pysat.__version__, 'glucose42, 4199 variables, 20975 clauses', flush=True)
    with Solver(name='glucose42', bootstrap_with=clauses) as s:
        for k, test in enumerate(tests):
            flags = [control[c] for c in sorted(test - common)]
            assert s.solve(assumptions=flags) is False, k
            if (k + 1) % 100 == 0:
                print('UNSAT through distinct test', k + 1, flush=True)
    print('PASS 521 distinct UNSAT results for 615 rows')
    positive_controls(clauses, control, common, cells)


if __name__ == '__main__':
    main()
