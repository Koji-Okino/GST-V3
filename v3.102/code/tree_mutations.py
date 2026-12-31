"""Twelve targeted changes to the shortest signed-order proof."""
import limit
import json
from pathlib import Path

import audit
import treecheck


def leaves(node):
    if node[0] == 'branch':
        for child in node[2:]:
            yield from leaves(child)
    else:
        yield node


def alter(record, n):
    rows, vectors, comparisons, keys, tree = record[3:]
    leaf = next(leaves(tree))
    if n == 0:
        rows.pop()
    elif n == 1:
        vectors[0][0] += 1
    elif n == 2:
        comparisons[0][0] = comparisons[0][1]
    elif n == 3:
        tree[1][1] = tree[1][0]
    elif n == 4:
        # Both subtrees contain a premise specific to their side.
        tree[2], tree[3] = tree[3], tree[2]
    elif n == 5:
        entry = next(q for q in keys if q[0] == 't')
        entry[2] = entry[1]
    elif n == 6:
        entry = next(q for q in keys if q[0] == 't' and q[-3:] == [1, 1, 2])
        entry[-1] = 3
    elif n == 7:
        entry = next(q for q in keys if q[0] == 'h')
        entry[-1] = 'I'  # I occurs in the signed word.
    elif n == 8:
        entry = next(q for q in keys if q[0] == 'r')
        entry[-1] = 0  # A mark cannot be a residual index.
    elif n == 9:
        term = next(q for q in leaf if keys[q[0]][0] == 't')
        term[1] *= -1
    elif n == 10:
        term = next(q for q in leaf if keys[q[0]][0] == 'm')
        term[1] += 1
    elif n == 11:
        leaf.pop()


def main():
    base = Path(__file__).resolve().parents[1] / 'data'
    rows = [s.split() for s in (base/'survivors.txt').read_text(encoding='ascii').splitlines()]
    raw = (base/'tree_06.json').read_text(encoding='ascii')
    for module in (treecheck, audit):
        module.verify(rows, json.loads(raw))
        for n in range(12):
            record = json.loads(raw)
            alter(record, n)
            try:
                module.verify(rows, record)
            except (AssertionError, ValueError):
                continue
            raise AssertionError((module.__name__, n, 'altered proof accepted'))
        print(module.__name__, 'accepted tree_06.json and rejected all 12 altered versions.')


if __name__ == '__main__':
    main()
