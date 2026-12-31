"""Repeat the score comparison over all 16,384 full nine-row settings.

This is a new release check, not recovery of a draft-era execution record.
The full local union graphs retain every path length. The C++ search applies
the minimum-level restriction while traversing each selected rule graph.
It shares finite inputs and graph construction with the main verifier.
"""
from base import *
from model import graph
import csv, os, subprocess, sys, tempfile

KEYS = (626, 631, 689, 705, 718, 725, 736, 745, 756)
REDUCED = (626, 689, 725, 736, 745, 756)


def main():
    assert tuple(active(571, 443)) == KEYS
    radices = [len(var[k]) for k in KEYS]
    assert prod(radices) == 16384
    with (ROOT / 'results/candidates.csv').open() as f:
        candidates = [tuple(map(int, r[:8])) for r in list(csv.reader(f))[1:]]
    expected = (ROOT / 'results/scores.bin').read_bytes()
    assert len(candidates) == 2547 and len(expected) == 512 * 2547
    with tempfile.TemporaryDirectory() as temp:
        folder = Path(temp)
        with (folder / 'input').open('w') as f:
            def put(*items):
                print(*items, file=f)
            put(len(KEYS), len(candidates), 5)
            put(*radices)
            put(*(KEYS.index(k) for k in REDUCED))
            for v in (530, 497, 489, 479, 443):
                paths0 = paths(571, v)
                full = graph(571, v)
                requests = [(column, *r[1:]) for column, r in enumerate(candidates) if r[0] == v]
                put(v, len(paths0), len(full), len(requests))
                put(*(len(p) - 1 for p in paths0))
                for (x, y), (_, _, _, row, digit, _) in full.items():
                    assert row < 0 or row in KEYS
                    put(x, y, KEYS.index(row) if row >= 0 else -1, digit)
                for column, p, q, h, rho, t, i, j in requests:
                    put(column, p, q, h, t)
        subprocess.run([os.environ.get('CXX', 'g++'), '-O3', '-std=c++17',
                        '-Wall', '-Wextra', '-pedantic',
                        str(ROOT / 'code/nine_rows.cpp'), '-o', str(folder / 'check')], check=True)
        subprocess.run([str(folder / 'check'), str(folder / 'input'),
                        str(ROOT / 'results/scores.bin')], check=True)


if __name__ == '__main__':
    main()
