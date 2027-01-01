"""Extra release tests for the published history selector and label verifier.

Uses the existing research modules. These are internal consistency checks.
Run with python3 -B validation/check_indices.py.
"""
from itertools import product
import json
from pathlib import Path
from random import Random
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))
from select_history import Histories
from history_model import NODES, P, LOW, IDEALS, load
from check_histories import verify, make


def check_examples(rng):
    paths = sorted((ROOT / "examples").glob("*.json"))
    assert len(paths) == 7
    for path in paths:
        row = json.loads(path.read_bytes())
        selector = Histories(row["source"], row["saturated"])
        actual = selector.select(row["length"], row["index"])
        assert all(actual[key] == row[key] for key in row)
        verify(actual)
        rng.shuffle(actual["records"])
        assert selector.rank(actual) == row["index"]
    print("PASS seven examples retrieved and label-checked, ranks invariant under permutation")


def check_extremes(rng):
    # Each degree-one maximizer in I maximizes height in every coordinate.
    factors = []
    for choices in IDEALS["I"]:
        single = [v for v in choices if len(NODES[v]["endpoints"]) == 1]
        max_depth = max(len(P[v]) for v in single)
        factors.append([v for v in single if len(P[v]) == max_depth])
    profiles = list(product(*factors))
    assert len(profiles) == len({frozenset(row) for row in profiles}) == 20
    for row in profiles:
        short, long = [], []
        for i, start in enumerate(row):
            if not LOW[start]:
                continue
            (endpoint,) = [u for u in LOW[start] if not LOW[u]]
            short.append((i, endpoint))
            u = start
            while LOW[u]:
                u = rng.choice([v for v in LOW[u] if len(P[v]) == len(P[u]) - 1])
                long.append((i, u))
            assert u == endpoint
        rng.shuffle(short)
        assert (len(short), len(long)) == (12, 39)
        # make() ranks a constructed path, selects its steps again, and checks labels.
        a = make(list(row), short, False)
        b = make(list(row), long, True)
        assert a["final_profile"] == b["final_profile"] and a["records"] == b["records"]
    print("PASS ranks, labels and matching endpoints at lengths 12 and 39 for all 20 profiles")


def check_blocks(rng):
    data = load("data/histories.json")
    cases = 0
    for kind in ("strict", "saturated"):
        selector = Histories("all", kind == "saturated")
        for n in range(59):
            start = 0
            for i, part in enumerate(data["disjoint_class_histories"][kind]):
                p = part["coefficients"]
                if n >= len(p) or not p[n]:
                    continue
                # Check both ends and one seeded draw from this class, omitting repeats.
                for j in sorted({start, start + p[n] - 1, start + rng.randrange(p[n])}):
                    row = selector.select(n, j)
                    assert row["source_part"] == i
                    rng.shuffle(row["records"])
                    assert selector.rank(row) == j
                    cases += 1
                start += p[n]
            assert selector.size(n) == start
    print("PASS both modes at class boundaries and sampled indices. Cases checked:", cases)


if __name__ == "__main__":
    rng = Random(25124126)
    check_examples(rng)
    check_extremes(rng)
    check_blocks(rng)
