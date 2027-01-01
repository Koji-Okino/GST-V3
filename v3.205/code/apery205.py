"""GST v3.205. Exact comparison of Laurent and filtered evaluation ranks.

Run with no arguments (or --check) to verify the table. Use --write to
regenerate it. The computation uses only the generator lists below.
"""
import argparse
import csv
from collections import Counter
from functools import cache
from io import StringIO
from math import factorial, gcd, prod
from flint import fmpz_mat

from runpy import run_path
from pathlib import Path
run_path(str(Path(__file__).with_name("limit.py")))
if not __debug__:
    raise RuntimeError("Run without -O or -OO.")

TABLE = Path(__file__).with_name("apery205.csv")
EXAMPLE = (6, 7, 9)
CASES = (
    (2, 3), (3, 4, 5), (4, 6, 9), (5, 6, 7, 8, 9),
    (6, 8, 9, 11), EXAMPLE, (5, 11, 13), (7, 8, 10),
    (7, 8, 11), (6, 10, 15),
)


def stable_sets(gens):
    # The first M consecutive nongaps certify completeness of the list.
    M = gens[0]
    assert gcd(*gens) == 1 and min(gens) == M >= 2
    present = [True]
    while len(present) < M or not all(present[-M:]):
        k = len(present)
        present.append(any(k >= d and present[k-d] for d in gens))
    gaps = [i for i, ok in enumerate(present) if not ok]
    # Holes of a stable set with minimum 0 form a lower set among gaps.
    holes = [()]
    for i in gaps:
        holes += [p + (i,) for p in holes
                  if all(i < d or i-d in p for d in gens)]
    return len(gaps), sorted(holes)


def points(gens, holes):
    M = gens[0]
    coeff = []
    ap = []
    dual = []
    where = {p: i for i, p in enumerate(holes)}
    fixed = 0
    for i, p in enumerate(holes):
        # Normalized reflection of the complement.
        f = max(p, default=-1)
        u = tuple(k for k in range(f+1) if f-k not in p)
        dual.append(where[u])
        fixed += i == dual[-1]
        # In Delta the d-minima are all below d plus the conductor.
        def minima(d):
            r = tuple(k for k in range(f+d+1)
                      if k not in p and (k < d or k-d in p))
            assert len(r) == d
            return r
        a = minima(M)
        ap.append(a)
        assert 2*sum(a) == M*(M-1+2*len(p))
        for d in gens[1:]:
            b = minima(d)
            # Root multiset identity at t=1, before common translation.
            assert sorted(a + tuple(k+M for k in b)) == sorted(
                b + tuple(k+d for k in a))
        # Twice the centered roots give integer columns scaled by 2^weight.
        c = [1]
        for k in a:
            root = 2*k - (M-1+2*len(p))
            c.append(0)
            for j in range(len(c)-1, 0, -1):
                c[j] -= root*c[j-1]
        assert c[1] == 0
        coeff.append(tuple(c))
    assert len(set(coeff)) == len(holes)
    for i, j in enumerate(dual):
        assert dual[j] == i
        assert ap[j] == tuple(ap[i][-1]-x for x in reversed(ap[i]))
        assert coeff[j] == tuple((-1)**k * c for k, c in enumerate(coeff[i]))
    return ap, coeff, dual, fixed


def laurent(gens, basis=None):
    M = gens[0]

    @cache
    def mons(d, lo=2):
        if d == 0:
            return ((),)
        return tuple((i,) + tail for i in range(lo, min(M,d)+1)
                     for tail in mons(d-i,i))

    @cache
    def relation(v, k):
        # [T^(v-k)] Z^(v/M), scaled by floor(k/2)! M^floor(k/2).
        h = k//2
        terms = []
        for a in mons(k):
            b = len(a)
            c = factorial(h)//prod(factorial(j) for j in Counter(a).values())
            c *= M**(h-b)*prod(v-M*j for j in range(b))
            if c:
                terms.append((a,c))
        scale = gcd(*(c for a,c in terms))
        return [(a,c//scale) for a,c in terms]

    hilb = []
    zero_run = 0
    while zero_run < M:
        d = len(hilb)
        idx = {a:i for i,a in enumerate(mons(d))}
        rows = []
        for v in gens[1:]:
            for k in range(v+1,d+1):
                # Every negative coefficient and every monomial multiple.
                for p in mons(d-k):
                    row = [0]*len(idx)
                    for a,c in relation(v,k):
                        row[idx[tuple(sorted(a+p))]] = c
                    rows.append(row)
        h = len(idx) - (fmpz_mat(rows).rank() if rows else 0)
        if basis is not None and h:
            # Recheck the selected columns in the Laurent presentation.
            # Their coordinate rows complete the relations to full rank.
            selected = [a for a in basis if sum(a) == d]
            assert len(selected) == h
            for a in selected:
                row = [0]*len(idx)
                row[idx[a]] = 1
                rows.append(row)
            assert fmpz_mat(rows).rank() == len(idx)
        hilb.append(h)
        zero_run = 0 if h else zero_run+1
    # Every positive-weight monomial factors by a variable of weight <= M.
    return hilb[:-M], [a for d in range(len(hilb)-M) for a in mons(d)]


def filtered(hilb, columns, coeff):
    matrix = fmpz_mat([[prod(c[k] for k in a) for a in columns]
                       for c in coeff])
    R, den, rank = matrix.rref()
    assert den and rank == len(coeff)
    pivots = []
    j = 0
    for i in range(rank):
        while not R[i,j]:
            j += 1
        assert R[i,j] == den
        pivots.append(j)
        j += 1
    counts = Counter(sum(columns[j]) for j in pivots)
    assert [counts[d] for d in range(len(hilb))] == hilb
    return [columns[j] for j in pivots]


def make_table(holes, ap, dual, coeff, basis):
    # Assign each retained column the first unassigned row that survives
    # elimination of earlier pivots. The resulting labels depend on order.
    out = StringIO()
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(["step", "weight", "monomial", "row", "holes",
                     "apery_M", "dual_row"])
    def parts(p):
        return " ".join(map(str,p))
    selected = []
    for step,a in enumerate(basis, 1):
        v = [prod(c[k] for k in a) for c in coeff]
        for i,u in selected:
            if v[i]:
                v = [u[i]*y - v[i]*x for x,y in zip(u,v)]
                g = gcd(*v)
                assert g
                v = [y//g for y in v]
        assert all(not v[i] for i,u in selected)
        i = next(i for i,y in enumerate(v) if y)
        selected.append((i,v))
        writer.writerow([step,sum(a),"*".join("a"+str(k) for k in a) or "1",
                         i+1,parts(holes[i]),parts(ap[i]),dual[i]+1])
    assert sorted(i for i,v in selected) == list(range(len(holes)))
    return out.getvalue().encode("ascii")


def main():
    parser = argparse.ArgumentParser()
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--check", action="store_true")
    mode.add_argument("--write", action="store_true")
    args = parser.parse_args()
    total = nfixed = weights = through = terminal = 0
    print("generators genus L fixed top dimensions_by_weight")
    for gens in CASES:
        g, holes = stable_sets(gens)
        ap, coeff, dual, fixed = points(gens, holes)
        hilb, columns = laurent(gens)
        # The first exception exceeds 2g. The second has a double top.
        expect = {(5, 6, 7, 8, 9): (9, 1), (6, 8, 9, 11): (16, 2)}
        assert (len(hilb)-1, hilb[-1]) == expect.get(gens, (2*g, 1))
        assert sum(hilb) == len(holes)
        assert sum(hilb[::2])-sum(hilb[1::2]) == fixed
        basis = filtered(hilb, columns, coeff)
        assert laurent(gens, basis)[0] == hilb
        if gens == EXAMPLE:
            table = make_table(holes, ap, dual, coeff, basis)
        total += len(holes)
        nfixed += fixed
        through += len(hilb)
        terminal += gens[0]
        weights += len(hilb) + gens[0]
        print(",".join(map(str,gens)), g, len(holes), fixed, len(hilb)-1,
              *hilb, flush=True)
    if args.write:
        TABLE.write_bytes(table)
    assert TABLE.read_bytes() == table
    print("cases points fixed Laurent_weights", len(CASES), total, nfixed, weights)
    assert (through, terminal, weights) == (171, 51, 222)
    assert through + terminal == weights
    print("Weights through tops, terminal zeros", through, terminal)
    print("Basis completion checked for all", len(CASES), "lists")
    print("apery205.csv matched", len(table.splitlines())-1, "rows")


if __name__ == "__main__":
    main()
