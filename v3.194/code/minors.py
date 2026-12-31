"""Compare both recurrences with exact integer determinants of the reduced entries."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from collections import Counter
from math import gcd, isqrt

ROOT = Path(__file__).resolve().parents[1]
PRIME = 65537


def determinant(entries):
    """Subset expansion of the row-major 7 by 7 matrix over the integers."""
    assert len(entries) == 49
    # d[mask] is the determinant on the first |mask| rows and the
    # selected columns in increasing order. Expand along the last row.
    d = [1] + [0] * 127
    for mask in range(1, 128):
        row = mask.bit_count() - 1
        # Rightmost selected column has sign +1 in the last row.
        bits, sign = mask, 1
        while bits:
            column = bits.bit_length() - 1
            bit = 1 << column
            d[mask] += sign * entries[7*row + column] * d[mask ^ bit]
            bits ^= bit
            sign = -sign
    return d[-1]


def read_table(name, header=False):
    lines = (ROOT / "data" / name).read_text(encoding="ascii").splitlines()
    if header:
        assert lines.pop(0) == "e\tm\tq\ti\tj\tr\tk"
    rows = [tuple(map(int, line.split("\t"))) for line in lines]
    assert all(len(row) == 7 for row in rows)
    assert len({row[:3] for row in rows}) == len(rows)
    return rows


def read_log(name, trailer):
    records = [tuple(map(int, line.split())) for line in
               (ROOT / "results" / name).read_text(encoding="ascii").splitlines()]
    assert records.pop() == trailer
    return records


def main():
    assert all(PRIME % d for d in range(2, isqrt(PRIME) + 1))
    base = read_table("remaining193.tsv", header=True)
    jobs = read_table("ranks194.tsv")
    assert len(base) == 37130 and len({row[3:5] for row in base}) == 341
    assert jobs == sorted((row for row in base if row[5] <= 118),
                          key=lambda row: (row[5], row))
    assert len({row[3:5] for row in jobs}) == 27
    counts = Counter(row[5] for row in jobs)
    assert [counts[r] for r in range(98, 119)] == [
        39, 27, 26, 45, 33, 42, 31, 30, 51, 48, 32,
        49, 37, 45, 34, 53, 40, 40, 47, 41, 55]
    center = read_log("center194.log", (2555276, 74940133))
    shift = read_log("shift194.log", (845, 2559660, 48810966))
    assert len(jobs) == len(center) == len(shift) == 845
    patterns = Counter()
    nine = 0
    for job, rec, alt in zip(jobs, center, shift):
        e, m, q, i, j, r, k = job
        assert 7 <= e < m < q and gcd(e, m) == 1
        assert i >= 1 and j >= 1 and k == (i+1)*(j+1)
        assert 98 <= r <= 118 and r == e*i + m*j == e*m - e - m - q
        assert e*m <= 870 and e+m <= 59
        assert len(rec) == 65 and rec[:7] == job
        nrows, residue = rec[7:9]
        assert nrows == (12 if r % 2 else 14)
        last = 8 if e == 7 and r % 2 else 7
        assert rec[9:16] == (1, 2, 3, 4, 5, 6, last)
        patterns[nrows, last] += 1
        entries = rec[16:]
        assert all(0 <= x < PRIME for x in entries)
        assert determinant(entries) % PRIME == residue != 0, job
        assert alt[:6] == (e, m, q, r, last, residue)
        assert alt[6:] == entries, job
        if k == 9:
            assert i == j == 2 and last == 7 and r % 2 == 0
            nine += 1
    assert patterns == {(14, 7): 425, (12, 7): 409, (12, 8): 11}
    assert nine == 22
    rest = [row for row in base if row[5] > 118]
    assert len(rest) == 36285 and len({row[3:5] for row in rest}) == 340
    assert min(row[5] for row in rest) == 119 and min(row[6] for row in rest) == 10
    print("Matched 845 triples in 27 groups with 98 <= r <= 118.")
    print("All 845 exact integer determinants agree with both logs and are nonzero modulo 65537.")
    print("Both recurrences agree on all 41405 selected entries modulo 65537.")
    print("Last row 7: 425 even r and 409 odd r, including all 22 cases at k = 9.")
    print("Last row 8: the 11 cases with e = 7 and odd r.")
    print("After rank tests alone: 36285 triples in 340 groups, minimum r = 119 and minimum k = 10.")


if __name__ == "__main__":
    main()
