"""Recheck every small admissible specialization in (46) by multiplication.

No symbolic projections or determinant interpolation are used here.
Each check prints two rows: p H M weight expected_rank observed_rank.
"""
from math import gcd
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
run_path(str(HERE / "limit.py"))
check = run_path(str(HERE / "products208.py"))["check"]

# Each tuple gives p, H, shift, number of admissible M below the shift.
cases = [(3, 7, 26, 16), (3, 8, 29, 11), (4, 5, 36, 18),
         (4, 6, 36, 9), (5, 5, 44, 23)]
total = 0
for p, H, shift, expected in cases:
    admissible = [M for M in range(1, shift)
                  if gcd(M, H) == 1 and (M-p-1)*H - 2*M > max(M, H)]
    assert len(admissible) == expected
    for M in admissible:
        check(p, H, M)
    total += len(admissible)
assert total == 77
