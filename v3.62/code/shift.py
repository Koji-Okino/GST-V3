"""Test a one-order shift on each side using the same validated arithmetic."""
import csv
import check

totals = [0, 0]
with check.table.open(encoding="ascii", newline="") as stream:
    for row in csv.DictReader(stream):
        d = int(row["gap"])
        if d <= 4:
            continue
        j = int(row["first_j"])
        # A proposal one order early would need the positive test at j-1.
        # One order late would need the below-one test at j.
        for side, key in enumerate(("k_before", "k_first")):
            lo, hi, rising = check.bounds(j-1+side, d, int(row[key]))
            if side == 0:
                assert rising and hi < 1, d
            else:
                assert lo > 1, d
            totals[side] += 1
assert totals == [99996, 99996]
print("Early proposals excluded:", totals[0])
print("Late proposals excluded:", totals[1])
