# Early enumerations

The original C++ count-only program and its inputs and outputs are retained here. Each input starts with a task ID and cell count, followed by one integer state mask per required cell. Each output starts with the same ID and the exact count, followed by five pairs of cache and split counters.

| Input | Output | Calculation |
|---|---|---|
| `plain.in` | `p.out` | 138 ordinary dictionary IDs |
| `repair.in` | `r.out` | One repair requirement, initially numbered −1 |
| `extra.in` | `e.out` | The 27 success requirements including the same basic repair as ID 1000 |

`second.log` records the initial component orientation calculation for 139 dictionary IDs. For each ID the list gives a pair count, a triple count and a coefficient. The last number on each line is their sum over all block patterns. The final line is the elapsed time. The maintained implementation is `code/low.py`.

From the archive root, run `python3 -B code/check_discovery.py` to compare these records with the final tasks and results. To replay the earlier C++ enumeration separately, use the following commands from this directory.

```sh
g++ -O3 -std=c++17 fast.cpp -lgmpxx -lgmp -o /tmp/gst316-early
/tmp/gst316-early <plain.in | cmp - p.out
/tmp/gst316-early <repair.in | cmp - r.out
/tmp/gst316-early <extra.in | cmp - e.out
```

Two issues in exploration affected the search strategy. Simple swaps of labels produced only part of the example collection. The final examples use a constrained search followed by checks on the actual labels. The absence of a witness in the swap search has no bearing on a zero count.

An early expectation of ten constrained groups on the smaller test system failed. The two choices in Q14 differ only on tests 28 and 30, and dropping both tests makes Q14 free. The final calculation uses nine constrained groups and six free variable groups. All 36 weighted coefficients then agree with the 49-test calculation.
