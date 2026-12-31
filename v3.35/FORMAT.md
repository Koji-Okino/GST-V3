# Exact formats — GST v3.35 final

All path and record indices are zero-based. Binary integers are unsigned little-endian. All text files use UTF-8 and LF. The formal profiles are lexicographically ordered tuples (a,b,c,e,f). The 1,962 nonmatching profiles are selected from that order by the v3.34 closed criterion.

## Local graph input and tables

data/posets.txt begins with the number 12. Each block begins `record upper lower events relation_count canonical`, followed by that many pairs of zero-based event indices. Relations include transitive comparable pairs and always run from a smaller event index to a larger one. The canonical flag is 0 or 1. Blocks follow record order, then endpoint order, as in results/local_graphs.json.

results/local_options.csv has columns `record,upper,lower,a,b,c,e,f,cost`. There are 1,226 data rows; each local count tuple appears once per endpoint interval. The cost is a(h-a)+cf+be, independently checked as the number of strict coordinate reversals in palette enumeration. It is the minimum for that contribution, not the cost of every realization.

results/local_graphs.json includes event labels, relations, path/edge counts, contribution cost distributions and the checks that no variable rule is active and all edges are adjacent swaps. The twelve intervals contain 1,887 paths and 5,308 undirected edges. Canonical intervals have 984 contribution rows; alternatives add 242.

## Scenario table and count file

results/scenarios.csv has `id,records,costs,kernels,positive_profiles`. Semicolons separate multiple records and costs. Scenarios are ordered by number of positive-weight records (1,2,3), then lexicographic record combination, then lexicographic cost tuple. Empty local option sets and total cost above three are omitted. Each kernel is a distinct sum of local contributions; distinct decompositions of the same sum are counted once.

results/low_cost_counts.bin has this 16-byte header:

| Offset | Width | Meaning |
| ---: | ---: | --- |
| 0 | 8 bytes | ASCII G335C001 |
| 8 | uint32 | 1962 profiles |
| 12 | uint16 | 69 scenarios |
| 14 | uint16 | 4 bytes per count |

The remaining 135,378 uint32 values are scenario-major, then profile order. Total size is 541,528 bytes. Each entry sums residual labeled-capacity allocation counts over the scenario's distinct summed contributions. It does not count local colorings, decompositions, full histories or shortest rewrite sequences.

Scenario 3, records `3`, costs `3`, is the sole nonzero row. All 1,962 entries there are positive, with maximum 1,901. The other 68 rows are zero throughout. There is no scenario for all-zero weight: on these profiles, matching capacity is zero by definition.

## Optimal witness file

data/optimal_witnesses.bin has a 16-byte header: ASCII G335O001; uint32 record count 5772; uint16 candidate-pair count 4; uint16 record width 14. Total size is 80,824 bytes.

Each record contains five one-byte profile counts, one byte for the ordered-pair code 8p+q, followed by four uint16 values: local-option index, A mask, A-central mask and B-central mask. Permitted pair codes are 3, 12, 24 and 33, for (0,3), (1,4), (3,0), (4,1). Records are sorted uniquely by (profile,pair code).

The local-option index addresses the lexicographically sorted contribution/mark list produced by inherited path_pairs.local_table() for that pair. Capacity mask bits follow records (2,3,7,12,14,15,16,17,18); the record-3 bit is excluded. The A mask partitions remaining records between rectangles; the two central masks choose central capacity within each rectangle. Unused capacity is neutral. The constructor places ties in the specified path order.

The 2,886 records with codes 3 and 24 match the records in inherited data/direction_witnesses.bin exactly, including their four uint16 witness fields. The additional two pair choices exchange the fork leaves in both local paths while retaining the same contribution and residual masks.

## Classifications and histories

results/classification.csv has `a,b,c,e,f,minimum_local_rewrites,optimal_changed_record,ordered_pair_mask`. The minimum is -1 for impossible profiles, 0 for matching, 3 for nonmatching. The changed-record field is 3 only in the last class and -1 otherwise; -1 there denotes no single changed record field. The pair mask is the sum of 2^(8p+q) over optimal ordered record-3 pairs and is zero outside the nonmatching class.

The 5,772 certificates are reconstructed on all twenty retained pairs and four (record-17 lower, record-18 lower) choices: 461,760 checks. The matching sweep checks 10,683 profiles on the canonical endpoint configuration and representative retained pair. Endpoint transfer for matching histories is proved in the manuscript; that sweep is not described as checking all eight endpoint configurations. The total is 472,443, excluding the fifteen separately rebuilt saved request/result examples.

Actual histories retain the inherited JSON format: ideal, digits, intervals, first and second. `digits` is irrelevant to these background local graphs. A full-history distance reported by the inherited classifier is not the optimized objective of this paper.
