# Data formats — GST v3.34 final

All indices are zero-based. All arithmetic used to determine membership is exact integer arithmetic. Capacity counts distinguish labeled records, not complete histories.

## Formal profiles and coefficients

results/classification.csv has columns a,b,c,e,f,minimum_changes,direction,ordered_pair_mask and contains all 12,656 formal profiles in lexicographic order. minimum_changes is -1 for impossible, 0 for matching, 1 for one change. direction is not_applicable outside the one-change class. The pair mask is zero outside that class and otherwise uses bit 8*i+j for the ordered record-3 pair (i,j), as in v3.33.

results/counts.csv has columns a,b,c,e,f,matching,forward,reverse. matching is Z_h. forward and reverse are the sums of residual Z over the two 27-entry mixed kernels. Those counts are computed on the whole formal domain, even where matching is possible; only on a matching failure do they give the complete fixed-direction zero test. The 18 local zero-cost contributions are excluded from these two columns. Values count allocation certificates, not cut assignments or full histories.

results/coefficients.csv has columns height,C,F,B,E,multiplicity. The height-41 block has 5,044 rows and the height-37 block has 2,984. Rows within each block are sorted by (C+F,C,B). The coefficients count labeled-record assignments to the four groups. Their totals are 262,144 and 65,536. Group order is A-central, A-boundary, B-central, B-boundary. Neutral capacity is included in the assigned group and need not be used for the requested nonneutral count.

results/local_contributions.csv has columns direction,a,b,c,e,f. Direction 0 means 0 -> 3; direction 1 means 3 -> 0. Each lexicographically ordered block has 27 entries. These are distinct local five-count contributions, with no multiplicity from cut assignments.

## Complete fixed-direction witness certificate

File: data/direction_witnesses.bin.

Header, 16 bytes:

| Offset | Bytes | Meaning |
| ---: | ---: | :--- |
| 0 | 8 | ASCII G334D001 |
| 8 | 4 | Little-endian unsigned count, 2886 |
| 12 | 2 | Number of fixed direction codes, 2 |
| 14 | 2 | Record size, 14 |

Each 14-byte record:

| Offset | Bytes | Meaning |
| ---: | ---: | :--- |
| 0 | 5 | a,b,c,e,f, one byte each |
| 5 | 1 | Ordered path-pair code: 3 for (0,3), 24 for (3,0) |
| 6 | 2 | Little-endian index into that pair's inherited local contribution list |
| 8 | 2 | A-record capacity mask |
| 10 | 2 | A-central capacity mask |
| 12 | 2 | B-central capacity mask |

The masks retain the nine-record index order (2,3,7,12,14,15,16,17,18). Bit 1, for record 3, must be absent. The A-central mask is a subset of the A mask; the B-central mask is a subset of the remaining-record complement. The A-boundary and B-boundary masks are the corresponding differences.

The local-option index uses data/local_pairs.json from v3.33: the list for pair code 3 or 24, including its eighteen zero-cost options. A selected option belongs to the new 27-entry mixed set. The constructor recomputes that local table and uses its prescribed four-event marks; the inherited table is checked bytewise as a source control.

Keys (a,b,c,e,f,paircode) are strictly sorted and cover all 2,886 positive fixed-direction decisions. Total length is 16+2886*14=40,420 bytes. The verifier reconstructs every witness on every retained pair. All counts, capacities, exact paths, universal classification and changed-record set are checked.

Deterministic regeneration chooses the first symbolic contribution with a positive residual capacity count, then the lexicographically first feasible capacity tuple and first labeled assignment for that tuple. The compact masks record this assignment. These choices are existence witnesses and do not count all realizations.

## Source controls and examples

The eighteen unchanged inherited files are identified in data/origin.json. data/v332_profiles.csv and data/v333_profiles.csv are comparison controls. code/criterion.py reads neither table. The latter is the v3.33 results/profiles.csv under an explicit source-version name.

examples/histories.json contains 37 request/result records. These include both direction requests on the five exceptions and two singleton representatives, one construction of the membership exception on each of the twenty retained pairs, and matching/impossible/outside-domain requests. Rejected requests contain no history.

## Separate implementation

code/independent.cpp has no classification-table input. It enumerates base-four assignments of the labeled record heights into four groups, accumulates every coefficient, and evaluates exact rectangle sums. It also enumerates four-event cuts on eighteen points, checks the two prescribed orders and removes zero-cost contributions. The complete coefficient, local-kernel and profile-count CSVs must match Python byte for byte.
