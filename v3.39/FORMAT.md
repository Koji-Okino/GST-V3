# GST v3.39 - Data conventions

All indices are zero-based. Text is UTF-8. A profile is (a,b,c,e,f), while boundary order is (f,e). Endpoint order is (lower3,lower17,lower18). All finite distance counts fix a profile, retained ordered pair, endpoint configuration and common path at record 3.

## Tables

| File | Meaning |
|---|---|
| results/factors.csv | Ordered-pair distance distributions. `internal` counts pairs of component-internal order choices. `full` at record 15 counts pairs of all 1,512 local paths. |
| results/record15_joint.csv | For each internal distance E15 and cross distance X, the number of ordered path pairs and their minimum total distance through one signed ordered pair. C++ checks this minimum over all 144 positive signed pairs for each ordered (w,z). |
| results/distances.csv | 111 rows, distances 0 through 110. `L_or_R` is the count for one fixed unequal-boundary profile; `D` is the count for one fixed equal-boundary profile. Counts include ordered diagonal pairs at distance zero. |
| results/summary.json | Scope, totals and exact coverage of the structured construction sweep. |
| results/execution.json | Saved-input archive digest, per-file hashes, command, outcome and resource measurements. |

The factorizations count all ordered endpoints by distance; they do not enumerate or run BFS on the full tuple graph. L and R each have 108,864 minimum endpoints; D has 217,728. Counts from distinct fixed common record-3 paths are not multiplied into these tables.

## Walks

A walk object specifies `profile`, `retained`, `endpoints`, orientations, internal distances, E, X, exact distance, unrestricted distance, excess, minimum cost ceiling and minimum peak changed-record count. `walk` is the full vertex list. Each vertex has `paths` on records (2,3,7,12,14,15,16,17,18), three signs in order (7,15,17), local cost and the changed-record set.

Each edge changes exactly one path by one adjacent incomparable-event swap. `distance` counts these edges. `cost` at a vertex sums the shortest distances between its two local paths; it does not count the elapsed moves. The retained pair at record 6 is specified separately and never changes. Cuts and interleavings are not stored in these walk objects and may be reconstructed independently at every vertex.

The diameter example has 111 vertices, E=13, X=0 and distance 110. The same-orientation example has 67 vertices, E=13, X=20 and distance 66. The reversal example has 85 vertices, E=X=0 and distance 84. The input format for prescribed endpoints is one `paths` object only, not a whole walk object.

## Verification coverage

The 25,492 structured constructions include 1,512 source paths at record 15, four prescribed target regimes and four ordered orientation choices; a 1,296-case sweep of all source/target internal orders at 7 and 17 and all orientations; the three representative examples; and an identical-endpoint case. Repetitions are retained and reported as checks, not distinct endpoint pairs. There are 1,489,052 vertex occurrences in this sweep. The 2,080 transported constructions are additional checks.

Complete-history reconstructions use all 67 vertices of a same-orientation walk for each of 13 profiles, 20 retained pairs and 8 endpoint configurations, plus all 111 vertices of a diameter walk for the 3 D profiles. The total is 67*13*20*8 + 111*3*20*8 = 192,640. The last common record-3 path at each endpoint is used.
