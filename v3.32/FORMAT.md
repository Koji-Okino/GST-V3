# Certificate formats — GST v3.32

All multibyte integers are unsigned little-endian. Both readers consume the last byte and reject trailing data, truncation, incorrect headers and duplicate/unordered keys.

## Common local-option ordering

Records are ordered [2,3,7,12,14,15,16,17,18]. At each canonical interval, order events by the lexicographically first saturated path. Connected components of the comparability graph are ordered by their smallest event index.

For each component, enumerate color words lexicographically over 0=neutral, 1=central, 2=boundary. The two nonzero color classes must be convex and mutually incomparable. Retain the first word for each (central count, boundary count), sorting those count pairs. Emit its A option before its B option. A size-k component with central count x and boundary count y contributes (k,0,x,0,y) in A and (0,x,0,y,0) in B.

Convolve these ordered component options within a record, retaining the first component-choice tuple per five-count vector. Sort the resulting vectors lexicographically. This is the local-option index order. Cost zero is exactly Lemma 1's criterion; every other local option has cost one. data/record_options.json records these choices, but code reconstructs and compares the entire table.

## Minimum-cost certificate

data/minimum_witnesses.bin has 290,851 bytes:

1. Eight literal bytes G332W001.
2. A 32-bit row count, 12645.
3. A 16-bit record count, 9.
4. A 16-bit stride, 23.
5. Each row: five one-byte profile counts, followed by nine two-byte local-option indices.

Rows are in lexicographic profile order. Their profiles must be exactly all formal profiles except the eleven structural exceptions. Every option is checked, its contributions are summed, and its total zero/one cost is compared with the reported minimum. The zero-cost lower bound is separately tested by subset sums. No inference of impossibility relies on a missing generator row alone.

## Location certificate

data/location_witnesses.bin has 49,016 bytes:

1. Eight literal bytes G332L001.
2. A 32-bit row count, 3500.
3. A 16-bit record count, 9.
4. A 16-bit stride, 14.
5. Each row: five one-byte profile counts; one-byte actual changed-record number; two-byte local-option index; three two-byte masks A, AC and BC.

Mask bit i refers to the ith record in [2,3,7,12,14,15,16,17,18], not directly to record number i. A is the set of residual records assigned to rectangle A. AC is its central-capacity subset. BC is the central-capacity subset of the complement among the other eight records. None may include the exceptional record. The verifier checks subset containment, exact A capacity and the two residual capacity intervals.

Rows are ordered by (profile, actual record number). Their keys must be exactly the positive decisions from all 17,658 profile/location tests. The local option must have cost one. All remaining records are reconstructed with path zero; the exceptional record uses its convex-color assignment. The resulting actual history must have exactly that changed record, the stated profile, and universal attainment.

## CSV masks

results/profiles.csv has columns a,b,c,e,f,min_changes,one_change_mask. Minimum -1 denotes structural impossibility. For minimum zero, the location mask is zero and does not claim to classify optional nonminimal changes. For minimum one, masks 2, 6 and 166 encode {3}, {3,7} and {3,7,15,17}. No other mask occurs in the formal domain.
