# GST v3.37 — Data and counting conventions

Profiles use zero-based row indices in data/thirteen_profiles.csv, excluding its header. A row is (a,b,c,e,f). The two boundary counts in rectangle order are (f,e). The classes L, R, D correspond to (3,5), (5,3), (5,5). Numbers are integers. Text is UTF-8. Treat sign strings and color strings as text, retaining leading zeros.

## Ordered tuples

Each positive-height record contributes two zero-based path indices. The JSON keys for the nine records are 2,3,7,12,14,15,16,17,18. Paths at record 3 must match. Each ordered tuple is counted once at fixed endpoints, retained pair and profile, regardless of how many cuts or histories realize it. A tuple can appear under more than one profile. Neither exchange of the two paths nor relabeling of records is factored out.

Use signs in record order (7,15,17) with component sizes (3,4), (5,4), (2,5). A plus sign puts the entire first component before the second on path one and after it on path two. Minus reverses those roles. Zero is the complement and can have positive distance. A star in a pattern accepts any sign. The strings in results/signs.csv, by contrast, are exact signs with no wildcards.

## Tables

| File in results/ | Rows | Interpretation |
|---|---:|---|
| local.csv | 85 | One record, exact sign, cost and ordered pair count. Records 2 and 12 use sign zero by convention. |
| signs.csv | 351 | Every profile and exact sign triple. A one means feasible. |
| patterns.csv | 38 | One constructive coloring per profile and sufficient pattern. |
| intervals.csv | 168 | Each feasible profile and support, with inclusive endpoints. |
| costs.csv | 442 | Every profile and cost 22 through 55, minimum number of changes, total counts. |
| distribution.csv | 2,512 | Positive coefficients by profile, support and cost. An omitted row has count zero. |
| witnesses.csv | 2,512 | A pattern and one path tuple per row of distribution.csv. |

The support mask uses bit values 1,2,4,8,16 for records 2,7,12,15,17. Mask 18 means {7,17}. The columns tuples247 and tuples260 count choices for one fixed value of each other endpoint and one fixed retained pair. The endpoint at record 3 has eight or two possible common paths, respectively. Changing the endpoint at 17 or 18 preserves the counts.

Patterns use colors 0,1,2,3 for F,C,B,E. Each character gives the color of one connected component, ordered by its first event in path zero. The two components of record 3 at endpoint 247 get the same color. Endpoint 260 uses that color for the entire record. One representative cut pair per color suffices. The central first-cut set J consists of indices on the first retained path whose vertex is 499, 491, 481 or 445, as implemented by graphs.case. All twenty choices are checked.

In witnesses.csv the path columns follow records 2,7,12,15,17. All omitted background path indices are zero. The canonical endpoint triple is (247,72,281). To transfer record 17 from 72 to 73, number events along path zero at each endpoint. Look up the target path whose sequence of these numbers equals the source sequence. Both paths transfer separately. Record 18 has a single path at each endpoint.

## Two computations

The Python program uses the inclusion-exclusion polynomials in Theorem 4, retaining the change mask and exact cost. It computes local distances by counting differing pair-order bits. The C++ program enumerates linear extensions from data/posets.txt. Each interval header gives record, upper endpoint, lower endpoint, number of events, relation count and canonical flag. Each following pair gives a strict precedence relation. The first line counts the intervals. Edges swap adjacent events when the resulting word is also an extension.

C++ visits all four-color assignments to twelve blocks. For a two-component record, different colors determine the sign and equal colors allow all three. Each target keeps a set of accepted exact sign triples. The signed local tables are multiplied only over those disjoint triples. The total number of ordered tuples before any profile test is at most 8 × 16 × 105² × 1512² × 126² = 51,219,253,009,612,800 at fixed endpoints, within uint64. All intermediate partial counts are bounded by this value.
