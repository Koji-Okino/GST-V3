# Finite data formats — GST v3.33

All integers in binary fields are unsigned; multibyte fields are little-endian. Indices are zero-based. Numerical assertions must remain enabled.

## Local paths and marks

Named-event order is (270,271,265,267). The four-event relations are (1,2) and (1,3) in that indexing. The eight path orders are taken from final v3.32 and listed in the paper. A pair code is 8*i+j, with i the first-history local path and j the second-history path on 273 -> 247.

The common support is listed in data/local_pairs.json: A points in x-major order, x=0,1,2 and y=3,4,5, followed by B points, x=4,5,6 and y=0,1,2. Four-mark assignments are enumerated lexicographically in named-event order. Retain the first witness for each contribution and path pair, then sort each pair's contribution tuples lexicographically. A local option index refers to that sorted pair-specific list. The JSON contains 64 lists and 1,556 options in total. Each entry holds counts=[a,b,c,e,f] and four [x,y] marks.

## Ordered-pair mask

results/profiles.csv has columns a,b,c,e,f,ordered_pair_mask,direction_class. The rows are lexicographically ordered by the five counts and contain exactly the 1,962 profiles with min_changes=1 in data/v332_profiles.csv. Bit 8*i+j means pair (i,j) is possible. The only masks are:

| Class | Decimal mask | Profiles |
| :--- | ---: | ---: |
| forward_only | 6168 | 558 |
| reverse_only | 12935233536 | 480 |
| both | 12935239704 | 924 |

The minimum is over actual realizations with record 3 alone changed. A mask is not a count of full histories.

## Complete constructive certificate

File: data/path_pair_witnesses.bin.

Header (16 bytes):

| Offset | Length | Meaning |
| ---: | ---: | :--- |
| 0 | 8 | ASCII G333P001 |
| 8 | 4 | Number of records: 11544 |
| 12 | 2 | Number of possible ordered pair codes: 64 |
| 14 | 2 | Record size: 14 |

Each 14-byte record:

| Offset | Length | Meaning |
| ---: | ---: | :--- |
| 0 | 5 | a,b,c,e,f, one byte each |
| 5 | 1 | Ordered pair code 8*i+j |
| 6 | 2 | Index in that pair's local option list |
| 8 | 2 | A-record mask |
| 10 | 2 | A-central capacity mask |
| 12 | 2 | B-central capacity mask |

Masks retain the nine-record indexing of v3.32: (2,3,7,12,14,15,16,17,18). The bit for record 3, value 2, must be absent from all three masks. Thus the remaining-record mask is 509. The A-central mask is a subset of the A mask; the B-central mask is a subset of the remaining records outside A. Exact capacity inequalities appear in Lemma 2. The masks specify available capacities; the requested central and boundary counts are distributed within those capacities.

Keys are (a,b,c,e,f,paircode), strictly sorted. The reader consumes the whole file and checks header, length, uniqueness, exact positive coverage, local option bounds, nonnegative residuals, masks and sums. Regeneration chooses the first feasible local option and the deterministic inherited subset-sum witness. Total size is 16+11544*14=161632 bytes.

## Separate program

code/rebuild.py exports eight four-event orders, twenty triples (H,l,r), eight remaining heights and the 1,962 target profiles into a temporary text input. No Python local contribution set, pair mask or certificate witness is passed to C++.

The C++ program enumerates full supports and produces a contribution-to-64-bit-pair-mask table for each retained case. Python compares all twenty tables with its eighteen-point enumeration. The C++ zero-cost convolution uses mixed-radix base 42 keys; cumulative height never exceeds 37, so adding contribution keys has no digit carry. Its final set has 699,136 keys. It computes profile masks by adding one independently enumerated four-event contribution to a residual in that set.

The finite inputs and inherited mathematics are shared; this algorithmic separation is not a claim of external scientific replication.
