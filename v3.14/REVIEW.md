# GST v3.14 verification record

12 December 2026 · DOI 10.5281/zenodo.25093453

The release preserves all 30 monitored files, including the records,
the certificate, the primary verification programs and the expected
results. The registration date is explicit. Section 5 distinguishes a
necessary violation of X for arbitrary labels from the identity of the
only such record within each supplied collection. The two supplementary
checks in sections 5 and 6 below were added during release preparation.
Independent scientific verification remains open.

## 1. Length and the order of choices

The collection is fixed first. For each compatible query, one record
must work in every requested cell. Adding X to a six-bit query of size
at most 37 gives a set of size at most 38, including when X was already
present. Any witness of that augmented query truncates to six bits.
Removing X from a smallest arbitrary-length obstruction gives a query
requiring a violation of X. Record 20 covers all queries omitting X.
Padding therefore works for any fixed length of at least seven.

## 2. Coverage and the original records

The reconstructed violation sets leave 45 and 46 residual edges for
the new collection and the retained old records. Both an include/exclude
recurrence and branching over a shortest remaining edge give minimum
size 17 and the same 204 minimizers after the 21 forced cells are added.
All 67 retained old records have private queries. The 66 six-bit private
queries remain private after X is removed. The old optimum is unique in
each regime. The new collection retains 57 records and adds nine.

## 3. The 37 records violating a cell of B

The singleton intersections with B are disjoint. There are 21 classes
with one forced record, five requiring two apiece and two requiring
three apiece. For cells 61 and 62, respectively, cells 33 and 34 lie
outside U. The enlarged unions exclude using the same two witnesses for
all deletions in either class. All 145,656 proper extensions in the seven
classes have explicit witnesses. Equality in the bound fixes 21 singleton
violation sets. This requirement alone does not imply unique labels.

## 4. The 29 records satisfying B

The 29 queries give 400 incompatible pairs between groups and six
compatible pairs within the two triples. Neither triple has a joint
witness. The maximum pairwise incompatible subfamily has size 25.
The 29 queries alone need 27 records. The 101 and 99 proper extensions
for queries 4 and 10, together with the two incompatible complements,
force two further records. The resulting lower bound is 37 + 29 = 66.

## 5. Incompatibility

The CNF selects at least one of 615 rows, representing 521 distinct
families. The 617 split clauses at depth six are included. The primary
checker verified 86,659 RUP lemmas and 6,574,536 hints through the empty
clause. A second checker replayed the same trace under all 615 fixed
choices. Regeneration produced an identical proof.

The supplementary check_bits.py reads the indexed cell sets, reconstructs
the coordinates, encodes the 270 label bits and uses Glucose 4.2 via
PySAT. All 521 separate calls returned UNSAT. The 51 positive controls
with fixed label bits returned SAT. These calls share the same instance
list and use a single incremental solver for the negative tests. They
provide a computational cross-check, with no additional proof traces.

## 6. Single deletions

The 40-query packing has 780 incompatible pairs. The explicit 40-record
cover serves all 7,072 distinct queries. The six-bit problem has 6,868.
Each collection contains 128 optimum deletion covers in each regime.
Removing record 20 gives the bijection.

The supplementary check_six.py verifies the 741 pairs of the 39-query
six-bit packing by containment. In a cover of size 39 there must be
exactly one record for each packing member. The disjoint sets of choices
give 24,576 candidates in the new collection and 55,296 in the old.
Filtering on every six-bit deletion gives exactly the projected sets
of 128 designs in both cases.

## 7. Reproduction and scope

All four main commands passed on the release inputs. The graph check
recovered the 140 cells within each of 14 canonical words at all four
ring and storage settings. It recorded 29,207,640 recoveries and
3,177,048 optimality checks. A recovery may use a longer prefix on
a violated cell. The interpretation relies on prior graph classifications.

The comparison against the v3.13 release matched all 14 source entries.
The query program passed the checks on 408 catalogue entries and
15,300 indexed deletions. The logs cover the exhibited data and the
final proof. The exploratory search history is summarized separately
in reproduction/search_notes.md.
