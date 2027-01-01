# GST v3.13 verification record

12 December 2026 · DOI 10.5281/zenodo.25093216

The seven topics below were reviewed during preparation. The release uses
the same 33 monitored files as the reviewed version. This includes all
primary verification programs, the input tables, the catalogue and the
proof. The final presentation adds details of the size correspondence,
the diameter for arbitrary exchange budgets and two supplementary checks.
Independent scientific verification remains open.

## 1. State space and dependence on record length

The 45 states give 110 distinct nonsingleton rows and 30 triangles. Cell
139 is the entire layer X. The 21 single-exception witnesses force 21
cells in every obstruction when arbitrary finite length is allowed. At
minimum size 38, nine more cells occur in every family. The consequence
for larger inclusion-minimal obstructions uses the negative part of the
v3.11 classification. Each of the nine can separately be omitted.

## 2. Coverage

The 42 inherited edges have no hitting set of size 16. All 5,824 minimum
sets of size 17 were filtered by nine further records, leaving 204. A
direct search on all 51 and the separate include/exclude calculation in
reproduction/check_specializations.py recover the same list. The only
seven-bit table violates X. Adjoining X therefore gives the 71-table
cover for the six-bit queries.

## 3. Incompatibility

The 617 split clauses at depth six enforce the last binary split. The
formula uses a disjunction over candidates. The main verifier checked
35,500 RUP lemmas, including the empty clause, with 1,963,942 hints.
A second implementation used each of the 204 fixed substitutions and
omitted the gate and selection clauses. It reused the structural clause
numbering, mathematical encoding and proof trace. See README.md for the
invariant of the simultaneous checks. A new encoding and independently
generated proofs for each family would be a further check.

## 4. The two choice rules

The two rules give 168 and 36 distinct members, with disjoint classes.
The complete set agrees with the filtered list. The v3.12 example is
member 203. Counts for the five profiles, every cell and every single
deletion are in structure_results.json and evidence/.

## 5. Exchange distances

The default verifier checks the one- and two-exchange graphs for all
20,706 unordered pairs. The extra query check covers budgets 2 through 8.
The largest set difference is seven. For budgets of at least seven,
any two distinct members are adjacent.

## 6. Graph interpretation

The finite occurrence check uses 1,760 nonsingleton occurrences through
time 115. The separate graph test adds horizon 135. It recovers all
140 cells for each of 14 canonical words in each ring and storage setting.
It counts 442,540 saved-state cases, 31,862,880 recoveries and 3,395,560
optimal reads on nonviolated nonsingleton occurrences. The interpretation
uses the structural classifications in the preceding papers.

## 7. Provenance and reproducibility

The four standard checks and the additional query and specialization
checks passed. The optional replay of the search and regeneration of
the proof also passed. The initial missing-level failure, stopped search,
inventory rejection and successful rerun are documented in reproduction/.
The six references and their roles are identified in LITERATURE.md.
The logs are author-side evidence. No external endorsement is implied.
