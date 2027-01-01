# GST v3.12 review record and checklist

Date: 2026-12-12
DOI 10.5281/zenodo.25093195

## Disposition

The preparation-side report literature_check_26.md, dated 2026-12-12,
was read for this release. Its 30,615 UTF-8 bytes have SHA-256
5943794d9d91a7f609b1c857794a6aeb698bb7ffc978ac12790cccb9c57507a9.
It reports zero mathematical discrepancies and zero required changes to the
draft archive across the seven items below. The report and its checks26/
material remain separate in the project work folder.

W1 concerned extra links and emphasis markup appended to references 13--15
in a message. The registration text in ZENODO.md retains all 15 references
as supplied in the draft file. It contains only the DOI URLs for 13--15.
The page range left open for reference 13 was confirmed as 174--186 in the
publisher's contents and university records. See LITERATURE.md.

The review used its own calculations with the supplied data. Its CNF
numbering followed the delivered verifier. It checked the RUP proof but
did not run the four research commands or reconstruct graph evolution.
A separate recursive search stopped at a 300-second limit and contributed
no result. In the first mutation test a high-bit change did not change the
violation set, so 12 of 13 targets triggered. A revised test forced a
one-bit collision and detected all 13 targets. The report retains both runs.
These tests are separate from the nine controls in the delivered verifiers.

For the final release all four research commands and the optional proof
regeneration ran successfully. Their own records are in release_checks/.
Independent scientific verification remains open.

## Seven items examined

1. Reconstruct the 45 states and 140 distinct cells. Check the state order,
   cell order and the 1,760 integer-horizon occurrences, including both storage
   times. Distinguish cell requirements from the CNF's 46,626 clauses.
2. Check all 21 single-exception witnesses, and the six-bit table satisfying
   these 21 conditions simultaneously. Verify the indispensability argument
   for arbitrary-length incompatible subfamilies, without assuming those
   conditions are themselves incompatible.
3. Check all 42 lower-bound tables and their exact violation sets. Verify that
   every incompatible subfamily must hit each of these sets. Review all 575
   certificate nodes, full branch coverage, disjoint packing bounds and
   normalization by deletion of redundant superset edges. The bound is global
   over all subfamilies, not only over search candidates.
4. Check the 38 listed cell IDs and the six-bit reduction via X. Verify the
   XOR encoding, equality-prefix definitions and child-exchange symmetry
   argument. Check the independent CNF reconstruction and all 136,647 RUP
   lemmas / 6,049,905 hints, culminating in the empty clause.
5. Check the fixed-length corollary: minimum 37 at six bits and 38 at each
   length >= 7; B minus X has minimum storage exactly seven. Verify the
   bijection between all inclusion-minimal six-bit and arbitrary-length
   obstructions, including the role of global injectivity and deletion of X.
6. Check all 38 core-deletion witnesses and the 39-table graph extension:
   actual direct evolution and histories, 4,018 inputs per ring, 109 time
   pairs per ring, all 140 cells for each of fourteen words and four ring/
   storage settings, 17,259,060 hidden-layer recoveries, frozen records and
   all required optimal reads. Do not interpret the count as a new full-family
   encoder theorem.
7. Review the source identities, memory cap, negative controls, separate
   discovery/verification dependencies, literature attribution and the
   preliminary proof-loading and table-generation attempts. No killed run,
   timeout, solver status or reconstructed source is a negative proof.

All checks supplied here are preparation-side work. Independent scientific
verification remains open. The universal endpoint is still 57..61.
