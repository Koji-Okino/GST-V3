# Comparison record 48 — incorporation into GST v3.34 final

14 December 2026 · DOI 10.5281/zenodo.25149744

## Evidence and status

The user supplied a report attributed to Claude for comparison record 48 of research draft 01. It reports no new findings and explicitly describes every check as drafting-side checking, not independent scientific validation. This document records that supplied report; it is not a copy of the original comparison file or its 66 checking artifacts. Those source files were not supplied or opened in this finalization session.

The supplied identity for literature_check_48.md is 40,283 bytes, SHA-256 `51236bd58a48249ba4a7f673387a1168850050f809ff4c7309de9ccaef65b290`. This identity is reported, not independently verified here. The report states that the record plus checks48 matched 67/67 on L:, G: and Drive. This session does not claim access to those locations.

## Reported checks

- CP: polynomial multiplication and enumeration of 327,680 labeled assignments agreed on all 5,044 and 2,984 coefficients. All three columns for 12,656 profiles also agreed.
- MB: the 1,973 matching failures equaled A union B union {t*}; a direct test without capacity polynomials gave no discrepancies. Removing the eleven impossible profiles recovered the earlier 1,962-profile class.
- LK: both 27-entry local sets agreed with formulas, CSV data and the previous independently written assignment enumeration within the drafting workflow. The zero-cost set had eighteen entries.
- DR: all 1,962 classifications agreed with the 125,568 prior ordered-pair decisions. The regular classes were 556 and 478, with two exceptions each and 924 bidirectional profiles. G, H, the per-a counts, intersection 63 and difference 78 agreed with domain enumeration.
- DR4: the membership exception was nonmatching; both printed capacity allocations were valid. In each of the four directional exceptions, enumeration found no way to place the singleton in the smaller boundary group.
- CT/EX: all 2,886 certificate rows were read; 57,720 changed histories were assembled. Matching histories were additionally assembled on all twenty retained pairs, totaling 213,660. All 37 stored examples agreed. These matching checks have broader scope than the distributed core verifier's 10,683 representative-pair checks.
- DA/DB/CR: eighteen provenance files, execution receipts, PDF text, tables and communicated values agreed. Reading the predicate code confirmed that it does not read classification tables; the supplied programs were not run in that comparison.
- Mutation checks: all seventeen expected detections fired, both expected nondetections did not fire, and controls behaved as expected.

## R1 and final-release changes

R1 is typographic only. The canonical Zenodo description retains `1 + 2 + ... + 12` with three ASCII periods. The final delivery message uses the same text. No mathematical statement, proof argument, classification, coefficient, witness, or constructor is changed.

Final release labels replace draft labels. Review status and validation provenance are updated. The document checker now expects the final label and the canonical R1 spelling. The verifier's version string and corresponding JSON metadata identify the final release. The English PDF, file manifest and saved-package verification receipts are rebuilt.

## Corrections and limits in the supplied report

The report retains the checking-program corrections: ex48 v2 corrected an expected count, doc48 v2 corrected the expected spelling of t*, and fire48 v2 corrected the X1 mutation target. A failed preparation of fire48 v2 briefly launched unchanged v1 content; it was stopped by the operator with no output. These were reported checking-program errors, not findings against the mathematical package.

The comparison did not execute the distributed C++ implementation, regeneration or saved-package recalculation, and did not visually inspect PDF pages. Release execution and visual inspection are documented separately in VALIDATION.md. No final-release comparison addendum or Zenodo publication check is claimed by this package.
