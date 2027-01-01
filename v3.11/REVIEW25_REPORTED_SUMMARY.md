# Reported review record 25: release summary

Date received: 2026-12-12
Scope: GST v3.11 research draft 01

This is a summary of the review report supplied by the user in the release
conversation. It is not literature_check_25.md and does not replace that record.
The original record and the 24 checks25 files were not supplied in this session;
their reported contents, execution history, and placement/readback were not
independently inspected here. No full hashes are reconstructed from abbreviated
hashes. The report describes preparation-side checking, not independent
scientific verification.

## Reported results

- All seven items in REVIEW.md checked; zero mathematical discrepancies and
  zero required corrections.
- The 140 distinct cells agree between formula and integer-time construction;
  1,760 occurrences. All 20 tables have exactly their designated exception.
- The disjoint partition 20/3/61/56 covers all 140 cells; the 56 negative traces
  also failed under the reported review recursion. Reported trace totals agree.
- The arbitrary-length 21/119 argument was read and checked; one_cell.json
  reportedly matches the v3.10 release byte for byte.
- Common penalties occur only at R_2,1,0 (78,79), T_4,0 (106,107), T_6,0
  (110,111), and X (from 114); 17 locations retain all common minima.
- Reported counts 875,924 and 18,394,404, the 14 inherited members, and the
  attempt01/02 correction agree with the documentation.
- All 12 intended detectable mutations were detected; the single intended
  undetectable control N1 was not detected.

## Optional observations and release response

O1: CHECKS.txt described the initial stderr as transcribed from the tool result,
whereas reproduction/initial_attempt.md used captured/preserved wording.
The latter now uses the same transcribed wording. The log bytes are unchanged.
The original note is retained under release_history/draft01/reproduction/.

The keywords in ZENODO.md now use semicolons, matching the supplied registration
text. Their terms and order are unchanged.

## Reported review-program history

subst25 v1 read the table from the wrong source file; v2 corrected the target
to locations.tex. The report says v1 and its output were retained.

src25 v1 stopped with KeyError / FAILED_UNEXPECTED_EXCEPTION (exit 1) because
of the source CSV column names. v2 corrected access, retaining old display
labels with that limitation recorded.

fire25 v1 had an incorrect expected value (M10: 325, not 323); the run was
operator-stopped before any case output (zero bytes). v2 reran the full suite.

time_probe.py reportedly contained a working-environment path and was not
placed; only its hash was recorded. No copy is included here.

## Reported placement

The user report states that literature_check_25.md (31,500 bytes) and the
24 checks25 files were placed under V3/v3.11/work/ and read back with 25 matches
on L:, Drive, and G:. These destinations and original files were not accessed
in this release session. Keep those originals in their existing work folders.
