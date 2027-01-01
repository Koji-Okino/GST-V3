# GST v3.6 final release

Date: 2026-12-12  
DOI 10.5281/zenodo.25073511

## Changes from research draft 01

- The abstract now explicitly restricts its two-bit statement to the constructed family of three-candidate cells in Theorem 3. The replacement sentence is: "Separately, we construct a family of three-candidate cells in which the preceding rank requires arbitrarily many prefix bits, while the normalized rank always requires two."
- ZENODO.md is the canonical registration text. Its four possessive apostrophes in the description use ASCII U+0027. The description itself is unchanged from the archive's research draft 01.
- Draft labels have been replaced by final-release labels. The title, DOI, date, theorem statements, proofs and research implementation are unchanged.
- check_scope.py adds an explicit scope check at N=149, s=58, t=104 and d=2. There are three candidates with normalized ranks 5, 8 and 9. The cardinality lower bound is two bits, the shortest distinguishing prefix of these ranks is three bits, and the supplied arithmetic interval reader uses four bits (enclosing width 10). This example is outside Theorem 3's family and does not change its conclusion.
- The original research checker and evidence remain byte-for-byte unchanged. Final verification details are in CHECKS.txt.

## Input identity

Research draft 01 archive SHA-256:

    f72381e3618f179adb871b90f62f0689b7089a8b434a8f09a03ccc5718647d6b

Research draft 01 standalone English PDF SHA-256:

    055cac880f186ec828103cb0fa25ca3e35cc09e01598a94041d6d7f7151163dd

Both supplied files match these hashes. All 22 entries in the input archive's SHA256SUMS.txt match their contents. The supplied standalone PDF and the input archive's PDF are byte-identical.

## Review provenance

The separate review summary supplied with this release reports no required mathematical corrections and identifies the two editorial issues above. Its additional review programs, outputs and record 20 were not supplied in the input archive and were not revalidated or included here. Superseded registration-comparison programs are not required to reproduce the paper and are not added to this distribution; their existing external outputs and hash records should be retained.

This release does not convert author-side checks into independent verification. The arbitrary-parameter results continue to depend on the preceding GST structural classifications. Independent verification remains open.
