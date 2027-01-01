# GST v3.0 - Research draft 03 (radius clarification)

Date: 11 December 2026  
Author: Koji Okino, SD Lab LLC  
DOI: 10.5281/zenodo.25053174

## Changes from research draft 02

This edition clarifies the reference point of one distance in Lemma 2. It retains research-draft status and introduces no new mathematical result.

The English sentence "At depth six the midpoint is absent." is replaced with:

> With residual radius six measured from the centre, the midpoint is outside the ball.

The corresponding clause in PROOF_ja.md now explicitly measures the remaining radius from centre z and states that the path midpoint lies outside the ball when that radius is at most six. The boundary is unchanged: a path midpoint is six edges from its port and seven edges from the centre. No other part of the English or Japanese mathematical body changes.

Version metadata, README.md and the version field in ZENODO.md are updated. CHECKS.txt retains the complete draft-01 and draft-02 records and appends a draft-03 record. This release note replaces the draft-02 release note in the new package only; the earlier package remains unchanged. The English PDF is rebuilt and the manifest regenerated.

The following eight files are byte-identical to drafts 02 and 01: check.py, forecast.py, graphs.py, seeds.py, plot.py, curves.tex, results.json and SOURCES.csv. The theorem statements, formulae, numerical tables and figure coordinates are unchanged. ZENODO.md retains the same title, description, creator, keywords and references.

## Previous edition and review records

| File | Bytes | SHA-256 |
|---|---:|---|
| GST_v3.0_research_draft_02.zip | 231699 | ce1ac2780a657ae141e90e447695c11455c7d46fc95fcc49da9cbc55a941d10a |
| GST_v3.0_research_draft_02_EN.pdf | 217146 | 63fdfe07bbee98e628f7abeabf7ab8279311ef68b13e57e8e724c50018616276 |
| literature_check_12.md | 14888 | 9e33b5b4f4737f34226967beae61599b15a3f96e690e7d0e2641f345e75bf0d5 |
| literature_check_12_addendum_01.md | 6146 | 445a167c50b5eb7188bb1b09d1eedb1cb8455af7e81e2e7f3efd54b72d76d398 |

The retrieved addendum text matches the Drive provider's MD5, 24307a3bd755819485e06f5719bd62c8. Its full SHA-256 is given above. Review records 11, 12 and addendum 01 are preserved separately; none is edited or added to this package as a new Japanese document.

Record 12 and its addendum are author-side reading and mathematical review, not independent implementation or independent verification. The addendum separates the record-11 file from the 13 previously unchecked draft-01 members. It reports that all 13 now match after Drive readback, completing the 15-member draft-01 check with the two previously checked files. That completion is carried forward as a reported result; those 13 files were not downloaded again in this drafting session.

The addendum clarifies that the visible active count is invariant under reversal of column order and a common lane permutation. Global bit complementation is a different operation and does not preserve that count in general. It is not an additional equivalence allowed by the graph decoder. The paper's inverse-compatibility argument is unchanged.

The previously reported completion of the ledger-ZIP checksum check and PC placement remains on record. This session does not claim a new PC readback. Final placement of this edition is separate from preparation of the draft.

## Validation and remaining scope

Draft 03 is checked by exact source differences, unchanged-file hashes and PDF inspection. Numerical checks are not rerun for this wording-only change. Their latest execution remains the draft-02 run in CHECKS.txt: 315135 forecast comparisons, 3180 count comparisons, 57 decoded graphs, and 187 seven-step seed preparations covering 22440 output columns, all passing. Those runs used the same unchanged programs and results.json.

The offset 1000000000001 was compared with phase-matched updates 105 or 106 after completion by 104; no trillion-step replay was performed. Column-window compatibility uses Lemma 2 to relate it to rooted induced balls. Four successful explicit ball maps and three failed proposed maps remain limited controls. Failure of a proposed map alone does not establish nonisomorphism.

Independent implementation and verification remain pending. Previous qualifications on general proof review, the three original literature texts and the 30 external source-member checks remain applicable. DOI 10.5281/zenodo.25053174 is the author-supplied identifier; public resolution has not been confirmed. No priority or physical-prediction claim is added.

## Review and placement

Keep drafts 01 and 02, records 01-12, addendum 01 and notes 01-17. Place draft 03 separately in the existing V3/v3.0/work area. The next review should confirm the single English sentence, corresponding Japanese clause, version metadata, preserved computational files and delivery checksums. Record new review work in a new file.

After the edition is finalized, copy both the ZIP and English PDF to the PC's V3/v3.0 release directory and to G:/My Drive/AI/V3/v3.0 using the existing localized folder names. The ZIP is expressly included for this release. Files above 400 MB remain on the PC only. The author performs the Zenodo upload. This drafting session made no PC copy, Drive write or Zenodo upload.

The package contains one English PDF. PROOF_ja.md is the sole Japanese document. There is no Japanese PDF.
