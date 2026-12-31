# Drafting-side validation — GST v3.34 final

14 December 2026 · DOI 10.5281/zenodo.25149744

## Status and scope

The preparation computation passed all finite classification, coefficient and actual-history checks. The separate C++ implementation reproduced every coefficient, local kernel and profile count. The English PDF was rendered and all eight pages inspected. Saved-candidate regeneration and resource measurements are recorded below and in results/.

The final release incorporates the user-supplied report of Claude comparison record 48, which reports no new findings and treats all its checks as drafting-side checks. REVIEW_48.md records the reported scope separately; the original comparison file and checking artifacts were not supplied here. Both distributed implementations share the finite model and mathematical dependencies. Their agreement is not external scientific replication. No fresh older-version global distance solver is run.

## Source identities

The supplied final v3.33 ZIP has SHA-256 `404e9ec22e1afcb4ac9f4b2a0a4a27e3a54f440e12478f9f9c2eb738298b5bb1`; its standalone PDF has SHA-256 `859ab162cff5dc7c45c9bdf1e74c3cede792b1620013dd4c24e1041bc371419c`. All 44 source manifest entries and standalone/archive PDF identity passed. Eighteen inherited code/data files retain exact bytes; their source paths and hashes are recorded in data/origin.json and checked by every full run.

The sole direct mathematical dependency is v3.33. It supplies the domain, canonical matching/background reduction, impossible class, fixed-pair family theorem and prescribed-order compression. The new closed predicate does not read the inherited classification controls.

## Executed finite checks

| Check | Result |
| :--- | :--- |
| Domain | All 12,656 formal profiles, with exact inherited ordering and inequalities. |
| Minimum changes | 10,683 matching, 1,962 one-change, 11 impossible. Matching failure is exactly the two saturated odd-boundary sets plus (21,14,14,5,7). |
| Boundary sets | A counts 567,345,190; B counts 489,290,154; intersection 63; union 1,972. |
| Direction rule | Regular singleton classes 556 and 478, two exceptions each, and 924 bidirectional profiles. All 3,924 fixed-direction decisions checked. |
| Full inherited pair control | All 125,568 ordered-pair decisions freshly recomputed and compared with the closed predicate. |
| Polynomial coefficients | All 5,044 height-41 and 2,984 height-37 nonzero coefficients, including multiplicities. Totals 262,144 and 65,536. |
| Separate algorithm | Direct enumeration of 327,680 labeled assignments; every coefficient and all three integer counts for each formal profile match Python exactly. |
| Local kernels | Both symbolic 27-entry sets equal recomputed inherited local tables and separate enumeration of 104,976 four-event assignments on eighteen points. |
| Counting formulas | G/H formulas checked for every a; boundary totals, intersection, exceptional additions and difference 78 verified. |
| Paper capacity examples | Both displayed allocations for the membership exception use precisely the eight remaining heights and meet every capacity condition. |
| Binary certificate | 40,420 bytes, 2,886 sorted unique keys; exact equality to every positive fixed-direction decision; complete byte consumption. |
| Changed histories | All 2,886 witnesses on twenty retained pairs: 57,720 actual histories with prescribed direction, exact five counts, changed-record set {3} and matching path zero elsewhere. |
| Matching histories | One constructed matching history for each of 10,683 matching profiles, checked on retained pair (497,2,139). |
| Total core histories | 68,403 classifier inputs. The additional 37 saved request/result examples are rebuilt separately. |
| Status handling | Unavailable directions, impossible/matching profiles, invalid length and outside-domain/retained-pair requests distinguished. |
| Regeneration | Every coefficient, count, classification, local-kernel CSV, entire binary certificate, verification JSON and all examples compared byte for byte. |
| Documents | Both boundary tables, per-a count tables, five exceptional tuples, two theorems, one lemma, one corollary, DOI, title, five description paragraphs, six keywords and one reference checked. |

The exact allocation counts in results/counts.csv count capacity certificates, not complete histories. Their maxima across the formal domain are 3,642, 11,702 and 12,768 for matching, forward-mixed and reverse-mixed counts. The mixed-direction sums exclude eighteen zero-cost local contributions; their complete fixed-direction interpretation is asserted on the matching-failure class.

## Final-release execution

The final candidate was written, closed, reopened, CRC-checked, extracted to a fresh directory and executed with:

```sh
python3 -B code/run.py --rebuild --metrics ../metrics.json
```

All 45 candidate manifest entries matched. All 46 extracted files were unchanged by execution. The run passed every core check: 12,656 formal profiles, 3,924 fixed-direction decisions, 125,568 inherited ordered-pair decisions, 68,403 history inputs, 37 examples, complete certificate regeneration and separate C++ reproduction. The log ends with `PASS all GST v3.34 checks`.

| Measurement | Final saved-candidate run |
| :--- | ---: |
| Elapsed seconds | 91.654 |
| Peak parent RSS, bytes | 70,238,208 |
| Peak child RSS, bytes | 90,890,240 |
| Address-space limit, bytes | 27,500,000,000 |

The RSS values are individual-process maxima, not simultaneous sums. Python 3.12.16 and g++ (Debian 14.2.0-19) 14.2.0 were used. The address-space limit was inherited by child processes and assertions remained enabled.

Final sealing adds the three readback receipts and updates this report and the manifest only. All 44 immutable tested inputs remain byte-identical. The final ZIP is reopened to verify its CRC, every manifest entry and equality with the saved standalone PDF. No enclosing ZIP is required to contain its own hash.

The supplied draft's 46 manifest entries and standalone/archive PDF identity passed. Source data, coefficients, classifications, witnesses, constructors and examples remain unchanged; results/finalization.json records the source identity and exact unchanged-file hashes. The review record is incorporated from the supplied report, not represented as an independently opened source file.

## PDF and distribution

The final English PDF is rebuilt with the final-release label and updated review status. Its mathematical content is unchanged. All eight pages were rendered and visually inspected. All thirteen fonts are embedded with Unicode mappings; the three DOI/ORCID links are correct. There are no TeX warnings, overfull/underfull boxes or off-page text blocks. The saved PDF has identical text and rendered pixels on every page to the generated PDF. The build used installed TeX files with a locally prepared format and font map. The standalone PDF and archived PDF have identical bytes.

The English manuscript and Zenodo description contain no AI product names. PROOF_ja.md is the only Japanese-language document; no Japanese PDF is included. Both deliverables are below 400 MB. The numerical address-space limit is 27,500,000,000 bytes.

L: and G: placement remains a user-side step; neither drive was accessed here. The author performs the Zenodo upload. No Zenodo publication status is asserted.

## Limits

Completeness of the closed predicates is a finite exhaustive coefficient proof on the stated formal domain. The analytic arguments explain the listed exceptions and counting formulas; they do not replace that completeness computation. Direction classes apply to record 3 as the sole changed background record. Existing histories and complete cut assignments are not preserved. Local distance three is inherited from v3.33 and is not the global distance between interleaved histories. External scientific replication remains uncompleted. The supplied comparison report covers draft 01; a final-release addendum is not claimed.

