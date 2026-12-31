# GST v3.108 | Proof review and release notes

Koji Okino · SD Lab LLC · 21 December 2026 · DOI 10.5281/zenodo.25453816

## Scope of record 123

Review 123 covered research draft 01 and reported no findings requiring a change to a theorem. It was part of manuscript preparation. The following distinctions apply to that record. The subsequent revisions and release checks are described separately.

| Method in record 123 | Scope |
| --- | --- |
| Exact recomputation | The 32 and 2 inherited entries, all 823 columns, the counts in (14), the 237 inputs, 77 degree failures, six cubic exclusions, the 16 inputs to Section 5, the 138 retained vectors and 70 classes, algebraic identities, specified minors and coefficients, and numerical bounds |
| Separate derivation of particular steps | The common primitive scaling in (12), the rearrangements in (17) and (18), and the double-zero argument |
| Sample checks | Separation of the new centers from earlier components |
| Reading of the proofs | Coverage of local vectors, comparisons and case splits in Section 3, parity and the pencil in Section 4, field arguments in Section 5, generic lengths, regular sequences and simultaneous choice of cuts |

The review did not run the packaged replay or rebuild the PDF. It made no claim of independent peer review. The 138 vectors satisfy necessary conditions only. Existence, finiteness, the exclusion of eleven moving roots and the general degree-nine inequality remain open.

## Revisions and release checks

1. Both proofs of Theorem 1 start from the six-vector theorem in GST v3.107. The proof in Section 2 explains support preservation under the cone intersections and the common rescaling in (12). The second proof makes the nonnegative summands in the height comparison explicit and derives the divisibility by L in (19).
2. Section 4 specifies the local multiplicities and invariance of degree under extension of algebraically closed constants. It explains the extra order of the determinant at a common stationary zero and the selections behind (23). Section 5 details recovery over real inputs, the role of conjugation and the trace calculation even when two quadratic subfields coincide.
3. Sections 6 and 7 explain how clearing denominators gives open conditions on the cuts at a generic point and when to retain only surfaces meeting the open set. Each fixed fiber may use its own choice of cuts. The complete equations of the four-plane in [4, (48)] are included. The five earlier planes are identified by [3, (57)–(62)].
4. The release adds symbolic separation in code/extra.py. It uses rational parametrizations of all 17 centers and clears denominators in equations for their closures. For each ordered pair of different centers, at least one equation of the target pulls back to a nonzero rational function on the source. For the earlier centers it suffices to test necessary equations. The 23 earlier targets are one four-plane from [4], one quadric and five planes from [3], fourteen threefolds from [2] and two three-planes from [1]. The tests give 272 comparisons among the new centers and 391 with earlier centers. They do not infer a multiplicity from a sampled point. The rank bounds and open conditions in the text are essential.
5. The release retains the 54 numbered displays, all 15 TSV files, data files and registration text of the reviewed draft. The two clean two-pass builds produce the same PDF. The standalone PDF has a different internal representation after storage. The comparison in code/pdf_check.py checks text and RGB rendering at 100 dpi for every page. The PDF now maps the large parentheses in (53) to standard characters. Code in documents.py tests their extraction with the recorded renderer. Other extractors may place them on a separate line or flatten exponents. Use paper.tex, the expression in README.md or code/bounds.py for transcription.

## Correction concerning an earlier review

The description in review 122 and the corresponding check in its supplement used only a=b=0 for the earlier four-plane. Its actual equations in [4, (48)] are z=a=b=n=o=i=ell=r=p=0. The earlier noncontainment conclusion survives because the shortened system defines a larger set. The original review files are unchanged. In a separate negative test, replacing the full equations by a=b=0 in the new check correctly stopped it at U. Weakening the equations of U to r=h and p=0 correctly stopped it at R.

## Checker history

During the construction of saturated.py a reflection lookup transposed the wrong labels. The case comparison failed. The replacement interchanges A/B, G/K, H/J, I/L and N/O and has been checked on the representative pairs and the signed orders. The first combined replay ran the individual jobs successfully, then failed its aggregate table count because it expected 13 outputs while only 12 were emitted. The final replay includes saturated16.tsv, a separate map of the sixteen exclusions to the proofs, and the count reconciles with remaining138.tsv. The numerical assertions in the paper did not change.

Record 123 also retains the following development history. In sa123 a literal match missed whitespace. The first version of ic123 used the shortened four-plane equations, and the second reused a coordinate name for a dictionary and stopped with an unexpected exception. In dc123 the counts were sought in the wrong log. A mutation exposed a missing-key exception in el123. Its description refers to lines 57–78 where the copied range was 57–77. In the first fault tests 18 of 20 targeted changes were caught. One failure involved that missing key, and another named the wrong check for a changed report line. After correction the record gives 21 of 21 targeted failures detected, six of six controls passed and two additional expected results. These development files are outside the distribution.

The initial attempt to rebuild the reviewed draft in the release environment lacked a local pdfLaTeX format. It stopped before typesetting. After generating the format and font map in a separate work directory, the two draft builds reproduced the recorded source-build digest. The release builds use the same toolchain and the revised source. No intermediate build is part of the distribution.

## Verification checklist

### 1. Inputs and hypotheses

Compare the 32 inherited files to the v3.107 distribution and the two additional order files to v3.106. Reconstruct the exact 6-row list, including leading zeros, and preserve the distinction between a stationary square and a moving square. Check (1)–(6) and the use of all complex places on the normalized coefficient curve. The two proofs of Theorem 1 have the six-row reduction in common.

### 2. Forced contact

Rebuild the six families of local vectors from the published construction. Check the cone coverage, the signs of all projection differences and the four equalities in (9). Count the positive columns in (10). Recheck the side choices for 111212200 and 111222100. Test the singleton support bound on the actual vector after taking nonnegative combinations. Verify both sums in (12), including the common local scale, the fixed cubic and the primitivity preventing cancellation.

### 3. Second proof

Derive (13)–(19) directly for the four representatives. Verify that the comparison of joint and scalar heights gives a placewise inequality. Check all contact budgets, the exceptional mark in each linear residual, and the role of a stationary partner after cancellation. The assertion about the third minimum in the penultimate step is stronger than the final step needs.

### 4. Eleven moving roots

Check parity for every label in (20), including full quadratics, by the forbidden intervals, the real curve and the divisor at a transcendental value. Verify the eight stationary or persistent orders in (21), primitivity at common zeros and the pencil dimension. Recheck the exact degree and height formula in the pencil case, the divisibility in the moving-square case, and every selection of three roots in (23)–(24). Confirm the real cubic exclusions and the two-line overlaps. Recompute (25) and the possible degrees in (26) from the 48 orders and the 212 assignments.

### 5. All remaining saturated lines

For (27)–(39) derive the two quartic identities and the endpoint relation from the normalized equations. Check the quadratic automorphisms, the unique pairing by reciprocal sums and every recovery over real constants. Verify trace signs and the degree-eight case with disjoint pairs. Recompute the coefficients of the determinant at three nodes. Include the stationary singleton cases with a partial root of degree one or two, the interpolation at possibly nonreal stationary nodes, the linear and quadratic cases for the constant coefficient, and the affine pencil with a moving double zero. Verify that the eight representatives and their reflections exhaust the 16 rows, leaving 138 vectors in 70 classes.

### 6. Components and bounds

For (40)–(52), check the graph ideals on each chart, the codimensions of the omitted boundary, and every center with its reflection. Check the transverse column order, signs of the minors, ranks for the specified cuts and the separate rank bounds valid for arbitrary cuts. Verify the two initial forms at U and the fourth-order term at Z-star. Confirm separation from every earlier removal, the degree of the cone over the twisted cubic and the simultaneous generality of the cuts. Distinguish evaluation of a nonzero minor at a point from a general multiplicity proof. Verify (53)–(54), the timing of the fiber hyperplane and all conditions on real counts.

### 7. Documents and reproduction

Check the 28-page PDF, 54 matching displays, references and fixed ZENODO.md fields. Compare the standalone PDF to the archive member. Regenerate 15 logs and 13 TSV files, distinguishing the two input tables. Check the archive and PDF digests, the two TeX builds and the per-page text and RGB comparisons. Report which of these steps were performed.
