# GST v3.124 · Verification notes

23 December 2026  
DOI 10.5281/zenodo.25530320

## Scope and changes

Record 139 covers research draft 01. The report supplied to the author identified no mathematical issue and made one citation observation. These are drafting-side checks. No external peer review is claimed. The two input digests for that record are listed below.

| Draft 01 item | SHA-256 |
| --- | --- |
| ZIP | `23f2dd8da8340fa311066c8acd7842dc47297690c7ae475322df853c0ff6252d` |
| Distributed English PDF | `8317d05fac018a9b9fa72d4423a866911f0a857b92e91f8183a6397690c60708` |

The final proof of Theorem 2 cites the statement immediately after (31) in Section 4 of v3.123 for the nonvanishing of K₀ℓ. Theorem 3 there supplies the two cubics and (36). Equations (34)–(35) give vanishing in the fiber algebra, and (37) gives the constant coefficient of h. The order of polynomial cancellation and evaluation in (19) is explicit.

The final texts define visibility, specify the real marks in the first sum of (6) and restrict the minimum in (11) to nonnegative integers. English wording and line breaks were adjusted. All 23 numbered displays agree with draft 01 in both languages. All three data files, the mathematical verification programs and the registration metadata are unchanged. Only the document checker and the two PDF build and comparison programs changed among the Python files.

## Orders and certificates

The input table was compared directly with the v3.123 distribution. The two archived checkers read the same 44 trees and use the supplied weights. For each of the 463 leaves, the integer sum is the zero vector, at least one strict weight is positive and only equality weights may be negative. The 419 internal nodes comprise 19 real quadruples, 42 residual triples and 358 nonreal triangles. Five trees have one leaf. There are 25,439 nonzero multipliers, with maximum absolute value 1,077,956,451,183,291,748,352 and maximum tree depth 11.

A separate drafting-side construction from the JSON files also reproduced the 463 cancellations. A supplemental comparison across all 83 inputs checked the common rows, the 498 linear residual cases and both sides of every available branch test, totaling 2,308,230 branch rows. These supplemental runs used temporary programs outside the six-log replay. The integer weights were replayed without a new search. The original exploratory search used a corrected auxiliary objective, a corrected trial logarithm comparison and an updated module import. The accepted proofs depend only on exact row identities and integer comparisons.

To review the geometric inputs, follow the parity of invisible roots at the seam and check that an invisible mark inside a forced gap can coincide with the residual root. The constant in (6) is common to the visible marks of one contrast. Formula (8) requires the real sum identity. For (9) all three orientations use the triangle inequality, with every logarithm doubled. In (10) equality is admitted on either side. Verify that the integer upper bound in (11) enlarges each branch.

Reflection transfers the direct exclusion of entry 44 to entry 18, using zero-based indexing. The resulting 38 candidates include 35 entries in row 2 and the three entries of (3). The three reflection-invariant words in row 2 give 19 orbits in that row. Word invariance has no implication of a fixed geometric point.

## Scale fibers

The previous length bound and the previous Theorem 3 are premises. The ring description after (36) of v3.123 gives divisibility by the monic fiber cubic even for a nonreduced fiber. The syzygy is a polynomial identity. In (19), cancel h before substituting its root. If h is constant, the degree of the third equation drops to at most two, so it vanishes identically at length three. This resolves an earlier draft-stage assumption that the third equation must always be cubic.

The symbolic check verifies the four slopes, the constant coefficient of h, the syzygy and the factorization in (22). The case distinction and the consequences of nonvanishing are proved in the text. Earlier finiteness and length estimates were not rederived. The existence of a real realization, the exclusion of every double pair and the existence of a length-three fiber remain open.

## Reproducibility

Record 139 reports that pdfTeX 1.40.25 produced two identical builds of draft 01. The strict comparison with the archived pdfTeX 1.40.26 binary failed, while the extracted text and RGB pixels at 100 and 200 dpi agreed on every page. On the release host, pdfTeX 1.40.26 reproduced the archived draft digest `2c4994b1da02b2ec616dfa75527f15ab64d5510188d5e71b84b3f39d1f7b2684` exactly. Different environments need separate binary and visual comparisons.

The final two builds agreed byte for byte. Text and RGB comparisons with the reserialized distribution passed at both resolutions. Outside the running header, pages 1, 2 and 5 match draft 01 at both resolutions. The edited pages are 3, 4, 6, 7 and 8. The two build logs and the comparison record are under `results/`.

The seven archived mutations test one branching tree. Record 139 describes a separate sixteen-case test. Its first harness counted only fifteen detections because it omitted an assertion failure. The corrected harness counted all sixteen. During release preparation a document assertion initially expected an earlier wording of the integer condition in (11). The assertion was aligned with the final sentence and rerun. These harness changes leave the mathematical data unchanged.
