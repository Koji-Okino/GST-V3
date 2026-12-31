# GST v3.105 · Proof review and release notes

21 December 2026 · DOI 10.5281/zenodo.25450189

## Scope of check record 120

Record 120 concerned the first research draft. It reported no findings and two editorial observations. The calculations and comparisons in that record were part of manuscript preparation. They did not certify the four theorems or the complete arguments in the cited works. The record predates the revisions listed below.

| First research draft | Bytes | SHA-256 |
|---|---:|---|
| Distribution ZIP | 357,789 | `a1a4dedb4e998be14f98951d0c8457e4abb619160ec5e0c1310bf51bb074e1c7` |
| Distributed English PDF | 308,482 | `08d48229871856feb8c255265804b6634ebdae6f5a4b3795a09cb923fa84fea8` |
| Typeset English PDF | 259,196 | `5b155b0ab39c89d53be3c99ce725f290320b65423ecc8afeec26881e4d9901de` |

The original draft was rebuilt twice. Both outputs matched the typeset digest above. The distributed draft agreed with them in extracted text and RGB pixels at 100 dpi on all 30 pages. See README.md for the release PDF digests.

## Editorial changes

- The opening section now explains local notation. The English and Japanese texts distinguish the split F from the normalized column, the different uses of D and q, and the functions and coordinates of Sections 5 and 6.
- Two invisible characters occurred in accompanying text outside the draft documents. The document check rejects U+2060 and U+FFFC in both sources, the registration file and the two English notes. ZENODO.md remains byte-identical to the draft.

## Clarifications and additional checks

- Sections 1–2 give the local determinant argument, the normalization of a primitive column, the choice of nonzero minors in rational recovery, descent to real constants and the degree sum of the annihilating rows.
- In (20), if two images share a value on X, the same three projections with that value and q identify the normalized columns. This covers the possibility that different roots map to the shared value. The argument needs uniqueness for the labelled data, beyond the field containment in (8).
- Record 120 checked that both moving-double vectors were discarded without comparing their individual chart names. The packaged interpolation programs also distinguish those names. In order ABFHIJLNO the row `111202210` has stationary I and O and uses `double-A`. The row `111222001` has stationary L and N and uses `double-B` after reflection.
- Section 5 explains the order at a zero of T by contraction with the normalized column. It states the antilinear involution on quintics, handles the endpoints of the excluded interval and treats the parameter at infinity. The extended conic_check.py verifies the discriminants and sign conditions algebraically. It uses the substitutions h = 9 + 16z/(1 + z), h = 5 + z and h = 3 + 2z/(1 + z) on the corresponding intervals. The endpoint h = 25 is checked separately.
- Section 6 specifies the projection coordinates and its value at a common zero, explains why earlier removals preserve the later centers, and gives the three linear bounds used with (65).

The four theorems retain their hypotheses and conclusions. All 66 numbered displays, the three TSV files and the registration text agree with the draft. The 20 questions below give a checklist for reproducing the arguments. The two prior GST papers supply inputs. The checks in this archive do not reprove those papers.

## Recovery and the residual determinant

1. Derive (1)–(5) from the v3.104 profile and records. Check conjugation, the stationary multiplicity of F, the lower bound of three full splits and independence of each triple.
2. In (6)–(7), confirm the length eleven, including a projected zero direction and the second order at a selected moving double root. Check that a nonzero solution gives the correct projective ratio even if it is not primitive.
3. Recover the column from the three ratios using the degree-nine bound and normalization at infinity. Check descent to the input field, including unordered pairs and the grouping of nonreal stationary roots.
4. Check both real and complex fields in (8)–(9), the forbidden intervals from the words, persistence of the normalized open conditions and parity by the primitive element argument.
5. Check the divisor of the bivector in (10), primitivity via v3.103 (25), consistency of quotient volumes and the Plücker relation of (11). Verify the minimal basis degrees and the square divisibilities in (12).
6. Compute every center with a third indicator from (2). Check the stationary and moving singleton multiplicities and the exclusion of a moving singleton on the center in (13).

## Ten distinct moving roots

7. For epsilon zero verify (14)–(16), including all common factors at infinity and at a stationary double root. Distinguish the pencil field from the normalized coefficient field.
8. Reconstruct (17) from the orbit of a two-element subset of a transitive cover. Check the degree divisibility for simple roots, the compositum bound and the faithful edge action for the two exceptional four-cycles.
9. Enumerate (18) from scratch. Confirm 236 = 67 + 54 + 4 + 2 + 109. Compare the witnesses, including the two examples in the text.
10. For epsilon one verify the projective determination over the field of q. Check the primitivity after removing Z, the degree in (19), and the disjointness of conjugate root sets in (20) even when distinct roots have the same image under different embeddings.
11. Reproduce (21), including the distinction between the two mark lists. Confirm 122 = 16 + 34 + 26 + 4 + 42. Reflect the four special vectors by the labelled involution, and read (23) from the 212 orders.
12. Derive (22)–(26) directly from the normalized equations. Verify irreducibility in t by parity, the simple-root limit, the forced value of c at zero and the sign of the leading discriminant coefficient.
13. For (27)–(28) check the degrees in t and q, the two roots of I, separability, the unbounded real interval and the extension of the embedding with fixed a.
14. Check (29) for eight vectors, and the two evaluations of (24) for the moving-double pair, including the original and reflected chart labels. Verify (30) by full-label count. The table counts candidate vectors, with no assertion of realization or of exclusion of m = 10.

## Quintic row and the conic

15. Starting from v3.104 Proposition 1 verify the extra order at a zero of T, and select an unmarked dependent quadruple from (32). Check (33)–(34) including all three integrals, signs and the interval crossing.
16. Derive (35)–(37), including a zero at either endpoint, projective rescaling, reality of the scale and the possibility of a reducible conic. Verify the entire excluded interval in (38)–(40), including both endpoints.
17. For conjugate zeros check the real structure in (41)–(43), the normalization and the point at infinity. Recompute the real matrix in (46), the Wronskians in (48) and the discriminant in (49). Check the signs at h = 5 and the zero count via (50).

## Infinity, multiplicities and bounds

18. Rebuild the seventeen equations (51)–(53). Check the complete intersection argument in the stated charts and elimination (54). Verify the rank-three quadric, minor −896, slope 22/7 and coefficient 176/7 in (55)–(56).
19. Check the common two-parameter tangent substitution, minor 43,008 and coprime leading forms giving length twelve in (57)–(61). Independently verify both conjugate pairs (62)–(63), the four minors, cubic coefficients 98 and 242 and simultaneous genericity. Check the retention of intermediate components, in particular at the earlier four-plane, and the timing of the hyperplane cut for a fixed infinity fiber.
20. Derive (64)–(66), the level-one, integer-base, exceptional-double and arc bounds. Separate unconditional bounds from the finite-set implication. Compare the seven inherited files, both sources, 66 numbers, 30 pages, links, registration text, all checksums and the two PDF identities in README.md.

The open questions include existence, finiteness of the full normalized real set, complete exclusion of m = 10, exclusion of F as a persistent double split and the uniform bound 18 in degree nine.
