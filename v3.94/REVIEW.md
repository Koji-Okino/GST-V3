# GST v3.94 · Proof and computation checklist

20 December 2026 · DOI 10.5281/zenodo.25384331

## How the two theorems depend on the computations

Theorem 1 uses the input classification and the path calculation in Sections 2–5. It does not require the moment certificates. Theorem 2 also uses the exact certificates in Section 6 and the coverage table in Section 8. Section 7 gives an alternative proof for two of the same orders.

| Argument | Input | Excluded | Retained |
|---|---:|---:|---:|
| Three nonconstant singleton factors, Sections 2–5 | 134 | 134 | 0 |
| Two nonconstant singleton factors, Sections 6 and 8 | 738 | 568 | 170 |
| Total | 872 | 702 | 170 |

The checklist separates the algebraic implications in the paper from the finite calculations verified in the archive. Commands and file formats are in `README.md`.

## Row conventions

Each input table is numbered from one. The four path orders with an odd number of M marks between F and G on the positive axis have the following positions. Case encodes sign.

| v3.94 input row | v3.93 input row | Signed word |
|---:|---:|---|
| 794 | 1081 | `AFBLmoGkNComL` |
| 816 | 1115 | `AGCMloFnKBolM` |
| 854 | 1177 | `AlMOcnKgOMlbf` |
| 855 | 1178 | `AmLObkNfOLmcg` |

The left column also gives the v3.93 output row. The v3.94 word at row 101 is `AjOgBhL`. Signed reversal gives `AlHbGoJ` at row 102. Both occur in the certificate represented by row 101.

## Degree nine with three nonconstant singleton factors

1. Compare both input lists with the final v3.93 tables. Confirm the class convention (3), residual degrees (4), the 134 arcs and the four odd M counts in rows 794, 816, 854 and 855.
2. Recover (6)–(7) from v3.92 Section 6 and v3.93 Section 7. Check the units at O and the full order of the difference T45 at both roots of O.
3. Derive (8)–(10) from regularity of T12/T45 at O. In particular, check the required fourth-order vanishing for a double root. Check the factor n in (21).
4. Derive (11)–(14) without selecting a sign of z. Verify the two derivatives and both transformed leading values at infinity.
5. Check (15)–(18) before any division by a delta. Verify both swapped middle coefficients and all three scaled reversals. Reproduce the singular numerator gcd in (19)–(20) by an independent calculation.
6. Reconstruct the cleared expressions (21)–(23) from (14) and (17). Check their scaling, the leading quartic cancellation, the three column choices and each nonzero factor removed in (23)–(24).
7. Recompute both projections, retaining degree drops. Check interpolation bounds 858 and 837, degrees 836 and 809, both power rows, the exact common divisor and the upper bound 361 modulo 10007. Compare the two lists of coefficients in (26).
8. Check irreducibility in (28) and the five choices of reduction in (29). Verify that every proposed characteristic-zero solution extends under each successive localization in Section 5. At the rational half, determine the degrees over the rationals before reduction.
9. Check all roots over the algebraic closure of the residue field for both gcd steps. Verify that the quartic leading term is a unit in each remaining case. Monic division must survive the adjoining and possible collision of the two roots of O.
10. Recompute the two degree-zero gcds and all five nonzero remainders in (31). In the first case compare divisibility by the quadratic with divisibility by its square. Check that ruling out the path suffices for Theorem 1 independently of the moment certificates.

## Degree nine with two nonconstant singleton factors

11. Derive (32)–(36) directly in the affine chart. Check both copies of infinity, sign changes from rotating the cut and the three crossings in representatives 65 and 336. Include the case in which the t-to-the-eighth coefficient vanishes.
12. Derive (37)–(39). Check that conjugate pairs and even real roots have the required sign, including a double contribution at an already recorded root. Verify which variables must be shared. Confirm the two multiplier signs in (36).
13. Independently reconstruct the 149 certificates, including the 2,115 contrasts, 17,431 positive products, 95 nonzero discriminant corrections and the signed orbit coverage of 568 input rows.
14. Derive (40)–(48) without the certificates. Check all degree-nine products, the sign normalizations, the factor at infinity, the two double zeros and the strict contradiction for rows 101 and 102. Count these two rows only once.
15. Compare the five output tables, the two graphs and the 8 plus 162 surviving orders in (49). Check the bilingual displays, typeset PDF, registration text, file manifest, fault tests and fresh calculations. Keep the realizability of the 170 surviving orders open.

## Endpoint multipliers in (36)

The contrast index in this table counts from one within entry 6 of each certificate. The multiplier order is last visible point, then first visible point. Three contrasts meet the crossing condition. Only two of the six multipliers are nonzero. Zero is allowed by (39).

| Input row | Contrast index | Vector | Last | First |
|---:|---:|---|---:|---:|
| 65 | 7 | (1, 0, 0, 0, −1) | 581400 | 0 |
| 336 | 6 | (1, 0, 0, 0, −1) | 0 | 9409680 |
| 336 | 15 | (1, 1, 0, −1, −1) | 0 | 0 |

## Checks in the distribution

- `results/path.log` gives the two resultant degrees, the common degree of 361, the five specializations and the seven final cases. Two have no common quadratic. The other five have nonzero remainders modulo its square.
- `results/certcheck.tsv` records 149 representative rows. The columns visible, invisible and outside count 1,697 visible poles, 415 invisible poles without a crossing and 3 with a crossing. Together they account for 2,115 contrasts.
- `results/excluded.tsv` assigns exactly one reason to each excluded order. The 702 rows and the 170 entries of `results/survivors.txt` partition the input. Only the two profiles in (49) remain.
- `results/negative.log` lists the 30 altered cases rejected by the tests. The first 20 are checked with both certificate verifiers. The unaltered controls must pass.
- `results/documents.log` and `results/pdf_check.json` record checks on the two sources, the 49 numbered displays, the final table, the links, the embedded fonts and the 15 pages of the English preprint.

## Direct dependencies

GST v3.93 supplies the input lists, the path theorem, the endpoint ratios and the contact relations. GST v3.92 supplies the underlying path normalization. Earlier classification steps are inherited through these two papers. The surviving orders are a necessary list. No claim of realization, uniqueness of representatives under every possible symmetry, or priority is made.
