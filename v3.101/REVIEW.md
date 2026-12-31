# GST v3.101 · Proof and computation checklist

21 December 2026 · Preprint · 19 pages · 44 numbered displays  
DOI 10.5281/zenodo.25431840

## Reading the arguments

The model is the open subset of (4) specified in Section 1. Sections 2–4 study the linearized equations at a realization. Sections 5–6 concern components through real points of this open set. Section 7 removes one class of signed orders independently of whether any of the other classes occur.

| Location | Meaning of the symbols |
|---|---|
| (3), (7), (32) | Lowercase j is the linear coefficient of J. Uppercase P is the product HKO in (7). |
| (9)–(15) | X is I(0). The five coordinates of the determinant program are named u,v,x,p,q in its output. The last variable there is I(1). |
| (16)–(22) | A row has five sextic entries with sum zero. Bold X denotes a variation of the degree-nine forms. Test (22) with the five constant basis columns. |
| (35)–(37) | P is a point of rank 15 and j records Taylor order. H* collects the 15 selected equations. The three indexed residuals are the omitted equations. |
| (38)–(39) | The projection uses a,i,I(0),ℓ,L(0). Its five coordinates differ from those of (9). |
| (40)–(44) | X,Y,Z are lengths. U,V are logarithms and k counts invisible marks in a gap. The position indices refer to the original signed word. |

## Rank and scope

| Ramification sum | Rank of the matrix in (16) | Tangent dimension | Rank of the Jacobian |
|---|---|---|---|
| 0 | 28 | 0 | 16 |
| 0 | 27 | 1 | 15 |
| 1 | 27 or 28 | 1 | 15 |
| 2 | 27 or 28 | 2 | 14 |

This table lists implications at realizations. It makes no existence assertion for any row. A point of transcendence degree one must be in the second row. The Taylor test applies at rank 15 and requires the three quadrics among the 15 selected equations. A nonzero first-order variation alone does not establish a real arc. The upper bound 219,189,888 for the whole normalized set assumes that this set is finite.

## Fifteen checks

| No. | Location | Verification step |
|---|---|---|
| 1 | (1)–(8) | Match the normalization, the split degrees and the 18 scalar equations with [1], [4] and [5]. Check the equality of the coefficient fields using the full internal gcds. Confirm which rank and nonvanishing conditions extend to a complex generic point. |
| 2 | (9)–(13) | Reconstruct the five coordinates using [1] and [2]. Recompute the cubic coefficient even if the quotient drops in degree. Check the signs in 2D, the equality at both singleton roots and the units used in the row scalings. |
| 3 | (14)–(15) | Verify division by b−a before evaluation. Include D=0 and a zero entry of the first column. Expand the leading terms of degrees 5, 10, 9 independently and verify why all six orders exclude a+b−2ab=0. |
| 4 | (16)–(17) | Count the 38 constraints on 28 coefficients. Check the moment degrees, the singleton powers and the congruence at each pair including infinity. Derive the rank-27 criterion from the five homogeneous divisions of [5]. |
| 5 | (18)–(20) | Justify independence of the two local vectors and the division and multiplication argument for the gcd. Derive the exact order at a common zero and the squarefree support at double splits. Distinguish the possible constant term in (20) from the variation of a square under a field derivation. |
| 6 | (20)–(22) | Prove the tangent-space identification in both directions over the dual numbers. Check monicity, the Chinese remainder step, cancellation of units, the four leading coefficients and every split congruence. Check the determinant under reversal and its divisibility by the full local powers. |
| 7 | (23)–(24) | Recompute the ramification budget from the nonzero quadratic. Verify invariance under a parameter change and local rescaling. Check the seventh order at an exceptional double and the common orders of all two-row minors away from the splits. |
| 8 | (25)–(26) | Determine all permitted principal parts of the rational vector field, including the extra pole at a double split. Verify the sign after reversal, the two finite zeros and the normalization at infinity. Show every allowed vector field gives exactly one element of the kernel. |
| 9 | (19), (22)–(27) | At an exceptional double check that the image row vanishes and its pairing has order at least five. For zero ramification bound the local cost inside the primitive kernel, without assuming simultaneous surjectivity. Check the extra conditions at the three fixed points and the scalar at infinity. |
| 10 | End of Section 4 | Distinguish a first-order variation, a field derivation and a real analytic arc. Check why every admissible row over the coefficient field lifts to one derivation at transcendence degree one and why each double root then occurs once in its gcd. |
| 11 | (28) | Recheck the derivation argument over the function field of any irreducible complex subvariety meeting the real set. Verify the ratio degrees 5 and 6, the no-pole argument, the three fixed simple marks, generic rank 15 and all three nonzero derivatives. Include a pencil base point. |
| 12 | (29)–(34) | Recompute the degree list and the minor −L(0)I(1) before and after both affine substitutions. Use [6, Chapter I, Theorem 7.7] to check the weighted count for mixed dimensions, repeated components and the open locus. Explain why an isolated real point on a complex curve is allowed in the conditional total. |
| 13 | (35)–(37) | Choose the three quadrics first. Verify the recursion, the local intersection length on the unique smooth curve germ and the product of the sixteen degrees. Check the inclusive final order and the rational-value argument for an algebraic witness. Evaluate the synthetic chain separately from the GST system. |
| 14 | (38)–(39) | Verify the exceptional-base count by Vandermonde inversion on real points and the use of [1]. Include complex curves with only finitely many real points in the bound for any finite fiber. No specific small base is asserted. |
| 15 | (40)–(44) | Verify the unmarked quadratic argument, sign convention, forced arcs, two-root products with multiplicities, comparisons, strict terms and integer balances against [3, Section 6]. Check both certificates and their common orbit, then regenerate the six tables. |

## The excluded class

The input and output use one-based row numbers. Positions in a word start at zero. The four entries below refer to `data/survivors.txt` before deletion.

| Input row | Signed word |
|---|---|
| 1 | `AGkbHHllM` |
| 6 | `AGkbMiiJJ` |
| 33 | `AjjIImBKg` |
| 75 | `AmLLhhBKg` |

For Y and Z the multipliers are 9,788,913,054 and 195,474. The second verifier checks 12,224 and 5,314 placements, respectively. Both verifiers reject all 16 altered inputs in `code/mutation.py`. The order AGKB decreases from 54 to 50. The other counts stay fixed. The output has 17 classes of size four and four of size two.

## What the computations check

- The test in `code/deformation.py` expands the square of h − ε dρ and extracts the coefficient of ε. It compares that polynomial with −2h dρ before checking the wedge orders. Replacing −2 by −3 preserves the order of h but fails this separate coefficient check.
- The routine in `code/jets.py` accepts exact rational inputs and detects the first nonzero residual in its tested range. The monomial chain reaches order 22,674,816 by substitution. No Taylor expansion to that order has been performed on a realization of (4).
- The two certificate checkers use exact integer weights. The archive provides the certificates required to verify the exclusions without repeating the search.

Use the commands in `README.md` to replay the eight programs, regenerate the six tables and build the PDF twice. Compare the standalone PDF with the archived copy and the two clean builds with the build digest. Only the standalone and archived PDFs are required to be identical to the distribution digest.
