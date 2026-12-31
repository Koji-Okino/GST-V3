# GST v3.100 · Proof and computation checklist

21 December 2026 · Preprint · 14 pages · 46 numbered displays  
DOI 10.5281/zenodo.25416809

## Reading the proof

Theorem 2 is proved first, on pages 3–9. It concerns every pair in the interpolation kernel. A derivation enters only in Section 5, where Theorem 2 is applied to prove Theorem 1. Proposition 2 on pages 12–13 tests a different implication. A successful division produces the unique row with the required moments. Constructing a nonzero derivation from such a row remains open.

## Notation across sections

| Location | Meaning in the paper | Corresponding symbols in the calculations |
|---|---|---|
| (4), (6) | D is the difference n − o. The two sums in (6) are Θ₃ and Θ₄. | D3 and D4 in identities.py follow the notation of [4]. |
| (12)–(14) | In each ordered list the resultant evaluates the earlier polynomial at the roots of the later one. | crt in compress.py uses resultant(q,p,t) for p preceding q. |
| (23)–(30) | m is the common multiplier and p = λm. The two linear factors are written out in (27)–(28). | P, p and q in dzero.py denote the starred quadratic, p and the starred scalar. |
| (31)–(34) | The free column is bold Y. The local parameter is ρ. The value at the mark is γ. | h and c in fixed_marks.py denote ρ and γ. The two index pairs are in increasing order. |
| (35)–(39) | The counting lemma uses ν variables. | identities.py checks both 15-variable substitutions in the 16-variable model. |
| (41)–(46) | The free column is again bold Y. The chosen entry at a split is the local unit with subscript C. The point τ is a or b. | c in the split tests of row_lift.py denotes the local unit. |

## Intermediate matrix in (14)

The input change in compress.py runs from the eleven low coefficients of T, the four coefficients of the cubic and the two quotient coefficients back to the original input. Its determinant is 2^(−13). Multiplying the resulting matrix by 2 removes the halves from the output rows. The first block has size eleven. The last six entries in the bottom row are (0, 0, 0, −1, 0, 1). Adding the sixth remaining column to the fourth leaves a positive pivot at the bottom right.

The code then removes multiplication by S and the second simultaneous remainder map. It compares the full 5 × 5 matrix with the columns of (14), including when the determinant vanishes. In the ordered basis ending in 1,t, the lower 2 × 2 block evaluates to E with its columns interchanged. The three singular systems therefore test more than equality of two zero determinants.

## Five priority derivations

1. Start with the unmodified congruences of [4, (24)]. Recover E, the kernel inverse and the scalar in (13) with the chosen row and coefficient orders. Include a repeated quadratic root.
2. Starting with a zero of the cubic at either finite mark, derive both products and the two sign contradictions without using the old choice between the slopes. Recover the sign table from the raw words.
3. Under a zero at infinity, independently check the BGKA contradiction, every cancellation in the AGKB case and the application of [2, Theorem 2]. A gap here would affect the third projection.
4. Derive all three local determinant expansions and both fiber bounds. Check the common zero of the two affine coordinates, the degree drop in (36) and the open-set hypothesis of the counting lemma.
5. Derive both implications of the sextic row test in local rings with full multiplicities. Check roots at infinity and possible shared roots of the residual quadratic and split factors. Explain the remaining step to produce a derivation.

## Fifteen detailed checks

| No. | Issue to check | Supporting material |
|---:|---|---|
| 1 | Match the labels, monic factors, normalization and scalar lambda to [1] and [4]. Confirm the two predecessor input digests and the action on the 80 words. | (2)–(4), catalogue.py |
| 2 | Prove (6) and (7) for arbitrary kernel pairs using only the pair congruences. Verify each product and the common slope at M. | [4, (16)–(20)], identities.py |
| 3 | Account for every finite pair once in SP and Q. Check the leading term of V, division by AB and the inverse map, including d equal to zero. | (8)–(11), compress.py |
| 4 | Track the powers of two, the row permutation, both remainder maps and the final pivot. Check all five columns of (14), the order V,U and the sign of b minus a. | (12)–(14), compress.py, compression.tsv |
| 5 | After division by G or K check every remaining congruence, the factor M and both degree-eleven products. Prove neither constant in the ratio can vanish. | (15)–(16), fixed_marks.py |
| 6 | Count the signs from both sides of each mark, including quadratics with no sign change. Test both ratios at A and B in every order. | (17), endpoints.tsv, charts.tsv |
| 7 | Check that r can be scaled to one, then use the coefficient of degree five. In BGKA verify the signs of lambda, IL, N minus O at both points and D. | (18)–(21), catalogue.py, dzero.py |
| 8 | In AGKB check that the auxiliary quadratic is monic and coprime to HJ. Confirm the common multiplier and the affine quotients even when c equals one. | (22)–(26), dzero.py |
| 9 | Recover the two affine factors from [1], the two positive endpoint ratios and the identity forcing a+b=1. Check the hypotheses of [2, Theorem 2] before invoking reflection. | (27)–(30), dzero.py |
| 10 | Derive the determinant in the reversed chart with its minus sign, the square in the denominator and the two complementary labels at each mark. Check the local signs −1, −1, +1 before applying the chart sign. Equal derivatives in the nonzero block give zero. | (31)–(34), fixed_marks.py |
| 11 | Check the extension of derivations and countability over a fixed real parameter. Treat y8=0 and the common zero separately. Check semialgebraicity over the reals. | (35), [3, Section 5], projections.py |
| 12 | Derive the two product-rule cancellations only on the model. Check nonzero denominators and quartic parameter degrees. Verify 16 and 15 variables in the respective bounds and the two coefficients equal to minus one. | (36)–(39), model.py, identities.py |
| 13 | Verify the lower bound 19 − 1 and the total 9 in the residue argument of [3]. Check homogeneous degrees 61, 46, 2 and 8 and local divisibilities with full multiplicities. | (40)–(43), row_lift.py |
| 14 | Check the Cramer signs and the first-order cancellation in (45), including when the quadratic shares a split root. Confirm sextic divisibility in the homogeneous ring. | (44)–(45), row_lift.py |
| 15 | Prove that the first column of a singular E cannot vanish on a realization. Distinguish the existence of a row from the existence of a nonzero derivation. Keep synthetic systems outside all realization counts. | (46), compression.tsv, Section 6 |

## Reproducing the calculations

Use the commands in README.md with assertions enabled. Verify the distribution manifest, the two copies of the PDF, the eight computation logs, the six regenerated tables and the two typesetting runs. In particular, compare the complementary labels and all signs in (34) with fixed_marks.log. Check the hypotheses of each cited result in its original setting. The finite calculations support the proof but cannot by themselves establish a statement about all normalized realizations.
