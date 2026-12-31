# GST v3.132 · Verification notes

The calculations and document checks below were performed during preparation of this preprint. Independent scientific review remains outstanding. The proof uses the earlier results indicated below.

## 1. One double root

- Compare the split profile, coprimality and block multiplicities with [1, (1)–(2)] and the bound of one double with [3, Theorem 1]. Check the fourteen odd-multiplicity representatives against the table in [1, Section 3 and data/orbits.tsv]. Deleting the unique double must return a seed after the allowed symmetries.
- Regenerate the 165 contrast rows and all 1,210 insertions. Check the sign reversal at the half-turn boundary, the effect of an intervening invisible simple mark and the even parity of the double.
- For (5)–(11), only the top two coefficients are constant within blocks. Check the leading sign after the cut at the double. The end signs for the monic residual follow from its degree and leading coefficient. Verify the degree 7−e of the finite divisor when b=0. In that case the sign rule for U requires all e changes among finite visible marks.
- Verify the 84 coefficient certificates, including the 19 weak squares. For the 28 logarithmic certificates check the cyclic order at each forced root. A forced residual root may coincide with an invisible mark. No logarithm may use that coincident pair. Confirm the constants at m=4 and the positive strict weight in every identity.

## 2. Arguments at a hidden root

- Reconstruct (17)–(21) with the bracket in the stated order, conjugate lifts, and the half-turn for residual roots starting at the first visible real mark. Verify the common 9/2 and the subtraction of one for each hidden pair.
- Check cancellation of each unknown phase separately. Combine repeated rows before taking either bound. A strict inequality must survive every combination. Recompute all intervals for 2k and the two lower vectors in (25).
- There are 2, 8 and 1 integer assignments. The 2, 4 and 1 prefixes must cover the respective lists without omissions. For seed 23 the second component of the prefix multiplier vector (2, 5, 4, −2, −1, −1) attains the maximum absolute value five. Compare (28) with data/orders132.json. Verify the 13 reflection pairs among the 26 words in invariant seed rows 2, 16, 22 and 39, including the special conclusion for F. The other 47 words have images outside (28).

## 3. Four directions at fixed ratios

- Match the open set and the three octics against [3, (34)–(40)]. Use [2, Theorem 3] for tw≠2 and uniqueness at fixed t,w,R. The use of t−w in (37) needs [3, Theorem 2].
- Verify reversal of all ten coefficient columns with the shifted rows included. Check the three column lists and all six exponents per row in (36). Verify the exact divisions, the symmetric coordinates and the three degree triples.
- In (39)–(40) check interpolation bounds 2399 and 2868, the input degrees at the nodes, the output degrees 2301 and 2765, and the gcd including all exponents. The finite-field checks supplement the integer calculation. They do not establish the characteristic-zero assertion on their own.
- The six-dimensional space has a nonzero element after imposing five linear conditions. Check that each admissible R gives at most one z and at most one direction. Length three includes nonreduced fibers.

## 4. Counting without fixed ratios

- Check isolation of required points, the coefficient family, the mixed volumes 860 and 98 and the determinant argument in [2, Section 6]. Confirm the support of the first perturbation, independence of h' and the restriction t≠w on every required point.
- For (48)–(50), check all five substitutions, the cleared determinant and the norm gcds. Verify eight simple points off the excluded hypersurface. At the eight line points, the differential of T' vanishes, which also proves disjointness from the curve points.
- For (51)–(57), verify each modulus and norm, the cofactor signs, the factor D_* in the acceleration and the coefficient three in the third derivative. On the second pair the quadratic term must vanish identically for varying z. Confirm the simple elimination in z and the lengths two and three by a separate series computation.
- The two successive perturbations must yield the three contributions in one system. All original balls and the new balls are disjoint and avoid the hypersurface. The new centers are on t=w. Verify conservation of local counts and the availability of the 98 solutions after the first change. Check reflection and the conversion to the sum of fiber lengths.

## 5. Files

Check the full manifest, all nine replay logs, the 60 English and Japanese displays, all four references and the external DOI URL. Distinguish strict reproduction of the raw TeX output from agreement of the distributed images and text. The remaining orders and the possible complex directions are upper bounds. Neither existence question has been decided.
