# GST v3.119 | Proof review and release notes

Koji Okino · SD Lab LLC · 23 December 2026 · DOI 10.5281/zenodo.25507250

## Scope of the release

The four theorems, the 48 numbered displays in each language, the seven references and the registration text are unchanged from research draft 01. The five-coordinate model, its two quotient charts, the scale polynomial, the order tables and the 49 integer certificates retain their original data. The two observations in preparation record 134 concern how to read these data and how to describe the local coordinates. The record is part of the drafting process. No external peer review or reproof of all earlier results is claimed.

- **134-1.** README.md specifies the cut at Q, the reversal of signs on the wrapped prefix, the order of primitive rows, the order of intervals within each row and the order of the finite bounds. The example on page 16 now states both bounds x₆ < u < x₇. The contradiction uses only the lower bound. The interval-order convention is also stated in the two proofs.
- **134-2.** Section 4 distinguishes the three parameters of the center, the ten dependent coordinates and the one coordinate left free by the nine retained equations. The displacement s is Y + (X+i)ℓ/i for V₆ and f − 1 for the other four centers. In the programs I0 and L0 denote X and Y in this calculation.

## Coordinate rings and scale

The signed cross product in (16) comes from multiplying the original congruence by η and its variation by O, then subtracting. Modulo GK the factor is BL. Modulo I it is 2ABK. Both are units. Since GKI is monic of degree four and the cross product has degree at most three, the product difference vanishes. Coprimality of N and O and the degree bounds make both variations zero. The endpoint parameters then have zero variation since b and vy are units. This proves invertibility at all geometric solutions, hence over the full coordinate ring.

The second linear map is multiplication by tKN modulo O in the basis 1,t. The determinant is the product of the three norms. The numerator defining the recovered J vanishes modulo O by (17) and at zero by the choice of h₀. Its leading quotient coefficient is h₂. Comparing degree four gives λh₂ = 1. The formulas for the two values of F impose precisely the endpoint equations of (3). Together with (14) and the ten outputs of (19) these recover every condition of (3). In the opposite composition uniqueness in the two invertible systems gives the original factors. This argument uses polynomial identities and localization before any reduction. It does not require a numerical solution of the ideal.

The circuit check includes exact symbolic coordinate identities and 24 rational evaluations in pairs. It compares the six reconstruction units with separately evaluated expressions, the 55 pair tests with Sylvester determinants, and the ten residuals with monic remainders. Both quotient charts are checked at the available sample points. The sample inputs are not asserted to solve (3). Only the restricted morphism on the solution scheme is required to commute with reflection.

The 13,067 coefficients in scale.tsv are checked by expansion over the integers. In scale119.py the local name F in the determinant triple denotes D′ in (21). Evaluating a linear remainder at zero and one has determinant one relative to its coefficient basis. Thus both determinant conventions give the same signs. Every term of the degree-four Sylvester determinant in (24) uses eight coefficients with index sum 16. Its degree in the direction is 16 + 8 · 3 = 40. The residue 58 modulo 101 proves nonvanishing. If both scale polynomials vanish identically, their equations alone place no bound on the number of scales.

## Boundary and degree

The new comparison in geometry119.py builds (27) from the affine definitions in [3, (46)–(54)] and [1, (17)–(20)]. It computes U₃ and U₄ by polynomial remainder, extracts the four quadrics in the order [2]U₂, [3]E, [5]R_J, [5]R_H, then homogenizes by degree. All nineteen rows agree coefficient by coefficient with the rows used in the local calculation.

The inherited family calculation checks rank nine over each function field. For the three length-three centers it also verifies that the quadratic Taylor column belongs to the Jacobian image over that field. A nonzero coefficient at one regular specialization proves that the corresponding rational function is nonzero. This last check is sufficient for the upper bound on the generic order. The vanishing of every lower order is checked before specialization. The rank computation in res119.py uses all nine cubics. Its one-variable calculations use one witness cubic per center to test the second coefficient.

The nine retained equations make s and the three parameters local coordinates. Completion is faithfully flat, so the divisibilities in (31) give local equations of the residual divisor and of the cubic. The nonzero derivative of α on the auxiliary line makes the residual divisor smooth and transverse to the center. The ten rows have the expected height in a regular local ring. Permuting a system of parameters or changing the basis of the four quadrics preserves the required regular sequence. This puts the calculation in the cutting order of [1].

The unit tests in (33)–(34) separate these germs from the other centers. In particular i ≠ ℓ, n = h = f = 1, and X and Y are units. The condition a = b = 0 is excluded since the first three centers have (a,b) = (−ℓ,−i), the fourth has a = −1, and the fifth has b = −1. The previous removals described in [2, Section 8] therefore remain unchanged.

Each hyperplane pair gives a lower bound for the degree of a separate reduced union of surfaces. Transverse intersection persists near that pair, where a general pair can be chosen. The five relevant unions have no common irreducible components across centers. Their individual lower bounds 2, 2, 3, 16, 16 therefore add. The witnesses in (30) give nonempty open conditions on the same cubic parameter space, so the cubic can simultaneously have weight two at all counted germs. Subtract 78 once at the first cubic. Two more cubic steps multiply this improvement by nine, reducing 47,556 by 702. The resulting numbers are bounds, not counts of known solutions.

## Reflection and real orders

On each quotient chart the norm localizations retain both lifts of every solution. In the free quadratic algebra with basis 1,S the solution ideal is invariant. The half-sum and the difference divided by 2S recover both coefficients of every generator inside the ideal. Extension of the coefficient ideal gives back the original ideal. The invariant algebra of the quotient is the constant summand, including its nilpotent structure.

Equation (40) uses the multiplication trace on the full finite invariant algebra. The maximal-ideal filtration gives the residue trace with a positive multiplicity. A complex residue field contributes zero signature, including at a zero of Δ. The seven-dimensional trace example in count119.py checks this feature. The actual algebra and its two signatures have yet to be computed.

For (47), within-block differences vanish to order at least two at Q, using divisibility by the full split as in [1, (6)–(8)]. With Q at infinity the two leading coefficients are constant within each block. A row of sum zero multiplies their differences by b_Q, and the common ratio gives the sum of all nine roots with multiplicities. An unmarked invisible quadratic contributes its full root sum even when its roots coincide. No artificial inequality is imposed between a residual root and an invisible mark.

The 48 inherited words are an input to this release. The 165 primitive rows, the insertion of five doubles, all 704 surviving candidates, the 49 integer identities and coverage by subwords are checked in double119.py. Search for the original weights used linear programming. Verification uses only integers. No optimality or irredundancy of the certificate list is claimed.

## Reproducibility and limitations

The eleven standard jobs and the command lines are described in README.md. The 24 negative controls comprise the original 21 cases and three additional changes. These reverse the order of forced intervals within a row, exchange the last two quadrics in the separate reconstruction, and negate the circuit output for the second determinant. The controls run on temporary copies, followed by the eleven restored checks.

For the release comparison, all seven inherited files were checked against the v3.118 and v3.103 archives. The titles and DOIs of all seven direct references were compared with their registration files. Two additional historical jobs were rerun separately. The v3.118 split test reproduced all 44 finite congruence checks and the leading column. The v3.102 order-table job reproduced its six tables starting from its 76 input words. Its 48-word list and orbit table agree byte for byte with the corresponding data here. These two historical jobs are not part of the eleven-job replay. The proofs of the earlier degree profile, completeness of the preceding order lists, the closure and earlier cycle removals, complex finiteness and freedom of the reflection action remain cited inputs.

The two clean two-pass builds agree byte for byte. The archived TeX output and the distributed file have different byte encodings. The text and RGB pixels at 100 dpi agree on all eighteen pages. See results/pdf_check.json for the exact file and page digests. The version of pdfTeX used here is 1.40.26. With a different installation, report the strict and visual comparisons separately.

- TeX output SHA-256  
  4b1ab2b7808ed29aa5c3f07ebb2a907c3270164fa41ebef09b6809836d2e7a40
- Distributed PDF SHA-256  
  a322f7c5904226680d579335da081883032ca022e8e23afd4885cfcd39679cef

During development, the scale calculation needed consistent parent rings, the page 16 test needed the finite upper bound x₇, and a membership assertion was moved before a lookup in the negative controls. A preliminary truncated computation through degree five in the thirteen-variable model did not establish emptiness. That search and exploratory work on four double roots play no role in the proof.

The existence of a realization, the orbit eliminant and the universal degree bound in the closing panel of the paper remain open here.
