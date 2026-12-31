# GST v3.122 | Proof review and release notes

Koji Okino · SD Lab LLC · 23 December 2026 · DOI 10.5281/zenodo.25530241

## Changes following preparation record 137

The two editorial findings concerned the review note and the opening description of the example checker. Both have been addressed. The English paper and the Japanese proof retain all 74 numbered displays. All integer certificates, the list of six orders and the registration fields are unchanged. The additional text explains the length test, local intersections, endpoint recovery and the role of the representatives.

Record 137 describes checks made during preparation. It reports a separate search for integer certificates. The new verification in this distribution applies the supplied multipliers to reconstructed rows in the original order. The distinction matters because a different ordering changes the indices. No independent peer review is claimed.

## Scale and direction

In (11) the last entry of the kernel vector is one, so the third column is a linear combination of the first two in the coordinate ring. No reducedness hypothesis enters this step. For a fixed direction, the last relation in (14) bounds the degree of the quadratic. If any of its three coefficients is nonzero, the localized scale algebra has length at most two. The three direction tests are necessary only at length three. In the argument preceding (18), cancellation of a nonzero polynomial takes place in the polynomial ring over the complex numbers.

When ℓ vanishes and K₀ is nonzero, (17) gives length at most one. When K₀ vanishes and ℓ is nonzero, (18)–(22) give length at most two. The simultaneous zero branch uses (23)–(25). The two integer resultants have degrees 368 and 360 and their gcd has degree 172. The remaining quartic and its reflection are incompatible with the linear coefficient of h. The case in which both quantities are nonzero remains open.

## Local intersections and a second boundary calculation

After solving the eight retained rows, the center has local equations x = y = 0. The nonzero differential of S and the unit relating S to T∗ allow the coordinate replacement after (30). Modulo x and the new parameter, the remaining quadratic is a unit times y². This gives the regular sequence and the multiplicity two in (31). The cycle of weight 52 already includes the first term of (31). The weight 30 already includes the doubled term of (34).

On the smooth residual surface in (40), the second cubic has divisor [x] + [B₂]. Removing [x] leaves the curve B₂ = 0, on which the third cubic has order one at each certified point. This explains why an intersection point of the two branches still contributes to the third cut. The tests for curves and points can use different second cubics. The transverse intersections persist on nonempty open sets of the common parameter space, whose irreducibility gives simultaneous choices.

The program arc122.py takes the polynomial definitions from degree112.py and the coefficient lists from POINTS in cuts122.py. It reconstructs the nineteen rows, takes Cramer minors and obtains (32) by restricting to a line and extracting the quadratic coefficient. It checks the simple resultant roots, the unit conditions and the three equations and Jacobian on the entire squarefree quotient modulo 8191.

| Center | Simple roots | Curve contribution | Third-cut contribution |
| --- | ---: | ---: | ---: |
| V₁ | 33 | 32 | 47 |
| V₂ | 42 | 42 | 60 |
| V₃ | 11 | 7 | No deduction taken |
| Total | 86 | 81 | 107 |

No assertion about the actual number of third-cut points on V₃ is needed. The lifting argument uses the invertible Jacobian at each distinct residue triple. The paper supplies this argument and the passage to general cuts. The programs check the hypotheses over the finite field. They do not claim to compute the lifted coordinates.

## Bounds

The new deductions give 3 × 81 + 107 = 350. The intermediate bounds are 1,772, 5,174 and 15,287. The final bound is 45,642, and the free reflection gives 22,821 for the quotient. The local tangent estimate is applied before summing over conjugates. The pencil bound uses the first two cubics subject also to proper intersection in the fixed hyperplane.

The substitution following (46) recovers the remaining endpoint data. The arithmetic checker verifies this substitution, the primitive-pair counts, primality by trial division and the box inequality in (48). Independence modulo the prime implies a nonzero integer determinant, so the argument applies to complex hyperplanes. The coefficient bound 70,204,690 is existential.

## Orders and integer weights

The two earlier enumerations give 1,859 surviving insertions out of 1,095,600, followed by successive counts 1,368, 716, 178, 46, 45, 26 and 18. The following counts use the original multipliers.

| Test | Identities | Assignments | Orders left |
| --- | ---: | ---: | ---: |
| Joint interval bounds | 71 | 1,088 | 13 |
| With reduced triple products | 35 | 512 | 11 |
| Values at visible marks | 26 | 512 | 6 |

The program weights122.py starts with the eighteen orders, uses the table of representatives and reconstructs the strict, weak and equality rows in the stored order. The implementation follows the row conventions of the other checkers and imports none of their code. It computes invisible-factor signs from multiplicities to the right of each mark, translates the three types of sums, and reduces cubic terms after accumulating integer weights. It verifies ten identities using a triple product, five in each of the last two rows of (64). The example in (71) uses index 434 and weight 6,870. Disjointness refers to the discrete assignments. The corresponding closed regions may overlap.

The six remaining words give necessary orders in representatives 2 and 7. The list alone determines neither the number of realizations nor the number of reflection orbits. No complete new sign search on those six words or proof of the general degree bound is included. The proofs rely on the results cited in the paper.

## Reproduction and distribution

The package includes 21 reproducible output logs, the 28 existing negative controls and eight further controls on the new weight checker. Both sets use temporary copies. The manifest and ZIP comparison are separate from the mathematical checks.

The first build attempt in the release environment lacked the generated pdfLaTeX format and font maps. Rebuilding them from the installed TeX Live files restored the exact earlier typeset digest. The final source was built twice in fresh directories. Each build used two passes of pdfTeX 1.40.26. The PDF returned by storage differs in its binary representation. The ZIP contains that returned file. The page records include extracted text and RGB digests at both 100 and 200 dpi for all 28 pages. The comparison with two fresh builds distinguishes visual agreement from equality to the original TeX output.

| PDF | Bytes | SHA-256 |
| --- | ---: | --- |
| Typeset | 255,679 | 83011942e4c99fe2b2e03b739858ef76bca76d286324638434f69aa61fab4f86 |
| Distributed | 304,621 | d3eccb8658139d214bf8886a882915a5164675a80c4884d2e2cd69b2d8ba7c43 |

Earlier exploratory runs encountered a missing import, mixed integer types and a fixed-width conversion error. The released computations use exact integer or rational operations and finite polynomial rings. An interrupted high-degree rational elimination for the last cut supplies no part of the proof. The document and PDF checks use the corrected table parser and ORCID. Different TeX installations may give a different binary digest. README.md gives the visual comparison procedure.
