# GST v3.116 | Proof review and release notes

Koji Okino · SD Lab LLC · 23 December 2026 · DOI 10.5281/zenodo.25492388

## Scope of record 131

Record 131 covers research draft 01. It reports no discrepancies in the material checked during preparation. It distinguishes derivations, fresh exact computations, tests at selected parameters, textual comparisons and arguments read with earlier results as premises. The record did not recompute the 3,375 individual Section 4 exclusions, run the supplied programs or rebuild the PDF. Its review of the regular sequence, the old weight and the general intersection argument was by reading. The release checks below supplement that record. They do not constitute external peer review.

The draft archive and the separate PDF match the recorded digests. The copy of record 131 checked for this release has 65,208 bytes. The earlier records are kept separately. All seven inherited modules agree with the v3.115 final ZIP. The direct references were compared with the catalogue entries of v3.115 and v3.114. We use earlier results, including the simple all-moving word, the degree-117 estimate and the base-locus dimension bounds, as inputs.

All three theorem statements, the 63 numbered displays and the three main TSVs are unchanged. Both manuscripts now specify the order of the plane tests, give details of the two earlier reductions and the strict comparisons, and spell out the local ring and the fixed-pencil argument. The catalogue description identifies the positive rational weights as a solution to a linear relaxation.

## Enumeration and individual decisions

The original replay regenerated 4,588 assignments, 431 primitive rays and 1,161 incidence records. All seven draft logs matched. The capacity check starts from the same one-mark lists. The covering argument for these lists uses Section 3.

The new joint116.py builds (11)–(14) in the 41 contacts and the chosen gaps. It first solves all equalities. In the resulting free coordinates it starts with the nonnegative orthant and adds the inequalities for the pivot coordinates. For two rays on opposite sides, the active constraints at their sum are exactly the previously imposed inequalities vanishing on both. The rays span a two-dimensional face precisely when those constraints have rank d − 2 in d free coordinates. This gives a check using another construction of the joint rays. Comparison with the original implementation yields identical sets of primitive vectors, including gaps, for all 2,134 distinct flag and tracked-support pairs among the 4,588 rows.

The independent decision code section4_check.py uses this second construction. It computes normals from triples of indicators and the kernel in (21) from the unscaled rows in (6). It tests the first applicable stage and verifies membership of each recorded target among the contradictions at that stage. Its inputs include the supplied list of assignments. The audit of decisions alone would not prove completeness of that list.

| Stage | Rows |
| --- | ---: |
| Joined | 4,588 |
| Zero tracked data, set aside | 16 |
| Joint positivity fails | 14 |
| Tested | 4,558 |
| Plane | 1,433 |
| Logarithmic derivative | 1,651 |
| Common rescaling | 60 |
| Sole L pole and reflection | 24 |
| Coefficient forms | 207 |
| Passed to Section 5 | 1,183 |
| Single, triple and six-pole exclusions | 4 + 2 + 16 |
| Retained | 1,161 |

The plane failures consist of 539 at G alone, 539 at K alone, 168 at both G and K, and 187 at M alone. Within each layer the test visits plane strings lexicographically, then marks in G, K, M order. This assigns 114 of the 168 overlaps to G and 54 to K. The first-failure totals are therefore 653, 593 and 187. Changing the loop order can change the subtotals. The union is fixed.

Among the fourteen rows failing joint positivity, six have no rays, six have one and two have two. All fourteen have zero usable rays. An early diagnostic expected the raw count in the TSV. The corrected test applies positivity before comparing that column. In the first development run of the second ray construction an elimination loop used stale entries after updating a row. It returned 20 instead of 23 rays on a test row. Reading the current row at each pivot corrected the discrepancy. The full comparison above uses the corrected routine.

## Local reductions and heights

Strict comparisons in (28) and (35) use positive weights on every ray as in (19). In particular the equality d = 2e follows from the unique pole term in W. The distinction between the reductions u(t − c) and −uc in Section 5 is essential. The primitive norm gives integrality of I(bs)/b² and the constant term is a unit. The saturated equations give the reduced basis {1}. For three poles the ordinary-order gaps are strictly positive. For six poles both normalized monic linear products have the same quadratic term. Equation (40) then forces the normalized T to reduce to zero, in conflict with evaluation at one.

The twelve certificates were checked on the 431 rays and against all 1,161 membership lists. The equality test uses entire cones. For ABF, 57 rays give zero but only 25 occur in cones admitting equality. All 25 have zero contact GH. For the residual P the height uses K. The two ranks 13 and 22 and the strictly positive correction on the thirteen listed indices give dimension nine for the image in the linear relaxation.

## Boundary calculation

The calculation in residual116.py checks the nineteen identities with X and Y indeterminate for both charts and both signs. The displayed minors and cubic coefficients use X = 2, Y = 3 and the specified cubic as a nonvanishing witness. The proof of generic length also uses (57), which forces order at least three for all parameters, and the openness of nonvanishing.

The extra test weight116.py verifies the four coprimality conditions for the chart at z = 0, λ = 1 in v3.114. On each of the two quadrics it checks the ten equations identically in the parameters of (53). It tests an additional point with x = 0, X = 2 and Y = 3 to verify the existing weight before cutting by C. Use the first nine rows of (55), hold a fixed on the first chart and b fixed on the second, and omit that column.

| Chart | Nine-row minor | Quadratic coefficient of X₂ |
| --- | ---: | ---: |
| Σ₂ | −28,224 | −196/2,187 |
| Σ₃ | 92,512/3 | −392/3,481 |

Both r and p vanish along the chart in (53). Thus (57) has order at least two, and these values certify exact order two at the generic points. At the four special planes the simple zeros of (54) give a second local coordinate C alongside s. The factor s² in (57) accounts for the old contribution. The remaining equation has order one after imposing C = 0. Completion preserves the finite length. The eleven parameters in the regular local ring form a regular sequence in the cut order. The chart coordinates and λ separate the previous centers as explained after (59).

For each fixed pencil hyperplane the choice of the first cubic can depend on the hyperplane. The proper-cut requirement from v3.115 and the new nonvanishing requirements are finitely many nonempty open conditions in one irreducible parameter space. Removing the four unit contributions before the second cubic saves twelve in the final bound.

## Supplementary index outside the theorem statements

The index common116.tsv groups the 154 retained assignments with FHJNO in the support at infinity into 20 fixed assignments and 67 reflected pairs. They use eight flags, 30 pairs of a flag and tracked support, and 145 distinct rays. In 124 assignments both finite split supports are empty. Six have the contact of (5) on all six indicated factors at G and six have its reflection at K. These two groups are disjoint. Separate applications of the product formula need not pick the same place. The index gives no extra exclusion and no realization.

## Reproducibility

The initial TeX environment lacked a prebuilt format. A first local map used unembedded fonts and failed the page comparison. Regenerating the format and selecting the embedded URW fonts reproduced the archived native draft digest in two clean builds. Both builds agreed with the stored draft on text and RGB rendering on all 27 pages. The final paper likewise has two byte-identical native builds. Its stored PDF was read back and verified against both. The distributed digest below applies to the separate PDF and the ZIP member. The stored representation and the native output have different digests.

All fifteen negative controls were rejected. The nine restored checks passed. The checks use exact arithmetic for the mathematical tests. Rendering is a separate comparison at 100 dpi. The publication date in the catalogue, the paper and the Japanese proof is 2026-12-23.

| Item | SHA-256 |
| --- | --- |
| Research draft 01 ZIP | d872d857f0697589977ea102adb4c4d142e55a3b3b2275ffaf0e7d0b23a446aa |
| Research draft 01 PDF | 33342a9941e2129bf14c876d947f1752f3d8f5fc08136f045f4f781dcd9d07f5 |
| Review record 131 | 0775036d1f78896358c636733c0e40c1f9c4e99287e38035ff475776214ec0c4 |
| v3.115 final ZIP | 0dd840e1e8065e8b6c1d1f5c542c5af9304ed9c2dd274b6f055750f7e3815ac2 |
| Final native PDF | 4b11ab9e7c9581cc0a7c926f2506fe4ec0ba438f91089453543c1f7941d829cb |
| Final distributed PDF | 020ff297c77032e34e9f55c4eb6aee64534c4d182c31da000d9553e86d8b25b7 |
