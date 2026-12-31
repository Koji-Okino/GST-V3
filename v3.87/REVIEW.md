# GST v3.87 · Proof and reproducibility checklist

DOI 10.5281/zenodo.25361239

The main claim is Theorem 1. Corollary 2 is an additional restriction in degree nine. The numbered equations refer to this manuscript unless GST v3.86 is named.

## Points for review

1. Verify the local two-class argument, the least order and full split factors in (1)–(5) at all complex projective points. Check that subtracting the new first form after relabelling preserves the gcd condition. Match the six rows to GST v3.86, Theorem 2 and Section 9.
2. Recalculate (6) on all indicators and check the gradients where G vanishes. Use the local expansion to justify both divisibilities in (7) for arbitrary orders. Check the precise positivity hypothesis in GST v3.86, (16).
3. Expand (8) and (9), including the sign and the factor of three. In (10) verify that one sign works for all four indices, that the opposite factor is a unit at D, and that evaluating at the complex roots of each p_i excludes an identically zero left side.
4. Check the swap in row 3, the three matching degrees and the full cancellations in (11)–(12). Verify that the three balanced sums divided by D have no common zero. Check the two proportionality constants and their orientations in (13).
5. For the seven choices of row and c in Section 4, check the signs of Q, its degree, the exact factors of H and the three residual products (14)–(16).
6. Justify polynomiality of N in (17) by unique factorization without assuming coprimality of any residuals. In row 4 check why both factors in (18) must be multiples of the same square.
7. In rows 5 and 6, recalculate the degrees in Section 5. At every complex root of b, show that the two products for labels 4 and 5 are equal and nonzero. Verify (19) and coprimality of b with N and each R_a.
8. For each c choose the chart with D_c at infinity. Check the real normalization of Q and b, the leading sign of U and the coefficient comparison (20)–(21). Check that no assumption on the affine degree of R_i R_j is needed.
9. Derive (22) and (23). Check q = 0 separately and justify the nonnegative discriminant for a product of two real binary linear forms, including coincident roots and roots at infinity.
10. Verify the two root-location arguments of Section 7, including the reflected chart, equality in the discriminant, a double root and a drop in affine degree. Check the strict inequalities in (24) and the projective argument immediately following it.
11. Verify the endpoint sign identity in (25)–(26) and its conversion to (27). Check that (28) is odd for each choice of c. Distinguish the three local charts from the common projective arc in (29).
12. Recompute the exact factors in (30) and (31), including any common residual roots. Check positivity at both endpoints, the parity contradiction (32), and the use of GST v3.86, Theorem 1 to finish Theorem 1.
13. Check the hypotheses g > 0, the conclusion k ≥ 0 and the general implication in GST v3.86, Section 1, before the restriction to degrees seven and eight. Verify (33)–(36), the common factor and odd-degree obstruction in (37), and both cases of (38)–(39). No exclusion of d = 5 is claimed.
14. Compare the English and Japanese versions, the six inherited counts, supplementary mathematical checks, deposit fields and reference. Verify the ZIP inventory, manifest, PDF identity and fresh builds.

## The two open arcs in Section 7

The derivative argument and the projective calculation use the same hypotheses. In (23), \(u<w\), \(uw\ne0\) and \(h=w-u\ge1\). Write \(E_h\) for the homogenized quadratic of the paper. The map \(x\mapsto [u+wx:1+x]\) is invertible since \(h\ne0\). It takes \(0\) to \(u\), the point at infinity to \(w\), and \(-1\) to the original point at infinity. In the finite chart its inverse is \(x=(t-u)/(w-t)\).

The transformed polynomial is

\[
 J(x)=4E_h(u+wx,1+x)=u^2x^2-2uw(2h^2-1)x+w^2.
\]

Its leading and constant coefficients are nonzero. Its discriminant is \(16u^2w^2h^2(h^2-1)\). Both roots are real, including the double root when \(h=1\). Their product is positive and their sum has the sign of \(uw\). This locates the two roots even if the original affine polynomial had degree less than two. In particular, \(J(-1)=4h^2(uw+1/4)\). When \(u=-1/2,\ w=1/2\), one has \(J=(x+1)^2/4\), so both roots lie at the original point at infinity. When \(u=-1,\ w=1/4\), only one does.

The symbolic test in code/identities87.py verifies the identities above. In code/profiles87.py the two linear factors are counted separately even if their roots coincide. Removing the equations for \(c=3\) in (27) leaves two assignments per row. Restoring them leaves none. Section 8 justifies the common choice of arc by showing that both degrees in each parity sum are odd.

## Scope

Sections 3–8 take the six multiplicity profiles from GST v3.86. The C++17 counts reproduce the signed orders for these profiles. The earlier classification, the real-root arguments and the degree-nine restrictions have separate roles in the proof. The supplementary calculations cover the six given profiles and the labelled weights for \(d=6,7\). Realizability in degree nine for \(1\le d\le5\) remains open.
