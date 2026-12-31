# GST v3.89 · Proof and computation checklist

DOI 10.5281/zenodo.25361301

The theorem gives necessary conditions for an exception to the twice-degree bound in degree nine. The checks below distinguish deductions about all possible realizations from finite tests on signed cyclic orders. The remaining 25 profiles and 3,824 words are candidates. Realizability remains open.

## Fourteen points to verify

1. Compare data/input.txt to results/candidates.txt of the v3.88 distribution. Check (1)–(6), the choice of labels, conjugation, multiplicities and the use of [2] to exclude identically zero quadratic evaluations on the translation quotient.
2. Verify (7), in particular extra even orders at marked points. Check the sign on returning to the first observation for both parities of the degree. Verify saturation when a residual root coincides with an invisible split.
3. Reconstruct the word tree, internal pruning, parity test, closing charges, the six special differences and two-colour capacities. Compare every initial count and the signed stream digest.
4. Normalize all 16 words of (8) at 23 and check (9). For both vectors in (8), compare the entries exchanged under 2 ↔ 3. Check the affine degree drop in R, constant multiples after dividing the differences and positivity at the final 14 in (11)–(12).
5. Check monotonicity in (13) separately on the two arcs, visibility at both endpoints, cancellation of unused factors and strictness in (14). For the first certificate compare the H and G ranks ⟨15⟩ and ⟨3⟩, then ⟨12,15,18,21⟩ and ⟨3,6,9,21⟩. Verify why a larger H rank forces strict order even in a gap containing an invisible letter.
6. Verify the signs in (16) from the absolute endpoint ratio. Check the treatment of charged gaps incident with y, the exclusion of x, zeros at the nearer endpoint, unused logarithms and multiplicity two. Verify (17) across the cyclic cut.
7. Check integer cancellation in (18), including coefficients of log 4. When both final coefficients vanish, require a strict summand. Check that no removal depends on a negative solver result or a numerical tolerance.
8. Recompute (19)–(22) from [1, (5)]. In particular the numerator in (21) is W_e(x_j) minus M divided by sigma_i, with the division applying only to M. For e=12 the sign agrees with sigma_j. Derive this sign before comparing the counts. An exploratory calculation with the opposite sign yielded 22 profiles and 2,908 words. Those counts were withdrawn. All supplied results use the sign in (21).
9. Check partial fractions (23) including the affine cut, monic normalization, empty sums, incomplete recording and mixed signs. The two tests should remove 124 and 952 words, respectively.
10. Re-evaluate the 720 quadrics of (24), with mixed terms taken once, at all 15 indicators. Check their gradients, the 428 excess counts and the 96 further inequality witnesses.
11. Verify (25)–(27). Check the common factors on each quartet, the nonzero argument, the homogeneous degree, cyclic sign conventions and the local quotient. At a root of P_M of order r, check that the order of the quotient is r − 1 plus the order of V_M.
12. Verify sign variation at sampled zeros, including several consecutive zero samples. Check the case in which an edge has no visible sample. Compare Python enumeration on matching slots with the C++ enumeration of masks on all requested pair letters.
13. Compare all eight stages and all 3,824 retained words. Verify that each of the eight missing pairs joins equal singleton degrees. Check that no sufficiency or realizability assertion is made.
14. Compare the TeX, English PDF, Japanese proof, 25 table rows, metadata, two direct references, archive inventory, digests and PDF rebuild logs.

## Scope of the certificates

The search for inequality witnesses need not be complete. An omitted witness merely leaves an additional candidate. A false exclusion would affect the bound. Check the soundness of each witness and coverage of the input tree.
