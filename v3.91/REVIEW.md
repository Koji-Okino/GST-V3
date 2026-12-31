# GST v3.91 · Proof and computation checklist

20 December 2026 · DOI 10.5281/zenodo.25384244

The result is conditional on the catalogue in GST v3.90. The 11 profiles are necessary candidates. The tests do not establish the existence of a degree-nine example with v = 19.

## Main questions

1. Verify the byte copies from the final GST v3.90 catalogue and the scope of its theorem. Check that the table keeps the same label, sign and rooting conventions.
2. Derive (4) from the triple products and (6) by cancelling the common factors. Include all repeated split roots. Explain why a target root cannot be a root of A or B.
3. Derive the three columns of (8) from the profile and residual degrees. Recut the signed order after each of F, G, J, reverse the moved signs and recover 12, 12, 32.
4. Check that the two selected residual roots lie in disjoint open arcs, giving a,Q,P,b,T up to reversal. In particular check the designation of a and b relative to the choice of P and Q.
5. Reconstruct (10) in homogeneous coordinates. Check P at infinity and Q at zero by visibility. The other two endpoint evaluations are allowed to vanish to even order.
6. Derive the upward imaginary-axis argument change without using (12). Recover the half-plane counts and the assignment of a positive lift. Explain why the linear factor supplies the unique mark. Treat the double real root and the nonreal conjugate pair of the quadratic separately in (13).
7. For (14) check the common degree, reality test on each residual, sign correction at the closing arc and the possibility of coincident roots of distinct residuals.
8. Recompute (16) by the argument principle in the upper half-plane. Check that upper indentations at denominator zeros contribute positive half turns in units of pi and that the outer contribution is m pi.
9. Derive the six entries of (17). Verify the change of phase at a and b, even contacts and the global continuation across infinity. Check a second convention by counting directed changes between coordinate axes.
10. Check the displacement argument in Section 4 without assuming that (14) holds after displacement. Track all prescribed zeros under local convergence. For a real target disk explain the availability of a conjugation-invariant set of exactly 2k zeros and the positivity of its polynomial at every retained sign sample.
11. Derive (18) and (19) independently. Verify that removing the prescribed zeros cannot pay for a further sign change. A pair of missing target degrees must consume four zeros on one branch. Treat cuts collapsing in the limit, and the case of no real target mark.
12. Test the enumeration of the four residual factors separately from the analytic count. Check all placements, both colourings and the omission of impossible colourings. Each quartet test may choose its own placement.
13. Recompute lines 2875 and 477, covering three lists for the former and 128 for the latter. Verify the partition into 1,564 exclusions and 1,366 retained orders and the 6,869 event rows.
14. Read off the consequences for d = 3 and for a linear pair joining unequal singleton degrees. Check the singleton and pair bounds in the abstract, theorem and deposit description. The remaining orders have not been proved realizable.
15. Run the mathematical and document checks, the nine changes in temporary copies, the manifest check and, where available, the two fresh builds. Compare the standalone English PDF to the PDF in the archive.

## Coverage of the retained orders

Reconstruct the applicable tests on all 1,366 retained orders. There are 1,228 orders with one or more tests and 138 with none. Verify the counts 52, 34 and 52 for the three profiles in Section 6. For the 3,358 applicable tests, recover the target and the order of the two other matchings from each field in coverage.txt. Check the allowed gaps, cut choice, event order and (19). Test placements may be chosen separately. A passing list only records the outcome of that one test.

## Suggested independent derivations

Prioritize the sign of the imaginary-axis turn in (11)–(12), the pole and infinity contributions in (16), the stability of reserved zeros in Section 4, and the four-zero cost in (19). The two supplied enumeration programs share the same mathematical criterion. Agreement between them cannot by itself validate that criterion.
