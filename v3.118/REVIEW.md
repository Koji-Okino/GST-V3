# GST v3.118 | Proof review and release notes

Koji Okino · SD Lab LLC · 23 December 2026 · DOI 10.5281/zenodo.25492486

## Decision and scope

This release retains all four theorems, all 36 numbered displays and the six references of research draft 01. The numbered displays are unchanged in both languages. The exposition now specifies how to treat identically zero untracked evaluations, which multiplicities enter the local tests, why the exceptional residue cannot lift, where the projective cycle starts and how to recover the coefficient field. The English preprint has 16 pages. The direct references and their DOIs agree with the six archived registration files.

Record 133 reported no new discrepancy within its stated coverage. It left several mathematical arguments outside that coverage. The additional work below is part of preparation of the preprint. No external peer review or complete reproof of the earlier series is claimed. The original report and its supporting files remain separate.

## The domain of the local argument

1. Apply Noether normalization to a positive-dimensional reduced component of the principal open scheme, with its resultants and lambda inverted. The finite dominant map is surjective. Taking a component dominating an affine line gives a nonconstant curve still satisfying the open conditions at its generic point. The function field has constant field C. A smooth projective model provides the discrete valuations in (13).
2. In (6) use the quotient by the entire monic split. The extra equations in splits118.py hold in this quotient, even in the presence of a repeated root. The two multipliers used in the ideal tests are K modulo I and G modulo L. Both are units. Each representative scalar is a signed monomial in other factors. The 44 finite entries and the leading column are checked without passing to any radical. Multiplication of pairwise coprime divisors gives (8).
3. The capacity word 112222222 refers to degrees in the order A,B,F,H,I,J,L,N,O. The three marks are fixed. A constant root of a varying quadratic never has to be removed. Each primitive form is nonzero. Its multiplicities at the three marks sum to at most its homogeneous degree, including a vanishing leading coefficient at infinity. The four untracked evaluations need only their multiplicities. Even an identically zero evaluation occupies just one slot on its nonzero linear residual. The other 41 evaluations are nonzero.
4. Coefficient orders are additive on products by reduction. A rational combination cannot exceed the largest pole order of its summands. These two facts give the layer and flat tests. The plane bound uses (8). A tracked logarithmic derivative has the exact positive bound at multiplicity one and a strict bound at multiplicity two. The derivative of a row through a mark uses the fixed simple factor at that mark. An untracked residual vanishing after reduction makes that bound strict. The comparison in [2, (25)–(26)] takes place in the field itself and allows zero derivatives. In particular the assignments do not require a derivation of the coefficient field.
5. The five-factor rescaling uses the local hypotheses [2, (23)] and the argument of [3, (32)–(36)]. The single-pole and exceptional cases of [2] use the stated reduced coefficients, including the cases where a simple zero at infinity determines a slope order. The positive heights used to assert that a pole exists in [2] are never assumed here. We use only the necessary local exclusions.

## Counting and excluding the pole assignments

The input lists 4,588 assignments. There are 16 with zero tracked data, 14 infeasible assignments and 4,558 remaining. Of the latter, 1,433 fail a plane bound, 1,651 a derivative test, 60 the five-factor rescaling, 24 the single L or reflected test and 207 the coefficient test. The 1,183 left at this step lose 4, 2 and 16 more. The resulting 1,161 rows use 431 distinct primitive rays. The second implementation in section4_check.py checks the 3,375 exclusions through Section 4 of [2] and the 1,183 intermediate survivors.

An infinity contact of either N or O selects precisely the 154 common-pole assignments. The four groups in (14) contain 28, 45, 8 and 6 reflection classes respectively. The 20 fixed assignments concern local data. They do not give fixed points on the solution scheme.

- [1, Section 3] uses the two specific seven-factor supports AFHJLNO and BFHIJNO. Denominators in the two eliminations are units by the leading-order conditions. The equal branch was also checked by reducing to a unit ideal and the unequal branch by a rational resultant gcd.
- [1, Section 4] partitions the 76 cases as 70, 5 and 1. The third and sixth normalized equations imply integrality for the exceptional normalization of P and for T by multiplicativity. In the last case the coordinate 1/A(0) has finite positive order. The additional calculation in obstruction118.py extracts 38 equations from the eight identities and the two endpoint derivatives. The Jacobian has rank 23. Adjoining the three specified coordinate rows gives rank 26. The six rows determining D at twice the minimum order have determinant 2. The test explicitly checks the lowest possible weights of the three decisive polynomials before evaluating their initial forms. The four residue targets are also recomputed with the order of the seven slope variables reversed.
- [1, Section 5] splits into five double and five simple contacts. The first group fails by rank in the basis K,t. In the second the leading coefficient 4/3 cannot vanish in characteristic zero.
- [1, Section 6] uses a pole of b and a simple zero of the primitive reduction of L at infinity. The latter makes the rescaled slope ell a unit. The lexicographic calculation includes an auxiliary variable with inv times ell equal to one. Without this condition the intermediate branch h = 9/5, ell = 0 need not disappear. With the unit imposed the additional coefficient gives the unit ideal. These checks concern the final six classes.

After N and O have no poles they are constant on the complete curve. The support filter removes all rows involving either letter at any mark. Absence of I,L at zero, of A,B at infinity and of F at zero successively forces the remaining constants by (13). The counts after each removal are 58, 30, 8, 0. The zero tracked rows can add no split contact. The contradiction concerns the reduced support. A zero-dimensional finite type affine algebra over C is Artinian and finite dimensional even with nilpotents. Field extension then gives the rational finiteness assertion.

## Intersection length and conjugacy

The calculation in graph118.py reconstructs F(0) by cancelling the quadratic coefficient of U1. It checks the endpoint identities with their error terms, the residual products, the two special cubic identities, the coefficients of X and Y in the four quadrics and the pencil forms. These polynomial checks supplement the monic divisions and unit cancellations of [5, Theorem 4].

The starting cycle is the whole closure of the two special cuts from the chart where the homogenizing coordinate and lambda are nonzero. The degree 117 in [4, (51)] includes generic lengths. This cycle is taken before restriction to components meeting the normalized open set. The polynomial inverse for X,Y carries the open base of the quadrics into [4, (53)–(55)] and preserves the pencil. Both dimension bounds of [4, (63)] therefore apply to that whole complex open base. The two slice calculations in degree112.py give rank 3,208 modulo 101 on both 5,218 by 3,432 matrices and the successive dimensions 131, 214, 222. Their characteristic-zero use is explained in [4].

The boundary calculations in [1, Sections 7–8] use the indicated projective components until their generic contributions are removed. In particular the weight 28 is measured after removing the four-plane of weight four. The weight 16 from the last residual locus is measured after removal of twice the first quadric. Four other planes have residual weight one apiece. On the open part a general basis of the quadrics cuts properly by the dimension bound. A general cubic at every subsequent step avoids the remaining positive-dimensional components since its base on this open part is finite. The same argument in a fixed pencil hyperplane applies before inserting that hyperplane. The boundary conditions hold on nonempty opens of the irreducible parameter space.

At a full solution the 13 selected cuts form a regular sequence. Successive cycle weights agree with the selected quotient lengths by the one-dimensional length calculation in Section 4. The full local algebra is a quotient of that selected quotient. The lower bound by a power of two is for the selected length. The real Jacobian classification uses [6, Theorem 1] only on real points.

Incidence in z, w, z−w, z−y, w−x gives the following twelve distinct words in the order of (2).

~~~text
11110 11101 11100 01000 10011 00110 01011 10000 00101 00100 10001 01010
~~~

Their gcd recovery uses full multiplicities. Each embedding of the normalized number field thus gives a distinct point. Field automorphisms preserve both the tangent dimension and the full local length, giving (26).

As a cross-check, seven programs were run from archived distributions and their outputs agreed with the corresponding archived logs. They were boundary.py and degree112.py in v3.112, boundary113.py in v3.113, extra114.py in v3.114, plane115.py in v3.115, residual116.py in v3.116 and degree117.py in v3.117. The routine release replay includes degree112.py and degree117.py. The other five runs are supplementary. The geometric arguments and the reduction of the real problem to the profile in (2) remain mathematical inputs.

## Reflection and arithmetic

The two expansions of (28) agree. The five pivot counts 24, 119, 135, 423, 451 are stopping counts. Integer cross multiplication and division by nonzero integer content preserve membership over Q. The actual zero remainders of Q and I(1) are checked. The earlier exploration over a finite field and the time-limited rational basis trial supply no step of this proof.

A free involution pairs even the nonreduced local algebras. The quotient length is the sum of one local length per pair. Sections 6 and 7 use the reduced algebra for the polynomial and trace construction. The signatures 3 and 1 in arithmetic118.py are for a separate example. Neither the coefficients of the polynomial for (4) nor the signs of its roots have been determined.

## Reproduction history

Record 133 reported binary disagreement with the original draft build under pdfTeX 1.40.25 and agreement of text and pixels on all 14 pages. The draft was rebuilt here with pdfTeX 1.40.26. The initially missing format and font maps were prepared locally. A fallback without an English language table broke the word Equation differently on page 5. Loading English hyphenation through language.dat reproduced the original draft digest in both clean builds. This does not establish the cause of any difference on another installation.

The first scratch implementation solving for F(0) used a sign error in the checker. Cancelling the quadratic coefficient with the opposite sign corrected the checker. The formula (17) was unchanged. A separate exploratory test without the unit ell in the last local branch explained why the unit must be retained.

The final builds use pdfTeX 1.40.26, TeX Live 2025/dev/Debian. Two clean two-pass builds agree byte for byte. The stored distribution is read back before packaging. Its bytes differ from the TeX output, and extracted text and 100 dpi RGB pixels agree on all 16 pages. See results/pdf_check.json for both digests. The negative controls exercise selected faults in private copies. Their coverage is limited to those mutations. The finite enumerations are reproduced with the supplied programs and additional checks of selected derivations. No independent reconstruction of every enumerator or external certification is asserted.
